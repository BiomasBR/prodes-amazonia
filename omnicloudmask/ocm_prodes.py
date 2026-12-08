"""Settings and functions shared by ocm_source_scenes.py (step 1) and ocm_combined.py (step 2)."""
import csv
import gc
import io
import os
import re
import sys
import time
import unicodedata
import urllib.request
import zipfile
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from pathlib import Path

import geopandas as gpd
import numpy as np
import omnicloudmask
import pyproj
import pystac_client
import rasterio
import torch
from affine import Affine
from rasterio.enums import Resampling
from rasterio.features import shapes
from rasterio.vrt import WarpedVRT
from scipy import ndimage as ndi
from shapely.geometry import shape

# ---------------------------------------------------------------- settings

TILES = []                      # empty = tiles selected by the "Ord." column of the SITS tab
ORD_RANGE = (272, None)         # (min, max) of "Ord."; None = no upper limit
TYPES_TO_RUN = ["primary", "secondary"]

SHEET_ID = "1qBLMgn-zZTKQLy-9wUXMn7gtJEX4WRtfACHiNZdEG58"
TABS = {"SITS": 1789952677, "PDI": 1874335186}
COLUMNS = {
    "primary": ("PRINCIPAL", "ID_IMAGEM_2026 - PRINCIPAL"),
    "secondary": ("SECUNDÁRIA", "ID_IMAGEM_2026 - SECUNDÁRIA"),
}

OUT_DIR = Path(os.environ.get("OCM_OUT_DIR", "output"))
ZIP_NAMES = {"primary": "rascunho_cloud_{tile}", "secondary": "rascunho_cloud_secundaria_{tile}"}

STAC_URL = "http://150.163.218.187/bdc/stac/v1"   # BDC internal server (https://data.inpe.br/bdc/stac/v1 outside BDC Lab)
MOSAIC = "S2-16D-2"
SCENES = "S2_L2A-1"
FINAL_CRS = "EPSG:4674"

PRED_RES, POLY_RES = 10, 20     # m
BRIGHT_MIN, BRIGHT_B02_B11 = 2500, 0.8
CLOSE_M = 20
MIN_HOLE_HA = 1
MIN_POLY_HA = 0.25
SIMPLIFY_M = 10

DEVICE = "cuda" if torch.cuda.is_available() else "cpu"
DTYPE = "bf16" if DEVICE == "cuda" else "fp32"
torch.set_num_threads(16)

_proj = "/opt/conda/envs/geospatial/share/proj"
if not os.path.exists(_proj):
    _proj = pyproj.datadir.get_data_dir()
os.environ["PROJ_DATA"] = _proj
pyproj.datadir.set_data_dir(_proj)

S4 = ndi.generate_binary_structure(2, 1)
catalog = pystac_client.Client.open(STAC_URL)

# ---------------------------------------------------------------- spreadsheet (read only)


def _normalize(txt):
    txt = unicodedata.normalize("NFKD", str(txt)).encode("ascii", "ignore").decode()
    return re.sub(r"[^a-z0-9]+", " ", txt.lower()).strip()


def _read_tab(tab, columns):
    url = f"https://docs.google.com/spreadsheets/d/{SHEET_ID}/export?format=csv&gid={TABS[tab]}"
    try:
        with urllib.request.urlopen(url, timeout=60) as resp:
            if "text/csv" not in resp.headers.get("Content-Type", ""):
                raise RuntimeError("spreadsheet is not shared for reading")
            rows = list(csv.reader(io.StringIO(resp.read().decode("utf-8"))))
    except Exception as e:
        raise SystemExit(f"Could not read tab {tab}: {e}") from None

    for i, row in enumerate(rows[:10]):
        header = [_normalize(c) for c in row]
        idx = {c: [k for k, v in enumerate(header) if v.startswith(_normalize(c))] for c in columns}
        if all(len(v) == 1 for v in idx.values()):
            break
    else:
        raise SystemExit(f"Columns not found in tab {tab}: {', '.join(columns)}")

    table = {}
    for row in rows[i + 1:]:
        values = {c: row[v[0]].strip() if v[0] < len(row) else "" for c, v in idx.items()}
        table.setdefault(values[columns[0]], []).append(values)
    return table


def _image_date(tile, kind, sits, pdi):
    col_sits, col_pdi = COLUMNS[kind]
    date, img = sits[col_sits], pdi[col_pdi]
    pdi_dates = [f"{y}-{m}-{d}" for y, m, d in re.findall(rf"_{tile}_(\d{{4}})(\d{{2}})(\d{{2}})_", img)]
    if not date:
        if not img:
            return None
        if len(pdi_dates) != 1:
            raise ValueError(f"{tile}/{kind}: empty date in SITS and invalid ID in PDI ({img!r})")
        date = pdi_dates[0]
    elif date not in pdi_dates:
        raise ValueError(f"{tile}/{kind}: {date} in SITS but {img!r} in PDI")
    try:
        return f"{datetime.strptime(date, '%Y-%m-%d'):%Y-%m-%d}"
    except ValueError:
        raise ValueError(f"{tile}/{kind}: invalid date {date!r}") from None


def scenes_from_sheet(tiles=None):
    """[(tile, kind, date)] from the SITS and PDI tabs."""
    sits = _read_tab("SITS", ["Tile", "Ord."] + [c[0] for c in COLUMNS.values()])
    pdi = _read_tab("PDI", ["Tile BDC"] + [c[1] for c in COLUMNS.values()])
    chosen = list(dict.fromkeys(str(t).strip() for t in (tiles or TILES)))
    if not chosen:
        lo, hi = ORD_RANGE
        found = []
        for tile, rows in sits.items():
            for row in rows:
                if re.fullmatch(r"\d+", row["Ord."]) and int(row["Ord."]) >= lo and (hi is None or int(row["Ord."]) <= hi):
                    found.append((int(row["Ord."]), tile))
        chosen = [t for _, t in sorted(found)]
    errors = [f"invalid tile: {t!r}" for t in chosen if not re.fullmatch(r"\d{6}", t)]
    if not chosen:
        errors.append("no tile selected")

    jobs, no_image = [], []
    for tile in chosen:
        rs, rp = sits.get(tile, []), pdi.get(tile, [])
        if len(rs) != 1 or len(rp) != 1:
            errors.append(f"{tile}: {len(rs)} row(s) in SITS and {len(rp)} in PDI (expected 1)")
            continue
        for kind in TYPES_TO_RUN:
            try:
                date = _image_date(tile, kind, rs[0], rp[0])
            except ValueError as e:
                errors.append(str(e))
                continue
            if date is not None:
                jobs.append((tile, kind, date))
            elif kind == "primary":
                no_image.append(tile)
                break
    if tiles or TILES:
        errors += [f"{t}: no primary image in the spreadsheet" for t in no_image]
    if errors:
        raise SystemExit("Problems in the spreadsheet or settings:\n  - " + "\n  - ".join(errors))

    print(f"{len(chosen)} tiles, {len(jobs)} scenes ({chosen[0]} ... {chosen[-1]})")
    if no_image:
        print(f"{len(no_image)} tiles without image in the spreadsheet, skipped: {' '.join(no_image)}")
    return jobs

# ---------------------------------------------------------------- reading and model


def mosaic_item(tile, date):
    return next(catalog.search(collections=[MOSAIC], query={"bdc:tile": {"eq": tile}},
                               datetime=f"{date}/{date}").items())


def read_mosaic(item, bands, shape_):
    def rd(b):
        with rasterio.open(item.assets[b].href) as s:
            return s.read(1, out_shape=shape_, resampling=Resampling.nearest)
    with ThreadPoolExecutor(len(bands)) as pool:
        return dict(zip(bands, pool.map(rd, bands)))


def l2a_offset(item):
    """Since processing baseline 04.00, L2A stores reflectance + 1000; the BDC mosaic does not."""
    m = re.search(r"_N(\d{4})_", item.id)
    return 1000 if m and int(m.group(1)) >= 400 else 0


def read_on_grid(href, crs, transform, shape_, offset=0):
    with rasterio.open(href) as src:
        rs = Resampling.nearest if src.res[0] <= 10 else Resampling.bilinear
        with WarpedVRT(src, crs=crs, transform=transform, width=shape_[1], height=shape_[0],
                       resampling=rs, nodata=0) as vrt:
            a = vrt.read(1)
    if offset:
        a = np.where(a > 0, np.clip(a.astype(np.int32) - offset, 1, None), 0).astype(np.uint16)
    return a


def ocm(b04, b03, b8a):
    """OmniCloudMask v4: 0 clear, 1 thick cloud, 2 thin cloud, 3 shadow."""
    return omnicloudmask.predict_from_array(
        np.stack([b04, b03, b8a]), inference_device=DEVICE, inference_dtype=DTYPE,
        batch_size=32 if DEVICE == "cuda" else 1, mosaic_device=DEVICE,
    ).squeeze().astype(np.uint8)


def bright(b):
    """Very bright cloud cores that the model sometimes misses."""
    b02, b04, b11 = (b[k].astype(np.float32) for k in ("B02", "B04", "B11"))
    return (b02 > BRIGHT_MIN) & (b04 > BRIGHT_MIN) & (b02 > BRIGHT_B02_B11 * b11)

# ---------------------------------------------------------------- cleanup and output


def block_any(a, f):
    h, w = (a.shape[0] // f) * f, (a.shape[1] // f) * f
    return a[:h, :w].reshape(h // f, f, w // f, f).any(axis=(1, 3))


def clean(mask10, valid, thick10):
    """10 m mask -> 20 m grid, close gaps, fill small holes and drop small patches."""
    f = round(POLY_RES / PRED_RES)
    valid_p = block_any(valid, f)
    mask = ndi.binary_closing(block_any(mask10, f), S4, iterations=round(CLOSE_M / POLY_RES)) & valid_p

    holes = ndi.binary_fill_holes(mask) & ~mask
    lab, n = ndi.label(holes)
    if n:
        small = np.bincount(lab.ravel()) < MIN_HOLE_HA * 10000 / POLY_RES ** 2
        small[0] = False
        mask |= small[lab]

    lab, n = ndi.label(mask, S4)
    keep = np.bincount(lab.ravel()) >= MIN_POLY_HA * 10000 / POLY_RES ** 2
    keep |= np.bincount(lab[block_any(thick10, f)], minlength=n + 1) > 0   # thick cloud is always kept
    keep[0] = False
    return keep[lab], valid_p


def save_zip(mask, transform10, crs, zip_path):
    """Polygons (EPSG:4674, field id) as a zipped shapefile. Returns the number of polygons."""
    transform = transform10 * Affine.scale(round(POLY_RES / PRED_RES))
    geoms = [shape(g) for g, _ in shapes(mask.astype(np.uint8), mask=mask, transform=transform)]
    gdf = gpd.GeoDataFrame(geometry=geoms, crs=crs)
    gdf["geometry"] = gdf.simplify(SIMPLIFY_M, preserve_topology=True)
    gdf = gdf[gdf.is_valid & ~gdf.is_empty].explode(index_parts=False, ignore_index=True)
    gdf["id"] = np.arange(1, len(gdf) + 1, dtype="int32")
    gdf = gdf[["id", "geometry"]].to_crs(FINAL_CRS)

    zip_path.parent.mkdir(parents=True, exist_ok=True)
    shp = zip_path.with_suffix(".shp")
    files = [shp.with_suffix(e) for e in (".dbf", ".prj", ".shp", ".shx")]
    try:
        gdf.to_file(shp, driver="ESRI Shapefile", engine="pyogrio", geometry_type="Polygon")
        with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as zf:
            for f in files:
                zf.write(f, f.name)
        with zipfile.ZipFile(zip_path) as zf:
            if zf.testzip() is not None or set(zf.namelist()) != {f.name for f in files}:
                raise RuntimeError("corrupted zip")
    except Exception:
        zip_path.unlink(missing_ok=True)
        raise
    finally:
        for e in (".cpg", ".dbf", ".prj", ".shp", ".shx"):
            shp.with_suffix(e).unlink(missing_ok=True)
    return len(gdf)


def zip_path_for(folder, tile, kind):
    return folder / f"{ZIP_NAMES[kind].format(tile=tile)}.zip"

# ---------------------------------------------------------------- run


def run(folder, load, process, prefetch):
    """Process every scene in the spreadsheet (or the tiles given on the command line).

    load(tile, date) runs in background threads, downloading ahead while the GPU works;
    process(tile, kind, date, data) returns the log line. Scenes that already have a zip are skipped.
    """
    jobs = scenes_from_sheet(sys.argv[1:])
    folder.mkdir(parents=True, exist_ok=True)
    todo = [j for j in jobs if not zip_path_for(folder, j[0], j[1]).exists()]
    print(f"{len(jobs) - len(todo)} scenes already done; processing {len(todo)} on {DEVICE}\n", flush=True)

    failed, t0 = [], time.time()
    with ThreadPoolExecutor(prefetch) as pool:
        queue, pending = deque(), iter(todo)

        def refill():
            while len(queue) < prefetch and (job := next(pending, None)) is not None:
                queue.append((job, pool.submit(load, job[0], job[2])))

        refill()
        for n in range(1, len(todo) + 1):
            (tile, kind, date), fut = queue.popleft()
            refill()
            label = f"[{n}/{len(todo)}] {tile} {kind} {date}"
            try:
                msg = process(tile, kind, date, fut.result())
                eta = (time.time() - t0) / n * (len(todo) - n) / 3600
                print(f"{label} | {msg} | ETA {eta:.1f} h", flush=True)
            except Exception as e:
                failed.append((tile, kind))
                print(f"{label} | ERROR: {type(e).__name__}: {e}", flush=True)
            del fut
            gc.collect()
            if DEVICE == "cuda":
                torch.cuda.empty_cache()

    print("\n" + "=" * 70)
    print(f"Scenes: {len(todo)} | ok: {len(todo) - len(failed)} | failed: {len(failed)}"
          f" | {(time.time() - t0) / 3600:.1f} h")
    for tile, kind in failed:
        print(f"  failed: {tile} {kind}")
    return 1 if failed else 0
