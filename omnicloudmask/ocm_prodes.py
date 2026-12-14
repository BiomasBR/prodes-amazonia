"""Cloud and cloud shadow mask for the Prodes images (BDC Sentinel-2 16-day mosaics), with one polygon per cloud.

  where     = OmniCloudMask on the mosaic and on the single-date scenes behind it (PROVENANCE band)
  edges     = each pixel against its own clear surface: median of the clear dates of the previous 415 days,
              leveled by acquisition date, since the mosaic mixes days with different haze and light
  cloud     = B02 above the clear surface; split at the brightness valleys between clouds, never by size
  shadow    = B8A and B11 (B04 on muddy water) below the clear surface, with a visible edge; separate polygons
  cleanup   = small pieces merged, no polygon inside another, clear holes up to 1 ha filled, shared borders simplified

Output: OUT_DIR/cloud_np/ (zipped shapefile, EPSG:4674) and OUT_DIR/labels/ (OmniCloudMask on the source scenes).
Scenes that already have a zip are skipped, so an interrupted run continues where it stopped.
Usage: python ocm_prodes.py [TILE ...]
"""
import csv
import io
import multiprocessing as mp
import os
import re
import sys
import time
import unicodedata
import urllib.request
import zipfile
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from contextlib import nullcontext
from datetime import date as Date, datetime, timedelta
from pathlib import Path

# ================================================================ settings

TILES = []                      # empty = tiles selected by the "Ord." column of the SITS tab
ORD_RANGE = (272, None)         # (min, max) of "Ord."; None = no upper limit
TYPES_TO_RUN = ["primary", "secondary"]

OUT_DIR = Path(os.environ.get("OCM_OUT_DIR", Path(__file__).resolve().parents[1] / "prodes.amz/data/raw/cloud"))
ZIP_NAMES = {"primary": "rascunho_cloud_{tile}", "secondary": "rascunho_cloud_secundaria_{tile}"}
WORKERS = int(os.environ.get("OCM_WORKERS", 5))   # tiles in parallel: ~25 GB of memory each
GPU_JOBS = 3                    # of these, how many use the GPU at the same time: ~13 GB of GPU each

SHEET_ID = "1qBLMgn-zZTKQLy-9wUXMn7gtJEX4WRtfACHiNZdEG58"
TABS = {"SITS": 1789952677, "PDI": 1874335186}
COLUMNS = {
    "primary": ("PRINCIPAL", "ID_IMAGEM_2026 - PRINCIPAL"),
    "secondary": ("SECUNDÁRIA", "ID_IMAGEM_2026 - SECUNDÁRIA"),
}
STAC_URL = "http://150.163.218.187/bdc/stac/v1"   # BDC internal server (https://data.inpe.br/bdc/stac/v1 outside BDC Lab)

# ---------------------------------------------------------------- method (reflectance x 10000)

REF_DAYS = 415                      # clear surface: days before the image
CLOUD, CLOUD_CORE = 100, 170        # B02 above the clear surface: edge and core of the clouds
SHADOW, SHADOW_CORE = 0.80, 0.68    # B8A and B11 as a fraction of the clear surface: edge and core of the shadows
VALLEY = 0.5                        # two clouds are split if the valley has less than half the brightness of the weaker one
VEIL, VEIL_HA = 220, 3              # larger clouds with no pixel group above this are transparent haze
MIN_HA = 0.25                       # smaller pieces join a neighbor; isolated ones are kept only if thick cloud
HOLE_HA = 1                         # clear holes up to this size are filled
SIMPLIFY_M = 10

BRIGHT_MIN, BRIGHT_B02_B11 = 2500, 0.8   # very bright cloud cores that the model sometimes misses
FAINT, FAINT_HA = 0.80, 2           # shadows this close to the brightness of their surroundings are only low light
DENSE, DENSE_CORE = 0.62, 0.55      # what is kept inside a faint shadow
WATER_B11, MUDDY_B04 = 500, 500     # water is dark in B11; muddy water is bright enough in B04 to show shadows
NICHE, NICHE_HA = 0.6, 10           # share of the border and size of the pieces absorbed by a 10x larger neighbor
MATCH_MAX = 100                     # max |B04| + |B03| difference to accept a scene as the source of the pixel

# ================================================================ setup

import geopandas as gpd
import numpy as np
import omnicloudmask
import pyproj
import pystac_client
import rasterio
import shapely
import torch
from omnicloudmask import cloud_mask
from rasterio.enums import Resampling
from rasterio.features import shapes
from rasterio.vrt import WarpedVRT
from scipy import ndimage as ndi
from skimage.segmentation import watershed

MOSAIC, SCENES = "S2-16D-2", "S2_L2A-1"
BANDS = ["B02", "B03", "B04", "B8A", "B11"]
FINAL_CRS = "EPSG:4674"
HA = 0.01                           # hectares per 10 m pixel
S8 = np.ones((3, 3))

DEVICE = "cuda" if torch.cuda.is_available() else "cpu"
DTYPE = "bf16" if DEVICE == "cuda" else "fp32"
torch.set_num_threads(16)
torch.backends.cudnn.deterministic = True

_proj = "/opt/conda/envs/geospatial/share/proj"
if not os.path.exists(_proj):
    _proj = pyproj.datadir.get_data_dir()
os.environ["PROJ_DATA"] = _proj
pyproj.datadir.set_data_dir(_proj)

catalog = pystac_client.Client.open(STAC_URL)


# ================================================================ spreadsheet (read only)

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


# ================================================================ reading and model

def zip_path(tile, kind):
    return OUT_DIR / "cloud_np" / f"{ZIP_NAMES[kind].format(tile=tile)}.zip"


def mosaics(tile, start, end):
    items = catalog.search(collections=[MOSAIC], query={"bdc:tile": {"eq": tile}}, datetime=f"{start}/{end}").items()
    return sorted(items, key=lambda i: i.datetime)


def read(href, shape):
    for attempt in range(5):
        try:
            with rasterio.open(href) as s:
                return s.read(1, out_shape=shape, resampling=Resampling.nearest)
        except rasterio.errors.RasterioIOError:
            if attempt == 4:
                raise
            time.sleep(3 * (attempt + 1))


def load_mosaic(tile, date):
    item = mosaics(tile, date, date)[0]
    with rasterio.open(item.assets["B04"].href) as s:
        crs, transform, shape = s.crs, s.transform, s.shape
    with ThreadPoolExecutor(6) as pool:
        b = dict(zip(BANDS + ["PROVENANCE"], pool.map(lambda k: read(item.assets[k].href, shape), BANDS + ["PROVENANCE"])))
    return item, b, b.pop("PROVENANCE"), crs, transform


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


def ordered_batches(batch_size, patch_size, patch_indexes, input_array, no_data_value, inference_device, inference_dtype):
    """Replaces the batches of omnicloudmask, which come in a random order: with a fixed order, every run gives the same mask."""
    patches = {}
    with ThreadPoolExecutor(batch_size) as pool:
        for i in range(0, len(patch_indexes), batch_size):
            for patch, index in pool.map(lambda idx: cloud_mask.get_patch(input_array, idx, no_data_value), patch_indexes[i:i + batch_size]):
                if patch is not None:
                    patches.setdefault(index, patch)
            last = i + batch_size >= len(patch_indexes)
            new = [k for k, p in patches.items() if p is not None]
            while len(new) >= batch_size or (last and new):
                batch, new = new[:batch_size], new[batch_size:]
                tensor = torch.from_numpy(np.stack([patches[k] for k in batch]).astype(np.float32))
                patches.update(dict.fromkeys(batch))
                yield tensor.to(device=inference_device, dtype=inference_dtype), batch


cloud_mask.compile_batches = ordered_batches
gpu = nullcontext()                 # shared semaphore, set in each worker


def set_gpu(semaphore):
    global gpu
    gpu = semaphore


def release_gpu():
    if DEVICE == "cuda":
        torch.cuda.empty_cache()


def ocm(b04, b03, b8a):
    """OmniCloudMask v4: 0 clear, 1 thick cloud, 2 thin cloud, 3 shadow."""
    with gpu:
        pred = omnicloudmask.predict_from_array(
            np.stack([b04, b03, b8a]), inference_device=DEVICE, inference_dtype=DTYPE,
            batch_size=32 if DEVICE == "cuda" else 1, mosaic_device=DEVICE,
        ).squeeze().astype(np.uint8)
        release_gpu()
    return pred


def bright(b):
    """Very bright cloud cores that the model sometimes misses."""
    b02, b04, b11 = (b[k].astype(np.float32) for k in ("B02", "B04", "B11"))
    return (b02 > BRIGHT_MIN) & (b04 > BRIGHT_MIN) & (b02 > BRIGHT_B02_B11 * b11)


# ================================================================ OmniCloudMask on the source scenes

def source_passes(item, date, prov, crs, transform):
    """Yields (day, B04 + B03 + B8A) of each satellite pass on the days of the PROVENANCE band."""
    with ThreadPoolExecutor(12) as pool:
        for day in np.unique(prov[prov > 0]):
            d = (datetime(int(date[:4]), 1, 1) + timedelta(days=int(day) - 1)).strftime("%Y-%m-%d")
            groups = {}                                     # more than one satellite or orbit can pass on the same day
            for it in sorted(catalog.search(collections=[SCENES], bbox=item.bbox, datetime=f"{d}/{d}").items(), key=lambda i: i.id):
                groups.setdefault(it.id[:26] + it.id.split("_")[4], []).append(it)
            for its in groups.values():
                res = list(pool.map(lambda j: read_on_grid(j[0].assets[j[1]].href, crs, transform, prov.shape, l2a_offset(j[0])),
                                    [(it, k) for it in its for k in ("B04", "B03", "B8A")]))
                stack = np.zeros((3,) + prov.shape, np.uint16)
                for i in range(len(its)):
                    empty = stack[0] == 0
                    for k in range(3):
                        stack[k][empty] = res[3 * i + k][empty]
                del res
                yield day, stack


def source_labels(item, date, b, prov, mosaic, crs, transform):
    """OmniCloudMask class of the scene each pixel came from: the pass whose values match the mosaic."""
    pred = np.zeros(prov.shape, np.uint8)
    best = np.full(prov.shape, np.inf, np.float32)
    b04, b03 = b["B04"].astype(np.float32), b["B03"].astype(np.float32)
    for day, stack in source_passes(item, date, prov, crs, transform):
        diff = np.abs(stack[0] - b04) + np.abs(stack[1] - b03)
        win = (prov == day) & (stack[0] > 0) & (diff < best)
        if win.any():
            pred[win] = ocm(*stack)[win]
            best[win] = diff[win]
    missing = (b["B04"] != 0) & (best > MATCH_MAX)          # no matching scene: OmniCloudMask on the mosaic
    pred[missing] = mosaic[missing]
    pred[b["B04"] == 0] = 0
    return pred


# ================================================================ clear surface

def references(tile, dates, shape):
    """{date: {band: median of the clear dates before it}}; NaN where the pixel was never clear."""
    end = {d: Date.fromisoformat(d) for d in dates}
    first = min(end.values()) - timedelta(days=REF_DAYS)
    items = [i for i in mosaics(tile, first, max(end.values()) - timedelta(days=1)) if i.datetime.date() >= first]
    days = np.array([i.datetime.date() for i in items])
    use = {d: np.flatnonzero((days >= e - timedelta(days=REF_DAYS)) & (days < e)) for d, e in end.items()}

    def clear(i):
        return ~ndi.binary_dilation(~np.isin(read(i.assets["SCL"].href, shape), (4, 5, 6)), iterations=5)

    with ThreadPoolExecutor(12) as pool:
        ok = np.stack(list(pool.map(clear, items)))
    ref = {d: {} for d in dates}
    for band in ("B02", "B04", "B8A", "B11"):
        with ThreadPoolExecutor(12) as pool:
            stack = np.stack(list(pool.map(lambda i: read(i.assets[band].href, shape), items)))

        def median(rows, idx):
            a = stack[idx, rows].astype(np.float32)
            a[~ok[idx, rows] | (a <= 0)] = np.inf
            a.sort(0)
            n = np.isfinite(a).sum(0)
            m = np.take_along_axis(a, np.maximum((n - 1) // 2, 0)[None], 0)[0]
            m[n == 0] = np.nan
            return m

        rows = [slice(i, i + 120) for i in range(0, shape[0], 120)]
        for d, idx in use.items():
            with ThreadPoolExecutor(12) as pool:
                ref[d][band] = np.concatenate(list(pool.map(lambda r: median(r, idx), rows)))
        del stack
    return ref


def level(a, clear, prov, limit, neutral):
    """Clear-surface deviation of each acquisition date around the pixel (~400 m, then ~1.5 km, then the whole date)."""
    out = np.full(a.shape, neutral, np.float32)
    if clear.sum() < 50000:
        return out
    f = 8

    def blocks(x, sigma):
        x = np.pad(x, ((0, -x.shape[0] % f), (0, -x.shape[1] % f)))
        return ndi.gaussian_filter(x.reshape(x.shape[0] // f, f, -1, f).mean((1, 3), dtype=np.float64), sigma)

    overall = np.median(a[clear][::50])
    for d in np.unique(prov):
        m = prov == d
        c = m & clear
        g = np.median(a[c][::5]) if c.sum() > 2000 else overall
        x = np.where(c, np.clip(a, g - limit, g + limit), 0)
        v = (blocks(x, 18) + .005 * g) / (blocks(c, 18) + .005)
        v = (blocks(x, 5) + .03 * v) / (blocks(c, 5) + .03)
        v = ndi.zoom(v.astype(np.float32), f, order=1, grid_mode=True, mode="nearest")[:a.shape[0], :a.shape[1]]
        out[m] = v[m]
    return out


# ================================================================ cloud and shadow

def hysteresis(low, high):
    lab, n = ndi.label(low, S8)
    keep = np.zeros(n + 1, bool)
    keep[np.unique(lab[high & low])] = True
    keep[0] = False
    return keep[lab]


def faint(shadow, cloud, dark, prov):
    """Shadows with no edge: almost as bright as the ring around them on the same date."""
    lab, n = ndi.label(shadow)
    ha = np.bincount(lab.ravel(), minlength=n + 1) * HA
    out = np.zeros(n + 1, bool)
    for i, box in enumerate(ndi.find_objects(lab), 1):
        if ha[i] <= FAINT_HA:
            continue
        q = tuple(slice(max(s.start - 9, 0), s.stop + 9) for s in box)
        m = lab[q] == i
        day = np.bincount(prov[q][m]).argmax()
        ring = ndi.binary_dilation(m, S8, iterations=8) & ~ndi.binary_dilation(m, S8, iterations=2)
        ring &= ~cloud[q] & ~shadow[q] & (prov[q] == day)
        if ring.sum() >= 30:
            out[i] = np.median(dark[q][m]) > FAINT * np.median(dark[q][ring])
    return out[lab]


def detect(b, mosaic, source, ref, prov):
    """-> cloud, shadow, thick cloud and brightness (B02 above the clear surface)."""
    valid = b["B04"] > 0
    f = {k: b[k].astype(np.float32) for k in ("B02", "B04", "B8A", "B11")}
    very_bright = bright(b) & valid
    has_ref = valid & np.logical_and.reduce([np.isfinite(ref[k]) for k in ref])
    flagged = ((mosaic > 0) | (source > 0)) & valid
    clear = has_ref & ~ndi.binary_dilation(flagged, iterations=5)
    water = ref["B11"] < WATER_B11
    muddy = water & (ref["B04"] > MUDDY_B04)

    up = {}
    for k in ("B02", "B04"):
        d = np.nan_to_num(f[k] - ref[k])
        up[k] = d - level(d, clear, prov, 300, 0)
    smooth = ndi.gaussian_filter(up["B02"], 0.7)
    near = ndi.binary_dilation(flagged, iterations=4)
    white = up["B02"] > 0.6 * up["B04"]                     # bare soil brightens more in the red
    cloud = hysteresis((smooth > CLOUD) & ((near & white) | very_bright), (smooth > CLOUD_CORE) & (flagged | very_bright))
    cloud &= ~(water & (f["B11"] - ref["B11"] < 50))
    cloud |= valid & ~has_ref & (flagged | very_bright)

    def ratio(k, where):
        q = np.nan_to_num(f[k] / np.maximum(ref[k], 1), nan=1.0)
        return ndi.gaussian_filter(q / np.clip(level(q, where, prov, .3, 1), .6, 1.3), 1)

    dark = np.maximum(ratio("B8A", clear), ratio("B11", clear))
    if muddy.any():
        dark = np.where(muddy, ratio("B04", clear & muddy), dark)
    near = ndi.binary_dilation((mosaic == 3) | (source == 3), iterations=4) | ndi.binary_dilation(cloud, iterations=3)
    shadow = hysteresis((dark < SHADOW) & near & has_ref & ~cloud & (~water | muddy), (dark < SHADOW_CORE) & flagged)
    low = faint(shadow, cloud, dark, prov)
    dense = hysteresis(low & (dark < DENSE), dark < DENSE_CORE)
    shadow = (shadow & ~low) | (dense & ~faint(dense, cloud, dark, prov))
    return cloud, shadow, ((mosaic == 1) | very_bright) & cloud, up["B02"]


# ================================================================ one object per cloud

def reconstruct(seed, mask):
    """Morphological reconstruction by dilation (8-connected)."""
    with gpu:
        s, m = (torch.from_numpy(x).to(DEVICE)[None, None] for x in (seed, mask))
        while True:
            before = s
            for _ in range(64):
                s = torch.minimum(torch.nn.functional.max_pool2d(s, 3, 1, 1), m)
            if torch.equal(s, before):
                break
        out = s[0, 0].cpu().numpy()
        del s, m, before
        release_gpu()
    return out


def split_clouds(cloud, shadow, brightness):
    s = np.log(np.maximum(ndi.gaussian_filter(brightness, 1.5), 0) + 150).astype(np.float32)
    s[~cloud] = s.min()
    h = np.float32(-np.log(VALLEY))
    peaks, n = ndi.label((s - reconstruct(s - h, s) >= h * 0.999) & cloud, S8)
    comp, k = ndi.label(cloud)
    has_peak = np.bincount(comp[peaks > 0], minlength=k + 1) > 0
    peaks = np.where(cloud & ~has_peak[comp], comp + n, peaks)
    lab = watershed(-s, peaks, mask=cloud).astype(np.int32)

    size = np.bincount(lab.ravel())
    veil = (np.bincount(lab[s > np.log(VEIL + 150)], minlength=len(size)) < 0.1 * size) & (size * HA > VEIL_HA)
    veil[0] = False
    lab[veil[lab]] = 0
    return np.where(shadow, ndi.label(shadow)[0] + lab.max(), lab).astype(np.int32)


def borders(lab):
    """Pairs of touching labels (both directions) and border length in pixels."""
    n = int(lab.max()) + 1
    pairs = []
    for a, b in ((lab[1:], lab[:-1]), (lab[:, 1:], lab[:, :-1])):
        d = a != b
        pairs += [a[d].astype(np.int64) * n + b[d], b[d].astype(np.int64) * n + a[d]]
    u, length = np.unique(np.concatenate(pairs), return_counts=True)
    return u // n, u % n, length


def merge(lab, i, j):
    target = np.arange(int(lab.max()) + 1)
    target[i] = j
    while (target[target] != target).any():
        target = target[target]
    return target[lab].astype(np.int32)


def merge_small(lab, thick):
    """Pieces under MIN_HA join the neighbor with the longest border; isolated ones are kept only if thick cloud."""
    for _ in range(10):
        area = np.bincount(lab.ravel())
        i, j, length = borders(lab)
        ok = (i > 0) & (j > 0) & (area[i] * HA < MIN_HA) & ((area[j] > area[i]) | ((area[j] == area[i]) & (j < i)))
        if not ok.any():
            break
        i, j, length = i[ok], j[ok], length[ok]
        order = np.lexsort((length, i))
        i, j = i[order], j[order]
        last = np.r_[i[1:] != i[:-1], True]
        lab = merge(lab, i[last], j[last])
    area = np.bincount(lab.ravel())
    keep = (area * HA >= MIN_HA) | (np.bincount(lab[thick], minlength=len(area)) >= 4)
    keep[0] = False
    return np.where(keep[lab], lab, 0).astype(np.int32)


def absorb_niches(lab):
    for _ in range(5):
        area = np.bincount(lab.ravel())
        i, j, length = borders(lab)
        perimeter = np.bincount(i, length, minlength=len(area))
        ok = (i > 0) & (j > 0) & (area[i] * HA < NICHE_HA) & (area[j] >= 10 * area[i]) & (length >= NICHE * perimeter[i])
        if not ok.any():
            break
        lab = merge(lab, i[ok], j[ok])
    return lab


def fill(lab):
    """From the largest to the smallest, each object takes what it encloses; clear areas only up to HOLE_HA."""
    area = np.bincount(lab.ravel())
    boxes = ndi.find_objects(lab)
    for r in np.argsort(-area[1:]) + 1:
        if area[r] < 8 or boxes[r - 1] is None:
            continue
        win = lab[boxes[r - 1]]
        m = win == r
        if not m.any():
            continue
        inside, n = ndi.label(ndi.binary_fill_holes(m) & ~m, S8)
        if n:
            ok = np.bincount(inside.ravel()) < m.sum()
            ok &= np.bincount(inside[win == 0], minlength=n + 1) * HA <= HOLE_HA
            ok[0] = False
            win[ok[inside]] = r
    return lab


# ================================================================ output and run

def save_zip(lab, transform, crs, path):
    """One polygon per label (EPSG:4674, field id) in a zipped shapefile. Returns the polygons in the mosaic CRS."""
    geoms = np.array([shapely.geometry.shape(g) for g, _ in shapes(lab, mask=lab > 0, transform=transform, connectivity=4)])
    gdf = gpd.GeoDataFrame(geometry=shapely.coverage_simplify(geoms, SIMPLIFY_M) if len(geoms) else [], crs=crs)
    gdf = gdf[~gdf.is_empty & gdf.is_valid].explode(index_parts=False, ignore_index=True)
    gdf["id"] = np.arange(1, len(gdf) + 1, dtype="int32")

    path.parent.mkdir(parents=True, exist_ok=True)
    shp = path.with_suffix(".shp")
    files = [shp.with_suffix(e) for e in (".dbf", ".prj", ".shp", ".shx")]
    try:
        gdf[["id", "geometry"]].to_crs(FINAL_CRS).to_file(shp, driver="ESRI Shapefile", engine="pyogrio", geometry_type="Polygon")
        with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as zf:
            for f in files:
                zf.write(f, f.name)
        with zipfile.ZipFile(path) as zf:
            if zf.testzip() is not None or set(zf.namelist()) != {f.name for f in files}:
                raise RuntimeError("corrupted zip")
    except BaseException:
        path.unlink(missing_ok=True)
        raise
    finally:
        for e in (".cpg", ".dbf", ".prj", ".shp", ".shx"):
            shp.with_suffix(e).unlink(missing_ok=True)
    return gdf


def run_scene(tile, kind, date, ref, dates):
    t0 = time.time()
    item, b, prov, crs, transform = load_mosaic(tile, date)
    if not ref:
        ref.update(references(tile, dates, prov.shape))
    mosaic = ocm(b["B04"], b["B03"], b["B8A"])

    label_file = OUT_DIR / "labels" / f"{tile}_{kind}_{date}.npz"
    if label_file.exists():
        source = np.load(label_file)["pred"]
    else:
        source = source_labels(item, date, b, prov, mosaic, crs, transform)
        label_file.parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(label_file, pred=source)

    cloud, shadow, thick, brightness = detect(b, mosaic, source, ref[date], np.maximum(prov, 0))
    lab = fill(absorb_niches(merge_small(split_clouds(cloud, shadow, brightness), thick)))
    path = zip_path(tile, kind)
    gdf = save_zip(lab, transform, crs, path)
    valid = (b["B04"] > 0).sum()
    largest = gdf.area.max() / 1e4 if len(gdf) else 0
    return (f"{item.id} {kind} | cloud {cloud.sum() / valid:.1%} | shadow {shadow.sum() / valid:.1%} | "
            f"{len(gdf)} polygons, largest {largest:,.0f} ha -> {path.name} | {time.time() - t0:.0f} s")


def run_tile(tile, scenes):
    lines, ref = [], {}
    for kind, date in scenes:
        try:
            lines.append((True, run_scene(tile, kind, date, ref, [d for _, d in scenes])))
        except Exception as e:
            lines.append((False, f"{tile} {kind} {date} | ERROR: {type(e).__name__}: {e}"))
    return lines


def main():
    jobs = scenes_from_sheet(sys.argv[1:])
    todo = {}
    for tile, kind, date in jobs:
        if not zip_path(tile, kind).exists():
            todo.setdefault(tile, []).append((kind, date))
    total = sum(map(len, todo.values()))
    print(f"{len(jobs) - total} scenes already done; processing {total} from {len(todo)} tiles on {DEVICE}\n", flush=True)

    n, failed, t0 = 0, [], time.time()
    spawn = mp.get_context("spawn")
    with ProcessPoolExecutor(WORKERS, spawn, initializer=set_gpu, initargs=(spawn.Semaphore(GPU_JOBS),)) as pool:
        for job in as_completed([pool.submit(run_tile, t, s) for t, s in todo.items()]):
            for ok, line in job.result():
                n += 1
                failed += [] if ok else [line]
                print(f"[{n}/{total}] {line} | ETA {(time.time() - t0) / n * (total - n) / 3600:.1f} h", flush=True)
    print(f"\nScenes: {total} | ok: {n - len(failed)} | failed: {len(failed)} | {(time.time() - t0) / 3600:.1f} h", *failed, sep="\n")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
