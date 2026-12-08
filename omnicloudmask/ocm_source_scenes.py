"""Step 1: OmniCloudMask on the single-date Sentinel-2 scenes behind the 16-day mosaic.

The PROVENANCE band of S2-16D-2 gives the acquisition day of each pixel. The model runs on the
S2_L2A-1 scenes of that day, and each pixel takes the label of the pass whose values match the mosaic.
Then the brightness rule and the cleanup.

Outputs (in OUT_DIR, set in ocm_prodes.py): labels/ (OCM class per pixel, used in step 2) and cloud_np_source/ (zips).
Usage: python ocm_source_scenes.py [TILE ...]
"""
import sys
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timedelta

import numpy as np
import rasterio

import ocm_prodes as c

FOLDER = c.OUT_DIR / "cloud_np_source"
LABELS = c.OUT_DIR / "labels"
BANDS = ["B04", "B03", "B8A"]
MATCH_MAX = 100     # max |B04| + |B03| difference to accept a pass as the pixel's source
PREFETCH = 3


def load(tile, date):
    item = c.mosaic_item(tile, date)
    with rasterio.open(item.assets["PROVENANCE"].href) as s:
        prov, crs, transform, shape = s.read(1), s.crs, s.transform, s.shape
    mosaic = c.read_mosaic(item, ["B02", "B03", "B04", "B8A", "B11"], shape)

    passes = []
    with ThreadPoolExecutor(12) as pool:
        for day in np.unique(prov[prov > 0]):
            d = (datetime(int(date[:4]), 1, 1) + timedelta(days=int(day) - 1)).strftime("%Y-%m-%d")
            items = list(c.catalog.search(collections=[c.SCENES], bbox=item.bbox, datetime=f"{d}/{d}").items())
            # more than one satellite/orbit can pass over the tile on the same day
            groups = {}
            for it in sorted(items, key=lambda i: i.id):
                groups.setdefault(it.id[:26] + it.id.split("_")[4], []).append(it)
            for its in groups.values():
                res = list(pool.map(lambda j: c.read_on_grid(j[0].assets[j[1]].href, crs, transform, shape,
                                                             c.l2a_offset(j[0])),
                                    [(it, b) for it in its for b in BANDS]))
                stack = np.zeros((3,) + shape, np.uint16)
                for i in range(len(its)):
                    empty = stack[0] == 0
                    for k in range(3):
                        stack[k][empty] = res[3 * i + k][empty]
                del res
                if ((prov == day) & (stack[0] > 0)).any():
                    passes.append((day, stack))
    return item.id, prov, mosaic, passes, crs, transform


def process(tile, kind, date, data):
    scene_id, prov, mosaic, passes, crs, transform = data
    valid = mosaic["B04"] != 0
    pred = np.zeros(prov.shape, np.uint8)
    best = np.full(prov.shape, np.inf, np.float32)
    m04, m03 = mosaic["B04"].astype(np.float32), mosaic["B03"].astype(np.float32)
    for day, stack in passes:
        diff = np.abs(stack[0] - m04) + np.abs(stack[1] - m03)
        win = (prov == day) & (stack[0] > 0) & (diff < best)
        if win.any():
            p = c.ocm(*stack)
            pred[win] = p[win]
            best[win] = diff[win]
            del p
        del diff
    missing = valid & (best > MATCH_MAX)         # no matching source scene: OCM on the mosaic
    if missing.any():
        p = c.ocm(mosaic["B04"], mosaic["B03"], mosaic["B8A"])
        pred[missing] = p[missing]
    pred[~valid] = 0

    bright = c.bright(mosaic) & valid
    mask, valid_p = c.clean((pred > 0) | bright, valid, ((pred == 1) | bright) & valid)

    LABELS.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(LABELS / f"{tile}_{kind}_{date}.npz", pred=pred)
    zip_path = c.zip_path_for(FOLDER, tile, kind)
    n = c.save_zip(mask, transform, crs, zip_path)
    nv = valid.sum()
    return (f"{scene_id} | {len(passes)} passes | OCM source {(pred > 0).sum() / nv:.1%}"
            f" | bright +{(bright & (pred == 0)).sum() / nv:.1%} | no source scene {missing.sum() / nv:.2%}"
            f" | final {mask.sum() / valid_p.sum():.1%} | {n} polygons -> {zip_path.name}")


if __name__ == "__main__":
    sys.exit(c.run(FOLDER, load, process, PREFETCH))
