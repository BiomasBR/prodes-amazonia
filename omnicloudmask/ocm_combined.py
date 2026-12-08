"""Step 2: final mask, combining OmniCloudMask on the mosaic with OmniCloudMask on the source scenes.

  base  = OCM on the mosaic + brightness rule
  add   = pixels flagged only by the source scenes, if the mosaic shows haze or shadow there
  veto  = thin cloud/shadow flagged only by the mosaic, with no sign in the image and clear in the source scenes
  then the same cleanup as step 1.

Needs the labels from step 1 (OUT_DIR/labels). Output: OUT_DIR/cloud_np_combined/ (OUT_DIR is set in ocm_prodes.py).
Usage: python ocm_combined.py [TILE ...]
"""
import sys

import numpy as np
import rasterio

import ocm_prodes as c

FOLDER = c.OUT_DIR / "cloud_np_combined"
LABELS = c.OUT_DIR / "labels"
HAZE = 250          # haze: B02 above the clear-forest background
SHADOW = 0.75       # shadow: B8A and B11 below this fraction of the background
PREFETCH = 4


def load(tile, date):
    item = c.mosaic_item(tile, date)
    with rasterio.open(item.assets["B04"].href) as s:
        crs, transform, shape = s.crs, s.transform, s.shape
    return item.id, c.read_mosaic(item, ["B02", "B03", "B04", "B8A", "B11"], shape), crs, transform


def combine(b, source):
    valid = b["B04"] > 0
    mosaic = c.ocm(b["B04"], b["B03"], b["B8A"])
    bright = c.bright(b) & valid
    f32 = {k: b[k].astype(np.float32) for k in ("B02", "B8A", "B11")}

    s7 = (slice(None, None, 7),) * 2
    clear = (valid & (mosaic == 0) & (source == 0))[s7]
    if clear.sum() < 1000:
        haze = shadow = np.zeros_like(valid)
    else:
        bg = {k: np.median(f32[k][s7][clear]) for k in f32}
        haze = f32["B02"] > bg["B02"] + HAZE
        shadow = (f32["B8A"] < SHADOW * bg["B8A"]) & (f32["B11"] < SHADOW * bg["B11"])

    extra = (source > 0) & (mosaic == 0) & valid
    added = extra & (((source == 3) & shadow) | ((source != 3) & haze))
    mosaic_only = (mosaic > 0) & (source == 0) & valid
    veto = mosaic_only & (mosaic != 1) & ~(((mosaic == 3) & shadow) | ((mosaic == 2) & haze))

    mask, valid_p = c.clean((((mosaic > 0) & ~veto) | bright | added) & valid, valid,
                            ((mosaic == 1) | bright) & valid)
    nv = valid.sum()
    stats = (f"OCM mosaic {(mosaic > 0).sum() / nv:.1%} | + source {added.sum() / nv:.1%}"
             f" | vetoed {veto.sum() / nv:.1%} | final {mask.sum() / valid_p.sum():.1%}")
    return mask, stats


def process(tile, kind, date, data):
    label_file = LABELS / f"{tile}_{kind}_{date}.npz"
    if not label_file.exists():
        raise FileNotFoundError(f"run step 1 first (missing {label_file.name})")
    scene_id, b, crs, transform = data
    mask, stats = combine(b, np.load(label_file)["pred"])
    zip_path = c.zip_path_for(FOLDER, tile, kind)
    n = c.save_zip(mask, transform, crs, zip_path)
    return f"{scene_id} | {stats} | {n} polygons -> {zip_path.name}"


if __name__ == "__main__":
    sys.exit(c.run(FOLDER, load, process, PREFETCH))
