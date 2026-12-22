"""Surface maps for the globes of the Cassini state panel.

Sources: USGS Astrogeology Science Center, Voyager-Galileo SSI global mosaics
(public domain), browse versions of 1024 x 512 pixels:

  io        Io Galileo SSI / Voyager Color Merged Global Mosaic 1km
            https://astrogeology.usgs.gov/search/map/io_galileo_ssi_voyager_color_merged_global_mosaic_1km
  europa    Europa Voyager - Galileo SSI Global Mosaic 500m
            https://astrogeology.usgs.gov/search/map/europa_voyager_galileo_ssi_global_mosaic_500m
  ganymede  Ganymede Voyager - Galileo SSI Color Global Mosaic 1.4km
            https://astrogeology.usgs.gov/search/map/ganymede_voyager_galileo_ssi_color_global_mosaic_1_4km
  callisto  Callisto Galileo/Voyager Global Mosaic 1km
            https://astrogeology.usgs.gov/search/map/callisto_galileo_voyager_global_mosaic_1km

All four are simple cylindrical with west longitude increasing to the left: the left
edge is 180 W for Io (domain -180..180) and 360 W for the others (domain 0..360).
This script rolls Io so that every map starts at 0 deg east on the left edge and runs
eastward, fills the pixels without data poleward of 55 deg with the mean of their row,
and writes docs/data/textures/<satellite>.jpg.

Usage: python make_textures.py IO EUROPA GANYMEDE CALLISTO
(paths of the four browse images, in this order)
"""
import sys
from pathlib import Path

import numpy as np
from PIL import Image

SATS = ['io', 'europa', 'ganymede', 'callisto']
LEFT_EDGE_WEST = {'io': 180.0, 'europa': 360.0, 'ganymede': 360.0, 'callisto': 360.0}
OUT = Path(__file__).resolve().parent.parent / 'data' / 'textures'


def fill_nodata(a):
    """Replace black no-data pixels poleward of 55 deg with the mean of the valid pixels of their row."""
    h = a.shape[0]
    lat = 90 - (np.arange(h) + 0.5) * 180 / h
    polar = np.abs(lat)[:, None] > 55
    bad = (a.max(axis=2) <= 14) & polar
    for _ in range(2):                         # grow by two pixels to remove the dark JPEG fringe
        g = bad.copy()
        g[1:] |= bad[:-1]; g[:-1] |= bad[1:]
        g |= np.roll(bad, 1, axis=1) | np.roll(bad, -1, axis=1)
        bad = g & polar
    means = np.full((h, 3), np.nan)
    for i in range(h):
        ok = ~bad[i]
        if ok.any():
            means[i] = a[i][ok].mean(axis=0)
    rows = np.where(~np.isnan(means[:, 0]))[0]
    for i in range(h):
        if np.isnan(means[i, 0]):
            means[i] = means[rows[np.argmin(np.abs(rows - i))]]
    out = a.astype(float)
    ii, jj = np.nonzero(bad)
    out[ii, jj] = means[ii]
    return out.round().clip(0, 255).astype(np.uint8)


def main(paths):
    OUT.mkdir(parents=True, exist_ok=True)
    for sat, p in zip(SATS, paths):
        a = np.asarray(Image.open(p).convert('RGB'))
        w = a.shape[1]
        # column x has west longitude L0 - 360 x / w, i.e. east longitude 360 x / w - L0
        shift = int(round(LEFT_EDGE_WEST[sat] / 360 * w)) % w
        a = np.roll(a, -shift, axis=1)         # now column x has east longitude 360 x / w
        a = fill_nodata(a)
        Image.fromarray(a).save(OUT / f'{sat}.jpg', quality=90, optimize=False)
        print(sat, a.shape, (OUT / f'{sat}.jpg').stat().st_size, 'bytes')


if __name__ == '__main__':
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    main(sys.argv[1:])
