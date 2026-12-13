"""Read 17 x 17 pixel stamps of TIC 375035131 from the public MAST image cubes.

Usage: python ffi_cutouts.py OUTDIR

Both calibrations of the Sectors 27-39 full-frame images are used: SPOC, and the
TICA images from which QLP extracts its light curves. Only the needed byte ranges
of each cube are read. Their ETags must match data/secondary/cubes.txt.
"""

import argparse
import io
import time
import urllib.request
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

ROOT = "https://stpubdata.s3.amazonaws.com/tess/public/mast/"
RA, DEC = 99.6472862, -62.5604815  # Gaia DR3, J2016
CCD = {27: 3, 29: 4, 30: 4, 31: 4, 32: 1, 33: 1, 34: 1, 35: 2, 36: 2, 37: 2, 39: 3}
HALF = 8
ETAGS = dict(
    line.split() for line in
    (Path(__file__).resolve().parents[2] / "data/secondary/cubes.txt").read_text().splitlines()
)
WCS_KEYS = ("CTYPE", "CRVAL", "CRPIX", "CD1_", "CD2_", "A_", "B_", "AP_", "BP_", "EQUINOX", "RADESYS", "WCSAXES")


def read(key, start, stop):
    request = urllib.request.Request(ROOT + key, headers={"Range": f"bytes={start}-{stop - 1}"})
    for attempt in range(4):
        try:
            with urllib.request.urlopen(request, timeout=180) as r:
                payload, head = r.read(), dict(r.headers)
            if len(payload) == min(stop, int(head["Content-Range"].split("/")[1])) - start:
                return payload, head
        except OSError:
            if attempt == 3:
                raise
            time.sleep(10)
    raise OSError(f"Short read from {key}")


def open_cube(key):
    """Return the image shape, data offset, frame table and file identity of a cube."""
    payload, head = read(key, 0, 2880 * 12)
    if head["ETag"].strip('"') != ETAGS[key]:
        raise ValueError(f"{key} changed since the archived measurement")
    offset, shape = 0, None
    while shape is None:
        stop = offset
        while b"END" + b" " * 77 not in payload[stop : stop + 2880]:
            stop += 2880
        h = fits.Header.fromstring(payload[offset : stop + 2880].decode("ascii"))
        offset = stop + 2880
        if h["NAXIS"]:
            shape = tuple(h[f"NAXIS{i}"] for i in range(h["NAXIS"], 0, -1))
    if h["BITPIX"] != -32 or shape[:2] != (2078, 2136):
        raise ValueError(f"Unexpected cube layout in {key}")
    table = offset + -(-4 * int(np.prod(shape, dtype=np.int64)) // 2880) * 2880
    size = int(head["Content-Range"].split("/")[1])
    primary = fits.PrimaryHDU().header.tostring().encode("ascii")
    with fits.open(io.BytesIO(primary + read(key, table, size)[0])) as hdus:
        frames = hdus[1].data.copy()
    return shape, offset, frames, head["ETag"].strip('"'), head["Last-Modified"]


def stamp(key, shape, offset, col, row):
    _, width, count, planes = shape
    out = np.empty((2 * HALF + 1, 2 * HALF + 1, count), np.float32)
    for i, y in enumerate(range(row - HALF, row + HALF + 1)):
        start = offset + 4 * planes * count * (y * width + col - HALF)
        raw = read(key, start, start + 4 * planes * count * (2 * HALF + 1))[0]
        out[i] = np.frombuffer(raw, ">f4").reshape(-1, count, planes)[..., 0]
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    out = parser.parse_args().output
    out.mkdir(parents=True, exist_ok=True)
    for sector, ccd in CCD.items():
        path = out / f"stamp_s{sector:04d}.npz"
        if path.exists():
            continue
        names = {
            "spoc": f"tess-s{sector:04d}-4-{ccd}-cube.fits",
            "tica": f"tica/tica-s{sector:04d}-4-{ccd}-cube.fits",
        }
        cubes = {k: open_cube(v) for k, v in names.items()}
        t = cubes["spoc"][2]
        start, stop, bary = (np.asarray(t[k], float) for k in ("TSTART", "TSTOP", "BARYCORR"))
        mid = (start + stop) / 2
        # TICA headers give spacecraft time. Match each frame to its SPOC counterpart.
        tica = np.asarray(cubes["tica"][2]["MIDTJD"], float)
        order = np.abs(tica[None] - (mid - bary)[:, None]).argmin(1)
        gap = np.abs(tica[order] - (mid - bary)) * 86400
        # Some frames lack a WCS. Use the good frame closest to the middle of the sector.
        good = (np.asarray(t["DQUALITY"]) == 0) & np.char.startswith(np.asarray(t["CTYPE1"], str), "RA")
        row = t[np.where(good)[0][np.abs(mid[good] - np.median(mid[good])).argmin()]]
        h = fits.Header()
        for k in t.columns.names:
            if k.startswith(WCS_KEYS) and not k.endswith("P") and str(row[k]) not in ("", "nan"):
                h[k] = row[k].item() if hasattr(row[k], "item") else row[k]
        x, y = (int(round(float(v))) for v in WCS(h).all_world2pix(RA, DEC, 0))
        if not (44 + HALF <= x < 2092 - HALF and HALF <= y < 2048 - HALF):
            raise ValueError(f"Target is off the science pixels in sector {sector}")
        pixels = {k: stamp(names[k], c[0], c[1], x, y) for k, c in cubes.items()}
        np.savez_compressed(
            path, time=mid, quality=np.asarray(t["DQUALITY"], int),
            spoc=pixels["spoc"], tica=pixels["tica"][..., order], tica_gap_s=gap,
            corner=(x - HALF, y - HALF), header=h.tostring(),
            source=[f"{names[k]} {c[3]} {c[4]}" for k, c in cubes.items()],
        )
        print(sector, "frames", len(mid), [len(c[2]) for c in cubes.values()], "corner", x - HALF, y - HALF,
              "good", int((np.asarray(t["DQUALITY"], int) == 0).sum()), "max frame offset (s) %.1f" % np.nanmax(gap), flush=True)


if __name__ == "__main__":
    main()
