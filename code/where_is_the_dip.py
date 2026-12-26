"""Which star dims? Finds the place on the sky where the light goes missing during a dip.

    python where_is_the_dip.py 55655482 101.31457 61.49233 --lap 3.9598597 --t0 2458843.82618 --hours 2.66 --sectors 20,60

One TESS pixel is 21 arcseconds wide, so a star next door can fake a dip. The program cuts a patch of 13 x 13 pixels
around the star out of NASA's raw picture stacks (only a few megabytes of each huge file are read), subtracts the
pictures taken during a dip from those before and after, and fits a round blob to what is left. The blob is the star that
dims. Its distance from the target is printed for every dip and for all dips together. Compare it with the places of the
neighbors in Gaia's catalog.

Needs numpy, scipy and astropy, and tess-point to look up sectors. Downloads are kept.
"""

import argparse
import concurrent.futures as futures
import os
import re
import time
import urllib.error
import urllib.request
import warnings

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.optimize import least_squares

warnings.filterwarnings("ignore")

# ---------------------------------------------------------------- settings
DATA = os.environ.get("PLANET_DATA", "tess_data")  # folder for the downloads
STACKS = "https://stpubdata.s3.us-east-1.amazonaws.com/tess/public/mast/"
HALF = 6  # the patch reaches 6 pixels to each side
PIXEL = 21.0  # arcseconds
RECORD = 2880  # size of a block in a FITS file
TYPES = {"D": ">f8", "E": ">f4", "J": ">i4", "I": ">i2", "K": ">i8"}
KEEP = r"(CTYPE|CRVAL|CRPIX|CD\d|CDELT|CUNIT|WCSAX|A_|B_|AP_|BP_|RADESYS|EQUINOX|LONPOLE|LATPOLE|PC\d)"


# ---------------------------------------------------------------- pieces of the big files
def piece(name, first, last, tries=6):
    """Bytes first to last of one file, and the size line of the server."""
    for k in range(tries):
        try:
            ask = urllib.request.Request(
                STACKS + name, headers={"User-Agent": "research-script", "Range": f"bytes={first}-{last}"}
            )
            r = urllib.request.urlopen(ask, timeout=60)
            body = r.read()
            if len(body) == last - first + 1 or k == tries - 1:
                return body, r.headers.get("Content-Range")
        except urllib.error.HTTPError as e:
            if e.code in (403, 404, 416):
                raise
        except Exception:
            pass
        time.sleep(1 + 2 * k)
    raise IOError(name)


def header(buf, start):
    """One FITS header and the place where its data begin."""
    end = buf.find(b"END" + b" " * 77, start)
    return fits.Header.fromstring(buf[start : end + 80].decode("latin1")), ((end + 79) // RECORD + 1) * RECORD


def table(name):
    """Shape of a picture stack, start of its data, and the table with times, quality and the map of the sky."""
    path = os.path.join(DATA, name.replace(".fits", "_tab.npz"))
    top, size = piece(name, 0, 57599)
    size = int(size.split("/")[-1])
    _, a = header(top, 0)
    h, data = header(top, a)
    n = [h[f"NAXIS{i}"] for i in (1, 2, 3, 4)]
    if os.path.exists(path):
        return n, data, np.load(path, allow_pickle=True)["T"].item()
    length = abs(h["BITPIX"]) // 8 * n[0] * n[1] * n[2] * n[3]
    tail = data + ((length - 1) // RECORD + 1) * RECORD
    h2, start = header(piece(name, tail, min(size, tail + 400000) - 1)[0], 0)
    rows, width = h2["NAXIS2"], h2["NAXIS1"]
    first, end = tail + start, tail + start + rows * width
    with futures.ThreadPoolExecutor(6) as pool:
        raw = b"".join(pool.map(lambda a: piece(name, a, min(end, a + 4000000) - 1)[0], range(first, end, 4000000)))
    kinds = []
    for i in range(1, h2["TFIELDS"] + 1):
        count, letter = re.match(r"(\d*)([A-Z])", h2[f"TFORM{i}"].strip()).groups()
        count = int(count or 1)
        if letter == "A":
            kinds.append((h2[f"TTYPE{i}"], f"S{count}"))
        else:
            one = "S1" if letter == "L" else TYPES[letter]
            kinds.append((h2[f"TTYPE{i}"], one) if count == 1 else (h2[f"TTYPE{i}"], one, (count,)))
    rec = np.frombuffer(raw, dtype=np.dtype(kinds))
    out = {k: np.array(rec[k]) for k in rec.dtype.names if k in ("TSTART", "TSTOP", "BARYCORR", "DQUALITY")}
    good = [i for i in range(len(rec)) if np.isfinite(rec["CRVAL1"][i]) and rec["CRVAL1"][i] != 0]
    mid = min(good, key=lambda i: abs(i - len(rec) // 2)) if good else len(rec) // 2
    sky = [k for k in rec.dtype.names if re.match(KEEP, k)]
    out["wcs"] = {k: rec[k][mid].decode().strip() if rec[k].dtype.kind == "S" else rec[k][mid].item() for k in sky}
    os.makedirs(DATA, exist_ok=True)
    np.savez(path, T=out)
    return n, data, out


def sky_map(words, nx=2136, ny=2078):
    h = fits.Header()
    for k, v in words.items():
        try:
            h[k] = v
        except Exception:
            pass
    h["NAXIS"], h["NAXIS1"], h["NAXIS2"] = 2, nx, ny
    return WCS(h)


def stack_name(s, camera, chip):
    return f"tess-s{s:04d}-{camera}-{chip}-cube.fits"


def cut(tic, ra, dec, s, camera, chip):
    """The patch around the star in one sector: file with times t, pictures f, quality q, place of the star x, y."""
    path = os.path.join(DATA, f"{tic}_s{s}.npz")
    if os.path.exists(path):
        return path
    name = stack_name(s, camera, chip)
    n, data, tab = table(name)
    x, y = sky_map(tab["wcs"], n[2], n[3]).all_world2pix([[ra, dec]], 0)[0]
    c0, r0 = max(0, int(round(x)) - HALF), max(0, int(round(y)) - HALF)
    nc, nr = min(2 * HALF + 1, n[2] - c0), min(2 * HALF + 1, n[3] - r0)
    size = n[0] * 4 * n[1]  # bytes that belong to one pixel

    def row(r):
        a = data + (r * n[2] + c0) * size
        b = piece(name, a, a + nc * size - 1)[0]
        return np.frombuffer(b, ">f4").reshape(nc, n[1], n[0])[:, :, 0].astype("f4")

    with futures.ThreadPoolExecutor(6) as pool:
        f = np.moveaxis(np.stack(list(pool.map(row, range(r0, r0 + nr))), 0), 2, 0)
    t = (np.asarray(tab["TSTART"], float) + np.asarray(tab["TSTOP"], float)) / 2
    np.savez_compressed(path, t=t, f=f, q=np.asarray(tab["DQUALITY"]), x=x - c0, y=y - r0, cam=camera, ccd=chip)
    return path


def sectors_of(ra, dec):
    """Sector, camera and chip of every sector that saw the place (tess-point)."""
    from tess_stars2px import tess_stars2px_function_entry as look

    r = look(1, ra, dec)
    return [(int(s), int(c), int(k)) for s, c, k in zip(r[3], r[4], r[5]) if 0 < s < 400]


# ---------------------------------------------------------------- the measurement
def pictures(path):
    """Good pictures with a sloping sky taken out, their times, the sky level, and the star's place."""
    z = np.load(path)
    f, t = z["f"].astype(float), z["t"]
    x0, y0 = float(z["x"]), float(z["y"])
    ny, nx = f.shape[1:]
    yy, xx = np.mgrid[:ny, :nx]
    ok = np.isfinite(f).all((1, 2)) & (z["q"] == 0) & (np.nansum(f, (1, 2)) > 0) & np.isfinite(t) & (t > 0)
    f, t = f[ok], t[ok]
    typical = np.median(f[:: max(1, len(f) // 400)], 0)
    far = np.hypot(xx - x0, yy - y0) > 3.5
    sky = far & (typical < np.percentile(typical[far], 45))
    plane = np.c_[np.ones(sky.sum()), xx[sky] - x0, yy[sky] - y0]
    c = np.linalg.lstsq(plane, f[:, sky].T, rcond=None)[0]
    level = c[0][:, None, None] + c[1][:, None, None] * (xx - x0) + c[2][:, None, None] * (yy - y0)
    return t, f - level, c[0], x0, y0


def blob(picture, error, x0, y0, reach=2.6):
    """Center of a round blob near x0, y0 on a flat ground: x, y and their errors (pixels)."""
    ny, nx = picture.shape
    yy, xx = np.mgrid[:ny, :nx]
    m = np.hypot(xx - x0, yy - y0) < reach
    d, e = picture[m] / error[m], error[m]

    def miss(p):
        g = np.exp(-0.5 * ((xx[m] - p[0]) ** 2 + (yy[m] - p[1]) ** 2) / p[2] ** 2)
        a = np.c_[g, np.ones(m.sum())] / e[:, None]
        return d - a @ np.linalg.lstsq(a, d, rcond=None)[0]

    low, high = [x0 - 2, y0 - 2, 0.45], [x0 + 2, y0 + 2, 1.6]
    b = least_squares(miss, [x0, y0, 0.8], bounds=(low, high), x_scale=[0.1, 0.1, 0.1])
    c = np.linalg.pinv(b.jac.T @ b.jac) * max(1, 2 * b.cost / max(m.sum() - 5, 1))
    return b.x[0], b.x[1], np.sqrt(c[0, 0]), np.sqrt(c[1, 1])


def one_dip(path, ra, dec, middle, length):
    """Offset of the missing light from the star's own image, in arcseconds east and north, and its error."""
    t, f, level, x0, y0 = pictures(path)
    during = np.abs(t - middle) < 0.36 * length
    around = (np.abs(t - middle) > 0.62 * length) & (np.abs(t - middle) < 1.6 * length)
    if during.sum() < 3 or around.sum() < 6:
        return None
    ny, nx = f.shape[1:]
    line = np.c_[np.ones(around.sum()), t[around] - middle]
    flat = f[around].reshape(around.sum(), -1)
    c = np.linalg.lstsq(line, flat, rcond=None)[0]
    noise = 1.4826 * np.median(np.abs(flat - line @ c), 0) * np.sqrt(1 / during.sum() + 1 / around.sum())
    lost = c[0] + c[1] * (t[during] - middle).mean() - f[during].reshape(during.sum(), -1).mean(0)
    star = c[0].reshape(ny, nx)
    x, y, ex, ey = blob(lost.reshape(ny, nx), noise.reshape(ny, nx) + 1e-6, x0, y0)
    u, v, _, _ = blob(star, np.sqrt(np.abs(star) + level.mean()) / 3 + 1, x0, y0, 1.9)
    z = np.load(path)
    s = int(re.search(r"_s(\d+)\.npz$", path).group(1))
    words = np.load(
        os.path.join(DATA, stack_name(s, int(z["cam"]), int(z["ccd"])).replace(".fits", "_tab.npz")), allow_pickle=True
    )["T"].item()["wcs"]
    w = sky_map(words)
    place = w.all_world2pix([[ra, dec]], 0)[0]

    def sky(a, b):
        p = w.all_pix2world([[a + place[0] - x0, b + place[1] - y0]], 0)[0]
        return np.array([(p[0] - ra) * np.cos(np.radians(dec)), p[1] - dec]) * 3600

    return sky(x, y) - sky(u, v), PIXEL * np.hypot(ex, ey) / np.sqrt(2)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("tic", type=int, help="number of the star in the TESS list")
    p.add_argument("ra", type=float, help="degrees")
    p.add_argument("dec", type=float, help="degrees")
    p.add_argument("--lap", type=float, help="days between two dips; leave out for a single dip")
    p.add_argument("--t0", type=float, required=True, help="middle of one dip (BJD)")
    p.add_argument("--hours", type=float, required=True, help="length of a dip")
    p.add_argument("--sectors", help="for example 20,60; without it, every sector that saw the star")
    a = p.parse_args()
    t0, length = a.t0 - 2457000, a.hours / 24
    want = [int(s) for s in a.sectors.split(",")] if a.sectors else None
    if want and all(os.path.exists(os.path.join(DATA, f"{a.tic}_s{s}.npz")) for s in want):
        files = [os.path.join(DATA, f"{a.tic}_s{s}.npz") for s in want]
    else:
        files = [cut(a.tic, a.ra, a.dec, *s) for s in sectors_of(a.ra, a.dec) if not want or s[0] in want]
    off, err = [], []
    print("sector file        middle (BJD)     arcsec east  north   error")
    for path in files:
        t = np.load(path)["t"]
        t = t[t > 0]
        turns = range(int((t.min() - t0) / a.lap) - 1, int((t.max() - t0) / a.lap) + 2) if a.lap else [0]
        for n in turns:
            middle = t0 + (n * a.lap if a.lap else 0)
            if not t.min() < middle < t.max():
                continue
            r = one_dip(path, a.ra, a.dec, middle, length)
            if r is None:
                continue
            print("%-18s %.3f      %7.1f %7.1f %7.1f" % (os.path.basename(path), middle + 2457000, *r[0], r[1]))
            off.append(r[0])
            err.append(max(r[1], 0.8))
    if not off:
        print("no dip in these sectors")
        return
    off, err, seen = np.array(off), np.array(err), len(off)
    if seen > 2:  # with three dips or more, one that lies far from the middle of the others is left out
        near = np.hypot(*(off - np.median(off, 0)).T) < max(6.0, 4 * np.median(err))
        off, err = off[near], err[near]
    w = 1 / err**2
    m = (off * w[:, None]).sum(0) / w.sum()
    e = 1 / np.sqrt(w.sum())
    if len(off) > 1:
        e = max(e, off.std(0).mean() / np.sqrt(len(off) - 1))
    print(f"{len(off)} of {seen} dips: {m[0]:.1f} east, {m[1]:.1f} north, {np.hypot(*m):.1f} arcsec away, error {e:.1f}")


if __name__ == "__main__":
    main()
