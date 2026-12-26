"""Measures how bright one faint dot is in every color of the SPHEREx satellite.

SPHEREx pixels are 6 arcseconds wide, so the light of neighbors spills over. For every small picture the program puts the
satellite's own blur at the place of the target and at the places of all listed neighbors (moved along with their
motion), adds a sloping background, and solves for all brightnesses at once. fitplace() returns one row for each picture: wavelength, width,
flux and error in microjansky, date, detector, place on the detector, warnings, and the misfit in the core.
setgrid() sets the size of the pictures. BLUR must hold one file for each of the six detectors with the blur at a grid of places (epsf, xc, yc)
and a coarse map of wavelength and width (Y, X, V), made from NASA's calibration files. compare_spectra.py takes over from here.
"""

import os
import numpy as np
from scipy.interpolate import RegularGridInterpolator as RGI
from scipy.ndimage import map_coordinates, spline_filter

# ---------------------------------------------------------------- settings
BLUR = os.environ.get("SPHEREX_BLUR", "spherex_blur")  # folder with d1.npz to d6.npz
CAL = {}
for d in range(1, 7):
    z = np.load(os.path.join(BLUR, "d%d.npz" % d))
    V = z["V"]
    CAL[d] = dict(
        xc=z["xc"],
        yc=z["yc"],
        sp=[None] * len(z["xc"]),
        ep=z["epsf"],
        w=RGI((z["Y"], z["X"]), V[..., 0], bounds_error=False, fill_value=None),
        b=RGI((z["Y"], z["X"]), V[..., 1], bounds_error=False, fill_value=None),
    )
BAD = sum(1 << b for b in (0, 1, 2, 6, 9, 10, 11, 15, 17, 19, 25, 26, 27))
GH = sum(1 << b for b in (20, 22, 23, 24))
HALO = 1 << 28
DIC = 1 << 7


def psfsp(d, x, y):
    c = CAL[d]
    i = int(np.argmin((c["xc"] - x) ** 2 + (c["yc"] - y) ** 2))
    if c["sp"][i] is None:
        c["sp"][i] = spline_filter(np.pad(c["ep"][i], 2), order=3)
    return c["sp"][i]


def psf(sp, dx, dy):
    return (
        25
        * map_coordinates(
            sp,
            [np.clip(dy * 5 + 18, -1, 37.5), np.clip(dx * 5 + 18, -1, 37.5)],
            order=3,
            prefilter=False,
            mode="constant",
            cval=0.0,
        )
        * ((np.abs(dx) < 3.2) & (np.abs(dy) < 3.2))
    )


C0 = 18


def setgrid(n):
    global YY, XX, C0
    C0 = (n - 1) // 2
    YY, XX = np.mgrid[:n, :n].astype(float)


setgrid(37)


def fitplace(z, srcs, main, R=8.0, extra=0.03, shift=(0, 0), off=(0, 0), order=1):
    """z: npz dict. srcs: list of neighbor offsets fn(mjd)->(dE,dN) arcsec relative to the tracked place. main: fn for the measured source.
    returns arrays per picture"""
    if z["im"].shape[1] != 2 * C0 + 1:
        setgrid(z["im"].shape[1])
    out = []
    for i in range(len(z["mjd"])):
        d = int(z["det"][i])
        J = z["J"][i]
        m = float(z["mjd"][i])
        x0 = z["x0"][i] - z["ix"][i] + C0
        y0 = z["y0"][i] - z["iy"][i] + C0
        e, n = main(m)
        e += shift[0]
        n += shift[1]
        xs, ys = x0 + J[0, 0] * e + J[0, 1] * n, y0 + J[1, 0] * e + J[1, 1] * n
        gx, gy = xs + z["ix"][i] - C0, ys + z["iy"][i] - C0
        if not (2 < gx < 2037 and 2 < gy < 2037):
            continue
        r2 = (XX - xs) ** 2 + (YY - ys) ** 2
        im = z["im"][i]
        fg = z["fg"][i]
        good = (r2 < R * R) & np.isfinite(im) & (fg >= 0) & ((fg & BAD) == 0)
        core = r2 < 1.6**2
        ncore = int((core).sum())
        gcore = int((core & good).sum())
        if good.sum() < 60 or gcore < 0.7 * ncore:
            continue
        sp = psfsp(d, gx, gy)
        cols = [psf(sp, XX[good] - xs, YY[good] - ys)]
        for f in srcs:
            ee, nn = f(m)
            xx = x0 + J[0, 0] * ee + J[0, 1] * nn
            yy = y0 + J[1, 0] * ee + J[1, 1] * nn
            if (xx - xs) ** 2 + (yy - ys) ** 2 < (R + 2.0) ** 2:
                cols.append(psf(sp, XX[good] - xx, YY[good] - yy))
        ns = len(cols)
        u = (XX[good] - xs) / R
        v = (YY[good] - ys) / R
        cols += [np.ones(good.sum())] + ([u, v] if order >= 1 else []) + ([u * v, u * u, v * v] if order >= 2 else [])
        A = np.array(cols).T
        keep = np.abs(A[:, :ns]).sum(0) > 0.15
        keep[0] = True
        A = A[:, np.r_[keep, np.ones(A.shape[1] - ns, bool)]]
        ns = int(keep.sum())
        yv = im[good].astype(float)
        w = np.ones(len(yv))
        s = None
        for it in range(4):
            N = (A * w[:, None]).T @ A
            N[np.diag_indices_from(N)] += 1e-9
            c = np.linalg.solve(N, (A * w[:, None]).T @ yv)
            r = yv - A @ c
            g = w > 0
            s = 1.4826 * np.median(np.abs(r[g] - np.median(r[g])))
            s = max(s, 1e-6)
            src = np.abs(A[:, :ns] * c[:ns]).sum(1)
            sig = np.sqrt(s * s + (extra * src) ** 2)
            # clip only away from the core of the measured source
            w = np.where((np.abs(r) > 4.5 * sig) & (A[:, 0] < 0.03), 0.0, (s / sig) ** 2)
        C = np.linalg.inv((A * w[:, None]).T @ A + 1e-12 * np.eye(A.shape[1]))
        dof = max(5, (w > 0).sum() - A.shape[1])
        rms = np.sqrt((w * r * r).sum() / dof)
        k = float(z["om"][i]) * 23.50443
        lam = float(CAL[d]["w"]((gy + 1, gx + 1)))
        bw = float(CAL[d]["b"]((gy + 1, gx + 1)))
        ghost = int(((fg & GH) != 0)[core].any())
        halo = int(((fg & HALO) != 0)[core].any())
        dic = int(((fg & DIC) != 0)[core].any())
        res0 = r[A[:, 0] > 0.08]
        chi = float((res0**2).mean() / rms**2) if len(res0) else np.nan
        out.append((lam, bw, c[0] * k, np.sqrt(C[0, 0]) * rms * k, m, d, gx, gy, ghost, halo, dic, chi, ns, c[ns]))
    return np.array(out)


def neigh_fns(p, rows, skip=2.0, w1max=99):
    """neighbors as offsets from the moving place"""
    o = []
    info = []
    cd = np.cos(np.radians(p["dec"]))
    for r in rows:
        ra, dec = float(r["ra"]), float(r["dec"])
        w1 = float(r["w1mpro"] or 99)
        e = (ra - p["ra"]) * 3600 * cd
        n = (dec - p["dec"]) * 3600  # static neighbor vs place position at p.ep

        def f(m, e=e, n=n):
            t = (m - p["ep"]) / 365.25
            return e - p["pmra"] * t, n - p["pmdec"] * t

        e1, n1 = f(57170.0)
        if np.hypot(e1, n1) < skip or w1 > w1max:
            continue
        o.append(f)
        info.append((np.hypot(e1, n1), w1, e1, n1))
    return o, info
