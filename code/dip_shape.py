"""Shape of a dip: how wide is the body, how long does it take, does it graze the star?

    python dip_shape.py 279475245 --dips 1460.75 --depth 15000 --teff 5600 [--sectors 5]

A dark disc crosses a star that is dimmer at its edge. For a ladder of chords (0 = across the middle, 1 = at the edge)
the program fits the size ratio, the length and the middle of every dip, together with a bent background. The chi-square
of each rung tells which chords are allowed. A pair of stars that graze each other ends up at the top of the ladder, a
V shape with no flat bottom. Times are BJD - 2457000. The light comes from tess_light.py.
"""

import argparse
import numpy as np, warnings
from scipy.optimize import least_squares
import tess_light

warnings.filterwarnings("ignore")
i = np.arange(240) + 0.5
R_ = np.sqrt(i / 240)
A_ = np.pi * (1 + 5**0.5) * i
PX, PY = R_ * np.cos(A_), R_ * np.sin(A_)


def ld(teff):
    """rough TESS-band limb darkening (Claret 2017 tables, solar gravity, read by eye to 0.03)"""
    x = np.array([4000, 4500, 5000, 5500, 6000, 6500, 7000])
    return np.interp(teff, x, [0.42, 0.42, 0.37, 0.32, 0.27, 0.24, 0.22]), np.interp(
        teff, x, [0.18, 0.19, 0.21, 0.23, 0.25, 0.27, 0.29]
    )


def model(t, t0, k, b, T14, u, ex, ns):
    """T14 days, constant speed chord"""
    o = (np.arange(ns) + 0.5) / ns - 0.5
    tt = (t[:, None] + o[None, :] * ex - t0).ravel()
    L = np.sqrt(max((1 + k) ** 2 - b * b, 1e-6))
    x = tt / (T14 / 2) * L
    out = np.zeros(len(x))
    near = np.abs(x) <= L * 1.001
    if near.any():
        X = x[near][:, None] + k * PX[None, :]
        Y = b + k * PY[None, :]
        r2 = X * X + Y * Y
        mu = np.sqrt(np.clip(1 - r2, 0, 1))
        I = np.where(r2 < 1, 1 - u[0] * (1 - mu) - u[1] * (1 - mu) ** 2, 0)
        out[near] = k * k * I.mean(1) / (1 - u[0] / 3 - u[1] / 6)
    return 1 - out.reshape(-1, ns).mean(1)


def fit(keep, dep, u, bs=None, half=1.0, deg=2):
    """keep: from pieces(); dep: rough depth; u: darkening of the edge. Returns the ladder of chords and its best rung"""
    bs = np.r_[0, 0.2, 0.4, 0.5, 0.6, 0.7, 0.8, 0.85, 0.9, 0.95, 1.0] if bs is None else bs
    out = []

    def resid(p, b):
        k, T = p[0], p[1]
        r = []
        for j, (d, (x, y, c, s)) in enumerate(keep):
            m = model(x, d + p[2 + j], abs(k), b, T, u, c, 7 if c > 0.015 else 3)
            X = np.vander((x - d) / half, deg + 1) * m[:, None]
            w = np.ones(len(x))
            for _ in range(2):
                q = np.linalg.lstsq(X * w[:, None], y * w, rcond=None)[0]
                e = y - X @ q
                sd = 1.4826 * np.median(np.abs(e - np.median(e)))
                w = (np.abs(e) < 4.5 * sd).astype(float)
            e = np.where(np.abs(e) > 4.5 * sg[j], 4.5 * sg[j], e)
            r.append(e / sg[j])
        return np.concatenate(r)

    sg = [1.4826 * np.median(np.abs(np.diff(q[1]))) / np.sqrt(2) for d, q in keep]
    for b in bs:
        best = None
        for T0 in (0.2, 0.35, 0.55):
            try:
                z = least_squares(
                    resid,
                    np.r_[np.sqrt(dep), T0, np.zeros(len(keep))],
                    args=(b,),
                    x_scale=np.r_[0.01, 0.03, np.full(len(keep), 0.02)],
                    bounds=(np.r_[0.005, 0.05, np.full(len(keep), -0.25)], np.r_[0.9, 1.6, np.full(len(keep), 0.25)]),
                    max_nfev=60,
                )
            except Exception:
                continue
            if best is None or z.cost < best.cost:
                best = z
        if best is None:
            continue
        J = best.jac
        C = np.linalg.pinv(J.T @ J)
        er = np.sqrt(np.diag(C))
        out.append(
            dict(
                b=float(b),
                chi2=2 * best.cost,
                n=int(len(best.fun)),
                k=float(best.x[0]),
                ek=float(er[0]),
                T=float(best.x[1] * 24),
                eT=float(er[1] * 24),
                dt=[float(d + q) for (d, _), q in zip(keep, best.x[2:])],
                edt=[float(q) for q in er[2:]],
                dep=float(1 - model(np.array([0.0]), 0, best.x[0], b, best.x[1], u, 1e-4, 1)[0]),
            )
        )
    i = int(np.argmin([o["chi2"] for o in out]))
    red = max(1, out[i]["chi2"] / (out[i]["n"] - 5))
    for o in out:
        o["dchi"] = (o["chi2"] - out[i]["chi2"]) / red
    return dict(best=out[i], red=red, ladder=out)


def pieces(tic, dips, sectors, half):
    """the light within half days of every dip: list of (middle, (times, light, step, sector))"""
    out = []
    for s, (x, y, _, cad, _, _) in sorted(tess_light.load(tic, sectors).items()):
        for d in dips:
            g = np.abs(x - d) < half
            if g.sum() > 12:
                out.append((d, (x[g], y[g] / np.median(y[g]), cad, s)))
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("tic", type=int)
    p.add_argument("--dips", required=True, help="middles, commas between them")
    p.add_argument("--depth", type=float, required=True, help="parts per million")
    p.add_argument("--teff", type=float, default=5700, help="temperature of the star (K)")
    p.add_argument("--sectors", help="for example 5,61")
    a = p.parse_args()
    dips = [float(x) for x in a.dips.split(",")]
    sectors = [int(x) for x in a.sectors.split(",")] if a.sectors else tess_light.find_sectors(a.tic)
    keep = pieces(a.tic, dips, sectors, 1.0)
    if not keep:
        print("no light around these dips")
        return
    f = fit(keep, a.depth * 1e-6, ld(a.teff))
    b = f["best"]
    ok = [o for o in f["ladder"] if o["dchi"] < 4]
    print("chord   size ratio        hours           depth (ppm)  worse than the best by")
    for o in f["ladder"]:
        print(
            "%.2f    %.4f +- %.4f  %.2f +- %.2f   %6.0f       %.1f"
            % (o["b"], o["k"], o["ek"], o["T"], o["eT"], o["dep"] * 1e6, o["dchi"])
        )
    print(
        "allowed: chord %.2f to %.2f, size ratio %.4f to %.4f, best length %.2f hours"
        % (ok[0]["b"], ok[-1]["b"], min(o["k"] for o in ok), max(o["k"] for o in ok), b["T"])
    )
    print("middles:", ", ".join("%.4f +- %.4f" % (t, e) for t, e in zip(b["dt"], b["edt"])))


if __name__ == "__main__":
    main()
