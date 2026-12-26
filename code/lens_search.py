"""Looks for the short kink that a planet leaves on the hill of a lens star.

    python lens_search.py KMT-2024-BLG-1967 [more names] [--start=10523.6,20,0.09]

The program fits a plain hill, takes it out, and slides windows of 1.5 hours to 8 days over what is left. The strongest
stretch is cut out, the hill is fitted again without it, and the stretch is measured against the new hill. A stretch counts
when it is strong compared with the rest of the same curve, and better when several telescopes see it. The kink still
has to be modeled: lens_model.py asks whether two lens stars, or two far stars, explain it.

--start is a first guess at the hill: the day of its top (after 2450000), its width in days, and how close the two stars
came (in units of the lens ring). The network's page of the event has these numbers. Without them the program starts at the
highest smoothed point, and that can be a glitch.
"""

import sys, warnings
import numpy as np, pandas as pd
from lens_curves import errors, fit, load, project, pspl, resid

warnings.filterwarnings("ignore")
W = np.array([0.06, 0.12, 0.25, 0.5, 1.0, 2.0, 4.0])  # half-widths in days


def windows(t, r, w, k, nk, site):
    """top-hat matched filter on residual flux r with weights w. returns list over widths of (centers, z, chi2 excess)"""
    c0 = np.concatenate([[0], np.cumsum(w)])
    c1 = np.concatenate([[0], np.cumsum(w * r)])
    c2 = np.concatenate([[0], np.cumsum(w * r * r)])
    out = []
    for h in W:
        cen = np.arange(t[0], t[-1], h / 2)
        a = np.searchsorted(t, cen - h)
        b = np.searchsorted(t, cen + h)
        n = b - a
        ok = n >= 3
        cen, a, b, n = cen[ok], a[ok], b[ok], n[ok]
        sw = c0[b] - c0[a]
        s = c1[b] - c1[a]
        out.append((cen, s / np.sqrt(sw), (c2[b] - c2[a]) - n, n))
    return out


def one(ev, row=None, full=False):
    d = load(ev)
    if d is None:
        return None
    t, f, e0, k, nk = d["t"], d["f"], d["e"], d["k"], len(d["names"])
    if len(t) < 80:
        return None
    good = (d["fw"] < 12) & (d["sky"] < 40000)
    # wild single points: far from both the median of neighbors in the same file
    for j in range(nk):
        i = np.flatnonzero(k == j)
        if len(i) < 20:
            continue
        x = f[i]
        med = np.array([np.median(x[max(0, q - 3) : q + 4]) for q in range(len(i))])
        sc = 1.4826 * np.median(np.abs(x - med)) + e0[i]
        dv = x - med
        bad = np.flatnonzero(np.abs(dv) > 12 * sc)
        for (
            q
        ) in (
            bad
        ):  # keep it when another picture of the same telescope within 0.35 d jumps the same way (a sharp crossing), drop it when alone
            nb = [
                r
                for r in range(max(0, q - 6), min(len(i), q + 7))
                if r != q and abs(t[i[r]] - t[i[q]]) < 0.35 and dv[r] * dv[q] > 0 and abs(dv[r]) > 0.2 * abs(dv[q])
            ]
            if not nb:
                good[i[q]] = False
    ftot = np.clip(f + np.nanmedian(d["f0"]), 1, None)
    e = np.sqrt(e0**2 + (0.004 * ftot) ** 2)
    seeds = []
    if row is not None and np.isfinite(row["t_0"]) and np.isfinite(row.get("t_E", np.nan)):
        t0 = row["t_0"] - 50000
        seeds.append((t0, np.log(np.clip(row["t_E"], 0.3, 300)), np.log(np.clip(abs(row["u_0"]), 0.003, 2))))
    fs = pd.Series(f[good], index=t[good])
    sm = fs.rolling(9, center=True, min_periods=5).median()
    tp = float(sm.idxmax()) if len(sm.dropna()) else t.mean()
    for tE in (4, 15, 50):
        for u in (0.1, 0.6):
            seeds.append((tp, np.log(tE), np.log(u)))
    use = good.copy()
    b = fit(d, e, use, seeds)
    if b is None:
        return None
    mask = np.zeros(len(t), bool)
    hist = []
    for it in range(4):
        p = b[1]
        A = pspl(t, p[0], np.exp(p[1]), np.exp(p[2]))
        fs_, fb = project(A[use], f[use], 1 / e[use] ** 2, k[use], nk)
        z = resid(A, f, e, k, fs_, fb)
        g = errors(d, z, use & good)
        e = np.sqrt((e * g) ** 2)
        z = z / g
        # isolated outliers: far off and no neighbor (0.3 d, any telescope) on the same side
        far = np.flatnonzero((np.abs(z) > 4.5) & good)
        for i in far:
            lo, hi = np.searchsorted(t, t[i] - 0.3), np.searchsorted(t, t[i] + 0.3)
            q = np.r_[lo:i, i + 1 : hi]
            q = q[good[q]]
            if len(q) == 0 or (np.sign(z[q]) * np.sign(z[i]) * (np.abs(z[q]) > 2)).sum() <= 0:
                good[i] = False
        use = good & ~mask
        r = z * e
        w = 1 / e**2
        m = good
        W_ = windows(t[m], r[m], w[m], k[m], nk, None)
        best = None
        beta = []
        out_ev = lambda c: np.abs(c - p[0]) > 2.5 * np.exp(p[1])
        alls = []
        for h, (c, s, x, n) in zip(W, W_):
            o = out_ev(c)
            bt = max(1.0, 1.4826 * np.median(np.abs(s[o]))) if o.sum() > 40 else max(1.0, 1.4826 * np.median(np.abs(s)))
            bt = min(bt, 4.0)
            beta.append(bt)
            near = np.abs(c - p[0]) <= max(min(3.2 * np.exp(p[1]), 60.0), 1.0)
            if near.sum() == 0:
                continue
            c, s, x, n = c[near], s[near], x[near], n[near]
            alls.append((h, c, s, bt))
            i = np.argmax(np.abs(s) / bt)
            v = (abs(s[i]) / bt, h, c[i], s[i], x[i], n[i])
            if best is None or v[0] > best[0]:
                best = v
        if best is None:
            return None
        hist.append((p.copy(), b[0], best))
        if it == 3:
            break
        # leave the best stretch out and fit again (from the same and from the first seeds)
        if best and best[0] > 6 and best[1] <= 2:
            mask = np.abs(t - best[2]) < best[1] * 1.3
        use = good & ~mask
        b2 = fit(d, e, use, [p] + seeds[:3])
        if b2:
            b = b2
    p, _, best = hist[-1]
    h, c = best[1], best[2]
    inw = (np.abs(t - c) < h * 1.3) & good
    nin = inw.sum()
    rest = good & ~inw
    chi_rest = float((z[rest] ** 2).sum() / max(1, rest.sum()))
    chi_in = float((z[inw] ** 2).sum() - nin)
    sites = {}
    for j, nme in enumerate(d["names"]):
        q = inw & (k == j)
        if q.sum() >= 2:
            sites[nme] = round(float((z[q]).sum() / np.sqrt(q.sum())), 1)
    nights = np.unique(np.floor(t[inw] - 0.0)).size
    # how wild is the curve elsewhere
    wild = 0
    for hh, (cc, s, x, n), bt in zip(W, W_, beta):
        if hh in (0.5, 2.0):
            q = np.abs(cc - c) > max(3 * h, 2)
            wild = max(wild, float(np.percentile(np.abs(s[q]), 98)) if q.sum() > 20 else 0)
    res = dict(
        event=ev,
        t0=round(float(p[0]), 3),
        tE=round(float(np.exp(p[1])), 2),
        u0=round(float(np.exp(p[2])), 4),
        fs=float(np.median(fs_)),
        n=int(good.sum()),
        znorm=round(float(best[0]), 1),
        z=round(float(best[3]), 1),
        half=float(h),
        tk=round(float(c), 3),
        chi=round(chi_in, 0),
        nin=int(nin),
        nights=int(nights),
        sites=sites,
        wild=round(wild, 1),
        chirest=round(chi_rest, 2),
        tau=round(float((c - p[0]) / np.exp(p[1])), 2),
    )
    A = pspl(np.array([c]), p[0], np.exp(p[1]), np.exp(p[2]))[0]
    res["Ak"] = round(float(A), 2)
    amp = (z[inw] * e[inw] * (1 / e[inw] ** 2)).sum() / (1 / e[inw] ** 2).sum() if nin else 0
    res["amp"] = round(float(amp / max(np.median(fs_), 1e-9) / A), 4)
    more = []
    cand = sorted(
        (
            (abs(v) / bt, h2, c2, v)
            for h2, cc, ss, bt in alls
            for c2, v in zip(cc[np.abs(ss) / bt > 4.5], ss[np.abs(ss) / bt > 4.5])
        ),
        reverse=True,
    )
    taken = [(c, h)]
    for v in cand:
        if all(abs(v[2] - a) > 1.2 * (v[1] + b) for a, b in taken):
            taken.append((v[2], v[1]))
            more.append([round(float(v[2]), 2), round(float(v[1]), 2), round(float(v[3]), 1)])
            if len(more) == 4:
                break
    res["more"] = more
    res["tel"] = "".join(sorted({n[3] for n, v in sites.items() if abs(v) > 3 and v * best[3] > 0}))
    if full:
        return res, dict(d=d, e=e, z=z, good=good, p=p, fs=fs_, fb=fb, mask=mask)
    return res


if __name__ == "__main__":
    start = [[float(v) for v in a[8:].split(",")] for a in sys.argv[1:] if a.startswith("--start=")]
    guess = dict(t_0=start[0][0] + 50000, t_E=start[0][1], u_0=start[0][2]) if start else None
    for name in [a for a in sys.argv[1:] if not a.startswith("--")]:
        r = one(name, guess)
        if r is None:
            print(name, "no usable light")
            continue
        print(name, "hill: middle %.2f, width %.1f days, closeness %.3f" % (r["t0"], r["tE"], r["u0"]))
        print(
            "   strongest stretch at %.2f, half width %.2f days, strength %.1f, %d points on %d nights, telescopes %s"
            % (r["tk"], r["half"], r["znorm"], r["nin"], r["nights"], r["tel"] or "none alone")
        )
        print("   others:", r["more"])
