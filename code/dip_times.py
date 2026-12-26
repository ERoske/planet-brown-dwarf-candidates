"""Does something unseen tug at a planet? Times every single dip of a star.

    python dip_times.py 283722336 clocks.csv times.csv

clocks.csv holds the known dips of the star with the columns name, lap (days), t0 (BJD - 2457000), hours, depth (share
of the light, 0.01 = 1%). The shape of the dip is learned from all dips together. Then it slides over the light to find
the middle of each one. If the star has several planets, the dips of the others are masked. The errors are honest ones:
the same dip is planted at quiet places of the same star and timed by the same code, and the error is stretched until it
covers the misses. times.csv lists for every dip its number, time, error, strength, and minutes early (-) or late (+).
"""

import csv, sys
import numpy as np
from scipy.ndimage import median_filter
import tess_light

_m = 12
_g = np.arange(-_m, _m + 1) / _m
_X, _Y = np.meshgrid(_g, _g)
_q = _X**2 + _Y**2 <= 1
_X = _X[_q]
_Y = _Y[_q]


def disc(k, u1=0.3, u2=0.25, nz=70, _c={}):
    k = round(float(k), 2)
    if k in _c:
        return _c[k]
    z = np.linspace(0, 1 + k, nz)
    r2 = (_X[None] * k + z[:, None]) ** 2 + (_Y[None] * k) ** 2
    mu = np.sqrt(np.clip(1 - r2, 0, 1))
    I = np.where(r2 < 1, 1 - u1 * (1 - mu) - u2 * (1 - mu) ** 2, 0).mean(1)
    _c[k] = (z, I)
    return _c[k]


def table(dur, b, k, cad, n=240):
    """dip shape (1 at the middle) against distance in days from the middle, smeared by one exposure"""
    z, I = disc(k)
    b = min(b, 1 + k - 0.02)
    xg = np.linspace(0, dur / 2 + cad / 2 + 1e-4, n)
    u = (np.arange(9) - 4) / 9 * cad
    h = (1 + k) ** 2 - b * b
    x = xg[:, None] + u[None]
    zz = np.sqrt(b * b + (2 * x / dur) ** 2 * h)
    s = np.interp(zz, z, I, right=0).mean(1)
    return xg, s / s[0] if s[0] > 0 else s


def tabs(dur, b, k):
    return {10: table(dur, b, k, 10 / 1440), 30: table(dur, b, k, 30 / 1440)}


def S_of(dx, c30, tb):
    a = np.abs(dx)
    if c30.all():
        return np.interp(a, *tb[30], right=0)
    if not c30.any():
        return np.interp(a, *tb[10], right=0)
    return np.where(
        c30[:, None] if a.ndim == 2 else c30, np.interp(a, *tb[30], right=0), np.interp(a, *tb[10], right=0)
    )


class Star:
    def __init__(s, tic, sectors):
        L = tess_light.load(tic, sectors)
        s.tic = tic
        s.sec = np.array(sorted(L))
        s.t = np.concatenate([L[x][0] for x in s.sec])
        s.f = np.concatenate([L[x][1] for x in s.sec]).astype(float)
        s.s = np.concatenate([np.full(len(L[x][0]), x) for x in s.sec])
        cad = {x: L[x][3] for x in s.sec}
        s.dump = np.zeros(0)
        s.cad = np.array([cad[x] for x in s.sec])
        s.c30 = np.zeros(len(s.t), bool)
        for x in s.sec:
            s.c30[s.s == x] = cad[x] > 0.015
        # clip up-spikes
        s.sig = {}
        keep = np.ones(len(s.t), bool)
        for x in s.sec:
            q = np.where(s.s == x)[0]
            f = s.f[q]
            d = f[1:-1] - 0.5 * (f[:-2] + f[2:])
            m = 1.4826 * np.median(np.abs(d - np.median(d))) / np.sqrt(1.5)
            s.sig[x] = max(m, 1e-5)
            keep[q[1:-1][d > 6 * np.sqrt(1.5) * s.sig[x]]] = False
        for a in ("t", "f", "s", "c30"):
            setattr(s, a, getattr(s, a)[keep])
        s.sg = np.array([s.sig[x] for x in s.sec])[np.searchsorted(s.sec, s.s)] if len(s.sec) else None

    def flatten(s, win):
        r = np.full(len(s.t), np.nan)
        b = np.r_[0, np.where((np.diff(s.t) > 0.3) | (np.diff(s.s) != 0))[0] + 1, len(s.t)]
        for a, e in zip(b[:-1], b[1:]):
            if e - a < 8:
                continue
            c = np.median(np.diff(s.t[a:e]))
            n = int(round(win / c)) | 1
            f = s.f[a:e]
            n = min(n, 2 * ((e - a) // 2) - 1)
            m = median_filter(f, size=max(n, 3), mode="reflect")
            r[a:e] = f / m - 1
        return r

    def boxsnr(s, r, w):
        g = np.isfinite(r)
        x = np.where(g, -r / s.sg**2, 0)
        W = np.where(g, 1 / s.sg**2, 0)
        cx = np.r_[0, np.cumsum(x)]
        cw = np.r_[0, np.cumsum(W)]
        a = np.searchsorted(s.t, s.t - w / 2)
        b = np.searchsorted(s.t, s.t + w / 2, side="right")
        sw = cw[b] - cw[a]
        return np.where(sw > 0, (cx[b] - cx[a]) / np.sqrt(np.maximum(sw, 1e-30)), 0), (cx[b] - cx[a]) / np.maximum(
            sw, 1e-30
        )


def wins(dur):
    return min(max(1.0 * dur, 0.12), 0.45)


def timeone(st, t, f, tc, dur, tb, dep, half, step, order=None, other=None, full=False, dprior=0.2):
    """slide the shape; returns time, error, strength, depth, chi2 per point, coverage numbers"""
    L = wins(dur)
    i, j = np.searchsorted(t, [tc - dur / 2 - L, tc + dur / 2 + L])
    if j - i < 8:
        return None
    x = t[i:j]
    y = f[i:j]
    c3 = st.c30[i:j]
    sg = st.sg[i:j]
    if other is not None:
        k = ~other[i:j]
        x, y, c3, sg = x[k], y[k], c3[k], sg[k]
        if len(x) < 8:
            return None
    md = np.median(y)
    y = y / md - 1
    sg = sg / md
    w = 1 / sg
    tg = tc + np.arange(-half, half + step / 2, step)
    S = S_of(x[:, None] - tg[None], c3, tb) * w[:, None]
    X = (x - tc) / (dur / 2 + L)
    y1 = y * w
    best = None
    for o in ((1, 2) if order is None else (order,)):
        if len(x) < o + 5:
            continue
        B = np.vstack([X**k for k in range(o + 1)]).T * w[:, None]
        Q, _ = np.linalg.qr(B)
        yy = y1 - Q @ (Q.T @ y1)
        SS = S - Q @ (Q.T @ S)
        ss = (SS**2).sum(0)
        sy = -(SS * yy[:, None]).sum(0)
        pr = 1 / (dprior * dep) ** 2
        a = (sy + dep * pr) / (ss + pr)
        c = (yy**2).sum() - 2 * a * sy + a * a * ss + (a - dep) ** 2 * pr
        m = int(np.argmin(c))
        bic = c[m] + (o + 1) * np.log(len(x))
        if best is None or bic < best[0]:
            best = (bic, o, c, m, a, ss)
    if best is None:
        return None
    _, o, c, m, a, ss = best
    n = len(x)
    sc = max(c[m] / max(n - o - 3, 3), 0.25)
    d = (c - c[m]) / sc
    if m in (0, len(tg) - 1):
        return dict(edge=True, tc=tg[m], a=a[m])
    # parabola through 3 points, error where the curve rises by 1
    p = (d[m - 1] - d[m + 1]) / (2 * (d[m - 1] - 2 * d[m] + d[m + 1])) if (d[m - 1] - 2 * d[m] + d[m + 1]) > 0 else 0
    tb_ = tg[m] + np.clip(p, -1, 1) * step
    lo = m
    while lo > 0 and d[lo] < 1:
        lo -= 1
    hi = m
    while hi < len(d) - 1 and d[hi] < 1:
        hi += 1
    tl = tg[lo] + (d[lo] - 1) / (d[lo] - d[lo + 1]) * step if d[lo] >= 1 else tg[0] - step
    th = tg[hi] - (d[hi] - 1) / (d[hi] - d[hi - 1]) * step if d[hi] >= 1 else tg[-1] + step
    e = (th - tl) / 2
    R = dict(
        tc=tb_,
        e=max(e, 2e-5),
        snr=a[m] * np.sqrt(ss[m] / sc),
        a=a[m],
        chi=c[m] / max(n - o - 3, 1),
        n=n,
        o=o,
        edge=False,
    )
    if full:
        R["prof"] = (tg, d)
    return R


def cover(st, t, tc, dur):
    """share of points present: in the dip, before, after; dump or gap near"""
    L = min(wins(dur), 0.25)
    i = np.searchsorted(st.t, tc)
    c = 10 / 1440 if not st.c30[min(i, len(st.t) - 1)] else 30 / 1440
    n = lambda a, b: (np.searchsorted(t, b) - np.searchsorted(t, a)) / max((b - a) / c, 1)
    ing = min(n(tc - 0.6 * dur, tc - 0.25 * dur), n(tc + 0.25 * dur, tc + 0.6 * dur))
    du = bool(np.any((st.dump > tc - dur / 2 - 0.05) & (st.dump < tc + dur / 2 + 0.05)))
    return n(tc - dur / 2, tc + dur / 2), n(tc - dur / 2 - L, tc - dur / 2), n(tc + dur / 2, tc + dur / 2 + L), ing, du


def fitline(n, t, e):
    w = 1 / e**2
    A = np.vstack([np.ones(len(n)), n]).T
    C = np.linalg.inv((A * w[:, None]).T @ A)
    p = C @ ((A * w[:, None]).T @ t)
    return p, C


def events(st, r, dur, dep):
    """every dip of about the right depth and length anywhere in the light, clock not used"""
    bx, am = st.boxsnr(r, 0.75 * dur)
    q = np.where((bx > 5) & (am > 0.42 * dep) & (am < 1.7 * dep))[0]
    q = q[np.argsort(-bx[q])]
    T = []
    B = []
    for i in q:
        if T and np.min(np.abs(np.array(T) - st.t[i])) < 1.2 * dur:
            continue
        c = cover(st, st.t, st.t[i], dur)
        if c[0] < 0.5 or max(c[1], c[2]) < 0.5:
            continue
        T.append(st.t[i])
        B.append(bx[i])
        if len(T) > 600:
            break
    o = np.argsort(T)
    return np.array(T)[o], np.array(B)[o]


def rephase(ev, w, P, T0, span, rng=0.012):
    """period near P that puts most free dips close to a straight clock: a narrow and a wide window, so wandering dips still count"""
    st_ = 0.006 * P * P / max(span, P)
    m = int(min(np.ceil(rng * P / st_), 2500))
    tr = P + np.arange(-m, m + 1) * st_
    g = np.arange(0, 1, 1 / 50)
    best = (-1, P, T0)
    tref = np.median(ev)

    def sc(p, t0):
        d = np.abs((ev - t0) / p - np.round((ev - t0) / p))
        return (w * (0.5 * np.exp(-0.5 * (d / 0.012) ** 2) + np.exp(-0.5 * (d / 0.05) ** 2))).sum(-1)

    c0 = max(sc(P, T0 + x * P) for x in np.arange(-0.03, 0.031, 0.01))
    for p in tr:
        ph = ((ev - tref) / p) % 1
        d = np.abs(ph[None] - g[:, None])
        d = np.minimum(d, 1 - d)
        s = (w * (0.5 * np.exp(-0.5 * (d / 0.012) ** 2) + np.exp(-0.5 * (d / 0.05) ** 2))).sum(1)
        i = int(np.argmax(s))
        v = s[i] - 0.25 * w.max() * abs(p / P - 1) / rng
        if v > best[0]:
            best = (v, p, tref + g[i] * p)
    return best[1], best[2], best[0], c0


def measure(st, P, T0, dur, dep, other=None, eP=1e-4, eT=0.01, passes=3, ninj=60, seed=1, verbose=False, W0=None):
    """all dips of one clock"""
    dur = float(np.clip(dur, 0.03, min(0.9, 0.35 * P)))
    k = np.sqrt(np.clip(dep, 1e-5, 0.09))
    b = 0.4
    dep = float(max(dep, 3e-5))
    t, f = st.t, st.f
    tm = t if other is None else t[~other]
    r = st.flatten(max(3.2 * dur, 0.8))
    if other is not None:
        r = np.where(other, np.nan, r)
    note = ""
    nev = 0
    for ps in range(passes):
        tb = tabs(dur, b, k)
        bx, _ = st.boxsnr(r, 0.75 * dur)
        expct = 0.85 * dep * np.sqrt(max(0.75 * dur * 144, 1)) / np.median(st.sg)
        strong = expct > 8
        evn = {}
        if strong:
            ev, ew = events(st, r, dur, dep)
            nev = len(ev)
            nexp = max(1, len(np.unique(np.round((t - T0) / P))))
            if ps == 0 and 4 <= len(ev) <= 3 * nexp + 6:
                sv = st.s[np.clip(np.searchsorted(t, ev), 0, len(t) - 1)]
                w = np.ones(len(ev))
                for q in np.unique(sv):
                    k_ = sv == q
                    w[k_] = min(1, (1.5 + np.ptp(t[st.s == q]) / P) / k_.sum()) ** 2
                P1, T1, R1, c0 = rephase(ev, w, P, T0, np.ptp(ev))
                if R1 - c0 > 1.5 and R1 > 0.5 * w.sum():
                    note = f"clock moved {P:.5f}->{P1:.5f}"
                    P, T0 = P1, T1
            for x, y in zip(ev, ew):
                n = int(np.round((x - T0) / P))
                d = abs(x - T0 - n * P)
                if d < 0.35 * P and (n not in evn or y - 6 * d / P > evn[n][1]):
                    evn[n] = (x, y - 6 * d / P)
        na, nb = int(np.floor((t[0] - T0) / P)) - 1, int(np.ceil((t[-1] - T0) / P)) + 1
        ns = np.arange(na, nb + 1)
        tp = T0 + ns * P
        i = np.searchsorted(t, tp - 0.5 * dur)
        j = np.searchsorted(t, tp + 0.5 * dur)
        ns = np.array(sorted(set(ns[j - i >= 2].tolist()) | set(evn)))
        if len(ns) > 400:
            ns = ns[np.unique(np.linspace(0, len(ns) - 1, 400).astype(int))]
        W = (min(0.3 * P, 0.5) if strong else min(0.2 * P, max(0.6 * dur, 0.12))) if W0 is None else W0
        got = []
        o = np.argsort(np.abs(ns * P - (np.median(t) - T0) * 0)) if (ps == 0 and not strong) else np.arange(len(ns))
        gn = []
        gt = []
        ge = []
        en = np.array(sorted(evn))
        eo = np.array([evn[n][0] - T0 - n * P for n in en])
        for q in o:
            n = ns[q]
            pr = T0 + n * P
            if strong and len(en):
                kk = int(np.argmin(np.abs(en - n)))
                if abs(en[kk] - n) * P < max(45, 2.1 * P):
                    pr += eo[kk]
            elif ps == 0 and len(gn) >= 3 and max(gn) - min(gn) >= 2:
                p, C = fitline(np.array(gn), np.array(gt), np.maximum(np.array(ge), 0.003))
                d2 = np.sqrt(C[0, 0] + 2 * n * C[0, 1] + n * n * C[1, 1])
                pc = T0 + n * P
                s2 = np.hypot(eT, n * eP) + 0.01
                pr = ((p[0] + p[1] * n) / d2**2 + pc / s2**2) / (1 / d2**2 + 1 / s2**2)
            if n in evn:
                c0 = evn[n][0]
            else:
                a, e = np.searchsorted(t, [pr - W, pr + W])
                if e <= a:
                    continue
                sc = (
                    np.where(bx[a:e] > 0, bx[a:e] ** 2, 0)
                    - 4 * ((t[a:e] - pr) / W) ** 2
                    - np.where(np.abs(t[a:e] - pr) > 0.5 * W, 4, 0)
                )
                c0 = t[a + int(np.argmax(sc))]
            R = None
            for it in range(4):
                R = timeone(st, t, f, c0, dur, tb, dep, max(0.4 * dur, 0.03), max(1 / 1440, dur / 200), other=other)
                if R is None or not R["edge"]:
                    break
                c0 = R["tc"]
            if R is None or R["edge"]:
                continue
            cv = cover(st, tm, R["tc"], dur)
            R.update(n=int(n), cov=cv, pr=pr, sec=int(st.s[min(np.searchsorted(t, R["tc"]), len(t) - 1)]))
            got.append(R)
            if R["snr"] > 5 and 0.5 < R["a"] / dep < 1.7 and min(cv[0], cv[3]) > 0.6:
                gn.append(n)
                gt.append(R["tc"])
                ge.append(R["e"])
        if not got:
            return None
        G = [
            x for x in got if x["snr"] >= 4 and min(x["cov"][:4]) > 0.6 and not x["cov"][4] and 0.5 < x["a"] / dep < 1.7
        ]
        if len(G) < 3:
            G = [x for x in got if x["snr"] >= 3 and min(x["cov"][0], x["cov"][3]) > 0.5]
        if len(G) >= 3:
            nn = np.array([x["n"] for x in G])
            tt = np.array([x["tc"] for x in G])
            ee = np.array([max(x["e"], 1e-3) for x in G])
            p, C = fitline(nn, tt, ee)
            res = tt - p[0] - p[1] * nn
            md = np.median(res)
            ma = 1.4826 * np.median(np.abs(res - md)) + 1e-3
            kk = np.abs(res - md) < 6 * ma
            if kk.sum() >= 3 and np.ptp(nn[kk]) > 0:
                p, C = fitline(nn[kk], tt[kk], np.hypot(ee[kk], ma))
            T0, P = p[0], p[1]
            eT, eP = np.sqrt(C[0, 0]) + 1e-3, np.sqrt(C[1, 1])
        if ps < passes - 1 and len(G) >= 2:
            dur, b, dep = reshape(st, G, dur, b, k, dep, other)
            k = np.sqrt(np.clip(dep, 1e-5, 0.09))
    # honest errors: plant the same dip at quiet places of the same star and time it with the same code
    rng = np.random.default_rng(seed)
    z = []
    tb = tabs(dur, b, k)
    L = wins(dur)
    near = np.zeros(len(t), bool)
    nm = T0 + np.round((t - T0) / P) * P
    near |= np.abs(t - nm) < dur + L * 0.6
    for x in got:
        i, j = np.searchsorted(t, [x["tc"] - dur - 0.6 * L, x["tc"] + dur + 0.6 * L])
        near[i:j] = True
    if other is not None:
        near |= other
    free = np.where(~near)[0]
    tries = 0
    while len(z) < ninj and tries < 4 * ninj and len(free) > 50:
        tries += 1
        ti = t[rng.choice(free)] + rng.uniform(-0.5, 0.5) * 10 / 1440
        cv = cover(st, tm, ti, dur)
        if min(cv[:4]) < 0.6 or cv[4]:
            continue
        i, j = np.searchsorted(t, [ti - 1.5 * dur - 1, ti + 1.5 * dur + 1])
        seg = f[i:j].copy()
        f[i:j] = seg * (1 - dep * S_of(t[i:j] - ti, st.c30[i:j], tb))
        c0 = ti + rng.uniform(-0.15, 0.15) * dur
        R = None
        for it in range(3):
            R = timeone(st, t, f, c0, dur, tb, dep, max(0.4 * dur, 0.03), max(1 / 1440, dur / 200), other=other)
            if R is None or not R["edge"]:
                break
            c0 = R["tc"]
        f[i:j] = seg
        if R is None or R["edge"]:
            z.append((9.0, 0, np.nan))
            continue
        z.append(((R["tc"] - ti) / R["e"], R["snr"], R["e"]))
    z = np.array(z) if z else np.zeros((0, 3))
    kz = float(np.percentile(np.abs(z[:, 0]), 68.3)) if len(z) >= 12 else np.nan
    k95 = float(np.percentile(np.abs(z[:, 0]), 95.4) / 2) if len(z) >= 20 else np.nan
    return dict(
        note=note,
        nev=nev,
        expct=expct,
        P=P,
        T0=T0,
        eP=eP,
        eT=eT,
        dur=dur,
        b=b,
        dep=dep,
        k=k,
        W=W,
        kz=kz,
        k95=k95,
        ninj=len(z),
        snr_inj=float(np.nanmedian(z[:, 1])) if len(z) else np.nan,
        n=np.array([x["n"] for x in got]),
        tc=np.array([x["tc"] for x in got]),
        e=np.array([x["e"] for x in got]),
        snr=np.array([x["snr"] for x in got]),
        a=np.array([x["a"] for x in got]) / dep,
        chi=np.array([x["chi"] for x in got]),
        cov=np.array([x["cov"][:4] for x in got], float),
        dump=np.array([x["cov"][4] for x in got]),
        sec=np.array([x["sec"] for x in got]),
        o=np.array([x["o"] for x in got]),
    )


def reshape(st, G, dur, b, k, dep, other):
    """fit length, steepness and depth to the dips laid on top of each other at their own times"""
    X = []
    Y = []
    Wt = []
    C = []
    L = wins(dur)
    tb = tabs(dur, b, k)
    for x in G[:120]:
        i, j = np.searchsorted(st.t, [x["tc"] - dur / 2 - L, x["tc"] + dur / 2 + L])
        q = np.arange(i, j)
        if other is not None:
            q = q[~other[i:j]]
        if len(q) < 8:
            continue
        d = st.t[q] - x["tc"]
        y = st.f[q] / np.median(st.f[q]) - 1
        w = 1 / st.sg[q]
        S = S_of(d, st.c30[q], tb)
        B = np.vstack([np.ones(len(q)), d] + ([d * d] if x["o"] == 2 else []) + [-S]).T
        p = np.linalg.lstsq(B * w[:, None], y * w, rcond=None)[0]
        X.append(d)
        Y.append(y - B[:, :-1] @ p[:-1])
        Wt.append(w)
        C.append(st.c30[q])
    if not X:
        return dur, b, dep
    X = np.concatenate(X)
    Y = np.concatenate(Y)
    Wt = np.concatenate(Wt)
    C = np.concatenate(C)
    best = (1e99, dur, b, dep)
    # bins of 1/30 of the length, by cadence
    u = []
    for c in (False, True):
        q = C == c
        if q.sum() < 10:
            continue
        h = max(dur / 30, 2 / 1440)
        kb = np.round(X[q] / h).astype(int)
        o = np.argsort(kb)
        kb = kb[o]
        w2 = Wt[q][o] ** 2
        ii = np.r_[0, np.where(np.diff(kb))[0] + 1]
        sw = np.add.reduceat(w2, ii)
        u.append(
            (
                np.add.reduceat(X[q][o] * w2, ii) / sw,
                np.add.reduceat(Y[q][o] * w2, ii) / sw,
                np.sqrt(sw),
                np.full(len(ii), c),
            )
        )
    if not u:
        return dur, b, dep
    x, y, w, c = [np.concatenate(v) for v in zip(*u)]
    for bb in (0.0, 0.45, 0.65, 0.8, 0.9, 0.97):
        for du in dur * np.linspace(0.6, 1.55, 20):
            if du < 0.02 or du > 0.95:
                continue
            S = S_of(x, c, tabs(du, bb, k))
            B = np.vstack([np.ones(len(x)), -S]).T * w[:, None]
            p, rs, _, _ = np.linalg.lstsq(B, y * w, rcond=None)
            ch = ((y * w - B @ p) ** 2).sum()
            if ch < best[0] and p[1] > 0:
                best = (ch, du, bb, p[1])
    return float(best[1]), float(best[2]), float(best[3])


def mask(st, cl, res):
    m = np.zeros(len(st.t), bool)
    for c in cl:
        if c["name"] in res and res[c["name"]] is not None:
            R = res[c["name"]]
            P, T0, du = R["P"], R["T0"], R["dur"]
            g = R["snr"] > 4
            for x in R["tc"][g]:
                i, j = np.searchsorted(st.t, [x - 0.55 * du - 0.005, x + 0.55 * du + 0.005])
                m[i:j] = True
            nn = np.round((st.t - T0) / P)
            miss = ~np.isin(nn, R["n"][g])
            m |= miss & (np.abs(st.t - T0 - nn * P) < 0.5 * du + 0.02)
        else:
            P, T0, du = c["P"], c["T0"], c["dur"]
            m |= np.abs((st.t - T0 + P / 2) % P - P / 2) < 0.5 * du + 0.03
    return m


def star(tic, clocks, sectors, ninj=60):
    """all clocks of one star, the strongest dips before the weak ones"""
    st = Star(tic, sectors)
    cl = sorted(clocks, key=lambda c: -c["dep"] * np.sqrt(c["dur"]))
    res = {}
    for c in cl:
        o = [x for x in cl if x is not c]
        m = mask(st, o, res) if o else None
        if m is not None and m.mean() > 0.6:
            m = None
        res[c["name"]] = measure(st, c["P"], c["T0"], c["dur"], c["dep"], m, ninj=ninj)
    return res


if __name__ == "__main__":
    tic, clocks, out = int(sys.argv[1]), sys.argv[2], sys.argv[3]
    cl = [
        dict(name=r["name"], P=float(r["lap"]), T0=float(r["t0"]), dur=float(r["hours"]) / 24, dep=float(r["depth"]))
        for r in csv.DictReader(open(clocks, encoding="utf8"))
    ]
    sectors = [int(x) for x in sys.argv[4].split(",")] if len(sys.argv) > 4 else tess_light.find_sectors(tic)
    with open(out, "w", newline="", encoding="utf8") as fh:
        w = csv.writer(fh)
        w.writerow(["name", "dip", "bjd_minus_2457000", "error_minutes", "strength", "minutes_late"])
        for name, R in star(tic, cl, sectors).items():
            if R is None:
                print(name, "no dips")
                continue
            k = max(R["kz"], 1.0) if R["kz"] == R["kz"] else 1.0
            g = (R["snr"] > 5) & (R["cov"].min(1) > 0.6) & ~R["dump"]
            late = (R["tc"] - R["T0"] - R["n"] * R["P"]) * 1440
            for i in np.where(g)[0]:
                w.writerow(
                    [
                        name,
                        R["n"][i],
                        round(R["tc"][i], 5),
                        round(R["e"][i] * k * 1440, 2),
                        round(R["snr"][i], 1),
                        round(late[i], 2),
                    ]
                )
            e = R["e"][g] * k * 1440
            print(
                name,
                "lap %.6f days, %d good dips, middle error %.1f min, scatter %.1f min, chi-square per dip %.1f"
                % (R["P"], g.sum(), np.median(e), np.std(late[g]), np.sum((late[g] / e) ** 2) / max(g.sum() - 2, 1)),
            )
