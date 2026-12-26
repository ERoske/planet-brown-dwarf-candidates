"""Single dips of 2 to 16 hours in the light of one star.

    python rare_dips.py 279475245 [--sectors 5,61]

The light is averaged in half-hour bins. At every moment and for eight lengths the program fits a slowly bending
background plus a dip. The error of a depth is the larger of two: the noise of the points, and the scatter of the same
measurement over the whole sector. A dip counts when it is at least 5 times deeper than that error. The strongest dip is
taken out, the noise is measured again, and the search goes on. For each dip the program also reports the left and the right half,
the raw light, the background and the center of the light, which show whether the camera made the dip.
--flip turns the light upside down. What it finds then is noise, and it tells how much to trust the rest.
"""

import argparse
import numpy as np, warnings
from numba import njit
import tess_light

warnings.filterwarnings("ignore")
BAD = 21183  # quality bits that NASA's own search leaves out
STEP = 1 / 48.0  # half an hour
DUR = np.array([2.0, 3.0, 4.0, 6.0, 8.0, 11.0, 16.0, 22.0]) / 24
_F = {"D": ">f8", "E": ">f4", "J": ">i4", "I": ">i2", "K": ">i8", "B": "u1", "L": "S1"}


def cards(b, pos):
    d = {}
    while True:
        blk = b[pos : pos + 2880].decode("latin1")
        pos += 2880
        if len(blk) < 2880:
            raise ValueError("short")
        for i in range(0, 2880, 80):
            c = blk[i : i + 80]
            k = c[:8].strip()
            if k == "END":
                return d, pos
            if c[8:10] == "= ":
                v = c[10:].strip()
                if v.startswith("'"):
                    v = v[1:]
                    v = v[: v.find("'")].strip()
                else:
                    v = v.split("/")[0].strip()
                    try:
                        v = (
                            None
                            if v == ""
                            else (v == "T") if v in "TF" else int(v) if v.lstrip("+-").isdigit() else float(v)
                        )
                    except ValueError:
                        pass
                d[k] = v


def read(b, want=STEP):
    """bins of half an hour: t, corrected light (relative), raw light, background, light center x,y (pixels), pointing x,y; n = points per bin"""
    h0, p = cards(b, 0)
    h1, p = cards(b, p)
    dt = []
    for i in range(1, h1["TFIELDS"] + 1):
        f = h1[f"TFORM{i}"]
        n = int(f[:-1]) if f[:-1] else 1
        dt.append((h1[f"TTYPE{i}"], _F[f[-1]]) if n == 1 else (h1[f"TTYPE{i}"], _F[f[-1]], (n,)))
    a = np.frombuffer(b, np.dtype(dt), h1["NAXIS2"], p)
    c = lambda n: a[n].astype("f8")
    t = c("TIME")
    f = c("PDCSAP_FLUX")
    q = a["QUALITY"].astype("i4")
    g = np.isfinite(t) & np.isfinite(f) & ((q & BAD) == 0)
    if g.sum() < 200:
        return None
    t0 = t[g][0]
    m = np.nanmedian(f[g])
    if not m > 0:
        return None
    C = [f / m, c("SAP_FLUX"), c("SAP_BKG"), c("MOM_CENTR1"), c("MOM_CENTR2"), c("POS_CORR1"), c("POS_CORR2")]
    ms = np.nanmedian(C[1][g])
    C[1] = C[1] / ms
    C[2] = C[2] / ms
    C[3] = C[3] - np.nanmedian(C[3][g])
    C[4] = C[4] - np.nanmedian(C[4][g])
    k = np.floor((t[g] - t0) / want + 0.25).astype(int)
    N = k.max() + 1
    n = np.bincount(k, minlength=N).astype("f4")
    o = [np.where(n > 0, np.bincount(k, t[g], N) / np.maximum(n, 1), np.nan)]
    for x in C:
        y = x[g]
        j = np.isfinite(y)
        w = np.bincount(k[j], minlength=N)
        o.append(np.where(w > 0, np.bincount(k[j], y[j], N) / np.maximum(w, 1), np.nan))
    full = max(1, round(want / float(h1["TIMEDEL"])))
    num = lambda v: float(v) if isinstance(v, (int, float)) and not isinstance(v, bool) else np.nan
    miss = n < 0.6 * full
    X = np.array(o, "f8")
    X[1:, miss] = np.nan
    X[0] = np.where(np.isfinite(X[0]), X[0], np.interp(np.arange(N), np.where(n > 0)[0], X[0][n > 0]))
    return dict(
        ra=num(h0.get("RA_OBJ")),
        dec=num(h0.get("DEC_OBJ")),
        X=X,
        sector=int(h0["SECTOR"]),
        cam=int(h0.get("CAMERA") or 0),
        ccd=int(h0.get("CCD") or 0),
        tmag=num(h0.get("TESSMAG")),
        teff=num(h0.get("TEFF")),
        rad=num(h0.get("RADIUS")),
        logg=num(h0.get("LOGG")),
        crowd=num(h1.get("CROWDSAP")),
        bkg=float(np.nanmedian(C[2][g])),
        flux=float(ms),
        px=(num(h1.get("1CRV4P")), num(h1.get("2CRV4P"))),
    )


def shape(D, step=STEP, edge=0.15, half=None):
    """dip of length D (days) on the half-hour grid, smeared by the exposure"""
    h = int(np.ceil(D / 2 / step + 0.5))
    o = (np.arange(12) + 0.5) / 12 - 0.5
    x = (np.arange(-h, h + 1)[:, None] + o[None]) * step
    return np.clip((D / 2 - np.abs(x)) / (edge * D), 0, 1).mean(1), h


def kern(s, h, W):
    """whole windows without holes: the inverse matrix once, then only sums"""
    n = 2 * W + 1
    x = (np.arange(n) - W) / W
    X = np.zeros((5, n))
    X[0] = 1
    X[1] = x
    X[2] = x * x
    X[3] = x**3
    X[4, W - h : W + h + 1] = -s
    return X, np.linalg.inv(X @ X.T)


@njit(cache=True, fastmath=True)
def scan(y, ok, seg, s, h, W, need_in, need_out, D2, step, XF, AF):
    """for every center: depth, plain error factor, scatter left over. y in ppm; cubic background"""
    n = len(y)
    d = np.full(n, np.nan)
    e = np.full(n, np.nan)
    r = np.full(n, np.nan)
    ns = len(s)
    A = np.zeros((5, 5))
    b = np.zeros(5)
    v = np.zeros(5)
    cs = np.zeros(n + 1, np.int64)
    for i in range(n):
        cs[i + 1] = cs[i] + (1 if ok[i] else 0)
    for i in range(0, n, step):
        a0 = max(i - W, seg[i, 0])
        a1 = min(i + W + 1, seg[i, 1])
        if a1 - a0 == 2 * W + 1 and cs[a1] - cs[a0] == 2 * W + 1:
            for p in range(5):
                z = 0.0
                X = XF[p]
                for j in range(2 * W + 1):
                    z += X[j] * y[a0 + j]
                b[p] = z
            yy = 0.0
            for j in range(a0, a1):
                yy += y[j] * y[j]
            dep = 0.0
            q0 = 0.0
            for p in range(5):
                dep += AF[4, p] * b[p]
                z = 0.0
                for q2 in range(5):
                    z += AF[p, q2] * b[q2]
                q0 += b[p] * z
            d[i] = dep
            e[i] = np.sqrt(AF[4, 4])
            r[i] = np.sqrt(max(yy - q0, 0.0) / (2 * W - 4))
            continue
        cin = 0
        for j in range(max(i - h, 0), min(i + h + 1, n)):
            if ok[j] and s[j - i + h] > 0.5:
                cin += 1
        if cin < need_in or a1 <= a0:
            continue
        l = max(a0, min(a1, int(np.ceil(i - D2))))
        u = max(a0, min(a1, int(np.floor(i + D2)) + 1))
        if cs[l] - cs[a0] < need_out or cs[a1] - cs[u] < need_out:
            continue
        A[:] = 0
        b[:] = 0
        yy = 0.0
        m = 0
        for j in range(a0, a1):
            if not ok[j]:
                continue
            x = (j - i) / W
            v[0] = 1
            v[1] = x
            v[2] = x * x
            v[3] = x * x * x
            q = j - i + h
            v[4] = -s[q] if 0 <= q < ns else 0.0
            for p in range(5):
                b[p] += v[p] * y[j]
                for q2 in range(p + 1):
                    A[p, q2] += v[p] * v[q2]
            yy += y[j] * y[j]
            m += 1
        for p in range(5):
            for q2 in range(p):
                A[q2, p] = A[p, q2]
        # Gauss with full right sides: solution x and last row of the inverse
        M = np.zeros((5, 7))
        for p in range(5):
            for q2 in range(5):
                M[p, q2] = A[p, q2]
            M[p, 5] = b[p]
        M[4, 6] = 1.0
        bad = False
        for p in range(5):
            if abs(M[p, p]) < 1e-9:
                bad = True
                break
            for k in range(p + 1, 5):
                f = M[k, p] / M[p, p]
                for q2 in range(p, 7):
                    M[k, q2] -= f * M[p, q2]
        if bad or m < 9:
            continue
        for p in range(4, -1, -1):
            z = M[p, 5]
            for q2 in range(p + 1, 5):
                z -= M[p, q2] * v[q2]
            v[p] = z / M[p, p]
        iv = M[4, 6] / M[4, 4]
        if iv <= 0:
            continue
        q0 = 0.0
        for p in range(5):
            q0 += v[p] * b[p]
        d[i] = v[4]
        e[i] = np.sqrt(iv)
        r[i] = np.sqrt(max(yy - q0, 0.0) / max(m - 5, 1))
    return d, e, r


def segs(ok, gap=14):
    """stretches of light without a hole of 0.3 day or more: first and last+1 index for every point"""
    n = len(ok)
    k = np.where(ok)[0]
    S = np.zeros((n, 2), np.int64)
    if not len(k):
        return S
    br = np.where(np.diff(k) > gap)[0]
    a = np.r_[k[0], k[br + 1]]
    b = np.r_[k[br] + 1, k[-1] + 1]
    for p, q in zip(a, b):
        S[p:q] = (p, q)
    return S


SH = [shape(D) for D in DUR]
WW = [int(round((1.5 * D + 0.6) / STEP)) for D in DUR]
KN = [kern(s, h, W) for (s, h), W in zip(SH, WW)]
ST = [1, 1, 1, 1, 2, 2, 3, 4]


def series(y, ok):
    """strength for every center and length; y relative light"""
    v = np.where(ok, (y - 1) * 1e6, 0.0)
    S = segs(ok)
    out = []
    for D, (s, h), W, (XF, AF), st in zip(DUR, SH, WW, KN, ST):
        nin = int(np.ceil(0.7 * (s > 0.5).sum()))
        nout = max(4, int(0.5 * D / STEP))
        d, e, r = scan(v, ok, S, s, h, W, nin, nout, D / 2 / STEP, st, XF, AF)
        out.append((d, e, r))
    return out, S


def strengths(out):
    Z = []
    E = []
    for d, e, r in out:
        g = np.isfinite(d)
        if g.sum() < 60:
            Z.append(np.full(len(d), np.nan))
            E.append(np.full(len(d), np.nan))
            continue
        sg = np.median(r[g])
        w = np.maximum(e * sg, e * r)
        z = d / w
        k = 1.4826 * np.median(np.abs(z[g] - np.median(z[g])))
        w = w * max(1.0, k)
        Z.append(d / w)
        E.append(w)
    return np.array(Z), np.array(E)


def clean(y, ok):
    """take out single points that stick up (flares) or are lone wild points down; never two in a row down"""
    v = np.where(ok, y, np.nan)
    n = len(v)
    ok = ok.copy()
    m = np.full(n, np.nan)
    P = np.array([np.r_[np.full(k, np.nan), v, np.full(4 - k, np.nan)][2 : n + 2] for k in range(5)])
    m = np.nanmedian(P, 0)
    r = v - m
    s = 1.4826 * np.nanmedian(np.abs(r)) + 1e-9
    up = r > 5 * s
    dn = r < -6 * s
    ok[up] = False
    lone = dn & ~np.r_[False, dn[:-1]] & ~np.r_[dn[1:], False]
    ok[lone] = False
    return ok


def fitdip(t, y, ok, S, tc, D, edge=0.15, extra=None, W=None, cols=False):
    """finer fit around tc on the real times; returns dict or None. extra: more columns"""
    W = 1.5 * D + 0.6 if W is None else W
    i = int(np.argmin(np.abs(t - tc)))
    a, b = S[i] if S[i][1] > 0 else (0, len(t))
    g = ok.copy()
    g[:a] = False
    g[b:] = False
    g &= np.abs(t - tc) < W
    x = t[g] - tc
    if g.sum() < 12:
        return None
    o = ((np.arange(12) + 0.5) / 12 - 0.5) * STEP
    s = np.clip((D / 2 - np.abs(x[:, None] + o)) / (edge * D), 0, 1).mean(1)
    X = np.c_[np.ones(len(x)), x / W, (x / W) ** 2, (x / W) ** 3]
    Y = (y[g] - 1) * 1e6
    return x, Y, X, s, g


def rss(X, Y):
    q = np.linalg.lstsq(X, Y, rcond=None)[0]
    r = Y - X @ q
    return float(r @ r), q, r


def vet(L, ok, S, Z, k, i):
    """facts about one dip"""
    t = L["X"][0]
    y = L["X"][1]
    D = DUR[k]
    best = None
    for step in (0, 1):
        T3 = (
            [
                (DD, 0.25, dt)
                for DD in D * np.array([0.7, 0.85, 1.0, 1.18, 1.4])
                for dt in np.array([-0.2, -0.1, 0, 0.1, 0.2]) * D
            ]
            if step == 0
            else (
                [
                    (best[1] * q, ed, best[3] + w * D)
                    for q in (0.93, 1.0, 1.07)
                    for ed in (0.08, 0.45)
                    for w in (-0.05, 0, 0.05)
                ]
                if best
                else []
            )
        )
        for DD, ed, dt in T3:
            if DD < 1.6 / 24 or DD > 1.05:
                continue
            for _ in (0,):
                r = fitdip(t, y, ok, S, t[i] + dt, DD, ed, W=1.5 * D + 0.6)
                if r is None:
                    continue
                x, Y, X, s, g = r
                if s.sum() < 2:
                    continue
                R, q, _ = rss(np.c_[X, -s], Y)
                if q[-1] > 0 and (best is None or R / len(Y) < best[0]):
                    best = (R / len(Y), DD, ed, dt, R)
    if best is None:
        return None
    _, DD, ed, dt, R = best
    tc = t[i] + dt
    x, Y, X, s, g = fitdip(t, y, ok, S, tc, DD, ed, W=1.5 * D + 0.6)
    R, q, res = rss(np.c_[X, -s], Y)
    n = len(Y)
    sg = np.sqrt(R / max(n - 8, 1))
    C = np.linalg.inv(np.c_[X, -s].T @ np.c_[X, -s])
    dep = q[-1]
    ed_ = sg * np.sqrt(C[-1, -1])
    R0 = rss(X, Y)[0]
    Rs = min(rss(np.c_[X, (x > p).astype(float)], Y)[0] for p in np.linspace(-DD, DD, 17))
    l = np.where(x < 0, s, 0)
    r_ = np.where(x >= 0, s, 0)
    ql = rss(np.c_[X, -l, -r_], Y)[1]
    inn = (s > 0.5).sum()
    full = (DD * (1 - ed)) / STEP
    gl = ((x < -DD / 2) & (x > -DD)).sum()
    gr = ((x > DD / 2) & (x < DD)).sum()
    hf = DD / 2 / STEP
    a, b = S[i]
    edge = min(tc - DD / 2 - t[a], t[b - 1] - tc - DD / 2)
    o = dict(
        t=float(tc),
        D=float(DD * 24),
        edge_=float(ed),
        dep=float(dep),
        e=float(ed_),
        snr=float(Z[k, i]),
        k=int(k),
        left=float(ql[-2] / dep),
        right=float(ql[-1] / dep),
        step=float((Rs - R) / sg**2),
        gain=float((R0 - R) / sg**2),
        fill=float(inn / max(full, 1)),
        gl=float(gl / max(hf, 1)),
        gr=float(gr / max(hf, 1)),
        edge=float(edge),
    )
    Xb = np.c_[X, -s]
    P = np.linalg.pinv(Xb)
    for nm, j, sc in (("sap", 2, 1e6), ("bkg", 3, 1e6), ("cx", 4, 1.0), ("cy", 5, 1.0), ("px", 6, 1.0), ("py", 7, 1.0)):
        v = L["X"][j][g]
        f = np.isfinite(v)
        if f.sum() < 0.9 * len(v):
            o[nm] = None
            continue
        v = np.where(f, v, np.nanmedian(v)) * sc
        q_ = P @ v
        rr = v - Xb @ q_
        e_ = np.sqrt(rr @ rr / max(n - 5, 1) * C[-1, -1])
        o[nm] = [float(q_[-1]), float(e_)]
    return o


def trap(t, tc, D, ed):
    o = ((np.arange(12) + 0.5) / 12 - 0.5) * STEP
    return np.clip((D / 2 - np.abs((t - tc)[:, None] + o)) / (ed * D), 0, 1).mean(1)


def star(Ls, thr=5.0, flip=False, keepz=None, nmax=4):
    """all sectors of a star -> list of dips (strength over thr), sector by sector. The strongest dip is fitted, taken out, and the noise measured again without it, then the next."""
    R = []
    for L in Ls:
        X = L["X"]
        t = X[0]
        ok = np.isfinite(X[1])
        y = 2 - X[1] if flip else X[1].copy()
        ok = clean(y, ok)
        LL = dict(L, X=np.r_[X[:1], y[None], (2 - X[2] if flip else X[2])[None], X[3:]])
        got = []
        out, S = series(y, ok)
        Z, E = strengths(out)
        if not np.isfinite(Z).any():
            continue
        if keepz is not None:
            keepz.append(
                (
                    L["sector"],
                    L["cam"],
                    L["ccd"],
                    t[0],
                    np.nan_to_num(np.clip(Z[2] * 10, -127, 127)).astype("i1"),
                    np.nan_to_num(np.clip(Z[4] * 10, -127, 127)).astype("i1"),
                )
            )
        block = np.zeros(Z.shape, bool)
        for _ in range(nmax):
            A = np.where(np.isfinite(Z) & ~block, Z, -9)
            k, i = np.unravel_index(np.argmax(A), A.shape)
            if A[k, i] < (4.5 if not got else thr):
                break
            for kk in range(len(DUR)):
                block[kk] |= np.abs(t - t[i]) < 0.55 * (DUR[k] + DUR[kk]) + 0.02
            v = vet(LL, ok, S, Z, k, i)
            d0 = out[k][0][i]
            if v is None:
                continue
            y2 = y + v["dep"] * 1e-6 * trap(t, v["t"], v["D"] / 24, v["edge_"])
            out2, _ = series(y2, ok)
            Z2, E2 = strengths(out2)
            v["snr"] = float(d0 / E2[k, i]) if np.isfinite(E2[k, i]) else 0.0
            if v["snr"] < thr:
                continue
            v["err"] = float(E2[k, i])
            got.append(v)
            y = y2
            LL["X"][1] = y
            out, Z, E = out2, Z2, E2
        up = float(-np.nanmin(Z))
        noise = [float(np.nanmedian(e)) for e in E]
        for v in got:
            v.update(sector=L["sector"], cam=L["cam"], ccd=L["ccd"], bump=up, noise6=noise[3])
            R.append(v)
    return R


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("tic", type=int)
    p.add_argument("--sectors", help="for example 5,61")
    p.add_argument("--flip", action="store_true", help="search the upside-down light")
    a = p.parse_args()
    L = []
    for s in ([int(x) for x in a.sectors.split(",")] if a.sectors else tess_light.find_sectors(a.tic)):
        body = next((b for b in (tess_light.ask("GET", k) for k in tess_light.keys(a.tic, s)) if b), None)
        x = read(body) if body else None
        if x:
            L.append(x)
    print("sector  middle (BJD-2457000)  hours  depth (ppm)   strength  left/right half")
    for v in star(L, flip=a.flip):
        print(
            "%5d   %.2f   %18.1f   %6.0f +- %-5.0f %6.1f   %.2f / %.2f"
            % (v["sector"], v["t"], v["D"], v["dep"], v["err"], v["snr"], v["left"], v["right"])
        )


if __name__ == "__main__":
    main()
