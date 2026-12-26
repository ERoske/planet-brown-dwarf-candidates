"""Do a cold object and a star travel together, or do they only look like it?

run() gives a score to every pair of a cold object and a star within 100,000 times the Earth-Sun distance:

  score = F x S(gap) x N(motion) x L(distance) / B

F is the share of cold objects that have a star as a partner, S how often each gap is found among known pairs, N how
well the two motions agree within their errors, and L how well the two distances agree. B is how many unrelated stars of that motion and
distance the same part of the sky holds, counted in a ring around the object. A score of 100 means the pair is a hundred times
likelier than chance. To test it, move every object to a random place nearby and count the pairs that turn up there.
"""

import numpy as np, numba as nb
from scipy.spatial import cKDTree

F = 0.03
SMAX = 1e5
_x = np.linspace(np.log10(50), 5, 2000)
_p = np.where(_x < np.log10(5000), 1.0, 10 ** (-0.6 * (_x - np.log10(5000))))
NORM = np.trapezoid(_p, _x)


def xyz(r, d):
    r, d = np.radians(np.asarray(r, float)), np.radians(np.asarray(d, float))
    return np.c_[np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)]


@nb.njit(fastmath=True, cache=True)
def ldist(isp, D, fD, px, epx, plx, eplx):
    """how well does star parallax fit the cold object's distance? density per unit ln(distance)"""
    if isp:
        e = np.sqrt(epx * epx + eplx * eplx + 0.15**2)
        x = (px - plx) / e
        return plx * (0.9 * np.exp(-0.5 * x * x) / e + 0.1 * np.exp(-0.5 * x * x / 9) / (3 * e)) / 2.5066
    l = np.log(1000.0 / plx / D)
    s = np.sqrt(fD * fD + (eplx / plx) ** 2)
    a = 0.0
    for w, o in ((0.80, 0.0), (0.08, 0.17), (0.12, 0.33)):
        x = (l - o) / s
        a += w * (0.92 * np.exp(-0.5 * x * x) / s + 0.08 * np.exp(-0.5 * x * x / 6.25) / (2.5 * s))
    return a / 2.5066


@nb.njit(fastmath=True, cache=True)
def npm(dx, dy, cx, cy):
    q = dx * dx / cx + dy * dy / cy
    return (0.9 * np.exp(-0.5 * q) + 0.1 * np.exp(-0.5 * q / 9) / 9) / (2 * np.pi * np.sqrt(cx * cy))


@nb.njit(fastmath=True, cache=True)
def back(CX, CP, isp, D, fD, px, epx, epr, epd, SX, SP, SPLX, SEPLX, ptr, idx, rin2, cosmax, K0):
    """weighted number of chance stars per square degree, smoothing kernel widened until about 8 stars count"""
    n = len(CX)
    B = np.zeros(n)
    KK = np.zeros(n)
    NE = np.zeros(n)
    for i in range(n):
        d0 = 1000.0 / px[i] if isp[i] else D[i]
        k = max(K0, 1500.0 / (4.74 * d0))
        for it in range(9):
            cx, cy = epr[i] ** 2 + k * k, epd[i] ** 2 + k * k
            s = 0.0
            s2 = 0.0
            m = 0.0
            for q in range(ptr[i], ptr[i + 1]):
                j = idx[q]
                dx = CP[i, 0] - SP[j, 0]
                dy = CP[i, 1] - SP[j, 1]
                z = dx * dx / cx + dy * dy / cy
                if z > 60:
                    continue
                w = npm(dx, dy, cx, cy) * ldist(isp[i], D[i], fD[i], px[i], epx[i], SPLX[j], SEPLX[j])
                s += w
                s2 += w * w
            m = s * s / s2 if s2 > 0 else 0.0
            if m >= 8:
                break
            k *= 1.6
        B[i] = s
        KK[i] = k
        NE[i] = m
    return B, KK, NE


@nb.njit(fastmath=True, cache=True)
def score(CX, CP, isp, D, fD, px, epx, epr, epd, B, SX, SP, SPLX, SEPLX, ptr, idx, F, NORM):
    n = len(CX)
    N = len(idx)
    lr = np.zeros(N)
    au = np.zeros(N)
    sep = np.zeros(N)
    chi = np.zeros(N)
    I = np.zeros(N, nb.int64)
    for i in range(n):
        for q in range(ptr[i], ptr[i + 1]):
            j = idx[q]
            I[q] = i
            c = 0.0
            for a in range(3):
                c += (CX[i, a] - SX[j, a]) ** 2
            t = 2 * np.arcsin(min(1.0, np.sqrt(c) / 2))
            th = t * 206264.8
            th = max(th, 0.3)
            s = th * 1000 / SPLX[j]
            sep[q] = th
            au[q] = s
            if s > 1e5:
                continue
            ls = np.log10(max(s, 50.0))
            p = 1.0 if ls < 3.69897 else 10 ** (-0.6 * (ls - 3.69897))
            S = p / NORM / (2.302585 * 2 * np.pi * (th / 3600) ** 2)
            orb = 0.5 * np.sqrt(2 * 887.0 * 1.5 / max(s, 30.0)) * SPLX[j] / 4.74
            per = 30.0 * t * SPLX[j] / 4.74
            ex = orb * orb + per * per
            cx, cy = epr[i] ** 2 + ex, epd[i] ** 2 + ex
            dx = CP[i, 0] - SP[j, 0]
            dy = CP[i, 1] - SP[j, 1]
            chi[q] = np.sqrt(dx * dx / cx + dy * dy / cy)
            if chi[q] > 12:
                continue
            lr[q] = F * S * npm(dx, dy, cx, cy) * ldist(isp[i], D[i], fD[i], px[i], epx[i], SPLX[j], SEPLX[j]) / B[i]
    return I, lr, au, sep, chi


class Stars:
    def __init__(s, ra, dec, plx, eplx, pr, pd):
        s.X = xyz(ra, dec)
        s.P = np.c_[pr, pd].astype(float)
        s.plx = np.asarray(plx, float)
        s.eplx = np.asarray(eplx, float)
        # trees by parallax so that the search circle (100,000 au) fits the distance
        s.edges = [(0, 10), (10, 15), (15, 22), (22, 33), (33, 50), (50, 80), (80, 150), (150, 3000)]
        s.T = []
        for a, b in s.edges:
            i = np.where((s.plx >= a) & (s.plx < b))[0]
            s.T.append((i, cKDTree(s.X[i]) if len(i) else None, min(b, 800) * 100 / 206264.8))
        s.all = cKDTree(s.X)

    def near(s, X):
        L = [[] for _ in range(len(X))]
        for i, t, r in s.T:
            if t is None:
                continue
            for k, v in enumerate(t.query_ball_point(X, 2 * np.sin(min(r, 1.2) / 2))):
                if v:
                    L[k].append(i[v])
        L = [np.concatenate(v) if v else np.zeros(0, int) for v in L]
        ptr = np.r_[0, np.cumsum([len(v) for v in L])]
        return ptr, (np.concatenate(L) if ptr[-1] else np.zeros(0, int)).astype(np.int64)

    def ring(s, X, rin, rout):
        out = s.all.query_ball_point(X, 2 * np.sin(np.radians(rout) / 2))
        L = []
        for x, v, ri in zip(X, out, rin):
            v = np.array(v, int)
            c = ((s.X[v] - x) ** 2).sum(1)
            L.append(v[c > (2 * np.sin(np.radians(ri) / 2)) ** 2])
        return np.r_[0, np.cumsum([len(v) for v in L])], np.concatenate(L).astype(np.int64)


def run(c, S, rout=10.0, X=None, B=None, chunk=400):
    """c: dict of arrays ra,dec,pr,pd,epr,epd,isp,D,fD,px,epx. returns pair arrays and B (per square degree)"""
    X0 = xyz(c["ra"], c["dec"])
    X = X0 if X is None else X
    P = np.c_[c["pr"], c["pd"]].astype(float)
    n = len(X)
    if B is None:
        B = np.zeros(n)
        K = np.zeros(n)
        d0 = np.where(c["isp"], 1000 / np.maximum(c["px"], 0.1), c["D"])
        rin = np.clip(1.5 * 1e5 / d0 / 3600, 0.3, 5.0)
        ar = lambda r: 2 * np.pi * (1 - np.cos(np.radians(r))) * (180 / np.pi) ** 2
        for a in range(0, n, chunk):
            q = slice(a, a + chunk)
            ptr, idx = S.ring(X0[q], rin[q], rout)
            b, k, ne = back(
                X0[q],
                P[q],
                c["isp"][q],
                c["D"][q],
                c["fD"][q],
                c["px"][q],
                c["epx"][q],
                c["epr"][q],
                c["epd"][q],
                S.X,
                S.P,
                S.plx,
                S.eplx,
                ptr,
                idx,
                0.0,
                0.0,
                5.0,
            )
            B[q] = b / (ar(rout) - ar(rin[q]))
            K[q] = k
        B = np.maximum(B, 1e-30)
    O = []
    for a in range(0, n, 4000):
        q = slice(a, a + 4000)
        ptr, idx = S.near(X[q])
        I, lr, au, sep, chi = score(
            X[q],
            P[q],
            c["isp"][q],
            c["D"][q],
            c["fD"][q],
            c["px"][q],
            c["epx"][q],
            c["epr"][q],
            c["epd"][q],
            B[q],
            S.X,
            S.P,
            S.plx,
            S.eplx,
            ptr,
            idx,
            F,
            NORM,
        )
        m = lr > 1e-4
        O.append(np.c_[I[m] + a, idx[m], lr[m], au[m], sep[m], chi[m]])
    return np.concatenate(O), B
