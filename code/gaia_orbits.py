"""Does a star wobble? Orbit fits to Gaia's raw places.

A star alone moves along a straight line and shows a small yearly loop, because we go around the Sun. A heavy companion adds an
oval. orbit() takes the passages of one star (from gaia_positions.py, by way of passages()) and

  1. fits place, distance and motion, with extra noise left free,
  2. scans round orbits over all laps, then stretched ones on a grid,
  3. climbs from the four best to the top, and
  4. walks around the top at random to get honest errors.

base() can add a bent path, an offset between Gaia's two telescopes, or errors that follow the scan angle. An orbit
that only wins without them is not believed. mass_dark() turns the size of the wobble into the weight of a dark companion.
"""

import numpy as np, numba as nb

T0 = 2017.5
YR = 365.25


def passages(a, minccd=3, dropflag=False):
    """flat CCD table from ep.get -> one row per passage: year, position, error, angle, parallax factor, n, telescope, number of the passage, flagged, gate"""
    out = []
    idx = a[:, 0].astype(int)
    cut = np.flatnonzero(np.diff(idx)) + 1
    for b in np.split(np.arange(len(a)), cut):
        r = a[b]
        ok = (r[:, 7] > 0) & np.isfinite(r[:, 2]) & np.isfinite(r[:, 3]) & (r[:, 3] > 0)
        if ok.sum() < minccd:
            continue
        w, e = r[ok, 2], r[ok, 3]
        m = np.median(w)
        s = 1.4826 * np.median(np.abs(w - m)) + 1e-9
        k = np.abs(w - m) < np.maximum(6 * s, 6 * e)
        if k.sum() < minccd:
            continue
        w, e = w[k], e[k]
        W = 1 / e**2
        m = (W * w).sum() / W.sum()
        c = (W * (w - m) ** 2).sum() / (len(w) - 1)
        se = np.sqrt(1 / W.sum()) * max(1, np.sqrt(c))
        if dropflag and r[0, 8] > 0:
            continue
        out.append(
            (r[0, 1], m, se, np.nanmean(r[ok, 4]), r[0, 5], len(w), r[0, 6], r[0, 0], r[0, 8], np.nanmedian(r[ok, 9]))
        )
    return np.array(out)


def base(P, kind="5"):
    """5 = place, parallax, motion; b = + bend (2); j = + changing bend (2); o = + telescope offset; s = + scan-angle terms (2x and 3x the angle, 4)"""
    t, th, f = P[:, 0] - T0, P[:, 3], P[:, 4]
    s, c = np.sin(th), np.cos(th)
    A = [s, c, f, t * s, t * c]
    if "b" in kind:
        A += [t * t / 2 * s, t * t / 2 * c]
    if "j" in kind:
        A += [t**3 / 6 * s, t**3 / 6 * c]
    if "o" in kind:
        A += [P[:, 6] * 1.0]
    if "s" in kind:
        A += [np.sin(2 * th), np.cos(2 * th), np.sin(3 * th), np.cos(3 * th)]
    A = np.column_stack(A)
    return A / np.sqrt((A**2).sum(0))


def jgrid(s):
    m = float(np.median(s))
    return m * np.array([0, 0.35, 0.6, 0.85, 1.15, 1.5, 2.0, 2.7, 3.6, 5.0, 7.0, 10.0, 15.0, 25.0])


def lnl0(A, y, s, J):
    """best log likelihood over the extra noise J for a straight linear model; returns lnL, noise, residuals"""
    b = (-1e300, 0, None, None)
    for j in J:
        w = 1 / np.sqrt(s * s + j * j)
        x, *_ = np.linalg.lstsq(A * w[:, None], y * w, rcond=None)
        r = y - A @ x
        l = -0.5 * ((r * w) ** 2).sum() + np.log(w).sum()
        if l > b[0]:
            b = (l, j, r, x)
    return b


def fine(A, y, s, J=None):
    J = jgrid(s) if J is None else J
    l, j, r, x = lnl0(A, y, s, J)
    i = int(np.argmin(np.abs(J - j)))
    lo, hi = J[max(0, i - 1)], J[min(len(J) - 1, i + 1)]
    for _ in range(3):
        g = np.linspace(lo, hi, 7)
        l, j, r, x = lnl0(A, y, s, g)
        d = g[1] - g[0]
        lo, hi = max(0, j - d), j + d
    return l, j, r, x


@nb.njit(cache=True, fastmath=True)
def _q(A):
    n, k = A.shape
    Q = np.zeros((n, k))
    m = 0
    for i in range(k):
        v = A[:, i].copy()
        n0 = np.sqrt((v * v).sum())
        for _ in range(2):
            for l in range(m):
                d = 0.0
                for q in range(n):
                    d += Q[q, l] * v[q]
                for q in range(n):
                    v[q] -= d * Q[q, l]
        nn = np.sqrt((v * v).sum())
        if nn > 1e-7 * n0 and nn > 0:
            for q in range(n):
                Q[q, m] = v[q] / nn
            m += 1
    return Q[:, :m]


@nb.njit(cache=True, fastmath=True)
def scan(t, th, A, Y, s, J, F):
    """round orbits at each frequency F (per day) for every column of Y: gain in lnL over the base A, extra noise free in both"""
    n, ns = Y.shape
    nf = len(F)
    L0 = np.full(ns, -1e300)
    L = np.full((nf, ns), -1e300)
    sn, cs = np.sin(th), np.cos(th)
    for jj in range(len(J)):
        w = 1 / np.sqrt(s * s + J[jj] ** 2)
        lw = np.log(w).sum()
        Aw = A.copy()
        for i in range(A.shape[1]):
            Aw[:, i] *= w
        Q = _q(Aw)
        k = Q.shape[1]
        R = np.empty((ns, n))
        l0 = np.empty(ns)
        for m in range(ns):
            v = Y[:, m] * w
            for l in range(k):
                d = 0.0
                for q in range(n):
                    d += Q[q, l] * v[q]
                for q in range(n):
                    v[q] -= d * Q[q, l]
            R[m] = v
            l0[m] = -0.5 * (v * v).sum() + lw
            if l0[m] > L0[m]:
                L0[m] = l0[m]
        B = np.empty((n, 4))
        U = np.empty((4, n))
        for f in range(nf):
            for q in range(n):
                p = 2 * np.pi * F[f] * t[q]
                c, d = np.cos(p), np.sin(p)
                B[q, 0] = sn[q] * c * w[q]
                B[q, 1] = sn[q] * d * w[q]
                B[q, 2] = cs[q] * c * w[q]
                B[q, 3] = cs[q] * d * w[q]
            m = 0
            for i in range(4):
                v = B[:, i].copy()
                n0 = np.sqrt((v * v).sum())
                for _ in range(2):
                    for l in range(k):
                        d = 0.0
                        for q in range(n):
                            d += Q[q, l] * v[q]
                        for q in range(n):
                            v[q] -= d * Q[q, l]
                    for l in range(m):
                        d = 0.0
                        for q in range(n):
                            d += U[l, q] * v[q]
                        for q in range(n):
                            v[q] -= d * U[l, q]
                nn = np.sqrt((v * v).sum())
                if nn > 1e-4 * n0:
                    U[m] = v / nn
                    m += 1
            for z in range(ns):
                g = 0.0
                for i in range(m):
                    d = 0.0
                    for q in range(n):
                        d += U[i, q] * R[z, q]
                    g += d * d
                x = l0[z] + 0.5 * g
                if x > L[f, z]:
                    L[f, z] = x
    for z in range(ns):
        L[:, z] -= L0[z]
    return L, L0


@nb.njit(cache=True, fastmath=True)
def _kep(M, e):
    M = (M + np.pi) % (2 * np.pi) - np.pi
    E = M + 0.85 * e * (1.0 if M >= 0 else -1.0)
    for _ in range(12):
        s, c = np.sin(E), np.cos(E)
        d = (E - e * s - M) / (1 - e * c)
        if d > 1:
            d = 1.0
        if d < -1:
            d = -1.0
        E -= d
        if abs(d) < 1e-9:
            break
    return E


@nb.njit(cache=True, fastmath=True)
def _shape(t, P, e, m0, X, Y):
    for q in range(len(t)):
        E = _kep(2 * np.pi * (t[q] / P - m0), e)
        X[q] = np.cos(E) - e
        Y[q] = np.sqrt(1 - e * e) * np.sin(E)


@nb.njit(cache=True, fastmath=True)
def _gain(X, Y, sn, cs, w, Q, r, U):
    """gain (half chi2) of the 4 orbit columns after taking out the base Q, for residual r"""
    n = len(X)
    k = Q.shape[1]
    m = 0
    g = 0.0
    for i in range(4):
        v = np.empty(n)
        n0 = 0.0
        for q in range(n):
            v[q] = (sn[q] if i < 2 else cs[q]) * (X[q] if i % 2 == 0 else Y[q]) * w[q]
            n0 += v[q] * v[q]
        for _ in range(2):
            for l in range(k):
                d = 0.0
                for q in range(n):
                    d += Q[q, l] * v[q]
                for q in range(n):
                    v[q] -= d * Q[q, l]
            for l in range(m):
                d = 0.0
                for q in range(n):
                    d += U[l, q] * v[q]
                for q in range(n):
                    v[q] -= d * U[l, q]
        nn = np.sqrt((v * v).sum())
        if nn > 1e-4 * np.sqrt(n0):
            d = 0.0
            for q in range(n):
                U[m, q] = v[q] / nn
                d += U[m, q] * r[q]
            m += 1
            g += d * d
    return 0.5 * g


@nb.njit(cache=True, fastmath=True)
def kgrid(t, th, A, y, s, J, Ps, es, nph):
    """stretched orbits on a grid; returns lnL (extra noise free) for [period, stretch, phase]"""
    n = len(t)
    sn, cs = np.sin(th), np.cos(th)
    out = np.full((len(Ps), len(es), nph), -1e300)
    X = np.empty(n)
    Y = np.empty(n)
    U = np.empty((4, n))
    k = A.shape[1]
    nj = len(J)
    Qs = np.zeros((nj, n, k))
    ks = np.zeros(nj, np.int64)
    Rs = np.empty((nj, n))
    L0 = np.empty(nj)
    W = np.empty((nj, n))
    for j in range(nj):
        w = 1 / np.sqrt(s * s + J[j] ** 2)
        Aw = A.copy()
        for i in range(k):
            Aw[:, i] *= w
        Q = _q(Aw)
        ks[j] = Q.shape[1]
        Qs[j, :, : ks[j]] = Q
        v = y * w
        for l in range(ks[j]):
            v -= (Q[:, l] * v).sum() * Q[:, l]
        Rs[j] = v
        W[j] = w
        L0[j] = -0.5 * (v * v).sum() + np.log(w).sum()
    for a in range(len(Ps)):
        for b in range(len(es)):
            for c in range(nph):
                if es[b] == 0 and c > 0:
                    out[a, b, c] = out[a, b, 0]
                    continue
                _shape(t, Ps[a], es[b], c / nph, X, Y)
                for j in range(nj):
                    x = L0[j] + _gain(X, Y, sn, cs, W[j], Qs[j, :, : ks[j]], Rs[j], U)
                    if x > out[a, b, c]:
                        out[a, b, c] = x
    return out


@nb.njit(cache=True, fastmath=True)
def lnl_k(p, t, th, A, y, s):
    """lnL with linear numbers at their best, p = lnP, e, phase, ln(noise)"""
    if not (0 <= p[1] < 0.95):
        return -1e300
    n = len(t)
    w = 1 / np.sqrt(s * s + np.exp(2 * p[3]))
    Aw = A.copy()
    for i in range(A.shape[1]):
        Aw[:, i] *= w
    Q = _q(Aw)
    v = y * w
    for l in range(Q.shape[1]):
        v -= (Q[:, l] * v).sum() * Q[:, l]
    X = np.empty(n)
    Y = np.empty(n)
    U = np.empty((4, n))
    _shape(t, np.exp(p[0]), p[1], p[2], X, Y)
    return -0.5 * (v * v).sum() + np.log(w).sum() + _gain(X, Y, np.sin(th), np.cos(th), w, Q, v, U)


@nb.njit(cache=True, fastmath=True)
def walk(p0, st, nst, t, th, A, y, s, lo, hi, seed):
    """plain Metropolis walk in lnP, e, phase, ln noise; the linear numbers are taken out at their best (flat prior: only a width term is dropped, small here)"""
    np.random.seed(seed)
    p = p0.copy()
    l = lnl_k(p, t, th, A, y, s) - 0.133 * np.log(max(p[1], 0.02)) + 2.03 * np.log(1 - p[1])
    out = np.empty((nst, 5))
    best = p.copy()
    bl = l
    na = 0
    sc = 1.0
    for i in range(nst):
        q = p.copy()
        m = np.random.randint(0, 5)
        for d in range(4):
            if m == 4 or d == m:
                q[d] += sc * st[d] * np.random.normal() * (1.0 if m < 4 else 0.5)
        q[2] = q[2] % 1.0
        if q[0] < lo or q[0] > hi or q[1] < 0 or q[1] > 0.95 or q[3] < -7 or q[3] > 3:
            nl = -1e300
        else:
            nl = lnl_k(q, t, th, A, y, s) - 0.133 * np.log(max(q[1], 0.02)) + 2.03 * np.log(1 - q[1])
        if np.log(np.random.random()) < nl - l:
            p = q
            l = nl
            na += 1
            if l > bl:
                bl = l
                best = p.copy()
        if i < nst // 4 and i % 100 == 99:
            sc *= 1.25 if na > 30 else (0.8 if na < 20 else 1.0)
            na = 0
        out[i, :4] = p
        out[i, 4] = l
    return out, best, bl


def epri(e):
    """how stretched orbits usually are (Kipping 2013 beta law), so that one lucky visit can't make a needle orbit"""
    return -0.133 * np.log(max(e, 0.02)) + 2.03 * np.log(max(1 - e, 1e-3))


def climb(p, t, th, A, y, s):
    """simplex climb from p; returns shape numbers and lnL (without the prior on e)"""
    from scipy.optimize import minimize

    f = lambda q: -lnl_k(np.array([q[0], abs(q[1]), q[2] % 1, q[3]]), t, th, A, y, s) - epri(abs(q[1]))
    S = np.array(
        [p]
        + [
            p + d
            for d in (
                np.array([0.03, 0, 0, 0]),
                np.array([0, 0.08, 0, 0]),
                np.array([0, 0, 0.06, 0]),
                np.array([0, 0, 0, 0.3]),
            )
        ]
    )
    r = minimize(f, p, method="Nelder-Mead", options=dict(initial_simplex=S, maxiter=400, xatol=1e-4, fatol=1e-3))
    q = r.x
    q = np.array([q[0], abs(q[1]), q[2] % 1, q[3]])
    return q, lnl_k(q, t, th, A, y, s)


def linear(p, t, th, A, y, s):
    """best linear numbers and their covariance for shape p"""
    n = len(t)
    X, Y = np.empty(n), np.empty(n)
    _shape(t, np.exp(p[0]), p[1], p[2], X, Y)
    w = 1 / np.sqrt(s * s + np.exp(2 * p[3]))
    sn, cs = np.sin(th), np.cos(th)
    D = np.column_stack([A, cs * X, sn * X, cs * Y, sn * Y])
    Dw = D * w[:, None]
    C = np.linalg.pinv(Dw.T @ Dw)
    x = C @ (Dw.T @ (y * w))
    return x, C, D


def size_tilt(ABFG):
    """Thiele-Innes A,B,F,G -> size a and cos(tilt)"""
    A, B, F, G = ABFG.T
    u = (A * A + B * B + F * F + G * G) / 2
    v = A * G - B * F
    r = np.sqrt(np.maximum(u * u - v * v, 0))
    a = np.sqrt(u + r)
    return a, v / a**2


def mass_dark(a_au, Py, M1):
    """dark companion weight in Jupiters for wobble size a_au (au), period Py (years), star M1 (Suns)"""
    f = a_au**3 / Py**2
    m = (f * M1**2) ** (1 / 3)
    for _ in range(60):
        m = (f * (M1 + m) ** 2) ** (1 / 3)
    return m * 1047.57


def orbit(
    P,
    kind="5",
    pmin=60,
    pmax=None,
    ph=16,
    es=(0, 0.15, 0.3, 0.45, 0.6, 0.75, 0.88),
    nwalk=0,
    seed=1,
    M1=1.0,
    plx=None,
    start=None,
):
    """full orbit fit with base 'kind'. returns dict"""
    t = (P[:, 0] - T0) * YR
    th, y, s = P[:, 3], P[:, 1], P[:, 2]
    A = base(P, kind)
    T = t.max() - t.min()
    pmax = pmax or 1.6 * T
    J = jgrid(s)
    l0, j0, r0, x0 = fine(A, y, s)
    if start is None:
        F = np.arange(1 / pmax, 1 / pmin, 1 / (7 * T))
        g, _ = scan(t, th, A, y[:, None], s, J[J <= max(j0 * 1.3, J[2])], F)
        g = g[:, 0]
        Jk = J[J <= max(j0 * 1.3, J[2])][::2]
        G = kgrid(t, th, A, y, s, Jk, 1 / F, np.array(es, float), ph) + np.array([epri(e) for e in es])[None, :, None]
        top = []
        H = G.reshape(len(F), -1).max(1)
        for i in np.argsort(-H):
            if all(abs(i - k) > 5 for k in top):
                top.append(i)
            if len(top) == 4:
                break
        best = (-1e300, None)
        for i in top:
            b, c = np.unravel_index(np.argmax(G[i]), G[i].shape)
            q, l = climb(
                np.array([np.log(1 / F[i]), max(es[b], 0.02), c / ph, np.log(max(j0 * 0.5, 0.2 * np.median(s)))]),
                t,
                th,
                A,
                y,
                s,
            )
            if l + epri(q[1]) > best[0] and np.log(pmin * 0.8) < q[0] < np.log(pmax * 2):
                best = (l + epri(q[1]), q, l)
        l, q = best[2], best[1]
        peak = (1 / F[np.argmax(g)], g.max())
    else:
        q, l = climb(np.array(start, float), t, th, A, y, s)
        g = None
        F = None
        peak = None
    x, C, D = linear(q, t, th, A, y, s)
    a, ci = size_tilt(x[None, -4:])
    o = dict(
        l0=l0,
        j0=j0,
        l=l,
        gain=l - l0,
        p=q,
        P=float(np.exp(q[0])),
        e=float(q[1]),
        jit=float(np.exp(q[3])),
        a=float(a[0]),
        ci=float(ci[0]),
        x=x,
        C=C,
        D=D,
        T=T,
        n=len(y),
        F=F,
        g=g,
        peak=peak,
        res=y - D @ x,
    )
    if nwalk:
        w, b, bl = walk(
            q, np.array([0.01, 0.05, 0.03, 0.2]), nwalk, t, th, A, y, s, np.log(40.0), np.log(12000.0), seed
        )
        w = w[nwalk // 4 :: max(1, nwalk // 1500)]
        rng = np.random.default_rng(seed)
        S = []
        for v in w:
            x, C, _ = linear(v, t, th, A, y, s)
            c4 = C[-4:, -4:]
            z = x[-4:] + np.linalg.cholesky(c4 + 1e-14 * np.eye(4)) @ rng.standard_normal(4)
            S.append(np.r_[v, z])
        S = np.array(S)
        a, ci = size_tilt(S[:, 5:9])
        W = 1 / (a**4 * np.maximum(1 - ci**2, 0.02))
        W /= W.sum()
        plx_ = plx or 1.0
        o["draw"] = dict(
            P=np.exp(S[:, 0]),
            e=S[:, 1],
            ph=S[:, 2],
            a=a,
            ci=ci,
            w=W,
            m=mass_dark(a / plx_, np.exp(S[:, 0]) / YR, M1),
            abfg=S[:, 5:9],
        )
    return o


def wq(x, w, q=(0.16, 0.5, 0.84)):
    i = np.argsort(x)
    c = np.cumsum(w[i])
    return [float(x[i][min(np.searchsorted(c, v * c[-1]), len(x) - 1)]) for v in q]
