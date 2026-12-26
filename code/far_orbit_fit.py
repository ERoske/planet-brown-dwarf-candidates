"""Orbits of small worlds beyond Neptune: where is a body that has these dots on the sky?

Used by far_link.py. One part places the Sun, the four giant planets and the telescope (package pyerfa). The
other part moves a body along under the pull of all of them. Fit() finds the path through a set of dots (ra, dec in degrees, time in MJD,
error in arcseconds) and says how large and how round the orbit is; predict() gives later places with a cloud of
possible ones around them. Units: Earth-Sun distances and days.
"""

import erfa
import numpy as np
from numba import njit
from scipy.optimize import least_squares

GM = 0.01720209895**2
C = 173.1446327
MPL = {5: 1 / 1047.348644, 6: 1 / 3497.9018, 7: 1 / 22902.98, 8: 1 / 19412.26}
GMS = GM * (1 + 1 / 6023600 + 1 / 408523.7 + 1 / 328900.56 + 1 / 3098703.6)  # Sun + inner planets
GMT = GMS + GM * sum(MPL.values())


def planets(mjd):
    """heliocentric positions of the 4 giants, shape (4, n, 3), mjd in TT"""
    return np.array([erfa.plan94(2400000.5, np.atleast_1d(mjd), k)["p"] for k in (5, 6, 7, 8)])


def sunbary(mjd):
    h, b = erfa.epv00(2400000.5, np.atleast_1d(mjd))
    return b["p"] - h["p"]


LON, LAT, ALT = np.radians(-70.80489), np.radians(-30.16606), 2215.0


def observer(mjd_utc, lon=LON, lat=LAT, alt=ALT):
    """barycentric position (au) of the observatory; returns pos (n,3), mjd_tt"""
    m = np.atleast_1d(np.asarray(mjd_utc, float))
    tt = m + (37.0 + 32.184 - (m < 57754) * 1.0 - (m < 57204) * 1.0 - (m < 56109) * 1.0) / 86400
    h, b = erfa.epv00(2400000.5, tt)
    gd = erfa.gd2gc(1, lon, lat, alt)
    era = erfa.era00(2400000.5, m)
    pn = erfa.pnm06a(2400000.5, tt)
    c, s = np.cos(era), np.sin(era)
    xyz = np.stack([c * gd[0] - s * gd[1], s * gd[0] + c * gd[1], np.full(len(m), gd[2])], 1)
    # rotate from true-of-date (ERA+ approx equation of origins) to GCRS
    eo = erfa.eo06a(2400000.5, tt)
    g = era - eo
    c, s = np.cos(g), np.sin(g)
    xyz = np.stack([c * gd[0] - s * gd[1], s * gd[0] + c * gd[1], np.full(len(m), gd[2])], 1)
    geo = np.einsum("nji,nj->ni", pn, xyz) / 149597870700.0
    return b["p"] + geo, tt


EPS = np.radians(84381.448 / 3600)
RE = np.array([[1, 0, 0], [0, np.cos(EPS), -np.sin(EPS)], [0, np.sin(EPS), np.cos(EPS)]])


def kep2state(a, e, i, om, w, M, mu=GM):
    """angles in deg, a<0 for hyperbolic not supported; returns heliocentric equatorial pos, vel"""
    a, e, i, om, w, M = [np.asarray(x, float) for x in (a, e, i, om, w, M)]
    M = np.radians(M)
    E = M + e * np.sin(M)
    for _ in range(60):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    n = np.sqrt(mu / a**3)
    ce, se = np.cos(E), np.sin(E)
    b = np.sqrt(1 - e**2)
    x, y = a * (ce - e), a * b * se
    r = a * (1 - e * ce)
    vx, vy = -n * a * a / r * se, n * a * a / r * b * ce
    i, om, w = np.radians(i), np.radians(om), np.radians(w)
    P = np.stack(
        [
            np.cos(om) * np.cos(w) - np.sin(om) * np.sin(w) * np.cos(i),
            np.sin(om) * np.cos(w) + np.cos(om) * np.sin(w) * np.cos(i),
            np.sin(w) * np.sin(i),
        ],
        -1,
    )
    Q = np.stack(
        [
            -np.cos(om) * np.sin(w) - np.sin(om) * np.cos(w) * np.cos(i),
            -np.sin(om) * np.sin(w) + np.cos(om) * np.cos(w) * np.cos(i),
            np.cos(w) * np.sin(i),
        ],
        -1,
    )
    p = P * x[..., None] + Q * y[..., None]
    v = P * vx[..., None] + Q * vy[..., None]
    return p @ RE.T, v @ RE.T


def state2kep(p, v, mu=GM):
    p, v = p @ RE, v @ RE
    r = np.linalg.norm(p, axis=-1)
    h = np.cross(p, v)
    hn = np.linalg.norm(h, axis=-1)
    ev = np.cross(v, h) / mu - p / r[..., None]
    e = np.linalg.norm(ev, axis=-1)
    a = 1 / (2 / r - (v**2).sum(-1) / mu)
    inc = np.degrees(np.arccos(h[..., 2] / hn))
    om = np.degrees(np.arctan2(h[..., 0], -h[..., 1])) % 360
    n = np.stack([np.cos(np.radians(om)), np.sin(np.radians(om)), 0 * om], -1)
    w = np.degrees(np.arctan2((np.cross(n, ev) * h).sum(-1) / hn, (n * ev).sum(-1))) % 360
    nu = np.degrees(np.arctan2((np.cross(ev, p) * h).sum(-1) / hn, (ev * p).sum(-1))) % 360
    return a, e, inc, om, w, nu


def acc(p, P, m=np.array(list(MPL.values()))):
    """barycentric acceleration on test bodies p (n,3); P (5,3) = Sun then the giants, barycentric"""
    d = P[0] - p
    a = GMS * d / (np.linalg.norm(d, axis=1) ** 3)[:, None]
    for k in range(4):
        d = P[k + 1] - p
        a = a + GM * m[k] * d / (np.linalg.norm(d, axis=1) ** 3)[:, None]
    return a


def bodies(T):
    S = sunbary(T)
    return np.concatenate([S[:, None], planets(T).transpose(1, 0, 2) + S[:, None]], 1)


def nbody(p, v, t0, t1, h=10.0):
    """RK4 in the barycentric frame from t0 to t1 (mjd tt); returns state at t1"""
    n = max(1, int(np.ceil(abs(t1 - t0) / h)))
    h = (t1 - t0) / n
    T = t0 + h * np.arange(2 * n + 1) / 2
    P = bodies(T)
    p, v = p.copy(), v.copy()
    for k in range(n):
        a1 = acc(p, P[2 * k])
        v2 = v + h / 2 * a1
        a2 = acc(p + h / 2 * v, P[2 * k + 1])
        v3 = v + h / 2 * a2
        a3 = acc(p + h / 2 * v2, P[2 * k + 1])
        v4 = v + h * a3
        a4 = acc(p + h * v3, P[2 * k + 2])
        p = p + h / 6 * (v + 2 * v2 + 2 * v3 + v4)
        v = v + h / 6 * (a1 + 2 * a2 + 2 * a3 + a4)
    return p, v


def h2b(p, v, t):
    """heliocentric to barycentric state at mjd tt; Sun's velocity by central difference over 0.2 d"""
    return p + sunbary(t), v + (sunbary(t + 0.1) - sunbary(t - 0.1)) / 0.2


def radec(d):
    return np.degrees(np.arctan2(d[..., 1], d[..., 0])) % 360, np.degrees(
        np.arcsin(d[..., 2] / np.linalg.norm(d, axis=-1))
    )


def unit(ra, dec):
    r, e = np.radians(ra), np.radians(dec)
    return np.stack([np.cos(e) * np.cos(r), np.cos(e) * np.sin(r), np.sin(e)], -1)


def ephem(p, v, tref, mjd_utc):
    """astrometric RA, Dec, distance from observer and from barycentre at one time, from barycentric state at tref"""
    E, tt = observer(mjd_utc)
    q, w = nbody(p, v, tref, tt[0])
    d = q - E[0]
    rho = np.linalg.norm(d, axis=1)
    for _ in range(2):
        d = q - w * (rho / C)[:, None] - E[0]
        rho = np.linalg.norm(d, axis=1)
    r, e = radec(d)
    return r, e, rho, np.linalg.norm(q, axis=1)


MU = np.array([GMS] + [GM * m for m in MPL.values()])


@njit(cache=True)
def _rk(X, V, H, B, out, reset, mu, n):
    P = np.zeros((n, 3))
    W = np.zeros((n, 3))
    x = X.copy()
    v = V.copy()

    def acc(q, b):
        a = np.zeros(3)
        for k in range(5):
            dx = b[k, 0] - q[0]
            dy = b[k, 1] - q[1]
            dz = b[k, 2] - q[2]
            r2 = dx * dx + dy * dy + dz * dz
            f = mu[k] / (r2 * np.sqrt(r2))
            a[0] += f * dx
            a[1] += f * dy
            a[2] += f * dz
        return a

    for s in range(len(H)):
        if reset[s]:
            x = X.copy()
            v = V.copy()
        h = H[s]
        if h != 0:
            a1 = acc(x, B[s, 0])
            v2 = v + h / 2 * a1
            a2 = acc(x + h / 2 * v, B[s, 1])
            v3 = v + h / 2 * a2
            a3 = acc(x + h / 2 * v2, B[s, 1])
            v4 = v + h * a3
            a4 = acc(x + h * v3, B[s, 2])
            x = x + h / 6 * (v + 2 * v2 + 2 * v3 + v4)
            v = v + h / 6 * (a1 + 2 * a2 + 2 * a3 + a4)
        if out[s] >= 0:
            P[out[s]] = x
            W[out[s]] = v
    return P, W


@njit(cache=True)
def _many(X, V, H, B, out, reset, mu, n):
    P = np.zeros((len(X), n, 3))
    W = np.zeros((len(X), n, 3))
    for i in range(len(X)):
        P[i], W[i] = _rk(X[i], V[i], H, B, out, reset, mu, n)
    return P, W


class Path:
    def __init__(s, t0, tt, hmax=20.0):
        tt = np.asarray(tt, float)
        s.n = len(tt)
        H, T, O, R = [], [], [], []
        for side in (1, -1):
            z = np.argsort(tt)
            z = z[tt[z] >= t0] if side == 1 else z[tt[z] < t0][::-1]
            t = t0
            first = True
            for j in z:
                d = tt[j] - t
                k = max(1, int(np.ceil(abs(d) / hmax)))
                h = d / k
                for q in range(k):
                    H.append(h)
                    T.append(t + q * h)
                    O.append(j if q == k - 1 else -1)
                    R.append(first)
                    first = False
                t = tt[j]
        s.H = np.array(H)
        T = np.array(T)
        st = np.stack([T, T + s.H / 2, T + s.H], 1)
        s.B = bodies(st.ravel()).reshape(len(T), 3, 5, 3)
        s.O = np.array(O, np.int64)
        s.R = np.array(R, bool)

    def run(s, X, V):
        return _rk(X, V, s.H, s.B, s.O, s.R, MU, s.n)

    def many(s, X, V):
        return _many(X, V, s.H, s.B, s.O, s.R, MU, s.n)


def sight(P, W, E, lt0):
    """apparent direction with light time measured from the reference epoch's own light time lt0"""
    D = P - E
    rho = np.sqrt((D * D).sum(-1))
    for _ in range(2):
        D = P - W * (rho / C - lt0)[..., None] - E
        rho = np.sqrt((D * D).sum(-1))
    return D / rho[..., None]


AS = np.pi / 180 / 3600


class Fit:
    def __init__(s, ra, dec, mjd, sig, loc=None, ref=None):
        """mjd = mid-exposure UTC; sig in arcsec per axis; loc optional per-point observer positions (n,3) barycentric"""
        s.ra, s.dec, s.mjd, s.sig = [np.asarray(x, float) for x in (ra, dec, mjd, sig)]
        s.sig = np.broadcast_to(s.sig, s.ra.shape)
        s.E, s.tt = observer(s.mjd) if loc is None else loc
        s.t0 = np.median(s.tt)
        s.u = unit(s.ra, s.dec)
        c = s.u[np.argmin(abs(s.tt - s.t0))]
        s.c = c
        s.e = np.array([-c[1], c[0], 0]) / np.hypot(c[0], c[1])
        s.n = np.cross(c, s.e)
        s.E0 = s.E[np.argmin(abs(s.tt - s.t0))]
        if ref is not None:
            s.t0, s.c, s.E0 = ref.t0, ref.c, ref.E0
            s.e = np.array([-s.c[1], s.c[0], 0]) / np.hypot(s.c[0], s.c[1])
            s.n = np.cross(s.c, s.e)
        s.dt = s.tt - s.t0
        s.nb = np.ptp(s.tt) > 80
        c = s.c
        s.x = np.c_[(s.u @ s.e) / (s.u @ c), (s.u @ s.n) / (s.u @ c)]

    def state(s, p):
        """barycentric X, V at t0 from p = a,b,g,adot,bdot,gdot with geometry X = E0 + (c + a e + b n)/g"""
        a, b, g, ad, bd, gd = p
        X = s.E0 + (s.c + a * s.e + b * s.n) / g
        V = (gd * s.c + ad * s.e + bd * s.n) / g
        return X, V

    def pred(s, p, tt=None, E=None, taylor=None):
        X, V = s.state(p)
        tt = s.tt if tt is None else tt
        E = s.E if E is None else E
        d = tt - s.t0
        tay = (not s.nb) if taylor is None else taylor
        if tay:
            r = np.linalg.norm(X)
            A = -GMT * X / r**3
            J = -GMT * (V / r**3 - 3 * X * (X @ V) / r**5)
            rho = np.linalg.norm(X - E, axis=1)
            for _ in range(2):
                q = (d - (rho - 1 / p[2]) / C)[:, None]
                Y = X + V * q + A * q**2 / 2 + J * q**3 / 6
                D = Y - E
                rho = np.linalg.norm(D, axis=1)
            return D / rho[:, None]
        key = id(tt) if tt is s.tt else None
        if key is not None:
            if getattr(s, "path", None) is None:
                s.path = Path(s.t0, tt)
            ph = s.path
        else:
            ph = Path(s.t0, tt)
        P, W = ph.run(X, V)
        return sight(P, W, E, 1 / p[2] / C)

    def resid(s, p, full=False):
        D = s.pred(p)
        z = D @ s.c
        x = np.c_[(D @ s.e) / z, (D @ s.n) / z]
        r = (s.x - x) / AS / s.sig[:, None]
        if full:
            return r * s.sig[:, None]
        X, V = s.state(p)
        rr = np.linalg.norm(X)
        ve = np.sqrt(2 * GMT / rr)
        vr = V @ X / rr
        vv = np.linalg.norm(V) / ve
        return np.r_[r.ravel(), vr / (0.35 * ve), 5 * max(0, vv - 0.98)]

    def go(s, r0=40.0, p0=None):
        best = None
        for r in np.atleast_1d(r0):
            if p0 is None:
                g = 1 / r
                # linear start: remove parallax at distance r
                y = s.x + g * np.c_[(s.E - s.E0) @ s.e, (s.E - s.E0) @ s.n]
                A = np.c_[np.ones(len(s.dt)), s.dt]
                W = 1 / s.sig
                cx = np.linalg.lstsq(A * W[:, None], y * W[:, None], rcond=None)[0]
                p = np.array([cx[0, 0], cx[0, 1], g, cx[1, 0], cx[1, 1], 0.0])
            else:
                p = np.array(p0, float)
            sc = np.array([1e-6, 1e-6, 1e-3, 1e-7, 1e-7, 1e-6])
            try:
                f = least_squares(s.resid, p, x_scale=sc, method="trf", max_nfev=60, loss="soft_l1", f_scale=3.0)
            except Exception:
                continue
            if best is None or f.cost < best.cost:
                best = f
        s.f = best
        s.p = best.x
        J = best.jac
        s.cov = np.linalg.pinv(J.T @ J)
        R = s.resid(s.p, True)
        s.rms = np.sqrt((R**2).mean())
        s.chi2 = ((R / s.sig[:, None]) ** 2).sum()
        s.R = R
        return s

    def elements(s, p=None):
        X, V = s.state(s.p if p is None else p)
        a, e, i, om, w, nu = state2kep(X[None], V[None], GMT)
        return a[0], e[0], i[0], np.linalg.norm(X), a[0] * (1 - e[0])

    def predict(s, mjd, nclone=60, seed=0):
        """RA, Dec at new times and the clone cloud (nclone,len,2)"""
        E, tt = observer(mjd)
        D = s.pred(s.p, tt, E, taylor=False)
        rng = np.random.default_rng(seed)
        C = rng.multivariate_normal(s.p, s.cov, nclone)
        return D, np.array([s.pred(c, tt, E, taylor=False) for c in C])
