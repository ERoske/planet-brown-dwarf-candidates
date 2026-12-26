"""A second set of orbit tools, written by the skeptic without looking at far_orbit_fit.py.

Two programs that share no code are unlikely to make the same mistake. This one walks a body in steps of 20 days under the pull
of the Sun and the four giant planets, whose places come from JPL Horizons (PLANETS: vec.npz with t, X, V, barycentric, every 20 days).
Orbit(ra, dec, mjd, sig).go() fits the dots; res() gives the misses in arcseconds, and predict() later places with
their errors. Units: Earth-Sun distances and days, positions seen from the center of mass of the solar system.
"""

import os, warnings
import numpy as np
from numba import njit

# ---------------------------------------------------------------- settings
PLANETS = os.environ.get("PLANET_VECTORS", "vec.npz")
warnings.filterwarnings("ignore")
K2 = 0.01720209895**2
CL = 173.144632674
AS = np.pi / 648000
_z = np.load(PLANETS)
TG = _z["t"]
H = 20.0
GM = K2 * np.array(
    [
        1 + 1 / 6023600.0 + 1 / 408523.71 + 1 / 328900.56 + 1 / 3098708.0,
        1 / 1047.3486,
        1 / 3497.898,
        1 / 22902.98,
        1 / 19412.24,
    ]
)
GMT = GM.sum()
XB = _z["X"].transpose(1, 0, 2).copy()
VB = _z["V"].transpose(1, 0, 2).copy()  # (time, body, 3)
XM = 0.5 * (XB[:-1] + XB[1:]) + H / 8 * (VB[:-1] - VB[1:])  # Hermite half-way points


@njit(cache=False)
def acc(x, y, z, B, gm):
    ax = ay = az = 0.0
    for k in range(5):
        dx, dy, dz = B[k, 0] - x, B[k, 1] - y, B[k, 2] - z
        r2 = dx * dx + dy * dy + dz * dz
        f = gm[k] / (r2 * np.sqrt(r2))
        ax += f * dx
        ay += f * dy
        az += f * dz
    return ax, ay, az


@njit(cache=False)
def walk(s, k0, k1, XB, XM, gm, S):
    """fill S[k] = state (6) from node k0 to node k1 (either way)"""
    d = 1 if k1 >= k0 else -1
    h = 20.0 * d
    S[k0] = s
    x = s.copy()
    k = k0
    while k != k1:
        B0, Bm, B1 = XB[k], XM[k if d > 0 else k - 1], XB[k + d]
        a = acc(x[0], x[1], x[2], B0, gm)
        v2 = (x[3] + h / 2 * a[0], x[4] + h / 2 * a[1], x[5] + h / 2 * a[2])
        b = acc(x[0] + h / 2 * x[3], x[1] + h / 2 * x[4], x[2] + h / 2 * x[5], Bm, gm)
        v3 = (x[3] + h / 2 * b[0], x[4] + h / 2 * b[1], x[5] + h / 2 * b[2])
        c = acc(x[0] + h / 2 * v2[0], x[1] + h / 2 * v2[1], x[2] + h / 2 * v2[2], Bm, gm)
        v4 = (x[3] + h * c[0], x[4] + h * c[1], x[5] + h * c[2])
        e = acc(x[0] + h * v3[0], x[1] + h * v3[1], x[2] + h * v3[2], B1, gm)
        n = x.copy()
        for i in range(3):
            n[i] = x[i] + h / 6 * (x[3 + i] + 2 * v2[i] + 2 * v3[i] + v4[i])
            n[3 + i] = x[3 + i] + h / 6 * (a[i] + 2 * b[i] + 2 * c[i] + e[i])
        x = n
        k += d
        S[k] = x


@njit(cache=False)
def herm(S, t0, t):
    u = (t - t0) / 20.0
    k = int(np.floor(u))
    k = min(max(k, 0), S.shape[0] - 2)
    f = u - k
    g = 1 - f
    o = np.empty(3)
    for i in range(3):
        o[i] = (
            (1 + 2 * f) * g * g * S[k, i]
            + f * g * g * 20.0 * S[k, 3 + i]
            + f * f * (3 - 2 * f) * S[k + 1, i]
            - f * f * g * 20.0 * S[k + 1, 3 + i]
        )
    return o


@njit(cache=False)
def look(s, k0, ka, kb, XB, XM, gm, t0, tt, E):
    """unit vectors and distances of the body as seen at tt from E (light time included)"""
    S = np.zeros((XB.shape[0], 6))
    walk(s, k0, ka, XB, XM, gm, S)
    walk(s, k0, kb, XB, XM, gm, S)
    D = np.empty((len(tt), 4))
    for j in range(len(tt)):
        rho = 0.0
        for _ in range(4):
            p = herm(S, t0, tt[j] - rho / 173.144632674)
            d = p - E[j]
            rho = np.sqrt(d[0] ** 2 + d[1] ** 2 + d[2] ** 2)
        D[j, :3] = d / rho
        D[j, 3] = rho
    return D


def nodes(tt, k0):
    return max(int(np.floor((min(tt.min(), TG[k0]) - 1 - TG[0]) / H)) - 0, 0), min(
        int(np.ceil((max(tt.max(), TG[k0]) - TG[0]) / H)), len(TG) - 1
    )


SITES = dict(
    W84=(-70.80489, -30.16606, 2215.0),
    T14=(-155.468876, 19.825252, 4204.0),
    T09=(-155.476, 19.8255, 4163.0),
    I11=(-70.73669, -30.24075, 2722.0),
    GEO=None,
)
_ec = {}


def observer(mjd_utc, site="W84"):
    """barycentric observer position (n,3) and TDB mjd"""
    from astropy.time import Time
    from astropy.coordinates import EarthLocation, get_body_barycentric
    import astropy.units as u
    from astropy.utils import iers

    iers.conf.auto_download = False
    iers.conf.iers_degraded_accuracy = "ignore"
    t = Time(np.atleast_1d(np.asarray(mjd_utc, float)), format="mjd", scale="utc")
    E = get_body_barycentric("earth", t, ephemeris="builtin").xyz.to_value(u.au).T
    tt = t.tdb.mjd
    if SITES[site] is not None:
        L = EarthLocation.from_geodetic(SITES[site][0] * u.deg, SITES[site][1] * u.deg, SITES[site][2] * u.m)
        E = E + L.get_gcrs_posvel(t)[0].xyz.to_value(u.au).T
    return np.ascontiguousarray(E), np.ascontiguousarray(tt)


def unit(ra, dec):
    r, d = np.radians(ra), np.radians(dec)
    return np.stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)], -1)


def radec(u):
    return np.degrees(np.arctan2(u[..., 1], u[..., 0])) % 360, np.degrees(
        np.arcsin(u[..., 2] / np.sqrt((u[..., :3] ** 2).sum(-1)))
    )


class Orbit:
    """fit of dots (ra, dec deg; mid-exposure mjd utc; sig arcsec). prior = weak pull to a bound, nearly round orbit; matters only for one-season fits"""

    def __init__(s, ra, dec, mjd, sig, k0=None, base=None, obs=None, vr=0.35):
        s.ra, s.dec, s.mjd = [np.asarray(x, float) for x in (ra, dec, mjd)]
        s.sig = np.broadcast_to(np.asarray(sig, float), s.ra.shape)
        s.E, s.tt = observer(s.mjd) if obs is None else obs
        s.vr = vr
        s.k0 = int(round((np.median(s.tt) - TG[0]) / H)) if k0 is None else k0
        s.t0 = TG[s.k0]
        if base is None:
            j = np.argmin(abs(s.tt - s.t0))
            s.c = unit(s.ra[j], s.dec[j])
            s.E0 = s.E[j].copy()
        else:
            s.k0, s.t0, s.c, s.E0 = base.k0, base.t0, base.c, base.E0
        s.e = np.array([-s.c[1], s.c[0], 0]) / np.hypot(s.c[0], s.c[1])
        s.n = np.cross(s.c, s.e)
        s.u = unit(s.ra, s.dec)
        s.kk = nodes(s.tt, s.k0)
        d = np.radians(s.dec)
        r = np.radians(s.ra)
        s.ee = np.stack([-np.sin(r), np.cos(r), 0 * r], -1)
        s.nn = np.stack([-np.sin(d) * np.cos(r), -np.sin(d) * np.sin(r), np.cos(d)], -1)

    def state(s, p):
        return np.r_[s.E0 + (s.c + p[0] * s.e + p[1] * s.n) / p[2], (p[3] * s.e + p[4] * s.n + p[5] * s.c) / p[2]]

    def sky(s, p, tt=None, E=None):
        tt = s.tt if tt is None else tt
        E = s.E if E is None else E
        kk = nodes(tt, s.k0)
        return look(s.state(p), s.k0, kk[0], kk[1], XB, XM, GM, TG[0], tt, E)

    def res(s, p):
        """tangent-plane misses (observed - computed) in arcsec, (n,2)"""
        D = s.sky(p)[:, :3]
        return np.c_[-(D * s.ee).sum(1), -(D * s.nn).sum(1)] / AS

    def full(s, p):
        r = (s.res(p) / s.sig[:, None]).ravel()
        S = s.state(p)
        q, v = S[:3] - XB[s.k0, 0], S[3:]
        R = np.linalg.norm(q)
        ve = np.sqrt(2 * GMT / R)
        return np.r_[r, (v @ q / R) / (s.vr * ve), 8 * max(0.0, np.linalg.norm(v) / ve - 0.99)]

    STEP = np.array([2e-7, 2e-7, 2e-6, 2e-9, 2e-9, 2e-8])

    def jac(s, f, p):
        return np.stack([(f(p + h) - f(p - h)) / (2 * h.sum()) for h in np.diag(s.STEP)], 1)

    def start(s, r):
        g = 1 / r
        x = np.c_[(s.u @ s.e) / (s.u @ s.c), (s.u @ s.n) / (s.u @ s.c)]
        par = s.E - s.E0
        y = x + g * np.c_[par @ s.e, par @ s.n]
        d = s.tt - s.t0
        A = np.c_[np.ones(len(d)), d]
        w = 1 / s.sig[:, None]
        c = np.linalg.lstsq(A * w, y * w, rcond=None)[0]
        return np.array([c[0, 0], c[0, 1], g, c[1, 0], c[1, 1], 0.0])

    def go(s, p0=None, r0=(30, 38, 48), nit=40):
        best = None
        for p in ([np.array(p0, float)] if p0 is not None else [s.start(r) for r in r0]):
            lam = 1e-3
            f = s.full(p)
            c = f @ f
            for it in range(nit):
                J = s.jac(s.full, p)
                A = J.T @ J
                g = J.T @ f
                D = np.sqrt(np.diag(A))
                D[D == 0] = 1
                ok = False
                for _ in range(12):
                    try:
                        dp = -np.linalg.solve(A / np.outer(D, D) + lam * np.eye(6), g / D) / D
                    except np.linalg.LinAlgError:
                        lam *= 10
                        continue
                    q = p + dp
                    if not (0.0005 < q[2] < 0.2):
                        lam *= 10
                        continue
                    f2 = s.full(q)
                    c2 = f2 @ f2
                    if np.isfinite(c2) and c2 < c:
                        ok = True
                        break
                    lam *= 6
                if not ok:
                    break
                dc = c - c2
                p, f, c = q, f2, c2
                lam = max(lam / 10, 1e-12)
                if dc < 1e-6 * max(c, 1):
                    break
            if best is None or c < best[0]:
                best = (c, p)
        s.p = best[1]
        J = s.jac(s.full, s.p)
        s.cov = np.linalg.pinv(J.T @ J)
        s.R = s.res(s.p)
        s.chi2 = ((s.R / s.sig[:, None]) ** 2).sum()
        s.dof = max(2 * len(s.ra) - 6, 1)
        s.rms = np.sqrt((s.R**2).mean())
        return s

    def predict(s, mjd, site="W84", obs=None):
        """ra, dec, 2x2 covariance (arcsec^2, east/north), distance"""
        E, tt = observer(mjd, site) if obs is None else obs
        D = s.sky(s.p, tt, E)
        ra, de = radec(D)
        r, d = np.radians(ra), np.radians(de)
        e = np.stack([-np.sin(r), np.cos(r), 0 * r], -1)
        n = np.stack([-np.sin(d) * np.cos(r), -np.sin(d) * np.sin(r), np.cos(d)], -1)
        f = lambda p: (lambda Q: np.c_[(Q * e).sum(1), (Q * n).sum(1)].ravel() / AS)(s.sky(p, tt, E)[:, :3])
        J = s.jac(f, s.p)
        C = J @ s.cov @ J.T
        m = len(tt)
        return ra, de, np.array([C[2 * i : 2 * i + 2, 2 * i : 2 * i + 2] for i in range(m)]), D[:, 3], C

    def elements(s, p=None):
        S = s.state(s.p if p is None else p)
        return kepler(S[:3], S[3:])  # barycentric


EPS = np.radians(84381.448 / 3600)
RX = np.array([[1, 0, 0], [0, np.cos(EPS), np.sin(EPS)], [0, -np.sin(EPS), np.cos(EPS)]])  # equatorial -> ecliptic


def kepler(x, v, mu=GMT):
    x, v = RX @ x, RX @ v
    r = np.linalg.norm(x)
    h = np.cross(x, v)
    hn = np.linalg.norm(h)
    ev = np.cross(v, h) / mu - x / r
    e = np.linalg.norm(ev)
    a = 1 / (2 / r - v @ v / mu)
    inc = np.degrees(np.arccos(h[2] / hn))
    om = np.degrees(np.arctan2(h[0], -h[1])) % 360
    N = np.array([np.cos(np.radians(om)), np.sin(np.radians(om)), 0])
    w = np.degrees(np.arctan2(np.cross(N, ev) @ h / hn, N @ ev)) % 360
    nu = np.degrees(np.arctan2(np.cross(ev, x) @ h / hn, ev @ x)) % 360
    return dict(a=a, e=e, i=inc, om=om, w=w, nu=nu, r=r, q=a * (1 - e))


def fromkep(a, e, i, om, w, M, mu=K2):
    """heliocentric ecliptic elements (deg) -> equatorial position, velocity"""
    M = np.radians(M) % (2 * np.pi)
    E = M + e * np.sin(M)
    for _ in range(80):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    n = np.sqrt(mu / a**3)
    b = np.sqrt(1 - e * e)
    r = a * (1 - e * np.cos(E))
    X = np.array([a * (np.cos(E) - e), a * b * np.sin(E), 0])
    V = np.array([-n * a * a / r * np.sin(E), n * a * a / r * b * np.cos(E), 0])
    i, om, w = np.radians([i, om, w])
    c, s = np.cos, np.sin
    R = np.array(
        [
            [c(om) * c(w) - s(om) * s(w) * c(i), -c(om) * s(w) - s(om) * c(w) * c(i), 0],
            [s(om) * c(w) + c(om) * s(w) * c(i), -s(om) * s(w) + c(om) * c(w) * c(i), 0],
            [s(w) * s(i), c(w) * s(i), 0],
        ]
    )
    return RX.T @ (R @ X), RX.T @ (R @ V)
