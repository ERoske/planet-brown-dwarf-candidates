"""Models for one lens event: one lens star, two far stars, or two lenses (a star with a planet), with or without the Earth's own motion.

This is a set of tools. load() reads and cleans the files of an event, Set() holds the light and solves the brightness of the
far star and the constant light for every file, A_ps() to A_2lpx() compute how much each kind of lens brightens the
light, and lm() climbs to the best fit. The bending itself is computed by the package VBMicrolensing (Bozza and
colleagues). A planet needs: two lenses beat one by 150 in chi-square and two far stars by 15, and the second lens
weighs under 3% of the star.
"""

import os

for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(k, "1")
import math, re, tarfile, time
import numpy as np
import VBMicrolensing

VB = VBMicrolensing.VBMicrolensing()
VB.Tol = 1e-2
VB.RelTol = 1e-3
# ---------------------------------------------------------------- settings
ROOT = os.environ.get("LENS_DATA", "lens_data")  # folder with the network's files, YEAR/KByyNNNN.tar.gz
TIE = float(
    os.environ.get("LENS_TIE", "0") or 0
)  # 0.1: the source may look 10% brighter or fainter from file to file, more costs chi2 (0 = free, the old behavior)
LOOSE = [
    float(x) for x in os.environ.get("LENS_LOOSE", "").split(",") if x
]  # start,end: keep poor-seeing points there, with errors x 1.5
TRANGE = [
    float(x) for x in os.environ.get("LENS_TRANGE", "").split(",") if x
]  # start,end: use only this part of the season
TOLF = 10 ** (0.4 * (28 - 20.0))  # flux of an I=20 star: slack for the blend


def tarpath(ev):
    y, n = re.match(r"(?:KMT-)?(20\d\d)-(?:BLG-)?(\d{4})$", ev).groups()
    return os.path.join(ROOT, y, f"KB{y[2:]}{n}.tar.gz")


def read(ev, bands="I"):
    """dict file -> array columns: t (HJD-2450000), dflux(+ = brighter), err, mag, merr, fwhm, sky, airmass"""
    out = {}
    with tarfile.open(tarpath(ev)) as t:
        for m in t.getmembers():
            b = os.path.basename(m.name)
            g = re.match(r"KMT([ACS])(\d\d)_([IV])\.pysis$", b)
            if not g or g.group(3) not in bands:
                continue
            txt = t.extractfile(m).read().decode("ascii", "replace")
            rows = []
            for l in txt.splitlines():
                if l.startswith("#") or not l.strip():
                    continue
                p = l.split()
                if len(p) < 8:
                    continue
                try:
                    rows.append([float(x) for x in p[:8]])
                except ValueError:
                    continue
            if len(rows) < 8:
                continue
            a = np.array(rows, float)
            a = a[np.all(np.isfinite(a), axis=1)]
            a = a[np.argsort(a[:, 0])]
            a[:, 0] -= 2450000.0 * (a[:, 0] > 2400000)
            a[:, 1] *= -1
            out[b.split(".")[0][3:]] = a  # e.g. C01_I
    return out


# ---------------------------------------------------------------- data
class Set:
    """concatenated whitened data; linear terms (source flux, constant, seeing slope) solved exactly for each file"""

    def __init__(s, files, seeing=True):
        s.names = [f["name"] for f in files]
        s.n = [len(f["t"]) for f in files]
        s.t = np.concatenate([f["t"] for f in files])
        s.f = np.concatenate([f["f"] for f in files])
        s.e = np.concatenate([f["e"] for f in files])
        s.z = np.concatenate([f["z"] for f in files])
        s.k = np.repeat(np.arange(len(files)), s.n)
        s.fref = np.array([f["fref"] for f in files])
        s.cut = np.concatenate([[0], np.cumsum(s.n)])
        s.tl = [float(x) for x in s.t]
        s.seeing = seeing
        s.white()

    def white(s):
        s.w = 1 / s.e
        s.Q = []
        d = s.f * s.w
        s.dp = np.empty_like(d)
        for i in range(len(s.n)):
            a, b = s.cut[i], s.cut[i + 1]
            o = s.w[a:b]
            cols = [o]
            if s.seeing and b - a > 40 and np.ptp(s.z[a:b]) > 1e-6:
                z = s.z[a:b] - np.average(s.z[a:b], weights=o * o)
                cols.append(o * z)
            q, _ = np.linalg.qr(np.array(cols).T)
            s.Q.append(q)
            s.dp[a:b] = d[a:b] - q @ (q.T @ d[a:b])

    def resid(s, A, full=False):
        K = len(s.n)
        N = len(s.t)
        r = np.zeros(N + 1 + (K if TIE and K > 1 else 0))
        fs = np.empty(K)
        x = A * s.w
        V = []
        aa = np.empty(K)
        ad = np.empty(K)
        for i in range(K):
            a, b = s.cut[i], s.cut[i + 1]
            q = s.Q[i]
            v = x[a:b] - q @ (q.T @ x[a:b])
            V.append(v)
            aa[i] = v @ v
            ad[i] = v @ s.dp[a:b]
        if TIE and K > 1:
            F0 = max(abs(ad.sum() / max(aa.sum(), 1e-12)), 1.0)
            for _ in range(2):
                v2 = (TIE * F0) ** 2
                F = (ad / (1 + v2 * aa)).sum() / max((aa / (1 + v2 * aa)).sum(), 1e-300)
                F0 = max(abs(F), 1.0)
            v2 = (TIE * F0) ** 2
            fs = (ad + F / v2) / (aa + 1 / v2)
            r[N + 1 :] = (fs - F) / math.sqrt(v2)
        else:
            fs = np.where(aa > 1e-12, ad / np.maximum(aa, 1e-12), 0.0)
        for i in range(K):
            a, b = s.cut[i], s.cut[i + 1]
            r[a:b] = s.dp[a:b] - fs[i] * V[i]
        # blend: the source cannot outshine the star seen at baseline by more than an I=20 star; nor be negative
        wgt = np.array(s.n, float)
        src = (fs * wgt).sum() / wgt.sum()
        base = (s.fref * wgt).sum() / wgt.sum()
        over = max(0.0, src - 1.05 * base - TOLF) / (0.05 * base + 0.5 * TOLF)
        r[N] = over if src > 0 else 30.0
        if not full:
            return r
        c = np.empty(len(s.n))
        for i in range(len(s.n)):
            a, b = s.cut[i], s.cut[i + 1]
            o = s.w[a:b] ** 2
            c[i] = np.average(s.f[a:b] - fs[i] * A[a:b], weights=o)
        return r, fs, c


def clean(a):
    b = a
    m = clean0(a)
    if LOOSE:
        x = (
            (b[:, 0] > LOOSE[0])
            & (b[:, 0] < LOOSE[1])
            & (b[:, 2] > 0)
            & (b[:, 5] > 1)
            & (b[:, 5] < 11)
            & (b[:, 4] < 0.35)
            & ~m
        )
        b = b.copy()
        b[x, 2] *= 1.5
        m = m | x
    return b[m]


def clean0(a):
    """drop bad nights: poor seeing, bright sky, big errors"""
    m = (a[:, 2] > 0) & (a[:, 5] < 8.0) & (a[:, 5] > 1.0) & (a[:, 7] < 3.0)
    if m.sum() < 20:
        m = a[:, 2] > 0
    tot = 10 ** (-0.4 * (a[:, 3] - 28))
    m &= ((a[:, 2] < 4 * np.median(a[m, 2])) | (a[:, 2] < 0.03 * tot)) & (
        (a[:, 6] < 5 * np.median(a[m, 6])) | (a[:, 2] < 0.02 * tot)
    )  # bright peaks have bigger errors: keep them
    return m


def load(ev, bands="I"):
    raw = read(ev, bands)
    F = []
    for k, a in sorted(raw.items()):
        a = clean(a)
        if TRANGE:
            a = a[(a[:, 0] > TRANGE[0]) & (a[:, 0] < TRANGE[1])]
        if len(a) < 15:
            continue
        tot = 10 ** (-0.4 * (a[:, 3] - 28))
        fref = float(np.median(tot - a[:, 1]))
        F.append(
            dict(
                name=k,
                t=a[:, 0],
                f=a[:, 1].copy(),
                e0=a[:, 2].copy(),
                e=a[:, 2].copy(),
                z=a[:, 5].copy(),
                fref=max(fref, 50.0),
                sky=a[:, 6],
            )
        )
    return F


def sub(files, keep):
    out = []
    for f, m in zip(files, keep):
        if m.sum() >= 5:
            out.append({k: (v[m] if isinstance(v, np.ndarray) else v) for k, v in f.items()})
    return out


def binned(files, tc, te, win, far=1.0, near=0.12, kinkbin=0.0):
    """average points: one per night far away, finer near the peak, (almost) raw in the kink"""
    out = []
    for f in files:
        t = f["t"]
        tau = np.abs(t - tc) / te
        h = np.where(tau > 2.0, far * 2 if te > 20 else far, np.where(tau > 0.5, min(far, 0.5), near))
        for a, b in win:
            h = np.where((t > a - 0.15 * (b - a) - 0.1) & (t < b + 0.15 * (b - a) + 0.1), kinkbin, h)
        key = np.where(
            h > 0, np.floor((t + 0.0) / np.maximum(h, 1e-6)) + 1e7 * np.round(h * 1000), -np.arange(len(t)) - 1.0
        )
        u, inv = np.unique(key, return_inverse=True)
        w = 1 / f["e"] ** 2
        W = np.bincount(inv, w)
        g = lambda x: np.bincount(inv, w * x) / W
        o = dict(name=f["name"], fref=f["fref"], t=g(t), f=g(f["f"]), e=1 / np.sqrt(W), z=g(f["z"]))
        s = np.argsort(o["t"])
        for k in ("t", "f", "e", "z"):
            o[k] = o[k][s]
        out.append(o)
    return out


# ---------------------------------------------------------------- magnifications
def pspl(u2):
    return (u2 + 2) / np.sqrt(u2 * (u2 + 4) + 1e-300)


def A_ps(p, t):
    return pspl(((t - p[0]) / p[2]) ** 2 + p[1] ** 2)


def A_fs(t0, u0, tE, lrho, tl):
    """single lens with a source of finite size (uniform disc)"""
    return np.array(VB.ESPLLightCurve([math.log(max(abs(u0), 1e-7)), math.log(tE), t0, lrho], tl)[0])


def A_px(p, tl, t0par):
    VB.t0_par_fixed = 1
    VB.t0_par = t0par
    return np.array(VB.PSPLLightCurveParallax([p[1], math.log(p[2]), p[0], p[3], p[4]], tl)[0])


def A_bs(p, t, tl):
    """two sources: t01,u01,tE,t02,u02,log qF[,log rho2]; sizes go with brightness: rho1 = rho2 / sqrt(qF) (same surface brightness)"""
    qf = math.exp(p[5])
    a1 = (
        A_fs(p[0], p[1], p[2], min(p[6] - 0.5 * p[5], 0.0), tl)
        if len(p) > 6
        else pspl(((t - p[0]) / p[2]) ** 2 + p[1] ** 2)
    )
    a2 = A_fs(p[3], p[4], p[2], p[6], tl) if len(p) > 6 else pspl(((t - p[3]) / p[2]) ** 2 + p[4] ** 2)
    return (a1 + qf * a2) / (1 + qf)


def conv(p):
    """t0,u0,tE,ln rho,alpha,ln s,ln q about the bright center -> VBMicrolensing order about the center of mass"""
    t0, u0, tE, lr, al, ls, lq = p[:7]
    s = math.exp(ls)
    q = math.exp(lq)
    xc = 0.0
    if s > 1:
        xc = -q / (1 + q) * (s - 1 / s)
    w = min(max(s - 1, 0), 1.0)
    w = w * w * (3 - 2 * w)
    g = (1 + q) ** (0.5 * w)
    tE = tE * g
    u0 = u0 / g
    return [ls, lq, u0 + xc * math.sin(al), al, lr - math.log(g), math.log(tE), t0 + xc * math.cos(al) * tE]


def A_2l(p, tl):
    return np.array(VB.BinaryLightCurve(conv(p), tl)[0])


def A_2lpx(p, tl, t0par):
    VB.t0_par_fixed = 1
    VB.t0_par = t0par
    return np.array(VB.BinaryLightCurveParallax(conv(p) + [p[7], p[8]], tl)[0])


# ---------------------------------------------------------------- least squares
def lm(fun, p, step, lo, hi, big, nit=20, tol=0.1, lam=1e-2, tmax=20.0):
    t_ = time.perf_counter()
    p = np.clip(np.array(p, float), lo, hi)
    n = len(p)
    r = fun(p)
    c = r @ r
    stall = 0
    for it in range(nit):
        if time.perf_counter() - t_ > tmax:
            break
        J = np.empty((len(r), n))
        for i in range(n):
            h = step[i] if p[i] + step[i] <= hi[i] else -step[i]
            x = p.copy()
            x[i] += h
            J[:, i] = (fun(x) - r) / h
        A = J.T @ J
        g = J.T @ r
        D = np.maximum(np.diag(A), 1e-9 * np.diag(A).max() + 1e-12)
        c0 = c
        ok = False
        for tr in range(5):
            try:
                d = -np.linalg.solve(A + lam * np.diag(D), g)
            except np.linalg.LinAlgError:
                lam *= 10
                continue
            d *= min(1.0, 1 / np.max(np.abs(d) / big)) if np.any(d) else 1.0
            x = np.clip(p + d, lo, hi)
            rn = fun(x)
            cn = rn @ rn
            if cn < c:
                p, r, c = x, rn, cn
                lam = max(lam / 6, 1e-7)
                ok = True
                break
            lam *= 6
        if not ok or c0 - c < tol:
            stall += 1
            if stall >= (1 if not ok else 2):
                break
        else:
            stall = 0
    return p, c
