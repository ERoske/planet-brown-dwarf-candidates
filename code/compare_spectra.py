"""Is a faint dot a cold failed star, or something that only looks like one?

A set of tools that the skeptic used on light from NASA's SPHEREx satellite, which splits the light of the whole sky into
about 100 colors. All spectra are light per frequency (microjansky) against wavelength (micrometers).

  load(), binit()   read the measurements of one place (columns: wavelength, width, flux, error, ..., flag in column 9) and average
                    them in steps as wide as one SPHEREx channel, with errors stretched where the pictures disagree
  Temp              turns the spectrum of a known object into a smooth curve
  fit1()            how badly a known object, scaled up or down, misses the spectrum
  quasar_grid(), galfit(), simple(), red_grid()   the impostors: quasars with dust, mixtures of galaxies at every distance,
                    plain slopes and glows, stars behind dust
  water(), CH4      how deep the bands of steam are, and where methane swallows light

A candidate passes if a known failed star beats every impostor and its own gaps are clearly there.
galaxies() wants a folder with galaxy spectra as text files (wavelength in angstroms, flux). We used the 12 FSPS shapes that come with
the program EAZY. They are not ours, so they are not included.
"""

import glob, os
import numpy as np
from scipy.optimize import nnls

# ---------------------------------------------------------------- settings
SPECTRA = os.environ.get("SPHEREX_SPECTRA", "spectra")  # folder with NAME.npy, one for each place
GALAXIES = os.environ.get("GALAXY_SPECTRA", "galaxies")  # folder with galaxy spectra as text


# ---------- bins: one SPHEREx channel wide below 3.82, two and a half channels wide above
def _edges():
    e = [0.76]
    while e[-1] < 4.95:
        l = e[-1]
        R = 41.0 if l < 2.42 else 35.0 if l < 3.82 else 45.0
        e.append(l * (1 + 1 / R))
    return np.array(e)


ED = _edges()
BC = np.sqrt(ED[1:] * ED[:-1])


def load(id, d=SPECTRA):
    o = np.load("%s/%s.npy" % (d, id))
    l, f, e = o[:, 0], o[:, 2], o[:, 3]
    good = np.isfinite(f) & np.isfinite(e) & (e > 0) & (o[:, 8] == 0)
    # drop pictures much noisier than their neighbors in wavelength
    lg = np.log(l)
    keep = good.copy()
    for i in np.where(good)[0]:
        k = good & (np.abs(lg - lg[i]) < 0.04)
        keep[i] = e[i] < 3.0 * np.median(e[k])
    return l[keep], f[keep], e[keep]


def binit(l, f, e, k0=1.0, ed=ED):
    """robust weighted mean per bin; the error is widened where pictures scatter more than their own errors"""
    n = len(ed) - 1
    F = np.full(n, np.nan)
    E = F.copy()
    L = F.copy()
    M = np.zeros(n, int)
    for b in range(n):
        k = (l >= ed[b]) & (l < ed[b + 1])
        if k.sum() < 1:
            continue
        x, y, s = l[k], f[k], e[k] * k0
        g = np.ones(len(x), bool)
        for _ in range(3):
            m = np.median(y[g]) if g.sum() >= 3 else np.sum(y[g] / s[g] ** 2) / np.sum(1 / s[g] ** 2)
            sc = max(1.4826 * np.median(np.abs(y[g] - m)), np.median(s[g])) if g.sum() >= 3 else np.inf
            g = np.abs(y - m) < 4 * np.hypot(sc, s)
        w = 1 / s[g] ** 2
        m = (w * y[g]).sum() / w.sum()
        c = ((y[g] - m) ** 2 * w).sum() / max(1, g.sum() - 1)
        F[b] = m
        E[b] = np.sqrt(1 / w.sum() * max(1, c if g.sum() > 2 else 1))
        L[b] = (w * x[g]).sum() / w.sum()
        M[b] = g.sum()
    return L, F, E, M


class Temp:
    """a known object as a smooth curve: local straight-line fit through its own pictures, width 0.6 of a channel"""

    def __init__(s, name, l, f, e, kind, num):
        s.name, s.kind, s.num = name, kind, num
        g = np.exp(np.arange(np.log(0.76), np.log(4.95), 1 / 120.0))
        lg = np.log(l)
        y = np.full(len(g), np.nan)
        yy = y.copy()
        ee = np.hypot(e, 0.03 * np.abs(f) + 0.01 * np.nanmedian(np.abs(f)))
        w0 = np.ones(len(l))
        for it in range(3):
            for i, x in enumerate(np.log(g)):
                R = 41.0 if g[i] < 2.42 else 35.0 if g[i] < 3.82 else 60.0
                h = 0.45 / R
                for grow in (1, 1.6, 2.5, 4):
                    w = np.exp(-0.5 * ((lg - x) / (h * grow)) ** 2) * w0 / ee**2
                    if (np.exp(-0.5 * ((lg - x) / (h * grow)) ** 2) * w0).sum() > 1.5:
                        break
                d = lg - x
                S0, S1, S2 = w.sum(), (w * d).sum(), (w * d * d).sum()
                T0, T1 = (w * f).sum(), (w * d * f).sum()
                D = S0 * S2 - S1**2
                y[i] = (S2 * T0 - S1 * T1) / D if D > 1e-12 * S0 * S2 and S0 > 0 else (T0 / S0 if S0 > 0 else np.nan)
                yy[i] = 1 / np.sqrt(S0) if S0 > 0 else np.nan
            r = (f - np.interp(l, g, y)) / np.hypot(ee, 0.05 * np.abs(np.interp(l, g, y)))
            w0 = (np.abs(r) < 4).astype(float)
        s.g, s.y, s.e = g, y, yy
        s.norm = np.nanmean(y[(g > 1.0) & (g < 4.8)])

    def __call__(s, l):
        return np.interp(l, s.g, s.y) / s.norm

    def err(s, l):
        return np.interp(l, s.g, s.e) / abs(s.norm)


def fit1(t, L, F, E, floor=0.06):
    """scale a curve to the data; the error gets a floor of 6% of the model (template mismatch) and the template's own error"""
    k = np.isfinite(F) & np.isfinite(E)
    m = t(L[k])
    te = t.err(L[k]) if hasattr(t, "err") else 0 * m
    A = np.nansum(F[k] * m / E[k] ** 2) / np.nansum(m * m / E[k] ** 2)
    for _ in range(4):
        s = np.sqrt(E[k] ** 2 + (A * te) ** 2 + (floor * A * m) ** 2)
        A = np.sum(F[k] * m / s**2) / np.sum(m * m / s**2)
    A = max(A, 0)
    s = np.sqrt(E[k] ** 2 + (A * te) ** 2 + (floor * A * m) ** 2)
    return A, float((((F[k] - A * m) / s) ** 2).sum() + 0 * np.log(s).sum()), int(k.sum())


# ---------- impostors made by calculation
C2 = 14387.77


def bb(l, T):
    x = C2 / (l * T)
    return 1 / (l**3 * (np.exp(np.clip(x, 1e-6, 600)) - 1))


def smc(l):
    return np.where(l < 1, 1.39 * l**-1.2, 1.39 * l**-1.65) * 1.0  # A(lambda)/E(B-V), SMC-like, falling to the infrared


def calz(l):
    k = np.where(
        l < 0.63, 2.659 * (-2.156 + 1.509 / l - 0.198 / l**2 + 0.011 / l**3) + 4.05, 2.659 * (-1.857 + 1.040 / l) + 4.05
    )
    return np.maximum(k, 0)


LINES = [
    (0.1216, 80),
    (0.1549, 30),
    (0.1909, 20),
    (0.2799, 40),
    (0.4861, 60),
    (0.5007, 20),
    (0.6563, 300),
    (1.0830, 120),
    (1.2818, 60),
    (1.8751, 100),
    (4.052, 60),
]  # rest wavelength, equivalent width in Angstrom


def smooth(l, f):  # to SPHEREx sharpness on the log grid
    R = 41.0
    dx = np.log(l[1] / l[0])
    s = 1 / R / 2.355 / dx
    n = int(4 * s) + 1
    k = np.exp(-0.5 * (np.arange(-n, n + 1) / s) ** 2)
    k /= k.sum()
    return np.convolve(np.pad(f, n, "edge"), k, "valid")


LG = np.exp(np.arange(np.log(0.74), np.log(5.1), 1 / 300.0))


def quasar(z, ebv, hot, lines):
    r = LG / (1 + z)
    f = r**0.45 * np.where(r < 0.1216, 0.02 if z > 2 else 1, 1)
    f = np.where(r > 1.0, 1.0 * r**0.0, f)
    f = f / np.interp(1.0, r, f) if r.min() < 1 < r.max() else f / f[-1]
    f = f + hot * bb(r, 1250.0) / bb(2.0, 1250.0) * 1.0
    for w, ew in LINES:
        s = 0.012 * w
        f = f + lines * ew * 1e-4 / (s * 2.5066) * np.exp(-0.5 * ((r - w) / s) ** 2) * np.interp(w, r, f)
    f = f * 10 ** (-0.4 * ebv * smc(r))
    return smooth(LG, f)


def galaxies():
    o = []
    for fn in sorted(glob.glob(GALAXIES + "/*.dat")):
        a = np.loadtxt(fn)
        o.append((a[:, 0] / 1e4, a[:, 1] * (a[:, 0]) ** 2))
    return o


class Curve:
    def __init__(s, name, f):
        s.name = name
        s.f = f / np.nanmean(f[(LG > 1) & (LG < 4.8)])

    def __call__(s, l):
        return np.interp(l, LG, s.f)


def quasar_grid():
    o = []
    for z in np.r_[np.arange(0, 3, 0.06), np.arange(3, 7.6, 0.12)]:
        for ebv in (0, 0.1, 0.25, 0.5, 0.8, 1.2, 1.8, 2.6):
            if z > 3.5 and ebv > 0.5:
                continue
            for hot in (0, 0.7, 2.0, 5.0):
                for ln in (0.3, 1.5):
                    o.append(Curve("QSO z=%.2f E=%.2f hot=%.1f ln=%.1f" % (z, ebv, hot, ln), quasar(z, ebv, hot, ln)))
    return o


_G = None


def galfit(L, F, E, floor=0.06):
    """best mixture (no negative parts) of 12 galaxy spectra, each clean or dusty, plus hot dust, at each redshift"""
    global _G
    if _G is None:
        G = galaxies()
        _G = {}
        for z in np.r_[np.arange(0, 2, 0.05), np.arange(2, 6.1, 0.1)]:
            r = LG / (1 + z)
            c = []
            for w, f in G:
                y = np.interp(r, w, f)
                for av in (0, 1.5, 4.0):
                    c.append(
                        smooth(
                            LG, y * 10 ** (-0.4 * av / 4.05 * calz(np.clip(r, 0.12, 2.2)) * np.where(r > 2.2, 0.3, 1))
                        )
                    )
            for T in (300, 600, 1200):
                c.append(bb(r, T))
            _G[z] = np.array([x / np.nanmean(x[(LG > 1) & (LG < 4.8)]) for x in c])
    k = np.isfinite(F) & np.isfinite(E)
    best = (9e9, None, None)
    for z, c in _G.items():
        M = np.array([np.interp(L[k], LG, x) for x in c]).T
        s = E[k]
        a, _ = nnls(M / s[:, None], F[k] / s)
        m = M @ a
        s = np.sqrt(E[k] ** 2 + (floor * m) ** 2)
        a, _ = nnls(M / s[:, None], F[k] / s)
        m = M @ a
        s = np.sqrt(E[k] ** 2 + (floor * m) ** 2)
        x = float((((F[k] - m) / s) ** 2).sum())
        if x < best[0]:
            best = (x, z, a)
    return best


def simple(L, F, E, floor=0.06):
    r = []
    for a in np.arange(-3, 8, 0.25):
        t = lambda l, a=a: (l / 2.0) ** a
        r.append((fit1(t, L, F, E, floor)[1], "power %.2f" % a))
    for T in np.r_[np.arange(300, 3000, 60)]:
        t = lambda l, T=T: bb(l, T) / bb(2.5, T)
        r.append((fit1(t, L, F, E, floor)[1], "blackbody %d K" % T))
    return min(r)


# ---------- methane on its own
CH4 = {"1.6": (1.62, 1.76), "2.2": (2.19, 2.38), "3.3": (3.12, 3.62)}


def inch4(l):
    return np.any([(l >= a) & (l <= b) for a, b in CH4.values()], axis=0)


# ---------- stars behind dust
def ccm(l):  # A(lambda)/A(K), power law to 3 micron, flat-ish beyond (measured through dark clouds)
    x = np.asarray(l, float)
    a = (x / 2.16) ** -1.75
    k = x > 2.6
    g = np.array([2.6, 3.05, 3.4, 4.0, 4.5, 5.2])
    v = np.array([(2.6 / 2.16) ** -1.75, 1.0, 0.60, 0.50, 0.47, 0.44])
    return np.where(k, np.interp(x, g, v), a)


class Red:
    """a measured star seen through dust"""

    def __init__(s, t, ak):
        s.t, s.ak = t, ak
        s.name = "%s behind A_K %.1f" % (t.name, ak)
        s.num = t.num
        w = np.exp(np.linspace(0, np.log(4.8), 200))
        s.norm = np.nanmean(t(w) * 10 ** (-0.4 * ak * ccm(w)))

    def __call__(s, l):
        return s.t(l) * 10 ** (-0.4 * s.ak * ccm(l)) / s.norm

    def err(s, l):
        return s.t.err(l) * 10 ** (-0.4 * s.ak * ccm(l)) / s.norm


class RedBB:
    def __init__(s, T, ak, hot=0, Th=1000):
        s.name = "star %d K behind A_K %.1f%s" % (T, ak, " + dust %d K x%.1f" % (Th, hot) if hot else "")
        s.p = (T, ak, hot, Th)
        w = np.exp(np.linspace(0, np.log(4.8), 200))
        s.norm = 1.0
        s.norm = np.nanmean(s(w))

    def __call__(s, l):
        T, ak, h, Th = s.p
        return (bb(l, T) / bb(2.2, T) * 10 ** (-0.4 * ak * (ccm(l) - 1)) + h * bb(l, Th) / bb(3.4, Th)) / s.norm


def red_grid(T):
    o = [Red(t, a) for t in T if t.num <= 18.0 for a in (0.3, 0.7, 1.2, 2.0, 3.0, 4.5)]
    o += [
        RedBB(Te, a, h, Th)
        for Te in (2600, 3200, 4000, 6000, 12000)
        for a in (0, 0.5, 1, 1.7, 2.5, 3.5, 5, 7, 9)
        for h, Th in ((0, 1000), (0.3, 1500), (1.0, 1500), (0.3, 800), (1.0, 800), (3.0, 800), (1.0, 500))
    ]
    return o


WAT = (
    ((1.36, 1.46), ((1.235, 1.315), (1.54, 1.62))),
    ((1.80, 1.965), ((1.54, 1.62), (2.04, 2.14))),
    ((1.115, 1.165), ((1.04, 1.09), (1.235, 1.30))),
    ((0.925, 0.965), ((0.98, 1.02), (1.04, 1.09))),
)


def wmean(l, f, e, a, b):
    k = (l >= a) & (l < b)
    if k.sum() < 2:
        return np.nan, np.nan
    x, s = f[k], e[k]
    g = np.ones(len(x), bool)
    for _ in range(3):
        m = np.median(x[g])
        sc = max(1.4826 * np.median(np.abs(x[g] - m)), np.median(s[g]))
        g = np.abs(x - m) < 4 * np.hypot(sc, s)
    w = 1 / s[g] ** 2
    m = (w * x[g]).sum() / w.sum()
    c = ((x[g] - m) ** 2 * w).sum() / max(1, g.sum() - 1)
    return m, np.sqrt(1 / w.sum() * max(1, c))


def water(l, f, e):
    """depth of the steam bands under a straight line (in log wavelength) through the peaks beside them, in sigma; joint = first two bands"""
    o = []
    for (a, b), ((c, d), (g, h)) in WAT:
        x0 = np.log(np.sqrt(a * b))
        x1 = np.log(np.sqrt(c * d))
        x2 = np.log(np.sqrt(g * h))
        m, s = wmean(l, f, e, a, b)
        p, sp = wmean(l, f, e, c, d)
        q, sq = wmean(l, f, e, g, h)
        if a < 1.0:
            x1, x2 = x2, x1
            p, q = q, p
            sp, sq = sq, sp
        u = (x0 - x1) / (x2 - x1) if a > 1 else 0.0
        co = p * (1 - u) + q * u if a > 1 else (p + q) / 2
        sc = np.hypot(sp * (1 - u), sq * u) if a > 1 else np.hypot(sp, sq) / 2
        o.append(((co - m) / np.hypot(s, sc), m / co if co else np.nan))
    j = (o[0][0] + o[1][0]) / np.sqrt(2)
    return j, o
