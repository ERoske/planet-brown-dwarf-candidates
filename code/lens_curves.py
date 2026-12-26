"""Public light curves of the Korean telescope network KMTNet: read them, clean them, fit one plain lens star.

Used by lens_search.py. LENS_DATA must hold the network's files as YEAR/KByyNNNN.tar.gz. A star that passes in front of another
makes it flare up in a smooth, even hill. fit() finds the best hill (time, width, closeness), with a free brightness and a free
zero for every file. errors() stretches the errors until the scatter is right, night class by night class.
"""

import tarfile, os, numpy as np
from numba import njit
from scipy.optimize import least_squares

# ---------------------------------------------------------------- settings
ROOT = os.environ.get("LENS_DATA", "lens_data")  # folder with the downloads


def path(ev):
    _, y, _, n = ev.split("-")
    return os.path.join(ROOT, y, f"KB{y[2:]}{n}.tar.gz")


def load(ev, p=None, band="I"):
    """returns dict of arrays sorted by time: t (HJD-2450000), f (flux up = brighter), e, k (file number), fw, sky, am ; names ; f0 (flux of mag zero)"""
    t = tarfile.open(p or path(ev))
    out = []
    names = []
    f0s = []
    for m in sorted(t.getmembers(), key=lambda m: m.name):
        if not m.name.endswith(f"_{band}.pysis"):
            continue
        rows = []
        for l in t.extractfile(m).read().decode("ascii", "replace").splitlines():
            if not l or l[0] == "#":
                continue
            x = l.split()
            if len(x) < 8:
                continue
            try:
                rows.append([float(v) for v in x[:8]])
            except ValueError:
                pass
        if len(rows) < 15:
            continue
        a = np.array(rows)
        a = a[np.isfinite(a).all(1) & (a[:, 2] > 0)]
        ok = (a[:, 3] > 5) & (a[:, 3] < 25)
        f0s.append(np.median(10 ** (-0.4 * (a[ok, 3] - 28)) + a[ok, 1]) if ok.sum() > 5 else np.nan)
        k = len(names)
        names.append(m.name[:6])
        out.append(
            np.column_stack(
                [
                    np.where(a[:, 0] > 2400000, a[:, 0] - 2450000, a[:, 0]),
                    -a[:, 1],
                    a[:, 2],
                    np.full(len(a), k),
                    a[:, 5],
                    a[:, 6],
                    a[:, 7],
                ]
            )
        )
    if not out:
        return None
    a = np.vstack(out)
    a = a[np.argsort(a[:, 0], kind="stable")]
    return dict(
        t=a[:, 0],
        f=a[:, 1],
        e=a[:, 2],
        k=a[:, 3].astype(np.int64),
        fw=a[:, 4],
        sky=a[:, 5],
        am=a[:, 6],
        names=names,
        f0=np.array(f0s),
    )


@njit(cache=True, fastmath=True)
def pspl(t, t0, tE, u0):
    A = np.empty(len(t))
    for i in range(len(t)):
        x = (t[i] - t0) / tE
        u2 = x * x + u0 * u0
        A[i] = (u2 + 2) / np.sqrt(u2 * (u2 + 4) + 1e-30)
    return A


@njit(cache=True, fastmath=True)
def project(A, f, w, k, nk):
    """best brightness scale and zero per file, given magnification A and weights w"""
    S = np.zeros((nk, 5))
    for i in range(len(A)):
        j = k[i]
        wi = w[i]
        S[j, 0] += wi
        S[j, 1] += wi * A[i]
        S[j, 2] += wi * A[i] * A[i]
        S[j, 3] += wi * f[i]
        S[j, 4] += wi * A[i] * f[i]
    fs = np.zeros(nk)
    fb = np.zeros(nk)
    for j in range(nk):
        d = S[j, 0] * S[j, 2] - S[j, 1] ** 2
        if S[j, 0] > 0 and d > 1e-12 * S[j, 0] * S[j, 2]:
            fs[j] = (S[j, 0] * S[j, 4] - S[j, 1] * S[j, 3]) / d
            fb[j] = (S[j, 3] - fs[j] * S[j, 1]) / S[j, 0]
        elif S[j, 0] > 0:
            fb[j] = S[j, 3] / S[j, 0]
    return fs, fb


@njit(cache=True, fastmath=True)
def resid(A, f, e, k, fs, fb):
    r = np.empty(len(A))
    for i in range(len(A)):
        r[i] = (f[i] - fs[k[i]] * A[i] - fb[k[i]]) / e[i]
    return r


def fit(d, e, use, seeds, n=60):
    t, f, k, nk = d["t"][use], d["f"][use], d["k"][use], len(d["names"])
    ee = e[use]
    w = 1 / ee**2
    best = None

    def fun(p):
        A = pspl(t, p[0], np.exp(p[1]), np.exp(p[2]))
        fs, fb = project(A, f, w, k, nk)
        return resid(A, f, ee, k, fs, fb)

    for s in seeds:
        try:
            r = least_squares(fun, s, method="lm", max_nfev=n, x_scale=(max(0.05 * np.exp(s[1]), 0.02), 0.1, 0.1))
        except Exception:
            continue
        if not (-16 < r.x[2] < 1.6 and -3.5 < r.x[1] < 11):
            continue
        A = pspl(t, r.x[0], np.exp(r.x[1]), np.exp(r.x[2]))
        fs, _ = project(A, f, w, k, nk)
        if np.median(fs) < 0:
            continue
        c = 2 * r.cost
        if best is None or c < best[0]:
            best = (c, r.x)
    return best


def errors(d, z, use):
    """factor per file and per class of seeing and sky so that the robust scatter of residuals z is 1"""
    g = np.ones(len(z))
    fw = np.digitize(d["fw"], (0, 4.5, 6, 8))
    sk = np.digitize(d["sky"], (2500, 6000))
    for j in range(len(d["names"])):
        m = (d["k"] == j) & use
        if m.sum() < 12:
            g[d["k"] == j] = 3
            continue
        g0 = max(1.0, 1.4826 * np.median(np.abs(z[m])))
        g[d["k"] == j] = g0
        for a in range(5):
            for b in range(3):
                q = m & (fw == a) & (sk == b)
                if q.sum() >= 25:
                    g[(d["k"] == j) & (fw == a) & (sk == b)] = max(1.0, 1.4826 * np.median(np.abs(z[q])))
                elif q.sum() > 0 and (a in (0, 4) or b == 2):
                    g[(d["k"] == j) & (fw == a) & (sk == b)] = 1.5 * g0
    return g
