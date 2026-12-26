"""One or a few dips of a star plus its speeds: which laps are allowed, and how heavy is the body?

    python one_dip_and_speeds.py NAME SPEEDS_FILE TIC DIPS DEPTH [SHORTEST LONGEST WRONG]
    python one_dip_and_speeds.py "TYC 8011-1257-1" speeds/TYC_8011-1257-1.json 139147770 1327.64 11000 6 400 60

DIPS are the middles of the dips (BJD - 2457000, commas between them), DEPTH is in parts per million. A lap is out if it
would put a dip into a quiet stretch of TESS light. For every lap that is left the program fits round and oval orbits
that cross the star at the time of the dip. Then it slides the dips to WRONG random moments and counts how often a fit
as good turns up. That count is the test: a real body fits its own dip better than nearly all wrong moments.
"""

import sys, numpy as np, pandas as pd, warnings
import tess_light
from weigh_on_dip_clock import clean, load, nights

warnings.filterwarnings("ignore")


def tables(E=(0, 0.2, 0.4, 0.6), nw=8, m=4000):
    out = []
    lab = []
    for e in E:
        for w in (np.arange(nw) * 2 * np.pi / nw if e else [0.0]):
            f = np.pi / 2 - w
            Ea = 2 * np.arctan(np.sqrt((1 - e) / (1 + e)) * np.tan(f / 2))
            M0 = Ea - e * np.sin(Ea)
            M = M0 + 2 * np.pi * np.arange(m) / m
            x = M + e * np.sin(M)
            for _ in range(12):
                x = x - (x - e * np.sin(x) - M) / (1 - e * np.cos(x))
            nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(x / 2), np.sqrt(1 - e) * np.cos(x / 2))
            out.append(np.cos(nu + w) + e * np.cos(w))
            lab.append((e, w))
    return np.array(out, np.float32), lab


S = np.array([0.5, 2, 4, 7, 11, 17, 26, 40, 65, 110, 200.0])


def prep(N, drift):
    t = N.t.values - 2457000
    v = N.v.values
    e = N.e.values
    X = pd.get_dummies(N.ins).values.astype(float)
    if drift:
        X = np.c_[X, (t - t.mean()) / 365.25]
    Z = []
    for s in S:
        q = 1 / np.sqrt(e**2 + s**2)
        Q, _ = np.linalg.qr(X * q[:, None])
        r = v * q
        r = r - Q @ (Q.T @ r)
        Z.append((q, Q, r, 0.5 * np.log(e**2 + s**2).sum(), r @ r))
    L0 = max(-z[3] - 0.5 * z[4] for z in Z)
    return t, Z, L0


def best(t, Z, P, Tc, T, chunk=6000):
    """for each period the best lnL over ovals and noise; returns lnL, template number, K, s"""
    m = T.shape[1]
    O = np.full(len(P), -1e9)
    J = np.zeros(len(P), int)
    K = np.zeros(len(P))
    SS = np.zeros(len(P))
    for a in range(0, len(P), chunk):
        p = P[a : a + chunk]
        ph = ((t[None, :] - Tc) / p[:, None]) % 1
        k = (ph * m).astype(int) % m
        M = T[:, k].transpose(1, 0, 2)  # (np,ntempl,n)
        sh = M.shape
        M = M.reshape(-1, sh[2]).astype(np.float64)
        bl = np.full(len(M), -1e9)
        bk = np.zeros(len(M))
        bs = np.zeros(len(M))
        for (q, Q, r, ln, rr), s in zip(Z, S):
            A = M * q
            A = A - (A @ Q) @ Q.T
            mr = A @ r
            mm = np.einsum("ij,ij->i", A, A) + 1e-12
            kk = np.maximum(mr / mm, 0)
            l = -ln - 0.5 * (rr - kk * mr)
            i = l > bl
            bl[i] = l[i]
            bk[i] = kk[i]
            bs[i] = s
        bl = bl.reshape(sh[:2])
        j = bl.argmax(1)
        r_ = np.arange(len(p))
        O[a : a + chunk] = bl[r_, j]
        J[a : a + chunk] = j
        K[a : a + chunk] = bk.reshape(sh[:2])[r_, j]
        SS[a : a + chunk] = bs.reshape(sh[:2])[r_, j]
    return O, J, K, SS


class Light:
    def __init__(s, tic, dep, step=0.02):
        L = tess_light.load(tic, tess_light.find_sectors(tic))
        s.secs = sorted(L)
        x = np.concatenate([np.asarray(k[0]) for k in L.values()])
        y = np.concatenate([np.asarray(k[1]) for k in L.values()])
        g = np.isfinite(x) & np.isfinite(y)
        x, y = x[g], y[g]
        o = np.argsort(x)
        x, y = x[o], y[o]
        s.x0 = x[0] - 1
        n = int((x[-1] - s.x0 + 2) / step) + 1
        s.step = step
        i = ((x - s.x0) / step).astype(int)
        c = np.bincount(i, minlength=n).astype(float)
        f = np.bincount(i, weights=y, minlength=n)
        C = np.r_[0, np.cumsum(c)]
        F = np.r_[0, np.cumsum(f)]
        id_ = np.arange(n)

        def W(a, b):
            lo = np.clip(id_ + int(round(a / step)), 0, n)
            hi = np.clip(id_ + int(round(b / step)), 0, n)
            return C[hi] - C[lo], F[hi] - F[lo]

        ci, fi = W(-0.06, 0.06)
        c1, f1 = W(-0.6, -0.22)
        c2, f2 = W(0.22, 0.6)
        co = c1 + c2
        ok = (ci >= 3) & (c1 >= 5) & (c2 >= 5)
        d = np.where(ok, (f1 + f2) / np.maximum(co, 1) - fi / np.maximum(ci, 1), 0)
        s.quiet = ok & (d < 0.45 * dep * 1e-6)
        s.seen = ok
        s.n = n

    def allowed(s, P, Tc, D):
        out = np.ones(len(P), bool)
        lo, hi = s.x0, s.x0 + s.n * s.step
        for a, p in enumerate(P):
            k = np.arange(np.ceil((lo - Tc) / p), np.floor((hi - Tc) / p) + 1)
            c = Tc + k * p
            c = c[(np.abs(c[:, None] - D[None, :]) > 0.3).all(1)]
            i = ((c - lo) / s.step).astype(int)
            i = i[(i >= 0) & (i < s.n)]
            if s.quiet[i].any():
                out[a] = False
        return out


def periods(D, lo, hi, t, tol=0.12):
    if len(D) > 1:
        g = D[-1] - D[0]
        P = g / np.arange(np.ceil(g / hi), np.floor(g / lo) + 1)
        return np.array([p for p in P if (np.abs(((D - D[0]) / p + 0.5) % 1 - 0.5) * p < tol).all()])
    far = max(abs(t - D[0]).max(), t.max() - t.min())
    return 1 / np.arange(1 / hi, 1 / lo, 0.03 / far)


if __name__ == "__main__":
    a = sys.argv
    name, F, tic = a[1], a[2], int(a[3])
    D = np.array([float(x) for x in a[4].split(",")])
    dep = float(a[5])
    lo = float(a[6]) if len(a) > 6 else 6
    hi = float(a[7]) if len(a) > 7 else 400
    nw = int(a[8]) if len(a) > 8 else 60
    N = clean(nights(load(F))).reset_index(drop=True)
    LC = Light(tic, dep)
    T, lab = tables()
    rng = np.random.default_rng(5)
    res = {}
    for dr in (0, 1):
        if len(N) < N.ins.nunique() + 4 + dr:
            continue
        t, Z, L0 = prep(N, dr)
        P = periods(D, lo, hi, t)
        al = LC.allowed(P, D[0], D)
        Pa = P[al]
        if not len(Pa):
            print(name, "no allowed period")
            break
        O, J, K, s = best(t, Z, Pa, D[0], T)
        g = O - L0
        o = np.argsort(-g)
        top = []
        for i in o:
            if all(abs(Pa[i] / q[0] - 1) > 0.004 for q in top):
                top.append(
                    (round(float(Pa[i]), 3), round(float(g[i]), 1), round(float(K[i]), 1), lab[J[i]][0], float(s[i]))
                )
            if len(top) == 6:
                break
        W = []
        for _ in range(nw):
            q = np.flatnonzero(LC.seen)
            T1 = LC.x0 + rng.choice(q) * LC.step
            D1 = D - D[0] + T1
            if len(D) > 1:
                P1 = Pa
            else:
                P1 = P[LC.allowed(P, T1, np.r_[D1, D])]
            if len(P1):
                W.append((best(t, Z, P1, T1, T)[0] - L0).max())
        W = np.array(W)
        print(
            f'{name} TIC {tic} nights {len(N)} rms {np.std(N.v-N.groupby("ins").v.transform("mean")):.1f} err {N.e.median():.1f} drift {dr} allowed {len(Pa)}/{len(P)} best',
            top,
            "| wrong moments as good %d/%d best wrong %.1f middle %.1f"
            % ((W >= g.max()).sum(), len(W), W.max(), np.median(W)),
            flush=True,
        )
