"""How heavy may the body behind a dip be? The check that keeps failed stars and small stars out of the planet list.

run() takes the nights of a star (t, v, e in days and m/s, name of the instrument), a list of allowed laps, the middle of a dip, the star's
weight and width (Suns), the length of the dip (days) and its size ratio. For each lap it tries round and oval orbits (up to 0.6, in 16
directions) with a free zero point for every instrument, free extra noise and, if asked, a slow drift. It returns

  m99   the heaviest body, in Jupiters, that still fits at that lap (log-likelihood within 2.71 of the best)
  over  the share of all remaining possibilities above 13 Jupiters, if every factor of ten in weight from 0.03 to
        1,000 Jupiters is equally likely and the length of the dip has to fit the star

Run without arguments it checks itself: Jupiter moves the Sun by 12.5 m/s.
"""

import numpy as np

MJ = 9.5458e-4
RSAU = 0.00465047
E = np.array([0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6])
NW = 16
NU = 2048


def templates():
    out = []
    ev = []
    wv = []
    for e in E:
        for w in (np.arange(NW) * 2 * np.pi / NW if e else [np.pi / 2]):
            f = np.pi / 2 - w
            Ea = 2 * np.arctan(np.sqrt((1 - e) / (1 + e)) * np.tan(f / 2))
            M0 = Ea - e * np.sin(Ea)
            M = M0 + 2 * np.pi * np.arange(NU) / NU
            x = M + e * np.sin(M)
            for _ in range(15):
                x = x - (x - e * np.sin(x) - M) / (1 - e * np.cos(x))
            nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(x / 2), np.sqrt(1 - e) * np.cos(x / 2))
            out.append(np.cos(nu + w) + e * np.cos(w))
            ev.append(e)
            wv.append(w)
    # note: w here is the star's argument; the crossing is at true anomaly pi/2 - w, speed falling through zero; star speed = K*(cos(nu+w)+e cos w)
    return np.array(out), np.array(ev), np.array(wv)


TT, EV, WV = templates()
S = np.r_[0.5, np.geomspace(1.5, 200, 13)]


def k2m(K, P, e, Ms):
    """Jupiters from the swing (edge on)"""
    c = 28.4329 * (P / 365.25) ** (-1 / 3) / np.sqrt(1 - e**2)
    m = K / c * Ms ** (2 / 3)
    for _ in range(40):
        m = K / c * (Ms + m * MJ) ** (2 / 3)
    return m


def m2k(m, P, e, Ms):
    return 28.4329 * m * (Ms + m * MJ) ** (-2 / 3) * (P / 365.25) ** (-1 / 3) / np.sqrt(1 - e**2)


def dens(P, Ms, Rs, T14, k, bmax):
    """for each template: does the dip's length (days) fit, and how likely is it. returns weight (np, ntempl)"""
    a = (Ms * (P / 365.25) ** 2) ** (1 / 3) / (Rs * RSAU)
    g = (1 + EV * np.sin(WV + 0)) / np.sqrt(
        1 - EV**2
    )  # speed at crossing over that of a circle; w = star's argument: planet crosses at nu=pi/2-w, r=a(1-e2)/(1+e sin w)
    # length: sin(pi T/P * g) * a = sqrt((1+k)^2-b^2)
    W = np.zeros((len(P), len(EV)))
    for df, wt in ((-0.10, 0.2), (-0.05, 0.5), (0, 0.7), (0.05, 0.5), (0.10, 0.2)):  # star size uncertain by 5%
        x = np.sin(np.minimum(np.pi * T14 / P[:, None] * g[None, :], np.pi / 2)) * (a * (1 + df))[:, None]
        b2 = (1 + k) ** 2 - x**2
        ok = (b2 > 0) & (b2 < bmax**2)
        W += wt * np.where(ok, x**2 / (T14 * np.sqrt(np.maximum(b2, 1e-3))), 0)
    return W / a[:, None] * (1 + EV * np.sin(WV)) / (1 - EV**2)


def run(t, v, e, ins, P, Tc, Ms, Rs, T14, k, bmax=0.95, drift=False, wP=None, thr=2.71, chunk=150, cut=13.0, mg=None):
    """returns dict: per period strict limit m99, best lnL, best (K,e,w,s); posterior share above cut; posterior over period"""
    U = np.unique(ins)
    X = (ins[:, None] == U[None, :]).astype(float)
    if drift:
        X = np.c_[X, (t - t.mean()) / 365.25]
    mg = np.geomspace(0.03, 1000, 46) if mg is None else mg
    n = len(P)
    m99 = np.zeros(n)
    L = np.full(n, -1e99)
    bk = np.zeros(n)
    be = np.zeros(n)
    bw = np.zeros(n)
    bs = np.zeros(n)
    post = np.zeros((n, len(mg)))
    mbest = np.zeros(n)
    pre = []
    v = v - np.median(v)
    for s in S:
        q = 1 / np.sqrt(e**2 + s**2)
        Q, _ = np.linalg.qr(X * q[:, None])
        r = v * q
        r = r - Q @ (Q.T @ r)
        ld = np.log(np.abs(np.linalg.det((X * q[:, None]).T @ (X * q[:, None])))) * 0.5
        pre.append((q, Q, r, 0.5 * np.log(e**2 + s**2).sum(), r @ r, ld))
    L0 = max(-z[3] - 0.5 * z[4] for z in pre)
    fit = dens(P, Ms, Rs, T14, k, bmax)
    wP = np.ones(n) if wP is None else wP
    pe = np.array([1 / len(E) / (NW if x else 1) for x in EV])
    for a in range(0, n, chunk):
        p = P[a : a + chunk]
        ph = ((t[None, :] - Tc) / p[:, None]) % 1
        x = ph * NU
        i0 = np.floor(x).astype(int) % NU
        fr = x - np.floor(x)
        M = (TT[:, i0] * (1 - fr) + TT[:, (i0 + 1) % NU] * fr).transpose(1, 0, 2)
        ok = fit[a : a + chunk] > 0
        Kg = np.stack([m2k(mg, p[:, None], ee, Ms) for ee in EV], 1)  # np,ntempl,nm
        A = []
        lnp = []
        for (q, Q, r, ln, rr, ld), s in zip(pre, S):
            Y = M * q
            Y = Y - (Y @ Q) @ Q.T
            mm = np.einsum("ijk,ijk->ij", Y, Y) + 1e-9
            mr = Y @ r
            kh = mr / mm
            base = -ln - 0.5 * rr
            A.append(
                (
                    np.maximum(kh, 0),
                    kh,
                    mm,
                    base + 0.5 * mm * (kh**2 - (np.minimum(kh, 0)) ** 2) * 1.0,
                    base + 0.5 * mm * kh**2,
                )
            )
            lnp.append((base + 0.5 * mm * kh**2)[:, :, None] - 0.5 * mm[:, :, None] * (Kg - kh[:, :, None]) ** 2 - ld)
        lb = np.stack([np.where(ok, z[3], -1e99) for z in A])
        best = lb.max((0, 2))
        L[a : a + chunk] = best
        js, jt = np.unravel_index(lb.transpose(1, 0, 2).reshape(len(p), -1).argmax(1), (len(S), len(EV)))
        bk[a : a + chunk] = [A[j][0][i, u] for i, (j, u) in enumerate(zip(js, jt))]
        be[a : a + chunk] = EV[jt]
        bw[a : a + chunk] = WV[jt]
        bs[a : a + chunk] = S[js]
        mbest[a : a + chunk] = k2m(bk[a : a + chunk], p, EV[jt], Ms)
        top = np.zeros(len(p))
        for kp, kh, mm, lk, lt in A:
            d = lt - (best[:, None] - thr)
            K = np.where(ok & (d >= 0), kh + np.sqrt(2 * np.maximum(d, 0) / mm), 0)
            K = np.maximum(K, 0)
            mt = K * np.sqrt(1 - EV**2)
            top = np.maximum(top, mt.max(1))
        m99[a : a + chunk] = k2m(top, p, 0.0, Ms)
        G = np.stack(lnp)  # ns,np,nt,nm
        sf = (fit[a : a + chunk] * pe[None])[None, :, :, None]
        post[a : a + chunk] = (np.exp(np.clip(G - L0, -700, 300)) * sf).sum((0, 2)) * wP[a : a + chunk, None]
    any_ = np.isfinite(L) & (L > -1e90)
    tot = post.sum()
    hi = post[:, mg > cut].sum() / tot if tot > 0 else np.nan
    return dict(
        P=P, m99=m99, L=L - L0, K=bk, e=be, w=bw, s=bs, mbest=mbest, ok=any_, post=post, mg=mg, over=hi, L0=L0, fit=fit
    )


if __name__ == "__main__":
    # self check: speed formula against a known planet (Jupiter: 12.5 m/s) and the sign of the swing at the crossing
    print("Jupiter swing %.2f" % m2k(1.0, 4332.6, 0.0489, 1.0))
    i = np.argmin(np.abs(EV - 0.3) + np.abs(WV - np.pi / 4))
    print(
        "template at crossing",
        TT[i][0],
        "(e cos w =",
        EV[i] * np.cos(WV[i]),
        ") just after minus before",
        TT[i][20] - TT[i][-20],
    )
