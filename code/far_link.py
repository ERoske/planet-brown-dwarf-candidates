"""Finds small worlds beyond Neptune by joining dots that move a little from night to night.

    python far_link.py NAME FIRST_DAY LAST_DAY RA_MIN RA_MAX DEC_MIN DEC_MAX [CONTROL]

DOTS must hold the measured dots of old public pictures, one file for each square degree (t_DEC_RA.npz with ra, dec, mjd,
n, mag, fw, dm, e, a, b, fl), a list of the squares (tiles.csv) and a list of the exposures (exposures.csv: instrument, filter, mjd, exptime, fwhm).
We took them from the NOIRLab Source Catalog. Dots that stand still are out. Dots that crawl within one night become a
short track. For each track the program tries distances from 25 to 1,000 Earth-Sun distances, predicts the place on other
nights, and adds up how unlikely the hits are. The best ones get a real orbit fit.
CONTROL (any number above 0) moves every night by a random few arcminutes. Tracks that turn up then are false, and
their number tells how many of the others to believe.
"""

import os, sys, time, numpy as np, pandas as pd
import far_orbit_fit as orb
from numba import njit
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

# ---------------------------------------------------------------- settings
DOTS = os.environ.get("MOVING_DOTS", "dots")  # folder with the downloads
AS = np.pi / 180 / 3600
COL = {"g": -0.65, "r": 0.0, "i": 0.25, "z": 0.4, "VR": -0.1}


def load(t0, t1, ra0, ra1, d0, d1):
    e = pd.read_csv(f"{DOTS}/exposures.csv")
    e = (
        e[
            (e.instrument == "c4d")
            & e["filter"].isin(list(COL))
            & (e.mjd > t0 - 1)
            & (e.mjd < t1 + 1)
            & (e.exptime >= 15)
        ]
        .sort_values("mjd")
        .reset_index(drop=True)
    )
    T = pd.read_csv(f"{DOTS}/tiles.csv")
    RR, KK = [], []
    ej = e.mjd.values
    efw = e.fwhm.values
    for j, i, a, b in zip(T.j, T.i, T.ra0, T.ra1):
        f = f"{DOTS}/t_{j}_{i}.npz"
        if b < ra0 or a > ra1 or j + 1 < d0 or j > d1 or not os.path.exists(f):
            continue
        t = np.load(f)
        m = t["mjd"]
        o = np.where((m > t0) & (m < t1) & (t["fl"] < 4) & (t["mag"] > 16) & (t["mag"] < 25.5))[0]
        ra_, de_ = t["ra"][o], t["dec"][o]
        o = o[(ra_ >= ra0) & (ra_ < ra1) & (de_ >= d0) & (de_ < d1)]
        if len(o) == 0:
            continue
        R = np.c_[
            t["ra"][o],
            t["dec"][o],
            m[o],
            t["n"][o],
            t["mag"][o],
            t["fw"][o],
            t["dm"][o],
            np.maximum(t["e"][o], 0.03),
            t["a"][o] / np.maximum(t["b"][o], 0.05),
        ]
        k = np.clip(np.searchsorted(ej, R[:, 2]), 1, len(ej) - 1)
        k = np.where(np.abs(ej[k] - R[:, 2]) < np.abs(ej[k - 1] - R[:, 2]), k, k - 1)
        one = R[:, 3] == 1
        good = ~one | (np.abs(ej[k] - R[:, 2]) < 2e-5)
        fr = R[:, 5] / efw[k]
        good &= (fr > 0.55) & (fr < 2.0) & (R[:, 8] < 2.2)
        R, k = R[good], k[good]
        if len(R) == 0:
            continue
        # places seen on ONE night only: every star there is a "single-night" source; drop those night-cells (0.2 deg)
        ny = np.floor(R[:, 2] - 0.67).astype(np.int64)
        cy = np.floor(R[:, 1] * 5).astype(np.int64) + 500
        cx = np.floor(R[:, 0] * 5 * np.cos(np.radians(R[:, 1]))).astype(np.int64)
        cell = (ny * 1000 + cy) * 2000 + cx
        _, inv = np.unique(cell, return_inverse=True)
        nr = np.bincount(inv)
        n2 = np.bincount(inv, R[:, 3] >= 2)
        o1 = R[:, 3] == 1
        pe = np.unique(np.c_[inv[o1], k[o1]], axis=0)
        nx = np.maximum(np.bincount(pe[:, 0], minlength=len(nr)), 1)
        dens = nr / 0.04
        static = (dens > 12000 * nx) | ((n2 / nr > 0.25) & (dens > 8000))
        keep = ~static[inv]
        RR.append(R[keep])
        KK.append(k[keep].astype(np.int32))
    R = np.vstack(RR)
    k = np.concatenate(KK)
    del RR, KK
    mag = R[:, 4] + np.array([COL[f] for f in e["filter"].values])[k]
    return R, mag, k, e


def tracklets(u, t, n, mag, night, k):
    """friends within a night: distance <= 0.45 + 6.5"/h * dt, dt<1.5 h; returns label per row and per-group stats"""
    lab = np.full(len(t), -1)
    g0 = 0
    for nn in np.unique(night):
        ii = np.where(night == nn)[0]
        if len(ii) < 2:
            lab[ii] = g0 + np.arange(len(ii))
            g0 += len(ii)
            continue
        p = cKDTree(u[ii]).query_pairs(9.0 * AS, output_type="ndarray")
        a, b = ii[p[:, 0]], ii[p[:, 1]]
        d = np.linalg.norm(u[a] - u[b], axis=1) / AS
        dt = np.abs(t[a] - t[b]) * 24
        o = (d < 0.45 + 6.5 * dt) & (dt < 1.5) & (dt > 1e-3) & (np.abs(mag[a] - mag[b]) < 1.0)
        c, l = connected_components(
            coo_matrix((np.ones(o.sum()), (p[o, 0], p[o, 1])), shape=(len(ii), len(ii))), directed=False
        )
        lab[ii] = l + g0
        g0 += c
    return lab, g0


@njit(cache=True)
def look(ux, uy, uz, Ex, Ey, Ez, tt, mag, n, key, start, stop, X, V, tr, tol, m0, px, py, pz, cs, NX, out, slope):
    """rows of one night (index range start:stop sorted by key) near the predicted place; returns summed n and nearest rows; X at tr"""
    ra = np.arctan2(py, px) % (2 * np.pi)
    de = np.arcsin(pz)
    iy = int((de + np.pi / 2) / cs)
    tot = 0
    cnt = 0
    s2 = 0.0
    for dy in (-1, 0, 1):
        jy = iy + dy
        cd = max(np.cos((jy + 0.5) * cs - np.pi / 2), 0.05)
        ix = int(ra * cd / cs)
        for dx in (-1, 0, 1):
            kk = jy * NX + ix + dx
            lo = start + np.searchsorted(key[start:stop], kk)
            while lo < stop and key[lo] == kk:
                dt = tt[lo] - tr
                qx = X[0] + V[0] * dt - Ex[lo]
                qy = X[1] + V[1] * dt - Ey[lo]
                qz = X[2] + V[2] * dt - Ez[lo]
                r = np.sqrt(qx * qx + qy * qy + qz * qz)
                d2 = (qx / r - ux[lo]) ** 2 + (qy / r - uy[lo]) ** 2 + (qz / r - uz[lo]) ** 2
                if d2 < tol * tol and abs(mag[lo] - m0) < 0.8 and cnt < 40:
                    out[cnt] = lo
                    cnt += 1
                    tot += n[lo]
                    s2 += d2
                lo += 1
    return tot, cnt


@njit(cache=True)
def run(
    seeds,
    ux,
    uy,
    uz,
    Ex,
    Ey,
    Ez,
    tt,
    mag,
    n,
    key,
    night,
    ns,
    ne,
    nE,
    nt,
    sig,
    S1,
    S2,
    S3,
    cs,
    NX,
    G,
    dmin,
    dmax,
    need,
    slope,
):
    """for each seed keep its best hypothesis: score, r, B row, nights hit, detections"""
    AS_ = np.pi / 180 / 3600
    M = len(seeds)
    R = np.zeros((M, 8))
    out = np.zeros(40, np.int64)
    GMt = 2.9591220828e-4 * 1.00134
    for q in range(M):
        a = seeds[q]
        ka = night[a]
        best = 0.0
        for g in G:
            r = 1 / g
            vesc = np.sqrt(2 * GMt * g)
            b_ = Ex[a] * ux[a] + Ey[a] * uy[a] + Ez[a] * uz[a]
            EE = Ex[a] ** 2 + Ey[a] ** 2 + Ez[a] ** 2
            rho = -b_ + np.sqrt(b_ * b_ - EE + r * r)
            XA = np.array([Ex[a] + rho * ux[a], Ey[a] + rho * uy[a], Ez[a] + rho * uz[a]])
            for kb in range(len(ns)):
                if kb == ka or ne[kb] == ns[kb]:
                    continue
                D = nt[kb] - tt[a]
                if abs(D) < dmin or abs(D) > dmax:
                    continue
                px = XA[0] - nE[kb, 0]
                py = XA[1] - nE[kb, 1]
                pz = XA[2] - nE[kb, 2]
                pr = np.sqrt(px * px + py * py + pz * pz)
                px /= pr
                py /= pr
                pz /= pr
                rad = vesc * abs(D) / pr + 3 * AS_
                ra = np.arctan2(py, px) % (2 * np.pi)
                de = np.arcsin(pz)
                y0 = int((de - rad + np.pi / 2) / cs)
                y1 = int((de + rad + np.pi / 2) / cs)
                for jy in range(y0, y1 + 1):
                    cd = max(np.cos((jy + 0.5) * cs - np.pi / 2), 0.05)
                    x0 = int((ra * cd - rad) / cs)
                    x1 = int((ra * cd + rad) / cs)
                    lo = ns[kb] + np.searchsorted(key[ns[kb] : ne[kb]], jy * NX + x0)
                    hi = jy * NX + x1
                    while lo < ne[kb] and key[lo] <= hi:
                        B = lo
                        lo += 1
                        if (ux[B] - px) ** 2 + (uy[B] - py) ** 2 + (uz[B] - pz) ** 2 > rad * rad or abs(
                            mag[B] - mag[a]
                        ) > 0.8:
                            continue
                        b2 = Ex[B] * ux[B] + Ey[B] * uy[B] + Ez[B] * uz[B]
                        E2 = Ex[B] ** 2 + Ey[B] ** 2 + Ez[B] ** 2
                        rh = -b2 + np.sqrt(b2 * b2 - E2 + r * r)
                        dtb = tt[B] - tt[a]
                        V = np.array(
                            [
                                (Ex[B] + rh * ux[B] - XA[0]) / dtb,
                                (Ey[B] + rh * uy[B] - XA[1]) / dtb,
                                (Ez[B] + rh * uz[B] - XA[2]) / dtb,
                            ]
                        )
                        if V[0] ** 2 + V[1] ** 2 + V[2] ** 2 > vesc * vesc:
                            continue
                        sc = 0.0
                        nk = 0
                        nd = 0
                        for k in range(len(ns)):
                            if ne[k] == ns[k]:
                                continue
                            d = nt[k] - tt[a]
                            if abs(d) > dmax:
                                continue
                            f = d / dtb
                            ext = np.sqrt((1 - f) ** 2 + f * f)
                            tol = min(0.35 + 0.3 * ext, 1.6) * AS_
                            qx = XA[0] + V[0] * d - nE[k, 0]
                            qy = XA[1] + V[1] * d - nE[k, 1]
                            qz = XA[2] + V[2] * d - nE[k, 2]
                            w = np.sqrt(qx * qx + qy * qy + qz * qz)
                            tot, cnt = look(
                                ux,
                                uy,
                                uz,
                                Ex,
                                Ey,
                                Ez,
                                tt,
                                mag,
                                n,
                                key,
                                ns[k],
                                ne[k],
                                XA,
                                V,
                                tt[a],
                                tol,
                                mag[a],
                                qx / w,
                                qy / w,
                                qz / w,
                                cs,
                                NX,
                                out,
                                slope,
                            )
                            if tot == 0:
                                continue
                            nk += 1
                            nd += tot
                            A_ = np.pi * tol * tol
                            s = (
                                -np.log10(min(1.0, S1[k] * A_))
                                if tot == 1
                                else (
                                    -np.log10(min(1.0, S2[k] * A_))
                                    if tot == 2
                                    else -np.log10(min(1.0, S3[k] * A_)) + 0.4 * (tot - 3)
                                )
                            )
                            sc += s
                        if nk >= need and sc > best:
                            best = sc
                            R[q, 0] = sc
                            R[q, 1] = r
                            R[q, 2] = B
                            R[q, 3] = nk
                            R[q, 4] = nd
                            R[q, 5] = V[0]
                            R[q, 6] = V[1]
                            R[q, 7] = V[2]
    return R


def build(name, t0, t1, ra0, ra1, d0, d1, ctrl=0, verbose=True):
    R, mag, k, e = load(t0, t1, ra0, ra1, d0, d1)
    mid = e.exptime.values[k] / 2 / 86400
    t = R[:, 2] + mid
    night = np.floor(R[:, 2] - 0.67).astype(int)
    u = orb.unit(R[:, 0], R[:, 1])
    N, ni = np.unique(night, return_inverse=True)
    if ctrl:
        rng = np.random.default_rng(ctrl)
        for j in range(
            len(N)
        ):  # move each night rigidly by 4-20 arcmin in a random direction (sky shift via small rotation)
            ang = rng.uniform(0, 2 * np.pi)
            s = np.radians(rng.uniform(4, 20) / 60)
            o = ni == j
            dec = R[o, 1] + np.degrees(s) * np.sin(ang)
            ra = R[o, 0] + np.degrees(s) * np.cos(ang) / np.cos(np.radians(R[o, 1]))
            u[o] = orb.unit(ra, dec)
            R[o, 0], R[o, 1] = ra, dec
    ut, inv = np.unique(t, return_inverse=True)
    E, tt = orb.observer(ut)
    E, tt = E[inv], tt[inv]
    return R, mag, k, e, u, E, tt, N, ni


def main():
    name = sys.argv[1]
    t0, t1, ra0, ra1, d0, d1 = map(float, sys.argv[2:8])
    ctrl = int(sys.argv[8]) if len(sys.argv) > 8 else 0
    tic = time.time()
    R, mag, k, e, u, E, tt, N, ni = build(name, t0, t1, ra0, ra1, d0, d1, ctrl)
    n = R[:, 3].astype(np.int64)
    lab, ng = tracklets(u, tt, n, mag, ni, k)
    tot = np.bincount(lab, n, ng)
    big = tot[lab]
    # hash and sort
    cs = 40 * AS
    NX = 40000
    ra = np.radians(R[:, 0] % 360)
    de = np.radians(R[:, 1])
    iy = ((de + np.pi / 2) / cs).astype(np.int64)
    cd = np.maximum(np.cos((iy + 0.5) * cs - np.pi / 2), 0.05)
    ix = (ra * cd / cs).astype(np.int64)
    key = iy * NX + ix
    o = np.lexsort((key, ni))
    R, mag, k, u, E, tt, ni, n, lab, big, key = (
        R[o],
        mag[o],
        k[o],
        u[o],
        E[o],
        tt[o],
        ni[o],
        n[o],
        lab[o],
        big[o],
        key[o],
    )
    ns = np.searchsorted(ni, np.arange(len(N)))
    ne = np.searchsorted(ni, np.arange(len(N)), side="right")
    nt = np.array([np.median(tt[a:b]) for a, b in zip(ns, ne)])
    nE = orb.observer(nt - 67.184 / 86400)[0]
    S1, S2, S3 = [], [], []
    for a, b in zip(ns, ne):
        ar = (
            len(
                np.unique(
                    (R[a:b, 1] * 10).astype(int) * 100000 + (R[a:b, 0] * 10 * np.cos(np.radians(R[a:b, 1]))).astype(int)
                )
            )
            * 0.01
            * (np.pi / 180) ** 2
        )
        g = np.unique(lab[a:b])
        T = tot[g]
        S1.append(len(g) / ar)
        S2.append(max((T >= 2).sum(), 1) / ar)
        S3.append(max((T >= 3).sum(), 1) / ar)
    S1, S2, S3 = map(np.array, (S1, S2, S3))
    D2 = (np.pi / 180) ** 2
    print(
        name,
        "ctrl",
        ctrl,
        "rows",
        len(R),
        "nights",
        len(N),
        {
            int(a): (int(b - c), int(x * D2), round(y * D2, 1), round(z * D2, 1))
            for a, b, c, x, y, z in zip(N, ne, ns, S1, S2, S3)
            if b - c > 300
        },
        f"{time.time()-tic:.0f} s",
        flush=True,
    )
    # seeds: first row of each group with >=2 detections
    f = np.unique(lab, return_index=True)[1]
    seeds = f[tot[lab[f]] >= 2]
    G = np.arange(0.0010, 0.0405, 0.0008)
    run(
        seeds[:2],
        *[u[:, i] for i in range(3)],
        *[E[:, i] for i in range(3)],
        tt,
        mag,
        n,
        key,
        ni,
        ns,
        ne,
        nE,
        nt,
        R[:, 7],
        S1,
        S2,
        S3,
        cs,
        NX,
        G,
        0.7,
        9.0,
        3,
        0.0,
    )
    print("seeds", len(seeds), f"{time.time()-tic:.0f} s", flush=True)
    H = run(
        seeds,
        *[u[:, i] for i in range(3)],
        *[E[:, i] for i in range(3)],
        tt,
        mag,
        n,
        key,
        ni,
        ns,
        ne,
        nE,
        nt,
        R[:, 7],
        S1,
        S2,
        S3,
        cs,
        NX,
        G,
        0.7,
        9.0,
        3,
        0.0,
    )
    print(
        "linked",
        (H[:, 0] > 0).sum(),
        "score pct",
        np.percentile(H[H[:, 0] > 0, 0], [50, 90, 99, 99.9]).round(1) if (H[:, 0] > 0).any() else "",
        f"{time.time()-tic:.0f} s",
        flush=True,
    )
    # refine: best first, collect rows, fit, merge
    order = np.argsort(-H[:, 0])
    used = np.zeros(len(R), bool)
    out = []
    buf = np.zeros(40, np.int64)
    KEEP = 9.0
    for q in order:
        if H[q, 0] < KEEP:
            break
        a = seeds[q]
        if used[a]:
            continue
        r = H[q, 1]
        b_ = E[a] @ u[a]
        rho = -b_ + np.sqrt(b_ * b_ - E[a] @ E[a] + r * r)
        X = E[a] + rho * u[a]
        V = H[q, 5:8].copy()
        B = int(H[q, 2])
        idx = []
        for kk in range(len(N)):
            d = nt[kk] - tt[a]
            if abs(d) > 9 or ne[kk] == ns[kk]:
                continue
            fz = d / (tt[B] - tt[a])
            tol = min(0.35 + 0.3 * np.hypot(1 - fz, fz), 1.6) * AS
            p = X + V * d - nE[kk]
            p /= np.linalg.norm(p)
            tn, c = look(
                u[:, 0],
                u[:, 1],
                u[:, 2],
                E[:, 0],
                E[:, 1],
                E[:, 2],
                tt,
                mag,
                n,
                key,
                ns[kk],
                ne[kk],
                X,
                V,
                tt[a],
                tol,
                mag[a],
                p[0],
                p[1],
                p[2],
                cs,
                NX,
                buf,
                0.0,
            )
            idx += list(buf[:c])
        idx = np.array(idx)
        F = None
        for it in range(4):
            sg = np.hypot(np.minimum(R[idx, 7], 0.3), 0.06)
            F = orb.Fit(R[idx, 0], R[idx, 1], tt[idx], sg, loc=(E[idx], tt[idx])).go([r] if it == 0 else [1 / F.p[2]])
            # re-collect within 25 days with the fitted orbit
            new = []
            for kk in range(len(N)):
                if ne[kk] == ns[kk] or abs(nt[kk] - F.t0) > (12 if it < 1 else 45):
                    continue
                D = F.pred(F.p, np.array([nt[kk]]), nE[kk][None], taylor=True)[0]
                c0 = orb.radec(D)
                y = int((np.radians(c0[1]) + np.pi / 2) / cs)
                for jy in (y - 1, y, y + 1):
                    x = int(np.radians(c0[0]) * max(np.cos((jy + 0.5) * cs - np.pi / 2), 0.05) / cs)
                    lo = ns[kk] + np.searchsorted(key[ns[kk] : ne[kk]], jy * NX + x - 1)
                    hi = ns[kk] + np.searchsorted(key[ns[kk] : ne[kk]], jy * NX + x + 1, side="right")
                    new += list(range(lo, hi))
            new = np.array(new)
            new = new[np.abs(mag[new] - np.median(mag[idx])) < 0.9]
            D = F.pred(F.p, tt[new], E[new], taylor=True)
            sd = np.linalg.norm(D - u[new], axis=1) / AS
            ex = np.maximum(np.abs(tt[new] - F.tt.mean()) / max(np.ptp(F.tt), 1), 1)
            idn = new[sd < np.minimum(np.maximum(3.5 * np.hypot(np.minimum(R[new, 7], 0.3), 0.06), 0.35) * ex, 2.0)]
            if len(idn) < 4 or len(np.unique(ni[idn])) < 3:
                break
            if set(idn) == set(idx):
                break
            idx = idn
        nn = np.unique(ni[idx])
        el = F.elements()
        used[idx] = True
        out.append(
            dict(
                score=H[q, 0],
                nights=len(nn),
                ndet=int(n[idx].sum()),
                span=np.ptp(tt[idx]),
                rms=F.rms,
                chi2=F.chi2,
                dof=2 * len(idx) - 5,
                r=el[3],
                a=el[0],
                e=el[1],
                i=el[2],
                q=el[4],
                mag=np.median(mag[idx]),
                smag=np.std(mag[idx]),
                ra=R[idx[0], 0],
                dec=R[idx[0], 1],
                t=F.t0,
                sg=np.sqrt(F.cov[2, 2]) / F.p[2],
                det=";".join(
                    f"{R[j,0]:.6f},{R[j,1]:.6f},{tt[j]-67.184/86400:.6f},{n[j]},{R[j,4]:.2f},{e['filter'].values[k[j]]},{R[j,7]:.3f}"
                    for j in idx[np.argsort(tt[idx])]
                ),
                p=",".join(repr(float(x)) for x in F.p),
            )
        )
    pd.DataFrame(out).to_csv(f"tracks_{name}_c{ctrl}.csv", index=False)
    print("tracks", len(out), f"{time.time()-tic:.0f} s", flush=True)


if __name__ == "__main__":
    main()
