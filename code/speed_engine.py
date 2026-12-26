"""Tools for star speeds: read a file, clean it, make nightly means, fit the star without a planet, look for swings.

Used by speed_search.py. A file is what the DACE archive in Geneva gives for one star (JSON with a list "parameters").
The steps: nights() drops bad spectra and keeps one line template per instrument, like() fits offsets, a slow drift
and activity terms with extra noise for each instrument, scan() tries every lap, and fap() asks how often shuffled
speeds do as well.
"""

import json, re, numpy as np, pandas as pd, warnings

warnings.filterwarnings("ignore")
FLOOR = dict(ESPR=0.3, HARP=0.5, CORA=3.0)
IND = ["fw", "bis", "con", "s", "ha", "na"]


def fn(s):
    return re.sub(r"[ /*]", "_", s)


def load(f):
    d = json.load(open(f, encoding="utf8"))
    o = {}
    for p in d.get("parameters", []):
        v = [p[k] for k in p if k.endswith("Values")]
        o[p["variableName"]] = v[0] if v else None
    return pd.DataFrame(o)


def mad(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return 1.4826 * np.median(np.abs(x - np.median(x))) if len(x) else np.nan


def nights(D, kind="best", log=None):
    out = []
    note = []
    N = lambda c: pd.to_numeric(D[c], errors="coerce") if c in D else pd.Series(np.nan, index=D.index)
    D = D.assign(
        t=N("rjd") + 2400000.0,
        v=N("rv"),
        e=N("rv_err"),
        bis=N("ccf_bispan"),
        fw=N("ccf_fwhm"),
        con=N("ccf_contrast"),
        s=N("spectro_smw"),
        ha=N("spectro_halpha"),
        na=N("spectro_na"),
        rhk=N("spectro_rhk"),
    )
    for c in ("s", "ha", "na", "con", "fw"):
        D.loc[(D[c] <= 0) | (D[c].abs() > 1e5), c] = np.nan
    D.loc[(D.rhk > -2) | (D.rhk < -7), "rhk"] = np.nan
    for ins, g in D.groupby("instrument_name"):
        g = g[(g.rv_extraction_method == "CCF") & (g.v.abs() < 4e5) & (g.e > 0) & (g.e < 50)]
        if "drs_qc" in g:
            q = g[g.drs_qc.astype(str) != "False"]
            if q.spectrum_id.nunique() >= 0.67 * g.spectrum_id.nunique():
                g = q
        if len(g) < 3:
            continue
        if "is_latest_drs" in g:
            a = g[g.is_latest_drs == True]
            if a.spectrum_id.nunique() >= 0.8 * g.spectrum_id.nunique():
                g = a
            else:
                b = g[g.is_latest_drs != True]
                g = b if b.spectrum_id.nunique() >= a.spectrum_id.nunique() else a
        c = g.groupby("source_product_file_ext").spectrum_id.nunique()
        n = g.spectrum_id.nunique()
        T, A = "POSTDRS_TELL_CORR_A", "POSTDRS_A"
        if kind == "best":
            k = T if c.get(T, 0) >= 0.9 * n else A if c.get(A, 0) >= 0.5 * n else c.idxmax()
        else:
            k = A if c.get(T, 0) >= 0.9 * n and c.get(A, 0) >= 0.5 * n else T if c.get(T, 0) >= 0.5 * n else c.idxmax()
        h = g[g.source_product_file_ext == k].copy()
        mk = h.ccf_mask.astype(str).str.strip() if "ccf_mask" in h else pd.Series("", index=h.index)
        h["mk"] = mk.where(~mk.isin(["9999.999", "nan", "None", "NaN", ""]), "")
        cn = h.groupby("mk").spectrum_id.nunique()
        real = cn[cn.index != ""]
        major = real.idxmax() if len(real) else ""
        h.loc[h.mk == "", "mk"] = major
        cn = h.groupby("mk").spectrum_id.nunique()
        h["rk"] = -h.mk.map(cn)
        h = h.sort_values("rk", kind="stable").drop_duplicates("spectrum_id").copy()
        n0 = len(h)  # one template per spectrum, the commonest first
        if len(h) < 3:
            continue
        bad = pd.Series(False, index=h.index)
        for u, hh in h.groupby("mk"):
            q = hh.e > 3 * hh.e.median()
            for c_ in ("fw", "con"):
                m = mad(hh[c_])
                if np.isfinite(m) and m > 0 and len(hh) >= 5:
                    q |= (hh[c_] - hh[c_].median()).abs() > 6 * max(m, 1e-3 * abs(hh[c_].median()))
            bad[hh.index] = q.values
        h = h[~bad]
        if h.mk.nunique() > 1:
            note.append(
                f"{ins} templates " + " ".join(f"{x}:{y}" for x, y in h.groupby("mk").spectrum_id.nunique().items())
            )
        if bad.sum():
            note.append(f"{ins}: {int(bad.sum())} of {n0} spectra out")
        fl = FLOOR.get(ins[:4], 0.5)
        for (u, nn), q in h.groupby([h.mk, np.floor(h.t - 0.2)]):
            w = 1 / q.e**2
            r = dict(
                t=np.average(q.t, weights=w),
                v=np.average(q.v, weights=w),
                e=max(1 / np.sqrt(w.sum()), fl),
                ins=ins + ("" if u == major else "~" + u),
                n=len(q),
                kind=k,
            )
            for c_ in IND + ["rhk"]:
                x = q[c_]
                ok = x.notna()
                r[c_] = np.average(x[ok], weights=w[ok]) if ok.any() else np.nan
            out.append(r)
    X = pd.DataFrame(out)
    if not len(X):
        return X, note
    era = X.ins.values.astype(object)
    era[(X.ins == "HARPN") & (X.t < 2456240)] = "HARPN_a"
    era[(X.ins == "HARPN") & (X.t > 2459300)] = "HARPN_c"
    X["era"] = era
    return X.sort_values("t").reset_index(drop=True), note


# ---------- linear pieces
def base_cols(t, era, bend, act):
    C = [(era == k).astype(float) for k in np.unique(era)]
    x = (t - t.mean()) / max(np.ptp(t), 1)
    C.append(x)
    if bend:
        C.append(x**2)
    for a in act:
        C.append(a)
    return np.column_stack(C)


def like(L, y, e, era, js=None, it=12):
    """ML fit with one extra-noise term per era; returns lnL, coeffs, jitter per row"""
    E = np.unique(era)
    n = {k: (era == k).sum() for k in E}
    big = [k for k in E if n[k] >= 8]
    grp = np.array([k if k in big else "_" for k in era], object)
    G = np.unique(grp)
    j = {g: max(0.0, mad(y[grp == g]) if (grp == g).sum() > 3 else 1.0) * 0.7 for g in G} if js is None else dict(js)
    for g in G:
        j.setdefault(g, 1.0)
    for _ in range(it):
        s2 = e**2 + np.array([j[g] for g in grp]) ** 2
        w = 1 / np.sqrt(s2)
        A = L * w[:, None]
        c, *_ = np.linalg.lstsq(A, y * w, rcond=None)
        r = y - L @ c
        Ci = np.linalg.pinv(A.T @ A)
        lev = np.einsum("ij,jk,ik->i", A, Ci, A)
        new = {}
        for g in G:
            m = grp == g
            R = r[m] ** 2
            dof = max(m.sum() - lev[m].sum(), 1.0)
            # solve sum(R/(e^2+j^2)) = dof
            lo, hi = 0.0, max(5.0, 3 * np.sqrt(R.max()))
            f = lambda q: np.sum(R / (e[m] ** 2 + q * q)) - dof
            if f(0.0) <= 0:
                new[g] = 0.0
            else:
                for _k in range(40):
                    mid = (lo + hi) / 2
                    if f(mid) > 0:
                        lo = mid
                    else:
                        hi = mid
                new[g] = (lo + hi) / 2
        d = max(abs(new[g] - j[g]) for g in G)
        j = new
        if d < 1e-3:
            break
    s2 = e**2 + np.array([j[g] for g in grp]) ** 2
    w = 1 / np.sqrt(s2)
    c, *_ = np.linalg.lstsq(L * w[:, None], y * w, rcond=None)
    r = y - L @ c
    return -0.5 * np.sum(r**2 / s2) - 0.5 * np.sum(np.log(2 * np.pi * s2)), c, np.sqrt(s2), j


def grid(T, pmin=1.1, over=6, pmax=None):
    f0 = 1 / (pmax or T)
    return np.arange(f0, 1 / pmin, 1 / (over * T))


def scan(t, y, s, L, F, nsh=0, rng=None, era=None, chunk=3000):
    """fixed weights; returns share of chi2 removed at each frequency, and best share for each shuffle"""
    w = 1 / s
    A = L * w[:, None]
    Q, _ = np.linalg.qr(A)
    Y = y * w
    r = Y - Q @ (Q.T @ Y)
    c0 = r @ r
    M = [r]
    if nsh:
        rng = rng or np.random.default_rng(1)
        R = np.empty((len(y), nsh))
        ix = {k: np.where(era == k)[0] for k in np.unique(era)}
        for b in range(nsh):
            q = r.copy()
            for k, i in ix.items():
                q[i] = r[rng.permutation(i)]
            R[:, b] = q - Q @ (Q.T @ q)
        M = np.column_stack([r, R])
    else:
        M = r[:, None]
    c = np.sum(M**2, axis=0)
    Z = np.empty(len(F))
    mx = np.zeros(M.shape[1])
    tt = t - t.mean()
    M32 = M.astype(np.float32)
    for a in range(0, len(F), chunk):
        f = F[a : a + chunk]
        ph = 2 * np.pi * np.outer(f, tt)
        C = np.cos(ph) * w
        S = np.sin(ph) * w
        C -= (C @ Q) @ Q.T
        S -= (S @ Q) @ Q.T
        nc = np.sqrt(np.sum(C * C, 1)) + 1e-9
        C /= nc[:, None]
        S -= np.sum(S * C, 1)[:, None] * C
        ns = np.sqrt(np.sum(S * S, 1)) + 1e-9
        ok = ns > 1e-3 * np.sqrt(len(y))
        S /= ns[:, None]
        S[~ok] = 0
        P = (C.astype(np.float32) @ M32) ** 2 + (S.astype(np.float32) @ M32) ** 2
        P /= c.astype(np.float32)
        Z[a : a + chunk] = P[:, 0]
        mx = np.maximum(mx, P.max(0))
    return Z, mx[1:], c0


def fap(z, mx):
    """odds that luck gives z or more; Gumbel fit to the ln-likelihood-like score for the tail"""
    n = len(mx)
    k = (mx >= z).sum()
    g = lambda q: -np.log1p(-np.minimum(q, 0.999999))
    x = g(mx)
    b = np.std(x) * np.sqrt(6) / np.pi
    m = np.mean(x) - 0.5772 * b
    p = -np.expm1(-np.exp(-(g(z) - m) / b))
    return (k / n if k >= 10 else float(p)), float(p), float(m), float(b)
