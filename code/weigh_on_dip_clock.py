"""Does a star swing in step with its dips?

    python weigh_on_dip_clock.py SPEEDS_FOLDER clocks.csv out.csv

SPEEDS_FOLDER holds files from the DACE archive in Geneva. clocks.csv lists known dips with the columns name, ra, dec
(degrees), lap (days) and t0 (BJD of the middle of a dip). A planet pulls hardest a quarter of a lap before and after
the dip, so the shape of the swing and its timing are fixed. Only its size, one zero point for each instrument and some extra noise
are free. The table lists the swing in meters per second, its error, and the gain over a star at rest. A negative swing
is a wrong sign: no planet.

nights() makes one speed for each night and instrument out of a DACE file, always from the same kind of spectrum file and the
same line template, because a change of template alone can shift a speed by 100 m/s.
"""

import glob, json, os, sys, numpy as np, pandas as pd, warnings
from scipy.spatial import cKDTree

warnings.filterwarnings("ignore")


def vec(ra, dec):
    a, d = np.radians(ra), np.radians(dec)
    return np.c_[np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)]


def load(f):
    d = json.load(open(f, encoding="utf8"))
    o = {}
    for p in d.get("parameters", []):
        v = [p[k] for k in p if k.endswith("Values")]
        o[p["variableName"]] = v[0] if v else None
    return pd.DataFrame(o)


def nights(D):
    """one speed a night per instrument; same kind of file for all"""
    out = []
    D = D.copy()
    mk = D["ccf_mask"].astype(str) if "ccf_mask" in D else pd.Series("", index=D.index)
    ok = pd.to_numeric(D.rv, errors="coerce").abs() < 4e5
    mk = mk.where(~mk.isin(["9999.999", "nan", "None", ""]), "")
    cnt = mk[ok & (mk != "")].groupby(D["instrument_name"]).nunique()
    # a different star template (mask) shifts all speeds by up to ~100 m/s: treat it as another instrument
    D["insm"] = [f"{i}~{m}" if (m and cnt.get(i, 1) > 1) else i for i, m in zip(D["instrument_name"], mk)]
    for ins, g in D.groupby("insm"):
        g = g[
            (g.rv_extraction_method == "CCF")
            & (pd.to_numeric(g.rv, errors="coerce").abs() < 4e5)
            & pd.to_numeric(g.rv_err, errors="coerce").between(1e-6, 200)
        ]
        if not len(g):
            continue
        # newest pipeline, then the file type that covers most spectra
        g = g[g.is_latest_drs == True] if (g.is_latest_drs == True).sum() >= 0.8 * g.spectrum_id.nunique() else g
        pref = ["POSTDRS_A", "POSTDRS_TELL_CORR_A", "POSTDRS_SKYSUB_A"]
        c = g.groupby("source_product_file_ext").spectrum_id.nunique()
        best = max(c.index, key=lambda x: (c[x], -pref.index(x) if x in pref else -9))
        h = g[g.source_product_file_ext == best].drop_duplicates("spectrum_id")
        h = h.assign(
            t=pd.to_numeric(h.rjd, errors="coerce") + 2400000,
            v=pd.to_numeric(h.rv, errors="coerce"),
            e=pd.to_numeric(h.rv_err, errors="coerce"),
            bis=pd.to_numeric(h.ccf_bispan, errors="coerce"),
            fw=pd.to_numeric(h.ccf_fwhm, errors="coerce"),
        )
        h = h[(h.e > 0) & (h.e < 200) & h.v.abs().between(0, 4e5)]
        if len(h) < 3:
            continue
        for n, k in h.groupby(np.floor(h.t - 0.2)):
            w = 1 / k.e**2
            out.append(
                (
                    np.average(k.t, weights=w),
                    np.average(k.v, weights=w),
                    1 / np.sqrt(w.sum()),
                    ins,
                    np.average(k.bis),
                    np.average(k.fw),
                    k.program_code.iloc[0],
                    k.pub_reference.iloc[0],
                )
            )
    return pd.DataFrame(out, columns=["t", "v", "e", "ins", "bis", "fw", "prog", "pub"])


def clean(N):
    """fixed rules: drop nights with errors over 5x the star's middle error, and wild ones over 8 robust sigma from the instrument's middle"""
    k = []
    for i, g in N.groupby("ins"):
        if len(g) < 3:
            continue
        m = g.v.median()
        s = max(1.4826 * np.median(np.abs(g.v - m)), g.e.median())
        k.append(g[(g.e < 5 * g.e.median()) & ((g.v - m).abs() < 8 * s)])
    return pd.concat(k).sort_values("t").reset_index(drop=True) if k else N.iloc[:0]


def fit(N, P, T0, era):
    """swing on a given clock (lap P, middle of a dip T0): best (log-likelihood, swing, error, extra noise, scatter), and the same without a swing"""
    t, v, e = N.T
    ph = (t - T0) / P
    S = -np.sin(2 * np.pi * ph)
    X = np.c_[S, np.eye(2)[era][:, np.unique(era)]]
    best = None
    for s in np.r_[0, np.geomspace(0.5, 200, 40)]:
        w = 1 / (e**2 + s**2)
        A = X.T @ (w[:, None] * X)
        try:
            Ci = np.linalg.inv(A)
        except np.linalg.LinAlgError:
            return None
        b = Ci @ (X.T @ (w * v))
        r = v - X @ b
        L = -0.5 * (w * r * r).sum() + 0.5 * np.log(w).sum()
        if best is None or L > best[0]:
            best = (L, b[0], np.sqrt(Ci[0, 0]), s, np.sqrt(np.mean(r * r)))
    X0 = X[:, 1:]
    b0 = None
    for s in np.r_[0, np.geomspace(0.5, 200, 40)]:
        w = 1 / (e**2 + s**2)
        A = X0.T @ (w[:, None] * X0)
        bb = np.linalg.inv(A) @ (X0.T @ (w * v))
        r = v - X0 @ bb
        L = -0.5 * (w * r * r).sum() + 0.5 * np.log(w).sum()
        if b0 is None or L > b0[0]:
            b0 = (L, s, np.sqrt(np.mean(r * r)))
    return best, b0


if __name__ == "__main__":
    folder, table, out = sys.argv[1:4]
    C = pd.read_csv(table)
    near = cKDTree(vec(C.ra.values, C.dec.values))
    R = []
    for f in sorted(glob.glob(os.path.join(folder, "*.json"))):
        name = os.path.basename(f)[:-5]
        try:
            D = load(f)
        except Exception as x:
            print(name, repr(x)[:80])
            continue
        if not len(D):
            continue
        N = nights(D)
        if len(N) < 4:
            continue
        ra, dec = pd.to_numeric(D.ra_deg, errors="coerce").median(), pd.to_numeric(D.dec_deg, errors="coerce").median()
        if ra != ra:
            continue
        era = pd.factorize(N.ins)[0]
        x = N[["t", "v", "e"]].values.copy()
        for a in range(era.max() + 1):
            x[era == a, 1] -= np.median(x[era == a, 1])
        era = np.minimum(era, 1)
        for i in near.query_ball_point(vec([ra], [dec])[0], np.radians(75 / 3600)):
            c = C.loc[i]
            k = fit(x, c.lap, c.t0, era)
            if k is None or len(x) <= 2 + len(np.unique(era)):
                continue
            a, b = k
            R.append(
                dict(
                    star=name,
                    clock=c["name"],
                    lap=c.lap,
                    nights=len(x),
                    swing=round(a[1], 1),
                    error=round(a[2], 1),
                    sigma=round(a[1] / a[2], 1),
                    gain=round(2 * (a[0] - b[0]), 1),
                    extra_noise=round(a[3], 1),
                    scatter_before=round(b[2], 1),
                    scatter_after=round(a[4], 1),
                )
            )
    R = pd.DataFrame(R).sort_values("gain", ascending=False)
    R.to_csv(out, index=False)
    print(R.head(30).to_string(index=False))
