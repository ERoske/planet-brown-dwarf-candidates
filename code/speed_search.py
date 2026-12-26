"""Blind search for planets in public star speeds.

    python speed_search.py names.txt found.jsonl

names.txt holds one star per line. For each one the folder SPEEDS must hold its file from the DACE archive in Geneva
(name with spaces turned into _, ending .json). The program cleans the speeds, fits the star without a planet, looks for
up to three swings with laps from 1.1 days to the length of the record, and compares each with 1,000 shuffled copies of
the same speeds. One line of JSON per star. Every activity measure gets its own search, so that a lap shared with the
star's spots shows up.

EXTRA may hold speeds from other instruments: a table (CSV) with the columns star, instrument, t (BJD), v and e (m/s), S.
"""

import os
import re
import sys

for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[k] = "1"
import json, time, traceback
import numpy as np, pandas as pd
from speed_engine import IND, base_cols, fap, fn, grid, like, load, mad, nights, scan

# ---------------------------------------------------------------- settings
SPEEDS = os.environ.get("PLANET_SPEEDS", "speeds")  # folder with one DACE file per star
EXTRA = os.environ.get("PLANET_EXTRA_SPEEDS", "")  # optional table with speeds of other instruments
_C = {}


def norm(s):
    s = str(s).upper()
    s = re.sub(r"[\s_]", "", s)
    s = re.sub(r"^GL(IESE)?-?(?=\d)", "GJ", s)
    s = re.sub(r"^(HD|GJ|HIP|BD|CD)[-_]?0*(?=\d)", r"\1", s)
    return s


def outside(names):
    """nights of the same star from the extra table"""
    if not EXTRA:
        return []
    if not _C:
        h = pd.read_csv(EXTRA)
        h["k"] = h.star.map(norm)
        _C.update({k: g for k, g in h.groupby("k")})
    out = []
    for k in names:
        if k not in _C:
            continue
        for lab, g in _C[k].groupby("instrument"):
            g = g[(g.e > 0) & (g.e < 20)]
            r = []
            for n, q in g.groupby(np.floor(g.t - 0.2)):
                w = 1 / q.e**2
                r.append(
                    dict(
                        t=np.average(q.t, weights=w),
                        v=np.average(q.v, weights=w),
                        e=max(1 / np.sqrt(w.sum()), 1.0),
                        ins=lab,
                        era=lab,
                        n=len(q),
                        s=float(q.S.mean()) if "S" in q and (q.S > 0).all() else np.nan,
                    )
                )
            if len(r) >= 8:
                out.append(pd.DataFrame(r))
        break
    return out


def star(name, kind="best", join=True, file=None):
    f = file or os.path.join(SPEEDS, fn(name) + ".json")
    D = load(f)
    if not len(D) or "rv" not in D:
        return None, ["empty file"], D
    X, note = nights(D, kind)
    if not len(X):
        return None, note + ["nothing left"], D
    nm = set(norm(x) for x in [name] + list(D.target_catname.dropna().unique()) if len(str(x)) > 3)
    if join:
        for o in outside(sorted(nm)):
            X = pd.concat([X, o])
            note.append(f"joined {len(o)} nights of {o.ins.iloc[0]}")
    c = X.era.value_counts()
    X = X[X.era.map(c) >= 4].sort_values("t").reset_index(drop=True)
    return X, note, D


def acts(X):
    """indicators centerd per era, scaled, missing=0, clipped"""
    A = {}
    for c in IND:
        if c not in X:
            continue
        x = X[c].values.astype(float).copy()
        z = np.zeros(len(x))
        good = 0
        for k in np.unique(X.era):
            m = (X.era == k).values
            q = x[m]
            ok = np.isfinite(q)
            if ok.sum() < 6:
                continue
            s = mad(q)
            if not np.isfinite(s) or s <= 0:
                continue
            z[m] = np.where(ok, np.clip((q - np.nanmedian(q)) / s, -5, 5), 0)
            good += ok.sum()
        if good >= 0.5 * len(x):
            A[c] = z
    return A


def null(X, useact=True, log=None):
    """choice of bend and activity terms, thrown-out nights"""
    X = X.copy()
    note = []
    bend = False
    pick = []
    for rnd in range(3):
        t, y, e, era = X.t.values, X.v.values.astype(float), X.e.values, X.era.values.astype(str)
        y = y - pd.Series(y).groupby(era).transform("median").values
        A = acts(X) if useact else {}
        n = len(y)
        L = base_cols(t, era, False, [])
        l0, c, s, jj = like(L, y, e, era)
        L2 = base_cols(t, era, True, [])
        l2, *_ = like(L2, y, e, era)
        bend = 2 * (l2 - l0) - np.log(n) >= 6
        lb = l2 if bend else l0
        pick = []
        while len(pick) < 3 and A:
            best = None
            for k in A:
                if k in pick:
                    continue
                l, *_ = like(base_cols(t, era, bend, [A[q] for q in pick + [k]]), y, e, era)
                if best is None or l > best[0]:
                    best = (l, k)
            if best is None or 2 * (best[0] - lb) - np.log(n) < 6:
                break
            lb = best[0]
            pick.append(best[1])
        L = base_cols(t, era, bend, [A[q] for q in pick])
        lb, c, s, jj = like(L, y, e, era)
        r = y - L @ c
        sd = mad(r)
        bad = (np.abs(r) > 5 * sd) & (np.abs(r) > 5 * e)
        lim = max(1, int(0.05 * n))
        if bad.sum() == 0 or rnd == 2:
            break
        o = np.argsort(-np.abs(r) * bad)[: min(lim, bad.sum())]
        note.append("nights out: " + ", ".join(f"{t[i]:.1f} ({r[i]:+.1f})" for i in o))
        X = X.drop(X.index[o]).reset_index(drop=True)
        c_ = X.era.value_counts()
        X = X[X.era.map(c_) >= 4].reset_index(drop=True)
    return dict(X=X, t=t, y=y, e=e, era=era, A=A, bend=bool(bend), pick=pick, L=L, l=lb, s=s, j=jj, r=r, note=note)


def wave(t, P):
    p = 2 * np.pi * (t - t.mean()) / P
    return np.column_stack([np.cos(p), np.sin(p)])


def refine(t, y, s, L, P, T):
    f = 1 / P + np.linspace(-0.6, 0.6, 61) / T
    f = f[f > 0]
    z, _, _ = scan(t, y, s, L, f)
    return 1 / f[z.argmax()], z.max()


def fitwave(m, P, L=None):
    L = m["L"] if L is None else L
    W = np.column_stack([L, wave(m["t"], P)])
    l, c, s, j = like(W, m["y"], m["e"], m["era"])
    A = W / s[:, None]
    C = np.linalg.pinv(A.T @ A)
    a, b = c[-2:]
    K = np.hypot(a, b)
    g = np.array([a, b]) / K
    eK = np.sqrt(g @ C[-2:, -2:] @ g)
    return l, K, eK, np.arctan2(b, a), j, m["y"] - W @ c, s


def hunt(m, nsh=1000, seed=1, maxw=3, pmin=1.1):
    t, y, e, era = m["t"], m["y"], m["e"], m["era"]
    T = np.ptp(t)
    F = grid(T, pmin)
    L = m["L"]
    out = []
    rng = np.random.default_rng(seed)
    l, c, s, j = like(L, y, e, era)
    for k in range(maxw):
        z, mx, c0 = scan(t, y, s, L, F, nsh, rng, era)
        i = int(z.argmax())
        p, pg, gm, gb = fap(z[i], mx)
        P, zz = refine(t, y, s, L, 1 / F[i], T)
        lw, K, eK, ph, jj, r, s2 = fitwave(m, P, L)
        o = np.argsort(-z)
        tops = []
        for q in o:
            if all(abs(F[q] - x) > 1 / T for x, _ in tops):
                tops.append((F[q], z[q]))
            if len(tops) == 5:
                break
        out.append(
            dict(
                P=float(P),
                K=float(K),
                eK=float(eK),
                ph=float(ph),
                p=float(p),
                pg=float(pg),
                z=float(z[i]),
                dlnL=float(lw - l),
                top=[(round(1 / a, 3), round(float(b), 3)) for a, b in tops],
                gm=gm,
                gb=gb,
                rms=float(np.std(r)),
                z01=float(np.quantile(mx, 0.99)) if nsh else None,
            )
        )
        if p > 0.01:
            break
        L = np.column_stack([L, wave(t, P)])
        l, c, s, j = like(L, y, e, era)
    return out


def one(name, nsh=1000, file=None):
    t0 = time.time()
    r = dict(star=name)
    try:
        X, note, D = star(name, file=file)
        r["note"] = note
        if X is None or len(X) < 15 or np.ptp(X.t) < 60:
            r["why"] = "too few nights"
            r["n"] = 0 if X is None else len(X)
            return r
        m = null(X)
        X = m["X"]
        r["note"] = note + m["note"]
        r.update(
            n=len(m["t"]),
            T=float(np.ptp(m["t"])),
            ins={k: int(v) for k, v in pd.Series(m["era"]).value_counts().items()},
            kind="/".join(sorted(set(str(k)[8:] for k in X.kind.dropna().unique()))) if "kind" in X else "",
            bend=m["bend"],
            act=m["pick"],
            scat=float(np.std(m["y"])),
            rms0=float(np.std(m["r"])),
            jit={k: round(float(v), 2) for k, v in m["j"].items()},
            e=float(np.median(m["e"])),
            rhk=float(X.rhk.median()) if "rhk" in X else None,
            d0=float(m["t"].min()),
            d1=float(m["t"].max()),
        )
        r["w"] = hunt(m, nsh)
        m2 = null(X, useact=False)
        r["plain"] = hunt(m2, 300, maxw=1)
        for k, a in m["A"].items():  # each activity measure on its own clock
            q = dict(m)
            q["y"] = a * 1.0
            q["e"] = np.full(len(a), 0.05)
            L = base_cols(m["t"], m["era"], False, [])
            _, _, s, _ = like(L, q["y"], q["e"], m["era"])
            F = grid(np.ptp(m["t"]))
            z, mx, _ = scan(m["t"], q["y"], s, L, F, 300, np.random.default_rng(3), m["era"])
            i = int(z.argmax())
            r.setdefault("actp", {})[k] = (round(1 / F[i], 2), float(fap(z[i], mx)[0]))
        g = pd.to_numeric(D.ra_deg, errors="coerce").median(), pd.to_numeric(D.dec_deg, errors="coerce").median()
        r["ra"], r["dec"] = map(float, g)
    except Exception:
        r["err"] = traceback.format_exc()[-400:]
    r["sec"] = round(time.time() - t0, 1)
    return r


if __name__ == "__main__":
    names = [x.strip() for x in open(sys.argv[1], encoding="utf8") if x.strip()]
    done = set()
    if os.path.exists(sys.argv[2]):
        done = {json.loads(x)["star"] for x in open(sys.argv[2], encoding="utf8")}
    for s in names:
        if s in done or not os.path.exists(os.path.join(SPEEDS, fn(s) + ".json")):
            continue
        r = one(s)
        with open(sys.argv[2], "a", encoding="utf8") as out:
            out.write(json.dumps(r) + "\n")
        print(
            s,
            "nights",
            r.get("n"),
            "lap, swing (m/s), odds of luck:",
            [(round(w["P"], 3), round(w["K"], 2), w["p"]) for w in r.get("w", [])],
            r.get("why", "") + r.get("err", "")[-200:],
            flush=True,
        )
