"""Looks for failed stars among the public spectra of the James Webb telescope.

    python webb_search.py out.tsv chunk1.pkl chunk2.pkl ...

Most of these faint dots are galaxies. The program brings every spectrum to one common scale and asks what fits it
better: the shape of a known failed star, or a smooth curve that can bend but has no gaps. LIBRARY is a file with the
spectra of known failed stars, taken from the same archive: a pickled list of dictionaries with name, fit (type), lit, ra, dec, sn, cov and F
(flux on the grid W). Each chunk is a pickled list of dictionaries with w, f, e (wavelength, flux, error), oid, SRCRA, SRCDEC. Only read
pickle files that you made yourself. The column "gain" of the output says by how much the failed star wins. The best
ones then went against mixtures of galaxies, and were looked at by eye.
"""

import os, pickle, sys, time, warnings
import numpy as np

warnings.filterwarnings("ignore")
# ---------------------------------------------------------------- settings
LIBRARY = os.environ.get("DWARF_LIBRARY", "known_dwarfs.pkl")
# common PRISM grid: native sampling (dl in micron as a function of wavelength)
_L = np.array([0.55, 0.7, 0.9, 1.1, 1.3, 1.6, 2, 2.5, 3, 3.5, 4, 4.5, 5, 5.4])
_D = np.array(
    [0.0036, 0.0067, 0.0121, 0.0169, 0.0197, 0.0205, 0.0189, 0.016, 0.0136, 0.0117, 0.0102, 0.009, 0.008, 0.0075]
)


def dl(l):
    return np.interp(l, _L, _D)


g = [0.80]
while g[-1] < 5.20:
    g.append(g[-1] + dl(g[-1]))
W = np.array(g)
NW = len(W)


def toGrid(w, f, e, W=W):
    ok = np.isfinite(f) & np.isfinite(e) & (e > 0) & (f != 0)
    if ok.sum() < 60:
        return np.full(len(W), np.nan), np.full(len(W), np.nan)
    F = np.interp(W, w[ok], f[ok], left=np.nan, right=np.nan)
    E = np.interp(W, w[ok], e[ok], left=np.nan, right=np.nan)
    bad = np.interp(W, w, (~ok).astype(float)) > 0.6
    F[bad] = np.nan
    E[bad] = np.nan
    return F, E


def smooth_basis(W, n=7):
    x = np.log(W)
    x = 2 * (x - x[0]) / (x[-1] - x[0]) - 1
    return np.polynomial.chebyshev.chebvander(x, n - 1)


CAP = 25.0


def capchi(r):
    return np.minimum(r * r, CAP).sum()


def lin(A, y, s, cap=True):
    B = A / s[:, None]
    b = y / s
    c, *_ = np.linalg.lstsq(B, b, rcond=None)
    r = b - B @ c
    # one robust pass
    k = np.abs(r) < 5 * max(1, np.median(np.abs(r)) * 1.48)
    if k.sum() > A.shape[1] + 5 and (~k).any():
        c, *_ = np.linalg.lstsq(B[k], b[k], rcond=None)
        r = b - B @ c
    return c, r


# pass 1: dwarf shapes (D) against a smooth curve (S) for every spectrum in given chunk files
def loadlib(minsn=20):
    L = pickle.load(open(LIBRARY, "rb"))
    L = [
        o
        for o in L
        if o["sn"] >= minsn
        and o["cov"] > 0.97
        and not o["fit"].startswith("Y2")
        or (o["name"].startswith(("CWISEP", "WISEPA", "WISEP", "WISE")) and o["cov"] > 0.97 and o["sn"] > 5)
    ]
    out = []
    for o in L:
        T = o["F"].copy()
        b = ~np.isfinite(T)
        if b.any():
            T[b] = np.interp(W[b], W[~b], T[~b])
        o["T"] = T / np.nanpercentile(T, 95)
        out.append(o)
    return out


def corelib(L):
    want = [
        "M9",
        "L0",
        "L1",
        "L2",
        "L3",
        "L5",
        "L6",
        "L7",
        "L8",
        "L9",
        "T0",
        "T1",
        "T2",
        "T3",
        "T4",
        "T5",
        "T6",
        "T7",
        "T8",
        "T9",
        "Y0",
        "Y1",
        "M1",
    ]
    out = []
    for t in want:
        c = [i for i, o in enumerate(L) if o["fit"].startswith(t)]
        c.sort(key=lambda i: -L[i]["sn"])
        out += [i for i in c[:1]] + [i for i in c if "sd" in L[i]["lit"]][:1]
    return sorted(set(out))


x = np.log(W) - np.log(W).mean()
x = x / np.abs(x).max()


def dfit(F, E, L, excl=None, wm=None):
    ok = np.isfinite(F) & np.isfinite(E) & (E > 0)
    if wm is not None:
        ok &= wm
    y = F[ok]
    e = E[ok]
    sc = np.nanmedian(np.abs(y)) + 1e-300
    y = y / sc
    e = e / sc
    T = np.array([o["T"][ok] for o in L])
    one = np.ones(ok.sum())
    A = np.stack([T, T * x[ok], np.broadcast_to(one, T.shape)], -1)  # K,N,3
    w = 1 / e**2
    for it in range(2):
        AtA = np.einsum("kni,n,knj->kij", A, w, A)
        Aty = np.einsum("kni,n,n->ki", A, w, y)
        AtA += np.eye(3) * 1e-9 * np.trace(AtA, axis1=1, axis2=2)[:, None, None]
        c = np.linalg.solve(AtA, Aty[..., None])[..., 0]
        r = (y - np.einsum("kni,ki->kn", A, c)) / e
        chi = np.minimum(r * r, CAP).sum(1)
        chi = np.where((c[:, 0] <= 0) | (np.abs(c[:, 1]) > 1.0 * np.abs(c[:, 0])), 1e9, chi)
        if excl is not None:
            chi[excl] = 1e9
        k = np.argmin(chi)
        if it == 0:
            rk = np.abs(r[k])
            s = max(1, 1.48 * np.median(rk))
            w = np.where(rk > 5 * s, 0, 1 / e**2)
    return chi, k, c[k] * sc, ok


def sfit(F, E, ok, n=7):
    B = smooth_basis(W, n)[ok]
    c, r = lin(B, F[ok], E[ok])
    return capchi(r)


def snr(F, E, a, b):
    m = (W >= a) & (W <= b) & np.isfinite(F) & np.isfinite(E)
    return float(np.median(F[m] / E[m])) if m.sum() > 2 else np.nan


if __name__ == "__main__":
    L = loadlib()
    core = corelib(L)
    LC = [L[i] for i in core]
    print("core", [L[i]["fit"][:3] for i in core])
    la = np.array([o["ra"] for o in L])
    ld = np.array([o["dec"] for o in L])
    out = sys.argv[1]
    t = time.time()
    rows = []
    done = set()
    if os.path.exists(out):
        done = {l.split("\t")[0] for l in open(out)}
    fo = open(out, "a")
    for f in sys.argv[2:]:
        tag = os.path.basename(f)
        if tag in done:
            continue
        R = pickle.load(open(f, "rb"))
        n = 0
        for o in R:
            if "err" in o:
                continue
            F, E = toGrid(o["w"], o["f"], o["e"])
            if np.isfinite(F).sum() < 120:
                continue
            try:
                ra = float(o["SRCRA"])
                de = float(o["SRCDEC"])
            except:
                ra = de = 0
            ex = (np.abs(la - ra) * np.cos(np.radians(de)) < 4 / 3600) & (np.abs(ld - de) < 4 / 3600)
            if not (
                np.nanmedian(F / E) > 0.25
                or snr(F, E, 1.2, 1.32) > 1.2
                or snr(F, E, 3.95, 4.35) > 1.2
                or snr(F, E, 1.5, 1.65) > 1.2
            ):
                continue
            exc = ex[core]
            chi, k, c, ok = dfit(F, E, LC, exc if exc.any() else None)
            cs = sfit(F, E, ok)
            if (cs - chi[k]) / max(1, min(cs, chi[k]) / ok.sum()) > -15:
                chi, k, c, ok = dfit(F, E, L, ex if ex.any() else None)
            else:
                k = core[k]
                z = np.full(len(L), 1e9)
                z[core] = chi
                chi = z
            cs12 = sfit(F, E, ok, 12)
            nn = ok.sum()
            s2 = max(1, min(cs, chi[k]) / nn)
            fo.write(
                "\t".join(
                    map(
                        str,
                        [
                            tag,
                            o["oid"],
                            round(ra, 6),
                            round(de, 6),
                            o.get("SRCTYPE"),
                            o.get("STLARITY"),
                            nn,
                            round(snr(F, E, 1.2, 1.32), 2),
                            round(snr(F, E, 1.5, 1.65), 2),
                            round(snr(F, E, 3.95, 4.35), 2),
                            round(snr(F, E, 3.2, 3.4), 2),
                            round(float(np.nanmedian(F / E)), 2),
                            round(chi[k], 1),
                            round(cs, 1),
                            round(cs12, 1),
                            round((cs - chi[k]) / s2, 1),
                            L[k]["name"][:24].replace("\t", " "),
                            L[k]["fit"][:6],
                            round(float(c[1] / c[0]), 2),
                        ],
                    )
                )
                + "\n"
            )
            n += 1
        fo.flush()
        print(tag, n, round(time.time() - t, 1), flush=True)
