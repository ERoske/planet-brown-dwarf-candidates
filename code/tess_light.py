"""Light of one star from NASA's TESS satellite, laid on the clock of its dips.

    python tess_light.py 142111219 --lap 6.935755 --t0 2460270.24746 --hours 2.95

The program asks NASA's open archive in which four-week stretches ("sectors") TESS measured the star, fetches the light,
takes out slow changes and prints how deep every dip is. A planet hides the same share of the light each time, and
nothing half a lap later. A pair of stars often shows two unequal dips. The program also saves a picture.

--sectors 10,37 skips the search for sectors. Downloads are kept, so a second run needs no network.
Other programs in this folder use find_sectors(), load() and flatten() from here.
"""

import argparse
import concurrent.futures as futures
import http.client
import io
import os
import threading
import time

import numpy as np

# ---------------------------------------------------------------- settings
DATA = os.environ.get("PLANET_DATA", "tess_data")  # folder for the downloads
HOST = "stpubdata.s3.us-east-1.amazonaws.com"  # NASA's open bucket
LAST = 110  # newest sector to ask for
BIN = 10 / 1440  # two-minute light is averaged to 10 minutes (days)

# The two-minute files carry a start time and a number in their names: sector, start time, number.
TWO_MINUTE = """
    1 2018206045859 0120  2 2018234235059 0121  3 2018263035959 0123  4 2018292075959 0124
    5 2018319095959 0125  6 2018349182500 0126  7 2019006130736 0131  8 2019032160000 0136
    9 2019058134432 0139  10 2019085135100 0140  11 2019112060037 0143  12 2019140104343 0144
    13 2019169103026 0146  14 2019198215352 0150  15 2019226182529 0151  16 2019253231442 0152
    17 2019279210107 0161  18 2019306063752 0162  19 2019331140908 0164  20 2019357164649 0165
    21 2020020091053 0167  22 2020049080258 0174  23 2020078014623 0177  24 2020106103520 0180
    25 2020133194932 0182  26 2020160202036 0188  27 2020186164531 0189  28 2020212050318 0190
    29 2020238165205 0193  30 2020266004630 0195  31 2020294194027 0198  32 2020324010417 0200
    33 2020351194500 0203  34 2021014023720 0204  35 2021039152502 0205  36 2021065132309 0207
    37 2021091135823 0208  38 2021118034608 0209  39 2021146024351 0210  40 2021175071901 0211
    41 2021204101404 0212  42 2021232031932 0213  43 2021258175143 0214  44 2021284114741 0215
    45 2021310001228 0216  46 2021336043614 0217  47 2021364111932 0218  48 2022027120115 0219
    49 2022057073128 0221  50 2022085151738 0222  51 2022112184951 0223  52 2022138205153 0224
    53 2022164095748 0226  54 2022190063128 0227  55 2022217014003 0242  56 2022244194134 0243
    57 2022273165103 0245  58 2022302161335 0247  59 2022330142927 0248  60 2022357055054 0249
    61 2023018032328 0250  62 2023043185947 0254  63 2023069172124 0255  64 2023096110322 0257
    65 2023124020739 0259  66 2023153011303 0260  67 2023181235917 0261  68 2023209231226 0262
    69 2023237165326 0264  70 2023263165758 0265  71 2023289093419 0266  72 2023315124025 0267
    73 2023341045131 0268  74 2024003055635 0269  75 2024030031500 0270  76 2024058030222 0271
    77 2024085201119 0272  79 2024142205832 0274  80 2024170053053 0275  81 2024196212429 0276
    82 2024223182411 0278  83 2024249191853 0280  84 2024274222008 0281  85 2024300212641 0282
    86 2024326142117 0283  87 2024353092137 0284  88 2025014115807 0285  89 2025042113628 0286
    90 2025071122000 0287  91 2025099153000 0288  92 2025127075000 0289  93 2025154050500 0290
    94 2025180145000 0291  95 2025206162959 0292  96 2025232030459 0293  97 2025258001959 0294
    98 2025312202959 0298  99 2026005125623 0300  100 2026033082000 0302  101 2026060005000 0303
    102 2026086090000 0304  103 2026111101500 0305  104 2026137223500 0306  105 2026164183000 0307
    106 2026192185000 0308  107 2026221103959 0309  108 2026250081459 0310  109 2026277215959 0311
"""
_w = TWO_MINUTE.split()
TWO = {int(_w[i]): (_w[i + 1], _w[i + 2]) for i in range(0, len(_w), 3)}
_local = threading.local()


# ---------------------------------------------------------------- the archive
def quad(tic):
    """Folder name of a star: its 16-digit number in groups of four."""
    s = f"{int(tic):016d}"
    return "/".join(s[i : i + 4] for i in range(0, 16, 4))


def keys(tic, sector):
    """The two places where the archive may hold the star's light."""
    out = [
        f"mast/hlsp/tess-spoc/s{sector:04d}/target/{quad(tic)}/"
        f"hlsp_tess-spoc_tess_phot_{int(tic):016d}-s{sector:04d}_tess_v1_lc.fits"
    ]
    if sector in TWO:
        start, number = TWO[sector]
        out.append(
            f"tess/public/tid/s{sector:04d}/{quad(tic)}/tess{start}-s{sector:04d}-{int(tic):016d}-{number}-s_lc.fits"
        )
    return out


def ask(method, key):
    """One request. Returns the bytes (GET) or True (HEAD), or None if the file isn't there."""
    for attempt in range(4):
        try:
            if getattr(_local, "c", None) is None:
                _local.c = http.client.HTTPSConnection(HOST, timeout=60)
            _local.c.request(method, "/" + key, headers={"User-Agent": "research-script"})
            r = _local.c.getresponse()
            body = r.read()
            if r.status in (403, 404):
                return None
            if r.status == 200:
                return True if method == "HEAD" else body
        except Exception:
            _local.c = None
            time.sleep(1 + attempt)
    raise IOError(f"no answer for {key}")


def find_sectors(tic, last=LAST):
    """Numbers of the sectors for which the archive has a light curve of this star."""

    def there(s):
        return any(ask("HEAD", k) for k in keys(tic, s))

    with futures.ThreadPoolExecutor(6) as pool:
        yes = list(pool.map(there, range(1, last + 1)))
    return [s for s, y in zip(range(1, last + 1), yes) if y]


def sector(tic, s):
    """One sector: time (BJD - 2457000), light (1 = normal), share of the light that is the star's, step, center x and y."""
    path = os.path.join(DATA, f"{tic}_{s}.npz")
    if os.path.exists(path):
        z = np.load(path)
        return z["t"], z["f"], float(z["q"]), float(z["cad"]), z["cx"], z["cy"]
    from astropy.io import fits

    body = None
    for k in keys(tic, s):
        body = ask("GET", k)
        if body:
            break
    if not body:
        return None
    with fits.open(io.BytesIO(body)) as h:
        d = h[1].data
        t = np.array(d["TIME"], float)
        f = np.array(d["PDCSAP_FLUX"], float)
        bad = np.array(d["QUALITY"])
        nothing = np.full(len(t), np.nan)
        cx = np.array(d["MOM_CENTR1"], float) if "MOM_CENTR1" in d.names else nothing
        cy = np.array(d["MOM_CENTR2"], float) if "MOM_CENTR2" in d.names else nothing
        share = h[1].header.get("CROWDSAP")
    good = np.isfinite(t) & np.isfinite(f) & (bad == 0)
    t, f, cx, cy = t[good], f[good], cx[good], cy[good]
    if len(t) < 50:
        return None
    step = np.median(np.diff(t))
    if step < 0.003:
        n = int(round(BIN / step))
        m = len(t) // n * n
        block = t[:m].reshape(-1, n)
        ok = (block[:, -1] - block[:, 0]) < 0.02
        t = block.mean(1)[ok]
        f = np.median(f[:m].reshape(-1, n), 1)[ok]
        cx = np.nanmedian(cx[:m].reshape(-1, n), 1)[ok]
        cy = np.nanmedian(cy[:m].reshape(-1, n), 1)[ok]
        step = n * step
    f = f / np.median(f)
    share = np.nan if share is None else float(share)
    os.makedirs(DATA, exist_ok=True)
    np.savez(path, t=t, f=f, q=share, cad=step, cx=cx, cy=cy)
    return t, f, share, step, cx, cy


def load(tic, sectors, threads=4):
    """Several sectors at once: dictionary sector -> what sector() returns."""
    with futures.ThreadPoolExecutor(threads) as pool:
        got = list(pool.map(lambda s: (s, sector(tic, s)), sectors))
    return {s: x for s, x in got if x is not None}


# ---------------------------------------------------------------- the dips
def flatten(t, f, lap, t0, length, window=None):
    """Divide by a slowly bending curve that never sees the dips. t0 in the same time as t; length of a dip in days.
    Returns the flat light and the time from the nearest dip (days)."""
    phase = (t - t0 + lap / 2) % lap - lap / 2
    outside = np.abs(phase) > 0.75 * length
    w = max(3 * length, 0.6) if window is None else window
    curve = np.full(len(f), np.nan)
    edges = np.r_[0, np.where(np.diff(t) > 0.4)[0] + 1, len(t)]  # never fit across a gap
    for a, b in zip(edges[:-1], edges[1:]):
        for i in range(a, b):
            k = np.where((np.abs(t[a:b] - t[i]) < w) & outside[a:b])[0]
            if len(k) <= 12:
                continue
            x, y = t[a:b][k] - t[i], f[a:b][k]
            c = np.polyfit(x, y, 2 if len(k) > 25 else 1)
            r = y - np.polyval(c, x)
            keep = np.abs(r) < 4 * 1.4826 * np.median(np.abs(r - np.median(r))) + 1e-9
            c = np.polyfit(x[keep], y[keep], 2 if keep.sum() > 25 else 1)
            curve[i] = np.polyval(c, 0)
    return f / curve, phase


def error_of_one(t, flat, phase, length, step):
    """How much the average of a dip-long stretch scatters where there is no dip."""
    quiet = np.isfinite(flat) & (np.abs(phase) > 0.75 * length)
    n = max(3, int(round(0.7 * length / step)))
    x, tq = flat[quiet], t[quiet]
    blocks = [x[i : i + n].mean() for i in range(0, len(x) - n, n) if tq[i + n - 1] - tq[i] < 1.5 * n * step]
    if len(blocks) < 8:
        return 1.4826 * np.median(np.abs(x - np.median(x))) / np.sqrt(n)
    return 1.4826 * np.median(np.abs(blocks - np.median(blocks)))


def mean_depth(d, e):
    """Weighted mean and its error, in percent."""
    w = 1 / np.asarray(e) ** 2
    return 100 * (w * np.asarray(d)).sum() / w.sum(), 100 / np.sqrt(w.sum())


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("tic", type=int, help="number of the star in the TESS list")
    p.add_argument("--lap", type=float, required=True, help="days between two dips")
    p.add_argument("--t0", type=float, required=True, help="middle of one dip (BJD)")
    p.add_argument("--hours", type=float, required=True, help="length of a dip")
    p.add_argument("--sectors", help="for example 10,37")
    a = p.parse_args()
    t0, length = a.t0 - 2457000, a.hours / 24
    sectors = [int(s) for s in a.sectors.split(",")] if a.sectors else find_sectors(a.tic)
    light = load(a.tic, sectors)
    print(f"TIC {a.tic}: light in sectors {', '.join(map(str, sorted(light))) or 'none'}")
    dips, half, picture = [], [], []
    for s, (t, f, share, step, _, _) in sorted(light.items()):
        flat, phase = flatten(t, f, a.lap, t0, length)
        err = error_of_one(t, flat, phase, length, step)
        picture.append((phase, flat))
        for where, out in ((t0, dips), (t0 + a.lap / 2, half)):
            for n in range(int(np.ceil((t[0] - where) / a.lap)), int((t[-1] - where) / a.lap) + 1):
                inside = (np.abs(t - where - n * a.lap) < 0.35 * length) & np.isfinite(flat)
                if inside.sum() >= 0.6 * 0.7 * length / step:
                    out.append((s, n, where + n * a.lap, 1 - flat[inside].mean(), err))
    if not dips:
        print("no dip falls into the light")
        return
    print("sector  dip   middle (BJD)     depth")
    for s, n, tc, d, e in dips:
        print(f"{s:6d} {n:4d}   {tc + 2457000:.3f}   {100 * d:6.3f}% +- {100 * e:.3f}")
    d, e = mean_depth([x[3] for x in dips], [x[4] for x in dips])
    print(f"all {len(dips)} dips: {d:.3f}% +- {e:.3f}, that is {d / e:.0f} times the error")
    for name, rest in (("even", 0), ("odd", 1)):
        some = [x for x in dips if x[1] % 2 == rest]
        if some:
            print("%-4s dips: %.3f%% +- %.3f" % (name, *mean_depth([x[3] for x in some], [x[4] for x in some])))
    if half:
        print("half a lap later: %.3f%% +- %.3f" % mean_depth([x[3] for x in half], [x[4] for x in half]))
    draw(a, picture, d)


def draw(a, picture, depth):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    x = 24 * np.concatenate([p for p, _ in picture])
    y = 100 * np.concatenate([f for _, f in picture])
    show = np.isfinite(y) & (np.abs(x) < 3 * a.hours)
    x, y = x[show], y[show]
    fig, ax = plt.subplots(figsize=(8, 4.5))
    ax.plot(x, y, ".", ms=3, color="0.7")
    edges = np.arange(-3 * a.hours, 3 * a.hours + 0.01, a.hours / 8)
    which = np.digitize(x, edges)
    mid = [(edges[k - 1] + edges[k]) / 2 for k in range(1, len(edges)) if (which == k).sum() > 2]
    val = [np.median(y[which == k]) for k in range(1, len(edges)) if (which == k).sum() > 2]
    ax.plot(mid, val, "o-", color="tab:blue")
    ax.set_xlabel("hours from the middle of the dip")
    ax.set_ylabel("light (percent of normal)")
    ax.set_title(f"TIC {a.tic}, lap {a.lap} days, depth {depth:.2f}%")
    name = f"TIC{a.tic}_dips.png"
    fig.savefig(name, dpi=130, bbox_inches="tight")
    print("picture:", name)


if __name__ == "__main__":
    main()
