"""Gets the raw places of one star from the fourth data release of ESA's Gaia satellite (December 2026).

    python gaia_positions.py SOURCE_ID [more]

Gaia passed over each star dozens of times. epoch(source_id) returns one row for every passage: time, scan angle, place along the scan with
its error, brightness and flags. The files on ESA's server hold millions of stars, so the program reads only the pages
it needs, a few megabytes for each star. FILES is a list of the server's files (path, tab, size in bytes), which you
make once from the server's directory listing. Only stars brighter than magnitude 16 are in these files.
"""

import os, sys, time, json, io, struct, threading, urllib.request
import concurrent.futures as cf
import pandas as pd, pyarrow.parquet as pq
import datafusion as df
from datafusion.object_store import Http

# ---------------------------------------------------------------- settings
HERE = os.environ.get("GAIA_DATA", "gaia_data")  # folder for the downloads
FILES = os.path.join(HERE, "files.txt")
HOST = "https://cdn.gea.esac.esa.int"
D4 = "0123456789AB"
_reg = None


def regions():
    global _reg
    if _reg is None:
        _reg = {}
        for l in open(FILES):
            p = l.split("\t")[0].strip()
            r = p.split("region=")[1].split("/")[0]
            _reg.setdefault(r, []).append(p[2:])
    return _reg


def path_digits(source_id):
    h = int(source_id) >> 35
    b, r = divmod(h, 4**12)
    s = ""
    for _ in range(12):
        r, k = divmod(r, 4)
        s = str(k) + s
    return D4[b] + s


def region_of(source_id):
    d = path_digits(source_id)
    R = regions()
    for n in range(2, 14):
        if d[:n] in R:
            return d[:n]
    return None


COLS = (
    "source_id, transit_id, ra0, dec0, agis_source_excess_noise, obs_time_tcb, obs_time_bary_corr, scan_pos_angle, parallax_factor_al, colour_factor_al, "
    "centroid_pos_al, centroid_pos_error_al, used_by_agis_al, ipd_error_al, transit_acq_flags, transit_proc_flags, ccd_proc_flags, multipeak, blended, g_mag, g_class, gates, zeta"
)
BASE = HOST + "/Gaia/gdr4/Golden_sample/EpochAstrometryGoldenSample/"
_loc = threading.local()
_lock = threading.Lock()
_rng = None


def _ranges():
    """file -> (first source, last source), learned from file ends and kept in ranges.json"""
    global _rng
    if _rng is None:
        p = os.path.join(HERE, "ranges.json")
        _rng = json.load(open(p)) if os.path.exists(p) else {}
    return _rng


def _get(u, a, b):
    for k in range(4):
        try:
            return urllib.request.urlopen(
                urllib.request.Request(u, headers={"User-Agent": "research-script", "Range": f"bytes={a}-{b}"}),
                timeout=40,
            ).read()
        except Exception:
            if k == 3:
                raise
            time.sleep(1 + 2 * k)


def _foot(p):
    n = _sizes()[p]
    b = _get(BASE + p, n - 65536, n - 1)
    m = struct.unpack("<I", b[-8:-4])[0]
    if m + 8 > len(b):
        b = _get(BASE + p, n - 8 - m, n - 1)
    md = pq.read_metadata(io.BytesIO(b"PAR1" + b[-(m + 8) :]))
    s = [md.row_group(i).column(1).statistics for i in range(md.num_row_groups)]
    return p, [min(x.min for x in s), max(x.max for x in s)]


_sz = None


def _sizes():
    global _sz
    if _sz is None:
        _sz = {l.split("\t")[0][2:]: int(l.split("\t")[1]) for l in open(FILES)}
    return _sz


def file_of(sid):
    r = region_of(sid)
    if r is None:
        return None
    R = _ranges()
    fs = regions()[r]
    miss = [f for f in fs if f not in R]
    if miss:
        with cf.ThreadPoolExecutor(6) as ex:
            got = dict(ex.map(_foot, miss))
        with _lock:
            R.update(got)
            tmp = os.path.join(HERE, f"ranges.{os.getpid()}.{threading.get_ident()}.tmp")
            json.dump(R, open(tmp, "w"))
            try:
                os.replace(tmp, os.path.join(HERE, "ranges.json"))
            except OSError:
                pass
    for f in fs:
        if R[f][0] <= sid <= R[f][1]:
            return f
    return None


def _ctx():
    if not hasattr(_loc, "c"):
        _loc.c = df.SessionContext(
            df.SessionConfig(
                {
                    "datafusion.execution.parquet.pushdown_filters": "true",
                    "datafusion.execution.parquet.reorder_filters": "true",
                    "datafusion.execution.target_partitions": "2",
                }
            )
        )
        _loc.c.register_object_store("https://", Http(HOST), "cdn.gea.esac.esa.int")
        _loc.n = 0
    return _loc.c


LITE = COLS.replace("colour_factor_al, ", "").replace("ipd_error_al, ", "")


def epoch(sid, cache=True, lite=False):
    """table with one row per passage (lists hold up to 9 CCD values); None if the star isn't in the G < 16 files"""
    sid = int(sid)
    p = os.path.join(HERE, f"{sid}.parquet")
    if cache and os.path.exists(p):
        return pd.read_parquet(p)
    f = file_of(sid)
    if f is None:
        return None
    for k in range(4):
        try:
            c = _ctx()
            _loc.n += 1
            t = f"e{_loc.n}"
            c.register_parquet(t, BASE + f)
            d = c.sql(
                f"SELECT {LITE if lite else COLS} FROM {t} WHERE source_id = {sid} ORDER BY transit_id"
            ).to_pandas()
            c.deregister_table(t)
            break
        except Exception:
            if k == 3:
                raise
            time.sleep(2 + 3 * k)
            del _loc.c
    if not len(d):
        return None
    if cache:
        d.to_parquet(p, compression="zstd")
    return d


if __name__ == "__main__":
    for a in sys.argv[1:]:
        t = time.time()
        d = epoch(int(a))
        print(a, None if d is None else d.shape, round(time.time() - t, 1), "s")
