"""Tools for places on the sky and for FITS pictures. companion_gap.py and companion_ride.py use them.

Places: where a star stands on a given date, with its own orbit if it has one, the angle and the gap between two places,
small offsets in arcseconds.
Pictures: a reader for FITS files, plain or Rice-compressed (the way NOIRLab keeps the pictures of DECam and Mosaic-3),
and the three kinds of sky map that occur in their headers: ZPN (UKIRT and VISTA), TPV (DECam and Mosaic-3) and TAN.

Units: right ascension and declination in degrees (J2000 frame), motions in milliarcseconds a year, parallaxes in
milliarcseconds, dates in years with a fraction (2017.5 is the middle of 2017). Pixels are counted from 0.
Needs only numpy.
"""

import csv
import gzip
import json
import math
import re

import numpy as np

ARCSEC = 206264.806247  # arcseconds in one radian


# ---------------------------------------------------------------- dates and places
def year_of(mjd):
    """Modified Julian Date to a year with a fraction."""
    return 2000 + (mjd - 51544.5) / 365.25


def earth(year):
    """Place of the Earth as seen from the Sun, in Earth-Sun distances (the almanac's short formula). Good enough to get
    a parallax right to about one percent."""
    n = (year - 2000) * 365.25
    g = math.radians(357.528 + 0.9856003 * n)
    sun = math.radians(280.460 + 0.9856474 * n + 1.915 * math.sin(g) + 0.020 * math.sin(2 * g))
    r = 1.00014 - 0.01671 * math.cos(g) - 0.00014 * math.cos(2 * g)
    tilt = math.radians(23.4393)
    return -r * math.cos(sun), -r * math.cos(tilt) * math.sin(sun), -r * math.sin(tilt) * math.sin(sun)


def parallax_shift(year, ra, dec, parallax):
    """How far east and north the Earth's trip around the Sun moves a star on a date (in the unit of the parallax)."""
    a, d = np.radians(ra), np.radians(dec)
    x, y, z = earth(year)
    east = parallax * (x * np.sin(a) - y * np.cos(a))
    north = parallax * (x * np.cos(a) * np.sin(d) + y * np.sin(a) * np.sin(d) - z * np.cos(d))
    return east, north


def place_on(year, ra, dec, pmra, pmdec, parallax, epoch=2017.5):
    """Place of a star on a date: its motion since the epoch of the catalog, plus parallax. Works for arrays, too."""
    east, north = parallax_shift(year, ra, dec, parallax)
    t = year - epoch
    return ra + (pmra * t + east) / 3.6e6 / np.cos(np.radians(dec)), dec + (pmdec * t + north) / 3.6e6


def offset(ra, dec, ra0, dec0):
    """Arcseconds east and north of a place ra0, dec0, on a flat sheet that touches the sky there."""
    a, d, a0, d0 = np.radians(ra), np.radians(dec), math.radians(ra0), math.radians(dec0)
    q = np.sin(d) * math.sin(d0) + np.cos(d) * math.cos(d0) * np.cos(a - a0)
    east = ARCSEC * np.cos(d) * np.sin(a - a0) / q
    return east, ARCSEC * (np.sin(d) * math.cos(d0) - np.cos(d) * math.sin(d0) * np.cos(a - a0)) / q


def place_from_offset(east, north, ra0, dec0):
    """The way back from offset(): a place on the sky."""
    x, y, d0 = east / ARCSEC, north / ARCSEC, math.radians(dec0)
    q = math.cos(d0) - y * math.sin(d0)
    dec = math.degrees(math.atan2(math.sin(d0) + y * math.cos(d0), math.hypot(x, q)))
    return ra0 + math.degrees(math.atan2(x, q)), dec


def angle_and_gap(star, other):
    """Angle (degrees, from north through east) and gap (arcseconds) from a star to another place."""
    a1, d1, a2, d2 = map(math.radians, (*star, *other))
    da = a2 - a1
    north = math.cos(d1) * math.sin(d2) - math.sin(d1) * math.cos(d2) * math.cos(da)
    angle = math.degrees(math.atan2(math.sin(da) * math.cos(d2), north)) % 360
    h = math.sin((d2 - d1) / 2) ** 2 + math.cos(d1) * math.cos(d2) * math.sin(da / 2) ** 2
    return angle, 2 * math.asin(math.sqrt(h)) * ARCSEC


def place_beside(star, angle, gap):
    """The place at this angle and gap from a star."""
    a, d = map(math.radians, star)
    r, p = gap / ARCSEC, math.radians(angle)
    d2 = math.asin(math.sin(d) * math.cos(r) + math.cos(d) * math.sin(r) * math.cos(p))
    a2 = a + math.atan2(math.sin(p) * math.sin(r) * math.cos(d), math.cos(r) - math.sin(d) * math.sin(d2))
    return math.degrees(a2), math.degrees(d2)


# ---------------------------------------------------------------- stars and their motions
STEADY = ("ra", "dec", "pmra", "pmdec", "parallax", "ref_epoch")
ORBIT = ("period", "t_periastron", "eccentricity", "inclination", "arg_periastron")
ORBIT += ("pos_ascending_node", "semi_major_axis")
CURVE = ("pm{}_primary", "pm{}_barycentre", "acceleration_{}_primary", "derivative_acceleration_{}_primary")
COLUMNS = (*STEADY, *ORBIT, *(c.format(k) for k in ("ra", "dec") for c in CURVE), "from_center")


def cell(text):
    """A number from a cell of a table; nan if the cell is empty or holds something else."""
    try:
        return float(text)
    except (TypeError, ValueError):
        return math.nan


def read_stars(path):
    """Motions of stars by name, from a CSV table or a JSON file (one star or a list). The columns have Gaia's names.

    Always needed: ra, dec, pmra, pmdec and parallax. Without ref_epoch the numbers count for 2017.5, as in Gaia DR4.
    For a star with an orbit in Gaia's table of double stars: period, t_periastron (days), eccentricity, inclination,
    arg_periastron, pos_ascending_node (degrees), semi_major_axis (milliarcseconds). Then ra, dec and the motion have
    to be those of that solution, which belong to the center of the double.
    For the brighter star of a close pair in Gaia's table of resolved pairs: pmra_primary, pmra_barycentre,
    acceleration_ra_primary, derivative_acceleration_ra_primary, and the same four for dec."""
    with open(path, encoding="utf-8-sig", newline="") as fh:
        rows = json.load(fh) if path.lower().endswith(".json") else list(csv.DictReader(fh))
    stars = {}
    for row in rows if isinstance(rows, list) else [rows]:
        star = {k: cell(row.get(k)) for k in COLUMNS}
        star = {k: v for k, v in star.items() if math.isfinite(v)}
        missing = [k for k in STEADY[:5] if k not in star]
        if missing:
            raise SystemExit(f"{row.get('name', 'the star')} in {path} has no {', '.join(missing)}")
        stars[str(row.get("name", ""))] = star
    return stars


def orbit_shift(year, star):
    """How far the light of a star is east and north of the center of its double (milliarcseconds), from its orbit."""
    size, c, s = star["semi_major_axis"], math.cos, math.sin
    slant, turn, node = (math.radians(star[k]) for k in ("inclination", "arg_periastron", "pos_ascending_node"))
    a = size * (c(turn) * c(node) - s(turn) * s(node) * c(slant))
    b = size * (c(turn) * s(node) + s(turn) * c(node) * c(slant))
    f = size * (-s(turn) * c(node) - c(turn) * s(node) * c(slant))
    g = size * (-s(turn) * s(node) + c(turn) * c(node) * c(slant))
    days = (year - star.get("ref_epoch", 2017.5)) * 365.25
    clock = 2 * math.pi * (days - star["t_periastron"]) / star["period"]
    e, swing = star["eccentricity"], clock
    for _ in range(80):
        swing -= (swing - e * s(swing) - clock) / (1 - e * c(swing))
    x, y = c(swing) - e, math.sqrt(1 - e * e) * s(swing)
    return b * x + g * y, a * x + f * y


def center_shift(year, star):
    """How far a star stands east and north of the center of its own close pair (milliarcseconds): from its orbit, or
    from the curved path in Gaia's table of resolved pairs. Zero for a star without either."""
    if "period" in star:
        return orbit_shift(year, star)
    t, out = year - star.get("ref_epoch", 2017.5), []
    for k in ("ra", "dec"):
        own, center, bend, more = (star.get(c.format(k), 0) for c in CURVE)
        out.append((own - center) * t + 0.5 * bend * t**2 + more * t**3 / 6)
    return tuple(out)


def star_on(year, star):
    """Place of a star on a date, from its row in read_stars(): motion, parallax, and its orbit if it has one."""
    ra, dec = place_on(year, *(star.get(k, 0) for k in STEADY[:5]), star.get("ref_epoch", 2017.5))
    if "period" in star:
        east, north = orbit_shift(year, star)
        return ra + east / 3.6e6 / math.cos(math.radians(dec)), dec + north / 3.6e6
    return ra, dec


# ---------------------------------------------------------------- the sky map of a picture
class SkyMap:
    """Turns places on the sky into pixels and back, with the distortion of the camera, as written in the header."""

    def __init__(self, header):
        words = str(header.get("CTYPE1", ""))
        self.kind = next((k for k in ("ZPN", "TPV") if k in words), "TAN")
        self.center = float(header["CRVAL1"]), float(header["CRVAL2"])
        self.pixel0 = float(header["CRPIX1"]), float(header["CRPIX2"])
        cd = [[header.get(f"CD{i}_{j}", 0) for j in (1, 2)] for i in (1, 2)]
        self.matrix = np.array(cd, float)
        if not np.linalg.det(self.matrix):
            raise ValueError("the header has no CD matrix, so the sky map can't be read")
        self.back = np.linalg.inv(self.matrix)
        self.scale = math.sqrt(abs(np.linalg.det(self.matrix))) * 3600  # arcseconds per pixel
        if self.kind == "ZPN":
            self.radial = [float(header.get(f"PV2_{k}") or 0) for k in range(6)]
            self.radial[1] = self.radial[1] or 1.0
        if self.kind == "TPV":
            if any(float(header.get(f"PV{i}_{k}") or 0) for i in (1, 2) for k in range(11, 40)):
                raise ValueError("the sky map has terms above the third order, which this program doesn't know")
            self.bend = [[float(header.get(f"PV{i}_{k}", k == 1)) for k in range(11)] for i in (1, 2)]

    def bent(self, x, y):
        """The TPV distortion: two polynomials of the third order, the second one with x and y swapped."""

        def poly(p, x, y):
            """Value of one polynomial."""
            line = p[0] + p[1] * x + p[2] * y + p[3] * np.hypot(x, y)
            square = p[4] * x * x + p[5] * x * y + p[6] * y * y
            return line + square + p[7] * x**3 + p[8] * x * x * y + p[9] * x * y * y + p[10] * y**3

        return poly(self.bend[0], x, y), poly(self.bend[1], y, x)

    def pixel(self, ra, dec):
        """Pixel x, y of a place. Works for arrays, too."""
        a, d = np.radians(ra), np.radians(dec)
        a0, d0 = map(math.radians, self.center)
        x = np.cos(d) * np.sin(a - a0)
        y = np.sin(d) * math.cos(d0) - np.cos(d) * math.sin(d0) * np.cos(a - a0)
        z = np.sin(d) * math.sin(d0) + np.cos(d) * math.cos(d0) * np.cos(a - a0)
        if self.kind == "ZPN":
            s = np.hypot(x, y)
            t = np.arctan2(s, z)
            r = sum(p * t**k for k, p in enumerate(self.radial))
            f = np.degrees(np.where(s > 0, r / np.where(s > 0, s, 1), 1))
            u, v = x * f, y * f
        else:
            u, v = u0, v0 = np.degrees(x / z), np.degrees(y / z)
            if self.kind == "TPV":
                with np.errstate(over="ignore", invalid="ignore"):
                    for _ in range(12):  # the distortion is small, so a few rounds undo it
                        a, b = self.bent(u, v)
                        u, v = u + (u0 - a), v + (v0 - b)
                    a, b = self.bent(u, v)
                    u = np.where(np.hypot(u0 - a, v0 - b) < 1e-5, u, np.nan)  # far off the chip it makes no sense
        px = self.back[0, 0] * u + self.back[0, 1] * v + self.pixel0[0] - 1
        return px, self.back[1, 0] * u + self.back[1, 1] * v + self.pixel0[1] - 1

    def sky(self, x, y, near):
        """Place of a pixel, found in steps from a place nearby."""
        ra, dec = near
        step = 1 / 3600
        for _ in range(8):
            wide = step / math.cos(math.radians(dec))
            x0, y0 = self.pixel(ra, dec)
            x1, y1 = self.pixel(ra + wide, dec)
            x2, y2 = self.pixel(ra, dec + step)
            go = np.linalg.solve(np.array([[x1 - x0, x2 - x0], [y1 - y0, y2 - y0]], float), [x - x0, y - y0])
            ra += go[0] * wide
            dec += go[1] * step
        return float(ra), float(dec)


# ---------------------------------------------------------------- FITS files
BLOCK = 2880  # bytes; every part of a FITS file fills whole blocks
NUMBERS = {8: ">u1", 16: ">i2", 32: ">i4", -32: ">f4", -64: ">f8"}
WIDTH = {"L": 1, "B": 1, "A": 1, "I": 2, "J": 4, "K": 8, "E": 4, "D": 8}  # bytes of a table entry
RICE = {1: (3, 6), 2: (4, 14), 4: (5, 25)}  # bytes of a pixel: bits that give the number of low bits, and its maximum


def card(text):
    """Value in a header line, from the text behind the equals sign."""
    text = text.strip()
    if text.startswith("'"):
        return text[1:].split("'")[0].strip()
    text = text.split("/")[0].strip()
    if text in ("T", "F"):
        return text == "T"
    for kind in (int, lambda t: float(t.replace("D", "E"))):
        try:
            return kind(text)
        except ValueError:
            pass
    return text


def parts(data):
    """Header of every part of a FITS file, and the place where its data begin."""
    found, at = [], 0
    while at + BLOCK <= len(data):
        header, done = {}, False
        while not done:
            if at + BLOCK > len(data):
                raise ValueError("the file ends in the middle of a header")
            lines = [data[at + 80 * k : at + 80 * k + 80].decode("latin1") for k in range(36)]
            at += BLOCK
            for line in lines:
                if line[:8].strip() == "END":
                    done = True
                    break
                name, sign, value = (line[9:] if line.startswith("HIERARCH ") else line).partition("=")
                if line[8:10] == "= " or (sign and line.startswith("HIERARCH ")):  # the second kind has long names
                    header[name.strip()] = card(value)
        found.append((header, at))
        size = 0
        if header.get("NAXIS"):
            size = math.prod(int(header[f"NAXIS{k + 1}"]) for k in range(int(header["NAXIS"])))
            size = (size + int(header.get("PCOUNT") or 0)) * abs(int(header["BITPIX"])) // 8
        at += -(-size // BLOCK) * BLOCK
    return found


class Chip:
    """One picture in a FITS file. header is its own, top is that of the whole file (date, telescope)."""

    def __init__(self, data, top, header, start):
        self.data, self.top, self.header, self.start = data, top, header, start
        self.packed = header.get("ZIMAGE") is True
        z = "Z" if self.packed else ""
        self.nx, self.ny = int(header[z + "NAXIS1"]), int(header[z + "NAXIS2"])
        self.floats = int(header[z + "BITPIX"]) < 0

    def rows(self, first, last):
        """Rows first to last - 1 as an array. Pixels without a measurement are nan."""
        if self.packed:
            return rice_rows(self, first, last)
        kind = np.dtype(NUMBERS[int(self.header["BITPIX"])])
        at = self.start + first * self.nx * kind.itemsize
        raw = np.frombuffer(self.data, kind, (last - first) * self.nx, at).reshape(-1, self.nx)
        out = raw.astype(float) * float(self.header.get("BSCALE", 1)) + float(self.header.get("BZERO", 0))
        if "BLANK" in self.header and not self.floats:
            out[raw == self.header["BLANK"]] = np.nan
        return out


def chips(path):
    """All pictures in a FITS file, plain or Rice-compressed, as it is or inside a .gz file."""
    with open(path, "rb") as fh:
        data = fh.read()
    if data[:2] == b"\x1f\x8b":
        data = gzip.decompress(data)
    if data[:6] != b"SIMPLE":
        raise ValueError("this is not a FITS file")
    found, table = parts(data), ("BINTABLE", "TABLE")
    return [
        Chip(data, found[0][0], header, start)
        for header, start in found
        if header.get("ZIMAGE") is True or (header.get("NAXIS") == 2 and header.get("XTENSION") not in table)
    ]


# ---------------------------------------------------------------- Rice compression
def rice_row(code, count, block, size):
    """One row of whole numbers out of its Rice code. Each number is stored as the step from the one before. A step is
    cut in two: the high part is a run of zeros that ends with a one, then follow the low bits as they are. Each block
    of numbers says first how many low bits it uses."""
    head, most = RICE[size]
    bits = f"{int.from_bytes(code, 'big'):0{8 * len(code)}b}"
    at = 8 * size  # the row begins with its first number in full
    steps = []
    while len(steps) < count:
        low = int(bits[at : at + head], 2) - 1
        at += head
        n = min(block, count - len(steps))
        if low < 0:  # no steps at all in this block
            steps += [0] * n
        elif low == most:  # a wild block, whose steps are stored in full
            steps += [int(bits[k : k + 8 * size], 2) for k in range(at, at + 8 * size * n, 8 * size)]
            at += 8 * size * n
        else:
            for _ in range(n):
                one = bits.index("1", at)
                end = one + 1 + low
                steps.append((one - at) << low | int(bits[one + 1 : end] or "0", 2))
                at = end
    steps = np.array(steps, np.int64)
    steps = (steps >> 1) ^ -(steps & 1)  # even numbers stand for steps up, odd ones for steps down
    half = 1 << (8 * size - 1)
    first = int.from_bytes(code[:size], "big", signed=size > 1)
    values = first + np.cumsum(steps)
    return (values + half) % (2 * half) - half if size > 1 else values % 256


def dither_table():
    """The 10,000 random numbers that the FITS standard lays down for rounded brightness values."""
    out, seed = np.empty(10000), 1.0
    for i in range(10000):
        t = 16807.0 * seed
        seed = t - 2147483647.0 * math.floor(t / 2147483647.0)
        out[i] = seed / 2147483647.0
    return out


def rice_rows(chip, first, last):
    """Rows of a picture that is Rice-compressed row by row: unpack the whole numbers, then make them brightness."""
    h, data, nx = chip.header, chip.data, chip.nx
    if not str(h.get("ZCMPTYPE")).startswith("RICE") or int(h.get("ZTILE1", nx)) != nx or int(h.get("ZTILE2", 1)) != 1:
        raise ValueError("only pictures that are Rice-compressed row by row can be read")
    columns, at = {}, 0
    for k in range(1, int(h["TFIELDS"]) + 1):
        count, far, letter = re.match(r"(\d*)([PQ]?)([A-Z])", str(h[f"TFORM{k}"])).groups()
        columns[h.get(f"TTYPE{k}")] = at, far
        at += {"P": 8, "Q": 16}.get(far) or int(count or 1) * WIDTH[letter]
    options = {h.get(f"ZNAME{k}"): h.get(f"ZVAL{k}") for k in range(1, 10)}
    block, size = int(options.get("BLOCKSIZE") or 32), int(options.get("BYTEPIX") or 4)
    width = int(h["NAXIS1"])
    heap = chip.start + int(h.get("THEAP") or width * int(h["NAXIS2"]))
    place, far = columns["COMPRESSED_DATA"]
    dithered = str(h.get("ZQUANTIZ")).startswith("SUBTRACTIVE_DITHER")
    table = dither_table() if dithered else None
    out = np.full((last - first, nx), np.nan)
    for y in range(first, last):
        row = chip.start + y * width
        length, begin = (int(v) for v in np.frombuffer(data, ">i4" if far == "P" else ">i8", 2, row + place))
        if length == 0:  # a row that is stored in another way; stays empty
            continue
        whole = rice_row(data[heap + begin : heap + begin + length], nx, block, size)
        if "ZSCALE" not in columns:
            out[y - first] = whole * float(h.get("BSCALE", 1)) + float(h.get("BZERO", 0))
            continue
        scale, zero = (np.frombuffer(data, ">f8", 1, row + columns[c][0])[0] for c in ("ZSCALE", "ZZERO"))
        value = whole.astype(float)
        if dithered:  # the same random share of a step that was added before rounding comes off again
            k = (y + int(h.get("ZDITHER0", 1)) - 1) % 10000
            share = np.empty(0)
            while len(share) < nx:
                share = np.r_[share, table[int(table[k] * 500) :]]
                k = (k + 1) % 10000
            value += 0.5 - share[:nx]
        value = value * scale + zero
        value[whole == int(h.get("ZBLANK", -2147483647))] = np.nan
        value[whole == -2147483646] = 0.0  # the standard's mark for an exact zero
        out[y - first] = value
    return out
