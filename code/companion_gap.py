"""Angle and gap between a star and a faint companion beside it, measured on a picture from an archive.

    python companion_gap.py picture.fits --star star.json --field gaia_field.csv --angle 281 --gap 11.6

What happens to each picture:

1. The star and the other Gaia stars in the field are carried to the date of the picture. The Gaia stars that stand
   clearly on it tell how far the sky map in its header is off: a shift, a turn and a stretch.
2. Bright, lonely stars of the same picture give the profile of a point of light (an elliptical Moffat profile).
3. The companion is fitted with that profile, on a tilted background and next to the neighbors that Gaia knows. This
   is done in up to three ways, because the companion sits in the halo of the star: with the halo left in place
   ("plane"), with the halo taken off ring by ring ("ring", for gaps below 45 arcseconds), and with the opposite side
   of the star taken off ("mirror", below 20 arcseconds).
4. Sixty fake companions of the same brightness, made from real stars of the picture, are planted at the same distance
   from the star (from 45 arcseconds on: near the companion) and measured in the same ways. The way with the smallest
   misses counts. The scatter of its misses is the error bar, and their middle is taken off the result.

The star itself is not measured, because it is often burnt out. Its place comes from Gaia.

What it prints for each picture: the date, angle and gap with their errors, how many Gaia stars hold the tie and the
error of the tie, the signal to noise, and the way that counts. Below that come the averages of all pictures that one
camera took within three days. Angles run from north through east in the J2000 frame, gaps are in arcseconds.

What it needs:

  pictures  FITS files from UKIRT (WFCAM), VISTA (VIRCAM), the Blanco telescope (DECam) or the Mayall telescope
            (Mosaic-3), plain or Rice-compressed. A cut-out of 5 to 6 arcminutes is enough. Out of a whole file the
            program takes the chip that holds the companion.
  --star    the star's numbers from Gaia DR4, with Gaia's own names, as a small JSON file:
            {"ra": 125.3, "dec": 21.4, "pmra": -100.1, "pmdec": 20.2, "parallax": 9.9, "ref_epoch": 2017.5}
            or as a table of many stars together with --name, or one by one (--ra, --dec and so on)
  --field   a CSV table of all Gaia stars within about 4 arcminutes, with the columns ra, dec, pmra, pmdec, parallax,
            phot_g_mean_mag and ruwe (and ref_epoch, if it isn't 2017.5)
  --angle and --gap   a first guess, right to about one arcsecond. Another guess moves the result by a fraction of its
            error, because the fakes land in other places.

With --fetch WSA (UKIRT, surveys UHS and UKIDSS) or --fetch VSA (VISTA, survey VHS) the program first downloads a
cut-out of every picture of the place from the archives in Edinburgh, one at a time. Pictures of DECam and Mosaic-3
are in the Astro Data Archive of NOIRLab; the program doesn't fetch those.

Needs numpy, scipy and sky_tools.py from this folder.
"""

import argparse
import csv
import html
import http.client
import json
import math
import os
import re
import time
import urllib.parse
import urllib.request
from collections import namedtuple
from types import SimpleNamespace

import numpy as np
from scipy.ndimage import map_coordinates
from scipy.optimize import least_squares

from sky_tools import STEADY, SkyMap, angle_and_gap, cell, chips, offset, place_beside, place_from_offset, place_on
from sky_tools import read_stars, star_on, year_of

# ---------------------------------------------------------------- settings
FAKES = 60  # fake companions in each picture
SEED = 11  # start of the random numbers that place them; the same seed gives the same result again
RING_TO, MIRROR_TO = 45, 20  # arcseconds; beyond these gaps the halo isn't taken off in that way
FINE = 4  # steps per pixel in the image from which the fakes are made
BOX = 170  # arcseconds to each side of the companion that are used out of a whole chip
CAMERAS = {
    "wfcam": "UKIRT (WFCAM)",
    "vircam": "VISTA (VIRCAM)",
    "decam": "Blanco (DECam)",
    "mosaic3": "Mayall (Mosaic-3)",
}

Seen = namedtuple("Seen", "number x y sn peak width")  # a Gaia star on the picture, first look
Dot = namedtuple("Dot", "x y flux error chi2")  # a fitted point of light


class CantMeasure(Exception):
    """The picture doesn't allow a measurement; the text says why."""


# ---------------------------------------------------------------- the picture and the Gaia stars on it
class Picture:
    """The pixels around the companion and their plain facts. Later steps add the profile and the place of the star."""

    def __init__(self, pixels, header, sky_map):
        self.pixels, self.map, self.scale = pixels, sky_map, sky_map.scale  # scale: arcseconds per pixel
        self.ny, self.nx = pixels.shape
        self.sky = np.nanmedian(pixels)
        self.noise = 1.4826 * np.nanmedian(abs(np.diff(pixels, axis=1))) / 1.414  # from pixels side by side
        self.top = np.nanpercentile(pixels, 99.99)
        self.gain = float(header.get("GAIN") or 4.5)  # electrons per count
        self.full = float(header.get("SATURATE") or 0) or (40000 if sky_map.kind == "ZPN" else 1e9)  # then burnt out

    def window(self, i, j, half):
        """The pixels within half of column i and row j that lie on the picture."""
        return np.s_[max(0, j - half) : min(self.ny, j + half + 1), max(0, i - half) : min(self.nx, i + half + 1)]


def patch(pixels, x, y, r):
    """Columns, rows and values of the pixels within r of a place, or None at the edge of the picture."""
    i, j = int(round(x)), int(round(y))
    if i - r < 0 or j - r < 0 or i + r + 1 > pixels.shape[1] or j + r + 1 > pixels.shape[0]:
        return None
    yy, xx = np.mgrid[j - r : j + r + 1, i - r : i + r + 1]
    return xx.astype(float), yy.astype(float), pixels[j - r : j + r + 1, i - r : i + r + 1]


def gaia_on(pic, field, year):
    """Gaia's stars on the picture at that date: pixel, magnitude, RUWE, and arcseconds to the next star."""
    ra, dec = place_on(year, *(field[k] for k in STEADY))
    x, y = pic.map.pixel(ra, dec)
    on = (x > -20) & (x < pic.nx + 20) & (y > -20) & (y < pic.ny + 20)
    x, y = x[on], y[on]
    alone = [np.partition(np.hypot(x - a, y - b), 1)[1] if len(x) > 1 else 99 for a, b in zip(x, y)]
    return SimpleNamespace(x=x, y=y, mag=field["mag"][on], ruwe=field["ruwe"][on], alone=np.array(alone) * pic.scale)


def centroid(pixels, x, y, width):
    """Middle of the light near x, y under a round window: x, y, signal to noise, peak and width, or None."""
    s, r, x0, y0 = width / 2.355, int(3.2 * width + 3), x, y
    for _ in range(25):
        near = patch(pixels, x, y, r)
        if near is None:
            return None
        xx, yy, light = near
        q = np.hypot(xx - x, yy - y)
        ring = (q > 2.2 * width) & (q < 3.2 * width) & np.isfinite(light)
        if ring.sum() < 20 or (~np.isfinite(light[q < 1.2 * width])).any():
            return None
        ground = np.median(light[ring])
        noise = 1.4826 * np.median(abs(light[ring] - ground))
        window = np.exp(-0.5 * (q / s) ** 2) * (q < 4 * s)
        f = (light - ground) * window
        total = np.nansum(f)
        if not total > 0 or not noise > 0:
            return None
        dx, dy = 2 * np.nansum(f * (xx - x)) / total, 2 * np.nansum(f * (yy - y)) / total
        x += np.clip(dx, -1, 1)
        y += np.clip(dy, -1, 1)
        if math.hypot(x - x0, y - y0) > 2.5 * width:
            return None
        if math.hypot(dx, dy) < 0.003:
            break
    sn = total / (noise * math.sqrt(np.nansum(window**2)))
    return x, y, sn, np.nanmax(light[q < width]), math.sqrt(max(np.nansum(f * q**2) / total, 0)) * 2.355


def seen_stars(pic, gaia, cx, cy):
    """Gaia stars that stand clearly on the picture, where the sky map in the header puts them or a common step away."""
    good = np.flatnonzero((gaia.mag > 13.5) & (gaia.mag < 20.6) & (gaia.ruwe < 1.5) & (gaia.alone > 3.0))
    good = good[np.argsort(np.hypot(gaia.x[good] - cx, gaia.y[good] - cy))][:400]  # the nearest 400
    good = good[np.argsort(gaia.mag[good])][:170]  # and of these the brightest 170
    seen = []
    for i in good:
        found = centroid(pic.pixels, gaia.x[i], gaia.y[i], 1.1 / pic.scale)
        if found and found[2] > 12:
            seen.append(Seen(i, *found))
    if len(seen) < 4:
        raise CantMeasure(f"only {len(seen)} Gaia stars seen")
    dx, dy = np.array([(s.x - gaia.x[s.number], s.y - gaia.y[s.number]) for s in seen]).T
    near = np.hypot(dx - np.median(dx), dy - np.median(dy)) < 0.6 / pic.scale
    seen = [s for s, ok in zip(seen, near) if ok]
    if len(seen) < 4:
        raise CantMeasure(f"only {len(seen)} Gaia stars agree with each other")
    return seen


# ---------------------------------------------------------------- the profile and the fit
def moffat(xx, yy, x, y, shape):
    """A point of light at x, y with a total of 1, averaged over 3 x 3 spots in each pixel. shape is a, b, c, beta:
    the light falls off as (1 + a dx^2 + 2 b dx dy + c dy^2) to the power -beta."""
    a, b, c, beta = shape
    light = 0
    for u in (-1 / 3, 0, 1 / 3):
        for v in (-1 / 3, 0, 1 / 3):
            dx, dy = xx - x + u, yy - y + v
            light = light + (1 + a * dx * dx + 2 * b * dx * dy + c * dy * dy) ** (-beta)
    return light / 9 * (beta - 1) * math.sqrt(max(a * c - b * b, 1e-12)) / math.pi


def find_profile(pic, gaia, seen):
    """Profile of a point of light on this picture: the median of up to 25 fits to bright, lonely stars. Sets
    pic.shape, its width pic.fwhm and the radius of all later fits pic.reach (both in pixels)."""
    shapes = []
    for s in sorted(seen, key=lambda s: -s.sn):
        if s.sn < 35 or s.peak > 0.55 * pic.full or gaia.alone[s.number] < 4.5:
            continue
        near = patch(pic.pixels, s.x, s.y, int(math.ceil(2.6 / pic.scale)) + 1)
        if near is None:
            continue
        xx, yy, light = near
        ground = np.median(np.r_[light[0], light[-1], light[:, 0], light[:, -1]])
        above = np.clip(light - ground, 0, None)
        error = np.sqrt(pic.noise**2 + above / pic.gain + (0.01 * above) ** 2)
        total = (light - ground).sum()
        a = (2 * math.sqrt(2 ** (1 / 3) - 1) / max(s.width * 0.8, 1.4)) ** 2

        def misfit(p):
            """Misses of a star made of light, place, ground and shape, in units of the error."""
            return ((p[0] * moffat(xx, yy, p[1], p[2], p[4:]) + p[3] - light) / error).ravel()

        try:
            fit = least_squares(
                misfit,
                [total, s.x, s.y, ground, a, 0, a, 3.0],
                x_scale=[abs(total) + 1, 0.3, 0.3, pic.noise, a / 3, a / 3, a / 3, 1],
                bounds=([0, -1e5, -1e5, -1e9, 1e-3, -20, 1e-3, 1.3], [np.inf, 1e5, 1e5, 1e9, 20, 20, 20, 12]),
                max_nfev=60,
            )
        except ValueError:
            continue
        if fit.x[4] * fit.x[6] > fit.x[5] ** 2:
            shapes.append(fit.x[4:])
        if len(shapes) == 25:
            break
    if len(shapes) < 3:
        raise CantMeasure(f"only {len(shapes)} stars are fit for the profile")
    shapes = np.array(shapes)
    width = np.array([2 * math.sqrt(2 ** (1 / beta) - 1) / (a * c - b * b) ** 0.25 for a, b, c, beta in shapes])
    spread = 1.4826 * np.median(abs(width - np.median(width)))
    keep = abs(width - np.median(width)) < 3.5 * max(spread, 0.03 * np.median(width))
    pic.shape = tuple(np.median(shapes[keep], 0))
    pic.fwhm = float(np.median(width[keep]))
    pic.reach = max(1.9 * pic.fwhm, 1.5 / pic.scale)


def fit_dot(pic, pixels, x, y, neighbors=(), leash=1.1):
    """Fit one point of light near x, y, with a tilted background and with neighbors at known places. None if there is
    nothing within the leash (arcseconds)."""
    near = patch(pixels, x, y, int(math.ceil(pic.reach)) + 1)
    if near is None:
        return None
    xx, yy, light = near
    use = (np.hypot(xx - x, yy - y) < pic.reach) & np.isfinite(light)
    if use.sum() < 10:
        return None
    xx, yy, light = xx[use], yy[use], light[use]
    error = np.sqrt(pic.noise**2 + np.clip(light - pic.sky, 0, None) / pic.gain)
    rest = [np.ones_like(xx), (xx - x) / pic.reach, (yy - y) / pic.reach]
    rest = np.stack(rest + [moffat(xx, yy, *n, pic.shape) for n in neighbors], 1)

    def best_light(place):
        """Brightness of everything for a given place, from a straight-line fit."""
        a = np.c_[moffat(xx, yy, *place, pic.shape), rest] / error[:, None]
        return a, np.linalg.lstsq(a, light / error, rcond=None)[0]

    def misfit(place):
        """Misses of the best fit at this place, in units of the error."""
        a, flux = best_light(place)
        return a @ flux - light / error

    best = None
    for u, v in ((0, 0), (0.4, 0), (-0.4, 0), (0, 0.4), (0, -0.4)):  # start at five places, arcseconds apart
        try:
            start = [x + u / pic.scale, y + v / pic.scale]
            fit = least_squares(misfit, start, x_scale=0.3, loss="soft_l1", max_nfev=40)
        except ValueError:
            continue
        if best is None or fit.cost < best.cost:
            best = fit
    if best is None or math.hypot(best.x[0] - x, best.x[1] - y) > leash / pic.scale:
        return None
    a, flux = best_light(best.x)
    e = math.sqrt(max(np.linalg.pinv(a.T @ a)[0, 0], 1e-12))
    return Dot(*best.x, flux[0], e, 2 * best.cost / max(len(light) - len(flux) - 2, 1))


# ---------------------------------------------------------------- the tie to Gaia
class Tie:
    """What to add to a pixel from the header's sky map so that it agrees with Gaia. error is the error of the tie at
    the companion, scatter that of a single star, first how far off the header was (all in arcseconds), and stars is
    the number of Gaia stars that count."""

    def __init__(self, cx, cy, unit, px, py, error, scatter, first, stars):
        self.cx, self.cy, self.unit, self.px, self.py = cx, cy, unit, px, py
        self.error, self.scatter, self.first, self.stars = error, scatter, first, stars

    def shift(self, x, y):
        """The step at pixel x, y."""
        terms = (1, (x - self.cx) / self.unit, (y - self.cy) / self.unit)
        return sum(p * t for p, t in zip(self.px, terms)), sum(p * t for p, t in zip(self.py, terms))


def tie_to_gaia(pic, gaia, seen, cx, cy):
    """Fit the seen Gaia stars like the companion and compare them with Gaia. From nine stars on, the correction may
    change evenly across the picture, with fewer it is a shift alone. Stars that disagree are thrown out in turns.
    Returns the tie and the stars that count, as pairs of a number and a fitted dot."""
    fitted = []
    for s in seen:
        dot = fit_dot(pic, pic.pixels, s.x, s.y, leash=0.5) if s.peak <= 0.55 * pic.full else None
        if dot and dot.flux / dot.error > 10:
            fitted.append((s.number, dot))
    if len(fitted) < 4:
        raise CantMeasure(f"only {len(fitted)} Gaia stars could be fitted")
    i = np.array([number for number, _ in fitted])
    x, y, sn = np.array([(d.x, d.y, d.flux / d.error) for _, d in fitted]).T
    dx, dy = x - gaia.x[i], y - gaia.y[i]
    unit = 120 / pic.scale
    error = np.hypot(0.6 * pic.fwhm / sn, 0.012 / pic.scale)
    good = np.hypot(dx - np.median(dx), dy - np.median(dy)) < 0.45 / pic.scale
    terms = 3 if good.sum() >= 9 else 1
    a = np.c_[np.ones(len(i)), (gaia.x[i] - cx) / unit, (gaia.y[i] - cy) / unit][:, :terms]
    for _ in range(10):
        b = a[good] / error[good, None]
        px, py = (np.linalg.lstsq(b, d[good] / error[good], rcond=None)[0] for d in (dx, dy))
        rx, ry = dx - a @ px, dy - a @ py
        scatter = max(1.4826 * np.median(np.r_[abs(rx[good]), abs(ry[good])]), 0.006 / pic.scale)
        limit = 3.5 * np.maximum(scatter, error)
        new = (abs(rx) < limit) & (abs(ry) < limit)
        if new.sum() < 4 or (new == good).all():
            break
        good = new
    if good.sum() < 4:
        raise CantMeasure("the Gaia stars don't agree on a tie")
    b = a[good] / error[good, None]
    chi2 = float((((rx**2 + ry**2) / error**2)[good]).sum() / 2 / max(good.sum() - terms, 1))
    e = math.sqrt(max(1, chi2) * np.linalg.inv(b.T @ b)[0, 0]) * pic.scale
    first = float(np.median(dx)) * pic.scale, float(np.median(dy)) * pic.scale
    tie = Tie(cx, cy, unit, px, py, e, scatter * pic.scale, first, int(good.sum()))
    return tie, [f for f, ok in zip(fitted, good) if ok]


# ---------------------------------------------------------------- the halo of the star
def off_by_rings(pic, pixels, x, y):
    """Take the halo off around x, y: its light is the median of each ring around the star, and the dot itself is left
    out of the median. The level of the outermost ring stays."""
    sx, sy = pic.star
    gap, half = math.hypot(x - sx, y - sy), int(pic.reach + 2 / pic.scale + 3)
    around = pic.window(int(sx), int(sy), int(gap + half + 4))
    light, distance = pixels[around], pic.from_star[around]
    clear = np.hypot(pic.xx[around] - x, pic.yy[around] - y) > max(2.6 / pic.scale, 2.1 * pic.fwhm)
    clear &= np.isfinite(light)
    radii, level = np.arange(max(1, int(gap - half - 1)), int(gap + half + 3)), []
    for r in radii:
        ring = light[clear & (abs(distance - r) < 0.75)]
        level.append(np.median(ring) if len(ring) > 6 else np.nan)
    level = np.array(level)
    ok = np.isfinite(level)
    if ok.sum() < 4:
        return None
    here = pic.window(int(round(x)), int(round(y)), half)
    out = pixels.copy()
    out[here] -= np.interp(pic.from_star[here], radii[ok], level[ok]) - level[ok][-1]
    return out


def off_by_mirror(pic, pixels, x, y):
    """Take the halo off around x, y with the light at the same distance on the opposite side of the star."""
    sx, sy = pic.star
    here = pic.window(int(round(x)), int(round(y)), int(pic.reach + 4))
    other = map_coordinates(pixels, [2 * sy - pic.yy[here], 2 * sx - pic.xx[here]], order=1, cval=np.nan)
    out = pixels.copy()
    out[here] = pixels[here] - other + pic.sky
    return out


def measure_dot(pic, gaia, pixels, x, y, way):
    """Fit the dot near x, y in one of the three ways. Gaia's stars close by are fitted along, and so is the star
    itself if its halo stays in place and it isn't burnt out."""
    d = np.hypot(gaia.x - x, gaia.y - y)
    near = (d < pic.reach + 2.2 / pic.scale) & (d > 0.9 / pic.scale) & ~gaia.is_star
    neighbors = list(zip(gaia.x[near], gaia.y[near]))
    if way == "plane":
        if not pic.burnt_out and math.hypot(x - pic.star[0], y - pic.star[1]) < pic.reach + 3.5 / pic.scale:
            neighbors.append(pic.star)
        return fit_dot(pic, pixels, x, y, neighbors)
    clean = off_by_rings(pic, pixels, x, y) if way == "ring" else off_by_mirror(pic, pixels, x, y)
    return None if clean is None else fit_dot(pic, clean, x, y, neighbors)


# ---------------------------------------------------------------- the fake companions
def real_image(pic, gaia, tied):
    """Median image of the bright, lonely stars in the tie, finer than the pixels and with a total light of 1. The
    fakes are made from it, so they carry every oddity of the real light that the smooth profile doesn't have."""
    r = int(math.ceil(3.2 / pic.scale)) + 1
    steps = np.arange(-r * FINE, r * FINE + 1) / FINE
    yy, xx = np.meshgrid(steps, steps, indexing="ij")
    rim = np.hypot(xx, yy) > r * 0.85
    images = []
    for number, d in tied:
        inside = r + 3 < d.x < pic.nx - r - 3 and r + 3 < d.y < pic.ny - r - 3
        if d.flux / d.error <= 40 or gaia.alone[number] < 4.5 or not inside:
            continue
        left, low = max(0, int(d.x) - r - 25), max(0, int(d.y) - r - 25)  # 25 pixels more keep the spline exact
        piece = pic.pixels[low : int(d.y) + r + 26, left : int(d.x) + r + 26]
        image = map_coordinates(piece, [d.y - low + yy, d.x - left + xx], order=3, mode="nearest")
        if np.isfinite(image).all():
            images.append((image - np.median(image[rim])) / d.flux)
    if len(images) < 3:
        raise CantMeasure(f"only {len(images)} stars are fit to make fakes from")
    return np.median(images, 0), r


def fake_places(pic, gaia, dot, gap, r, rng):
    """Random places for the fakes, as far from the star as the companion, but away from it and from Gaia's stars. For
    gaps of 45 arcseconds and more, where the halo is gone: empty spots 5 to 45 arcseconds from the companion."""
    sx, sy = pic.star
    own = math.hypot(dot.x - sx, dot.y - sy)
    bright = pic.pixels - pic.sky > 6 * pic.noise
    others, count = ~gaia.is_star, 0
    for _ in range(900):
        turn = rng.uniform(0, 2 * math.pi)
        if gap < RING_TO:
            q = own * rng.uniform(0.93, 1.07)
            x, y = sx + q * math.cos(turn), sy + q * math.sin(turn)
        else:
            q = rng.uniform(5, 45) / pic.scale
            x, y = dot.x + q * math.cos(turn), dot.y + q * math.sin(turn)
        if math.hypot(x - dot.x, y - dot.y) < max(3.0 / pic.scale, 2.2 * pic.fwhm):
            continue
        if not (r + 4 < x < pic.nx - r - 4 and r + 4 < y < pic.ny - r - 4):
            continue
        if others.any() and np.hypot(gaia.x[others] - x, gaia.y[others] - y).min() < 2.6 / pic.scale:
            continue
        if gap >= RING_TO and bright[int(y) - 2 : int(y) + 3, int(x) - 2 : int(x) + 3].any():
            continue
        yield x, y
        count += 1
        if count == FAKES:
            return


def plant_and_measure(pic, gaia, image, r, dot, flux, gap, ways, rng):
    """Plant the fakes one at a time and measure each one. For every way a list of: miss away from the star, miss
    sideways (arcseconds), share of the light that came back. nan stands for a fake that was lost."""
    found = {way: [] for way in ways}
    for x, y in fake_places(pic, gaia, dot, gap, r, rng):
        here = pic.window(int(round(x)), int(round(y)), r)
        pixels = pic.pixels.copy()
        places = [(pic.yy[here] - y + r) * FINE, (pic.xx[here] - x + r) * FINE]
        pixels[here] += flux * map_coordinates(image, places, order=1, cval=0.0)
        turn = math.atan2(y - pic.star[1], x - pic.star[0])
        c, s = math.cos(turn) * pic.scale, math.sin(turn) * pic.scale
        for way in ways:
            d = measure_dot(pic, gaia, pixels, x, y, way)
            u, v, share = (d.x - x, d.y - y, d.flux / flux) if d else (np.nan, np.nan, np.nan)
            found[way].append((u * c + v * s, v * c - u * s, share))
    return found


def judge(found):
    """Sum up the fakes of one way: how many were planted and lost, the middle of their misses, and the scatter."""
    found = np.array(found).reshape(-1, 3)
    back = found[np.isfinite(found[:, 0])]
    if len(back) < 8:
        return None
    middle = np.median(back, 0)
    scatter = 1.4826 * np.median(abs(back - middle), 0)
    scatter[:2] = np.maximum(scatter[:2], np.percentile(abs(back[:, :2] - middle[:2]), 68, axis=0))
    out = dict(planted=len(found), lost=len(found) - len(back), miss_out=middle[0], miss_side=middle[1])
    out.update(scatter_out=scatter[0], scatter_side=scatter[1], light=middle[2], scatter_light=scatter[2])
    return {k: v if isinstance(v, int) else float(v) for k, v in out.items()}


def badness(fakes):
    """One number for a way: all misses together, and worse if fakes were lost."""
    miss = math.sqrt(sum(fakes[k] ** 2 for k in ("scatter_out", "scatter_side", "miss_out", "miss_side")))
    return miss * (1 + 2 * fakes["lost"] / fakes["planted"])


# ---------------------------------------------------------------- one picture
def measure(pixels, header, sky_map, star, field, year, angle, gap, rng):
    """The whole measurement on the pixels around the companion. star is a row of read_stars(), field the table of
    read_field(), angle and gap the first guess. Returns a dictionary, or raises CantMeasure."""
    pic = Picture(pixels, header, sky_map)
    place = tuple(map(float, star_on(year, star)))
    guess = place_beside(place, angle, gap)
    cx, cy = map(float, sky_map.pixel(*guess))
    rim = 6 / pic.scale
    if not (rim < cx < pic.nx - rim and rim < cy < pic.ny - rim):
        raise CantMeasure(f"the companion is off the picture or at its edge ({cx:.0f} {cy:.0f} of {pic.nx} {pic.ny})")
    gaia = gaia_on(pic, field, year)
    seen = seen_stars(pic, gaia, cx, cy)
    find_profile(pic, gaia, seen)
    tie, tied = tie_to_gaia(pic, gaia, seen, cx, cy)
    image, r = real_image(pic, gaia, tied)

    # the star and all Gaia stars, now where they really stand on the picture
    dx, dy = tie.shift(gaia.x, gaia.y)
    gaia.x, gaia.y = gaia.x + dx, gaia.y + dy
    sx, sy = map(float, sky_map.pixel(*place))
    dx, dy = tie.shift(sx, sy)
    pic.star = sx, sy = sx + dx, sy + dy
    pic.yy, pic.xx = np.mgrid[0 : pic.ny, 0 : pic.nx]
    pic.from_star = np.hypot(pic.xx - sx, pic.yy - sy)
    gaia.is_star = np.hypot(gaia.x - sx, gaia.y - sy) < 0.35 / pic.scale
    near = patch(pixels, sx, sy, 2)
    peak = np.nanmax(near[2]) if near else 0
    pic.burnt_out = bool(peak > 0.55 * pic.full or (peak > 0.9 * pic.top and pic.top > 0.5 * pic.full))

    # the companion, in up to three ways
    ways = ["plane"] + ["ring"] * (gap < RING_TO) + ["mirror"] * (gap < MIRROR_TO)
    dx, dy = tie.shift(cx, cy)
    dots = {way: measure_dot(pic, gaia, pixels, cx + dx, cy + dy, way) for way in ways}
    dots = {way: d for way, d in dots.items() if d}
    if not dots:
        raise CantMeasure("there is no dot within about an arcsecond of the first guess")
    flux = float(np.median([d.flux for d in dots.values()]))
    if flux <= 0:
        raise CantMeasure("there is no light at the place")

    # the fakes choose the way, give the error bar and the shift that is taken off
    best_fit = min(dots.values(), key=lambda d: d.chi2)
    found = plant_and_measure(pic, gaia, image, r, best_fit, flux, gap, list(dots), rng)
    fakes = {way: judge(f) for way, f in found.items()}
    fakes = {way: f for way, f in fakes.items() if f}
    if not fakes:
        raise CantMeasure("the fakes were lost")
    best = min(fakes, key=lambda way: badness(fakes[way]))
    results = {}
    for way, d in dots.items():
        x, y, f = d.x, d.y, fakes.get(way)
        if f and f["planted"] >= 20:
            turn = math.atan2(y - sy, x - sx)
            x -= (f["miss_out"] * math.cos(turn) - f["miss_side"] * math.sin(turn)) / pic.scale
            y -= (f["miss_out"] * math.sin(turn) + f["miss_side"] * math.cos(turn)) / pic.scale
        dx, dy = tie.shift(x, y)
        there = sky_map.sky(x - dx, y - dy, guess)
        (a, g), (east, north) = angle_and_gap(place, there), offset(*there, *place)
        results[way] = dict(angle=a, gap=g, east=float(east), north=float(north), chi2=float(d.chi2))
    f = fakes[best]
    return dict(
        date=float(year),
        **{k: results[best][k] for k in ("angle", "gap", "east", "north")},
        error_gap=math.hypot(f["scatter_out"], tie.error),  # arcseconds along the line from the star
        error_side=math.hypot(f["scatter_side"], tie.error),  # arcseconds at right angles to it
        tie_stars=tie.stars,
        tie_error=tie.error,
        signal_to_noise=1 / max(f["scatter_light"], 1e-3),
        way=best,
        lost=f["lost"] / f["planted"],
        star_burnt_out=pic.burnt_out,
        seeing=pic.fwhm * pic.scale,
        pixel=pic.scale,
        one_star_scatter=tie.scatter,
        header_off=tie.first,
        all_ways=results,
        fakes=fakes,
    )


def measure_file(path, star, field, angle, gap, year=None, seed=SEED):
    """Measure one FITS file: find the chip with the companion, cut out the part around it, and take the date from the
    header. The result also names the file, the camera and the filter."""
    for chip in chips(path):
        sky_map = SkyMap(chip.header)
        info = {**chip.header, **chip.top}
        when = year
        if when is None:
            if not info.get("MJD-OBS"):
                raise CantMeasure("the header has no date (MJD-OBS); give the year with --date")
            # the middle of the exposure; the stacks of UKIRT and VISTA take about a minute
            seconds = 30 if sky_map.kind == "ZPN" else float(info.get("EXPTIME") or 0) / 2
            when = year_of(float(info["MJD-OBS"]) + seconds / 86400)
        x, y = map(float, sky_map.pixel(*place_beside(star_on(when, star), angle, gap)))
        if not (0 < x < chip.nx and 0 < y < chip.ny):
            continue
        left, right, low, high = 0, chip.nx, 0, chip.ny
        if max(chip.nx, chip.ny) * sky_map.scale > 400:
            half = int(BOX / sky_map.scale)
            left, right = max(0, int(x) - half), min(chip.nx, int(x) + half)
            low, high = max(0, int(y) - half), min(chip.ny, int(y) + half)
        pixels = chip.rows(low, high)[:, left:right]
        header = dict(chip.header)
        header["CRPIX1"] = float(header["CRPIX1"]) - left
        header["CRPIX2"] = float(header["CRPIX2"]) - low
        if sky_map.kind == "TPV" and not chip.packed:
            pixels[pixels == 0] = np.nan  # in NOIRLab's cut-outs an exact zero marks a pixel without a measurement
        out = measure(pixels, header, SkyMap(header), star, field, when, angle, gap, np.random.default_rng(seed))
        camera = str(info.get("INSTRUME", ""))
        plain = re.sub(r"[\W_]", "", camera.lower())
        name = next((v for k, v in CAMERAS.items() if k in plain), camera or "unknown camera")
        band = str(info.get("FILTER") or info.get("ESO INS FILT1 NAME") or "").split(" ")[0]
        return dict(picture=os.path.basename(path), telescope=name, band=band, **out)
    raise CantMeasure("the companion is on none of its pictures")


def join_dates(results, star):
    """Average the pictures that one camera took within three days. Left out are pictures with a signal to noise below
    5, with more than 15% lost fakes, or with errors above 0.19 arcsec. The error of a date is the average of both
    directions; 0.012 arcsec and the factor 1.15 stand for the scatter between repeated pictures, and it is never
    below 0.02 arcsec."""
    groups = []
    for r in sorted(results, key=lambda r: r["date"]):
        errors = max(r["error_gap"], 0.008), max(r["error_side"], 0.008)
        if r["signal_to_noise"] < 5 or r["lost"] > 0.15 or math.hypot(*errors) > 1.45 * 0.13:
            continue
        r = dict(r, weight=1 / (errors[0] ** 2 + errors[1] ** 2 + 2 * 0.012**2))
        for g in groups:
            if g[0]["telescope"] == r["telescope"] and abs(g[0]["date"] - r["date"]) * 365.25 < 3:
                g.append(r)
                break
        else:
            groups.append([r])
    dates = []
    for g in groups:
        w = np.array([r["weight"] for r in g])
        east, north, year = (float(np.average([r[k] for r in g], weights=w)) for k in ("east", "north", "date"))
        place = star_on(year, star)
        angle, gap = angle_and_gap(place, place_from_offset(east, north, *place))
        error, chi2 = 1.15 / math.sqrt(2 * w.sum()), 1
        if len(g) > 1:
            miss = sum(v * ((r["east"] - east) ** 2 + (r["north"] - north) ** 2) for v, r in zip(w, g))
            chi2 = miss / (2 * len(g) - 2)
        error = max(error * math.sqrt(max(chi2, 1)), 0.02)
        bands = "+".join(sorted({r["band"] for r in g if r["band"]}, key=lambda b: "izZYJHK".find(b[0])))
        dates.append(
            dict(
                date=year, angle=angle, gap=gap, error=error, pictures=len(g), bands=bands, telescope=g[0]["telescope"]
            )
        )
    return dates


# ---------------------------------------------------------------- pictures from the archives in Edinburgh
ARCHIVES = {  # web form for searches, and for each survey: database, table of detections, number of the program
    "WSA": (
        "http://wsa.roe.ac.uk:8080/wsa/WSASQL",
        [
            ("UHSDR3", "uhsDetection", 107),
            ("UKIDSSDR11PLUS", "lasDetection", 101),
            ("UKIDSSDR11PLUS", "gpsDetection", 103),
            ("UKIDSSDR11PLUS", "gcsDetection", 102),
        ],
    ),
    "VSA": ("http://vsa.roe.ac.uk:8080/vdfs/WSASQL", [("VHSDR7", "vhsDetection", 110)]),
}
FILTERS = {1: "Z", 2: "Y", 3: "J", 4: "H", 5: "K"}


def get(url, data=None, kind=None):
    """What a server answers, as bytes. A request that fails is tried twice more, after a pause."""
    head = {"User-Agent": "research-script", **({"Content-Type": kind} if kind else {})}
    for wait in (5, 15, None):
        try:
            return urllib.request.urlopen(urllib.request.Request(url, data, head), timeout=120).read()
        except (OSError, http.client.HTTPException):
            if wait is None:
                raise
            time.sleep(wait)


def ask_archive(archive, database, program, question):
    """Send one search (SQL) to the public form of an archive. Returns the rows of the answer as dictionaries."""
    form = dict(archive=archive, disp="", formaction="freeform", programmeID=program, sqlstmt=question)
    form.update(database=database, emailAddress="", format="HTML", compress="NONE", rows=900, timeout=1800)
    mark = "xxBOUNDxx"
    line = '--{}\r\nContent-Disposition: form-data; name="{}"\r\n\r\n{}\r\n'
    body = "".join(line.format(mark, k, v) for k, v in form.items()) + f"--{mark}--\r\n"
    page = get(ARCHIVES[archive][0], body.encode(), "multipart/form-data; boundary=" + mark).decode("latin1")
    entry = r"<t[dh][^>]*>(.*?)(?=<t[dh]|</t[dhr]|</tr|<tr)"
    rows = re.findall(r"<tr[^>]*>(.*?)(?=<tr|</table)", page, re.S | re.I)
    rows = [[html.unescape(re.sub("<[^>]+>", "", c)).strip() for c in re.findall(entry, r, re.S | re.I)] for r in rows]
    names = next((r for r in rows if "mjd" in r), None)
    if names is None:
        text = re.sub(r"\s+", " ", re.sub("<[^>]+>", " ", page))
        if re.search("returned 0|no data|no rows", text, re.I):
            return []
        raise OSError("the archive gave no table: " + text[-300:])
    return [dict(zip(names, r)) for r in rows if len(r) == len(names) and r != names]


def list_pictures(archive, ra, dec):
    """Survey pictures around a place. The archive is asked for the sums over all sources within 3 arcminutes, which
    give the straight-line map from arcseconds east and north of the place to the pixels of each picture."""
    wide, slim = 0.05 / math.cos(math.radians(dec)), 0.05
    u = f"((d.ra-{ra:.6f})*{math.cos(math.radians(dec)) * 3600:.5f})"
    v = f"((d.dec-({dec:.6f}))*3600.0)"
    sums = dict(su=u, sv=v, suu=f"{u}*{u}", suv=f"{u}*{v}", svv=f"{v}*{v}", sx="d.x", sy="d.y")
    sums.update(sux=f"{u}*d.x", svx=f"{v}*d.x", suy=f"{u}*d.y", svy=f"{v}*d.y")
    found = []
    for database, table, program in ARCHIVES[archive][1]:
        rows = ask_archive(
            archive,
            database,
            program,
            "SELECT d.multiframeID,d.extNum,d.filterID,MIN(m.mjdObs) AS mjd,MIN(m.frameType) AS kind,"
            "MIN(m.fileName) AS fname,COUNT(*) AS n," + ",".join(f"SUM({s}) AS {k}" for k, s in sums.items()) + " "
            f"FROM {table} AS d, Multiframe AS m WHERE d.multiframeID=m.multiframeID AND d.aperMag3>0 "
            f"AND d.ra BETWEEN {ra - wide:.6f} AND {ra + wide:.6f} "
            f"AND d.dec BETWEEN {dec - slim:.6f} AND {dec + slim:.6f} GROUP BY d.multiframeID,d.extNum,d.filterID",
        )
        for row in rows:
            s = {k: float(row[k]) for k in ("n", *sums)}
            if row["kind"] not in ("stack", "leavstack") or s["n"] < 4:  # no mosaics, no sums of several nights
                continue
            a = [[s["suu"], s["suv"], s["su"]], [s["suv"], s["svv"], s["sv"]], [s["su"], s["sv"], s["n"]]]
            grid = np.linalg.solve(a, [[s["sux"], s["suy"]], [s["svx"], s["svy"]], [s["sx"], s["sy"]]])
            found.append(
                dict(
                    archive=archive,
                    number=int(row["multiframeID"]),
                    chip=int(row["extNum"]),
                    band=FILTERS.get(int(row["filterID"]), "J"),
                    mjd=float(row["mjd"]),
                    file=row["fname"],
                    pixel=tuple(map(float, grid[2])),
                    scale=1 / math.sqrt(abs(np.linalg.det(grid[:2]))),
                )
            )
    return sorted(found, key=lambda p: p["mjd"])


def fetch_cutout(p, ra, dec, folder):
    """Download the part of one picture around a place and keep it in the folder. Returns its path, or None if the place
    lies off the chip. A file that is already there is not fetched again."""
    path = os.path.join(folder, f"{p['archive']}_{p['number']}_{p['chip']}.fits.gz")
    if os.path.exists(path):
        return path
    (x, y), scale = p["pixel"], p["scale"]
    half, rim = BOX / scale, 8 / scale
    for size in (2048, 2030) if scale > 0.3 else (4096, 4070):  # some chips are a little smaller than the detector
        if not (rim < x < size - rim and rim < y < size - rim):
            return None
        ask = dict(file=p["file"], mfid=p["number"], extNo=p["chip"] - 1)
        ask.update(lx=max(1, int(x - half)), hx=min(size, int(x + half)))
        ask.update(ly=max(1, int(y - half)), hy=min(size, int(y + half)), rf=0, flip=0)
        ask.update(uniq=f"{int(time.time() * 10) % 10000}_11_19_{p['number']}_{p['chip']}", xpos=250, ypos=250)
        ask.update(band=p["band"], ra=ra, dec=dec)
        host = p["archive"].lower() + ".roe.ac.uk"
        body = get(f"http://{host}/cgi-bin/getFImage.cgi?" + urllib.parse.urlencode(ask, safe=":/"))
        if body[:2] != b"\x1f\x8b" and body[:6] != b"SIMPLE":
            raise OSError("the archive sent no picture: " + repr(body[:80]))
        if len(body) >= 30000:
            os.makedirs(folder, exist_ok=True)
            with open(path, "wb") as fh:
                fh.write(body)
            return path
    return None


def fetch_all(archive, star, angle, gap, folder):
    """List the survey pictures of the companion and download them one after the other. Returns the paths."""
    place = place_beside(star_on(star.get("ref_epoch", 2017.5), star), angle, gap)
    try:
        pictures = list_pictures(archive, *place)
    except (OSError, http.client.HTTPException) as error:
        raise SystemExit(f"{archive} sent no list of pictures: {error}")
    paths = []
    for p in pictures:
        try:
            path = fetch_cutout(p, *place, folder)
        except (OSError, http.client.HTTPException) as error:
            print(f"{p['archive']} picture {p['number']}: {error}")
            continue
        if path:
            paths.append(path)
        time.sleep(1)
    print(f"{len(paths)} pictures from {archive}")
    return paths


# ---------------------------------------------------------------- the command line
def read_field(path):
    """Table of Gaia stars around the star, as arrays. Gaps in motion and parallax count as 0."""
    with open(path, encoding="utf-8-sig", newline="") as fh:
        rows = list(csv.DictReader(fh))
    missing = [k for k in ("ra", "dec", "pmra", "pmdec", "phot_g_mean_mag", "ruwe") if not rows or k not in rows[0]]
    if missing:
        raise SystemExit(f"{path} has no column {', '.join(missing)}")

    def column(name, empty=np.nan):
        """One column as an array, with something else for the gaps."""
        out = np.array([cell(r.get(name)) for r in rows])
        return np.where(np.isfinite(out), out, empty)

    field = {k: column(k) for k in ("ra", "dec")}
    field.update({k: column(k, 0.0) for k in ("pmra", "pmdec")}, parallax=np.clip(column("parallax", 0.0), 0, None))
    field.update(ref_epoch=column("ref_epoch", 2017.5), mag=column("phot_g_mean_mag"), ruwe=column("ruwe", 9.0))
    good = np.isfinite(field["ra"]) & np.isfinite(field["dec"]) & np.isfinite(field["mag"])
    return {k: v[good] for k, v in field.items()}


def the_star(a):
    """The star's numbers, from --star or from the command line."""
    if not a.star:
        if None in (a.ra, a.dec, a.pmra, a.pmdec):
            raise SystemExit("give the star with --star, or with --ra, --dec, --pmra, --pmdec and --parallax")
        return dict(ra=a.ra, dec=a.dec, pmra=a.pmra, pmdec=a.pmdec, parallax=a.parallax, ref_epoch=a.epoch)
    stars = read_stars(a.star)
    if a.name is None and len(stars) == 1:
        return next(iter(stars.values()))
    if a.name not in stars:
        raise SystemExit(f"{a.star} holds {len(stars)} stars; name one of them with --name")
    return stars[a.name]


def main():
    """Read the command line, get and measure the pictures, print the results."""
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("pictures", nargs="*", help="FITS files")
    p.add_argument("--field", required=True, help="CSV table of the Gaia stars around the star")
    p.add_argument("--angle", type=float, required=True, help="first guess of the angle (degrees, north through east)")
    p.add_argument("--gap", type=float, required=True, help="first guess of the gap (arcseconds)")
    p.add_argument("--star", help="JSON file or table with the star's numbers")
    p.add_argument("--name", help="which star of that table")
    p.add_argument("--ra", type=float, help="degrees")
    p.add_argument("--dec", type=float, help="degrees")
    p.add_argument("--pmra", type=float, help="motion to the east, milliarcseconds a year")
    p.add_argument("--pmdec", type=float, help="motion to the north, milliarcseconds a year")
    p.add_argument("--parallax", type=float, default=0.0, help="milliarcseconds")
    p.add_argument("--epoch", type=float, default=2017.5, help="date of these numbers (2017.5 for Gaia DR4)")
    p.add_argument("--fetch", choices=sorted(ARCHIVES), help="first get the survey pictures from this archive")
    p.add_argument("--folder", default="pictures", help="where --fetch keeps them")
    p.add_argument("--date", type=float, help="middle of the exposure as a year, if the header doesn't tell")
    p.add_argument("--seed", type=int, default=SEED, help="start of the random numbers for the fakes")
    p.add_argument("--save", help="JSON file for everything that was measured")
    a = p.parse_args()
    star, field = the_star(a), read_field(a.field)
    paths = a.pictures + (fetch_all(a.fetch, star, a.angle, a.gap, a.folder) if a.fetch else [])
    if not paths:
        raise SystemExit("no pictures")
    results = []
    print("date      angle   error     gap   error   tie: stars  error  signal/noise  way     picture")
    for path in paths:
        try:
            r = measure_file(path, star, field, a.angle, a.gap, a.date, a.seed)
        except (CantMeasure, OSError, ValueError, KeyError) as error:
            print(f"{os.path.basename(path)}: not measured, {error}")
            continue
        results.append(r)
        turn = math.degrees(r["error_side"] / r["gap"])
        print(
            f"{r['date']:.3f} {r['angle']:7.2f} {turn:7.2f} {r['gap']:7.3f} {r['error_gap']:7.3f} {r['tie_stars']:10d}"
            f" {r['tie_error']:7.3f} {r['signal_to_noise']:13.0f}  {r['way']:7s} {r['picture']}"
        )
    dates = join_dates(results, star)
    if dates:
        print("\naveraged over pictures that one camera took within 3 days:")
        print("date     angle     gap  error  pictures")
    for d in dates:
        print(
            f"{d['date']:.2f} {d['angle']:7.2f} {d['gap']:7.2f} {d['error']:6.2f} {d['pictures']:9d}"
            f"  {d['bands']}, {d['telescope']}"
        )
    if a.save:
        with open(a.save, "w", encoding="utf-8") as fh:
            json.dump(dict(pictures=results, dates=dates), fh, indent=1)


if __name__ == "__main__":
    main()
