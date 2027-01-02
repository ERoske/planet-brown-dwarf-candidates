"""Does a faint companion move with its star, or does it stand still on the sky?

    python companion_ride.py companion_measurements.txt star_motions.csv

For each pair the program lays all measured angles and gaps side by side and tries two ideas:

  rides   The companion moves with the star. Then its place beside the star stays the same over the years.
  stands  The companion is something far away behind the star. Then the star moves past it, and the place beside the
          star changes by exactly the path of the star: its motion, its parallax and, where Gaia has one, its orbit.

For each idea it adds up how far every measurement is off, in units of its error, squared (chi-square). If the idea is
right, this sum is about as large as the degrees of freedom: two numbers for each date, less the two of the mean place.
The chance says how often a right idea would give a sum at least that large.

What it needs:

  the table of measurements   a text table in the style of the astronomical journals. Its header says which bytes of a
                              line hold which column, and the program reads the columns that way. It uses Name, Epoch,
                              PA (angle), Sep (gap) and e_Sep (error of the gap).
  the motions of the stars    a CSV table, or a JSON file with a list. The columns have the names of the Gaia archive:
                              name (as in the first table), ra, dec, pmra, pmdec, parallax and ref_epoch. A star with an
                              orbit has seven more, see read_stars() in sky_tools.py.

Some stars are close pairs themselves, and the star that we measure from swings around the center of its pair. Where the
second table has a 1 in the column from_center, this swing is taken out of "rides". Those pairs carry a * in the output.

The errors are the printed ones. The rounding of the printed angles and gaps is added to them.
Needs numpy, scipy and sky_tools.py from this folder.
"""

import argparse
import re

import numpy as np
from scipy.stats import chi2

from sky_tools import center_shift, offset, read_stars, star_on

ROUNDED = 0.289  # typical miss of a rounded number, in units of its last digit (one over the square root of 12)


def read_table(path):
    """Rows of a machine-readable table as dictionaries of text, cut out by the byte numbers in its own header."""
    with open(path, encoding="utf-8") as fh:
        lines = fh.read().splitlines()
    bars = [i for i, line in enumerate(lines) if re.fullmatch(r"[-=]{20,}", line.strip())]
    if len(bars) < 4 or "Byte-by-byte" not in lines[bars[0] + 1]:
        raise SystemExit(f"{path} has no byte-by-byte header")
    columns = {}
    for line in lines[bars[2] + 1 : bars[3]]:
        found = re.match(r"\s*(?:(\d+)\s*-)?\s*(\d+)\s+[AIFE][\d.]+\s+\S+\s+(\S+)", line)
        if found:  # all other lines go on with the explanation of the column above
            first, last, label = found.groups()
            columns[label] = slice(int(first or last) - 1, int(last))
    missing = [k for k in ("Name", "Epoch", "PA", "Sep", "e_Sep") if k not in columns]
    if missing:
        raise SystemExit(f"{path} has no column {', '.join(missing)}")
    return [{k: line[cut].strip() for k, cut in columns.items()} for line in lines[bars[-1] + 1 :] if line.strip()]


def last_digit(text):
    """Size of one step in the last digit of a printed number: 0.1 for 304.9."""
    return 10.0 ** -len(text.partition(".")[2])


def ride(rows, star):
    """Chi-square of both ideas for the measurements of one pair. star is a row of read_stars()."""
    year, gap, error = (np.array([float(r[k]) for r in rows]) for k in ("Epoch", "Sep", "e_Sep"))
    angle = np.radians([float(r["PA"]) for r in rows])
    rounded = np.radians([last_digit(r["PA"]) * ROUNDED for r in rows])
    # the error in each direction: 0.005 stands for the rounding of the gap, and the rounding of the angle, which only
    # counts sideways, is shared between the two directions
    error = np.hypot(np.hypot(error, 0.005), gap * rounded / 1.4)
    weight = 1 / error**2
    east, north = gap * np.sin(angle), gap * np.cos(angle)

    def spread(values):
        """Sum of the squared misses from the weighted mean."""
        return float((weight * (values - np.average(values, weights=weight)) ** 2).sum())

    # the path of the star since the first date, in arcseconds
    places = [star_on(y, star) for y in year]
    path = np.array([offset(*p, *places[int(np.argmin(year))]) for p in places], float)
    # the swing of the star around the center of its own pair
    swing = np.zeros((len(rows), 2))
    if star.get("from_center"):
        swing = np.array([center_shift(y, star) for y in year]) / 1000
    freedom = 2 * len(rows) - 2
    rides = spread(east + swing[:, 0]) + spread(north + swing[:, 1])
    stands = spread(east + path[:, 0]) + spread(north + path[:, 1])
    return dict(
        dates=len(rows),
        first=float(year.min()),
        last=float(year.max()),
        rides=rides,
        stands=stands,
        freedom=freedom,
        chance_rides=float(chi2.sf(rides, freedom)),
        chance_stands=float(chi2.sf(stands, freedom)),
        from_center=bool(star.get("from_center")),
    )


def chance(p):
    """A chance in few characters. Below 1e-300 the computer can't tell it from zero."""
    return f"{p:.2f}" if p >= 0.01 else f"{p:.0e}" if p > 0 else "<1e-300"


def main():
    """Read both tables and print one line for each pair."""
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("table", help="table of measurements with a byte-by-byte header")
    p.add_argument("stars", help="CSV or JSON table with the motions of the stars")
    p.add_argument("--name", help="only this star")
    a = p.parse_args()
    stars, pairs = read_stars(a.stars), {}
    for row in read_table(a.table):
        if a.name in (None, row["Name"]):
            pairs.setdefault(row["Name"], []).append(row)
    done = {}
    print(f"{'':49s} {'moves with the star':>21s} {'stands still on the sky':>24s}  degrees of")
    print(f"{'star':28s} dates  {'years':13s} {'chi-square':>12s}   chance {'chi-square':>12s}      chance     freedom")
    for name, rows in pairs.items():
        if name not in stars or len(rows) < 2:
            print(f"{name:28s} left out: " + ("only one date" if name in stars else "its motion is not in the table"))
            continue
        r = done[name] = ride(rows, stars[name])
        print(
            f"{name + ' *' * r['from_center']:28s} {r['dates']:5d}  {r['first']:.1f}-{r['last']:.1f} {r['rides']:12.1f}"
            f" {chance(r['chance_rides']):>8s} {r['stands']:12.1f} {chance(r['chance_stands']):>11s} {r['freedom']:11d}"
        )
    if not done:
        raise SystemExit("nothing to compare")
    if any(r["from_center"] for r in done.values()):
        print("* a close pair itself: for 'moves with the star' the gap is counted from the center of the two")
    if len(done) > 1:
        rides, freedom = (sum(r[k] for r in done.values()) for k in ("rides", "freedom"))
        worst = min(done, key=lambda n: done[n]["chance_rides"])
        best = max(done, key=lambda n: done[n]["chance_stands"])
        print(f"\n{len(done)} pairs, {sum(r['dates'] for r in done.values())} measurements")
        print(f"all pairs together, moving with their stars: chi-square {rides:.0f} for {freedom} degrees of freedom")
        print(f"smallest chance for moving with the star: {chance(done[worst]['chance_rides'])} ({worst})")
        print(f"largest chance for standing still: {chance(done[best]['chance_stands'])} ({best})")


if __name__ == "__main__":
    main()
