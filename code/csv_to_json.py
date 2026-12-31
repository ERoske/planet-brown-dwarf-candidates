"""Writes data/finds.json and data/counts.json from data/finds.csv, so that the three never drift apart.

    python code/csv_to_json.py            writes both files
    python code/csv_to_json.py --check    only says whether they agree with the table

In finds.json numbers become numbers, empty cells become null, everything else stays text. counts.json holds the totals
by kind, by list status and by what the skeptic said. A split verdict ("stands" on one point, "shaken" on another)
counts as shaken. "strongest" counts the rows that are on no list we could read, have odds of 90% or better and stand.
"""

import csv
import json
import os
import re
import sys

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data")
WORDS = {"width_unit", "weight_unit", "weight_word"}
NUMBERS = ("ra_deg", "dec_deg", "distance_", "lap_", "t0_bjd", "dip_", "width", "weight", "chance_")
LISTS = ("on no list we could read", "somebody's maybe", "NASA maybe, weight is new", "NASA's list marks it a false alarm", "taken")
VERDICTS = ("not yet checked", "nearly dead", "shaken", "stands")  # the earliest one in this order counts


def value(column, text):
    if text == "":
        return None
    if column.startswith(NUMBERS) and column not in WORDS:
        number = float(text)
        return int(number) if number.is_integer() else number
    return text


def table(name):
    with open(os.path.join(DATA, name), encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def list_word(row):
    return next(w for w in LISTS if row["list_status"].startswith(w))


def verdict(row):
    """what the skeptic said; words in brackets, such as "(killrare had left it shaken)", are a remark and don't count"""
    said = re.sub(r"\([^)]*\)", "", row["skeptic"])
    return next((w for w in VERDICTS if w in said), "passed our tests, no skeptic")


def group(row):
    """the lines of the table in README.md"""
    if " + " in row["name"] and row["kind"] != "planet":
        return "wide pair"
    if row["kind"] in ("companion of a star", "hidden star"):
        return "unseen companion or hidden small star"
    return row["kind"]


def strongest(rows):
    """on no list, 90% or better, and the skeptic says "stands"; the faint partner in a wide pair is a failed star,
    and so is an unseen companion that weighs less than 80 Jupiters. A partner in a wide pair whose row says
    "planet or failed star" gets a line of its own, and so does one that may weigh 80 Jupiters or more, because it
    may be one of the lightest real stars"""
    names = {"planet": "planets", "planet candidate with two suns": "planets", "failed star": "failed stars",
             "wide pair": "failed stars", "solar-system body": "small worlds", "lens event": "lens events"}
    out = dict.fromkeys(("all", "planets", "failed stars", "planets or failed stars",
                         "failed stars or the lightest stars", "hidden stars", "small worlds",
                         "lens events"), 0)
    for r in rows:
        if list_word(r) == LISTS[0] and verdict(r) == "stands" and float(r["chance_real"] or 0) >= 90:
            out["all"] += 1
            word = names.get(group(r), "hidden stars")
            if group(r) == "wide pair" and "planet or failed star" in r["what_is_new"]:
                word = "planets or failed stars"
            elif r["kind"] == "companion of a star" and r["weight_unit"] == "Jupiters" and float(r["weight_high"] or 99) < 80:
                word = "failed stars"
            elif group(r) == "wide pair" and r["weight_unit"] == "Jupiters" and float(r["weight_high"] or 0) >= 80:
                word = "failed stars or the lightest stars"
            out[word] += 1
    return out


def totals(rows, key):
    out = {}
    for k in sorted({key(r) for r in rows}):
        some = [r for r in rows if key(r) == k]
        out[k] = {"all": len(some)}
        for w in LISTS:
            out[k][w] = sum(list_word(r) == w for r in some)
        for w in ("stands", "shaken", "nearly dead", "passed our tests, no skeptic", "not yet checked"):
            out[k][w] = sum(verdict(r) == w for r in some)
    return out


def counts(rows):
    gaia = table("gaia460_vetted.csv")
    return {
        "finds": len(rows),
        "all": totals(rows, lambda r: "all")["all"],
        "strongest": strongest(rows),
        "by_kind": totals(rows, lambda r: r["kind"]),
        "by_group_in_readme": totals(rows, group),
        "dead": len(table("dead.csv")),
        "taken_entries": len(table("taken.csv")),
        "gaia460_stars": len(gaia),
        "gaia460_pass": sum(r["planet_like"] == "yes" for r in gaia),
    }


def main():
    rows = table("finds.csv")
    new = {
        "finds.json": [{k: value(k, v) for k, v in row.items()} for row in rows],
        "counts.json": counts(rows),
    }
    good = True
    for name, content in new.items():
        path = os.path.join(DATA, name)
        if "--check" in sys.argv:
            with open(path, encoding="utf-8") as fh:
                same = json.load(fh) == content
            good = good and same
            print(name, "agrees" if same else "DIFFERS", "with finds.csv")
        else:
            with open(path, "w", encoding="utf-8", newline="\n") as fh:
                json.dump(content, fh, ensure_ascii=False, indent=1)
                fh.write("\n")
    print(len(rows), "rows")
    sys.exit(0 if good else 1)


if __name__ == "__main__":
    main()
