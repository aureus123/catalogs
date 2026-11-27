#!/usr/bin/env python3
"""
Count stars per source catalog in cross_tyc2_north.csv or cross_tyc2_south.csv.
Input columns: index1,index2,mag,dist
Usage: python3 count_designations.py <cross_tyc2_north.csv|cross_tyc2_south.csv>
"""

import sys
import csv
from collections import Counter

KNOWN = ("Lal", "U", "WB", "L", "GC", "ZC", "OA", "G", "BD", "SD", "CD", "CPD")

NORTH_ORDER = ("UA", "Lal", "U", "WB", "OA", "BD")
SOUTH_ORDER = ("UA", "Lal", "L", "GC", "ZC", "OA", "U", "G", "WB", "BD", "SD", "CD", "CPD")


def classify(designation):
    """Return the catalog tag for a designation string.

    Splits on whitespace and matches the first token against the known catalog
    prefixes; the remainder must start with a digit or a sign (e.g. "U 123",
    "CD -22°9774", "ZC 23h 1584"), so that Bayer/variable letters that coincide
    with a prefix (e.g. "U Mon", "G Car", "L Vel") are not miscounted. Anything
    that does not match (Bayer/Gould/Flamsteed/variable star designations and
    other oddities) is attributed to Uranometria Argentina.
    """
    parts = designation.split(None, 1) if designation else []
    if len(parts) == 2 and parts[0] in KNOWN and parts[1][0] in "0123456789+-":
        return parts[0]
    return "UA"


def main():
    if len(sys.argv) != 2:
        print(f"Usage: {sys.argv[0]} <input.csv>")
        sys.exit(1)

    input_path = sys.argv[1]
    counts = Counter()
    total = 0

    with open(input_path, newline="", encoding="utf-8") as f:
        reader = csv.reader(f)
        next(reader, None)
        for row in reader:
            if len(row) < 2:
                continue
            counts[classify(row[1])] += 1
            total += 1

    name = input_path.lower()
    if "north" in name:
        order = NORTH_ORDER
    elif "south" in name:
        order = SOUTH_ORDER
    else:
        order = ("UA",) + KNOWN

    parts = [f"{counts[tag]} {tag}" for tag in order if counts[tag] > 0]
    extras = [tag for tag in counts if tag not in order]
    for tag in extras:
        parts.append(f"{counts[tag]} {tag}")

    if len(parts) > 1:
        body = ", ".join(parts[:-1]) + " and " + parts[-1]
    else:
        body = parts[0] if parts else "0"
    print(f"there are {body} stars summarizing {total} identifications.")


if __name__ == "__main__":
    main()
