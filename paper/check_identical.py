#!/usr/bin/env python
"""
check_identical.py: check whether two myLLannotator output CSVs are identical,
e.g. two runs made with the same seed and settings.

Usage:
    python paper/check_identical.py RUN_A.csv RUN_B.csv

Prints "identical" if every row and column matches, and otherwise how many rows
differ and how many differences there are in each column (Annotation,
Confidence, Attempts, ...). Exits with status 0 if identical, 1 if not.
The run-metadata files are not compared: they hold timings that always differ.
"""

import csv
import os
import sys


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    a_path, b_path = sys.argv[1:3]
    a, b = (list(csv.reader(open(p, newline=""))) for p in (a_path, b_path))
    label = f"{os.path.basename(a_path)} vs {os.path.basename(b_path)}"

    if a == b:
        print(f"  {label}: identical ({len(a) - 1} rows, every column)")
        return 0
    if a[0] != b[0] or len(a) != len(b):
        print(f"  {label}: different columns or numbers of rows ({len(a) - 1} vs {len(b) - 1})")
        return 1
    header = a[0]
    rows = sum(x != y for x, y in zip(a[1:], b[1:]))
    per_col = {c: sum(x[i] != y[i] for x, y in zip(a[1:], b[1:])) for i, c in enumerate(header)}
    print(f"  {label}: {rows} of {len(a) - 1} rows differ; differences per column: "
          + ", ".join(f"{c} {n}" for c, n in per_col.items() if n))
    return 1


if __name__ == "__main__":
    sys.exit(main())
