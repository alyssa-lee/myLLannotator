#!/usr/bin/env python
"""
make_reference_labels.py: make the reference labels used to evaluate the
environment annotations.

The reference is the rules-based annotation of Maddamsetti et al. 2024
(computationally-annotated-gbk-annotation-table.csv). It calls one category
"Human-impacted", which the prompts call "Anthropogenic"; this script writes a
copy with that one label renamed, so the two can be compared directly.
Everything else is copied unchanged (values as strings: a literal "NA" stays "NA").

Usage (from the repository root):
    python paper/make_reference_labels.py
    python paper/make_reference_labels.py SOURCE.csv OUTPUT.csv
"""

import csv
import sys

SOURCE = "data/Maddamsetti2024/computationally-annotated-gbk-annotation-table.csv"
OUTPUT = "data/maddamsetti2024-reference-labels.csv"
RENAME = {"Human-impacted": "Anthropogenic"}


def main():
    source = sys.argv[1] if len(sys.argv) > 1 else SOURCE
    output = sys.argv[2] if len(sys.argv) > 2 else OUTPUT

    with open(source, newline="") as f:
        reader = csv.DictReader(f)
        fields = reader.fieldnames
        if "Annotation" not in (fields or []):
            sys.exit(f"{source}: no Annotation column")
        rows = list(reader)

    renamed = 0
    for r in rows:
        if r["Annotation"] in RENAME:
            r["Annotation"] = RENAME[r["Annotation"]]
            renamed += 1

    with open(output, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)

    print(f"Wrote {len(rows)} rows to {output}, renaming {renamed} labels: "
          + ", ".join(f"{a} -> {b}" for a, b in RENAME.items()))


if __name__ == "__main__":
    main()
