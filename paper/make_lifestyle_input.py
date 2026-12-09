#!/usr/bin/env python
"""
make_lifestyle_input.py: build the input file for the lifestyle annotation.

Keeps only the columns the lifestyle prompt needs, from File S3 of
Maddamsetti et al. 2024:

    Annotation_Accession (0), host (1), isolation_source (2), Organism (3)

Usage (from the repository root):
    python paper/make_lifestyle_input.py
    python paper/make_lifestyle_input.py SOURCE.csv OUTPUT.csv

Dropping the other columns also drops File S3's existing "Annotation" column
(the environment label), so the myllannotator output has a single
"Annotation" column: the lifestyle label.

Values are copied exactly as strings; a literal "NA" stays "NA".
"""

import csv
import sys

COLUMNS = ["Annotation_Accession", "host", "isolation_source", "Organism"]
SOURCE = "data/Maddamsetti2024/FileS3-Complete-Genomes-with-Duplicated-ARG-annotation.csv"
OUTPUT = "data/lifestyle-annotation-input.csv"


def main():
    source = sys.argv[1] if len(sys.argv) > 1 else SOURCE
    output = sys.argv[2] if len(sys.argv) > 2 else OUTPUT

    with open(source, newline="") as f:
        reader = csv.DictReader(f)
        missing = [c for c in COLUMNS if c not in (reader.fieldnames or [])]
        if missing:
            sys.exit(f"{source}: missing columns {', '.join(missing)}")
        rows = [[r[c] for c in COLUMNS] for r in reader]

    with open(output, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(COLUMNS)
        writer.writerows(rows)

    print(f"Wrote {len(rows)} rows with columns {', '.join(COLUMNS)} to {output}")


if __name__ == "__main__":
    main()
