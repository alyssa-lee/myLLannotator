#!/usr/bin/env python
"""
make_lifestyle_input_all_genomes.py: build the lifestyle-annotation input for
all 25,221 genomes of gbk-annotation-table.csv (not only the 18,938 of
File S3 that make_lifestyle_input.py uses).

Columns, as the lifestyle prompt expects:

    Annotation_Accession (0), host (1), isolation_source (2), Organism (3)

Annotation_Accession, host and isolation_source are copied from
gbk-annotation-table.csv, in its row order. Organism is the "#Organism/Name"
column of NCBI's prokaryotes.txt genome report, the file Maddamsetti et al.
2024 took organism names from (data/GENOME_REPORTS/prokaryotes.txt.zip in
their youlab-ARG-duplications repository). A genome is matched by its
assembly name: the basename of the report's FTP path, ignoring the GCA_/GCF_
prefix. As in File S3, commas in organism names are replaced by semicolons,
so for the 18,938 genomes of File S3 the output rows are identical to
make_lifestyle_input.py's (the script checks this when File S3 is present).

Usage (from the repository root):
    python paper/make_lifestyle_input_all_genomes.py
    python paper/make_lifestyle_input_all_genomes.py GBK_TABLE.csv PROKARYOTES.txt[.zip] OUTPUT.csv
"""

import csv
import io
import os
import sys
import zipfile

GBK_TABLE = "data/Maddamsetti2024/gbk-annotation-table.csv"
PROKARYOTES = "data/Maddamsetti2024/prokaryotes.txt.zip"
OUTPUT = "data/lifestyle-annotation-input-all-genomes.csv"
FILE_S3 = "data/Maddamsetti2024/FileS3-Complete-Genomes-with-Duplicated-ARG-annotation.csv"
COLUMNS = ["Annotation_Accession", "host", "isolation_source", "Organism"]


def open_report(path):
    if path.endswith(".zip"):
        z = zipfile.ZipFile(path)
        name = next(n for n in z.namelist() if n.endswith("prokaryotes.txt") and not n.startswith("__MACOSX"))
        return io.TextIOWrapper(z.open(name), encoding="utf-8", errors="replace")
    return open(path, encoding="utf-8", errors="replace")


def read_organisms(path):
    """Assembly name without the GCA_/GCF_ prefix -> organism name (first occurrence)."""
    organisms = {}
    with open_report(path) as f:
        header = f.readline().rstrip("\n").split("\t")
        name_col, ftp_col = header.index("#Organism/Name"), header.index("FTP Path")
        for line in f:
            fields = line.rstrip("\n").split("\t")
            if len(fields) <= ftp_col:
                continue
            assembly = os.path.basename(fields[ftp_col])
            if assembly and assembly != "-":
                organisms.setdefault(assembly[4:], fields[name_col])
    return organisms


def main():
    gbk_table, report, output = sys.argv[1:4] if len(sys.argv) == 4 else (GBK_TABLE, PROKARYOTES, OUTPUT)
    organisms = read_organisms(report)

    rows, missing = [], []
    with open(gbk_table, newline="") as f:
        for r in csv.DictReader(f):
            accession = r["Annotation_Accession"]
            organism = organisms.get(accession[4:])
            if organism is None:
                missing.append(accession)
                organism = "NA"
            rows.append([accession, r["host"], r["isolation_source"], organism.replace(",", ";")])
    if missing:
        print(f"warning: {len(missing)} genomes not in {report}; Organism set to NA, e.g. {missing[:3]}", file=sys.stderr)

    with open(output, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(COLUMNS)
        writer.writerows(rows)
    print(f"Wrote {len(rows)} genomes to {output}")

    ## Check: the File S3 genomes must match File S3 exactly.
    if os.path.exists(FILE_S3) and len(sys.argv) != 4:
        by_accession = {row[0]: row for row in rows}
        with open(FILE_S3, newline="") as f:
            s3 = [[r[c] for c in COLUMNS] for r in csv.DictReader(f)]
        differ = [row[0] for row in s3 if by_accession.get(row[0]) != row]
        print(f"File S3 check: {len(s3) - len(differ)} of {len(s3)} genomes identical to File S3"
              + (f"; differ: {differ[:5]}" if differ else ""))


if __name__ == "__main__":
    main()
