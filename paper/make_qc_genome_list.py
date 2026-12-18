#!/usr/bin/env python
"""
make_qc_genome_list.py: write the list of genomes that passed the quality
control of Maddamsetti et al. (2024), which every evaluation and analysis in
the paper is restricted to.

The QC is rebuilt from the files of Maddamsetti et al. (2024):
  - genome-assembly-metadata.csv: the RefSeq complete genomes with no gaps;
  - minus bad-replicons.csv: genomes in which a plasmid is longer than the
    chromosome;
  - minus the 13 genomes that overlap the clinical validation dataset of
    Hawkey et al. (2022), which the original analysis also removed.
Of these, only genomes in gbk-annotation-table.csv (the 25,221 genomes with a
host or isolation-source record, i.e. the genomes that were annotated) are
written. File S3 of Maddamsetti et al. (2024) is exactly the genomes in this
list to which the reference gives a category; this is checked.

Usage (from the repository root):
    python paper/make_qc_genome_list.py
Writes data/qc-passed-genomes.csv (one column, Annotation_Accession).
"""

import csv
import sys

D = "data/Maddamsetti2024/"
METADATA = D + "genome-assembly-metadata.csv"
BAD_REPLICONS = D + "bad-replicons.csv"
ANNOTATED = D + "gbk-annotation-table.csv"
FILE_S3 = D + "FileS3-Complete-Genomes-with-Duplicated-ARG-annotation.csv"
REFERENCE = "data/maddamsetti2024-reference-labels.csv"
OUTPUT = "data/qc-passed-genomes.csv"

HAWKEY_OVERLAPS = {
    "GCF_016126855.1_ASM1612685v1", "GCF_015476295.1_ASM1547629v1", "GCF_015325925.1_ASM1532592v1",
    "GCF_015999425.1_ASM1599942v1", "GCF_015999405.1_ASM1599940v1", "GCF_017584065.1_ASM1758406v1",
    "GCF_904864465.1_INF298", "GCF_904864595.1_INF333", "GCF_904866485.1_KSB1_1H", "GCF_904863335.1_KSB1_5B",
    "GCF_904863225.1_KSB1_6J", "GCF_904866475.1_KSB2_9B", "GCF_904863435.1_KSB1_1B"}


def accessions(path):
    with open(path, newline="") as f:
        return [r["Annotation_Accession"] for r in csv.DictReader(f)]


def main():
    metadata = accessions(METADATA)
    qc = set(metadata) - set(accessions(BAD_REPLICONS)) - HAWKEY_OVERLAPS
    annotated = accessions(ANNOTATED)
    out = [a for a in annotated if a in qc]

    ## check: File S3 = the QC-passed genomes to which the reference gives a category
    with open(REFERENCE, newline="") as f:
        ref = {r["Annotation_Accession"]: r["Annotation"] for r in csv.DictReader(f)}
    labelled = {a for a in out if ref[a] != "NA"}
    if labelled != set(accessions(FILE_S3)):
        sys.exit("QC-passed genomes with a reference category do not match File S3")

    with open(OUTPUT, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["Annotation_Accession"])
        w.writerows([a] for a in out)
    print(f"{len(metadata)} complete genomes, {len(qc)} pass QC (without Hawkey et al. 2022 overlaps), "
          f"{len(out)} of them annotated; wrote {OUTPUT}. Check passed: the {len(labelled)} with a reference "
          f"category are exactly File S3.")


if __name__ == "__main__":
    main()
