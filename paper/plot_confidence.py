#!/usr/bin/env python
"""
plot_confidence.py: for each myLLannotator run, a bar chart of how many
samples fall in each Confidence bin, split into samples whose label agrees
with the reference and samples whose label does not.

Usage:
    python paper/plot_confidence.py REFERENCE.csv RUN1.csv [RUN2.csv ...] [--out-dir DIR]

Example (default and structured runs, one figure each):
    python paper/plot_confidence.py data/maddamsetti2024-reference-labels.csv \\
        results/llama3.2_3b_seed1.csv results/llama3.2_3b_structured_seed1.csv \\
        --out-dir results/figures --reference-name "rules-based labels"

Each run gets its own figure, saved as <out-dir>/confidence_<run>.<format>.
Every bar is labelled with the share of its samples that agree with the
reference. All figures use the same bins and the same y-axis range, so they
can be compared directly (--own-scale gives each its own range).

The bin edges are 0, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 0.99, 1 by default: finer
near 1, where most samples are. Set other edges with --edges, or use --bins N
for N equal-width bins.

The runs must have been made with --logprobs (so they have a Confidence
column). Samples are matched with the reference as in evaluate.py, and only
samples present in the reference and in every run are used. Samples with no
Confidence (NoAnnotation) are left out and counted. The reference is what the
model is compared with, not necessarily the truth.

Needs matplotlib.
"""

import argparse
import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from evaluate import QC_GENOMES, read_labels, restrict, run_name  # noqa: E402

## Colors: two categorical slots (agrees, disagrees), surface, text and chart chrome.
AGREE = "#2a78d6"
DISAGREE = "#eb6834"
SURFACE = "#fcfcfb"
TEXT = "#0b0b0b"
TEXT_SECONDARY = "#52514e"
MUTED = "#898781"
GRID = "#e1e0d9"
AXIS = "#c3c2b7"
DEFAULT_EDGES = "0,0.5,0.6,0.7,0.8,0.9,0.95,0.99,1"


def bin_edges(edges_str, n_bins):
    if n_bins:
        return [i / n_bins for i in range(n_bins + 1)]
    edges = [float(e) for e in edges_str.split(",")]
    if edges[0] != 0 or edges[-1] != 1 or any(b <= a for a, b in zip(edges, edges[1:])):
        sys.exit("--edges must increase from 0 to 1, e.g. 0,0.5,0.9,1")
    return edges


def pct(k, n):
    """k/n as a percentage, with a decimal place when rounding would show 0% or 100% wrongly."""
    s = f"{k / n:.0%}"
    if (s == "100%" and k < n) or (s == "0%" and k > 0):
        s = f"{k / n:.1%}"
    return s


def which_bin(x, edges):
    for i in range(len(edges) - 1):
        if x < edges[i + 1]:
            return i
    return len(edges) - 2   # x == 1.0 goes in the last bin


def main():
    p = argparse.ArgumentParser(description="Bar charts of samples per Confidence bin, split by agreement with reference labels.")
    p.add_argument("reference", help="CSV with the reference labels")
    p.add_argument("runs", nargs="+", help="myLLannotator output CSVs made with --logprobs")
    p.add_argument("--out-dir", default=".", help="directory for the figures (default: current directory)")
    p.add_argument("--format", default="png", help="figure format, e.g. png or pdf (default: png)")
    p.add_argument("--csv", help="also write the per-bin counts for all runs to this CSV")
    p.add_argument("--edges", default=DEFAULT_EDGES, help=f"comma-separated bin edges from 0 to 1 (default: {DEFAULT_EDGES})")
    p.add_argument("--bins", type=int, default=0, help="use this many equal-width bins instead of --edges")
    p.add_argument("--own-scale", action="store_true", help="give each figure its own y-axis range")
    p.add_argument("--reference-name", default="reference labels",
                   help='how to name the reference in the figures (default: "reference labels")')
    p.add_argument("--genomes", default=QC_GENOMES, help="only use the genomes listed in this CSV (Annotation_Accession column); empty string for all (default: %(default)s)")
    p.add_argument("--key", default="Annotation_Accession")
    p.add_argument("--ref-label", default="Annotation")
    p.add_argument("--pred-label", default="Annotation")
    args = p.parse_args()

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.lines import Line2D
    except ImportError:
        sys.exit("matplotlib is needed: pip install matplotlib")

    edges = bin_edges(args.edges, args.bins)
    n_bins = len(edges) - 1
    labels = [f"{edges[i]:g}–{edges[i + 1]:g}" for i in range(n_bins)]

    ref_rows, _ = read_labels(args.reference, args.key, args.ref_label)
    ref_rows = restrict(ref_rows, args.genomes, args.key)
    runs = {}
    for path in args.runs:
        rows, fields = read_labels(path, args.key, args.pred_label)
        if "Confidence" not in fields:
            sys.exit(f"{path}: no Confidence column (was it run with --logprobs?)")
        name = run_name(path)
        if name in runs:
            sys.exit(f"Two runs are both named '{name}'; give the files distinct names.")
        runs[name] = rows
    keys = [k for k in ref_rows if all(k in r for r in runs.values())]   # same samples for every run

    ## count agreeing / disagreeing samples per bin, per run
    counts = {}
    table = []
    for name, rows in runs.items():
        agree = [0] * n_bins
        disagree = [0] * n_bins
        skipped = 0
        for k in keys:
            try:
                c = float(rows[k]["Confidence"])
            except ValueError:
                skipped += 1
                continue
            b = which_bin(c, edges)
            if rows[k][args.pred_label] == ref_rows[k][args.ref_label]:
                agree[b] += 1
            else:
                disagree[b] += 1
        counts[name] = (agree, disagree)
        n = sum(agree) + sum(disagree)
        print(f"\n{name}: {n} samples with a Confidence, {sum(agree)} agree ({sum(agree) / n:.1%})"
              + (f"; {skipped} without a Confidence left out" if skipped else ""))
        print(f"  {'bin':>12}{'samples':>9}{'agree':>7}{'disagree':>10}{'agreement':>11}")
        for i in range(n_bins):
            tot = agree[i] + disagree[i]
            share = agree[i] / tot if tot else float("nan")
            print(f"  {labels[i]:>12}{tot:>9}{agree[i]:>7}{disagree[i]:>10}{share:>11.1%}")
            table.append({"run": name, "bin_from": edges[i], "bin_to": edges[i + 1], "samples": tot,
                          "agree": agree[i], "disagree": disagree[i],
                          "agreement": "" if not tot else f"{share:.6f}"})

    if args.csv:
        with open(args.csv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(table[0].keys()))
            w.writeheader()
            w.writerows(table)
        print(f"\nPer-bin counts written to {args.csv}")

    ## ---- one figure per run
    plt.rcParams.update({
        "font.family": "sans-serif", "font.size": 9,
        "axes.edgecolor": AXIS, "axes.labelcolor": TEXT_SECONDARY, "axes.linewidth": 0.8,
        "xtick.color": MUTED, "ytick.color": MUTED, "xtick.labelcolor": TEXT_SECONDARY,
        "ytick.labelcolor": TEXT_SECONDARY, "text.color": TEXT,
    })
    shared_max = max(a + d for ag, dg in counts.values() for a, d in zip(ag, dg))
    os.makedirs(args.out_dir, exist_ok=True)
    x = list(range(n_bins))

    for name, (agree, disagree) in counts.items():
        totals = [a + d for a, d in zip(agree, disagree)]
        ymax = (max(totals) if args.own_scale else shared_max) * 1.12
        fig, ax = plt.subplots(figsize=(6.4, 3.8))
        fig.patch.set_facecolor(SURFACE)
        ax.set_facecolor(SURFACE)
        ax.grid(True, axis="y", color=GRID, linewidth=0.6)
        ax.set_axisbelow(True)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        ax.tick_params(length=0)

        ## stacked bars; a thin surface-colored edge separates the two segments
        ax.bar(x, agree, width=0.72, color=AGREE, edgecolor=SURFACE, linewidth=1,
               label=f"agrees with {args.reference_name}")
        ax.bar(x, disagree, width=0.72, bottom=agree, color=DISAGREE, edgecolor=SURFACE, linewidth=1,
               label="disagrees")
        for i, tot in enumerate(totals):
            if tot:
                ax.text(i, tot + ymax * 0.015, pct(agree[i], tot), ha="center", va="bottom",
                        fontsize=8, color=TEXT_SECONDARY)

        n = sum(totals)
        ax.set_title(f"{name}: {n} samples, {pct(sum(agree), n)} agree with {args.reference_name}",
                     loc="left", fontsize=10, color=TEXT, pad=8)
        ax.set_xticks(x)
        ax.set_xticklabels(labels, fontsize=8)
        ax.set_xlabel("Confidence")
        ax.set_ylabel("Samples")
        ax.set_ylim(0, ymax)
        handles, _ = ax.get_legend_handles_labels()
        handles.append(Line2D([], [], linestyle="none", label="% above each bar: share of the bin that agrees"))
        ax.legend(handles=handles, loc="upper left", frameon=False, fontsize=8, labelcolor=TEXT_SECONDARY,
                  handletextpad=0.6)

        out = os.path.join(args.out_dir, f"confidence_{name}.{args.format}")
        fig.savefig(out, dpi=200, bbox_inches="tight", facecolor=SURFACE)
        plt.close(fig)
        print(f"Figure written to {out}")


if __name__ == "__main__":
    main()
