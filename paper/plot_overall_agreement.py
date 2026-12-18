"""Overall agreement with the Maddamsetti et al. 2024 labels, per annotator, with 95% Wilson intervals,
on the genomes that passed the quality control of Maddamsetti et al. 2024 (data/qc-passed-genomes.csv).
Also writes the supplementary table paper/results/TableS-agreement-with-Maddamsetti2024.csv: for each
annotation, the number and percentage of genomes whose label agrees with Maddamsetti et al. 2024, over all
QC-passed genomes (NA counted as a category) and over the genomes that Maddamsetti et al. 2024 does not
label NA (the reference is treated as the truth, so an annotation's NA for such a genome is a disagreement),
with 95% Wilson intervals. A genome without a valid answer (NoAnnotation) counts as a disagreement in both.
Run from the repository root: python paper/plot_overall_agreement.py"""
import csv, os, sys
sys.path.insert(0, "paper")
from evaluate import QC_GENOMES, restrict, wilson_ci
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RUNS = "paper/results/runs"
D = "paper/results/confidence_maddamsetti2024"
ref = {r["Annotation_Accession"]: r["Annotation"] for r in csv.DictReader(open("data/maddamsetti2024-reference-labels.csv", newline=""))}
ref = restrict(ref, QC_GENOMES)
annotators = [("Claude\nkeyword script", "paper/results/claude_annotations/gbk-annotation-table-labeled-environment-category-claude-2026-12-10.csv"),
              ("mistral:7b", f"{RUNS}/mistral_7b_temp0_seed1_rep1.csv"),
              ("gemma3:4b", f"{RUNS}/gemma3_4b_temp0_seed1_rep1.csv"),
              ("llama3.2:3b", f"{RUNS}/llama3.2_3b_temp0_seed1_rep1.csv")]
SURFACE, TEXT, TEXT2, MUTED, GRID, AXIS = "#fcfcfb", "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7"
SCRIPT, LLM = "#898781", "#2a78d6"   # neutral gray for Claude, blue for the local LLMs

rows = []
table = []
for name, path in annotators:
    lab = {r["Annotation_Accession"]: r["Annotation"] for r in csv.DictReader(open(path, newline=""))}
    keys = [k for k in ref if k in lab]
    k = sum(lab[x] == ref[x] for x in keys)
    lo, hi = wilson_ci(k, len(keys))
    rows.append((name, k / len(keys), lo, hi, len(keys)))
    print(f"{name.replace(chr(10), ' '):32} {k/len(keys):.3f} ({lo:.3f}-{hi:.3f}) n={len(keys)}")
    ## the same, over the genomes that Maddamsetti et al. 2024 does not label NA
    keys_ex = [x for x in keys if ref[x] != "NA"]
    k_ex = sum(lab[x] == ref[x] for x in keys_ex)
    lo_ex, hi_ex = wilson_ci(k_ex, len(keys_ex))
    table.append({"annotation": name.replace("\n", " "),
                  "genomes": len(keys), "genomes_agreeing": k, "percent_agreeing": f"{100 * k / len(keys):.1f}",
                  "percent_ci_low": f"{100 * lo:.1f}", "percent_ci_high": f"{100 * hi:.1f}",
                  "genomes_excluding_NA": len(keys_ex), "genomes_agreeing_excluding_NA": k_ex,
                  "percent_agreeing_excluding_NA": f"{100 * k_ex / len(keys_ex):.1f}",
                  "percent_excluding_NA_ci_low": f"{100 * lo_ex:.1f}", "percent_excluding_NA_ci_high": f"{100 * hi_ex:.1f}"})

## supplementary table, listed in the order of the figure
table_path = "paper/results/TableS-agreement-with-Maddamsetti2024.csv"
with open(table_path, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(table[0]))
    w.writeheader()
    w.writerows(table)
print(f"Table written to {table_path}")

plt.rcParams.update({"font.family": "sans-serif", "font.size": 9, "axes.edgecolor": AXIS,
                     "axes.labelcolor": TEXT2, "xtick.labelcolor": TEXT2, "ytick.labelcolor": TEXT2,
                     "xtick.color": MUTED, "ytick.color": MUTED})
fig, ax = plt.subplots(figsize=(5.6, 3.4))
fig.patch.set_facecolor(SURFACE); ax.set_facecolor(SURFACE)
x = range(len(rows))
colors = [SCRIPT] + [LLM] * (len(rows) - 1)
ax.bar(x, [r[1] for r in rows], width=0.62, color=colors, linewidth=0)
ax.errorbar(x, [r[1] for r in rows], yerr=[[r[1] - r[2] for r in rows], [r[3] - r[1] for r in rows]],
            fmt="none", ecolor=TEXT, elinewidth=1, capsize=3)
for i, r in enumerate(rows):
    ax.text(i, r[3] + 0.012, f"{r[1]:.1%}", ha="center", va="bottom", fontsize=8.5, color=TEXT2)
ax.set_xticks(list(x)); ax.set_xticklabels([r[0] for r in rows], fontsize=8.5)
ax.set_ylim(0, 1.05); ax.set_ylabel("Agreement with Maddamsetti et al. 2024")
ax.yaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1.0))
ax.grid(True, axis="y", color=GRID, linewidth=0.6); ax.set_axisbelow(True)
for s in ("top", "right"): ax.spines[s].set_visible(False)
ax.tick_params(length=0)
ax.set_title(f"Overall agreement, {rows[0][4]} genomes (temperature 0, main prompt)", loc="left", fontsize=10, color=TEXT, pad=8)
fig.text(0.99, -0.02, "error bars: 95% Wilson intervals; the Claude keyword script has no confidence score", ha="right", fontsize=7, color=MUTED)
out = f"{D}/overall_agreement.png"
fig.savefig(out, dpi=200, bbox_inches="tight", facecolor=SURFACE)
print("Figure written to", out)
