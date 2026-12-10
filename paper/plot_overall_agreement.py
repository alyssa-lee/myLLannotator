"""Overall agreement with the Maddamsetti et al. 2024 labels, per annotator, with 95% Wilson intervals.
Run from the repository root: python paper/plot_overall_agreement.py"""
import csv, os, sys
sys.path.insert(0, "paper")
from evaluate import wilson_ci
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RUNS = "paper/results/runs"
D = "paper/results/confidence_maddamsetti2024"
ref = {r["Annotation_Accession"]: r["Annotation"] for r in csv.DictReader(open("data/maddamsetti2024-reference-labels.csv", newline=""))}
annotators = [("Claude\nkeyword script", "paper/results/claude_annotations/gbk-annotation-table-labeled-environment-category-claude-2026-12-10.csv"),
              ("mistral:7b", f"{RUNS}/mistral_7b_temp0_seed1_rep1.csv"),
              ("gemma3:4b", f"{RUNS}/gemma3_4b_temp0_seed1_rep1.csv"),
              ("llama3.2:3b", f"{RUNS}/llama3.2_3b_temp0_seed1_rep1.csv")]
SURFACE, TEXT, TEXT2, MUTED, GRID, AXIS = "#fcfcfb", "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7"
SCRIPT, LLM = "#898781", "#2a78d6"   # neutral gray for Claude, blue for the local LLMs

rows = []
for name, path in annotators:
    lab = {r["Annotation_Accession"]: r["Annotation"] for r in csv.DictReader(open(path, newline=""))}
    keys = [k for k in ref if k in lab]
    k = sum(lab[x] == ref[x] for x in keys)
    lo, hi = wilson_ci(k, len(keys))
    rows.append((name, k / len(keys), lo, hi, len(keys)))
    print(f"{name.replace(chr(10), ' '):32} {k/len(keys):.3f} ({lo:.3f}-{hi:.3f}) n={len(keys)}")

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
