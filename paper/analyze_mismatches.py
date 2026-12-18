"""
analyze_mismatches.py: compare where llama3.2:3b, mistral:7b and gemma3:4b
(main environment prompt, temperature 0) disagree with the reference labels.

Usage (from the repository root):
    python paper/analyze_mismatches.py [RUNS_DIR] [REFERENCE.csv] [OUTPUT.csv] [GENOMES.csv]

Defaults: runs in paper/results/runs/, reference data/maddamsetti2024-reference-labels.csv
(Maddamsetti et al. 2024, made by paper/make_reference_labels.py), output
paper/results/model_mismatch_analysis/model_comparison_per_genome_maddamsetti2024.csv,
genomes data/qc-passed-genomes.csv (the genomes that passed the QC of Maddamsetti
et al. 2024; made by paper/make_qc_genome_list.py; "" for all genomes).

Prints per-category recall/precision/F1 per model, each model's most common
mismatches, how many models get each genome wrong (and whether they then agree
with each other), mismatches made by only one model, mismatches grouped by type,
and the median Confidence of agreeing vs disagreeing labels. Writes one row per
genome with the reference label and each model's label and confidence.
"""
import csv, os, statistics, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from evaluate import QC_GENOMES, restrict  # noqa: E402
from collections import Counter, defaultdict

D = sys.argv[1] if len(sys.argv) > 1 else "paper/results/runs"
REF = sys.argv[2] if len(sys.argv) > 2 else "data/maddamsetti2024-reference-labels.csv"
OUT = sys.argv[3] if len(sys.argv) > 3 else "paper/results/model_mismatch_analysis/model_comparison_per_genome_maddamsetti2024.csv"
GENOMES = sys.argv[4] if len(sys.argv) > 4 else QC_GENOMES
models = {"llama3.2:3b": "llama3.2_3b_temp0_seed1_rep1.csv",
          "mistral:7b": "mistral_7b_temp0_seed1_rep1.csv",
          "gemma3:4b": "gemma3_4b_temp0_seed1_rep1.csv"}
M = list(models)
ref = restrict({r["Annotation_Accession"]: r for r in csv.DictReader(open(REF, newline=""))}, GENOMES)
runs = {m: {r["Annotation_Accession"]: r for r in csv.DictReader(open(f"{D}/{f}", newline=""))} for m, f in models.items()}
keys = [k for k in ref if all(k in runs[m] for m in M)]
truth = {k: ("Anthropogenic" if ref[k]["Annotation"] == "Human-impacted" else ref[k]["Annotation"]) for k in keys}   # Maddamsetti 2024 calls it Human-impacted
lab = {m: {k: runs[m][k]["Annotation"] for k in keys} for m in M}
conf = {m: {k: float(runs[m][k]["Confidence"]) if runs[m][k]["Confidence"] else None for k in keys} for m in M}
meta = {k: (ref[k]["host"], ref[k]["isolation_source"]) for k in keys}
n = len(keys)
cats = sorted(set(truth.values()))

def pr(*a): print(*a)

pr(f"genomes: {n}\n")
pr("=== A. Per-category recall / precision / F1 (rules-based labels as reference)")
pr(f"{'category':14}{'n':>6} | " + " | ".join(f"{m:^20}" for m in M))
pr(f"{'':14}{'':>6} | " + " | ".join(f"{'rec':>6}{'prec':>7}{'F1':>7}" for _ in M))
for c in cats:
    row = []
    for m in M:
        tp = sum(truth[k] == c and lab[m][k] == c for k in keys)
        fn = sum(truth[k] == c and lab[m][k] != c for k in keys)
        fp = sum(truth[k] != c and lab[m][k] == c for k in keys)
        rec = tp / (tp + fn) if tp + fn else float("nan")
        prec = tp / (tp + fp) if tp + fp else float("nan")
        f1 = 2 * rec * prec / (rec + prec) if tp else 0.0
        row.append(f"{rec:6.2f}{prec:7.2f}{f1:7.2f}")
    pr(f"{c:14}{sum(truth[k] == c for k in keys):>6} | " + " | ".join(row))

pr("\n=== B. Most common mismatches per model (rules -> model)")
for m in M:
    wrong = [k for k in keys if lab[m][k] != truth[k]]
    pr(f"\n{m}: {len(wrong)} mismatches ({len(wrong)/n:.1%})")
    for (a, b), c in Counter((truth[k], lab[m][k]) for k in wrong).most_common(12):
        pr(f"   {a:>13} -> {b:<13} {c:>5}")

pr("\n=== C. How many models get each genome wrong?")
nwrong = {k: sum(lab[m][k] != truth[k] for m in M) for k in keys}
for i in range(4):
    pr(f"   wrong by {i} of 3 models: {sum(v == i for v in nwrong.values()):>6} ({sum(v == i for v in nwrong.values())/n:.1%})")
all3 = [k for k in keys if nwrong[k] == 3]
cons = [k for k in all3 if len({lab[m][k] for m in M}) == 1]
pr(f"\n   wrong by all 3: {len(all3)}; of these, all 3 models give the SAME label: {len(cons)} ({len(cons)/len(all3):.0%})")
pr("   most common consensus disagreements with the rules (rules -> all 3 models):")
for (a, b), c in Counter((truth[k], lab[M[0]][k]) for k in cons).most_common(10):
    pr(f"      {a:>13} -> {b:<13} {c:>5}")
pr("   most frequent metadata among consensus disagreements (host | isolation source -> rules / models):")
for (h, s), c in Counter(meta[k] for k in cons).most_common(25):
    ex = next(k for k in cons if meta[k] == (h, s))
    pr(f"      {c:>4}x  {h[:35]!s:35} | {s[:40]!s:40} -> {truth[ex]} / {lab[M[0]][ex]}")

pr("\n=== D. Mismatches made by only one model (the other two agree with the rules)")
for m in M:
    only = [k for k in keys if nwrong[k] == 1 and lab[m][k] != truth[k]]
    pr(f"\n{m}: {len(only)} genomes")
    for (a, b), c in Counter((truth[k], lab[m][k]) for k in only).most_common(6):
        pr(f"   {a:>13} -> {b:<13} {c:>5}")
    pr("   most frequent metadata:")
    for (h, s), c in Counter(meta[k] for k in only).most_common(8):
        ex = next(k for k in only if meta[k] == (h, s))
        pr(f"      {c:>4}x  {h[:35]!s:35} | {s[:40]!s:40} -> {truth[ex]} / {lab[m][ex]}")

pr("\n=== E. Mismatches grouped by type (count, and % of that model's mismatches)")
def mtype(t, p):
    s = {t, p}
    if p == "NoAnnotation": return "no valid answer"
    if t == "NA": return "model labelled a rules-NA genome"
    if p == "NA": return "model said NA for a rules-labelled genome"
    if s == {"Livestock", "Animals"}: return "domesticated vs wild animal (Livestock/Animals)"
    if s == {"Agriculture", "Plants"}: return "domesticated vs wild plant (Agriculture/Plants)"
    if "Food" in s and s & {"Livestock", "Agriculture", "Animals", "Plants"}: return "food vs its source (Food/Livestock/Agriculture/...)"
    if "Humans" in s: return "human vs other"
    if s <= {"Freshwater", "Marine", "Sediment"}: return "water bodies and sediment"
    if "Anthropogenic" in s: return "human-impacted vs other (Anthropogenic)"
    if s & {"Soil", "Terrestrial", "Sediment"}: return "soil / terrestrial / sediment vs other"
    return "other"
types = sorted({mtype(truth[k], lab[m][k]) for m in M for k in keys if lab[m][k] != truth[k]})
pr(f"{'type':52}" + "".join(f"{m:>18}" for m in M))
for t in types:
    row = ""
    for m in M:
        wrong = [k for k in keys if lab[m][k] != truth[k]]
        c = sum(mtype(truth[k], lab[m][k]) == t for k in wrong)
        row += f"{c:>8} ({c/len(wrong):5.1%})  "
    pr(f"{t:52}{row}")

pr("\n=== F. Confidence (median) when the model agrees vs disagrees with the rules")
for m in M:
    ok = [conf[m][k] for k in keys if conf[m][k] is not None and lab[m][k] == truth[k]]
    bad = [conf[m][k] for k in keys if conf[m][k] is not None and lab[m][k] != truth[k]]
    cbad = [conf[m][k] for k in cons if conf[m][k] is not None]
    hi = sum(c >= 0.95 for c in bad)
    pr(f"   {m:12} agrees: {statistics.median(ok):.3f}   disagrees: {statistics.median(bad):.3f}   "
       f"consensus disagreements: {statistics.median(cbad):.3f}   disagreements with confidence >= 0.95: {hi} ({hi/len(bad):.0%})")

with open(OUT, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["Annotation_Accession", "host", "isolation_source", "reference_label"]
                + [f"{m}_label" for m in M] + [f"{m}_confidence" for m in M] + ["models_disagreeing_with_rules", "models_agree_with_each_other"])
    for k in keys:
        w.writerow([k, *meta[k], truth[k]] + [lab[m][k] for m in M]
                   + [runs[m][k]["Confidence"] for m in M] + [nwrong[k], int(len({lab[m][k] for m in M}) == 1)])
pr(f"\nPer-genome comparison written to {OUT}")
