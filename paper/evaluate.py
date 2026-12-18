#!/usr/bin/env python
"""
evaluate.py: compare myLLannotator output against reference labels, and
measure agreement between repeated runs.

Usage:
    python paper/evaluate.py REFERENCE.csv RUN1.csv [RUN2.csv ...] [--out-dir DIR]

Example (rules-based labels from Maddamsetti et al. 2024 as the reference):
    python paper/evaluate.py data/maddamsetti2024-reference-labels.csv \\
        results/llama3.2_3b_temp0_seed1_rep1.csv results/llama3.2_3b_temp0_seed1_rep2.csv \\
        --out-dir results/evaluation

(data/maddamsetti2024-reference-labels.csv is made by paper/make_reference_labels.py.)

For each run, it reports agreement with the reference (accuracy with a 95% CI,
Cohen's kappa, per-class TP/FP/FN/TN, precision, recall and F1, NA handling,
agreement by Confidence bin, and the most common mismatches). With two or more
runs, it also reports how consistent the runs are with each other (Fleiss'
kappa, pairwise Cohen's kappa, and how many samples change label), plus the
mean and SD of the per-run metrics and the accuracy of the majority-vote label.

The reference is "the labels being compared against", not necessarily the
truth: for the paper it is a rules-based annotation that has its own errors.

All CSVs are read as plain strings, so a literal "NA" label stays the label
"NA" (it is not turned into a missing value). "NoAnnotation" (no valid answer
from the model) is kept as its own label and always counts as a disagreement.

Uses only the Python standard library.
"""

import argparse
import csv
import math
import os
import random
import sys
from collections import Counter, defaultdict
from itertools import combinations

NO_ANNOTATION = "NoAnnotation"
CONFIDENCE_BINS = [(0.0, 0.5), (0.5, 0.8), (0.8, 0.95), (0.95, 1.0)]


## ---------------------------------------------------------------------------
## Reading data

def read_labels(path, key, label_col):
    """Return (rows_by_key, fieldnames) for a CSV, keyed by `key`."""
    with open(path, newline="") as f:
        reader = csv.DictReader(f)
        fields = reader.fieldnames or []
        for col in (key, label_col):
            if col not in fields:
                sys.exit(f"{path}: no column '{col}' (columns: {', '.join(fields)})")
        rows = {}
        dups = 0
        for r in reader:
            if r[key] in rows:
                dups += 1
                continue
            rows[r[key]] = r
    if dups:
        print(f"Warning: {path}: {dups} duplicate '{key}' values; kept the first of each.", file=sys.stderr)
    return rows, fields


QC_GENOMES = "data/qc-passed-genomes.csv"   # made by paper/make_qc_genome_list.py


def restrict(rows, genomes_path, key="Annotation_Accession"):
    """Keep only the rows whose key is listed in genomes_path (all rows if it is empty)."""
    if not genomes_path:
        return rows
    with open(genomes_path, newline="") as f:
        keep = {r[key] for r in csv.DictReader(f)}
    return {k: v for k, v in rows.items() if k in keep}


def run_name(path):
    name = os.path.basename(path)
    return name[:-4] if name.endswith(".csv") else name


## ---------------------------------------------------------------------------
## Metrics

def wilson_ci(k, n, z=1.96):
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    denom = 1 + z**2 / n
    centre = (p + z**2 / (2 * n)) / denom
    half = z * math.sqrt(p * (1 - p) / n + z**2 / (4 * n**2)) / denom
    return (centre - half, centre + half)


def cohen_kappa(a, b):
    n = len(a)
    if n == 0:
        return float("nan")
    po = sum(x == y for x, y in zip(a, b)) / n
    ca, cb = Counter(a), Counter(b)
    pe = sum(ca[k] * cb[k] for k in ca.keys() & cb.keys()) / n**2
    return (po - pe) / (1 - pe) if pe < 1 else float("nan")


def fleiss_kappa(label_lists):
    """label_lists: one list of labels per run, aligned by sample."""
    m = len(label_lists)
    n = len(label_lists[0])
    if m < 2 or n == 0:
        return float("nan")
    totals = Counter()
    p_bar = 0.0
    for i in range(n):
        counts = Counter(run[i] for run in label_lists)
        totals.update(counts)
        p_bar += (sum(c * c for c in counts.values()) - m) / (m * (m - 1))
    p_bar /= n
    pe = sum((c / (n * m)) ** 2 for c in totals.values())
    return (p_bar - pe) / (1 - pe) if pe < 1 else float("nan")


def balanced_accuracy(ref, pred):
    """Mean over the reference categories of the recall (share of that category's
    samples the model labels correctly). Unlike accuracy, every category counts
    equally, however large it is. NoAnnotation counts as incorrect."""
    total, correct = Counter(ref), Counter(r for r, p in zip(ref, pred) if r == p)
    return sum(correct[c] / total[c] for c in total) / len(total) if total else float("nan")


def bootstrap_cis(ref, pred, n_boot, stats, seed=0):
    """Percentile 95% CIs for several statistics at once, resampling samples with
    replacement (the same resamples for every statistic).
    stats: {name: function(ref, pred) -> number}. Returns {name: (low, high)}."""
    if n_boot <= 0:
        return {name: (float("nan"), float("nan")) for name in stats}
    rng = random.Random(seed)
    n = len(ref)
    values = {name: [] for name in stats}
    for _ in range(n_boot):
        idx = [rng.randrange(n) for _ in range(n)]
        r = [ref[i] for i in idx]
        p = [pred[i] for i in idx]
        for name, fn in stats.items():
            values[name].append(fn(r, p))
    out = {}
    for name, v in values.items():
        v.sort()
        out[name] = (v[int(0.025 * (n_boot - 1))], v[int(0.975 * (n_boot - 1))])
    return out


def bootstrap_ci(ref, pred, n_boot, seed=0):
    """Percentile 95% CI for Cohen's kappa, resampling samples with replacement."""
    return bootstrap_cis(ref, pred, n_boot, {"kappa": cohen_kappa}, seed)["kappa"]


def per_class(ref, pred, classes):
    n = len(ref)
    out = []
    for c in classes:
        tp = sum(r == c and p == c for r, p in zip(ref, pred))
        fp = sum(r != c and p == c for r, p in zip(ref, pred))
        fn = sum(r == c and p != c for r, p in zip(ref, pred))
        tn = n - tp - fp - fn
        prec = tp / (tp + fp) if tp + fp else float("nan")
        rec = tp / (tp + fn) if tp + fn else float("nan")
        f1 = 2 * prec * rec / (prec + rec) if tp else (0.0 if tp + fp + fn else float("nan"))
        out.append({"class": c, "n_reference": tp + fn, "n_predicted": tp + fp,
                    "TP": tp, "FP": fp, "FN": fn, "TN": tn,
                    "precision": prec, "recall": rec, "F1": f1})
    return out


def nanmean(xs):
    xs = [x for x in xs if not math.isnan(x)]
    return sum(xs) / len(xs) if xs else float("nan")


def to_float(s):
    try:
        return float(s)
    except (TypeError, ValueError):
        return None


def evaluate_run(name, keys, ref_rows, run_rows, args):
    ref = [ref_rows[k][args.ref_label] for k in keys]
    pred = [run_rows[k][args.pred_label] for k in keys]
    n = len(keys)
    correct = sum(r == p for r, p in zip(ref, pred))
    classes = sorted(set(ref) | (set(pred) - {NO_ANNOTATION}))
    pc = per_class(ref, pred, classes)
    real = [c for c in pc if c["n_reference"] > 0]

    ## NA handling: the model may say NA when the reference has a label, or
    ## label something the reference called NA.
    na = args.na_label
    ref_na = sum(r == na for r in ref)
    pred_na = sum(p == na for p in pred)
    both_na = sum(r == na and p == na for r, p in zip(ref, pred))
    ## samples the reference labels with a category (the reference is treated as
    ## the truth, so the model's NA for such a sample counts as a disagreement)
    excl = [(r, p) for r, p in zip(ref, pred) if r != na]

    statuses = [run_rows[k].get("Status", "") for k in keys]
    attempts = [to_float(run_rows[k].get("Attempts")) for k in keys]
    attempts = [a for a in attempts if a is not None]
    conf = [to_float(run_rows[k].get("Confidence")) for k in keys]

    bins = []
    if any(c is not None for c in conf):
        for lo, hi in CONFIDENCE_BINS:
            sel = [r == p for r, p, c in zip(ref, pred, conf)
                   if c is not None and lo <= c and (c < hi or hi == 1.0)]
            bins.append({"run": name, "confidence_from": lo, "confidence_to": hi, "n": len(sel),
                         "agreement": sum(sel) / len(sel) if sel else float("nan")})

    acc_lo, acc_hi = wilson_ci(correct, n)
    cis = bootstrap_cis(ref, pred, args.bootstrap, {"kappa": cohen_kappa, "balanced_accuracy": balanced_accuracy})
    k_lo, k_hi = cis["kappa"]
    summary = {
        "run": name,
        "n": n,
        "n_valid": sum(p != NO_ANNOTATION for p in pred),
        "n_no_annotation": sum(p == NO_ANNOTATION for p in pred),
        "mean_attempts": sum(attempts) / len(attempts) if attempts else float("nan"),
        "n_more_than_one_attempt": sum(a > 1 for a in attempts) if attempts else float("nan"),
        "accuracy": correct / n if n else float("nan"),
        "accuracy_ci_low": acc_lo,
        "accuracy_ci_high": acc_hi,
        "accuracy_excluding_NA": (sum(r == p for r, p in excl) / len(excl)) if excl else float("nan"),
        "n_excluding_NA": len(excl),
        "balanced_accuracy": balanced_accuracy(ref, pred),
        "balanced_accuracy_ci_low": cis["balanced_accuracy"][0],
        "balanced_accuracy_ci_high": cis["balanced_accuracy"][1],
        "cohen_kappa": cohen_kappa(ref, pred),
        "kappa_ci_low": k_lo,
        "kappa_ci_high": k_hi,
        "macro_F1": nanmean([c["F1"] for c in real]),
        "weighted_F1": (sum(c["F1"] * c["n_reference"] for c in real if not math.isnan(c["F1"]))
                        / sum(c["n_reference"] for c in real)) if real else float("nan"),
        "reference_NA": ref_na,
        "predicted_NA": pred_na,
        "both_NA": both_na,
        "model_labelled_reference_NA": ref_na - both_na,
        "model_NA_on_reference_label": pred_na - both_na,
    }
    if statuses and all(statuses) and any(s != "ok" for s in statuses):
        summary["n_status_not_ok"] = sum(s != "ok" for s in statuses)

    confusion = Counter(zip(ref, pred))
    mismatches = [k for k, r, p in zip(keys, ref, pred) if r != p]
    return {"summary": summary, "per_class": pc, "bins": bins, "confusion": confusion,
            "classes": classes, "pred": pred, "ref": ref, "conf": conf, "mismatches": mismatches}


## ---------------------------------------------------------------------------
## Output

def fmt(x, nd=3):
    if isinstance(x, float):
        return "nan" if math.isnan(x) else f"{x:.{nd}f}"
    return str(x)


def print_run(res, top):
    s = res["summary"]
    print(f"\n=== {s['run']} (n = {s['n']})")
    print(f"  valid answers: {s['n_valid']}   NoAnnotation: {s['n_no_annotation']}   "
          f"mean attempts: {fmt(s['mean_attempts'])}   samples needing >1 attempt: {s['n_more_than_one_attempt']}")
    print(f"  accuracy:   {fmt(s['accuracy'])}  (95% CI {fmt(s['accuracy_ci_low'])}-{fmt(s['accuracy_ci_high'])})")
    print(f"  accuracy on samples the reference does not label NA: {fmt(s['accuracy_excluding_NA'])}  (n = {s['n_excluding_NA']})")
    kci = "" if math.isnan(s["kappa_ci_low"]) else f"  (95% bootstrap CI {fmt(s['kappa_ci_low'])}-{fmt(s['kappa_ci_high'])})"
    print(f"  Cohen's kappa: {fmt(s['cohen_kappa'])}{kci}")
    bci = "" if math.isnan(s["balanced_accuracy_ci_low"]) else f"  (95% bootstrap CI {fmt(s['balanced_accuracy_ci_low'])}-{fmt(s['balanced_accuracy_ci_high'])})"
    print(f"  balanced accuracy (mean recall over categories): {fmt(s['balanced_accuracy'])}{bci}")
    print(f"  macro F1: {fmt(s['macro_F1'])}   weighted F1: {fmt(s['weighted_F1'])}")
    print(f"  NA: reference {s['reference_NA']}, model {s['predicted_NA']}, both {s['both_NA']}; "
          f"model labelled a reference-NA sample {s['model_labelled_reference_NA']}x; "
          f"model said NA for a reference-labelled sample {s['model_NA_on_reference_label']}x")
    print("  per class:")
    print(f"    {'class':15}{'n_ref':>7}{'n_pred':>7}{'TP':>6}{'FP':>6}{'FN':>6}{'prec':>7}{'recall':>7}{'F1':>7}")
    for c in res["per_class"]:
        print(f"    {c['class']:15}{c['n_reference']:>7}{c['n_predicted']:>7}{c['TP']:>6}{c['FP']:>6}{c['FN']:>6}"
              f"{fmt(c['precision'], 2):>7}{fmt(c['recall'], 2):>7}{fmt(c['F1'], 2):>7}")
    if res["bins"]:
        print("  agreement with reference by Confidence:")
        for b in res["bins"]:
            print(f"    [{b['confidence_from']:.2f}, {b['confidence_to']:.2f}{']' if b['confidence_to'] == 1.0 else ')'}"
                  f"  n = {b['n']:>6}  agreement = {fmt(b['agreement'], 2)}")
    off = Counter({k: v for k, v in res["confusion"].items() if k[0] != k[1]})
    if off:
        print("  most common mismatches (reference -> model): "
              + ", ".join(f"{a} -> {b} ({n})" for (a, b), n in off.most_common(top)))


def write_csv(path, rows, fields=None):
    if not rows:
        return
    fields = fields or list(rows[0].keys())
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: fmt(v, 6) if isinstance(v, float) else v for k, v in r.items()})


## ---------------------------------------------------------------------------

def main():
    p = argparse.ArgumentParser(description="Evaluate myLLannotator runs against reference labels and against each other.")
    p.add_argument("reference", help="CSV with the reference labels")
    p.add_argument("runs", nargs="+", help="one or more myLLannotator output CSVs")
    p.add_argument("--key", default="Annotation_Accession", help="column identifying each sample (default: Annotation_Accession)")
    p.add_argument("--ref-label", default="Annotation", help="label column in the reference CSV (default: Annotation)")
    p.add_argument("--pred-label", default="Annotation", help="label column in the run CSVs (default: Annotation)")
    p.add_argument("--na-label", default="NA", help="the category meaning 'not enough information' (default: NA)")
    p.add_argument("--bootstrap", type=int, default=1000, help="bootstrap resamples for the kappa CI; 0 to skip (default: 1000)")
    p.add_argument("--top", type=int, default=10, help="how many of the most common mismatches to print (default: 10)")
    p.add_argument("--out-dir", help="also write the results as CSV tables to this directory")
    p.add_argument("--genomes", default=QC_GENOMES, help="only use the genomes listed in this CSV (Annotation_Accession column); empty string for all (default: %(default)s)")
    args = p.parse_args()

    ref_rows, _ = read_labels(args.reference, args.key, args.ref_label)
    ref_rows = restrict(ref_rows, args.genomes, args.key)
    runs = {}
    run_fields = {}
    for path in args.runs:
        name = run_name(path)
        if name in runs:
            sys.exit(f"Two runs are both named '{name}'; give the files distinct names.")
        runs[name], run_fields[name] = read_labels(path, args.key, args.pred_label)

    ## Evaluate on the samples present in the reference and in every run, so
    ## that all runs are compared on exactly the same samples.
    keys = [k for k in ref_rows if all(k in r for r in runs.values())]
    print(f"Reference: {args.reference} ({len(ref_rows)} samples)")
    for name, rows in runs.items():
        print(f"Run {name}: {len(rows)} samples, {sum(k in ref_rows for k in rows)} also in the reference")
    print(f"Evaluating on the {len(keys)} samples present in the reference and in every run.")
    if not keys:
        sys.exit("No samples in common.")

    results = {name: evaluate_run(name, keys, ref_rows, rows, args) for name, rows in runs.items()}
    for res in results.values():
        print_run(res, args.top)

    ## ---- agreement between runs
    consistency = None
    across = None
    if len(runs) >= 2:
        names = list(runs)
        labels = [results[nm]["pred"] for nm in names]
        n = len(keys)
        per_sample = []
        n_changed = 0
        majority_correct = 0
        for i, k in enumerate(keys):
            counts = Counter(lab[i] for lab in labels)
            top_label, top_count = counts.most_common(1)[0]
            tied = sum(c == top_count for c in counts.values()) > 1
            changed = len(counts) > 1
            n_changed += changed
            majority_correct += (not tied) and top_label == results[names[0]]["ref"][i]
            per_sample.append({args.key: k, "reference": results[names[0]]["ref"][i],
                               **{nm: lab[i] for nm, lab in zip(names, labels)},
                               "majority": "tie" if tied else top_label,
                               "run_agreement": top_count / len(names)})
        consistency = per_sample
        pairwise = [(a, b, cohen_kappa(results[a]["pred"], results[b]["pred"]),
                     sum(x == y for x, y in zip(results[a]["pred"], results[b]["pred"])) / n)
                    for a, b in combinations(names, 2)]
        across = {
            "n_runs": len(names),
            "n": n,
            "fleiss_kappa": fleiss_kappa(labels),
            "n_samples_label_changed": n_changed,
            "fraction_samples_label_changed": n_changed / n,
            "majority_vote_accuracy": majority_correct / n,
        }
        for metric in ("accuracy", "cohen_kappa", "macro_F1", "accuracy_excluding_NA"):
            vals = [results[nm]["summary"][metric] for nm in names]
            mean = sum(vals) / len(vals)
            sd = math.sqrt(sum((v - mean) ** 2 for v in vals) / (len(vals) - 1))
            across[f"{metric}_mean"] = mean
            across[f"{metric}_sd"] = sd

        print(f"\n=== Agreement between the {len(names)} runs")
        print(f"  Fleiss' kappa: {fmt(across['fleiss_kappa'])}")
        print(f"  samples whose label differs between runs: {n_changed} ({fmt(100 * n_changed / n, 1)}%)")
        for a, b, kap, agree in pairwise:
            print(f"  {a} vs {b}: agreement {fmt(agree)}, Cohen's kappa {fmt(kap)}")
        for metric in ("accuracy", "cohen_kappa", "macro_F1", "accuracy_excluding_NA"):
            print(f"  {metric} across runs: mean {fmt(across[metric + '_mean'])}, SD {fmt(across[metric + '_sd'], 4)}")
        print(f"  accuracy of the majority-vote label (ties count as wrong): {fmt(across['majority_vote_accuracy'])}")

    ## ---- CSV tables
    if args.out_dir:
        os.makedirs(args.out_dir, exist_ok=True)
        write_csv(os.path.join(args.out_dir, "summary.csv"), [r["summary"] for r in results.values()],
                  fields=list(dict.fromkeys(f for r in results.values() for f in r["summary"])))
        write_csv(os.path.join(args.out_dir, "per_class.csv"),
                  [{"run": nm, **c} for nm, r in results.items() for c in r["per_class"]])
        write_csv(os.path.join(args.out_dir, "confidence_bins.csv"),
                  [b for r in results.values() for b in r["bins"]])
        for nm, r in results.items():
            ## confusion matrix: rows = reference, columns = model
            cols = r["classes"] + ([NO_ANNOTATION] if any(p == NO_ANNOTATION for p in r["pred"]) else [])
            rows_ = sorted(set(r["ref"]))
            write_csv(os.path.join(args.out_dir, f"confusion_{nm}.csv"),
                      [{"reference \\ model": a, **{b: r["confusion"].get((a, b), 0) for b in cols}} for a in rows_])
            ## every mismatch, with the input columns, for error analysis
            extra = [c for c in ("Confidence", "Attempts") if c in run_fields[nm]]
            in_cols = [c for c in run_fields[nm] if c not in (args.pred_label, "Attempts", "Status", "Confidence")]
            write_csv(os.path.join(args.out_dir, f"mismatches_{nm}.csv"),
                      [{**{c: runs[nm][k][c] for c in in_cols}, "reference": ref_rows[k][args.ref_label],
                        "model": runs[nm][k][args.pred_label], **{c: runs[nm][k][c] for c in extra}}
                       for k in r["mismatches"]],
                      fields=in_cols + ["reference", "model"] + extra)
        if across:
            write_csv(os.path.join(args.out_dir, "across_runs.csv"), [across])
            write_csv(os.path.join(args.out_dir, "per_sample_consistency.csv"), consistency)
        print(f"\nTables written to {args.out_dir}/")


if __name__ == "__main__":
    main()
