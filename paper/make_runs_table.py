#!/usr/bin/env python
"""
make_runs_table.py: one CSV row per myLLannotator run, with the exact command,
every setting, the software/model versions, timing, and all evaluation metrics.

Usage (from the repository root):
    python paper/make_runs_table.py RUNS_ROOT OUTPUT.csv [--reference REF.csv] [--bootstrap N]

It finds every run under RUNS_ROOT by its <output>.run.json metadata file (so a
run that did not finish, and has no metadata file, is not listed). For each run:

- run settings and provenance, read from the run metadata: the exact command
  (myllannotator plus all its arguments), config and input files with their
  SHA-256 hashes, model tag, digest, size and quantization, Ollama and Python
  versions, temperature, seed, top-k, top-p, context window, threads,
  structured mode, run time, speed, memory, attempts and invalid answers;
- where it ran: the host and GPU, from the SLURM job log when there is one;
- for the environment annotation (input data/Maddamsetti2024/gbk-annotation-table.csv):
  agreement with the reference labels with a 95% Wilson interval, agreement
  on the genomes the reference does not label NA (a model NA there counts as a
  disagreement), balanced accuracy (mean recall over categories) and Cohen's
  kappa, each with a 95% bootstrap interval, macro and weighted F1, and NA handling; for each category (NA first), the one-vs-rest confusion
  counts TP, FP, FN and TN with precision, recall and F1; and agreement with
  the main run
  (llama3.2:3b, main prompt, temperature 0, seed 1, repeat 1);
  For NA, "positive" means "assigned NA": TP = both say NA, FP = the model
  says NA where the reference has a category, FN = the reference says NA where
  the model gave a category, TN = neither says NA. For any other category C:
  TP = both say C, FP = the model says C and the reference does not, FN = the
  reference says C and the model does not, TN = neither says C. Across
  categories, every mismatch is one FP (for the model's label) and one FN (for
  the reference's label), except NoAnnotation (no valid answer), which is an FN
  for the reference's label but no category's FP;
  The full confusion matrix of each environment run (rows: reference label,
  columns: model label, including NoAnnotation when it occurs) is written to
  confusion_matrices/ next to OUTPUT.csv, one CSV per run;
- for the lifestyle annotation (no reference labels): the share of each label,
  and agreement with the lifestyle main-prompt run on all 25,221 genomes
  (input data/lifestyle-annotation-input-all-genomes.csv). Runs on the
  earlier 18,938-genome input (File S3 only) are listed as task
  "lifestyle_FileS3_input".

All metrics are computed on the genomes that passed the quality control of
Maddamsetti et al. 2024 (data/qc-passed-genomes.csv, made by
paper/make_qc_genome_list.py; --genomes "" uses every genome). The run
statistics (n_genomes, n_valid, timing) describe the whole run.

The reference defaults to data/maddamsetti2024-reference-labels.csv: the
rules-based labels of Maddamsetti et al. 2024 (made by paper/make_reference_labels.py).
"""

import argparse
import csv
import glob
import json
import os
import re
import shlex
import sys
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from evaluate import QC_GENOMES, balanced_accuracy, bootstrap_cis, cohen_kappa, nanmean, per_class, read_labels, restrict, wilson_ci  # noqa: E402

ENV_INPUT = "gbk-annotation-table.csv"
LIFE_INPUT = "lifestyle-annotation-input-all-genomes.csv"
LIFE_INPUT_FILE_S3 = "lifestyle-annotation-input.csv"   # earlier runs on the File S3 genomes only
ENV_CATS = ["Agriculture", "Animals", "Anthropogenic", "Food", "Freshwater", "Humans", "Livestock",
            "Marine", "NA", "Plants", "Sediment", "Soil", "Terrestrial"]
LIFE_CATS = ["Pathogen", "Commensal", "Environmental", "Endosymbiont", "NA"]


def argv_value(argv, flag):
    return argv[argv.index(flag) + 1] if flag in argv else ""


def slurm_info(out_path):
    """Host, GPU and SLURM job id from the job log that wrote out_path (latest attempt)."""
    logs = glob.glob(os.path.join(os.path.dirname(out_path), "logs", "*.out"))
    found = None
    for log in logs:
        try:
            text = open(log, errors="replace").read(4000)
        except OSError:
            continue
        if f"-> {out_path}" in text:
            m = re.search(r"_(\d+)\.out$", log)
            job = int(m.group(1)) if m else -1
            if found is None or job > found[0]:
                host = re.search(r" on ([^:\s]+):", text)
                gpu = re.search(r"\n([^,\n]+), (\d+) MiB", text)   # nvidia-smi: "<name>, <memory> MiB"
                found = (job, host.group(1) if host else "", f"{gpu.group(1)} ({int(gpu.group(2)) // 1024} GB)" if gpu else "none (CPU)")
    return found or (None, "", "")


def load(path):
    with open(path, newline="") as f:
        return {r["Annotation_Accession"]: r for r in csv.DictReader(f)}


def fmt(x, nd=4):
    if x is None:
        return ""
    if isinstance(x, float):
        return "" if x != x else f"{x:.{nd}f}"
    return x


def main():
    p = argparse.ArgumentParser(description="Table of all myLLannotator runs with settings and metrics.")
    p.add_argument("runs_root", help="folder searched (recursively) for <output>.run.json files")
    p.add_argument("output", help="CSV file to write")
    p.add_argument("--reference", default="data/maddamsetti2024-reference-labels.csv",
                   help="reference labels for the environment annotation (default: %(default)s)")
    p.add_argument("--genomes", default=QC_GENOMES, help="only use the genomes listed in this CSV (Annotation_Accession column); empty string for all (default: %(default)s)")
    p.add_argument("--bootstrap", type=int, default=1000, help="bootstrap resamples for the kappa CI (default: 1000; 0 skips)")
    args = p.parse_args()

    metas = sorted(glob.glob(os.path.join(args.runs_root, "**", "*.csv.run.json"), recursive=True))
    if not metas:
        sys.exit(f"No *.run.json files under {args.runs_root}")
    ref, _ = read_labels(args.reference, "Annotation_Accession", "Annotation")
    ref = restrict(ref, args.genomes)
    ref_lab = {k: r["Annotation"] for k, r in ref.items()}

    runs = []
    for mpath in metas:
        meta = json.load(open(mpath))
        out = mpath[:-len(".run.json")]
        argv = meta["argv"]
        runs.append({"meta": meta, "out": out, "argv": argv, "config": argv[1], "input": argv[2],
                     "labels": {k: r["Annotation"] for k, r in restrict(load(out), args.genomes).items()}})

    def is_main(r, input_name, config_name):
        g = r["meta"]["generation"]
        return (os.path.basename(r["input"]) == input_name and os.path.basename(r["config"]) == config_name
                and r["meta"]["model"].get("resolved_name") == "llama3.2:3b" and g["options_sent"].get("temperature") == 0
                and g["seed"] == 1 and not g["structured_output"] and r["out"].endswith("_rep1.csv"))
    env_main = next((r for r in runs if is_main(r, ENV_INPUT, "environment_annotation_main_prompt.yaml")), None)
    life_main = next((r for r in runs if is_main(r, LIFE_INPUT, "lifestyle_annotation_main_prompt.yaml")), None)

    cm_dir = os.path.join(os.path.dirname(os.path.abspath(args.output)), "confusion_matrices")
    rows = []
    for r in runs:
        meta, argv, g, res, mod = r["meta"], r["argv"], r["meta"]["generation"], r["meta"]["results"], r["meta"]["model"]
        opts = g["options_sent"]
        job, host, gpu = slurm_info(r["out"])
        task = ("environment" if os.path.basename(r["input"]) == ENV_INPUT
                else "lifestyle" if os.path.basename(r["input"]) == LIFE_INPUT
                else "lifestyle_FileS3_input" if os.path.basename(r["input"]) == LIFE_INPUT_FILE_S3 else "other")
        rep = re.search(r"_rep(\d+)\.csv$", r["out"])
        row = {
            "task": task,
            "prompt_config": r["config"],
            "model": mod.get("resolved_name", mod.get("requested_name")),
            "temperature": opts.get("temperature", ""),
            "seed": g["seed"],
            "repeat": rep.group(1) if rep else "",
            "top_k": opts.get("top_k", ""),
            "top_p": opts.get("top_p", ""),
            "num_ctx": opts.get("num_ctx", ""),
            "num_thread": opts.get("num_thread", ""),
            "structured": g["structured_output"],
            "logprobs": g["logprobs"],
            "max_tries": g["max_tries"],
            "command": "myllannotator " + shlex.join(argv[1:]),
            "input_file": r["input"],
            "output_file": r["out"],
            "config_sha256": meta["files_sha256"]["config"],
            "input_sha256": meta["files_sha256"]["input_csv"],
            "model_digest": mod.get("digest", ""),
            "model_parameters": mod.get("parameter_size", ""),
            "model_quantization": mod.get("quantization_level", ""),
            "ollama_version": meta.get("ollama_server_version", ""),
            "ollama_python_version": meta.get("ollama_python_version", ""),
            "myllannotator_version": meta.get("myllannotator_version", ""),
            "python_version": meta.get("python_version", ""),
            "platform": meta.get("platform", ""),
            "host": host,
            "gpu": gpu,
            "slurm_job": job or "",
            "start_time_utc": meta.get("start_time_utc", ""),
            "wall_minutes": fmt(res["wall_seconds"] / 60, 1),
            "genomes_per_second": fmt(res["rows_per_second"], 2),
            "n_genomes": res["n_rows"],
            "n_valid": res["n_valid"],
            "n_invalid": res["n_invalid"],
            "mean_attempts": fmt(res["mean_attempts"]),
            "model_memory_gb": fmt((res.get("ollama_server_loaded_model_memory") or {}).get("size_bytes", float("nan")) / 1e9, 2),
        }
        lab = r["labels"]
        row["genomes_filter"] = args.genomes
        row["n_genomes_evaluated"] = sum(k in ref_lab for k in lab) if task == "environment" else len(lab)
        if task == "environment":
            keys = [k for k in ref_lab if k in lab]
            t = [ref_lab[k] for k in keys]
            q = [lab[k] for k in keys]
            n = len(keys)
            c = sum(a == b for a, b in zip(t, q))
            lo, hi = wilson_ci(c, n)
            ## genomes the reference labels with a category (treated as the truth, so
            ## the model's NA for such a genome counts as a disagreement)
            ex = [(a, b) for a, b in zip(t, q) if a != "NA"]
            pc = {x["class"]: x for x in per_class(t, q, ENV_CATS)}
            real = [x for x in pc.values() if x["n_reference"]]
            cis = bootstrap_cis(t, q, args.bootstrap, {"kappa": cohen_kappa, "balanced_accuracy": balanced_accuracy})
            k_lo, k_hi = cis["kappa"]
            rna = sum(a == "NA" for a in t)
            qna = sum(b == "NA" for b in q)
            both = sum(a == "NA" and b == "NA" for a, b in zip(t, q))
            row.update({
                "reference": args.reference,
                "agreement": fmt(c / n), "agreement_ci_low": fmt(lo), "agreement_ci_high": fmt(hi),
                "agreement_excluding_NA": fmt(sum(a == b for a, b in ex) / len(ex)), "n_excluding_NA": len(ex),
                "balanced_accuracy": fmt(balanced_accuracy(t, q)),
                "balanced_accuracy_ci_low": fmt(cis["balanced_accuracy"][0]),
                "balanced_accuracy_ci_high": fmt(cis["balanced_accuracy"][1]),
                "cohen_kappa": fmt(cohen_kappa(t, q)), "kappa_ci_low": fmt(k_lo), "kappa_ci_high": fmt(k_hi),
                "macro_F1": fmt(nanmean([x["F1"] for x in real])),
                "weighted_F1": fmt(sum(x["F1"] * x["n_reference"] for x in real) / sum(x["n_reference"] for x in real)),
                "reference_NA": rna, "model_NA": qna, "both_NA": both,
                "model_labelled_reference_NA": rna - both, "model_NA_on_reference_label": qna - both,
            })
            row["n_correct"] = c
            row["n_mismatched"] = n - c
            ## full confusion matrix of this run, one CSV per run
            os.makedirs(cm_dir, exist_ok=True)
            cm = Counter(zip(t, q))
            cols = ENV_CATS + (["NoAnnotation"] if "NoAnnotation" in q else [])
            cm_name = "_".join([os.path.basename(r["config"]).replace(".yaml", ""), mod.get("resolved_name", "model").replace(":", "_"),
                                f"temp{opts.get('temperature', '')}", f"seed{g['seed']}", f"rep{rep.group(1) if rep else ''}"]
                               + (["structured"] if g["structured_output"] else [])) + ".csv"
            with open(os.path.join(cm_dir, cm_name), "w", newline="") as fh:
                w = csv.writer(fh)
                w.writerow(["reference \\ model"] + cols)
                for a in ENV_CATS:
                    w.writerow([a] + [cm.get((a, b), 0) for b in cols])
            row["confusion_matrix_file"] = os.path.join("confusion_matrices", cm_name)
            ## one-vs-rest confusion counts per category, NA first
            for cat in ["NA"] + [x for x in ENV_CATS if x != "NA"]:
                x = pc[cat]
                for m in ("TP", "FP", "FN", "TN"):
                    row[f"{cat}_{m}"] = x[m]
                row[f"{cat}_precision"] = fmt(x["precision"])
                row[f"{cat}_recall"] = fmt(x["recall"])
                row[f"{cat}_F1"] = fmt(x["F1"])
            if env_main:
                m = [env_main["labels"][k] for k in keys]
                row["agreement_with_main_run"] = fmt(sum(a == b for a, b in zip(m, q)) / n)
                row["kappa_with_main_run"] = fmt(cohen_kappa(m, q))
        elif task in ("lifestyle", "lifestyle_FileS3_input"):
            cnt = Counter(lab.values())
            for cat in LIFE_CATS:
                row[f"share_{cat}"] = fmt(cnt[cat] / len(lab))
            if life_main:
                keys = list(lab)
                m = [life_main["labels"][k] for k in keys]
                q = [lab[k] for k in keys]
                row["agreement_with_main_run"] = fmt(sum(a == b for a, b in zip(m, q)) / len(keys))
                row["kappa_with_main_run"] = fmt(cohen_kappa(m, q))
        rows.append(row)
        print(f"{task:12} {row['model']:12} {os.path.basename(r['config']):52} temp {row['temperature']} seed {row['seed']} "
              f"rep {row['repeat']}  agreement {row.get('agreement', '-')}", file=sys.stderr)

    order = {"environment": 0, "lifestyle": 1, "lifestyle_FileS3_input": 2, "other": 3}
    rows.sort(key=lambda x: (order[x["task"]], x["model"] != "llama3.2:3b", x["model"], x["prompt_config"],
                             float(x["temperature"] or 0), str(x["structured"]), x["seed"], x["repeat"]))
    fields = list(dict.fromkeys(f for row in rows for f in row))
    with open(args.output, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)
    print(f"Wrote {len(rows)} runs to {args.output}", file=sys.stderr)


if __name__ == "__main__":
    main()
