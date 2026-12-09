#!/usr/bin/env bash
#
# run_seeds.sh: annotate the genomes from Maddamsetti et al. 2024 with
# myLLannotator on this computer, once per seed and repeat, then compare the
# runs with the rules-based labels and with each other.
#
# Run from the repository root. The defaults are the paper's main run:
# temperature 0, done twice with the same settings, to check that the labels
# are exactly reproducible:
#     bash paper/bash/run_seeds.sh
# The sensitivity analysis samples at temperature 0.8 with three seeds:
#     TEMPERATURE=0.8 SEEDS="1 2 3" REPEATS=1 bash paper/bash/run_seeds.sh
#
# Other settings can be overridden with environment variables too, e.g. MODEL.
# paper/bash/run_seeds_amarel.sh does the same on the Amarel cluster, with the
# runs in parallel on GPUs.
#
# Each llama3.2 run over all 25,221 genomes takes about 2 hours on an Apple M4
# laptop with 16 GB of RAM. A run whose output and run-metadata files already
# exist is skipped, so the script can be restarted after an interruption
# (delete a run's files to redo it).

set -euo pipefail

CONFIG="${CONFIG:-paper/prompts/environment_annotation_main_prompt.yaml}"
INPUT="${INPUT:-data/Maddamsetti2024/gbk-annotation-table.csv}"
## Reference labels: the rules-based annotation of Maddamsetti et al. 2024, with
## "Human-impacted" renamed to "Anthropogenic" (made by paper/make_reference_labels.py).
REFERENCE="${REFERENCE-data/maddamsetti2024-reference-labels.csv}"   # REFERENCE="" skips the evaluation (e.g. no reference labels)
MODEL="${MODEL:-llama3.2:3b}"
## All sampling settings are passed explicitly, so they are recorded in each
## run's metadata and cannot change with the Ollama version or the model.
TEMPERATURE="${TEMPERATURE:-0}" # 0: always the most likely answer (the seed then has no effect)
TOP_K="${TOP_K:-40}"           # Ollama's default
TOP_P="${TOP_P:-0.9}"          # Ollama's default
SEEDS="${SEEDS:-1}"            # one run per seed ...
REPEATS="${REPEATS:-2}"        # ... done this many times with identical settings
NUM_CTX="${NUM_CTX:-4096}"     # context window in tokens; fixed so it is the same on every machine
NUM_THREAD="${NUM_THREAD:-}"   # CPU threads for Ollama; empty = Ollama's default (all cores)
OUT="${OUT:-results}"
EXTRA_ARGS="${EXTRA_ARGS:-}"   # e.g. EXTRA_ARGS="--structured"

for f in "$CONFIG" "$INPUT" ${REFERENCE:+"$REFERENCE"}; do
    [[ -f "$f" ]] || { echo "Not found: $f (run this script from the repository root)" >&2; exit 1; }
done
command -v myllannotator >/dev/null || { echo "myllannotator is not installed or not on PATH" >&2; exit 1; }

## Keep the Mac awake during long runs (no-op on other systems).
KEEP_AWAKE=()
command -v caffeinate >/dev/null && KEEP_AWAKE=(caffeinate -i)

mkdir -p "$OUT"
MODEL_TAG="${MODEL//:/_}"                 # "llama3.2:3b" -> "llama3.2_3b" for file names
LABEL="${MODEL_TAG}_temp${TEMPERATURE}"   # e.g. llama3.2_3b_temp0
run_file() { echo "$OUT/${LABEL}_seed$1_rep$2.csv"; }
RUNS=()

for seed in $SEEDS; do
    for r in $(seq 1 "$REPEATS"); do
        run=$(run_file "$seed" "$r")
        RUNS+=("$run")
        if [[ -f "$run" && -f "$run.run.json" ]]; then
            echo "== seed $seed, repeat $r: $run already exists, skipping"
            continue
        fi
        echo "== seed $seed, repeat $r (temperature $TEMPERATURE): annotating $INPUT -> $run"
        # shellcheck disable=SC2086  # EXTRA_ARGS is deliberately split into words
        "${KEEP_AWAKE[@]}" myllannotator "$CONFIG" "$INPUT" "$run" \
            --model-name "$MODEL" --seed "$seed" \
            --temperature "$TEMPERATURE" --top-k "$TOP_K" --top-p "$TOP_P" \
            --num-ctx "$NUM_CTX" ${NUM_THREAD:+--num-thread "$NUM_THREAD"} \
            --logprobs --silent $EXTRA_ARGS
    done
done

if [[ -z "$REFERENCE" ]]; then
    echo "== No REFERENCE: skipping the evaluation"
    exit 0
fi
report="$OUT/evaluation_${LABEL}.txt"
echo "== comparing ${#RUNS[@]} runs with $REFERENCE"
python paper/evaluate.py "$REFERENCE" "${RUNS[@]}" --out-dir "$OUT/evaluation_${LABEL}" | tee "$report"

## Repeated runs (same seed and settings) should be identical.
if (( REPEATS > 1 )); then
    echo -e "\n=== Are repeated runs identical? (each repeat vs repeat 1 of the same seed)" | tee -a "$report"
    for seed in $SEEDS; do
        for r in $(seq 2 "$REPEATS"); do
            python paper/check_identical.py "$(run_file "$seed" 1)" "$(run_file "$seed" "$r")" | tee -a "$report" || true
        done
    done
fi
