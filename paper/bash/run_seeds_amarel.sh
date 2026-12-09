#!/usr/bin/env bash
#
# run_seeds_amarel.sh: the Amarel (Rutgers HPC, SLURM) version of run_seeds.sh.
# Annotates the genomes from Maddamsetti et al. 2024 with myLLannotator, once
# per seed and repeat, then compares the runs with the rules-based labels and
# with each other.
#
# The defaults are the paper's main run: temperature 0, done twice with the
# same settings, to check that the labels are exactly reproducible:
#     bash paper/bash/run_seeds_amarel.sh
# The sensitivity analysis samples at temperature 0.8 with three seeds:
#     TEMPERATURE=0.8 SEEDS="1 2 3" REPEATS=1 bash paper/bash/run_seeds_amarel.sh
#
# Run it from the root of a copy of this repository on Amarel (with data/ in
# it), on a node where you can submit jobs:
#     bash paper/bash/run_seeds_amarel.sh
#
# It submits three chained SLURM jobs and returns:
#   1. setup (CPU, once): downloads Ollama, creates a Python environment with
#      myllannotator installed from this checkout, and downloads the model.
#      Skipped when already done.
#   2. annotate (GPU job array, one task per run, all in parallel): each task
#      starts its own Ollama server, on its own GPU, and annotates.
#   3. evaluate (CPU): runs paper/evaluate.py on all the runs, and checks
#      whether repeated runs (same seed and settings) are identical.
#
# Ollama is not installed on Amarel, so setup downloads the official Linux
# release of a pinned version from GitHub (github.com/ollama/ollama/releases;
# 1.65 GB for 0.40.19, including its CUDA libraries) and unpacks it. Ollama,
# the Python environment and the model are kept in $CACHE (default:
# ./amarel_cache, about 6 GB) and reused by later runs.
#
# Settings can be overridden with environment variables, as in run_seeds.sh
# (MODEL, TEMPERATURE, SEEDS, REPEATS, ...), plus the SLURM settings below
# (PARTITION, GRES, TIME, ...).
#
# A run whose output and run-metadata files already exist is skipped, so the
# script can be re-submitted after a failure (delete a run's files to redo it).

set -euo pipefail

## ---- same settings as run_seeds.sh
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
OUT="${OUT:-results}"
EXTRA_ARGS="${EXTRA_ARGS:-}"   # e.g. EXTRA_ARGS="--structured"

## ---- Amarel settings
OLLAMA_VERSION="${OLLAMA_VERSION:-0.40.19}"   # pin the Ollama version, for reproducibility
CACHE="${CACHE:-$PWD/amarel_cache}"          # Ollama, Python env and models
PARTITION="${PARTITION:-gpu}"                 # partition for the annotation jobs
GRES="${GRES-gpu:1}"                          # unset: 1 GPU; set GRES="" to run on CPU only
CPUS="${CPUS:-4}"                             # also passed to Ollama as --num-thread (it would otherwise use every core on the node)
MEM="${MEM:-16G}"
TIME="${TIME:-04:00:00}"                      # per run (about 1 h for 25,221 genomes on an L40S)
CPU_PARTITION="${CPU_PARTITION:-main}"        # partition for the setup and evaluation jobs
SETUP_TIME="${SETUP_TIME:-12:00:00}"          # downloads from Amarel nodes run at only ~10 MB/min
PYTHON_BASE="${PYTHON_BASE:-$(command -v python3 || true)}"  # Python >= 3.10 used to create the env
ZSTD="${ZSTD:-$(command -v zstd || true)}"    # needed once, to unpack the Ollama release

MODEL_TAG="${MODEL//:/_}"   # "llama3.2:3b" -> "llama3.2_3b" for file names
OLLAMA_DIR="$CACHE/ollama_${OLLAMA_VERSION}"
OLLAMA_BIN="$OLLAMA_DIR/bin/ollama"
OLLAMA_URL="https://github.com/ollama/ollama/releases/download/v${OLLAMA_VERSION}/ollama-linux-amd64.tar.zst"
VENV="$CACHE/venv"
MODELS_DIR="$CACHE/ollama_models"
SETUP_DONE="$CACHE/.setup_done_${OLLAMA_VERSION}_${MODEL_TAG}"
LOGS="$OUT/logs"
LABEL="${MODEL_TAG}_temp${TEMPERATURE}"   # e.g. llama3.2_3b_temp0

## The runs, one "seed repeat" pair per line; run i is SLURM array task i.
run_list() { for s in $SEEDS; do for r in $(seq 1 "$REPEATS"); do echo "$s $r"; done; done; }
run_file() { echo "$OUT/${LABEL}_seed$1_rep$2.csv"; }


## Start an Ollama server in the background, on a port of its own (several
## jobs may share a node). It uses the GPU that SLURM gave the job, if any. Sets OLLAMA_HOST, which both the
## ollama CLI and myllannotator use to find the server.
start_ollama() {
    local port=$(( 20000 + ${SLURM_JOB_ID:-$$} % 20000 ))
    export OLLAMA_HOST="127.0.0.1:$port"
    export OLLAMA_MODELS="$MODELS_DIR"
    local log="$LOGS/ollama_${SLURM_JOB_ID:-local}_${SLURM_ARRAY_TASK_ID:-0}.log"
    "$OLLAMA_BIN" serve > "$log" 2>&1 &
    OLLAMA_PID=$!
    trap 'kill "$OLLAMA_PID" 2>/dev/null || true' EXIT
    for _ in $(seq 1 90); do
        if curl -sf "http://$OLLAMA_HOST/api/version" > /dev/null; then
            echo "Ollama $(curl -s "http://$OLLAMA_HOST/api/version") running at $OLLAMA_HOST (log: $log)"
            return 0
        fi
        kill -0 "$OLLAMA_PID" 2>/dev/null || { echo "Ollama server exited; see $log" >&2; exit 1; }
        sleep 2
    done
    echo "Ollama server did not start within 3 minutes; see $log" >&2
    exit 1
}


case "${1:-submit}" in

## ---------------------------------------------------------------------------
submit)
    for f in "$CONFIG" "$INPUT" ${REFERENCE:+"$REFERENCE"} paper/evaluate.py pyproject.toml; do
        [[ -f "$f" ]] || { echo "Not found: $f (run this script from the repository root)" >&2; exit 1; }
    done
    command -v sbatch > /dev/null || { echo "sbatch not found: run this on Amarel" >&2; exit 1; }
    for seed in $SEEDS; do
        [[ "$seed" =~ ^[0-9]+$ ]] || { echo "Seeds must be non-negative integers (got '$seed')" >&2; exit 1; }
    done
    [[ "$REPEATS" =~ ^[1-9][0-9]*$ ]] || { echo "REPEATS must be a positive integer (got '$REPEATS')" >&2; exit 1; }
    if [[ ! -x "$VENV/bin/python" ]]; then
        [[ -n "$PYTHON_BASE" ]] && "$PYTHON_BASE" -c 'import sys; sys.exit(sys.version_info < (3, 10))' \
            || { echo "Need Python >= 3.10 to create the environment; set PYTHON_BASE=/path/to/python3" >&2; exit 1; }
    fi
    if [[ ! -x "$OLLAMA_BIN" && -z "$ZSTD" ]]; then
        echo "zstd is needed to unpack Ollama; put it on your PATH or set ZSTD=/path/to/zstd" >&2; exit 1
    fi
    mkdir -p "$LOGS" "$CACHE"
    export CONFIG INPUT REFERENCE MODEL SEEDS REPEATS TEMPERATURE TOP_K TOP_P NUM_CTX OUT EXTRA_ARGS \
           OLLAMA_VERSION CACHE PARTITION GRES CPUS MEM TIME CPU_PARTITION SETUP_TIME PYTHON_BASE ZSTD

    ## 1. setup
    dep=()
    if [[ -f "$SETUP_DONE" && -x "$OLLAMA_BIN" && -x "$VENV/bin/myllannotator" ]]; then
        echo "Setup already done ($SETUP_DONE)"
    else
        setup_jid=$(sbatch --parsable --job-name=myllann_setup --partition="$CPU_PARTITION" \
            --cpus-per-task=4 --mem=16G --time="$SETUP_TIME" \
            --output="$LOGS/%x_%j.out" "$0" setup)
        echo "Submitted setup job $setup_jid"
        dep=(--dependency="afterok:$setup_jid")
    fi

    ## 2. one annotation task per run that still needs doing, all in parallel.
    todo=()
    i=0
    while read -r seed r; do
        i=$((i + 1))
        run=$(run_file "$seed" "$r")
        if [[ -f "$run" && -f "$run.run.json" ]]; then
            echo "run $i (seed $seed, repeat $r): $run already exists, skipping"
        else
            todo+=("$i")
            echo "run $i: seed $seed, repeat $r -> $run"
        fi
    done < <(run_list)
    if (( ${#todo[@]} )); then
        gres=()
        [[ -n "$GRES" ]] && gres=(--gres="$GRES")
        array_jid=$(sbatch --parsable --job-name="myllann_${LABEL}" "${dep[@]}" \
            --partition="$PARTITION" "${gres[@]}" --cpus-per-task="$CPUS" --mem="$MEM" --time="$TIME" \
            --array="$(IFS=,; echo "${todo[*]}")" \
            --output="$LOGS/%x_run%a_%A.out" "$0" annotate)
        echo "Submitted annotation job array $array_jid (temperature $TEMPERATURE) for runs: ${todo[*]}"
        dep=(--dependency="afterok:$array_jid")
    fi

    ## 3. evaluation, once every run has finished successfully
    if [[ -z "$REFERENCE" ]]; then
        echo "No REFERENCE: skipping the evaluation job"
        echo
        echo "Check progress with:  squeue -u $USER"
        echo "Logs:                 $LOGS/"
        exit 0
    fi
    eval_jid=$(sbatch --parsable --job-name="myllann_evaluate_${LABEL}" "${dep[@]}" --partition="$CPU_PARTITION" \
        --cpus-per-task=1 --mem=4G --time=01:00:00 \
        --output="$LOGS/%x_%j.out" "$0" evaluate)
    echo "Submitted evaluation job $eval_jid"
    echo
    echo "Check progress with:  squeue -u $USER"
    echo "Logs:                 $LOGS/"
    echo "Final report:         $OUT/evaluation_${LABEL}.txt"
    ;;

## ---------------------------------------------------------------------------
setup)
    mkdir -p "$CACHE" "$MODELS_DIR" "$LOGS"
    if [[ ! -x "$OLLAMA_BIN" ]]; then
        ## Use a copy of the release placed in $CACHE by hand if there is one
        ## (downloads from Amarel nodes are slow); otherwise download it.
        tarball="$CACHE/ollama_${OLLAMA_VERSION}.tar.zst"
        if [[ -f "$tarball" ]]; then
            echo "Using $tarball"
        else
            echo "Downloading Ollama $OLLAMA_VERSION from $OLLAMA_URL"
            curl -fL --retry 3 -C - --progress-bar -o "$tarball.part" "$OLLAMA_URL"   # -C -: resume a partial download
            mv "$tarball.part" "$tarball"
        fi
        rm -rf "$OLLAMA_DIR.part"
        mkdir -p "$OLLAMA_DIR.part"
        "$ZSTD" -dc "$tarball" | tar -x -C "$OLLAMA_DIR.part"
        mv "$OLLAMA_DIR.part" "$OLLAMA_DIR"   # only now does $OLLAMA_BIN exist, so a failed unpack is redone
    fi
    "$OLLAMA_BIN" --version
    if [[ ! -x "$VENV/bin/myllannotator" ]]; then
        echo "Creating the Python environment $VENV with $PYTHON_BASE"
        "$PYTHON_BASE" -m venv "$VENV"
        "$VENV/bin/pip" install --quiet --upgrade pip
        "$VENV/bin/pip" install --quiet -e .   # editable: picks up later changes to this checkout
    fi
    "$VENV/bin/myllannotator" --help > /dev/null
    start_ollama
    ## Skip the download if the model is already there (for example, copied
    ## from another computer), so the exact copy is kept even if a newer
    ## version has since been published under the same tag.
    if "$OLLAMA_BIN" show "$MODEL" > /dev/null 2>&1; then
        echo "Model $MODEL is already in $MODELS_DIR"
    else
        echo "Downloading the model $MODEL to $MODELS_DIR"
        "$OLLAMA_BIN" pull "$MODEL"
    fi
    "$OLLAMA_BIN" list
    touch "$SETUP_DONE"
    echo "Setup done."
    ;;

## ---------------------------------------------------------------------------
annotate)
    task="${SLURM_ARRAY_TASK_ID:?annotate must run as a SLURM array task}"
    read -r seed r < <(run_list | sed -n "${task}p")
    run=$(run_file "$seed" "$r")
    echo "run $task (temperature $TEMPERATURE, seed $seed, repeat $r) on $(hostname): annotating $INPUT -> $run"
    command -v nvidia-smi > /dev/null && nvidia-smi --query-gpu=name,memory.total --format=csv,noheader
    start_ollama
    # shellcheck disable=SC2086  # EXTRA_ARGS is deliberately split into words
    "$VENV/bin/myllannotator" "$CONFIG" "$INPUT" "$run" \
        --model-name "$MODEL" --seed "$seed" \
        --temperature "$TEMPERATURE" --top-k "$TOP_K" --top-p "$TOP_P" \
        --num-ctx "$NUM_CTX" --num-thread "${SLURM_CPUS_PER_TASK:-$CPUS}" \
        --logprobs --silent $EXTRA_ARGS
    echo "run $task done."
    ;;

## ---------------------------------------------------------------------------
evaluate)
    runs=()
    while read -r seed r; do runs+=("$(run_file "$seed" "$r")"); done < <(run_list)
    ## The shared filesystem can briefly show a node an incomplete copy of a file
    ## just written on another node, so wait until every run has all the rows.
    want=$(( $(wc -l < "$INPUT") ))
    for run in "${runs[@]}"; do
        for _ in $(seq 1 30); do
            [[ -f "$run" && $(wc -l < "$run") -ge $want ]] && break
            sleep 10
        done
        [[ -f "$run" && $(wc -l < "$run") -ge $want ]] \
            || { echo "$run has fewer rows than $INPUT; not evaluating" >&2; exit 1; }
    done
    report="$OUT/evaluation_${LABEL}.txt"
    "$VENV/bin/python" paper/evaluate.py "$REFERENCE" "${runs[@]}" \
        --out-dir "$OUT/evaluation_${LABEL}" | tee "$report"
    ## Repeated runs (same seed and settings) should be identical: compare
    ## each repeat with repeat 1, column by column.
    if (( REPEATS > 1 )); then
        echo -e "\n=== Are repeated runs identical? (each repeat vs repeat 1 of the same seed)" | tee -a "$report"
        for seed in $SEEDS; do
            for r in $(seq 2 "$REPEATS"); do
                "$VENV/bin/python" paper/check_identical.py "$(run_file "$seed" 1)" "$(run_file "$seed" "$r")" \
                    | tee -a "$report" || true
            done
        done
    fi
    ;;

*)
    echo "Usage: bash $0    (submits the jobs; the other modes are used by the jobs themselves)" >&2
    exit 1
    ;;
esac
