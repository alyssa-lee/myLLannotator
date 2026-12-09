# Running the paper's annotations on the Amarel cluster

`bash/run_seeds_amarel.sh` is the version of `bash/run_seeds.sh` for the Rutgers Amarel cluster (SLURM). It annotates the genomes from Maddamsetti et al. 2024 once per seed and repeat, with each run as its own GPU job (all in parallel), and then compares the runs with the rules-based labels and with each other using `evaluate.py`. See [DETAILS.md](../DETAILS.md) for `run_seeds.sh`, `evaluate.py` and the sampling settings.

## How to run

From the root of a copy of this repository on Amarel, including `data/`. The defaults are the paper's main run: the main environment prompt at temperature 0, done twice with identical settings, then a check that the two runs are identical:
```
bash paper/bash/run_seeds_amarel.sh
```
The sensitivity analysis samples at temperature 0.8 with three seeds:
```
TEMPERATURE=0.8 SEEDS="1 2 3" REPEATS=1 bash paper/bash/run_seeds_amarel.sh
```
A single temperature-0 run with another prompt, e.g. a paraphrase, in its own output folder:
```
CONFIG=paper/prompts/environment_annotation_paraphrase_1.yaml REPEATS=1 OUT=results/paraphrase_1 bash paper/bash/run_seeds_amarel.sh
```
Prompts without reference labels (the lifestyle prompts) need their input file and `REFERENCE=""`, which skips the evaluation:
```
CONFIG=paper/prompts/lifestyle_annotation_main_prompt.yaml INPUT=data/lifestyle-annotation-input.csv REFERENCE= REPEATS=1 OUT=results/lifestyle_main bash paper/bash/run_seeds_amarel.sh
```
Output file names contain the model, temperature, seed and repeat but not the prompt, so give each prompt its own `OUT` folder.

It submits three chained jobs and returns:

1. **setup** (CPU, only the first time): downloads Ollama and the model, and creates a Python environment with `myllannotator` installed from the checkout.
2. **annotate** (GPU job array, one task per run): each task starts its own Ollama server, on its own GPU, and annotates. All runs go in parallel; each takes about 1 hour for the 25,221 genomes on an NVIDIA L40S, plus 1–2 minutes to load the model.
3. **evaluate** (CPU): runs `paper/evaluate.py` once every run has finished successfully, and with `REPEATS` above 1, checks with `paper/check_identical.py` whether the repeats are identical. Skipped when `REFERENCE` is empty.

Check progress with `squeue -u $USER`. Outputs are named `<model>_temp<T>_seed<S>_rep<R>.csv` (e.g. `llama3.2_3b_temp0_seed1_rep1.csv`). Logs are written to `results/logs/` and the final report to `results/evaluation_<model>_temp<T>.txt` (with the CSV tables in `results/evaluation_<model>_temp<T>/`).

A run whose output and run-metadata files already exist is skipped, so the script can be submitted again after a failure. Delete a run's files to redo it.

## Ollama on Amarel

Ollama is not installed on Amarel, so the setup job downloads the official Linux release from [GitHub](https://github.com/ollama/ollama/releases) (`ollama-linux-amd64.tar.zst`, 1.65 GB for version 0.40.19, including the CUDA libraries it needs for the GPU) and unpacks it. The version is pinned (`OLLAMA_VERSION`, default `0.40.19`) for reproducibility. Unpacking needs `zstd`, which the script looks for on your `PATH` when you submit (it comes with conda/miniforge). Ollama, the Python environment and the model (about 6 GB) are cached in `amarel_cache/` and reused by later runs; set `CACHE` to keep them elsewhere, for example on `/scratch`.

Downloads from Amarel compute nodes are slow (about 10 MB per minute from GitHub in December 2026), so the first setup can take several hours: about 2.5 hours for Ollama and 3.5 hours for the 2 GB llama3.2 model. It only happens once, and an interrupted download resumes where it stopped when the script is submitted again. To skip the downloads, copy the files into the cache before submitting: the Ollama release as `$CACHE/ollama_<OLLAMA_VERSION>.tar.zst`, and the model files (the `manifests/` and `blobs/` folders of an Ollama models directory, by default `~/.ollama/models` on a computer that already has the model) into `$CACHE/ollama_models/`. Setup then uses those copies, and does not download a model that is already there. The official Ollama container image (`docker://ollama/ollama`) would also work with Apptainer, but it is twice the size and downloaded from Docker Hub even more slowly (about 5 MB per minute), so the script does not use it.

## Settings

The settings of `run_seeds.sh` work the same way. All sampling settings are passed to `myllannotator` explicitly, so they are recorded in each run's metadata:

| Variable | Default | Meaning |
|---|---|---|
| `CONFIG` | `paper/prompts/environment_annotation_main_prompt.yaml` | prompt config |
| `INPUT` | `data/Maddamsetti2024/gbk-annotation-table.csv` | input CSV |
| `REFERENCE` | `data/maddamsetti2024-reference-labels.csv` | reference labels for the evaluation: the rules-based annotation of Maddamsetti et al. 2024, with Human-impacted renamed to Anthropogenic (make it with `python paper/make_reference_labels.py`); `REFERENCE=""` skips the evaluation |
| `MODEL` | `llama3.2:3b` | Ollama model |
| `TEMPERATURE` | `0` | sampling temperature |
| `TOP_K` | `40` | top-k (Ollama's default, set explicitly) |
| `TOP_P` | `0.9` | top-p (Ollama's default, set explicitly) |
| `SEEDS` | `1` | one run per seed |
| `REPEATS` | `2` | how many times each seed's run is done with identical settings |
| `OUT` | `results` | output folder |
| `EXTRA_ARGS` | (none) | other `myllannotator` options, e.g. `--structured` |

Ollama, SLURM and environment settings:

| Variable | Default | Meaning |
|---|---|---|
| `NUM_CTX` | `4096` | Ollama context window in tokens (passed as `--num-ctx`); fixed because Ollama's own default depends on the GPU's memory |
| `PARTITION` | `gpu` | partition for the annotation jobs |
| `GRES` | `gpu:1` | GPUs per annotation job; `GRES=""` runs on CPU only |
| `CPUS` | `4` | CPUs per annotation job; also passed to Ollama as `--num-thread`, because otherwise Ollama starts one thread per core on the whole node (64 on Amarel's CPU nodes), which made a 4-CPU job's first sample take 5 minutes |
| `MEM` | `16G` | memory per annotation job |
| `TIME` | `04:00:00` | time limit per run |
| `CPU_PARTITION` | `main` | partition for the setup and evaluation jobs |
| `SETUP_TIME` | `12:00:00` | time limit for the setup job |
| `OLLAMA_VERSION` | `0.40.19` | Ollama version to download |
| `CACHE` | `./amarel_cache` | where Ollama, the Python environment and models are kept |
| `PYTHON_BASE` | `python3` on your `PATH` | Python (3.10 or newer) used to create the environment |
| `ZSTD` | `zstd` on your `PATH` | used once, to unpack the Ollama download |

The script should also work on other Linux SLURM clusters with NVIDIA GPUs, after changing the partition names.
