# myLLannotator: full documentation

This is the complete reference for myLLannotator. To get started quickly, see the [README](README.md).

- [myLLannotator: full documentation](#myllannotator-full-documentation)
  - [Requirements](#requirements)
  - [Installation](#installation)
  - [Downloading the model](#downloading-the-model)
  - [Running myLLannotator](#running-myllannotator)
  - [The config file](#the-config-file)
    - [categories](#categories)
    - [system\_prompt](#system_prompt)
    - [per\_sample\_prompt](#per_sample_prompt)
  - [Input and output files](#input-and-output-files)
    - [input\_csv](#input_csv)
    - [output\_csv](#output_csv)
  - [All options](#all-options)
  - [Run metadata](#run-metadata)
  - [Reproducibility and sampling settings](#reproducibility-and-sampling-settings)
  - [Confidence](#confidence)
  - [Structured mode](#structured-mode)
  - [Using other models](#using-other-models)
  - [Caveats and troubleshooting](#caveats-and-troubleshooting)
  - [Evaluating annotations](#evaluating-annotations)

## Requirements

- python>=3.10
- [Ollama](https://ollama.com/download) (the program that runs the model on your computer)
- Python packages, installed automatically with myLLannotator: ollama>=0.6.1, tqdm>=4.41.0, pyyaml>=5.1

The llama3.2:3b model needs about 3 GB of memory and 2 GB of disk space, and runs without a GPU. As a guide, annotating the 25,221 genomes of the paper took about 2 hours on an Apple M4 laptop with 16 GB of RAM, about 1 hour on an NVIDIA L40S GPU, and about 0.8 seconds per genome (about 5.5 hours) on 4 server CPU cores without a GPU.

To reproduce the paper's figures: R 4.2 or newer, and matplotlib for `paper/plot_confidence.py`.

## Installation

1. **Install Ollama** from https://ollama.com/download (macOS, Windows and Linux). `pip install myllannotator` does not install it. On macOS and Windows, the Ollama app starts the Ollama service; on Linux, the installer sets it up as a service, or start it yourself with `ollama serve`.

2. **Install myLLannotator**, either from PyPI:
   ```
   pip install myllannotator
   ```
   or from a release tarball, downloaded from the latest [release](https://github.com/alyssa-lee/myLLannotator/tags):
   ```
   pip install myllannotator-*.tar.gz
   ```
   You can also download `src/myllannotator/main.py` and run it directly with `python main.py`, after installing the Python packages listed above yourself.

## Downloading the model

Download the model once, after installing Ollama:
```
ollama pull llama3.2:3b
```
`llama3.2:3b` is the 3-billion-parameter Llama 3.2 model. It is currently the same model as `llama3.2:latest`, but the tool uses the `3b` tag so that a future change to `latest` cannot silently change the model. `ollama list` shows the models you have downloaded.

## Running myLLannotator

```
myllannotator [options] config input_csv output_csv
```

- `config`: a `.yaml` file with the valid categories, the system prompt and the per-sample prompt (see [The config file](#the-config-file))
- `input_csv`: a `.csv` file of input data, one sample per row
- `output_csv`: the `.csv` file to write, created as the program runs

Example, with the files in `input/`:
```
myllannotator input/config.yaml input/input_data.csv annotated_data.csv
```
Without the package installed: `python main.py input/config.yaml input/input_data.csv annotated_data.csv`.

At startup the tool prints the system prompt and the prompt for the first sample, so you can check that they are what you expect.

## The config file

One YAML file holds everything that defines the annotation task: the valid categories, the system prompt, and the per-sample prompt. All three keys are required. Keeping them together makes it easy to keep, compare and share different prompt versions as separate files (the paper's are in `paper/prompts/`).

Example (see `input/config.yaml` for the full version):
```yaml
categories: ["Humans", "Livestock", "Food", "NA"]

system_prompt: |
  You are an annotation tool for labeling the environment category that a microbial sample came from, given the host and isolation source metadata reported for this genome. Label the sample as one of the following categories: {categories} ...

per_sample_prompt: |
  Consider a microbial sample from the host "{1}" and the isolation source "{2}". Label the sample as one of the following categories: {categories}. Give a strictly one-word response without punctuation marks.
```

### categories
A list of the valid categories. **Put every category in quotes**, as in `["Human", "Animal", "NA"]`. Without quotes, YAML converts some words (such as `No`, `Off`, `Y`, or `null`) into booleans or empty values; the tool exits with an error if any category is not a string. Include an `"NA"` category if the model should be able to assign no annotation. A model response is only accepted if it exactly matches one of these categories.

### system_prompt
The system prompt guides the model's overall behavior: give the specific instructions for the annotation task here. Writing `|` after the key lets you write the prompt over several lines. You can include `{categories}`, which is replaced by a comma-separated list of the categories (for example `"Human", "Animal", "NA"`).

### per_sample_prompt
The per-sample prompt gives the model the metadata for one sample, so how you write it **depends on the columns of your input data**. `{0}` is replaced by the value in column 0 of the input data, `{1}` by the value in column 1, and so on. You can also include `{categories}`.

For the first sample of `input/input_data.csv`, the model receives:
> ```Consider a microbial sample from the host "chicken" and the isolation source "Epidemic materials". Label the sample as one of the following categories: "Humans", "Livestock", "Food", "Freshwater", "Anthropogenic", "Marine", "Sediment", "Agriculture", "Soil", "Terrestrial", "Plants", "Animals", "NA". Give a strictly one-word response without punctuation marks.```

The prompts are filled in with Python's `str.format`, so any literal curly braces in a prompt must be doubled (`{{` and `}}`).

## Input and output files

### input_csv
Your input data. It can have any number of columns; write the per-sample prompt according to the column order.
```
Annotation_Accession,host,isolation_source
GCF_019552145.1_ASM1955214v1,chicken,Epidemic materials
GCF_001635975.1_ASM163597v1,Homo sapiens,NA
GCF_900636445.1_41965_G01,NA,Oral Cavity
```

### output_csv
The input columns, followed by:
- `Annotation`: the category the model chose, or `NoAnnotation` if it gave no valid answer within `--max-tries` attempts. A model answer of `NA` (a valid category) is different from `NoAnnotation` (no valid answer).
- `Attempts`: how many queries the sample needed.
- `Status`: `ok`, or `invalid` if no valid answer was obtained.
- `Confidence` (with `--logprobs`): see [Confidence](#confidence).

```
Annotation_Accession,host,isolation_source,Annotation,Attempts,Status
GCF_019552145.1_ASM1955214v1,chicken,Epidemic materials,Livestock,1,ok
GCF_001635975.1_ASM163597v1,Homo sapiens,NA,Humans,1,ok
GCF_900636445.1_41965_G01,NA,Oral Cavity,Humans,1,ok
```

## All options

```
  -h, --help            show this help message and exit
  --model-name MODEL_NAME
                        ollama model name, default is llama3.2:3b
  --max-tries MAX_TRIES
                        maximum number of attempts per sample if the LLM
                        response is invalid, default is 5
  --seed SEED           random seed for the run. Each sample and retry gets
                        its own seed derived from it, so runs are
                        reproducible. Default: unseeded (non-deterministic)
  --temperature TEMPERATURE
                        sampling temperature. Default: 0, so the model always
                        gives its most likely answer and reruns give the same
                        labels (the seed then has no effect). Use a higher
                        value, e.g. 0.8 (Ollama's own default), to sample
  --top-k TOP_K         top-k sampling: only the k most likely tokens are
                        considered. Default: Ollama's default (40)
  --top-p TOP_P         top-p (nucleus) sampling. Default: Ollama's default
                        (0.9)
  --num-ctx NUM_CTX     context window size in tokens. Default: Ollama's
                        default (which depends on the machine)
  --num-thread NUM_THREAD
                        number of CPU threads Ollama uses for the model.
                        Default: Ollama's default (all the machine's cores)
  --structured          use Ollama structured outputs to constrain the
                        response to {"label": <one of the valid categories>}.
                        Appends an instruction to answer in that JSON form to
                        the per-sample prompt
  --logprobs            request token log-probabilities and add a Confidence
                        column: the probability the model assigned to the text
                        of its answer (with --structured, the label tokens
                        only, excluding the JSON around it)
  --run-metadata RUN_METADATA
                        path for the run metadata JSON file, default is
                        <output_csv>.run.json
  --no-run-metadata     do not write the run metadata JSON file
  --silent              if enabled, do not print usual prompt output
  --debug               if enabled, print debug output, and only annotate the
                        first 5 samples
  --disable-system-role
                        Disables the system role, instead having the system
                        prompt come from the user. Set this option when using
                        LLMs that do not have a system role.
```

## Run metadata

Each run also writes `<output_csv>.run.json` (unless `--no-run-metadata`), recording:
- the model tag, digest, size, parameter count and quantization
- the Ollama server and Python package versions, Python version and platform
- the command, and every generation option that was sent (temperature, seed, top-k, top-p, context window, threads, structured mode, ...)
- SHA-256 hashes of the config and input files, and a copy of the config
- the number of valid and invalid answers and of attempts, the run time and speed, and memory use (peak memory of the Python process, and memory of the loaded model as reported by the Ollama server)

Keep this file with the results: it is what makes a run reproducible and comparable.

## Reproducibility and sampling settings

**Temperature 0 is the default.** The model then always gives its single most likely answer, so running the same command again gives the same labels, and the seed has no effect. Running the paper's main annotation twice on Amarel with identical settings is how we check that this holds.

**Sampling.** With a temperature above 0 (Ollama's own default is 0.8), the model samples its answer, so labels can differ between runs; set `--seed` to make a sampled run repeatable. Each sample and each retry gets its own seed derived from the run seed. (Sending the same seed with every request would give every sample the same random draw, so whole runs would be biased toward the top or the runner-up answer.) At temperature 0.8, only low-confidence samples change label between seeds: with Ollama's default top-p of 0.9, a sample whose top answer has about 90% probability or more always gets that answer.

**Set every setting explicitly** that you need to be the same across runs and machines, so it is recorded in the run metadata and cannot change with the Ollama version or the model's own defaults. For the paper we use:
```
--temperature 0 --top-k 40 --top-p 0.9 --num-ctx 4096
```
- `--num-ctx`: without it, Ollama chooses the context window from the machine's memory (for example 131,072 tokens on a GPU with 48 GB, which reserved 17.9 GB of GPU memory for a 2 GB model), so the same command would run with different settings on different computers. The prompts here are a few hundred tokens long, so 4096 is plenty.
- `--num-thread`: on a shared computer or cluster where you may only use some of the cores (for example a SLURM job), set it to that number. Ollama otherwise starts one thread per core in the whole machine: in a 4-core job on a 64-core node it started 64 threads, and the first sample took 5 minutes instead of seconds. It does not change the labels.

**Hardware and versions.** Results can still differ slightly across hardware, Ollama versions and model versions, because tiny numerical differences can flip a close call. In our tests, the same seed gave the same label for 119 of 120 genomes on a CPU and on a GPU. Pin the model (`llama3.2:3b`) and the Ollama version, and keep the run metadata.

## Confidence

With `--logprobs`, the `Confidence` column gives the probability the model assigned to the exact text of its answer: exp(sum of the log-probabilities of its tokens). In practice this is almost always the probability of the answer's first token. It comes from the model's probabilities before temperature is applied, so it is the same at any temperature.

How to read it:
- It is **not** the probability that the label is correct, and it is not calibrated. In our tests, samples with Confidence of 0.95 or more agreed with the reference labels about 94% of the time, and samples below 0.8 only about 45% of the time; the model was somewhat over-confident.
- It counts only the exact spelling the model wrote, so probability given to variants of the same answer (`animals`, `Animal`) is not included, and Confidence slightly underestimates how strongly the model favored that category.
- It is not comparable between models, or between versions of a prompt.
- It is most useful for ranking samples, for example to send the least confident ones for human review. Low confidence flags ambiguous metadata (`water`, `Epidemic materials`), but high confidence does not rule out systematic disagreements about how a category is defined (crops labelled `Plants` rather than `Agriculture` had Confidence above 0.9).

Only the accepted attempt's Confidence is recorded; read it together with `Attempts`.

## Structured mode

With `--structured`, Ollama's structured outputs force the model's answer to be a JSON object `{"label": "<category>"}` whose label is one of the valid categories, so every sample gets a valid category on the first try. Because the answer must be JSON, the tool appends one sentence to the per-sample prompt telling the model to answer in that form: ` Respond in JSON as {"label": "<category>"}.` It is shown in the example prompt printed at startup and recorded in the run metadata. Telling the model to expect the JSON matters: constraining the answer to a bare JSON string without telling the model was found to change which category it picked. Even so, the extra sentence makes structured mode a slightly different prompt, so compare its results with the default mode before relying on it. In our tests on 500 genomes, it agreed with the default mode on 93% of labels, was slightly less accurate, labelled more samples `NA`, and was about 40% slower. In structured mode, `Confidence` is computed over the tokens of the label only, not the surrounding JSON.

Structured mode works with any local model, because Ollama enforces the format itself while generating, but check each model against the default mode. Thinking models and cloud models may handle it differently.

## Using other models

We have extensively tested the tool only with `llama3.2:3b`. Many other models of varying size, speed and accuracy are available at https://ollama.com/search. Cloud models may not work because of limits on the number of queries. To use another model, download it and give its name:
```
ollama pull gemma3:latest
myllannotator input/config.yaml input/input_data.csv annotated_data.csv --model-name gemma3:latest --debug --max-tries 3
```

## Caveats and troubleshooting

- **Retries at temperature 0.** If the model gives an invalid answer (not one of the categories), the tool asks again, up to `--max-tries` times. At temperature 0, the model gives the same answer every time, so a retry repeats the same invalid answer and the sample ends up as `NoAnnotation`; retries only help when sampling (temperature above 0). With `llama3.2:3b` we have not seen invalid answers with the paper's prompts, and `--structured` rules them out, but another model or prompt might produce some. Check the `Status` column, or `n_invalid` in the run metadata, after a run. (A possible future change: keep the first attempt at temperature 0 but sample the retries.)
- **Determinism.** At the default temperature 0, labels are reproducible on the same machine and setup, and very nearly so across machines (see [Reproducibility](#reproducibility-and-sampling-settings)). At higher temperatures, different runs can give different labels unless `--seed` is set.
- **Input errors propagate.** The model can only use the metadata it is given; incomplete or wrong metadata leads to wrong labels. It may also use prior knowledge (for example of a species) rather than returning `NA` when the metadata are thin.
- `ollama._types.ResponseError: model 'llama3.2:3b' not found (status code: 404)`: the model has not been downloaded. Run `ollama pull llama3.2:3b`.
- If the tool cannot connect to Ollama, start the Ollama app, or run `ollama serve` in another terminal.

## Evaluating annotations

`myllannotator` only writes the annotations; it does not compare them with anything. To measure agreement with a set of reference labels (for example, a manual or rules-based annotation), and between repeated runs, use `paper/evaluate.py`. It needs only the Python standard library.
```
python paper/evaluate.py REFERENCE.csv RUN1.csv [RUN2.csv ...] [--out-dir DIR]
```

Samples are matched by the `Annotation_Accession` column, and labels are read from the `Annotation` column of each file (change these with `--key`, `--ref-label` and `--pred-label`). For the paper the reference is the rules-based annotation of Maddamsetti et al. 2024 (`data/Maddamsetti2024/computationally-annotated-gbk-annotation-table.csv`). It calls the Anthropogenic category `Human-impacted`, so `python paper/make_reference_labels.py` writes a copy with that label renamed, `data/maddamsetti2024-reference-labels.csv`, which is the reference the scripts use:
```
python paper/make_reference_labels.py
python paper/evaluate.py data/maddamsetti2024-reference-labels.csv results/llama3.2_3b_temp0_seed1_rep1.csv --out-dir results/evaluation
``` Only samples present in the reference and in every run are evaluated, so all runs are compared on the same samples. A literal `NA` label is treated as the category `NA`, not as missing data, and `NoAnnotation` (no valid answer) always counts as a disagreement.

For each run, it prints:
- accuracy (with a 95% Wilson confidence interval), and accuracy excluding samples where either the reference or the model says `NA`
- Cohen's kappa (with a 95% bootstrap confidence interval; `--bootstrap 0` skips it), macro and weighted F1
- per-category TP, FP, FN, TN, precision, recall and F1
- how `NA` was handled: how often the model labelled a sample the reference called `NA`, and how often it said `NA` for a sample the reference labelled
- agreement with the reference by `Confidence` bin (if the run used `--logprobs`)
- the number of valid answers and attempts, and the most common mismatches

With two or more runs, it also prints how consistent the runs are: Fleiss' kappa across all runs, agreement and Cohen's kappa for each pair of runs, how many samples changed label between runs, the mean and SD of each metric across runs, and the accuracy of the majority-vote label.

With `--out-dir`, the same results are also written as CSV tables: `summary.csv`, `per_class.csv`, `confidence_bins.csv`, `confusion_<run>.csv` (rows are reference labels, columns are model labels), `mismatches_<run>.csv` (every disagreement with its input metadata, for error analysis), and with several runs, `across_runs.csv` and `per_sample_consistency.csv` (each sample's label in every run).

To check whether two runs are exactly identical (every row and column), use `python paper/check_identical.py RUN_A.csv RUN_B.csv`.

The reference is what the model is compared against, not necessarily the truth: the rules-based labels from Maddamsetti et al. 2024 have errors of their own.

## Plotting confidence against agreement

For runs made with `--logprobs`, `paper/plot_confidence.py` makes one bar chart per run: how many samples fall in each confidence bin, with each bar split into samples that agree with the reference labels and samples that do not, and labelled with the share that agree. It needs matplotlib.
```
python paper/plot_confidence.py data/maddamsetti2024-reference-labels.csv results/llama3.2_3b_temp0_seed1_rep1.csv --out-dir results/figures --reference-name "Maddamsetti et al. 2024"
```
Each run's figure is saved as `<out-dir>/confidence_<run>.png` (`--format pdf` for PDF). The bins are 0–0.5, 0.5–0.6, 0.6–0.7, 0.7–0.8, 0.8–0.9, 0.9–0.95, 0.95–0.99 and 0.99–1 by default, finer near 1 where most samples are (change them with `--edges` or `--bins`). All figures share the same bins and y-axis range so they can be compared side by side (`--own-scale` gives each its own range). The per-bin counts are also printed, and `--csv` writes them to a file.

## Scripts for the paper's analyses

The paper's prompts are in `paper/prompts/`: for each task (environment and lifestyle), the prompt exactly as originally run (`*_original_prompt_with_typos.yaml`) and the corrected main prompt (`*_main_prompt.yaml`). For testing robustness, there are also two paraphrases of the environment main prompt (`environment_annotation_paraphrase_1.yaml` rewords every sentence; `environment_annotation_paraphrase_2.yaml` also restructures it as a list of definitions), with the same categories and rules, and a lifestyle prompt without the species name (`lifestyle_annotation_prompt_no_species.yaml`). The lifestyle prompts read `data/lifestyle-annotation-input.csv`, which `python paper/make_lifestyle_input.py` makes from File S3.

`paper/bash/run_seeds.sh` annotates the genomes from Maddamsetti et al. 2024 on your computer and evaluates the runs. By default it runs the paper's main analysis: temperature 0, twice with identical settings, then checks that the two runs are identical:
```
bash paper/bash/run_seeds.sh
```
The sensitivity analysis samples at temperature 0.8 with three seeds:
```
TEMPERATURE=0.8 SEEDS="1 2 3" REPEATS=1 bash paper/bash/run_seeds.sh
```
It passes `--temperature`, `--top-k 40`, `--top-p 0.9` and `--num-ctx 4096` explicitly. Other settings can be changed with environment variables (`CONFIG`, `INPUT`, `REFERENCE`, `MODEL`, `TOP_K`, `TOP_P`, `NUM_CTX`, `NUM_THREAD`, `OUT`, `EXTRA_ARGS`). Outputs are named `<model>_temp<T>_seed<S>_rep<R>.csv` (the name does not include the prompt, so give each prompt its own `OUT` folder), and the evaluation report is written to `evaluation_<model>_temp<T>.txt`. For prompts without reference labels (the lifestyle prompts), set `REFERENCE=""` to skip the evaluation. Each run over all 25,221 genomes takes about 2 hours on an Apple M4 laptop.

`paper/bash/run_seeds_amarel.sh` does the same on the Rutgers Amarel cluster (SLURM), with all the runs in parallel on GPUs. See [paper/compute_info.md](paper/compute_info.md).

## Replicating results in the paper

1. **Download data:**
Go to https://rutgers.box.com/v/myLLannotator-data and click the button to download the data.
2. Unzip `myLLannotator-data.zip` and go into the project directory: `cd myLLannotator-data`
3. **Download scripts from github repository:**
Save `paper/annotator.py` and `paper/simple-ARG-duplication-analysis.R` into a new subdirectory `src/`. Your file structure should look like this:

```
myLLannotator-data
├── data
│   └── Maddamsetti2024
│       ├── all-proteins.csv
│       ├── computationally-annotated-gbk-annotation-table.csv
│       ├── duplicate-proteins.csv
│       ├── FileS3-Complete-Genomes-with-Duplicated-ARG-annotation.csv
│       └── gbk-annotation-table.csv
├── results
└── src
    ├── annotator.py
    └── simple-ARG-duplication-analysis.R
```
4. Make sure the [required dependencies](#requirements) are installed.
5. Run the python script `src/annotator.py` to annotate the data. Output files will be saved to the `results` folder.
6. Run the R script `src/simple-ARG-duplication-analysis.R` to run the analysis and generate figures.
