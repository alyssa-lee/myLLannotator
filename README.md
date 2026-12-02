# myLLannotator

![graphical-abstract](img/graphical-abstract.png)

## Overview

User-friendly tool for automated annotation of metadata with open-source LLM

by Alyssa Lu Lee and Rohan Maddamsetti

[Check out our manuscript on bioRxiv!](https://www.biorxiv.org/content/10.64898/2026.01.18.700140v1)

[Blog post](https://alyssa-lee.github.io/blog/2026/my-first-first-author-preprint-is-out/)

[Github](https://github.com/alyssa-lee/myLLannotator)  


## Quickstart

### Step-by-step installation with conda
```
conda create -n myllannotator-env
conda activate myllannotator-env
conda install pip
pip install myllannotator
ollama pull llama3.2:latest
myllannotator --help
```

See [How to run](#how-to-run) and [Usage](#usage). Example input files are located in `input/`.

## Documentation

1. [Requirements](#requirements)
2. [Installation](#installation)
   - [How to install as a package from PyPI](#how-to-install-as-a-package-from-pypi)
   - [How to install as a package from source](#how-to-install-as-a-package-from-source)
3. [Downloading the llama3.2 model](#downloading-the-llama32-model)
4. [How to run](#how-to-run)
5. [Usage](#usage)
6. [Optional arguments and using other models](#optional-arguments-and-using-other-models)
7. [Important caveats and troubleshooting](#important-caveats-and-troubleshooting)
8. [Replicating results in the paper](#replicating-results-in-the-paper)



## Requirements

- python>=3.10
- ollama>=0.6.1
- tqdm>=4.41.0
- pyyaml>=5.1


To reproduce paper figures:
- R==4.2+ for generating figures and re-running analyses in this paper

## Installation

There are two options for using this code. The first way is to install the prebuilt package, which should automatically install dependencies. The second way is to download the script `src/myllannotator/main.py` and run it directly (but you will have to install dependencies yourself).

The package can be installed from PyPI or from source (tarball).

### How to install as a package from PyPI:

```
pip install myllannotator
```

### How to install as a package from source:

First download the compressed binary from the latest [release](https://github.com/alyssa-lee/myLLannotator/tags). Then run:
```
pip install myllannotator-*.tar.gz
```


## Downloading the llama3.2 model
Download the llama3.2 model from ollama, after installing the ollama package (This is a required step.):
```
ollama pull llama3.2:latest
```

## How to run

The following sample commands use the example data under `input/` and write the output to a new file `annotated_data.csv`.

How to run with package installed:
```
myllannotator input/config.yaml input/input_data.csv annotated_data.csv
```

How to run without package installed (assuming all dependencies are installed):
```
python main.py input/config.yaml input/input_data.csv annotated_data.csv
```

## Usage
Brief overview of command line usage:
```
usage: myllannotator [-h] [options] config input_csv output_csv

positional arguments:
  config      .yaml file containing the valid categories, system prompt, and
              per-sample prompt
  input_csv   .csv file of input data
  output_csv  .csv file for output data

options:
  -h, --help  show this help message and exit
```

Also see `input/` for examples of each input format. The optional arguments are listed [below](#optional-arguments-and-using-other-models).

### config (.yaml)
One YAML file holds everything that defines the annotation task: the valid categories, the system prompt, and the per-sample prompt. All three keys are required. Keeping them together makes it easy to keep, compare, and share different prompt versions as separate files.

Example (see `input/config.yaml` for the full version):
```yaml
categories: ["Humans", "Livestock", "Food", "NA"]

system_prompt: |
  You are an annotation tool for labeling the environment category that a microbial sample came from, given the host and isolation source metadata reported for this genome. Label the sample as one of the following categories: {categories} ...

per_sample_prompt: |
  Consider a microbial sample from the host "{1}" and the isolation source "{2}". Label the sample as one of the following categories: {categories}. Give a strictly one-word response without punctuation marks.
```

#### categories
A list of the valid categories. **Put every category in quotes**, as in `["Human", "Animal", "NA"]`. Without quotes, YAML converts some words (such as `No`, `Off`, `Y`, or `null`) into booleans or empty values; the tool exits with an error if any category is not a string. Make sure to include an `"NA"` category if you want the model to have the option to assign no annotation. A model response is only accepted if it exactly matches one of these categories.

#### system_prompt
The system prompt guides the LLM's overall behavior. Here you should give specific instructions for the annotation task. Using `|` after the key lets you write the prompt over multiple lines.

Optionally, you can include `{categories}` somewhere in the text, which will be replaced by a comma-separated list of the values in `categories` (for example, `"Human", "Animal", "NA"`). The tool will print the properly formatted version upon running so you can check if it is what you expected.

#### per_sample_prompt
The per-sample prompt tells the LLM the relevant metadata for each sample.

The way you write this prompt **will depend on the columns in your input data**. Where you write `{0}` in the prompt, it will be replaced by the value in column 0 of the input data, `{1}` will be replaced by the value in column 1, etc. See the example above. You can also include `{categories}`, as in the system prompt. The tool will print the properly formatted version upon running so you can check if it is what you expected.

For the first sample of `input/input_data.csv`, the prompt received by the LLM will be:
> ```Consider a microbial sample from the host "chicken" and the isolation source "Epidemic materials". Label the sample as one of the following categories: "Humans", "Livestock", "Food", "Freshwater", "Anthropogenic", "Marine", "Sediment", "Agriculture", "Soil", "Terrestrial", "Plants", "Animals", "NA". Give a strictly one-word response without punctuation marks.```

Because the prompts are inserted with Python's `str.format`, any literal curly braces in a prompt must be doubled (`{{` and `}}`).

### input_csv (.csv)

This is your input data. It can have any number of columns. You will need to write your per-sample prompt according to the column order (see above).

```
Annotation_Accession,host,isolation_source
GCF_019552145.1_ASM1955214v1,chicken,Epidemic materials
GCF_001635975.1_ASM163597v1,Homo sapiens,NA
GCF_900636445.1_41965_G01,NA,Oral Cavity
```

### output_csv (.csv)
Path to the output file, which will be created as the program runs.

The output file has the same columns as the input file, followed by `Annotation`, `Attempts` and `Status` (and `Confidence` with `--logprobs`).

Example:
```
Annotation_Accession,host,isolation_source,Annotation
GCF_019552145.1_ASM1955214v1,chicken,Epidemic materials,Livestock,1,ok
GCF_001635975.1_ASM163597v1,Homo sapiens,NA,Humans,1,ok
GCF_900636445.1_41965_G01,NA,Oral Cavity,Humans,1,ok
```

## Optional arguments and using other models
Optional arguments:
```
options:
  -h, --help            show this help message and exit
  --model-name MODEL_NAME
                        ollama model name, default is llama3.2:latest
  --max-tries MAX_TRIES
                        maximum number of attempts per sample if the LLM
                        response is invalid, default is 5
  --seed SEED           random seed for sampling. Retry k of a sample uses
                        seed+k. Default: unseeded (non-deterministic)
  --temperature TEMPERATURE
                        sampling temperature. Default: the model's default
  --top-p TOP_P         top-p (nucleus) sampling. Default: the model's default
  --num-ctx NUM_CTX     context window size in tokens. Default: Ollama's default
  --structured          use Ollama structured outputs to constrain the
                        response to {"label": <one of the valid categories>}.
                        Appends an instruction to answer in that JSON form to
                        the per-sample prompt
  --logprobs            request token log-probabilities and add a Confidence
                        column: the probability the model assigned to the text
                        of its answer (with --structured, the label tokens
                        only, excluding the JSON around it)
  --run-metadata PATH   path for the run metadata JSON file, default is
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

### Extra output columns and run metadata
Besides `Annotation`, the output CSV has an `Attempts` column (how many queries the sample needed) and a `Status` column (`ok`, or `invalid` if no valid answer was obtained within `--max-tries`, in which case `Annotation` is `NoAnnotation`). With `--logprobs` there is also a `Confidence` column. Note that a model answer of `NA` (a valid category) is distinct from `NoAnnotation` (no valid answer).

Each run also writes `<output_csv>.run.json`, recording the model tag and digest, quantization, Ollama server and Python package versions, generation options and seed, SHA-256 hashes of the config and input files, and a copy of the config, timing, attempts, and memory use (peak memory of the Python process, and of the loaded model as reported by the Ollama server when available).

With `--structured`, Ollama's structured outputs force the model's answer to be a JSON object `{"label": "<category>"}` whose label is one of the valid categories, so every sample gets a valid category on the first try. Because JSON requires this syntax, the tool appends one sentence to the per-sample prompt telling the model to answer in that form: ` Respond in JSON as {"label": "<category>"}.` (it is shown in the example prompt printed at startup and recorded in the run metadata). Telling the model to expect the JSON matters: constraining the answer to a bare JSON string without telling the model was found to change which category it picked. Even so, the extra sentence makes structured mode a slightly different prompt, so compare its results with the default mode before relying on it. In structured mode, `Confidence` is computed over the tokens of the label only, not the surrounding JSON.

For repeatable runs, set `--seed` (and optionally `--temperature 0`). Results can still differ across hardware, Ollama versions, and model versions, so keep the run metadata file with your results.

We have only extensively tested the code with `llama3.2:latest`. Many other models are available at https://ollama.com/search of varying size, speed, and accuracy. Cloud models may not work due to limits on the number of queries.

To use another model, first download the model, and then add the model name to your command. For example:

```
ollama pull gemma3:latest
```

And then modify your command to include `--model-name gemma3`:
> ```myllannotator input/config.yaml input/input_data.csv annotated_data.csv --model-name gemma3 --debug --max-tries 3```

To view all the models you have downloaded:
```
ollama list
```



## Important caveats and troubleshooting
- The tool is not deterministic. Different answers may be produced on the same input data.
- The tool will give up on labeling a particular sample after the number of failed attempts exceeds the maximum limit. In that case `NoAnnotation` will show up as the annotation.
- If you get an error like `ollama._types.ResponseError: model 'llama3.2:latest' not found (status code: 404)`, that means you have not downloaded the model from ollama. Run `ollama pull llama3.2:latest` to fix the error.


## Replicating results in the paper

1. **Download data:**
Go to https://rutgers.box.com/v/myLLannotator-data and click the button to download the data.
2. Unzip `myLLannotator-data.zip` and go into the project directory: `cd myLLannotator-data`
3. **Download scripts from github repository:**
Save `paper/annotator.py` and `paper/simple-ARG-duplication-analysis.R` into a new subdirectory `src/`. Your file structure should look like this:

```
myLLannotator-data
├── data
│   └── Maddamsetti2024
│       ├── all-proteins.csv
│       ├── computationally-annotated-gbk-annotation-table.csv
│       ├── duplicate-proteins.csv
│       ├── FileS3-Complete-Genomes-with-Duplicated-ARG-annotation.csv
│       └── gbk-annotation-table.csv
├── results
└── src
    ├── annotator.py
    └── simple-ARG-duplication-analysis.R
```
4. Make sure [required dependencies](#requirements) are installed.
5. Run the python script `src/annotator.py` to annotate the data. Output files will be saved to the `results` folder.
6. Run the R script `src/simple-ARG-duplication-analysis.R` to run the analysis and generate figures.

   
