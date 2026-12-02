# myLLannotator

![graphical-abstract](img/graphical-abstract.png)

## Overview

User-friendly tool for automated annotation of metadata with an open-weight LLM that runs on your own computer.

by Alyssa Lu Lee and Rohan Maddamsetti

[Check out our manuscript on bioRxiv!](https://www.biorxiv.org/content/10.64898/2026.01.18.700140v1)

[Blog post](https://alyssa-lee.github.io/blog/2026/my-first-first-author-preprint-is-out/)

[Github](https://github.com/alyssa-lee/myLLannotator)

myLLannotator gives each row of a CSV file (for example, the host and isolation source of a microbial genome) to a language model, along with your instructions and a list of allowed categories, and writes back the category the model chose. The model (by default Llama 3.2, 3 billion parameters) runs locally through [Ollama](https://ollama.com), needs about 3 GB of memory, and does not need a GPU.

This page gets you started. For everything else (all options, reproducibility, confidence scores, evaluation, and the paper's analyses), see **[DETAILS.md](DETAILS.md)**.

## Quickstart

1. **Install Ollama** from https://ollama.com/download and start it (on macOS and Windows, open the Ollama app; on Linux, run `ollama serve` if the installer did not set it up as a service).

2. **Install myLLannotator** (Python 3.10 or newer), for example in a new conda environment:
   ```
   conda create -n myllannotator-env python=3.12
   conda activate myllannotator-env
   pip install myllannotator
   ```

3. **Download the model** (about 2 GB, once):
   ```
   ollama pull llama3.2:3b
   ```

4. **Run it** on the example files in `input/`:
   ```
   myllannotator input/config.yaml input/input_data.csv annotated_data.csv
   ```

## Your own data

You need two files:

- **A CSV file** with one sample per row, for example:
  ```
  Annotation_Accession,host,isolation_source
  GCF_019552145.1_ASM1955214v1,chicken,Epidemic materials
  GCF_001635975.1_ASM163597v1,Homo sapiens,NA
  ```
- **A YAML config file** with the allowed categories, the instructions for the model (`system_prompt`), and the question asked for each row (`per_sample_prompt`), where `{1}`, `{2}`, ... are replaced by the values in columns 1, 2, ... of the CSV file and `{categories}` by the list of categories:
  ```yaml
  categories: ["Humans", "Livestock", "Food", "NA"]

  system_prompt: |
    You are an annotation tool for labeling the environment category that a microbial sample came from ...

  per_sample_prompt: |
    Consider a microbial sample from the host "{1}" and the isolation source "{2}". Label the sample as one of the following categories: {categories}. Give a strictly one-word response without punctuation marks.
  ```
  Put every category in quotes. See `input/config.yaml` for a full example.

The output CSV has your columns plus `Annotation` (the category chosen), `Attempts` and `Status`. Add `--logprobs` to also get a `Confidence` score for each answer.

By default the model always gives its single most likely answer (temperature 0), so running the same command again gives the same labels. Each run also writes `<output>.run.json`, which records the model, settings and software versions used; keep it with your results.

`myllannotator --help` lists all the options, and [DETAILS.md](DETAILS.md) explains them.

## Help

- `model 'llama3.2:3b' not found`: run `ollama pull llama3.2:3b`.
- Cannot connect to Ollama: start the Ollama app, or run `ollama serve` in another terminal.
- More in [DETAILS.md](DETAILS.md#caveats-and-troubleshooting).
