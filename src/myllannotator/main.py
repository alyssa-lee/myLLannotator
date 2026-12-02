import argparse
import csv
import hashlib
import json
import math
import os
import platform
import resource
import sys
import time
import urllib.request
from datetime import datetime, timezone
from importlib.metadata import PackageNotFoundError, version

import ollama
import yaml
from tqdm import tqdm

NO_ANNOTATION = "NoAnnotation"

## With --structured, the answer is constrained to a JSON object {"label": <category>}.
## The model is told to answer in that form, so the JSON syntax it is forced to
## write is what it was asked for, rather than an unexpected leading quote mark
## (which, with a bare JSON string, was found to change which category it picked).
STRUCTURED_INSTRUCTION = ' Respond in JSON as {"label": "<category>"}.'


def _pkg_version(name):
    try:
        return version(name)
    except PackageNotFoundError:
        return None


def _sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _peak_rss_mb():
    """Peak resident memory of THIS python process (not the Ollama server), in MB."""
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    # macOS reports bytes, Linux reports kilobytes.
    return rss / (1024 * 1024) if sys.platform == "darwin" else rss / 1024


def _ollama_server_version():
    """Ask the Ollama server for its version. Returns None if unreachable."""
    host = os.environ.get("OLLAMA_HOST", "http://127.0.0.1:11434")
    if "://" not in host:
        host = "http://" + host
    try:
        with urllib.request.urlopen(host.rstrip("/") + "/api/version", timeout=5) as r:
            return json.loads(r.read().decode()).get("version")
    except Exception:
        return None


def _model_info(model_name):
    """Best-effort record of the local model's digest, size and quantization."""
    info = {"requested_name": model_name}
    try:
        for m in ollama.list().models:
            if m.model == model_name or m.model == model_name + ":latest":
                info["resolved_name"] = m.model
                info["digest"] = m.digest
                info["size_bytes"] = m.size
                if m.details:
                    info["family"] = m.details.family
                    info["parameter_size"] = m.details.parameter_size
                    info["quantization_level"] = m.details.quantization_level
                break
    except Exception as e:
        info["error"] = str(e)
    return info


def _loaded_model_memory(model_name):
    """Memory the Ollama server is using for the loaded model (from `ollama ps`)."""
    try:
        for m in ollama.ps().models:
            if m.model == model_name or m.model == model_name + ":latest":
                return {"size_bytes": m.size, "size_vram_bytes": m.size_vram}
    except Exception:
        pass
    return None


def _span_confidence(response, start=None, end=None):
    """Probability the model assigned to the generated text between character
    offsets start and end, i.e. exp(sum of the log-probabilities of the tokens
    overlapping that span). With no span, uses the whole response.
    Returns None if log-probabilities are unavailable or don't line up with the text."""
    lp = getattr(response, "logprobs", None)
    if not lp:
        return None
    if start is None:
        return math.exp(sum(t.logprob for t in lp))
    if "".join(t.token for t in lp) != response.message.content:
        return None
    total, pos = 0.0, 0
    for t in lp:
        tok_start, pos = pos, pos + len(t.token)
        if tok_start < end and pos > start:
            total += t.logprob
    return math.exp(total)


def _request_seed(run_seed, row, attempt):
    """Seed for one request, derived from the run seed, the row number and the
    attempt number. Each request needs its own seed: Ollama reseeds the sampler
    on every request, so sending the run seed unchanged gives every sample the
    same random draw (some seeds then always pick the top answer, others always
    pick the runner-up whenever the top answer is below a fixed probability).
    It also differs between retries, which would otherwise repeat the same
    invalid answer."""
    digest = hashlib.sha256(f"{run_seed}:{row}:{attempt}".encode()).digest()
    return int.from_bytes(digest[:4], "big") >> 1   # non-negative 31-bit integer


def _parse_structured(content):
    """Return (label, start, end) from a {"label": ...} JSON response, where
    start/end are the character offsets of the label value. label is "" if invalid."""
    try:
        obj = json.loads(content)
    except json.JSONDecodeError:
        return "", None, None
    label = obj.get("label") if isinstance(obj, dict) else None
    if not isinstance(label, str):
        return "", None, None
    start = content.rfind('"' + label + '"')
    if start < 0:
        return label, None, None
    return label, start + 1, start + 1 + len(label)


def load_config(path):
    """Load and validate the YAML config: categories, system_prompt, per_sample_prompt."""
    with open(path) as f:
        config = yaml.safe_load(f)
    if not isinstance(config, dict):
        raise SystemExit(f"{path}: expected a YAML mapping with the keys categories, system_prompt, per_sample_prompt")
    for key in ("categories", "system_prompt", "per_sample_prompt"):
        if key not in config:
            raise SystemExit(f"{path}: missing required key '{key}'")
    categories = config["categories"]
    ## YAML turns unquoted No/Off/Y/null/etc. into booleans or None, so require real strings.
    if (not isinstance(categories, list) or not categories
            or not all(isinstance(c, str) and c for c in categories)):
        raise SystemExit(f"{path}: 'categories' must be a list of non-empty quoted strings, e.g. [\"Human\", \"Animal\", \"NA\"]")
    if len(set(categories)) != len(categories):
        raise SystemExit(f"{path}: 'categories' contains duplicates")
    for key in ("system_prompt", "per_sample_prompt"):
        if not isinstance(config[key], str) or not config[key].strip():
            raise SystemExit(f"{path}: '{key}' must be a non-empty string")
    return config


def annotate_samples(args):
    if args.debug:
        print("Settings: ")
        print(args)

    with open(args.input_csv, newline='') as csvfile:
        csvreader = csv.reader(csvfile)
        data = [row for row in csvreader]
        header = data[0]
        data = data[1:]

    config = load_config(args.config)
    categories = config["categories"]

    categories_str = ', '.join(['"' + category + '"' for category in categories])

    system_prompt = config["system_prompt"].strip().format(categories=categories_str)
    per_sample_prompt = config["per_sample_prompt"].strip()
    if args.structured:
        per_sample_prompt += STRUCTURED_INSTRUCTION.replace("{", "{{").replace("}", "}}")

    if not args.silent:
        print("System prompt:")
        print(system_prompt)
        print("\n")

        print("Example prompt using the first line:")
        print(per_sample_prompt.format(*data[0], categories=categories_str))
        print("\n")

    nrow = len(data)
    if args.debug and nrow > 5:
        nrow = 5

    ## Generation options. Only options the user set are sent, so that
    ## Ollama's defaults apply otherwise (and are recorded as "default").
    base_options = {}
    if args.temperature is not None:
        base_options["temperature"] = args.temperature
    if args.top_k is not None:
        base_options["top_k"] = args.top_k
    if args.top_p is not None:
        base_options["top_p"] = args.top_p
    if args.num_ctx is not None:
        base_options["num_ctx"] = args.num_ctx
    if args.num_thread is not None:
        base_options["num_thread"] = args.num_thread

    chat_kwargs = {}
    if args.structured:
        ## Constrain decoding to {"label": <one of the valid categories>}.
        chat_kwargs["format"] = {
            "type": "object",
            "properties": {"label": {"type": "string", "enum": categories}},
            "required": ["label"],
        }
    if args.logprobs:
        chat_kwargs["logprobs"] = True

    out_header = [*header, "Annotation", "Attempts", "Status"]
    if args.logprobs:
        out_header.append("Confidence")

    start_time = datetime.now(timezone.utc)
    t0 = time.perf_counter()
    n_ok = 0
    total_attempts = 0
    server_memory = None

    with open(args.output_csv, "w", newline='') as f:
        csv.writer(f).writerow(out_header)

    for i in tqdm(range(nrow)):
        row_values = data[i]
        annotation = NO_ANNOTATION
        confidence = None
        tries = 0
        cur_row_annotated = False
        user_prompt = per_sample_prompt.format(*row_values, categories=categories_str)

        ## retry until the model does it right, up to max_tries.
        while not cur_row_annotated and tries < args.max_tries:
            options = dict(base_options)
            if args.seed is not None:
                options["seed"] = _request_seed(args.seed, i, tries)

            LLMresponse = ollama.chat(
                model=args.model_name,
                messages=[
                    {"role": "user" if args.disable_system_role else "system", "content": system_prompt},
                    {"role": "user", "content": user_prompt},
                ],
                options=options or None,
                **chat_kwargs,
            )
            tries += 1

            ## check if the LLM annotation matches one of the given categories for annotation.
            if args.structured:
                ## e.g. '{"label": "Humans"}'; confidence covers only the label's tokens.
                answer, span_start, span_end = _parse_structured(LLMresponse.message.content)
            else:
                answer, span_start, span_end = LLMresponse.message.content.strip(), None, None
            if answer in categories:
                annotation = answer
                if args.logprobs:
                    confidence = _span_confidence(LLMresponse, span_start, span_end) \
                        if (span_start is not None or not args.structured) else None
                cur_row_annotated = True

            if args.debug:
                print("Prompt: ")
                print(user_prompt)
                print("Response: ")
                print(LLMresponse.message.content)
                print("Tries: ")
                print(tries)

        if server_memory is None:
            server_memory = _loaded_model_memory(args.model_name)

        total_attempts += tries
        n_ok += cur_row_annotated
        out_row = [*row_values, annotation, tries, "ok" if cur_row_annotated else "invalid"]
        if args.logprobs:
            out_row.append("" if confidence is None else f"{confidence:.6g}")
        with open(args.output_csv, "a", newline='') as f:
            csv.writer(f).writerow(out_row)

    elapsed = time.perf_counter() - t0

    if not args.no_run_metadata:
        meta_path = args.run_metadata or args.output_csv + ".run.json"
        metadata = {
            "myllannotator_version": _pkg_version("myllannotator"),
            "start_time_utc": start_time.isoformat(),
            "end_time_utc": datetime.now(timezone.utc).isoformat(),
            "argv": sys.argv,
            "model": _model_info(args.model_name),
            "ollama_server_version": _ollama_server_version(),
            "ollama_python_version": _pkg_version("ollama"),
            "python_version": platform.python_version(),
            "platform": platform.platform(),
            "machine": platform.machine(),
            "config": config,
            "generation": {
                "seed": args.seed,
                "seed_note": "each request uses a seed derived from (seed, row number, attempt number) by _request_seed; null means unseeded (non-deterministic)",
                "options_sent": base_options,
                "options_note": "options not listed use the Ollama/model defaults",
                "structured_output": args.structured,
                "structured_instruction": STRUCTURED_INSTRUCTION if args.structured else None,
                "logprobs": args.logprobs,
                "max_tries": args.max_tries,
                "disable_system_role": args.disable_system_role,
            },
            "files_sha256": {
                "config": _sha256(args.config),
                "input_csv": _sha256(args.input_csv),
            },
            "results": {
                "n_rows": nrow,
                "n_valid": n_ok,
                "n_invalid": nrow - n_ok,
                "total_attempts": total_attempts,
                "mean_attempts": total_attempts / nrow if nrow else None,
                "wall_seconds": elapsed,
                "rows_per_second": nrow / elapsed if elapsed else None,
                "python_process_peak_rss_mb": _peak_rss_mb(),
                "ollama_server_loaded_model_memory": server_memory,
            },
        }
        with open(meta_path, "w") as f:
            json.dump(metadata, f, indent=2)
            f.write("\n")
        if not args.silent:
            print(f"Run metadata written to {meta_path}")

    return

def main():

    parser = argparse.ArgumentParser(description="myLLannotator")
    parser.add_argument(
        "config",
        type=str,
        help=".yaml file containing the valid categories, system prompt, and per-sample prompt"
    )
    parser.add_argument(
        "input_csv",
        type=str,
        help=".csv file of input data"
    )
    parser.add_argument(
        "output_csv",
        type=str,
        help=".csv file for output data"
    )


    parser.add_argument(
        "--model-name",
        type=str,
        help="ollama model name, default is llama3.2:3b",
        default="llama3.2:3b"
    )
    parser.add_argument(
        "--max-tries",
        type=int,
        help="maximum number of attempts per sample if the LLM response is invalid, default is 5",
        default=5
    )
    parser.add_argument(
        "--seed",
        type=int,
        help="random seed for the run. Each sample and retry gets its own seed derived from it, so runs are reproducible. Default: unseeded (non-deterministic)",
        default=None
    )
    parser.add_argument(
        "--temperature",
        type=float,
        help="sampling temperature. Default: 0, so the model always gives its most likely answer and reruns give "
             "the same labels (the seed then has no effect). Use a higher value, e.g. 0.8 (Ollama's own default), to sample",
        default=0.0
    )
    parser.add_argument(
        "--top-k",
        type=int,
        help="top-k sampling: only the k most likely tokens are considered. Default: Ollama's default (40)",
        default=None
    )
    parser.add_argument(
        "--top-p",
        type=float,
        help="top-p (nucleus) sampling. Default: Ollama's default (0.9)",
        default=None
    )
    parser.add_argument(
        "--num-ctx",
        type=int,
        help="context window size in tokens. Default: Ollama's default",
        default=None
    )
    parser.add_argument(
        "--num-thread",
        type=int,
        help="number of CPU threads Ollama uses for the model. Default: Ollama's default (all the machine's cores).",
        default=None
    )
    parser.add_argument(
        "--structured",
        action="store_true",
        help='use Ollama structured outputs to constrain the response to {"label": <one of the valid categories>}. Appends an instruction to answer in that JSON form to the per-sample prompt'
    )
    parser.add_argument(
        "--logprobs",
        action="store_true",
        help="request token log-probabilities and add a Confidence column: the probability the model assigned to the text of its answer (with --structured, the label tokens only, excluding the JSON around it)"
    )
    parser.add_argument(
        "--run-metadata",
        type=str,
        help="path for the run metadata JSON file, default is <output_csv>.run.json",
        default=None
    )
    parser.add_argument(
        "--no-run-metadata",
        action="store_true",
        help="do not write the run metadata JSON file"
    )
    parser.add_argument(
        "--silent",
        action="store_true",
        help="if enabled, do not print usual prompt output"
    )
    parser.add_argument(
        "--debug",
        action="store_true",
        help="if enabled, print debug output, and only annotate the first 5 samples"
    )
    parser.add_argument(
        "--disable-system-role",
        action="store_true",
        help="Disables the system role, instead having the system prompt come from the user. Set this option when using LLMs that do not have a system role."
    )

    args = parser.parse_args()

    annotate_samples(args)

    return


if __name__ == "__main__":
    main()
