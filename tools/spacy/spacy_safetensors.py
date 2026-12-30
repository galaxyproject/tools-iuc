#!/usr/bin/env python
"""Convert a spaCy model (.whl, or a zipped model folder) into one .safetensors file, and load it again.

A spaCy model wheel is a Python package: installing or importing it runs its code.
This module never does either.

convert()
    Reads the wheel or zip as an archive and keeps only the pipeline's data files.
    The one pickle a spacy-transformers pipeline contains, the ``torch.save``
    transformer weights, is read with torch's restricted ``weights_only=True``
    unpickler (plain tensors and containers only) and stored as safetensors
    tensors. spacy-transformers >= 2.0 already stores safetensors; those bytes are
    read with safetensors directly.

load()
    Reads only safetensors data and never unpickles anything. Before spaCy sees the pipeline, config.cfg is
    checked so that it can only call functions and component factories that
    spaCy, spacy-transformers or thinc register, and the transformer config and
    tokenizer are checked for custom-code hooks. The weights are handed to
    spacy-transformers (>= 2.0) as safetensors bytes, which it reads natively.

Security premise: a model may only use functions and component factories that
spaCy, spacy-transformers, thinc and spacy-legacy register themselves, and none of
those can be made to run code or touch files outside the pipeline through the
arguments a config gives them. Hooks that spaCy calls on the language class
(nlp.before_creation, after_creation, after_pipeline_creation) are refused
outright; no published model sets them. The Galaxy tools also set
HF_HUB_OFFLINE/TRANSFORMERS_OFFLINE, so loading never reaches the network.

Layout of the .safetensors file:
    metadata  "format" = "spacy-safetensors/1", plus name, version, spacy_version
    file::<path>                          uint8 tensor, bytes of one pipeline file
    weights::<path>::<node>::<shim>::<p>  transformer parameter <p> of the model
                                          file <path> (thinc node and shim index)

Command line:
    spacy_safetensors.py convert MODEL.whl|MODEL.zip OUT.safetensors
    spacy_safetensors.py info MODEL.safetensors
"""

import argparse
import io
import json
import sys
import tempfile
import zipfile
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path, PurePosixPath

import srsly
import torch
from packaging.requirements import InvalidRequirement, Requirement
from safetensors import safe_open
from safetensors.torch import load as safetensors_load
from safetensors.torch import load_file, save, save_file

FORMAT = "spacy-safetensors/1"
FILE = "file::"
WEIGHTS = "weights::"

# Packages whose registered functions and component factories a config may use.
TRUSTED_PACKAGES = {"spacy", "spacy_transformers", "thinc", "spacy_legacy"}
# Files a Hugging Face tokenizer may consist of; no Python files.
TOKENIZER_FILES = {
    "kwargs", "added_tokens.json", "tokenizer_config.json", "special_tokens_map.json",
    "tokenizer.json", "spm.model", "sentencepiece.bpe.model", "vocab.txt", "vocab.json",
    "merges.txt",
}
CODE_SUFFIXES = {
    ".py", ".pyc", ".pyo", ".pyx", ".pxd", ".pth", ".so", ".pyd", ".dll", ".dylib",
    ".sh", ".exe",
}
# Converting and loading keep the whole pipeline in memory (several copies), so
# cap its size: also guards against zip bombs and disk-filling .safetensors files.
MAX_SIZE = 4 * 1024 ** 3
NLP_HOOKS = ("before_creation", "after_creation", "after_pipeline_creation")
SHIM_KEYS = {"config", "state", "tokenizer", "_init_tokenizer_config", "_init_transformer_config"}


class UnsafeModelError(ValueError):
    """The model contains something that could run code, or is malformed."""


# ------------------------------------------------------------------ checks

def check_relpath(rel):
    path = PurePosixPath(rel)
    if not rel or path.is_absolute() or ".." in path.parts or "\\" in rel or "\0" in rel:
        raise UnsafeModelError(f"unsafe path in model: {rel!r}")
    if path.suffix.lower() in CODE_SUFFIXES:
        raise UnsafeModelError(f"code file in model data: {rel!r}")


def check_config(config_text):
    """Allow only functions and factories registered by trusted packages."""
    import spacy_transformers  # noqa: F401  (registers its functions and registries)
    from spacy.pipeline.factories import register_factories
    from spacy.util import get_lang_class, registry
    from thinc.config import Config

    try:
        cfg = Config().from_str(config_text, interpolate=False)
    except Exception as e:
        raise UnsafeModelError(f"config.cfg cannot be parsed: {e}") from None

    def trusted(func):
        return getattr(func, "__module__", "").split(".")[0] in TRUSTED_PACKAGES

    def walk(node, where):
        if isinstance(node, (list, tuple)):
            for i, item in enumerate(node):
                walk(item, f"{where}[{i}]")
            return
        if not isinstance(node, dict):
            return
        for key, value in node.items():
            if key.startswith("@"):
                reg = key[1:]
                if not (isinstance(value, str) and registry.has(reg, value) and trusted(registry.get(reg, value))):
                    raise UnsafeModelError(f"config [{where}] uses an unknown or untrusted function {key} = {value!r}")
            walk(value, f"{where}.{key}" if where else key)

    walk(cfg, "")
    for hook in NLP_HOOKS:
        if cfg.get("nlp", {}).get(hook) is not None:
            raise UnsafeModelError(f"config [nlp] sets {hook}, which is not allowed")

    register_factories()  # spaCy registers its built-in factories lazily
    try:
        lang_cls = get_lang_class(cfg["nlp"]["lang"])
    except Exception:
        raise UnsafeModelError(f"unsupported language {cfg.get('nlp', {}).get('lang')!r}") from None
    for name, comp in cfg.get("components", {}).items():
        if "source" in comp:
            raise UnsafeModelError(f"component {name!r} is sourced from another pipeline")
        factory = comp.get("factory")
        if not isinstance(factory, str) or not lang_cls.has_factory(factory):
            raise UnsafeModelError(f"component {name!r} uses an unknown factory {factory!r} (custom code?)")
        internal = lang_cls.get_factory_name(factory)
        internal = internal if internal in registry.factories else factory
        if not trusted(registry.factories.get(internal)):
            raise UnsafeModelError(f"component {name!r} uses an untrusted factory {factory!r}")


def check_hf_shim(msg, where):
    """Reject Hugging Face configs and tokenizers that would load custom code."""
    if set(msg) - SHIM_KEYS:
        raise UnsafeModelError(f"{where}: unexpected transformer data {sorted(set(msg) - SHIM_KEYS)}")
    if not isinstance(msg.get("config"), dict) or not msg["config"] or not isinstance(msg.get("tokenizer"), dict):
        raise UnsafeModelError(f"{where}: malformed transformer data")
    # Only used to create a transformer from a Hugging Face name; a trained model has none.
    if msg.get("_init_tokenizer_config") or msg.get("_init_transformer_config"):
        raise UnsafeModelError(f"{where}: transformer data names a model to download")
    if "auto_map" in msg["config"]:
        raise UnsafeModelError(f"{where}: transformer config has auto_map (custom code)")
    for name, data in msg["tokenizer"].items():
        if name not in TOKENIZER_FILES:
            raise UnsafeModelError(f"{where}: unexpected tokenizer file {name!r}")
        if name == "kwargs":
            if not isinstance(data, dict) or set(data) - {"use_fast"}:
                raise UnsafeModelError(f"{where}: unexpected tokenizer options {data!r}")
        elif not isinstance(data, bytes):
            raise UnsafeModelError(f"{where}: malformed tokenizer file {name!r}")
        elif name.endswith(".json") and b"auto_map" in data:
            raise UnsafeModelError(f"{where}: tokenizer file {name} has auto_map (custom code)")


def hf_shims(rel, data):
    """Return (model msg, [(node, shim, shim msg)]) for a thinc model holding HF shims."""
    if PurePosixPath(rel).name != "model":
        return None, []
    try:
        outer = srsly.msgpack_loads(data)
    except Exception:
        return None, []
    if not isinstance(outer, dict) or not isinstance(outer.get("shims"), list):
        return None, []
    found = []
    for n, node_shims in enumerate(outer["shims"]):
        for s, shim_bytes in enumerate(node_shims):
            try:
                msg = srsly.msgpack_loads(shim_bytes)
            except Exception:
                raise UnsafeModelError(f"{rel}: malformed transformer data") from None
            if isinstance(msg, dict) and "state" in msg:
                found.append((n, s, msg))
    return outer, found


def warn_requirements(meta):
    """Warn when installed packages do not match the versions the model was built for.

    E.g. a model trained with spacy-transformers 2.x loads with 1.x, but its
    predictions can differ slightly.
    """
    for spec in meta.get("requirements", []):
        try:
            req = Requirement(spec)
            installed = version(req.name)
        except (InvalidRequirement, PackageNotFoundError, TypeError):
            continue
        if not req.specifier.contains(installed, prereleases=True):
            print(f"Warning: the model was built for {spec}, but {req.name} {installed} is installed; "
                  "its predictions may differ slightly from the original.", file=sys.stderr)


# ------------------------------------------------------------------ convert

def read_archive(path):
    """Return {relative path: bytes} of the spaCy pipeline inside a .whl or .zip.

    A model wheel keeps the pipeline in <package>/<package>-<version>/; a zip can
    hold the pipeline folder at any depth. Either way the archive must contain
    exactly one config.cfg, and its folder is the pipeline.
    """
    try:
        zf = zipfile.ZipFile(path)
    except zipfile.BadZipFile:
        raise UnsafeModelError("input is not a .whl or .zip archive") from None
    with zf:
        # skip macOS resource forks and hidden entries such as .git/ or .gitattributes
        infos = [i for i in zf.infolist() if not i.is_dir() and not any(
            part.startswith(".") or part == "__MACOSX" for part in PurePosixPath(i.filename).parts)]
        if sum(i.file_size for i in infos) > MAX_SIZE:
            raise UnsafeModelError(f"archive is larger than {MAX_SIZE // 1024 ** 3} GB when uncompressed")
        roots = [i.filename[:-len("config.cfg")] for i in infos
                 if PurePosixPath(i.filename).name == "config.cfg"]
        if len(roots) != 1:
            raise UnsafeModelError(f"expected one spaCy pipeline (one config.cfg) in the archive, found {len(roots)}")
        root = roots[0]
        files = {}
        for info in infos:
            if not info.filename.startswith(root):
                continue
            rel = info.filename[len(root):]
            # spaCy reads only these top-level files; skip README, LICENSE, bundled wheels, ...
            if "/" not in rel and rel not in ("config.cfg", "meta.json", "tokenizer"):
                continue
            check_relpath(rel)
            files[rel] = zf.read(info)  # in memory only: nothing is extracted, installed or imported
    if "meta.json" not in files:
        raise UnsafeModelError("the pipeline folder has no meta.json")
    return files


def state_to_tensors(state):
    if not state:
        return {}
    if not isinstance(state, bytes):
        raise UnsafeModelError("transformer weights are malformed")
    if state[:2] == b"PK":  # torch.save archive: restricted unpickler, tensors and containers only
        # weights_only is only safe from torch 2.6 on (CVE-2025-32434); macros.xml pins torch for this.
        try:
            state_dict = torch.load(io.BytesIO(state), map_location="cpu", weights_only=True)
        except Exception as e:
            lines = [line.strip() for line in str(e).splitlines() if line.strip()]
            reason = next((line for line in lines if "unsupported" in line.lower()), lines[0] if lines else "")
            raise UnsafeModelError(f"transformer weights contain more than plain tensors, refused ({reason[:200]})") from None
    else:  # spacy-transformers >= 2.0 stores safetensors
        try:
            state_dict = safetensors_load(state)
        except Exception:
            raise UnsafeModelError("transformer weights are neither a torch.save archive nor safetensors") from None
    if not isinstance(state_dict, dict) or not all(isinstance(v, torch.Tensor) for v in state_dict.values()):
        raise UnsafeModelError("transformer weights are not a plain state dict")
    # clone: safetensors refuses tensors that share memory (e.g. tied embeddings)
    return {k: v.detach().contiguous().clone() for k, v in state_dict.items()}


def bytes_tensor(data):
    return torch.frombuffer(bytearray(data), dtype=torch.uint8) if data else torch.zeros(0, dtype=torch.uint8)


def convert(archive_path, out_path):
    files = read_archive(archive_path)
    check_config(files["config.cfg"].decode("utf8"))
    tensors = {}
    for rel, data in files.items():
        outer, shims = hf_shims(rel, data)
        for n, s, msg in shims:
            check_hf_shim(msg, rel)
            for param, tensor in state_to_tensors(msg["state"]).items():
                tensors[f"{WEIGHTS}{rel}::{n}::{s}::{param}"] = tensor
            msg["state"] = b""
            outer["shims"][n][s] = srsly.msgpack_dumps(msg)
        if shims:
            data = srsly.msgpack_dumps(outer)
        tensors[FILE + rel] = bytes_tensor(data)
    meta = json.loads(files["meta.json"])
    warn_requirements(meta)
    save_file(tensors, out_path, metadata={
        "format": FORMAT,
        "name": f"{meta.get('lang')}_{meta.get('name')}",
        "version": str(meta.get("version")),
        "spacy_version": str(meta.get("spacy_version")),
        "pipeline": json.dumps(meta.get("pipeline", [])),
    })
    return meta


# ------------------------------------------------------------------ load

def read_model(path):
    """Read and check a spacy-safetensors file: (files, weights, metadata)."""
    if Path(path).stat().st_size > MAX_SIZE:
        raise UnsafeModelError(f"{path} is larger than {MAX_SIZE // 1024 ** 3} GB")
    try:
        with safe_open(path, framework="pt") as f:
            metadata = f.metadata() or {}
    except Exception as e:
        raise UnsafeModelError(f"{path} is not a safetensors file: {e}") from None
    if metadata.get("format") != FORMAT:
        raise UnsafeModelError(f"{path} is not a spaCy pipeline converted to safetensors (format {FORMAT})")
    files, weights = {}, {}
    for key, tensor in load_file(path).items():
        if key.startswith(FILE):
            rel = key[len(FILE):]
            check_relpath(rel)
            if tensor.dtype != torch.uint8 or tensor.dim() != 1:
                raise UnsafeModelError(f"malformed file entry {key!r}")
            files[rel] = tensor.numpy().tobytes()
        elif key.startswith(WEIGHTS):
            parts = key[len(WEIGHTS):].split("::", 3)
            if len(parts) != 4 or not parts[1].isdigit() or not parts[2].isdigit():
                raise UnsafeModelError(f"malformed weight entry {key!r}")
            rel, n, s, param = parts
            weights.setdefault((rel, int(n), int(s)), {})[param] = tensor
        else:
            raise UnsafeModelError(f"unexpected entry {key!r}")
    if "config.cfg" not in files or "meta.json" not in files:
        raise UnsafeModelError("file has no config.cfg or meta.json")
    return files, weights, metadata


def load(path, **spacy_load_kwargs):
    """Load a pipeline written by convert(). Safe to use on untrusted files."""
    import spacy

    files, weights, _ = read_model(path)
    warn_requirements(json.loads(files["meta.json"]))
    check_config(files["config.cfg"].decode("utf8"))

    used = set()  # (rel, node, shim) of every transformer
    for rel, data in list(files.items()):
        outer, shims = hf_shims(rel, data)
        for n, s, msg in shims:
            check_hf_shim(msg, rel)
            if msg["state"]:  # weights only ever come from safetensors tensors
                raise UnsafeModelError(f"{rel}: embedded transformer weight blob is not allowed")
            if (rel, n, s) not in weights:
                raise UnsafeModelError(f"{rel}: transformer weights are missing")
            used.add((rel, n, s))
            # spacy-transformers >= 2.0 reads safetensors state natively (HFShim.from_bytes).
            msg["state"] = save(weights[(rel, n, s)])
            outer["shims"][n][s] = srsly.msgpack_dumps(msg)
        if shims:
            files[rel] = srsly.msgpack_dumps(outer)
    if set(weights) - used:
        raise UnsafeModelError("transformer weights without a matching model file")

    # tempfile honours $TMPDIR, which Galaxy points into the job directory.
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp).resolve()
        for rel, data in files.items():
            dest = (root / rel).resolve()
            if root not in dest.parents:
                raise UnsafeModelError(f"unsafe path in model: {rel!r}")
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(data)
        return spacy.load(root, **spacy_load_kwargs)


# ------------------------------------------------------------------ CLI

def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("convert", help="convert a spaCy model (.whl or zipped folder) to safetensors")
    p.add_argument("archive")
    p.add_argument("output")
    p = sub.add_parser("info", help="check a converted model and print its metadata")
    p.add_argument("model")
    args = parser.parse_args(argv)
    try:
        if args.command == "convert":
            meta = convert(args.archive, args.output)
            print(f"Converted {meta.get('lang')}_{meta.get('name')} {meta.get('version')} "
                  f"(pipeline: {', '.join(meta.get('pipeline', []))})")
        else:
            files, weights, metadata = read_model(args.model)
            check_config(files["config.cfg"].decode("utf8"))
            print(json.dumps({**metadata, "files": len(files), "transformers": len(weights)}, indent=2))
    except UnsafeModelError as e:
        sys.exit(f"Error: {e}")


if __name__ == "__main__":
    main()
