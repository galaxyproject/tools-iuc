"""Shared VCF/TSV input validation, GRCh38/GRCm38 guards, client retries, and AnnData sanitization for AlphaGenome 2."""

from __future__ import annotations

import argparse
import csv
import gzip
import itertools
import json
import logging
import os
import re
import sys
import tempfile
import time
from collections.abc import Callable, Iterator, Mapping
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import anndata
import grpc
import numpy as np
import pandas as pd
import pyfaidx
import scipy.sparse
from alphagenome.models.v2 import dna_client as v2_client
from alphagenome.models.v2 import gene_counts_condition
from alphagenome.models.v2 import model_condition

__version__ = "2.1.0"

_ENSEMBL_RE = re.compile(r"^ENS[A-Z]*G[0-9]{11}$")
_HUMAN_ENSEMBL_RE = re.compile(r"^ENSG[0-9]{11}$")
_MOUSE_ENSEMBL_RE = re.compile(r"^ENSMUSG[0-9]{11}$")
_ACGT_RE = re.compile(r"^[ACGT]+$")

SEQUENCE_LENGTH_MAP = {
    "16KB": 16_384,
    "128KB": 131_072,
    "512KB": 524_288,
    "1MB": 1_048_576,
}

ORGANISM_MAP = {
    "human": v2_client.Organism.HOMO_SAPIENS,
    "mouse": v2_client.Organism.MUS_MUSCULUS,
}

MODEL_VERSION_MAP = {
    "ALL_FOLDS": v2_client.ModelVersion.ALL_FOLDS,
    "FOLD_1": v2_client.ModelVersion.FOLD_1,
}

GRCH38_CHROM_LENGTHS = {
    "chr1": 248_956_422,
    "chr2": 242_193_529,
    "chr3": 198_295_559,
    "chr4": 190_214_555,
    "chr5": 181_538_259,
    "chr6": 170_805_979,
    "chr7": 159_345_973,
    "chr8": 145_138_636,
    "chr9": 138_394_717,
    "chr10": 133_797_422,
    "chr11": 135_086_622,
    "chr12": 133_275_309,
    "chr13": 114_364_328,
    "chr14": 107_043_718,
    "chr15": 101_991_189,
    "chr16": 90_338_345,
    "chr17": 83_257_441,
    "chr18": 80_373_285,
    "chr19": 58_617_616,
    "chr20": 64_444_167,
    "chr21": 46_709_983,
    "chr22": 50_818_468,
    "chrX": 156_040_895,
    "chrY": 57_227_415,
    "chrM": 16_569,
}

GRCM38_CHROM_LENGTHS = {
    "chr1": 195_471_971,
    "chr2": 182_113_224,
    "chr3": 160_039_680,
    "chr4": 156_508_116,
    "chr5": 151_834_684,
    "chr6": 149_736_546,
    "chr7": 145_441_459,
    "chr8": 129_401_213,
    "chr9": 124_595_110,
    "chr10": 130_694_993,
    "chr11": 122_082_543,
    "chr12": 120_129_022,
    "chr13": 120_421_639,
    "chr14": 124_902_244,
    "chr15": 104_043_685,
    "chr16": 98_207_768,
    "chr17": 94_987_271,
    "chr18": 90_702_639,
    "chr19": 61_431_566,
    "chrX": 171_031_299,
    "chrY": 91_744_698,
    "chrM": 16_299,
}


def create_v2_client(api_key: str, model_version: str = "ALL_FOLDS") -> Any:
    """Create authenticated AlphaGenome 2 gRPC client."""
    mv = MODEL_VERSION_MAP[model_version]
    return v2_client.create(api_key, model_version=mv, timeout=120.0)


def call_with_retries(fn: Callable[[], Any], *, label: str, max_attempts: int = 4) -> Any:
    """Retry transient gRPC/network errors while fast-failing deterministic ValueError and PermissionError."""
    for attempt in range(max_attempts):
        try:
            return fn()
        except (ValueError, PermissionError):
            raise
        except grpc.RpcError as rpc_ex:
            code = rpc_ex.code() if hasattr(rpc_ex, "code") else None
            details = rpc_ex.details() if hasattr(rpc_ex, "details") else str(rpc_ex)
            if code in (grpc.StatusCode.UNAUTHENTICATED, grpc.StatusCode.PERMISSION_DENIED):
                raise PermissionError(f"{label} failed ({code.name}): {details}") from rpc_ex
            if code in (
                grpc.StatusCode.INVALID_ARGUMENT,
                grpc.StatusCode.NOT_FOUND,
                grpc.StatusCode.OUT_OF_RANGE,
                grpc.StatusCode.UNIMPLEMENTED,
            ):
                raise ValueError(f"{label} invalid request ({code.name}): {details}") from rpc_ex
            if attempt == max_attempts - 1:
                raise RuntimeError(f"{label} failed after {max_attempts} attempts: {details}") from rpc_ex
            time.sleep(min(20.0, 2.0 * (2**attempt)))
        except Exception as ex:
            if attempt == max_attempts - 1:
                raise RuntimeError(f"{label} failed after {max_attempts} attempts: {ex}") from ex
            time.sleep(min(20.0, 2.0 * (2**attempt)))
    raise RuntimeError("unreachable")


def run_batched_with_fallback(
    items: list[Any],
    *,
    batch_size: int,
    batch_fn: Callable[[list[Any]], list[Any]],
    single_fn: Callable[[Any], Any],
    item_label_fn: Callable[[Any], str],
    batch_label: str,
) -> list[Any | None]:
    """Execute batch_fn over slices of items and fall back per item to single_fn on batch errors."""
    results: list[Any | None] = []
    for c0 in range(0, len(items), batch_size):
        chunk = items[c0:c0 + batch_size]
        try:
            chunk_out = call_with_retries(
                lambda ch=chunk: batch_fn(ch),
                label=f"{batch_label} batch {c0}",
            )
            results.extend(chunk_out)
        except PermissionError:
            raise
        except Exception as batch_ex:
            logging.warning("%s batch %d failed (%s); falling back per item", batch_label, c0, batch_ex)
            for item in chunk:
                lbl = item_label_fn(item)
                try:
                    results.append(
                        call_with_retries(
                            lambda it=item: single_fn(it),
                            label=f"{batch_label} single {lbl}",
                            max_attempts=4,
                        )
                    )
                except PermissionError:
                    raise
                except Exception as single_ex:
                    logging.warning("Unscored %s %s: %s", batch_label, lbl, single_ex)
                    results.append(None)
    return results


def strip_ensembl_version(gene_id: object) -> str:
    """Return versionless Ensembl gene ID stripping both _PAR_Y and .version."""
    if gene_id is None:
        return ""
    if isinstance(gene_id, float) and np.isnan(gene_id):
        return ""
    s = str(gene_id).strip()
    if not s or s.lower() in ("nan", "none", "."):
        return ""
    return s.removesuffix("_PAR_Y").split(".", 1)[0].removesuffix("_PAR_Y")


def resolve_ensembl_gene_ids(
    var_df: pd.DataFrame,
    *,
    gene_id_col: str | None = None,
    symbol_to_ensg: Mapping[str, str] | None = None,
) -> list[str | None]:
    """Select the var source with the highest full-vector Ensembl ID count and map remaining symbols."""
    if gene_id_col is not None and gene_id_col.strip():
        if gene_id_col not in var_df.columns:
            raise KeyError(f"gene_id_col {gene_id_col!r} not found in adata.var columns")
        raw_ids = var_df[gene_id_col].astype(str).tolist()
    else:
        candidates: list[list[str]] = [[str(x) for x in var_df.index]]
        for cand_col in ("ensembl_id", "feature_id", "gene_ids", "gene_id"):
            if cand_col in var_df.columns:
                candidates.append(var_df[cand_col].astype(str).tolist())
        raw_ids = max(
            candidates,
            key=lambda seq: sum(1 for x in seq if _HUMAN_ENSEMBL_RE.match(strip_ensembl_version(x))),
        )

    cleaned_ids: list[str | None] = []
    for raw_g in raw_ids:
        stripped = strip_ensembl_version(raw_g)
        if _HUMAN_ENSEMBL_RE.match(stripped):
            cleaned_ids.append(stripped)
        elif symbol_to_ensg is not None and raw_g in symbol_to_ensg:
            mapped = strip_ensembl_version(symbol_to_ensg[raw_g])
            cleaned_ids.append(mapped if _HUMAN_ENSEMBL_RE.match(mapped) else None)
        else:
            cleaned_ids.append(None)
    return cleaned_ids


def sanitize_anndata(
    adata: anndata.AnnData,
    *,
    n_cells: int = 256,
    seed: int = 20261204,
    gene_id_col: str | None = None,
    symbol_to_ensg: Mapping[str, str] | None = None,
    use_raw: bool = False,
    layer: str | None = None,
    label_key: str | None = None,
    label_value: str | None = None,
    min_genes_per_cell: int = 1,
) -> anndata.AnnData:
    """Validate and normalize raw integer UMI AnnData to pass gene_counts_condition.from_anndata."""
    if n_cells <= 0 or n_cells > 256:
        raise ValueError(f"n_cells must be in 1..256, got {n_cells}")
    if layer is not None and not layer.strip():
        layer = None
    if gene_id_col is not None and not gene_id_col.strip():
        gene_id_col = None
    if label_key is not None and not label_key.strip():
        label_key = None
    if label_value is not None and not label_value.strip():
        label_value = None
    if use_raw and layer is not None:
        raise ValueError("Cannot specify both use_raw and layer simultaneously")
    if (label_key is None) != (label_value is None):
        raise ValueError("Must provide both label_key and label_value together (or neither)")

    obs_mask = np.ones(adata.n_obs, dtype=bool)
    if label_key is not None:
        if label_key not in adata.obs.columns:
            raise KeyError(f"label_key {label_key!r} not in adata.obs")
        obs_mask = (adata.obs[label_key].astype(str) == str(label_value)).to_numpy()
    sub = adata[obs_mask]
    if sub.n_obs == 0:
        raise ValueError("No cells remain after label filter")

    if use_raw:
        if sub.raw is None:
            raise ValueError("use_raw=True requested, but adata.raw is None")
        mat = sub.raw.X
        var_df = sub.raw.var
    elif layer is not None:
        if layer not in sub.layers:
            raise KeyError(f"layer {layer!r} not in adata.layers")
        mat = sub.layers[layer]
        var_df = sub.var
    else:
        mat = sub.X
        var_df = sub.var

    if hasattr(mat, "dtype") and mat.dtype == np.dtype(bool):
        raise ValueError("counts must be raw integer UMI counts; boolean matrices are not valid")
    csr = mat.tocsr().copy() if scipy.sparse.issparse(mat) else scipy.sparse.csr_matrix(mat)
    if csr.data.dtype == np.dtype(bool):
        raise ValueError("counts must be raw integer UMI counts; boolean matrices are not valid")
    csr.eliminate_zeros()
    if csr.nnz == 0:
        raise ValueError("Count matrix has zero non-zero entries")

    data = csr.data
    if np.issubdtype(data.dtype, np.floating):
        if not np.all(np.isfinite(data)):
            raise ValueError("Count matrix contains NaN or Inf")
        if np.any(data < 0) or not np.all(data == np.trunc(data)):
            raise ValueError("counts must be raw integer UMI counts; found negative or non-integer float values")
    elif np.any(data < 0):
        raise ValueError("counts must be raw integer UMI counts; found negative values")

    if np.any(data >= np.iinfo(np.int32).max):
        raise ValueError("Count exceeds int32 maximum")
    csr = scipy.sparse.csr_matrix((data.astype(np.int32), csr.indices, csr.indptr), shape=csr.shape)
    csr.eliminate_zeros()

    cleaned_ids = resolve_ensembl_gene_ids(var_df, gene_id_col=gene_id_col, symbol_to_ensg=symbol_to_ensg)
    valid_cols = [idx for idx, gid in enumerate(cleaned_ids) if gid is not None]
    if not valid_cols:
        raise ValueError("No valid human ENSG gene IDs found in var_names or candidate gene_id columns")
    if len(valid_cols) * 2 < len(cleaned_ids):
        raise ValueError(
            f"Only {len(valid_cols)}/{len(cleaned_ids)} features (< 50%) resolved to human ENSG IDs; "
            "specify --gene-id-col pointing to the Ensembl ID column in adata.var"
        )

    csr = csr[:, valid_cols]
    kept_ids = [cleaned_ids[idx] for idx in valid_cols]

    unique_ids: list[str] = []
    id_to_new_col: dict[str, int] = {}
    col_map = np.empty(len(kept_ids), dtype=np.int32)
    for j, gid in enumerate(kept_ids):
        assert gid is not None
        if gid not in id_to_new_col:
            id_to_new_col[gid] = len(unique_ids)
            unique_ids.append(gid)
        col_map[j] = id_to_new_col[gid]

    if len(unique_ids) != len(kept_ids):
        agg = scipy.sparse.csr_matrix(
            (np.ones(len(kept_ids), dtype=np.int32), (col_map, np.arange(len(kept_ids), dtype=np.int32))),
            shape=(len(unique_ids), len(kept_ids)),
        )
        csr = (csr @ agg.T).tocsr()
        csr.eliminate_zeros()

    nnz_per_cell = np.diff(csr.indptr)
    cell_keep = nnz_per_cell >= max(1, min_genes_per_cell)
    if not np.any(cell_keep):
        raise ValueError(f"No cells pass min_genes_per_cell={min_genes_per_cell}")
    csr = csr[cell_keep]
    kept_obs = sub.obs.iloc[np.where(cell_keep)[0]].copy()

    if csr.shape[0] > n_cells:
        rng = np.random.default_rng(seed)
        chosen = np.sort(rng.choice(csr.shape[0], size=n_cells, replace=False))
        csr = csr[chosen]
        kept_obs = kept_obs.iloc[chosen].copy()

    csr = scipy.sparse.csr_matrix(
        (csr.data.astype(np.int32), csr.indices.astype(np.int32), csr.indptr.astype(np.int32)),
        shape=csr.shape,
    )
    csr.eliminate_zeros()
    out = anndata.AnnData(X=csr, obs=kept_obs, var=pd.DataFrame(index=unique_ids))
    gene_counts_condition.from_anndata(out)
    return out


def add_v2_conditioning_args(parser: argparse.ArgumentParser) -> None:
    """Register shared reference CURIE vs. single-cell .h5ad CLI options."""
    parser.add_argument("--condition", default=None, help="Reference ontology condition CURIE (e.g. EFO:0002784)")
    parser.add_argument("--cell-h5ad", default=None, help="Single-cell raw-UMI .h5ad path for cell_conditioning")
    parser.add_argument("--cell-condition-name", default="custom_single_cell", help="Condition label for .h5ad mode")
    parser.add_argument("--n-cells", type=int, default=256, help="Max cells to subsample from .h5ad (1..256)")
    parser.add_argument("--gene-id-col", default=None, help="Optional Ensembl gene ID column in adata.var")
    parser.add_argument("--layer", default=None, help="Optional raw count layer in adata.layers")
    parser.add_argument("--use-raw", action="store_true", help="Read raw counts from adata.raw.X")


@dataclass(frozen=True)
class ConditioningSpec:
    """Validated reference CURIE or sanitized single-cell AnnData conditioning descriptor."""

    mode: str
    label: str
    cell_conditioning: anndata.AnnData | None = None

    def batch_kwargs(self, n: int) -> dict[str, Any]:
        if self.cell_conditioning is not None:
            return {
                "conditions": None,
                "cell_conditionings": [self.cell_conditioning] * n,
                "cell_condition_names": [self.label] * n,
            }
        return {
            "conditions": [self.label] * n,
            "cell_conditionings": None,
            "cell_condition_names": None,
        }

    def single_kwargs(self) -> dict[str, Any]:
        if self.cell_conditioning is not None:
            return {
                "condition": None,
                "cell_conditioning": self.cell_conditioning,
                "cell_condition_name": self.label,
            }
        return {
            "condition": self.label,
            "cell_conditioning": None,
            "cell_condition_name": None,
        }


def build_conditioning_spec(
    *,
    condition: str | None,
    cell_conditioning: anndata.AnnData | None,
    cell_condition_name: str | None,
    organism: str = "human",
) -> ConditioningSpec:
    """Validate reference vs. single-cell conditioning inputs and return a ConditioningSpec."""
    has_cond = bool(condition and str(condition).strip())
    if has_cond == (cell_conditioning is not None):
        raise ValueError("Specify exactly one of --condition or --cell-h5ad")
    if cell_conditioning is not None:
        if organism != "human":
            raise ValueError("Single-cell .h5ad cell_conditioning is only supported for human (HOMO_SAPIENS)")
        if not cell_condition_name or not str(cell_condition_name).strip():
            raise ValueError("--cell-condition-name is required when --cell-h5ad is provided")
        return ConditioningSpec(
            mode="single_cell",
            label=str(cell_condition_name).strip(),
            cell_conditioning=cell_conditioning,
        )
    cond_clean = str(condition).strip()
    model_condition.from_str(cond_clean)
    return ConditioningSpec(mode="reference", label=cond_clean, cell_conditioning=None)


def validate_conditioning_pair(
    *,
    condition: str | None,
    cell_conditioning: anndata.AnnData | None,
    cell_condition_name: str | None,
    organism: str = "human",
) -> tuple[str, str]:
    """Validate reference vs. single-cell conditioning inputs and return (cond_mode, cond_label)."""
    spec = build_conditioning_spec(
        condition=condition,
        cell_conditioning=cell_conditioning,
        cell_condition_name=cell_condition_name,
        organism=organism,
    )
    return spec.mode, spec.label


def prepare_v2_conditioning(args: argparse.Namespace) -> anndata.AnnData | None:
    """Validate CLI conditioning flags and sanitize --cell-h5ad before any API or fixture step."""
    has_cond = bool(args.condition and str(args.condition).strip())
    has_h5ad = bool(args.cell_h5ad and str(args.cell_h5ad).strip())
    if has_cond == has_h5ad:
        raise ValueError("Provide exactly one of --condition or --cell-h5ad")
    if not has_h5ad:
        model_condition.from_str(str(args.condition).strip())
        return None
    if args.organism != "human":
        raise ValueError("Single-cell .h5ad cell_conditioning is only supported for human (HOMO_SAPIENS)")
    if not args.cell_condition_name or not str(args.cell_condition_name).strip():
        raise ValueError("--cell-condition-name is required when --cell-h5ad is provided")
    raw_ad = anndata.read_h5ad(args.cell_h5ad)
    return sanitize_anndata(
        raw_ad,
        n_cells=args.n_cells,
        gene_id_col=args.gene_id_col,
        use_raw=args.use_raw,
        layer=args.layer,
    )


def _open_text_maybe_gzip(path: Path):
    with open(path, "rb") as raw:
        magic = raw.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt", encoding="utf-8")
    return open(path, "r", encoding="utf-8")


@contextmanager
def _open_fasta_readonly_safe(reference_fasta: Path | str | None) -> Iterator[pyfaidx.Fasta | None]:
    if not reference_fasta or not str(reference_fasta).strip():
        yield None
        return
    fa_path = Path(reference_fasta)
    fai_path = Path(f"{fa_path}.fai")
    if fai_path.is_file():
        fa = pyfaidx.Fasta(str(fa_path), rebuild=False)
        try:
            yield fa
        finally:
            fa.close()
        return
    with tempfile.TemporaryDirectory(prefix="ag2_fai_") as tmp_dir:
        tmp_fa = Path(tmp_dir) / "reference.fa"
        tmp_fa.symlink_to(fa_path.resolve())
        fa = pyfaidx.Fasta(str(tmp_fa))
        try:
            yield fa
        finally:
            fa.close()


def _parse_vcf_info(info_str: str) -> dict[str, str]:
    if not info_str or info_str == ".":
        return {}
    out: dict[str, str] = {}
    for item in info_str.split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            out[k.strip().upper()] = v.strip()
    return out


def _normalize_chrom(chrom: str) -> str:
    c = str(chrom).strip()
    if not c.startswith("chr") and (c.isdigit() or c in ("X", "Y", "M", "MT")):
        return "chrM" if c == "MT" else f"chr{c}"
    return "chrM" if c == "chrMT" else c


def _resolve_fasta_contig(fa: pyfaidx.Fasta, chrom: str) -> str | None:
    candidates = [chrom, chrom.removeprefix("chr")]
    if chrom == "chrM":
        candidates.extend(["MT", "M"])
    for cand in candidates:
        if cand in fa:
            return cand
    return None


def _is_tabular_coord_header(line: str) -> bool:
    if "\t" not in line:
        return False
    fields = {f.strip().lower() for f in line.split("\t")}
    return (
        bool(fields & {"chrom", "chromosome", "#chrom"})
        and bool(fields & {"pos", "position", "anchor"})
        and bool(fields & {"ref", "reference_bases"})
        and bool(fields & {"alt", "alternate_bases"})
    )


def _iter_raw_variant_records(
    path: Path,
    *,
    default_gid: str,
) -> Iterator[tuple[str, int, str, str, str, str]]:
    with _open_text_maybe_gzip(path) as fh:
        non_empty = (ln.rstrip("\r\n") for ln in fh if ln.strip())
        header_comments: list[str] = []
        first_body: str | None = None
        for ln in non_empty:
            if ln.startswith("#"):
                header_comments.append(ln)
            else:
                first_body = ln
                break

        is_vcf = any(
            ln.startswith("##fileformat=VCF") or ln.upper().startswith("#CHROM\tPOS\tID\tREF\tALT")
            for ln in header_comments
        )
        if not header_comments and first_body is None:
            raise ValueError(f"Input variant file is empty: {path}")

        if is_vcf:
            if first_body is None:
                raise ValueError(f"Input VCF has no variant records: {path}")
            for ln in itertools.chain([first_body], non_empty):
                if ln.startswith("#"):
                    continue
                parts = ln.split("\t")
                if len(parts) < 5:
                    raise ValueError(f"Malformed VCF data line (expected >= 5 columns): {ln[:120]!r}")
                chrom = _normalize_chrom(parts[0])
                pos = int(parts[1])
                ref = parts[3].strip().upper()
                alts_raw = [a.strip().upper() for a in parts[4].split(",")]
                info_map = _parse_vcf_info(parts[7] if len(parts) >= 8 else ".")
                row_gid = strip_ensembl_version(info_map.get("GENE_ID") or info_map.get("GENE") or "") or default_gid
                stratum = info_map.get("STRATUM", "")
                for alt in alts_raw:
                    if alt in ("*", ".") or alt.startswith("<"):
                        continue
                    yield (chrom, pos, ref, alt, row_gid, stratum)
        else:
            header_line = (
                header_comments[-1]
                if (header_comments and _is_tabular_coord_header(header_comments[-1]))
                else first_body
            )
            if header_line is None:
                raise ValueError(f"Input variant file is empty: {path}")
            body_iter = non_empty if header_line is first_body else (
                itertools.chain([first_body], non_empty) if first_body is not None else iter(())
            )
            clean_body = (ln for ln in body_iter if not ln.startswith("#"))
            reader = csv.DictReader(
                itertools.chain([header_line], clean_body),
                delimiter="\t",
                quoting=csv.QUOTE_NONE,
            )
            cols = list(reader.fieldnames or [])
            col_map = {c.strip().lower(): c for c in cols}
            pos_key = col_map.get("pos") or col_map.get("position") or col_map.get("anchor")
            chrom_key = col_map.get("chrom") or col_map.get("chromosome") or col_map.get("#chrom")
            ref_key = col_map.get("ref") or col_map.get("reference_bases")
            alt_key = col_map.get("alt") or col_map.get("alternate_bases")
            if not (chrom_key and pos_key and ref_key and alt_key):
                raise ValueError(f"Tabular variant input requires chrom, pos, ref, alt columns; found {cols}")
            gene_key = col_map.get("gene_id") or col_map.get("gene") or col_map.get("target_gene_id")
            stratum_key = col_map.get("stratum")
            for row in reader:
                chrom = _normalize_chrom(row[chrom_key] or "")
                pos = int(str(row[pos_key] or "").strip())
                ref = str(row[ref_key] or "").strip().upper()
                alts_raw = [a.strip().upper() for a in str(row[alt_key] or "").split(",")]
                raw_gid = (row.get(gene_key) or "") if gene_key else ""
                row_gid = strip_ensembl_version(raw_gid) or default_gid
                stratum = str(row.get(stratum_key) or "").strip() if stratum_key else ""
                for alt in alts_raw:
                    if alt in ("*", ".") or alt.startswith("<"):
                        continue
                    yield (chrom, pos, ref, alt, row_gid, stratum)


def load_and_validate_variants(
    path: Path | str,
    *,
    max_variants: int = 10_000,
    window_bp: int = 1_048_576,
    reference_fasta: Path | str | None = None,
    organism: str = "human",
    snv_only: bool = False,
    indel_policy: str = "error",
    default_gene_id: str | None = None,
) -> pd.DataFrame:
    """Parse VCF/BGZF/TSV (including Galaxy .dat paths) and validate window bounds and optional REF bases."""
    path = Path(path)
    if indel_policy not in ("error", "skip"):
        raise ValueError(f"indel_policy must be 'error' or 'skip', got {indel_policy!r}")
    if max_variants < 1:
        raise ValueError(f"max_variants must be >= 1, got {max_variants}")

    gene_re = (
        _HUMAN_ENSEMBL_RE if organism == "human" else (_MOUSE_ENSEMBL_RE if organism == "mouse" else _ENSEMBL_RE)
    )
    default_gid = strip_ensembl_version(default_gene_id) if default_gene_id else ""
    if default_gid and not gene_re.match(default_gid):
        raise ValueError(f"Invalid Ensembl target gene ID for organism={organism!r}: {default_gene_id!r}")

    half_win = window_bp // 2
    validated_rows: list[dict[str, object]] = []
    chrom_lengths = GRCH38_CHROM_LENGTHS if organism == "human" else (
        GRCM38_CHROM_LENGTHS if organism == "mouse" else None
    )

    with _open_fasta_readonly_safe(reference_fasta) as fa:
        for chrom, pos, ref, alt, row_gid, stratum in _iter_raw_variant_records(path, default_gid=default_gid):
            if not _ACGT_RE.match(ref) or not _ACGT_RE.match(alt):
                raise ValueError(f"Non-ACGT allele at {chrom}:{pos} ({ref}>{alt})")
            if ref == alt:
                raise ValueError(f"Identical REF and ALT allele at {chrom}:{pos} ({ref}>{alt})")
            is_snv = len(ref) == 1 and len(alt) == 1
            if snv_only and not is_snv:
                if indel_policy == "skip":
                    continue
                raise ValueError(f"Non-SNV/indel variant {chrom}:{pos}:{ref}>{alt} is not supported in SNV-only mode")
            if row_gid and not gene_re.match(row_gid):
                raise ValueError(f"Invalid Ensembl gene_id {row_gid!r} for organism={organism!r} at {chrom}:{pos}")
            if len(validated_rows) >= max_variants:
                raise ValueError(
                    f"Input exceeds max_variants={max_variants}; increase --max-variants or split the input file"
                )

            start0 = pos - 1 - half_win
            end0 = pos - 1 + half_win
            ref_e = pos - 1 + len(ref)
            upper0 = max(end0, ref_e)
            if start0 < 0:
                raise ValueError(
                    f"Prediction window [{start0}, {end0}) around {chrom}:{pos} extends below 0 "
                    f"(minimum 1-based pos is {half_win + 1})"
                )

            if chrom_lengths is not None and chrom not in chrom_lengths:
                raise ValueError(f"Unsupported {organism} chromosome {chrom!r} at {chrom}:{pos}")

            if fa is not None:
                fa_chrom = _resolve_fasta_contig(fa, chrom)
                if fa_chrom is None:
                    raise ValueError(f"Chromosome {chrom!r} not found in reference FASTA ({chrom}:{pos})")
                chrom_len = len(fa[fa_chrom])
                if upper0 > chrom_len:
                    raise ValueError(
                        f"Prediction window [{start0}, {upper0}) around {chrom}:{pos} "
                        f"exceeds {chrom} length {chrom_len}"
                    )
                ref_s = pos - 1
                obs_ref = str(fa[fa_chrom][ref_s:ref_e]).upper()
                if obs_ref != ref:
                    raise ValueError(
                        f"REF allele mismatch at {chrom}:{pos}: input has {ref!r}, reference FASTA has {obs_ref!r}"
                    )
            elif chrom_lengths is not None:
                chrom_len = chrom_lengths[chrom]
                if upper0 > chrom_len:
                    raise ValueError(
                        f"Prediction window [{start0}, {upper0}) around {chrom}:{pos} "
                        f"exceeds {chrom} length {chrom_len}"
                    )

            validated_rows.append(
                {
                    "variant_id": f"{chrom}:{pos}:{ref}>{alt}",
                    "chrom": chrom,
                    "pos": pos,
                    "ref": ref,
                    "alt": alt,
                    "gene_id": row_gid,
                    "stratum": stratum,
                }
            )

    if not validated_rows:
        raise ValueError("Zero valid variants remained after input validation")
    return pd.DataFrame(validated_rows)


def resolve_api_key(cli_api_key: str | None) -> str:
    """Resolve AlphaGenome API key from CLI argument or ALPHAGENOME_API_KEY env var without logging its value."""
    key = (cli_api_key or os.environ.get("ALPHAGENOME_API_KEY") or "").strip()
    if not key:
        raise RuntimeError(
            "No AlphaGenome API key provided. Configure ALPHAGENOME_API_KEY via Galaxy Tools Credentials."
        )
    return key


def load_fixture_block(fixture_path: Path | str, *, key: str | None = None) -> pd.DataFrame:
    """Load a tabular fixture JSON block while rejecting path traversal and missing keys."""
    fpath = Path(fixture_path)
    if ".." in fpath.parts:
        raise ValueError(f"Invalid path traversal in fixture path: {fixture_path!r}")
    payload = json.loads(fpath.read_text(encoding="utf-8"))
    if key is not None:
        if key not in payload:
            raise KeyError(f"Fixture {fixture_path!r} is missing required block {key!r}")
        block = payload[key]
    else:
        block = payload
    return pd.DataFrame(block["rows"], columns=block["columns"])


def write_filtered_fixture_tsv(
    fixture_path: Path | str,
    output_path: Path | str,
    *,
    keep_variant_ids: set[str] | None = None,
    key: str | None = None,
) -> pd.DataFrame:
    """Load tabular fixture JSON, reject path traversal, optionally filter by variant_id, and write TSV."""
    df = load_fixture_block(fixture_path, key=key)
    if keep_variant_ids is not None and "variant_id" in df.columns:
        df = df[df["variant_id"].isin(keep_variant_ids)].reset_index(drop=True)
    df.to_csv(output_path, sep="\t", index=False)
    return df


def run_cli(
    parse_fn: Callable[[], argparse.Namespace],
    run_fn: Callable[[argparse.Namespace], None],
) -> None:
    """Shared CLI entrypoint with standardized stderr logging and non-zero exit codes."""
    args = parse_fn()
    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="%(asctime)s - %(levelname)s - %(message)s",
        handlers=[logging.StreamHandler(sys.stderr)],
    )
    try:
        run_fn(args)
    except Exception as exc:
        logging.error("Fatal error: %s", exc)
        if args.verbose:
            logging.exception("Details:")
        sys.exit(1)
