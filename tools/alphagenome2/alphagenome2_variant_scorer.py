#!/usr/bin/env python3
"""AlphaGenome 2 (models.v2) 1-Mb Reference Ontology & Single-Cell (.h5ad) Variant Scorer for Galaxy."""

from __future__ import annotations

import argparse
import logging
from typing import Any

import anndata
import numpy as np
import pandas as pd
from alphagenome.data import genome
from alphagenome.models.v2 import variant_scorers as v2_scorers
from alphagenome2_common import (
    __version__,
    add_v2_conditioning_args,
    build_conditioning_spec,
    create_v2_client,
    load_and_validate_variants,
    load_fixture_block,
    MODEL_VERSION_MAP,
    ORGANISM_MAP,
    prepare_v2_conditioning,
    resolve_api_key,
    run_batched_with_fallback,
    run_cli,
    SEQUENCE_LENGTH_MAP,
    strip_ensembl_version,
)

DEFAULT_SCORER_KEYS = ["RNA_SEQ", "SC_GENE_EXPRESSION", "ATAC", "SC_ATAC"]

CORE_READOUT_SPECS: tuple[tuple[str, str, bool, bool], ...] = (
    ("RNA_SEQ", "rnaseq", True, True),
    ("SC_GENE_EXPRESSION", "sc_expr", True, False),
    ("SC_GENE_EXPRESSION_DENOISED", "sc_denoised", True, False),
    ("ATAC", "atac", False, False),
    ("SC_ATAC", "sc_atac", False, False),
)
CORE_OUTPUT_TYPES = {spec[0] for spec in CORE_READOUT_SPECS}


def _max_abs_and_signed(series: pd.Series) -> tuple[float, float]:
    if series.empty:
        return float("nan"), float("nan")
    vals = pd.to_numeric(series, errors="coerce").to_numpy(dtype=np.float64)
    vals = vals[np.isfinite(vals)]
    if vals.size == 0:
        return float("nan"), float("nan")
    abs_vals = np.abs(vals)
    idx = int(np.argmax(abs_vals))
    return float(abs_vals[idx]), float(vals[idx])


def _max_abs_or_nan(series: pd.Series) -> float:
    return _max_abs_and_signed(series)[0]


def _summarize_imputation_modes(tdf: pd.DataFrame, mask: pd.Series | None = None) -> str:
    if "imputation_mode" not in tdf.columns:
        return ""
    col = tdf["imputation_mode"] if mask is None else tdf.loc[mask, "imputation_mode"]
    modes = sorted({str(x).strip() for x in col.dropna().unique() if str(x).strip()})
    return ",".join(modes)


def _match_scorer_rows(tdf: pd.DataFrame, key: str) -> pd.Series:
    ot = tdf["output_type"].astype(str)
    if "variant_scorer" not in tdf.columns:
        return ot == key
    vs_col = tdf["variant_scorer"].astype(str)
    scorer_obj = v2_scorers.RECOMMENDED_VARIANT_SCORERS.get(key)
    if scorer_obj is not None:
        exact_mask = vs_col == str(scorer_obj)
        if bool(exact_mask.any()):
            return exact_mask
    is_pa = vs_col.str.contains("Polyadenylation", case=False, na=False)
    is_active = vs_col.str.contains("ActiveScorer|aggregation_type=ACTIVE_", case=False, regex=True, na=False)
    if key == "POLYADENYLATION":
        return is_pa
    if key.endswith("_ACTIVE"):
        return (ot == key[:-len("_ACTIVE")]) & is_active
    return (ot == key) & (~is_pa) & (~is_active)


def _resolve_scorer_keys(
    raw_keys: list[str] | None,
    *,
    is_single_cell: bool,
    organism: str = "human",
) -> list[str]:
    keys = list(dict.fromkeys(raw_keys)) if raw_keys else list(DEFAULT_SCORER_KEYS)
    if is_single_cell and not raw_keys and "SC_GENE_EXPRESSION_DENOISED" not in keys:
        keys.append("SC_GENE_EXPRESSION_DENOISED")
    if not is_single_cell and "SC_GENE_EXPRESSION_DENOISED" in keys:
        keys = [k for k in keys if k != "SC_GENE_EXPRESSION_DENOISED"]
        if not keys:
            raise ValueError(
                "SC_GENE_EXPRESSION_DENOISED is only supported with single-cell .h5ad cell_conditioning"
            )
        logging.warning("Dropped SC_GENE_EXPRESSION_DENOISED (requires single-cell .h5ad conditioning)")
    available = set(v2_scorers.RECOMMENDED_VARIANT_SCORERS.keys())
    org_proto_int = int(ORGANISM_MAP[organism].to_proto())
    for k in keys:
        if k not in available:
            raise ValueError(f"Unknown AlphaGenome 2 scorer {k!r}; available: {sorted(available)}")
        scorer_obj = v2_scorers.RECOMMENDED_VARIANT_SCORERS[k]
        supported_orgs = [
            int(x) for x in v2_scorers.SUPPORTED_ORGANISMS.get(scorer_obj.base_variant_scorer, ())
        ]
        if supported_orgs and org_proto_int not in supported_orgs:
            raise ValueError(f"Scorer {k!r} is not supported for organism={organism!r}")
    return keys


def summarize_tidy_variant_scores(
    tdf: pd.DataFrame | None,
    *,
    target_gene: str,
    extra_keys: list[str],
) -> dict[str, object]:
    """Summarize one variant's tidy_scores table into locus-max, target-eGene, and imputation columns."""
    out: dict[str, object] = {"imputation_mode": ""}
    if tdf is None or tdf.empty:
        for _, prefix, has_egene, _ in CORE_READOUT_SPECS:
            out[f"{prefix}_maxabs"] = np.nan
            if has_egene:
                out[f"{prefix}_egene_abs"] = np.nan
                out[f"{prefix}_egene_signed"] = np.nan
            out[f"{prefix}_imputation_mode"] = ""
        for ek in extra_keys:
            out[f"{ek.lower()}_maxabs"] = np.nan
            out[f"{ek.lower()}_imputation_mode"] = ""
        return out

    g_col = (
        tdf["gene_id"].map(strip_ensembl_version)
        if "gene_id" in tdf.columns
        else pd.Series("", index=tdf.index)
    )
    out["imputation_mode"] = _summarize_imputation_modes(tdf)

    for out_name, prefix, has_egene, _ in CORE_READOUT_SPECS:
        mask = _match_scorer_rows(tdf, out_name)
        out[f"{prefix}_maxabs"] = _max_abs_or_nan(tdf.loc[mask, "raw_score"])
        if has_egene:
            if target_gene:
                egene_scores = tdf.loc[mask & (g_col == target_gene), "raw_score"]
                eg_abs, eg_signed = _max_abs_and_signed(egene_scores)
                out[f"{prefix}_egene_abs"] = eg_abs
                out[f"{prefix}_egene_signed"] = eg_signed
            else:
                out[f"{prefix}_egene_abs"] = float("nan")
                out[f"{prefix}_egene_signed"] = float("nan")
        out[f"{prefix}_imputation_mode"] = _summarize_imputation_modes(tdf, mask)

    for ek in extra_keys:
        m_ek = _match_scorer_rows(tdf, ek)
        out[f"{ek.lower()}_maxabs"] = _max_abs_or_nan(tdf.loc[m_ek, "raw_score"])
        out[f"{ek.lower()}_imputation_mode"] = _summarize_imputation_modes(tdf, m_ek)
    return out


def score_v2_variants(
    client: Any,
    variants_df: pd.DataFrame,
    *,
    scorer_keys: list[str],
    window_bp: int,
    organism: str,
    model_version: str,
    condition: str | None = None,
    cell_conditioning: anndata.AnnData | None = None,
    cell_condition_name: str | None = None,
    batch_size: int = 50,
    max_workers: int = 5,
    collect_tidy: bool = False,
) -> tuple[pd.DataFrame, pd.DataFrame | None]:
    """Score variants with models.v2 score_variants and per-variant NaN fallback."""
    cond_spec = build_conditioning_spec(
        condition=condition,
        cell_conditioning=cell_conditioning,
        cell_condition_name=cell_condition_name,
        organism=organism,
    )
    cond_mode, cond_label = cond_spec.mode, cond_spec.label
    org_enum = ORGANISM_MAP[organism]
    scorers = [v2_scorers.RECOMMENDED_VARIANT_SCORERS[k] for k in scorer_keys]
    half_win = window_bp // 2
    extra_keys = [k for k in scorer_keys if k not in CORE_OUTPUT_TYPES]

    unique_work_items: list[tuple[tuple[str, int, str, str], str, genome.Interval, genome.Variant]] = []
    seen_vkeys: set[tuple[str, int, str, str]] = set()
    for r in variants_df.itertuples():
        vkey = (str(r.chrom), int(r.pos), str(r.ref), str(r.alt))
        if vkey in seen_vkeys:
            continue
        seen_vkeys.add(vkey)
        unique_work_items.append(
            (
                vkey,
                str(r.variant_id),
                genome.Interval(str(r.chrom), int(r.pos) - 1 - half_win, int(r.pos) - 1 + half_win),
                genome.Variant(str(r.chrom), int(r.pos), str(r.ref), str(r.alt)),
            )
        )

    all_ads = run_batched_with_fallback(
        unique_work_items,
        batch_size=batch_size,
        batch_fn=lambda chunk: client.score_variants(
            intervals=[it[2] for it in chunk],
            variants=[it[3] for it in chunk],
            variant_scorers=scorers,
            organism=org_enum,
            progress_bar=False,
            max_workers=max_workers,
            **cond_spec.batch_kwargs(len(chunk)),
        ),
        single_fn=lambda it: client.score_variant(
            interval=it[2],
            variant=it[3],
            variant_scorers=scorers,
            organism=org_enum,
            **cond_spec.single_kwargs(),
        ),
        item_label_fn=lambda it: it[1],
        batch_label="v2 score_variants",
    )

    tdf_by_key: dict[tuple[str, int, str, str], pd.DataFrame | None] = {}
    tidy_chunks: list[pd.DataFrame] = []
    for (vkey, vid_label, _, _), var_ads in zip(unique_work_items, all_ads, strict=True):
        tdf = (
            v2_scorers.tidy_scores(
                var_ads,
                match_gene_strand=True,
                include_extended_metadata=True,
                stringify_objects=True,
            )
            if var_ads is not None
            else None
        )
        tdf_by_key[vkey] = tdf
        if collect_tidy and tdf is not None and not tdf.empty:
            t_copy = tdf.copy()
            if "variant_id" not in t_copy.columns:
                t_copy.insert(0, "variant_id", vid_label)
            tidy_chunks.append(t_copy)

    rows: list[dict[str, object]] = []
    for r in variants_df.itertuples():
        vkey = (str(r.chrom), int(r.pos), str(r.ref), str(r.alt))
        tdf = tdf_by_key[vkey]
        target_gene = strip_ensembl_version(getattr(r, "gene_id", ""))
        row: dict[str, object] = {
            "variant_id": str(r.variant_id),
            "chrom": str(r.chrom),
            "pos": int(r.pos),
            "ref": str(r.ref),
            "alt": str(r.alt),
            "gene_id": target_gene,
            "stratum": str(r.stratum),
            "conditioning_mode": cond_mode,
            "condition_label": cond_label,
            "model_version": model_version,
        }
        row.update(summarize_tidy_variant_scores(tdf, target_gene=target_gene, extra_keys=extra_keys))
        rows.append(row)

    summary_df = pd.DataFrame(rows)
    if all(v is None for v in all_ads):
        raise RuntimeError(
            "All variants failed AlphaGenome 2 scoring. Check API key, condition CURIE, and connectivity."
        )

    tidy_df = pd.concat(tidy_chunks, ignore_index=True) if (collect_tidy and tidy_chunks) else pd.DataFrame()
    return summary_df, (tidy_df if collect_tidy else None)


def run(args: argparse.Namespace) -> None:
    clean_adata = prepare_v2_conditioning(args)
    window_bp = SEQUENCE_LENGTH_MAP[args.sequence_length]
    if args.input_window_check == "MATCH":
        check_window_bp = window_bp
    elif args.input_window_check == "NONE":
        check_window_bp = 0
    else:
        check_window_bp = SEQUENCE_LENGTH_MAP[args.input_window_check]
    variants_df = load_and_validate_variants(
        args.input,
        max_variants=args.max_variants,
        window_bp=check_window_bp,
        reference_fasta=args.reference_fasta,
        organism=args.organism,
        snv_only=False,
        default_gene_id=args.target_gene_id,
    )
    scorer_keys = _resolve_scorer_keys(
        args.scorers,
        is_single_cell=(clean_adata is not None),
        organism=args.organism,
    )

    if args.test_fixture:
        cond_spec = build_conditioning_spec(
            condition=args.condition if clean_adata is None else None,
            cell_conditioning=clean_adata,
            cell_condition_name=args.cell_condition_name,
            organism=args.organism,
        )
        cond_mode, cond_label = cond_spec.mode, cond_spec.label
        raw_tidy = load_fixture_block(args.test_fixture, key="tidy")
        scorer_mask = pd.Series(False, index=raw_tidy.index)
        for sk in scorer_keys:
            scorer_mask = scorer_mask | _match_scorer_rows(raw_tidy, sk)
        filtered_tidy = raw_tidy[scorer_mask].reset_index(drop=True)
        extra_keys = [k for k in scorer_keys if k not in CORE_OUTPUT_TYPES]
        fix_rows: list[dict[str, object]] = []
        tidy_out_chunks: list[pd.DataFrame] = []
        seen_tidy_ids: set[str] = set()
        for r in variants_df.itertuples():
            vid = str(r.variant_id)
            v_tidy = filtered_tidy[filtered_tidy["variant_id"].astype(str) == vid]
            if args.output_tidy and vid not in seen_tidy_ids and not v_tidy.empty:
                seen_tidy_ids.add(vid)
                tidy_out_chunks.append(v_tidy)
            target_gene = strip_ensembl_version(getattr(r, "gene_id", ""))
            row_fix: dict[str, object] = {
                "variant_id": vid,
                "chrom": str(r.chrom),
                "pos": int(r.pos),
                "ref": str(r.ref),
                "alt": str(r.alt),
                "gene_id": target_gene,
                "stratum": str(r.stratum),
                "conditioning_mode": cond_mode,
                "condition_label": cond_label,
                "model_version": args.model_version,
            }
            row_fix.update(summarize_tidy_variant_scores(v_tidy, target_gene=target_gene, extra_keys=extra_keys))
            fix_rows.append(row_fix)
        pd.DataFrame(fix_rows).to_csv(args.output, sep="\t", index=False)
        if args.output_tidy:
            out_tidy = (
                pd.concat(tidy_out_chunks, ignore_index=True)
                if tidy_out_chunks
                else filtered_tidy.iloc[0:0]
            )
            out_tidy.to_csv(args.output_tidy, sep="\t", index=False)
        return

    api_key = resolve_api_key(args.api_key)
    client = create_v2_client(api_key, model_version=args.model_version)
    summary_df, tidy_df = score_v2_variants(
        client,
        variants_df,
        scorer_keys=scorer_keys,
        window_bp=window_bp,
        organism=args.organism,
        model_version=args.model_version,
        condition=args.condition if clean_adata is None else None,
        cell_conditioning=clean_adata,
        cell_condition_name=args.cell_condition_name,
        batch_size=args.batch_size,
        max_workers=args.max_workers,
        collect_tidy=bool(args.output_tidy),
    )
    summary_df.to_csv(args.output, sep="\t", index=False)
    if args.output_tidy and tidy_df is not None:
        tidy_df.to_csv(args.output_tidy, sep="\t", index=False)


def parse_arguments(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Score variants with AlphaGenome 2 (models.v2) using ontology conditions or raw-UMI .h5ad profiles",
    )
    parser.add_argument("--input", required=True, help="Input VCF, VCF.GZ, or tabular variant file")
    parser.add_argument("--output", required=True, help="Output per-variant summary TSV")
    parser.add_argument("--output-tidy", default=None, help="Optional long per-gene/track tidy_scores TSV")
    parser.add_argument("--api-key", default=None, help="AlphaGenome API key (or ALPHAGENOME_API_KEY env var)")
    parser.add_argument("--organism", choices=["human", "mouse"], default="human")
    parser.add_argument("--sequence-length", choices=list(SEQUENCE_LENGTH_MAP.keys()), default="1MB")
    parser.add_argument(
        "--input-window-check",
        choices=["MATCH", "NONE", *SEQUENCE_LENGTH_MAP.keys()],
        default="MATCH",
        help="Input coordinate margin check (default: MATCH prediction window; NONE allows N-padded subtelomeric loci)",
    )
    parser.add_argument("--model-version", choices=list(MODEL_VERSION_MAP.keys()), default="ALL_FOLDS")
    parser.add_argument("--target-gene-id", default=None, help="Optional default Ensembl target gene ID")
    add_v2_conditioning_args(parser)
    parser.add_argument(
        "--scorers",
        nargs="+",
        default=None,
        help="Optional scorer keys from v2 RECOMMENDED_VARIANT_SCORERS",
    )
    parser.add_argument("--reference-fasta", default=None, help="Optional reference FASTA for REF-allele verification")
    parser.add_argument("--max-variants", type=int, default=500)
    parser.add_argument("--batch-size", type=int, default=50)
    parser.add_argument("--max-workers", type=int, default=5)
    parser.add_argument("--test-fixture", default=None, help="Fixture JSON bypassing live API after input validation")
    parser.add_argument("--verbose", action="store_true")
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    return parser.parse_args(argv)


def main() -> None:
    run_cli(parse_arguments, run)


if __name__ == "__main__":
    main()
