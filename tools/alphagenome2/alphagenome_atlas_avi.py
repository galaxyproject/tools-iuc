#!/usr/bin/env python3
"""AlphaGenome Atlas Variant Impact (AVI) & 18-Feature SHAP Triage Tool for Galaxy."""

from __future__ import annotations

import argparse
import math
import re
from typing import Any

import numpy as np
import pandas as pd
from alphagenome.atlas import atlas
from alphagenome.data import genome
from alphagenome2_common import (
    __version__,
    load_and_validate_variants,
    load_fixture_block,
    resolve_api_key,
    run_batched_with_fallback,
    run_cli,
    SEQUENCE_LENGTH_MAP,
)

CANONICAL_ATLAS_FEATURES = (
    "alphamissense",
    "cactus_241_way",
    "is_deletion",
    "is_insertion",
    "max_abs_atac",
    "max_abs_cage",
    "max_abs_chip_histone",
    "max_abs_chip_tf",
    "max_abs_contact_maps",
    "max_abs_dnase",
    "max_abs_polyadenylation",
    "max_abs_procap",
    "max_abs_rna_seq",
    "merged_splicing",
    "phastcons_470_way",
    "protein_termination",
    "start_lost",
    "stop_lost",
)


def create_atlas_client(api_key: str) -> Any:
    """Create authenticated AlphaGenome Atlas gRPC client."""
    return atlas.create(api_key)


def _variant_key(v: Any) -> tuple[str, int, str, str]:
    return (
        str(v.chromosome),
        int(v.position),
        str(v.reference_bases).upper(),
        str(v.alternate_bases).upper(),
    )


def _sanitize_feature_col(name: str) -> str:
    clean = re.sub(r"[^a-z0-9]+", "_", str(name).strip().lower()).strip("_")
    return f"fi_{clean}"


def score_variants_atlas(
    client: Any,
    variants_df: pd.DataFrame,
    *,
    batch_size: int = 100,
    max_workers: int = 8,
    skip_indels_as_na: bool = False,
) -> pd.DataFrame:
    """Score variants via AtlasClient, realigning out-of-order as_completed rows strictly by variant key."""
    avi_lookup: dict[tuple[str, int, str, str], tuple[float, float]] = {}
    fi_lookup: dict[tuple[str, int, str, str], dict[str, float]] = {}
    seen_feature_names: set[str] = set()
    query_df = (
        variants_df[(variants_df["ref"].str.len() == 1) & (variants_df["alt"].str.len() == 1)].reset_index(drop=True)
        if skip_indels_as_na
        else variants_df
    )

    def ingest_res(res_map: Any) -> None:
        avi_ad = res_map["AVI_SCORE"]
        fi_ad = res_map["AVI_SCORE_FEATURE_IMPORTANCE"]
        avi_x = np.asarray(avi_ad.X, dtype=np.float64)
        avi_q = (
            np.asarray(avi_ad.layers["quantiles"], dtype=np.float64)
            if "quantiles" in avi_ad.layers
            else np.full_like(avi_x, np.nan)
        )
        for i_row, v_obj in enumerate(avi_ad.obs["variant"]):
            avi_lookup[_variant_key(v_obj)] = (float(avi_x[i_row, 0]), float(avi_q[i_row, 0]))
        call_fi_names = [str(x) for x in fi_ad.var["name"]]
        seen_feature_names.update(call_fi_names)
        fi_x = np.asarray(fi_ad.X, dtype=np.float64)
        for i_row, v_obj in enumerate(fi_ad.obs["variant"]):
            fi_lookup[_variant_key(v_obj)] = {
                nm: float(val)
                for nm, val in zip(call_fi_names, fi_x[i_row], strict=True)
            }

    if not query_df.empty:
        work_items = [
            (str(r.variant_id), genome.Variant(str(r.chrom), int(r.pos), str(r.ref), str(r.alt)))
            for r in query_df.itertuples()
        ]

        def _batch_fn(chunk: list[tuple[str, genome.Variant]]) -> list[bool]:
            res = client.query_variants(
                [it[1] for it in chunk],
                requested_scorers=["AVI_SCORE", "AVI_SCORE_FEATURE_IMPORTANCE"],
                progress_bar=False,
                max_workers=max_workers,
            )
            ingest_res(res)
            return [True] * len(chunk)

        def _single_fn(item: tuple[str, genome.Variant]) -> bool:
            res_one = client.query_variant(
                item[1],
                requested_scorers=["AVI_SCORE", "AVI_SCORE_FEATURE_IMPORTANCE"],
            )
            ingest_res(res_one)
            return True

        run_batched_with_fallback(
            work_items,
            batch_size=batch_size,
            batch_fn=_batch_fn,
            single_fn=_single_fn,
            item_label_fn=lambda it: it[0],
            batch_label="Atlas",
        )

    feature_names = seen_feature_names if seen_feature_names else set(CANONICAL_ATLAS_FEATURES)
    fi_pairs = sorted((_sanitize_feature_col(nm), nm) for nm in feature_names)
    rows: list[dict[str, object]] = []
    for r in variants_df.itertuples():
        vk = (str(r.chrom), int(r.pos), str(r.ref).upper(), str(r.alt).upper())
        raw_v, q_v = avi_lookup.get(vk, (np.nan, np.nan))
        phred_v = -10.0 * math.log10(max(1.0 - q_v, 1e-10)) if np.isfinite(q_v) else np.nan
        fi_map = fi_lookup.get(vk)
        top_mod = ""
        if fi_map:
            finite_items = [(nm, val) for nm, val in fi_map.items() if np.isfinite(val)]
            if finite_items:
                top_mod = max(finite_items, key=lambda item: item[1])[0]
        row: dict[str, object] = {
            "variant_id": str(r.variant_id),
            "chrom": str(r.chrom),
            "pos": int(r.pos),
            "ref": str(r.ref),
            "alt": str(r.alt),
            "avi_raw": raw_v,
            "avi_quantile": q_v,
            "avi_phred": phred_v,
            "top_shap_modality": top_mod,
        }
        for col_name, raw_nm in fi_pairs:
            row[col_name] = fi_map.get(raw_nm, np.nan) if fi_map is not None else np.nan
        rows.append(row)

    out_df = pd.DataFrame(rows)
    if not query_df.empty and not np.any(np.isfinite(out_df["avi_raw"].to_numpy(dtype=np.float64))):
        raise RuntimeError("All variants failed AlphaGenome Atlas scoring. Check API key and network connectivity.")
    return out_df


def run(args: argparse.Namespace) -> None:
    window_bp = 0 if args.input_window_check == "NONE" else SEQUENCE_LENGTH_MAP[args.input_window_check]
    snv_only = args.indel_policy in {"error", "skip"}
    effective_indel_policy = "skip" if args.indel_policy == "skip" else "error"

    variants_df = load_and_validate_variants(
        args.input,
        max_variants=args.max_variants,
        window_bp=window_bp,
        reference_fasta=args.reference_fasta,
        organism="human",
        snv_only=snv_only,
        indel_policy=effective_indel_policy,
    )

    if args.test_fixture:
        fix_df = load_fixture_block(args.test_fixture)
        base_cols = ["variant_id", "chrom", "pos", "ref", "alt"]
        snv_mask = (variants_df["ref"].str.len() == 1) & (variants_df["alt"].str.len() == 1)
        snv_ids = set(variants_df.loc[snv_mask, "variant_id"].astype(str))
        fix_snvs = (
            fix_df[fix_df["variant_id"].astype(str).isin(snv_ids)]
            if "variant_id" in fix_df.columns
            else fix_df.iloc[0:0]
        )
        merged = variants_df[base_cols].merge(
            fix_snvs.drop(columns=[c for c in base_cols[1:] if c in fix_snvs.columns]),
            on="variant_id",
            how="left",
        )
        if "top_shap_modality" in merged.columns:
            merged["top_shap_modality"] = merged["top_shap_modality"].fillna("")
        merged.to_csv(args.output, sep="\t", index=False)
        return

    api_key = resolve_api_key(args.api_key)
    client = create_atlas_client(api_key)
    out_df = score_variants_atlas(
        client,
        variants_df,
        batch_size=args.batch_size,
        max_workers=args.max_workers,
        skip_indels_as_na=(args.indel_policy == "na"),
    )
    out_df.to_csv(args.output, sep="\t", index=False)


def parse_arguments(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Query AlphaGenome Atlas genome-wide AVI Phred scores and 18-feature SHAP weights",
    )
    parser.add_argument("--input", required=True, help="Input VCF, VCF.GZ, or tabular variant file")
    parser.add_argument("--output", required=True, help="Output tabular TSV file")
    parser.add_argument("--api-key", default=None, help="AlphaGenome API key (or ALPHAGENOME_API_KEY env var)")
    parser.add_argument("--reference-fasta", default=None, help="Optional GRCh38 FASTA to verify REF alleles")
    parser.add_argument(
        "--input-window-check",
        choices=["NONE", *SEQUENCE_LENGTH_MAP.keys()],
        default="1MB",
        help="Optional variant-centered window boundary check (default: 1MB for parity with models.v2)",
    )
    parser.add_argument(
        "--indel-policy",
        choices=["error", "skip", "na"],
        default="error",
        help="How to handle non-SNV indel records (default: error; na preserves indels as NaN rows)",
    )
    parser.add_argument("--max-variants", type=int, default=1000)
    parser.add_argument("--batch-size", type=int, default=100)
    parser.add_argument("--max-workers", type=int, default=8)
    parser.add_argument("--test-fixture", default=None, help="Fixture JSON bypassing live API after input validation")
    parser.add_argument("--verbose", action="store_true")
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    return parser.parse_args(argv)


def main() -> None:
    run_cli(parse_arguments, run)


if __name__ == "__main__":
    main()
