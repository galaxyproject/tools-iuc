#!/usr/bin/env python3
"""AlphaGenome 2 Target-eGene TSS Input Gradients & 500-bp Enhancer Context Tool for Galaxy."""

from __future__ import annotations

import argparse
from typing import Any

import anndata
import numpy as np
import pandas as pd
from alphagenome.data import genome
from alphagenome.interpretation import enhancer_scoring
from alphagenome.models.v2 import dna_output as v2_output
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

_BASE_TO_IDX = {"A": 0, "C": 1, "G": 2, "T": 3}

GRADIENT_SEQUENCE_LENGTH_MAP = {
    "128KB": 131_072,
    "1MB": 1_048_576,
}

OUTPUT_TYPE_MAP = {
    "RNA_SEQ": v2_output.OutputType.RNA_SEQ,
    "SC_GENE_EXPRESSION": v2_output.OutputType.SC_GENE_EXPRESSION,
    "SC_GENE_EXPRESSION_DENOISED": v2_output.OutputType.SC_GENE_EXPRESSION_DENOISED,
}


def extract_ref_allele_gradient_saliency(
    grad_out: Any,
    chrom: str,
    pos_1based: int,
    ref: str,
    alt: str,
) -> float:
    """Extract 1-bp reference-allele |grad_x_input| saliency at an SNV inside grad_out.interval."""
    ref_u = ref.upper()
    alt_u = alt.upper()
    if len(ref_u) != 1 or len(alt_u) != 1 or ref_u not in _BASE_TO_IDX or alt_u not in _BASE_TO_IDX:
        return float("nan")
    iv = grad_out.interval
    pos0 = int(pos_1based) - 1
    if str(iv.chromosome) != chrom or pos0 < iv.start or pos0 >= iv.end:
        return float("nan")
    idx = pos0 - iv.start
    arr = np.asarray(grad_out.gradients)
    return float(abs(float(arr[idx, _BASE_TO_IDX[alt_u]]) - float(arr[idx, _BASE_TO_IDX[ref_u]])))


def score_variants_against_gradients(
    variants_df: pd.DataFrame,
    grad_by_gene: dict[str, v2_output.InputGradientsOutput | None],
    *,
    cond_mode: str,
    cond_label: str,
) -> pd.DataFrame:
    """Annotate candidate variants against pre-fetched per-gene InputGradientsOutput objects."""
    genes_clean = [strip_ensembl_version(g) for g in variants_df["gene_id"]]
    records = list(variants_df.itertuples())

    tiles_by_gene: dict[str, list[tuple[int, genome.Interval]]] = {}
    for row_idx, (r, g_id) in enumerate(zip(records, genes_clean, strict=True)):
        grad_out = grad_by_gene.get(g_id) if g_id else None
        if grad_out is None:
            continue
        pos0 = int(r.pos) - 1
        tile = genome.Interval(str(r.chrom), pos0 - 250, pos0 + 250, name=str(r.variant_id))
        tiles_by_gene.setdefault(g_id, []).append((row_idx, tile))

    tile_result_by_row: dict[int, tuple[bool, float]] = {}
    for g_id, idx_tiles in tiles_by_gene.items():
        grad_out = grad_by_gene[g_id]
        assert grad_out is not None
        enh_df = enhancer_scoring.score_enhancers(grad_out, [t for _, t in idx_tiles])
        for (row_idx, _), is_sc, g_score in zip(
            idx_tiles,
            enh_df["is_scored"],
            enh_df["gradient_score"],
            strict=True,
        ):
            tile_result_by_row[row_idx] = (bool(is_sc), float(g_score))

    rows: list[dict[str, object]] = []
    for row_idx, (r, g_id) in enumerate(zip(records, genes_clean, strict=True)):
        grad_out = grad_by_gene.get(g_id) if g_id else None
        if grad_out is None:
            rows.append({
                "variant_id": str(r.variant_id),
                "chrom": str(r.chrom),
                "pos": int(r.pos),
                "ref": str(r.ref),
                "alt": str(r.alt),
                "target_gene_id": g_id,
                "tss_interval": "",
                "conditioning_mode": cond_mode,
                "condition_label": cond_label,
                "enh_is_scored": False,
                "enh_tile500_score": np.nan,
                "grad_ref_allele_abs": np.nan,
            })
            continue

        iv = grad_out.interval
        pos1 = int(r.pos)
        pos0 = pos1 - 1
        chrom = str(r.chrom)
        pos_in_window = (str(iv.chromosome) == chrom) and (iv.start <= pos0 < iv.end)
        allele_saliency = extract_ref_allele_gradient_saliency(
            grad_out,
            chrom,
            pos1,
            str(r.ref),
            str(r.alt),
        )
        raw_is_scored, raw_tile_score = tile_result_by_row[row_idx]
        is_scored = raw_is_scored and pos_in_window
        tile_score = raw_tile_score if is_scored else float("nan")

        rows.append({
            "variant_id": str(r.variant_id),
            "chrom": chrom,
            "pos": pos1,
            "ref": str(r.ref),
            "alt": str(r.alt),
            "target_gene_id": g_id,
            "tss_interval": f"{iv.chromosome}:{iv.start}-{iv.end}",
            "conditioning_mode": cond_mode,
            "condition_label": cond_label,
            "enh_is_scored": is_scored,
            "enh_tile500_score": tile_score,
            "grad_ref_allele_abs": allele_saliency if is_scored else float("nan"),
        })
    return pd.DataFrame(rows)


def score_enhancer_gradients(
    client: Any,
    variants_df: pd.DataFrame,
    *,
    requested_output: v2_output.OutputType,
    sequence_length: int,
    organism: str,
    condition: str | None = None,
    cell_conditioning: anndata.AnnData | None = None,
    cell_condition_name: str | None = None,
    batch_size: int = 25,
    max_workers: int = 5,
) -> pd.DataFrame:
    """Deduplicate target Ensembl genes, run predict_interval_gradients_batch, and score 500-bp enhancer tiles."""
    cond_spec = build_conditioning_spec(
        condition=condition,
        cell_conditioning=cell_conditioning,
        cell_condition_name=cell_condition_name,
        organism=organism,
    )
    cond_mode, cond_label = cond_spec.mode, cond_spec.label
    org_enum = ORGANISM_MAP[organism]

    genes_clean = [strip_ensembl_version(g) for g in variants_df["gene_id"]]
    unique_genes = sorted({g for g in genes_clean if g})
    if not unique_genes:
        raise ValueError("No valid target Ensembl gene_id provided; supply --target-gene-id or per-row gene_id/GENE=")

    grad_outs = run_batched_with_fallback(
        unique_genes,
        batch_size=batch_size,
        batch_fn=lambda g_chunk: client.predict_interval_gradients_batch(
            gene_ids=g_chunk,
            organism=org_enum,
            requested_output=requested_output,
            sequence_length=sequence_length,
            progress_bar=False,
            max_workers=max_workers,
            **cond_spec.batch_kwargs(len(g_chunk)),
        ),
        single_fn=lambda g_id: client.predict_interval_gradients(
            gene_id=g_id,
            organism=org_enum,
            requested_output=requested_output,
            sequence_length=sequence_length,
            **cond_spec.single_kwargs(),
        ),
        item_label_fn=str,
        batch_label="v2 gradients",
    )
    grad_by_gene = dict(zip(unique_genes, grad_outs, strict=True))
    if all(v is None for v in grad_by_gene.values()):
        raise RuntimeError("All target genes failed AlphaGenome 2 gradient scoring. Check gene IDs and API key.")

    return score_variants_against_gradients(
        variants_df,
        grad_by_gene,
        cond_mode=cond_mode,
        cond_label=cond_label,
    )


def run(args: argparse.Namespace) -> None:
    clean_adata = prepare_v2_conditioning(args)
    win_check_bp = 0 if args.input_window_check == "NONE" else SEQUENCE_LENGTH_MAP[args.input_window_check]
    variants_df = load_and_validate_variants(
        args.input,
        max_variants=args.max_variants,
        window_bp=win_check_bp,
        reference_fasta=args.reference_fasta,
        organism=args.organism,
        snv_only=False,
        default_gene_id=args.target_gene_id,
    )

    missing_genes = variants_df["gene_id"].map(strip_ensembl_version) == ""
    if bool(missing_genes.any()):
        first_bad = str(variants_df.loc[missing_genes, "variant_id"].iloc[0])
        raise ValueError(
            f"Missing target Ensembl gene_id on {first_bad}; provide --target-gene-id or per-row GENE=/gene_id"
        )

    out_key = args.output_type
    if not out_key or out_key == "AUTO":
        out_key = "SC_GENE_EXPRESSION_DENOISED" if clean_adata is not None else "RNA_SEQ"
    if out_key == "SC_GENE_EXPRESSION_DENOISED" and clean_adata is None:
        raise ValueError("SC_GENE_EXPRESSION_DENOISED requires single-cell .h5ad cell_conditioning")
    req_output = OUTPUT_TYPE_MAP[out_key]

    if args.test_fixture:
        cond_spec = build_conditioning_spec(
            condition=args.condition if clean_adata is None else None,
            cell_conditioning=clean_adata,
            cell_condition_name=args.cell_condition_name,
            organism=args.organism,
        )
        cond_mode, cond_label = cond_spec.mode, cond_spec.label
        fix_df = load_fixture_block(args.test_fixture)
        by_vid = (
            {str(row["variant_id"]): row for _, row in fix_df.iterrows()}
            if "variant_id" in fix_df.columns
            else {}
        )
        out_rows: list[dict[str, object]] = []
        for r in variants_df.itertuples():
            vid = str(r.variant_id)
            frow = by_vid.get(vid)
            is_scored = bool(frow["enh_is_scored"]) if (frow is not None and pd.notna(frow["enh_is_scored"])) else False
            out_rows.append({
                "variant_id": vid,
                "chrom": str(r.chrom),
                "pos": int(r.pos),
                "ref": str(r.ref),
                "alt": str(r.alt),
                "target_gene_id": strip_ensembl_version(r.gene_id),
                "tss_interval": str(frow["tss_interval"]) if (frow is not None and pd.notna(frow["tss_interval"])) else "",
                "conditioning_mode": cond_mode,
                "condition_label": cond_label,
                "enh_is_scored": is_scored,
                "enh_tile500_score": float(frow["enh_tile500_score"]) if (is_scored and frow is not None and pd.notna(frow["enh_tile500_score"])) else np.nan,
                "grad_ref_allele_abs": float(frow["grad_ref_allele_abs"]) if (is_scored and frow is not None and pd.notna(frow["grad_ref_allele_abs"])) else np.nan,
            })
        pd.DataFrame(out_rows).to_csv(args.output, sep="\t", index=False)
        return

    api_key = resolve_api_key(args.api_key)
    client = create_v2_client(api_key, model_version=args.model_version)
    out_df = score_enhancer_gradients(
        client,
        variants_df,
        requested_output=req_output,
        sequence_length=GRADIENT_SEQUENCE_LENGTH_MAP[args.sequence_length],
        organism=args.organism,
        condition=args.condition if clean_adata is None else None,
        cell_conditioning=clean_adata,
        cell_condition_name=args.cell_condition_name,
        batch_size=args.batch_size,
        max_workers=args.max_workers,
    )
    out_df.to_csv(args.output, sep="\t", index=False)


def parse_arguments(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Compute AlphaGenome 2 target-gene TSS input gradients and 500-bp enhancer-to-gene context scores",
    )
    parser.add_argument("--input", required=True, help="Input VCF, VCF.GZ, or tabular variant file")
    parser.add_argument("--output", required=True, help="Output tabular TSV file")
    parser.add_argument("--api-key", default=None, help="AlphaGenome API key (or ALPHAGENOME_API_KEY env var)")
    parser.add_argument("--organism", choices=["human", "mouse"], default="human")
    parser.add_argument("--sequence-length", choices=list(GRADIENT_SEQUENCE_LENGTH_MAP.keys()), default="1MB")
    parser.add_argument(
        "--input-window-check",
        choices=["NONE", *SEQUENCE_LENGTH_MAP.keys()],
        default="NONE",
        help="Optional variant-centered window boundary check (default: NONE, since gradients center on gene TSS)",
    )
    parser.add_argument("--model-version", choices=list(MODEL_VERSION_MAP.keys()), default="ALL_FOLDS")
    parser.add_argument("--target-gene-id", default=None, help="Target Ensembl gene ID (e.g. ENSG00000134243)")
    parser.add_argument(
        "--output-type",
        choices=["AUTO", *OUTPUT_TYPE_MAP.keys()],
        default="AUTO",
        help=(
            "Expression head to differentiate "
            "(AUTO selects RNA_SEQ for reference CURIEs, SC_GENE_EXPRESSION_DENOISED for .h5ad)"
        ),
    )
    add_v2_conditioning_args(parser)
    parser.add_argument("--reference-fasta", default=None, help="Optional reference FASTA for REF-allele verification")
    parser.add_argument("--max-variants", type=int, default=1000)
    parser.add_argument("--batch-size", type=int, default=25)
    parser.add_argument("--max-workers", type=int, default=5)
    parser.add_argument("--test-fixture", default=None, help="Fixture JSON bypassing live API after input validation")
    parser.add_argument("--verbose", action="store_true")
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    return parser.parse_args(argv)


def main() -> None:
    run_cli(parse_arguments, run)


if __name__ == "__main__":
    main()
