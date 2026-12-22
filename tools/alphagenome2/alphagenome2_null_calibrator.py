#!/usr/bin/env python3
"""AlphaGenome 2 Empirical Matched-cCRE Null Calibrator & Evidence Harmonizer for Galaxy."""

from __future__ import annotations

import argparse
import logging
import sys
from dataclasses import dataclass

import numpy as np
import pandas as pd

__version__ = "2.1.0"

_OK_IMPUTATION_TOKENS = {"", "NONE", "NON_IMPUTED", "OBSERVED"}
_STUDY_GATE_IMPUTATION_TOKENS = {"", "NONE", "NON_IMPUTED", "OBSERVED", "IMPUTED_SUPPORTED"}

OUTPUT_COLUMNS = [
    "variant_id",
    "chrom",
    "pos",
    "ref",
    "alt",
    "gene_id",
    "stratum",
    "readout",
    "null_column_used",
    "case_score",
    "null_n",
    "null_median",
    "null_q95",
    "null_q99",
    "empirical_p",
    "imputation_mode",
    "imputation_flag",
    "variant_class_mismatch",
    "fold1_score",
    "fold1_null_q95",
    "fold1_empirical_p",
    "fold1_status",
    "fold1_concordant",
    "passes_study_gate",
    "avi_phred",
    "top_shap_modality",
    "enh_tile500_score",
    "enh_is_scored",
    "case_signed",
    "fold1_signed",
    "fold1_ratio",
    "fold1_sign_match",
]


def _read_tsv(path: str) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", keep_default_na=False, na_values=[""])


def _coerce_scalar_float(val: object) -> float:
    if val is None or pd.isna(val):
        return float("nan")
    try:
        out = float(val)
    except (TypeError, ValueError):
        return float("nan")
    return out if np.isfinite(out) else float("nan")


def _clean_str(val: object) -> str:
    if val is None or pd.isna(val):
        return ""
    s = str(val).strip()
    return "" if s.lower() == "nan" else s


def _strip_ensembl_version(val: object) -> str:
    s = _clean_str(val)
    if not s or s.lower() == "none" or s == ".":
        return ""
    return s.removesuffix("_PAR_Y").split(".", 1)[0].removesuffix("_PAR_Y")


def _validate_unique_null_controls(df: pd.DataFrame, *, label: str) -> None:
    if "variant_id" not in df.columns:
        raise ValueError(f"{label} table must contain 'variant_id' column")
    if df.empty:
        return
    vids = df["variant_id"].map(_clean_str)
    if bool((vids == "").any()):
        raise ValueError(f"{label} table contains blank control variant_id values")
    if bool(vids.duplicated().any()):
        dup = str(vids[vids.duplicated()].iloc[0])
        raise ValueError(f"{label} table contains duplicate control variant_id {dup!r}")
    if all(c in df.columns for c in ("chrom", "pos", "ref", "alt")):
        chroms = df["chrom"].map(_clean_str)
        poss = df["pos"].map(_clean_str)
        refs = df["ref"].map(lambda x: _clean_str(x).upper())
        alts = df["alt"].map(lambda x: _clean_str(x).upper())
        populated = (chroms != "") & (poss != "") & (refs != "") & (alts != "")
        if bool(populated.any()):
            coords = pd.Series(
                list(zip(chroms[populated], poss[populated], refs[populated], alts[populated], strict=True))
            )
            if bool(coords.duplicated().any()):
                dup_c = coords[coords.duplicated()].iloc[0]
                raise ValueError(f"{label} table contains duplicate control coordinate {dup_c!r}")


def _extract_table_provenance_value(df: pd.DataFrame, col: str, *, label: str) -> str | None:
    if col not in df.columns or df.empty:
        return None
    vals = df[col].map(_clean_str)
    non_empty = sorted(set(vals[vals != ""]))
    if not non_empty:
        return None
    if len(non_empty) > 1:
        raise ValueError(f"{label} table mixes multiple {col} values: {non_empty}")
    if bool((vals == "").any()):
        raise ValueError(f"{label} table has blank {col} values on some rows")
    return non_empty[0]


def _validate_provenance_across_tables(
    *,
    cand_df: pd.DataFrame,
    null_df: pd.DataFrame,
    fold1_df: pd.DataFrame | None,
    fold1_null_df: pd.DataFrame | None,
    grad_df: pd.DataFrame | None,
    require_provenance: bool,
) -> bool:
    gate_specs: list[tuple[str, pd.DataFrame, str]] = [
        ("Candidate", cand_df, "ALL_FOLDS"),
        ("Null", null_df, "ALL_FOLDS"),
    ]
    if fold1_df is not None:
        gate_specs.append(("FOLD_1 candidate", fold1_df, "FOLD_1"))
    if fold1_null_df is not None:
        gate_specs.append(("FOLD_1 null", fold1_null_df, "FOLD_1"))

    any_prov_present = False
    all_gate_prov_present = True
    seen_cond_mode: list[tuple[str, str]] = []
    seen_cond_label: list[tuple[str, str]] = []

    for label, df, expected_mv in gate_specs:
        mv = _extract_table_provenance_value(df, "model_version", label=label)
        cm = _extract_table_provenance_value(df, "conditioning_mode", label=label)
        cl = _extract_table_provenance_value(df, "condition_label", label=label)
        if mv is not None or cm is not None or cl is not None:
            any_prov_present = True
        if mv is None or cm is None or cl is None:
            all_gate_prov_present = False
        if mv is not None and mv != expected_mv:
            raise ValueError(f"{label} table must have model_version={expected_mv!r}, got {mv!r}")
        if cm is not None:
            seen_cond_mode.append((label, cm))
        if cl is not None:
            seen_cond_label.append((label, cl))

    if grad_df is not None and not grad_df.empty:
        gcm = _extract_table_provenance_value(grad_df, "conditioning_mode", label="Enhancer gradients")
        gcl = _extract_table_provenance_value(grad_df, "condition_label", label="Enhancer gradients")
        if gcm is not None:
            any_prov_present = True
            seen_cond_mode.append(("Enhancer gradients", gcm))
        if gcl is not None:
            any_prov_present = True
            seen_cond_label.append(("Enhancer gradients", gcl))

    if len({v for _, v in seen_cond_mode}) > 1:
        raise ValueError(f"Mismatched conditioning_mode across calibrator tables: {seen_cond_mode}")
    if len({v for _, v in seen_cond_label}) > 1:
        raise ValueError(f"Mismatched condition_label across calibrator tables: {seen_cond_label}")

    if all_gate_prov_present:
        return True
    if require_provenance or any_prov_present:
        return False
    return True


def _index_variant_only_table(df: pd.DataFrame | None, *, label: str) -> pd.DataFrame | None:
    if df is None or df.empty:
        return None
    if "variant_id" not in df.columns:
        raise ValueError(f"{label} table must contain 'variant_id' column")
    norm = df.copy()
    norm["variant_id"] = norm["variant_id"].map(_clean_str)
    if bool((norm["variant_id"] == "").any()):
        raise ValueError(f"{label} table contains blank variant_id values")
    if bool(norm["variant_id"].duplicated().any()):
        dup = str(norm.loc[norm["variant_id"].duplicated(), "variant_id"].iloc[0])
        raise ValueError(f"{label} table contains duplicate variant_id {dup!r}")
    return norm.set_index("variant_id")


def _index_gene_scoped_table(
    df: pd.DataFrame | None,
    *,
    label: str,
    cand_genes_by_vid: dict[str, set[str]],
    require_gene_disambiguation: bool,
) -> dict[tuple[str, str], pd.Series] | None:
    if df is None or df.empty:
        return None
    if "variant_id" not in df.columns:
        raise ValueError(f"{label} table must contain 'variant_id' column")
    gene_col = next((c for c in ("gene_id", "target_gene_id") if c in df.columns), None)
    by_pair: dict[tuple[str, str], pd.Series] = {}
    genes_by_vid: dict[str, set[str]] = {}
    counts_by_vid: dict[str, int] = {}
    for _, row in df.iterrows():
        vid = _clean_str(row["variant_id"])
        if not vid:
            raise ValueError(f"{label} table contains blank variant_id values")
        gid = _strip_ensembl_version(row[gene_col]) if gene_col is not None else ""
        key = (vid, gid)
        if key in by_pair:
            raise ValueError(f"{label} table contains duplicate (variant_id, gene_id) key {key!r}")
        by_pair[key] = row
        genes_by_vid.setdefault(vid, set()).add(gid)
        counts_by_vid[vid] = counts_by_vid.get(vid, 0) + 1

    for vid, gset in genes_by_vid.items():
        if counts_by_vid[vid] > 1 and "" in gset:
            raise ValueError(f"{label} table mixes gene-attributed and unattributed rows for duplicate {vid!r}")
        if vid in cand_genes_by_vid:
            c_nonempty = {g for g in cand_genes_by_vid[vid] if g}
            t_nonempty = {g for g in gset if g}
            if c_nonempty and t_nonempty and c_nonempty.isdisjoint(t_nonempty):
                raise ValueError(
                    f"Target gene mismatch for {vid}: candidates target {sorted(c_nonempty)}, "
                    f"but {label} table targets {sorted(t_nonempty)}"
                )
            if require_gene_disambiguation and len(c_nonempty) > 1 and not t_nonempty:
                raise ValueError(
                    f"{label} table lacks target gene IDs needed to disambiguate multi-gene candidate {vid!r}"
                )
    return by_pair


def _lookup_gene_scoped_row(
    by_pair: dict[tuple[str, str], pd.Series] | None,
    vid: str,
    cand_gid: str,
) -> pd.Series | None:
    if by_pair is None:
        return None
    if (vid, cand_gid) in by_pair:
        return by_pair[(vid, cand_gid)]
    if cand_gid and (vid, "") in by_pair:
        return by_pair[(vid, "")]
    return None


def _resolve_null_column(null_df: pd.DataFrame, rd: str) -> str:
    """Use *_maxabs null column when an unannotated genome-wide null table has 0 finite *_egene_abs values."""
    if rd in null_df.columns:
        n_fin = int(np.sum(np.isfinite(pd.to_numeric(null_df[rd], errors="coerce").to_numpy(dtype=np.float64))))
        if n_fin > 0 or not rd.endswith("_egene_abs"):
            return rd
    if rd.endswith("_egene_abs"):
        fallback = rd[: -len("_egene_abs")] + "_maxabs"
        if fallback in null_df.columns:
            return fallback
    return rd


def _detect_readouts(
    cand_df: pd.DataFrame,
    null_df: pd.DataFrame,
    requested: list[str] | None,
    *,
    min_null_size: int = 1,
) -> list[str]:
    if requested:
        missing_c = [c for c in requested if c not in cand_df.columns]
        missing_n = [c for c in requested if _resolve_null_column(null_df, c) not in null_df.columns]
        if missing_c or missing_n:
            raise ValueError(
                f"Requested readouts missing from candidates ({missing_c}) or nulls ({missing_n})"
            )
        return list(requested)

    auto = [
        c
        for c in cand_df.columns
        if (c.endswith("_maxabs") or c.endswith("_egene_abs"))
        and _resolve_null_column(null_df, c) in null_df.columns
        and int(np.sum(np.isfinite(pd.to_numeric(cand_df[c], errors="coerce").to_numpy(dtype=np.float64)))) >= 1
    ]
    counts = {
        c: int(
            np.sum(
                np.isfinite(
                    pd.to_numeric(null_df[_resolve_null_column(null_df, c)], errors="coerce").to_numpy(
                        dtype=np.float64
                    )
                )
            )
        )
        for c in auto
    }
    well_powered = [c for c in auto if counts[c] >= min_null_size]
    if well_powered:
        return well_powered
    any_finite = [c for c in auto if counts[c] >= 1]
    if not any_finite:
        raise ValueError(
            "No shared finite *_maxabs or *_egene_abs score columns found between candidate and null tables"
        )
    return any_finite


def _classify_imputation(imp_mode: object) -> str:
    s = _clean_str(imp_mode)
    if not s:
        return "OK_NON_IMPUTED"
    tokens = {tok.strip().upper() for tok in s.split(",") if tok.strip()}
    if tokens <= _OK_IMPUTATION_TOKENS:
        return "OK_NON_IMPUTED"
    return "IMPUTED_TRACK_WARNING"


def _is_study_imputation_acceptable(imp_mode: object) -> bool:
    s = _clean_str(imp_mode)
    if not s:
        return True
    tokens = {tok.strip().upper() for tok in s.split(",") if tok.strip()}
    return bool(tokens <= _STUDY_GATE_IMPUTATION_TOKENS)


def _resolve_readout_imputation_mode(
    crow: pd.Series,
    cand_columns: pd.Index,
    rd: str,
    default_imp_mode: str,
) -> str:
    if rd.endswith("_egene_abs"):
        imp_col = f"{rd[:-len('_egene_abs')]}_imputation_mode"
    elif rd.endswith("_maxabs"):
        imp_col = f"{rd[:-len('_maxabs')]}_imputation_mode"
    else:
        imp_col = ""
    if imp_col and imp_col in cand_columns:
        return _clean_str(crow.get(imp_col, ""))
    return default_imp_mode


def _allele_class(ref: str, alt: str) -> str:
    if len(ref) == 1 and len(alt) == 1:
        return "SNV"
    if len(ref) == len(alt):
        return "MNV"
    return "INDEL"


def _classify_pool_alleles(df_fin: pd.DataFrame, *, missing_label: str) -> str:
    if "ref" not in df_fin.columns or "alt" not in df_fin.columns or df_fin.empty:
        return missing_label
    refs = df_fin["ref"].map(_clean_str)
    alts = df_fin["alt"].map(_clean_str)
    if bool(((refs == "") | (alts == "")).any()):
        return missing_label
    classes = {_allele_class(r, a) for r, a in zip(refs, alts, strict=True)}
    if len(classes) > 1:
        return "MIXED_CLASS_NULL_WARNING"
    return next(iter(classes))


def _mismatch_flag_for_pool(cand_class: str, pool_class_or_err: str) -> str | None:
    if pool_class_or_err not in {"SNV", "MNV", "INDEL"}:
        return pool_class_or_err
    if cand_class == pool_class_or_err:
        return None
    return f"{cand_class}_CANDIDATE_WITH_{pool_class_or_err}_ONLY_NULL_WARNING"


@dataclass(frozen=True)
class NullPoolSummary:
    """Precomputed finite empirical null distribution and allele-class homogeneity for one (stratum, readout)."""

    column_used: str
    abs_scores: np.ndarray
    n: int
    median: float
    q95: float
    q99: float
    pool_allele_state: str

    def empirical_p(self, case_val: float) -> float:
        if not np.isfinite(case_val):
            return float("nan")
        ge_count = self.n - int(np.searchsorted(self.abs_scores, case_val, side="left"))
        return float((1 + ge_count) / (1 + self.n))


def _summarize_null_pool(
    sub_df: pd.DataFrame,
    rd: str,
    *,
    strat_label: str,
    min_null_size: int,
    pool_prefix: str,
    missing_allele_label: str,
) -> NullPoolSummary:
    null_col = _resolve_null_column(sub_df, rd)
    if null_col not in sub_df.columns:
        raise ValueError(f"{pool_prefix} null column {null_col!r} missing for readout {rd!r}")
    raw_arr = pd.to_numeric(sub_df[null_col], errors="coerce").to_numpy(dtype=np.float64)
    fin_mask = np.isfinite(raw_arr)
    arr = np.sort(np.abs(raw_arr[fin_mask]))
    n_fin = int(arr.size)
    if n_fin < min_null_size:
        raise ValueError(
            f"Underpowered {pool_prefix} null pool for readout={rd!r} stratum={strat_label!r}: "
            f"found {n_fin} finite null controls, require >= min_null_size={min_null_size}"
        )
    allele_state = _classify_pool_alleles(sub_df[fin_mask], missing_label=missing_allele_label)
    return NullPoolSummary(
        column_used=null_col,
        abs_scores=arr,
        n=n_fin,
        median=float(np.median(arr)),
        q95=float(np.quantile(arr, 0.95)),
        q99=float(np.quantile(arr, 0.99)),
        pool_allele_state=allele_state,
    )


def _classify_variant_class_from_pools(
    cand_ref: str,
    cand_alt: str,
    null_pool: NullPoolSummary,
    f1_pool: NullPoolSummary | None = None,
) -> str:
    if not cand_ref or not cand_alt:
        return "UNKNOWN_NO_CANDIDATE_ALLELES"
    cand_class = _allele_class(cand_ref, cand_alt)
    err = _mismatch_flag_for_pool(cand_class, null_pool.pool_allele_state)
    if err is not None:
        return err
    if f1_pool is not None:
        f1_err = _mismatch_flag_for_pool(cand_class, f1_pool.pool_allele_state)
        if f1_err is not None:
            return f1_err
    return "OK_CLASS_COMPATIBLE"


def calibrate_against_null(
    cand_df: pd.DataFrame,
    null_df: pd.DataFrame,
    *,
    readouts: list[str],
    min_null_size: int = 200,
    stratify_by_stratum: bool = False,
    fold1_df: pd.DataFrame | None = None,
    fold1_null_df: pd.DataFrame | None = None,
    avi_df: pd.DataFrame | None = None,
    grad_df: pd.DataFrame | None = None,
    require_provenance: bool = False,
) -> pd.DataFrame:
    """Compute (1 + #{|null| >= |case|}) / (1 + N_null) empirical p-values and left-join context tables."""
    if min_null_size < 1:
        raise ValueError(f"min_null_size must be >= 1, got {min_null_size}")
    if "variant_id" not in cand_df.columns:
        raise ValueError("Candidate table must contain 'variant_id' column")
    if cand_df.empty:
        raise ValueError("Candidate table is empty (zero candidate variants to calibrate)")
    cand_vids = cand_df["variant_id"].map(_clean_str)
    if bool((cand_vids == "").any()):
        raise ValueError("Candidate table contains blank variant_id values")
    cand_gids = (
        cand_df["gene_id"].map(_strip_ensembl_version)
        if "gene_id" in cand_df.columns
        else pd.Series([""] * len(cand_df), index=cand_df.index)
    )
    cand_pairs = pd.Series(list(zip(cand_vids, cand_gids, strict=True)))
    if bool(cand_pairs.duplicated().any()):
        dup_pair = cand_pairs[cand_pairs.duplicated()].iloc[0]
        raise ValueError(f"Candidate table contains duplicate (variant_id, gene_id) row {dup_pair!r}")
    cand_genes_by_vid: dict[str, set[str]] = {}
    cand_counts_by_vid: dict[str, int] = {}
    for vid_i, gid_i in zip(cand_vids, cand_gids, strict=True):
        cand_genes_by_vid.setdefault(vid_i, set()).add(gid_i)
        cand_counts_by_vid[vid_i] = cand_counts_by_vid.get(vid_i, 0) + 1
    for vid_i, gset in cand_genes_by_vid.items():
        if cand_counts_by_vid[vid_i] > 1 and "" in gset:
            raise ValueError(f"Candidate table mixes gene-attributed and unattributed rows for duplicate {vid_i!r}")
    _validate_unique_null_controls(null_df, label="Null")
    if fold1_null_df is not None:
        _validate_unique_null_controls(fold1_null_df, label="FOLD_1 null")

    provenance_verified = _validate_provenance_across_tables(
        cand_df=cand_df,
        null_df=null_df,
        fold1_df=fold1_df,
        fold1_null_df=fold1_null_df,
        grad_df=grad_df,
        require_provenance=require_provenance,
    )

    if stratify_by_stratum:
        if "stratum" not in cand_df.columns or "stratum" not in null_df.columns:
            raise ValueError(
                "--stratify-by-stratum requires a 'stratum' column in both candidate and null tables"
            )
        cand_strata = cand_df["stratum"].map(_clean_str)
        if (cand_strata == "").any():
            bad_vid = str(cand_df.loc[cand_strata == "", "variant_id"].iloc[0])
            raise ValueError(
                f"--stratify-by-stratum requested, but candidate {bad_vid!r} has an empty stratum"
            )

    has_egene_readout = any(r.endswith("_egene_abs") for r in readouts)
    avi_lookup = _index_variant_only_table(avi_df, label="Atlas AVI")
    grad_lookup = _index_gene_scoped_table(
        grad_df,
        label="Enhancer gradients",
        cand_genes_by_vid=cand_genes_by_vid,
        require_gene_disambiguation=True,
    )
    fold1_lookup = _index_gene_scoped_table(
        fold1_df,
        label="FOLD_1",
        cand_genes_by_vid=cand_genes_by_vid,
        require_gene_disambiguation=has_egene_readout,
    )

    null_strata_col = null_df["stratum"].map(_clean_str) if stratify_by_stratum else None
    needed_strata = sorted(set(cand_df["stratum"].map(_clean_str))) if stratify_by_stratum else ["ALL"]
    if stratify_by_stratum and fold1_null_df is not None and "stratum" not in fold1_null_df.columns:
        raise ValueError("--stratify-by-stratum requires a 'stratum' column in fold1_null_df when supplied")
    f1_null_strata_col = (
        fold1_null_df["stratum"].map(_clean_str)
        if (stratify_by_stratum and fold1_null_df is not None)
        else None
    )

    null_stats: dict[tuple[str, str], NullPoolSummary] = {}
    f1_null_stats: dict[tuple[str, str], NullPoolSummary] = {}
    for strat_label in needed_strata:
        sub_null = null_df[null_strata_col == strat_label] if null_strata_col is not None else null_df
        sub_f1_null = (
            (fold1_null_df[f1_null_strata_col == strat_label] if f1_null_strata_col is not None else fold1_null_df)
            if fold1_null_df is not None
            else None
        )
        for rd in readouts:
            pool_all = _summarize_null_pool(
                sub_null,
                rd,
                strat_label=strat_label,
                min_null_size=min_null_size,
                pool_prefix="empirical",
                missing_allele_label="UNKNOWN_NO_NULL_ALLELES",
            )
            null_stats[(strat_label, rd)] = pool_all
            if sub_f1_null is not None:
                pool_f1 = _summarize_null_pool(
                    sub_f1_null,
                    rd,
                    strat_label=strat_label,
                    min_null_size=min_null_size,
                    pool_prefix="FOLD_1",
                    missing_allele_label="UNKNOWN_NO_FOLD1_NULL_ALLELES",
                )
                if pool_f1.column_used != pool_all.column_used:
                    raise ValueError(
                        f"Mismatched null calibration column between ALL_FOLDS ({pool_all.column_used!r}) "
                        f"and FOLD_1 ({pool_f1.column_used!r}) for readout={rd!r} stratum={strat_label!r}"
                    )
                f1_null_stats[(strat_label, rd)] = pool_f1

    rows: list[dict[str, object]] = []
    for _, crow in cand_df.iterrows():
        vid = _clean_str(crow["variant_id"])
        chrom = _clean_str(crow.get("chrom", ""))
        raw_pos = _coerce_scalar_float(crow.get("pos", np.nan))
        pos: object = int(raw_pos) if np.isfinite(raw_pos) else np.nan
        ref = _clean_str(crow.get("ref", ""))
        alt = _clean_str(crow.get("alt", ""))
        gid = _strip_ensembl_version(crow.get("gene_id", ""))
        stratum = _clean_str(crow.get("stratum", ""))
        default_imp_mode = _clean_str(crow.get("imputation_mode", ""))

        avi_phred = float("nan")
        top_shap = ""
        if avi_lookup is not None and vid in avi_lookup.index:
            arow = avi_lookup.loc[vid]
            avi_phred = _coerce_scalar_float(arow.get("avi_phred", np.nan))
            top_shap = _clean_str(arow.get("top_shap_modality", ""))

        enh_score = float("nan")
        enh_scored: object = np.nan
        grow = _lookup_gene_scoped_row(grad_lookup, vid, gid)
        if grow is not None:
            enh_score = _coerce_scalar_float(grow.get("enh_tile500_score", np.nan))
            raw_sc = grow.get("enh_is_scored", np.nan)
            if raw_sc is not None and not pd.isna(raw_sc) and str(raw_sc).strip() != "":
                enh_scored = str(raw_sc).strip().lower() == "true" if isinstance(raw_sc, str) else bool(raw_sc)
        f1_row = _lookup_gene_scoped_row(fold1_lookup, vid, gid)

        strat_key = stratum if stratify_by_stratum else "ALL"
        for rd in readouts:
            imp_mode = _resolve_readout_imputation_mode(crow, cand_df.columns, rd, default_imp_mode)
            imp_flag = _classify_imputation(imp_mode)
            imp_study_ok = _is_study_imputation_acceptable(imp_mode)
            raw_case = _coerce_scalar_float(crow[rd])
            case_val = float(abs(raw_case)) if np.isfinite(raw_case) else float("nan")
            pool_all = null_stats[(strat_key, rd)]
            pool_f1 = f1_null_stats.get((strat_key, rd))
            null_col_used = pool_all.column_used
            null_n = pool_all.n
            null_med = pool_all.median
            null_q95 = pool_all.q95
            null_q99 = pool_all.q99
            var_class_flag = _classify_variant_class_from_pools(ref, alt, pool_all, pool_f1)
            emp_p = pool_all.empirical_p(case_val)

            signed_col = rd[:-len("_egene_abs")] + "_egene_signed" if rd.endswith("_egene_abs") else None
            case_signed = (
                _coerce_scalar_float(crow.get(signed_col, np.nan))
                if (signed_col is not None and signed_col in cand_df.columns)
                else float("nan")
            )

            f1_val = float("nan")
            f1_signed = float("nan")
            f1_ratio = float("nan")
            f1_null_q95 = float("nan")
            f1_emp_p = float("nan")
            f1_sign_bool: bool | None = None
            f1_status = "NA"
            f1_conc: object = np.nan
            if f1_row is not None:
                if signed_col is not None and signed_col in f1_row.index:
                    f1_signed = _coerce_scalar_float(f1_row.get(signed_col, np.nan))
                if rd in f1_row.index:
                    raw_f1 = _coerce_scalar_float(f1_row.get(rd, np.nan))
                    if np.isfinite(raw_f1):
                        f1_val = float(abs(raw_f1))
            has_f1_null = pool_f1 is not None
            if pool_f1 is not None:
                f1_null_q95 = pool_f1.q95
                f1_emp_p = pool_f1.empirical_p(f1_val)
            if np.isfinite(case_signed) and np.isfinite(f1_signed) and case_signed != 0.0 and f1_signed != 0.0:
                f1_sign_bool = bool(np.sign(case_signed) == np.sign(f1_signed))
            if np.isfinite(case_val) and np.isfinite(f1_val):
                if case_val > 0.0:
                    f1_ratio = float(f1_val / case_val)
                sign_ok = (f1_sign_bool is True) if rd.endswith("_egene_abs") else True
                diag_f1_q95 = f1_null_q95 if has_f1_null else null_q95
                f1_conc = bool(
                    (case_val <= null_q95 and f1_val <= diag_f1_q95)
                    or (
                        case_val > null_q95
                        and f1_val > diag_f1_q95
                        and f1_val >= 0.5 * case_val
                        and sign_ok
                    )
                )
                if not has_f1_null:
                    f1_status = "UNVALIDATED_NO_FOLD1_NULL"
                elif not provenance_verified:
                    f1_status = "UNVALIDATED_MISSING_PROVENANCE"
                elif case_val > null_q95 and f1_val > f1_null_q95 and f1_val >= 0.5 * case_val and sign_ok:
                    f1_status = "CONCORDANT_HIT"
                elif case_val <= null_q95 and f1_val <= f1_null_q95:
                    f1_status = "CONCORDANT_NULL"
                else:
                    f1_status = "DISCORDANT"
            f1_sign_match: object = f1_sign_bool if f1_sign_bool is not None else np.nan
            rd_gate_eligible = rd.endswith("_egene_abs") or (rd in {"atac_maxabs", "sc_atac_maxabs"})
            f1_p_ok = bool(has_f1_null and np.isfinite(f1_emp_p) and f1_emp_p <= 0.02)
            class_ok = var_class_flag == "OK_CLASS_COMPATIBLE"
            passes_gate = bool(
                provenance_verified
                and rd_gate_eligible
                and np.isfinite(emp_p)
                and emp_p <= 0.01
                and f1_status == "CONCORDANT_HIT"
                and f1_p_ok
                and imp_study_ok
                and class_ok
            )

            rows.append({
                "variant_id": vid,
                "chrom": chrom,
                "pos": pos,
                "ref": ref,
                "alt": alt,
                "gene_id": gid,
                "stratum": stratum,
                "readout": rd,
                "null_column_used": null_col_used,
                "case_score": case_val,
                "null_n": null_n,
                "null_median": null_med,
                "null_q95": null_q95,
                "null_q99": null_q99,
                "empirical_p": emp_p,
                "imputation_mode": imp_mode,
                "imputation_flag": imp_flag,
                "variant_class_mismatch": var_class_flag,
                "fold1_score": f1_val,
                "fold1_null_q95": f1_null_q95,
                "fold1_empirical_p": f1_emp_p,
                "fold1_status": f1_status,
                "fold1_concordant": f1_conc,
                "passes_study_gate": passes_gate,
                "avi_phred": avi_phred,
                "top_shap_modality": top_shap,
                "enh_tile500_score": enh_score,
                "enh_is_scored": enh_scored,
                "case_signed": case_signed,
                "fold1_signed": f1_signed,
                "fold1_ratio": f1_ratio,
                "fold1_sign_match": f1_sign_match,
            })

    return pd.DataFrame(rows, columns=OUTPUT_COLUMNS)


def run(args: argparse.Namespace) -> None:
    cand_df = _read_tsv(args.candidates)
    null_df = _read_tsv(args.nulls)
    fold1_df = _read_tsv(args.fold1_candidates) if args.fold1_candidates else None
    fold1_null_df = _read_tsv(args.fold1_nulls) if args.fold1_nulls else None
    avi_df = _read_tsv(args.atlas_avi) if args.atlas_avi else None
    grad_df = _read_tsv(args.enhancer_gradients) if args.enhancer_gradients else None

    readouts = _detect_readouts(cand_df, null_df, args.readouts, min_null_size=args.min_null_size)
    out_df = calibrate_against_null(
        cand_df,
        null_df,
        readouts=readouts,
        min_null_size=args.min_null_size,
        stratify_by_stratum=args.stratify_by_stratum,
        fold1_df=fold1_df,
        fold1_null_df=fold1_null_df,
        avi_df=avi_df,
        grad_df=grad_df,
        require_provenance=True,
    )
    out_df.to_csv(args.output, sep="\t", index=False)


def parse_arguments(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Calibrate AlphaGenome 2 raw variant scores against matched cCRE empirical null controls",
    )
    parser.add_argument("--candidates", required=True, help="Candidate summary TSV from alphagenome2_variant_scorer")
    parser.add_argument("--nulls", required=True, help="Matched cCRE null summary TSV from alphagenome2_variant_scorer")
    parser.add_argument("--output", required=True, help="Output calibrated evidence TSV")
    parser.add_argument("--fold1-candidates", default=None, help="Optional FOLD_1 candidate summary TSV")
    parser.add_argument("--fold1-nulls", default=None, help="Optional model-matched FOLD_1 null summary TSV")
    parser.add_argument("--atlas-avi", default=None, help="Optional alphagenome_atlas_avi TSV")
    parser.add_argument("--enhancer-gradients", default=None, help="Optional alphagenome2_enhancer_gradients TSV")
    parser.add_argument(
        "--readouts",
        nargs="+",
        default=None,
        help="Score columns to calibrate (default: auto-detect)",
    )
    parser.add_argument(
        "--min-null-size",
        type=int,
        default=200,
        help="Minimum required finite null controls (default: 200)",
    )
    parser.add_argument(
        "--stratify-by-stratum",
        action="store_true",
        help="Calibrate within matching regulatory stratum",
    )
    parser.add_argument("--verbose", action="store_true")
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    return parser.parse_args(argv)


def main() -> None:
    args = parse_arguments()
    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="%(asctime)s - %(levelname)s - %(message)s",
        handlers=[logging.StreamHandler(sys.stderr)],
    )
    try:
        run(args)
    except Exception as exc:
        logging.error("Fatal error: %s", exc)
        if args.verbose:
            logging.exception("Details:")
        sys.exit(1)


if __name__ == "__main__":
    main()
