"""Validation checks and fail-closed CellGemma ingestion interface for Phase 27."""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from src.pipeline.phase27.common import TARGET_ANTIGENS, sha256_file, utc_now_iso


def validate_stage_a_outputs(
    counts_df: pd.DataFrame,
    meta_df: pd.DataFrame,
    gene_map_df: pd.DataFrame,
) -> dict[str, Any]:
    """Validate GSE214319 NCBI raw counts, metadata alignment, and Entrez-to-HGNC mapping."""
    errors: list[str] = []
    warnings: list[str] = []

    if meta_df["gsm_id"].duplicated().any():
        errors.append("Duplicate GSM IDs detected in sample metadata.")
    if len(meta_df) != 21:
        warnings.append(f"Expected 21 GSM samples in GSE214319 metadata, observed {len(meta_df)}.")

    expected_counts = {
        "NALM6": 4,
        "REH-WT": 4,
        "REH-GCR": 4,
        "Healthy_BM_Pre-B": 3,
        "Healthy_BM_Pre-pro-B": 3,
        "Healthy_BM_Pro-B": 3,
    }
    obs_counts = meta_df["sample_group"].value_counts().to_dict()
    for grp, exp_n in expected_counts.items():
        if obs_counts.get(grp, 0) != exp_n:
            errors.append(f"Group {grp!r} count mismatch: expected {exp_n}, got {obs_counts.get(grp, 0)}.")

    missing_cols = [gsm for gsm in meta_df["gsm_id"] if gsm not in counts_df.columns]
    cell_line_gsms = meta_df.loc[meta_df["is_b_all_cell_line"], "gsm_id"].tolist()
    missing_cell_lines = [gsm for gsm in cell_line_gsms if gsm not in counts_df.columns]
    if missing_cell_lines:
        errors.append(
            f"B-ALL cell-line GSM IDs missing from raw counts matrix: {missing_cell_lines}."
        )
    if missing_cols:
        missing_healthy = [g for g in missing_cols if g not in missing_cell_lines]
        if missing_healthy:
            warnings.append(
                f"{len(missing_healthy)} untreated healthy-donor GSMs absent from NCBI rnaseq_counts output: {missing_healthy}."
            )

    shared_cols = [c for c in meta_df["gsm_id"] if c in counts_df.columns]
    vals = counts_df[shared_cols].to_numpy(dtype=np.float64)
    if not np.isfinite(vals).all():
        errors.append("Non-finite values detected in raw counts matrix.")
    if (vals < 0).any():
        errors.append("Negative values detected in raw counts matrix.")
    if not np.all(vals == np.floor(vals)):
        errors.append("Non-integer values detected in raw counts matrix.")

    if counts_df.index.duplicated().any():
        errors.append("Duplicate Entrez Gene IDs in raw counts index.")

    dup_syms = int(gene_map_df["hgnc_symbol"].dropna().duplicated().sum())
    unmapped = int(gene_map_df["hgnc_symbol"].isna().sum())
    if dup_syms > 0:
        warnings.append(f"{dup_syms} duplicate HGNC symbols mapped across distinct Entrez IDs (preserved by Entrez ID).")
    if unmapped > 0:
        warnings.append(f"{unmapped} Entrez IDs lacked HGNC mapping in Homo_sapiens.gene_info.gz.")

    present_targets = sorted(set(TARGET_ANTIGENS) & set(gene_map_df["hgnc_symbol"].dropna().str.upper()))
    missing_targets = sorted(set(TARGET_ANTIGENS) - set(present_targets))
    if missing_targets:
        errors.append(f"Missing target antigens in GSE214319 mapped gene table: {missing_targets}.")

    return {
        "valid": len(errors) == 0,
        "errors": errors,
        "warnings": warnings,
        "n_genes_raw": int(counts_df.shape[0]),
        "n_samples_in_geo_soft": int(len(meta_df)),
        "n_samples_matched": len(shared_cols),
        "n_b_all_cell_lines_matched": int(len(cell_line_gsms) - len(missing_cell_lines)),
        "missing_from_ncbi_counts": missing_cols,
        "sample_group_counts": {k: int(v) for k, v in obs_counts.items()},
        "duplicate_hgnc_symbols": dup_syms,
        "unmapped_entrez_ids": unmapped,
        "target_antigens_present": present_targets,
        "target_antigens_missing": missing_targets,
    }


def validate_stage_b_outputs(
    de_by_line: dict[str, pd.DataFrame],
    antigen_df: pd.DataFrame,
) -> dict[str, Any]:
    """Validate PyDESeq2 genome-wide DE outputs and 5-antigen extraction."""
    errors: list[str] = []
    warnings: list[str] = []
    required_cols = {"entrez_id", "hgnc_symbol", "baseMean", "log2FoldChange", "pvalue", "padj"}
    for line, df in de_by_line.items():
        miss = required_cols - set(df.columns)
        if miss:
            errors.append(f"{line}: missing DE columns {sorted(miss)}.")
        if df.empty:
            errors.append(f"{line}: empty DE table.")
        if df["entrez_id"].duplicated().any():
            errors.append(f"{line}: duplicate Entrez IDs in DE table.")
        lfc = pd.to_numeric(df["log2FoldChange"], errors="coerce")
        if np.isinf(lfc.dropna()).any():
            errors.append(f"{line}: infinite log2FoldChange values present.")
        warnings.append(f"{line}: n=2 treated vs n=2 control (low statistical power; exploratory).")

    expected_pairs = len(de_by_line) * len(TARGET_ANTIGENS)
    if len(antigen_df) != expected_pairs:
        errors.append(f"Expected {expected_pairs} target-antigen rows, found {len(antigen_df)}.")

    return {
        "valid": len(errors) == 0,
        "errors": errors,
        "warnings": warnings,
        "cell_lines_tested": sorted(de_by_line.keys()),
        "genome_rows_per_line": {k: int(len(v)) for k, v in de_by_line.items()},
        "antigen_rows": int(len(antigen_df)),
    }


def validate_stage_c_outputs(
    nalm6_summary_df: pd.DataFrame,
    pathway_df: pd.DataFrame,
    robustness_df: pd.DataFrame,
) -> dict[str, Any]:
    """Validate NALM6 CROP-seq reuse, GO/Reactome enrichment, and robustness outputs."""
    errors: list[str] = []
    warnings: list[str] = []
    if len(nalm6_summary_df) != 17:
        errors.append(f"Expected 17 NALM6 CROP-seq targets, found {len(nalm6_summary_df)}.")
    if "nk_coculture_cells_included" in nalm6_summary_df.columns:
        if int((nalm6_summary_df["nk_coculture_cells_included"] != 0).sum()) > 0:
            errors.append("NK co-culture cells leaked into NALM6 noNK analysis.")
    if pathway_df.empty:
        warnings.append("Combined pathway enrichment table is empty.")
    if robustness_df.empty:
        warnings.append("Pathway robustness table is empty.")
    if "modality" in pathway_df.columns and pathway_df["modality"].isna().any():
        errors.append("Missing modality tags in pathway enrichment table.")
    return {
        "valid": len(errors) == 0,
        "errors": errors,
        "warnings": warnings,
        "n_nalm6_targets": int(len(nalm6_summary_df)),
        "n_pathway_rows": int(len(pathway_df)),
        "n_robustness_rows": int(len(robustness_df)),
    }


def validate_stage_d_outputs(
    target_df: pd.DataFrame,
    compound_df: pd.DataFrame,
) -> dict[str, Any]:
    """Validate dynamic ChEMBL target and bioactivity tables."""
    errors: list[str] = []
    warnings: list[str] = []
    if target_df.empty:
        errors.append("Derived target table is empty; Stage D received no upstream targets.")
    if "chembl_target_id" not in target_df.columns:
        errors.append("Missing chembl_target_id column in target table.")
    if compound_df.empty:
        warnings.append("No ChEMBL bioactivity records passed quality filters.")
    else:
        for col in ("molecule_chembl_id", "target_gene_symbol", "standard_type", "standard_value"):
            if col not in compound_df.columns:
                errors.append(f"Missing required column {col!r} in compound bioactivity table.")
        if "assay_organism" in compound_df.columns:
            non_human = compound_df[
                compound_df["assay_organism"].notna()
                & (compound_df["assay_organism"].astype(str).str.lower() != "homo sapiens")
            ]
            if not non_human.empty:
                warnings.append(f"{len(non_human)} records have non-human or mixed assay organism metadata.")
    return {
        "valid": len(errors) == 0,
        "errors": errors,
        "warnings": warnings,
        "n_targets_queried": int(len(target_df)),
        "n_targets_with_chembl_id": int(target_df["chembl_target_id"].notna().sum()) if "chembl_target_id" in target_df.columns else 0,
        "n_bioactivity_rows": int(len(compound_df)),
    }


def _is_nonneg_int(val: Any) -> bool:
    return isinstance(val, int) and not isinstance(val, bool) and val >= 0


def validate_and_ingest_cellgemma_bundle(
    output_path: Path | None,
    *,
    expected_prompts_path: Path | None = None,
    expected_count: int | None = None,
    allow_partial: bool = True,
) -> dict[str, Any]:
    """Fail-closed interface for importing genuinely executed CellGemma Kaggle outputs later.

    Never fabricates predictions and never treats baseline models as CellGemma outputs.
    Optionally cross-checks exact per-prompt hashes against ``nalm6_noNK_stage1_prompts.jsonl``.
    """
    if output_path is None:
        return {
            "status": "NOT_EXECUTED",
            "source_path": None,
            "predictions_loaded": 0,
            "b_all_decoder_matched": False,
            "verified_rows": [],
            "note": (
                "No executed CellGemma perturbation output file provided. Keeping status strictly "
                "NOT_EXECUTED with NaN prediction fields (zero fabricated or fallback-as-model values)."
            ),
        }
    if not output_path.exists():
        return {
            "status": "NOT_EXECUTED_FILE_NOT_FOUND",
            "source_path": str(output_path),
            "predictions_loaded": 0,
            "b_all_decoder_matched": False,
            "verified_rows": [],
            "note": f"Specified CellGemma output file does not exist: {output_path}",
        }
    expected_by_target: dict[str, dict[str, Any]] = {}
    if expected_prompts_path is not None:
        if not expected_prompts_path.exists():
            return {
                "status": "REJECTED_INVALID_OUTPUT",
                "source_path": str(output_path),
                "source_sha256": sha256_file(output_path),
                "predictions_loaded": 0,
                "b_all_decoder_matched": False,
                "errors": [f"Expected prompts file not found: {expected_prompts_path}"],
                "verified_rows": [],
                "ingested_utc": utc_now_iso(),
            }
        for pline in expected_prompts_path.read_text(encoding="utf-8").splitlines():
            if pline.strip():
                prec = json.loads(pline)
                expected_by_target[str(prec["library_target_symbol"]).strip().upper()] = prec

    rows: list[dict[str, Any]] = []
    errors: list[str] = []
    seen_targets: set[str] = set()
    expected_model_id = "google/cellgemma-e4b"
    expected_rev = "6212145e0131d3744171739ea5232afc6aaa7c76"
    for idx, line in enumerate(output_path.read_text(encoding="utf-8").splitlines(), start=1):
        if not line.strip():
            continue
        try:
            rec = json.loads(line)
        except json.JSONDecodeError as exc:
            errors.append(f"Line {idx}: invalid JSON ({exc})")
            continue
        if not isinstance(rec, dict):
            errors.append(f"Line {idx}: expected JSON object")
            continue
        sym = str(rec.get("library_target_symbol") or "").strip().upper()
        if sym:
            if sym in seen_targets:
                errors.append(f"Line {idx}: duplicate library_target_symbol {sym!r}")
                continue
            seen_targets.add(sym)
        if expected_by_target:
            if sym not in expected_by_target:
                errors.append(f"Line {idx}: unknown library_target_symbol {sym!r}")
                continue
            prec = expected_by_target[sym]
            for hkey in (
                "wrapped_prompt_sha256",
                "source_top_k_sha256",
                "mean_global_top_k_sha256",
                "kg_sentence_sha256",
                "resolved_hgnc_symbol",
            ):
                if prec.get(hkey) is not None and rec.get(hkey) != prec.get(hkey):
                    errors.append(f"Line {idx} ({sym}): mismatch on {hkey}")
                    break
            else:
                if rec.get("fold_index") is not None and (
                    not _is_nonneg_int(rec.get("fold_index")) or int(rec["fold_index"]) != int(prec["fold_index"])
                ):
                    errors.append(f"Line {idx} ({sym}): fold_index mismatch")
                    continue
            if errors and errors[-1].startswith(f"Line {idx} ({sym}): mismatch"):
                continue
        if rec.get("model_id") is not None and rec.get("model_id") != expected_model_id:
            errors.append(f"Line {idx}: unexpected model_id {rec.get('model_id')!r}")
            continue
        if rec.get("model_revision") != expected_rev:
            errors.append(f"Line {idx}: unexpected model_revision {rec.get('model_revision')!r}")
            continue
        if rec.get("condition_used") is not None and rec.get("condition_used") != "CROPseq_NALM6_noNK":
            errors.append(f"Line {idx}: non-noNK condition {rec.get('condition_used')!r}")
            continue
        nk_val = rec.get("nk_coculture_cells_included")
        if nk_val is not None and (not _is_nonneg_int(nk_val) or int(nk_val) != 0):
            errors.append(f"Line {idx}: NK co-culture cells leaked ({nk_val!r})")
            continue
        if rec.get("b_all_decoder_matched") is True:
            errors.append(f"Line {idx}: invalid b_all_decoder_matched=True (0/13 official decoders match B-ALL)")
            continue
        nan_c = rec.get("logits_nan_count")
        inf_c = rec.get("logits_inf_count")
        if (not _is_nonneg_int(nan_c) or nan_c != 0) or (not _is_nonneg_int(inf_c) or inf_c != 0):
            errors.append(f"Line {idx}: non-finite logits flagged or missing finiteness counters.")
            continue
        gen_c = rec.get("generated_token_count")
        if gen_c is not None and (not _is_nonneg_int(gen_c) or gen_c <= 0):
            errors.append(f"Line {idx}: generated_token_count must be > 0")
            continue
        if rec.get("raw_generated_text") is not None and not str(rec.get("raw_generated_text") or "").strip():
            errors.append(f"Line {idx}: empty raw_generated_text")
            continue
        bad_count = False
        for k in ("parsed_up_count", "parsed_down_count"):
            val = rec.get(k)
            if not _is_nonneg_int(val):
                errors.append(f"Line {idx}: invalid {k}={val!r}")
                bad_count = True
                break
        if bad_count:
            continue
        # Official CellGemma has 0/13 B-ALL-matched ExpressionDecoders; enforce honestly.
        rec["b_all_decoder_matched"] = False
        rows.append(rec)

    if expected_count is not None and len(rows) != expected_count and not (allow_partial and 0 < len(rows) < expected_count):
        errors.append(f"Expected {expected_count} valid records, got {len(rows)}.")

    if errors or not rows:
        return {
            "status": "REJECTED_INVALID_OUTPUT",
            "source_path": str(output_path),
            "source_sha256": sha256_file(output_path),
            "predictions_loaded": 0,
            "b_all_decoder_matched": False,
            "errors": errors,
            "verified_rows": [],
            "ingested_utc": utc_now_iso(),
        }
    is_partial = expected_count is not None and len(rows) < expected_count
    return {
        "status": (
            "EXECUTED_STAGE1_PARTIAL_VERIFIED_OUT_OF_CONTEXT_DECODER"
            if is_partial
            else "EXECUTED_STAGE1_VERIFIED_OUT_OF_CONTEXT_DECODER"
        ),
        "source_path": str(output_path),
        "source_sha256": sha256_file(output_path),
        "predictions_loaded": len(rows),
        "expected_count": expected_count,
        "b_all_decoder_matched": False,
        "errors": [],
        "verified_rows": rows,
        "ingested_utc": utc_now_iso(),
    }
