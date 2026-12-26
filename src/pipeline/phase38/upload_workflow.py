"""Safe non-executing upload staging, validation, confirmation gating, and independent evidence comparison."""

from __future__ import annotations

import hashlib
import io
import json
from pathlib import Path
from typing import Any

import pandas as pd

from src.pipeline.phase37.ingestion import ingest_experimental_package, verify_sha256_manifest
from src.pipeline.phase37.runner import run_phase37_pipeline

from .deseq2_adapter import BulkRNASeqValidationError, run_bulk_rnaseq_deseq2, validate_bulk_rnaseq_inputs
from .schemas import (
    ALLOWED_PROVENANCE_CLASSES,
    ALLOWED_UPLOAD_EXTENSIONS,
    PRIMARY_HYPOTHESIS_ANTIGENS,
    SUPPORTED_UPLOAD_FILES,
)

# Restrict to known basenames only (prevents path traversal & arbitrary executable uploads)
_ALLOWED_FILENAMES = {str(v["filename"]) for v in SUPPORTED_UPLOAD_FILES.values()}


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def stage_and_validate_uploads(
    uploaded_files: dict[str, bytes],
    staging_dir: Path | str,
    *,
    min_bio_reps_per_group: int = 3,
) -> dict[str, Any]:
    """Safely stage uploaded CSV/TXT bytes into an isolated folder and validate without executing code."""
    stage = Path(staging_dir)
    stage.mkdir(parents=True, exist_ok=True)
    errors: list[str] = []
    warnings: list[str] = []
    file_summaries: list[dict[str, Any]] = []
    previews: dict[str, list[dict[str, Any]]] = {}

    for raw_name, content in sorted(uploaded_files.items()):
        safe_name = Path(raw_name).name
        if safe_name != raw_name or ".." in raw_name:
            errors.append(f"Rejected unsafe filename/path: '{raw_name}'.")
            continue
        ext = Path(safe_name).suffix.lower()
        if ext not in ALLOWED_UPLOAD_EXTENSIONS:
            errors.append(f"Rejected unsupported file extension '{ext}' for '{safe_name}' (CSV/TSV/TXT only; never executes code).")
            continue
        if safe_name not in _ALLOWED_FILENAMES:
            errors.append(f"Unrecognized upload filename '{safe_name}'. Allowed: {sorted(_ALLOWED_FILENAMES)}.")
            continue

        dest = stage / safe_name
        dest.write_bytes(content)
        digest = _sha256_bytes(content)
        rec: dict[str, Any] = {
            "filename": safe_name,
            "bytes": len(content),
            "sha256": digest,
            "rows": 0,
            "cols": 0,
            "status": "STAGED",
        }
        if ext in {".csv", ".tsv"}:
            try:
                sep = "\t" if ext == ".tsv" else ","
                df = pd.read_csv(io.BytesIO(content), sep=sep)
                rec["rows"] = int(len(df))
                rec["cols"] = int(df.shape[1])
                previews[safe_name] = json.loads(df.head(5).to_json(orient="records"))
            except Exception as exc:
                rec["status"] = "PARSE_ERROR"
                errors.append(f"Failed to parse '{safe_name}' as CSV/TSV: {exc}")
        file_summaries.append(rec)

    present = {r["filename"] for r in file_summaries if r["status"] == "STAGED"}

    # Checksum verification if sha256sums.txt provided
    sha_verified = False
    if "sha256sums.txt" in present:
        ok_sha, sha_errs, _ = verify_sha256_manifest(stage, sha256_file=stage / "sha256sums.txt")
        if ok_sha:
            sha_verified = True
        else:
            errors.extend(sha_errs)
    else:
        warnings.append("No sha256sums.txt uploaded; digests computed locally without external comparison.")

    # Phase 37 package validation if any Phase 37 file is present
    p37_names = {str(v["filename"]) for v in SUPPORTED_UPLOAD_FILES.values() if v["group"] == "phase37"}
    p37_ready = False
    if present & p37_names:
        req_p37 = {str(v["filename"]) for v in SUPPORTED_UPLOAD_FILES.values() if v["group"] == "phase37" and v["required_for_group"]}
        miss_p37 = sorted(req_p37 - present)
        if miss_p37:
            errors.append(f"Incomplete Phase 37 experimental package; missing required file(s): {miss_p37}")
        else:
            pkg = ingest_experimental_package(
                stage,
                data_provenance_class="SYNTHETIC_TEST_FIXTURE",  # schema dry-run only; never auto-promoted to REAL!
                sha256_file=stage / "sha256sums.txt" if "sha256sums.txt" in present else None,
                strict=False,
            )
            if pkg.is_valid:
                p37_ready = True
            else:
                errors.extend(pkg.errors)
            warnings.extend(pkg.warnings)

    # Phase 38 bulk RNA-seq validation if any bulk file is present
    bulk_ready = False
    bulk_meta_info: dict[str, Any] = {}
    bulk_names = {"bulk_rnaseq_counts.csv", "bulk_rnaseq_metadata.csv"}
    if present & bulk_names:
        miss_bulk = sorted(bulk_names - present)
        if miss_bulk:
            errors.append(f"Incomplete bulk RNA-seq upload; missing file(s): {miss_bulk}")
        else:
            try:
                cdf = pd.read_csv(stage / "bulk_rnaseq_counts.csv")
                mdf = pd.read_csv(stage / "bulk_rnaseq_metadata.csv")
                val = validate_bulk_rnaseq_inputs(
                    cdf, mdf, min_bio_reps_per_group=min_bio_reps_per_group, filename_hint="bulk_rnaseq_counts.csv"
                )
                bulk_meta_info = {
                    k: v for k, v in val.items() if k not in {"counts_clean", "metadata_clean"}
                }
                if val["valid"]:
                    bulk_ready = True
                else:
                    errors.extend(val["errors"])
                warnings.extend(val["warnings"])
            except Exception as exc:
                errors.append(f"Bulk RNA-seq validation error: {exc}")

    if not p37_ready and not bulk_ready and not errors:
        errors.append("No complete Phase 37 package or bulk RNA-seq pair was found in uploaded files.")

    report = {
        "valid_for_analysis": len(errors) == 0 and (p37_ready or bulk_ready),
        "staging_dir": str(stage),
        "provenance_auto_assigned": False,
        "requires_explicit_provenance_confirmation": True,
        "sha256_verified": sha_verified,
        "phase37_ready": p37_ready,
        "bulk_rnaseq_ready": bulk_ready,
        "bulk_validation_summary": bulk_meta_info,
        "files": file_summaries,
        "previews": previews,
        "errors": errors,
        "warnings": warnings,
    }
    (stage / "upload_preview_and_validation.json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8"
    )
    return report


def execute_confirmed_upload_analysis(
    validation_report: dict[str, Any],
    output_dir: Path | str,
    *,
    provenance_class: str | None,
    explicit_user_confirmation: bool,
    min_bio_reps_per_group: int = 3,
) -> dict[str, Any]:
    """Run Phase 37 and/or Phase 38 ONLY after explicit provenance selection and confirmation."""
    if not explicit_user_confirmation:
        raise BulkRNASeqValidationError([
            "Analysis blocked: explicit user confirmation is required before running uploaded data."
        ])
    if provenance_class not in ALLOWED_PROVENANCE_CLASSES:
        raise BulkRNASeqValidationError([
            f"Analysis blocked: provenance_class must be explicitly selected from {sorted(ALLOWED_PROVENANCE_CLASSES)}."
        ])
    if not validation_report.get("valid_for_analysis"):
        raise BulkRNASeqValidationError([
            "Analysis blocked: uploaded files failed validation checks. Fix reported errors first."
        ])

    stage = Path(validation_report["staging_dir"])
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    sha_file = stage / "sha256sums.txt" if (stage / "sha256sums.txt").exists() else None

    p37_res: dict[str, Any] | None = None
    p38_res: dict[str, Any] | None = None

    if validation_report.get("phase37_ready"):
        p37_res = run_phase37_pipeline(
            stage,
            out / "phase37_outputs",
            data_provenance_class=provenance_class,
            sha256_file=sha_file,
        )
    if validation_report.get("bulk_rnaseq_ready"):
        p38_res = run_bulk_rnaseq_deseq2(
            stage / "bulk_rnaseq_counts.csv",
            stage / "bulk_rnaseq_metadata.csv",
            out / "bulk_rnaseq_outputs",
            data_provenance_class=provenance_class,
            min_bio_reps_per_group=min_bio_reps_per_group,
            sha256_file=sha_file,
        )

    comparison = build_independent_evidence_comparison(p38_res, p37_res)
    comparison.to_csv(out / "independent_evidence_comparison.csv", index=False)
    return {
        "provenance_class": provenance_class,
        "explicit_user_confirmation": True,
        "phase37_executed": p37_res is not None,
        "bulk_rnaseq_executed": p38_res is not None,
        "phase37_results": p37_res,
        "bulk_rnaseq_results": p38_res,
        "evidence_comparison": json.loads(comparison.to_json(orient="records")),
    }


def build_independent_evidence_comparison(
    bulk_payload: dict[str, Any] | None,
    p37_payload: dict[str, Any] | None,
    *,
    antigens: tuple[str, ...] = ("CD22", "MS4A1", "CD19", "CD33", "CD276"),
) -> pd.DataFrame:
    """Display five modalities side by side WITHOUT pooling or double-counting evidence."""
    rows: list[dict[str, Any]] = []
    bulk_map = {
        str(r["target_antigen"]).upper(): r
        for r in (bulk_payload or {}).get("target_antigens", [])
    }
    p37_rna = (p37_payload or {}).get("rna_stats", [])
    p37_surf = (p37_payload or {}).get("surface_stats", [])
    p37_ch = (p37_payload or {}).get("cell_health_summary", [])
    p37_cart = (p37_payload or {}).get("cart_stats", [])

    for ag in antigens:
        b = bulk_map.get(ag)
        rows.append({
            "target_antigen": ag,
            "is_primary_hypothesis": ag in PRIMARY_HYPOTHESIS_ANTIGENS,
            "modality_slot": "A_BULK_RNASEQ_DESEQ2",
            "status_or_label": b["evidence_label"] if b else "MISSING_NOT_PROVIDED",
            "n_bio_reps": f"ref={b['n_bio_reps_ref']};trt={b['n_bio_reps_treated']}" if b else "0",
            "effect_metric": "log2FoldChange_DESeq2",
            "effect_value": b["log2FoldChange"] if b else None,
            "adjusted_p_value": b["padj"] if b else None,
            "pooled_with_other_modalities": False,
        })

        r_hits = [r for r in p37_rna if str(r.get("target_gene", "")).upper() == ag]
        if r_hits:
            for r in r_hits:
                rows.append({
                    "target_antigen": ag,
                    "is_primary_hypothesis": ag in PRIMARY_HYPOTHESIS_ANTIGENS,
                    "modality_slot": f"B_RTQPCR_{r.get('cell_line', '')}",
                    "status_or_label": r.get("primary_test", "PRESENT"),
                    "n_bio_reps": f"pairs={r.get('n_genuine_pairs', 0)};trt={r.get('n_treated_bio_reps', 0)}",
                    "effect_metric": "log2FC_neg_ddCq",
                    "effect_value": r.get("log2fc_rna"),
                    "adjusted_p_value": r.get("q_bh_fdr"),
                    "pooled_with_other_modalities": False,
                })
        else:
            rows.append({
                "target_antigen": ag,
                "is_primary_hypothesis": ag in PRIMARY_HYPOTHESIS_ANTIGENS,
                "modality_slot": "B_RTQPCR",
                "status_or_label": "MISSING_NOT_PROVIDED",
                "n_bio_reps": "0",
                "effect_metric": "log2FC_neg_ddCq",
                "effect_value": None,
                "adjusted_p_value": None,
                "pooled_with_other_modalities": False,
            })

        s_hits = [r for r in p37_surf if str(r.get("target_antigen", "")).upper() == ag]
        if s_hits:
            for s in s_hits:
                rows.append({
                    "target_antigen": ag,
                    "is_primary_hypothesis": ag in PRIMARY_HYPOTHESIS_ANTIGENS,
                    "modality_slot": f"C_SURFACE_FLOW_{s.get('cell_line', '')}",
                    "status_or_label": s.get("mesf_calibration_status", "PRESENT"),
                    "n_bio_reps": f"pairs={s.get('n_genuine_pairs', 0)};trt={s.get('n_treated_bio_reps', 0)}",
                    "effect_metric": "mesf_log2FC",
                    "effect_value": s.get("mesf_log2fc"),
                    "adjusted_p_value": s.get("q_bh_fdr"),
                    "pooled_with_other_modalities": False,
                })
        else:
            rows.append({
                "target_antigen": ag,
                "is_primary_hypothesis": ag in PRIMARY_HYPOTHESIS_ANTIGENS,
                "modality_slot": "C_SURFACE_FLOW",
                "status_or_label": "MISSING_NOT_PROVIDED",
                "n_bio_reps": "0",
                "effect_metric": "mesf_log2FC",
                "effect_value": None,
                "adjusted_p_value": None,
                "pooled_with_other_modalities": False,
            })

        # Cell health (D) & CAR-T functional (E) remain separate rows
        ch_status = "PRESENT" if p37_ch else "MISSING_NOT_PROVIDED"
        rows.append({
            "target_antigen": ag,
            "is_primary_hypothesis": ag in PRIMARY_HYPOTHESIS_ANTIGENS,
            "modality_slot": "D_CELL_HEALTH",
            "status_or_label": ch_status,
            "n_bio_reps": str(len(p37_ch)),
            "effect_metric": "all_reps_ge_70_pass",
            "effect_value": None,
            "adjusted_p_value": None,
            "pooled_with_other_modalities": False,
        })

        c_hits = [r for r in p37_cart if str(r.get("target_antigen", "")).upper() == ag]
        if c_hits:
            for c in c_hits:
                rows.append({
                    "target_antigen": ag,
                    "is_primary_hypothesis": ag in PRIMARY_HYPOTHESIS_ANTIGENS,
                    "modality_slot": f"E_CART_FUNCTIONAL_{c.get('cell_line', '')}",
                    "status_or_label": f"converged={c.get('model_converged')}",
                    "n_bio_reps": f"donors={c.get('n_donors', 0)}",
                    "effect_metric": "interaction_pano_x_cart_pp",
                    "effect_value": c.get("interaction_pano_x_cart_pp"),
                    "adjusted_p_value": c.get("q_bh_fdr"),
                    "pooled_with_other_modalities": False,
                })
        else:
            rows.append({
                "target_antigen": ag,
                "is_primary_hypothesis": ag in PRIMARY_HYPOTHESIS_ANTIGENS,
                "modality_slot": "E_CART_FUNCTIONAL",
                "status_or_label": "MISSING_NOT_PROVIDED",
                "n_bio_reps": "0",
                "effect_metric": "interaction_pano_x_cart_pp",
                "effect_value": None,
                "adjusted_p_value": None,
                "pooled_with_other_modalities": False,
            })

    return pd.DataFrame(rows)
