"""Phase 50 carryover-controlled CAR-T functional analyzer, outcome classifier & strict experimental ingestion.

Extends Phase 37/38/48/49 workflows without duplicating them. Never discards failed samples,
never executes uploaded code, and separates synthetic fixtures from REAL_EXPERIMENTAL_DATA.
"""

from __future__ import annotations

import hashlib
import io
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from src.pipeline.phase48.surface_and_cart_workflows import analyze_cart_functional_table
from src.pipeline.phase49.surface_dose_cart_safety import SYNTHETIC_MARKERS, validate_cytokine_table, validate_washout_durability_table

ALLOWED_UPLOAD_EXTS: frozenset[str] = frozenset({".csv", ".tsv", ".fcs"})

REQUIRED_METADATA_BASE: tuple[str, ...] = (
    "sample_id", "bio_rep_id", "condition", "drug", "dose_nm", "cell_line", "target_antigen", "unit", "control_type",
)


def evaluate_cart_with_carryover_controls(df: pd.DataFrame) -> dict[str, Any]:
    """4-factor CAR-T killing attribution: (1) antigen density, (2) direct drug tox, (3) target susceptibility, (4) drug carryover."""
    base = analyze_cart_functional_table(df)
    if not base.get("valid"):
        return {**base, "carryover_check": "FAILED_SCHEMA_OR_EMPTY", "four_factor_attribution": "INCONCLUSIVE"}

    d = base["annotated_rows"].copy()
    has_carry = "carryover_supernatant_ctrl" in d.columns and bool(d["carryover_supernatant_ctrl"].astype(bool).any())
    has_washout = "is_washout_arm" in d.columns and bool(d["is_washout_arm"].astype(bool).any())
    has_cart_only = bool(d["condition"].astype(str).str.upper().isin({"CART_ONLY", "CART-ONLY"}).any())
    has_untreated = bool(d["condition"].astype(str).str.upper().isin({"UNTREATED", "UNT"}).any())
    has_dual = "cart_construct" in d.columns and bool(d["cart_construct"].astype(str).str.upper().str.contains("DUAL|19.*22|22.*19").any())

    carry_excess_pp = np.nan
    if has_carry:
        c_rows = d[d["carryover_supernatant_ctrl"].astype(bool)]
        v_rows = d[(d["condition"].astype(str).str.upper() == "VEHICLE") & (~d["carryover_supernatant_ctrl"].astype(bool))]
        if not c_rows.empty and not v_rows.empty:
            carry_excess_pp = round(float(c_rows["measured_lysis_pct"].mean() - v_rows["measured_lysis_pct"].mean()), 2)

    # Susceptibility check: did KO-NEG pretreated cells get killed more than KO-NEG vehicle?
    ko_sub = d[(d["is_ko_neg_control"] == True) & (d["effector_type"].astype(str).str.upper() == "CART")]  # noqa: E712
    ko_delta_pp = np.nan
    if not ko_sub.empty:
        kt = ko_sub[~ko_sub["condition"].astype(str).str.upper().isin({"VEHICLE", "UNTREATED", "UNT"})]["net_immune_lysis_pct"].mean()
        kv = ko_sub[ko_sub["condition"].astype(str).str.upper() == "VEHICLE"]["net_immune_lysis_pct"].mean()
        if pd.notna(kt) and pd.notna(kv):
            ko_delta_pp = round(float(kt - kv), 2)

    carryover_clean = (not np.isfinite(carry_excess_pp)) or (carry_excess_pp <= 5.0)
    susceptibility_confounded = np.isfinite(ko_delta_pp) and ko_delta_pp > 10.0
    controls_ok = (
        bool(base["summary"]["controls_complete_for_l5"])
        and has_carry
        and has_washout
        and has_cart_only
        and has_untreated
    )
    mean_did = np.nan
    did_rows = []
    non_tx_ctrls = {"VEHICLE", "VEH", "VEH-DMSO", "DMSO", "UNTREATED", "UNT", "CART_ONLY", "CART-ONLY", "CARRY_SUP", "CARRYOVER"}
    carry_mask = d["carryover_supernatant_ctrl"].astype(bool) if "carryover_supernatant_ctrl" in d.columns else pd.Series(False, index=d.index)
    wt_tx = d[(d["is_ko_neg_control"] == False) & (~carry_mask)]  # noqa: E712
    for _, gdf in wt_tx.groupby("donor_id"):
        cu = gdf["condition"].astype(str).str.upper()
        car_t = gdf[(gdf["effector_type"].str.upper() == "CART") & (~cu.isin(non_tx_ctrls))]["net_immune_lysis_pct"].mean()
        car_v = gdf[(gdf["effector_type"].str.upper() == "CART") & (cu.isin({"VEHICLE", "VEH", "VEH-DMSO", "DMSO"}))]["net_immune_lysis_pct"].mean()
        utd_t = gdf[(gdf["effector_type"].str.upper() == "UTD") & (~cu.isin(non_tx_ctrls))]["net_immune_lysis_pct"].mean()
        utd_v = gdf[(gdf["effector_type"].str.upper() == "UTD") & (cu.isin({"VEHICLE", "VEH", "VEH-DMSO", "DMSO"}))]["net_immune_lysis_pct"].mean()
        if all(pd.notna([car_t, car_v, utd_t, utd_v])):
            did_rows.append(float((car_t - car_v) - (utd_t - utd_v)))
    if did_rows:
        mean_did = float(np.mean(did_rows))
    rho = base["summary"].get("mesf_vs_net_lysis_spearman_rho")

    if not controls_ok:
        attr = "INSUFFICIENT_CONTROLS_FOR_ATTRIBUTION"
    elif not carryover_clean:
        attr = "CONFOUNDED_BY_DRUG_CARRYOVER"
    elif susceptibility_confounded:
        attr = "CONFOUNDED_BY_ANTIGEN_INDEPENDENT_SUSCEPTIBILITY"
    elif np.isfinite(mean_did) and mean_did >= 10.0 and (rho is None or rho >= 0.3):
        attr = "ANTIGEN_ASSOCIATED_FUNCTIONAL_GAIN"
    else:
        attr = "NO_IMPROVED_CART_KILLING"

    return {
        **base,
        "has_carryover_control": has_carry,
        "has_washout_arm": has_washout,
        "has_cart_only_control": has_cart_only,
        "has_untreated_control": has_untreated,
        "has_dual_cd19_cd22_arm": has_dual,
        "carryover_excess_lysis_pp": carry_excess_pp if np.isfinite(carry_excess_pp) else None,
        "ko_neg_drug_minus_veh_pp": ko_delta_pp if np.isfinite(ko_delta_pp) else None,
        "controls_complete_for_l6": controls_ok,
        "mean_did_cart_minus_utd_pp": round(mean_did, 2) if np.isfinite(mean_did) else None,
        "four_factor_attribution": attr,
        "cart_efficacy_claimed": attr == "ANTIGEN_ASSOCIATED_FUNCTIONAL_GAIN",
    }


def classify_experimental_outcome(
    *,
    rna_sig_up: bool,
    rna_lfc: float,
    surface_measured: bool,
    surface_sig_up: bool = False,
    surface_mesf_lfc: float = 0.0,
    viability_ok: bool = True,
    severe_collateral_loss: bool = False,
    identity_loss: bool = False,
    durable_washout_ok: bool = False,
    cart_functional_ok: bool = False,
    cart_carryover_or_suscept_confounded: bool = False,
    n_bio_reps: int = 0,
    controls_complete: bool = False,
) -> dict[str, Any]:
    """Classify Phase 50 outcome strictly; RNA-only evidence can NEVER return EXPERIMENTAL_SUCCESS."""
    if not surface_measured and rna_sig_up and rna_lfc >= 0.585:
        return {"outcome_class": "RNA_RESPONSE_ONLY_NOT_SUCCESS", "experimental_success": False, "reason": "RNA increased >=1.5x, but surface protein is unmeasured."}
    if surface_measured and (n_bio_reps < 3 or not controls_complete):
        return {"outcome_class": "INSUFFICIENT_EVIDENCE", "experimental_success": False, "reason": "Incomplete controls or <3 biological replicates."}
    if not viability_ok or severe_collateral_loss or identity_loss:
        return {"outcome_class": "FAILURE", "experimental_success": False, "reason": "Viability <70%, severe collateral antigen suppression, or B-cell identity loss."}
    if surface_measured and not (surface_sig_up and surface_mesf_lfc >= 0.585):
        return {"outcome_class": "FAILURE", "experimental_success": False, "reason": "No reproducible calibrated surface-antigen increase."}
    if cart_functional_ok and durable_washout_ok and not cart_carryover_or_suscept_confounded:
        return {"outcome_class": "FUNCTIONAL_RESTORATION", "experimental_success": True, "reason": "Durable surface restoration + carryover-free CAR-T functional gain."}
    if durable_washout_ok:
        return {"outcome_class": "DURABLE_RESTORATION", "experimental_success": False, "reason": "Durable post-washout surface gain; CAR-T functional proof still pending."}
    if surface_sig_up and surface_mesf_lfc >= 0.585:
        return {"outcome_class": "SURFACE_ANTIGEN_RESPONSE", "experimental_success": False, "reason": "Post-treatment surface increase; washout durability & CAR-T still pending."}
    return {"outcome_class": "INSUFFICIENT_EVIDENCE", "experimental_success": False, "reason": "Insufficient completed measurements."}


def validate_phase50_lab_upload(
    file_bytes: bytes,
    filename: str,
    assay_type: str,
    *,
    provenance_class: str = "REAL_EXPERIMENTAL_DATA",
) -> dict[str, Any]:
    """Safe, non-executing upload validator supporting FCS, flow, RT-qPCR, RNA-seq, viability, apoptosis, washout, CAR-T & cytokines."""
    safe_name = Path(filename).name
    sha = hashlib.sha256(file_bytes).hexdigest()
    ext = Path(safe_name).suffix.lower()
    if safe_name != filename or ".." in filename or ext not in ALLOWED_UPLOAD_EXTS:
        return {"valid": False, "qc_status": "REJECTED", "reason": f"Unsupported/unsafe filename or extension '{ext}' (CSV/TSV/FCS only; zero code execution).", "sha256": sha}

    if provenance_class == "REAL_EXPERIMENTAL_DATA":
        head_txt = file_bytes[:4096].decode("latin-1", errors="replace").upper()
        if any(m in safe_name.upper() for m in SYNTHETIC_MARKERS) or any(m in head_txt for m in ("SYNTHETIC TEST FIXTURE", "MOCK_DATA", "NOT EXPERIMENTAL DATA")):
            return {"valid": False, "qc_status": "REJECTED", "reason": "SYNTHETIC_FIXTURE_REJECTED_IN_REAL_DIR", "sha256": sha}

    if ext == ".fcs":
        if len(file_bytes) < 58 or not file_bytes[0:6].startswith(b"FCS"):
            return {"valid": False, "qc_status": "REJECTED", "reason": "INVALID_FCS_BINARY_HEADER", "sha256": sha}
        return {"valid": True, "qc_status": "FCS_HEADER_VALID_READY_FOR_PARSER", "filename": safe_name, "bytes": len(file_bytes), "sha256": sha, "provenance_class": provenance_class}

    try:
        sep = "\t" if ext == ".tsv" else ","
        df = pd.read_csv(io.BytesIO(file_bytes), sep=sep)
    except Exception as exc:
        return {"valid": False, "qc_status": "REJECTED", "reason": f"MALFORMED_TABLE: {exc}", "sha256": sha}

    if df.empty:
        return {"valid": False, "qc_status": "REJECTED", "reason": "EMPTY_TABLE", "sha256": sha}

    dup_n = int(df.duplicated(subset=["sample_id", "target_antigen"]).sum()) if {"sample_id", "target_antigen"}.issubset(df.columns) else int(df.duplicated().sum())
    if assay_type == "cart_coculture":
        res = evaluate_cart_with_carryover_controls(df)
    elif assay_type == "washout":
        res = validate_washout_durability_table(df)
    elif assay_type == "cytokines":
        res = validate_cytokine_table(df)
    else:
        miss = sorted(set(REQUIRED_METADATA_BASE) - set(df.columns))
        res = {"valid": len(miss) == 0 and dup_n == 0, "errors": ([f"Missing cols: {miss}"] if miss else []) + ([f"Duplicate records: {dup_n}"] if dup_n else [])}

    return {
        "valid": bool(res.get("valid", False)),
        "qc_status": "PASS" if res.get("valid") else "QC_FLAGGED_OR_REJECTED_RETAINED",
        "filename": safe_name, "assay_type": assay_type, "bytes": len(file_bytes), "n_rows": len(df),
        "n_duplicates": dup_n, "sha256": sha, "provenance_class": provenance_class,
        "missing_values_total": int(df.isna().sum().sum()),
        "details": {k: v for k, v in res.items() if k not in ("qc_rows", "donor_summary", "annotated_rows")},
    }
