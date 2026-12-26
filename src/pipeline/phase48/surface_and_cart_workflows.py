"""Phase 48 surface-antigen flow cytometry, CAR-T functional, dosing/washout & combination validators.

Extends Phase 37/38 experimental workflows without duplicating or modifying historical code.
Zero fabricated results; missing surface-protein values are NEVER interpreted as zero.
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from src.pipeline.phase46_47.combinations_and_dosing import (
    compute_bliss_excess,
    compute_hsa_excess,
    compute_zip_delta_matrix,
    fit_hill_dose_response,
)

REQUIRED_SURFACE_COLS: tuple[str, ...] = (
    "cell_line",
    "treatment",
    "dose_nm",
    "duration_h",
    "bio_replicate",
    "target_antigen",
    "antibody_clone",
    "instrument",
    "calibration_standard",
    "fmo_control_pass",
    "compensation_pass",
    "live_singlet_viability_pct",
    "pct_positive",
    "gmfi",
)

REQUIRED_CART_COLS: tuple[str, ...] = (
    "donor_id",
    "cell_line",
    "condition",
    "is_ko_neg_control",
    "effector_type",
    "et_ratio",
    "time_h",
    "target_antigen",
    "pre_coculture_surface_mesf",
    "direct_drug_lysis_pct",
    "measured_lysis_pct",
)


def validate_surface_flow_table(df: pd.DataFrame) -> dict[str, Any]:
    """Validate calibrated surface-antigen flow-cytometry submissions strictly fail-closed."""
    missing_cols = [c for c in REQUIRED_SURFACE_COLS if c not in df.columns]
    if missing_cols:
        return {"valid": False, "errors": [f"Missing required columns: {missing_cols}"], "n_rows": len(df), "qc_rows": pd.DataFrame()}
    if df.empty:
        return {"valid": False, "errors": ["Empty surface flow table."], "n_rows": 0, "qc_rows": pd.DataFrame()}

    out = df.copy()
    flags_list: list[str] = []
    valid_list: list[bool] = []
    for r in out.itertuples():
        fl: list[str] = []
        ok = True
        if pd.isna(r.pct_positive) or pd.isna(r.gmfi):
            fl.append("MISSING_SURFACE_VALUE_NOT_ZERO")
            ok = False
        cal = str(r.calibration_standard or "").strip().upper()
        if cal in ("", "NONE", "NAN", "UNCALIBRATED"):
            fl.append("UNCALIBRATED_NO_MESF_STANDARD")
            ok = False
        if not bool(r.fmo_control_pass):
            fl.append("FMO_CONTROL_FAILED")
            ok = False
        if not bool(r.compensation_pass):
            fl.append("COMPENSATION_FAILED")
            ok = False
        viab = r.live_singlet_viability_pct
        if pd.isna(viab) or float(viab) < 70.0:
            fl.append("VIABILITY_BELOW_70_OR_MISSING")
            ok = False
        if not str(r.antibody_clone or "").strip() or not str(r.instrument or "").strip():
            fl.append("MISSING_CLONE_OR_INSTRUMENT")
            ok = False
        if pd.notna(r.pct_positive) and not (0.0 <= float(r.pct_positive) <= 100.0):
            fl.append("PCT_POSITIVE_OUT_OF_RANGE")
            ok = False
        flags_list.append(";".join(fl) if fl else "QC_PASS")
        valid_list.append(ok)

    out["qc_status"] = ["PASS" if v else "REJECTED_OR_INVALID" for v in valid_list]
    out["qc_flags"] = flags_list
    out["counts_as_surface_restoration_evidence"] = False  # requires comparator test vs VEH!
    return {
        "valid": all(valid_list),
        "errors": [] if all(valid_list) else ["One or more surface-flow rows failed calibration/viability/control QC."],
        "n_rows": len(out),
        "n_passed": sum(valid_list),
        "n_rejected": len(valid_list) - sum(valid_list),
        "qc_rows": out,
    }


def analyze_cart_functional_table(df: pd.DataFrame) -> dict[str, Any]:
    """Evaluate CAR-T functional cytotoxicity separating direct drug toxicity, UTD & KO-NEG controls."""
    missing_cols = [c for c in REQUIRED_CART_COLS if c not in df.columns]
    if missing_cols:
        return {"valid": False, "errors": [f"Missing required CAR-T columns: {missing_cols}"], "summary": {}}
    if df.empty:
        return {"valid": False, "errors": ["Empty CAR-T cytotoxicity table."], "summary": {}}

    d = df.copy()
    d["net_immune_lysis_pct"] = d["measured_lysis_pct"].astype(float) - d["direct_drug_lysis_pct"].astype(float)
    n_donors = int(d["donor_id"].nunique())
    has_utd = bool((d["effector_type"].astype(str).str.upper() == "UTD").any())
    has_ko = bool((d["is_ko_neg_control"] == True).any())  # noqa: E712
    # Antigen-density vs net CAR-T killing correlation (only on CAR-T WT rows with finite MESF)
    wt_car = d[
        (d["effector_type"].astype(str).str.upper() == "CART")
        & (d["is_ko_neg_control"] == False)  # noqa: E712
        & d["pre_coculture_surface_mesf"].notna()
        & d["net_immune_lysis_pct"].notna()
    ]
    rho = np.nan
    rho_p = np.nan
    if len(wt_car) >= 4 and wt_car["pre_coculture_surface_mesf"].nunique() >= 3:
        sr = stats.spearmanr(wt_car["pre_coculture_surface_mesf"], wt_car["net_immune_lysis_pct"])
        rho = round(float(sr.statistic), 4)
        rho_p = round(float(sr.pvalue), 5)

    # Donor-specific summary comparing pretreated vs VEH net lysis for CAR-T vs UTD
    donor_rows: list[dict[str, Any]] = []
    for donor, gdf in d[d["is_ko_neg_control"] == False].groupby("donor_id"):  # noqa: E712
        car_t = gdf[(gdf["effector_type"].str.upper() == "CART") & (gdf["condition"].str.upper() != "VEHICLE")]["net_immune_lysis_pct"].mean()
        car_v = gdf[(gdf["effector_type"].str.upper() == "CART") & (gdf["condition"].str.upper() == "VEHICLE")]["net_immune_lysis_pct"].mean()
        utd_t = gdf[(gdf["effector_type"].str.upper() == "UTD") & (gdf["condition"].str.upper() != "VEHICLE")]["net_immune_lysis_pct"].mean()
        utd_v = gdf[(gdf["effector_type"].str.upper() == "UTD") & (gdf["condition"].str.upper() == "VEHICLE")]["net_immune_lysis_pct"].mean()
        did = (car_t - car_v) - (utd_t - utd_v) if all(pd.notna([car_t, car_v, utd_t, utd_v])) else np.nan
        donor_rows.append({
            "donor_id": str(donor),
            "cart_delta_net_lysis_pp": round(float(car_t - car_v), 3) if pd.notna(car_t) and pd.notna(car_v) else np.nan,
            "utd_delta_net_lysis_pp": round(float(utd_t - utd_v), 3) if pd.notna(utd_t) and pd.notna(utd_v) else np.nan,
            "did_cart_minus_utd_pp": round(float(did), 3) if pd.notna(did) else np.nan,
        })

    ko_rows = d[(d["effector_type"].str.upper() == "CART") & (d["is_ko_neg_control"] == True)]  # noqa: E712
    ko_mean_net = float(ko_rows["net_immune_lysis_pct"].mean()) if not ko_rows.empty else np.nan
    controls_ok = (n_donors >= 2) and has_utd and has_ko
    return {
        "valid": True,
        "errors": [],
        "summary": {
            "n_donors": n_donors,
            "has_utd_control": has_utd,
            "has_ko_neg_control": has_ko,
            "controls_complete_for_l5": controls_ok,
            "mesf_vs_net_lysis_spearman_rho": rho if np.isfinite(rho) else None,
            "mesf_vs_net_lysis_p": rho_p if np.isfinite(rho_p) else None,
            "ko_neg_mean_net_lysis_pp": round(ko_mean_net, 3) if np.isfinite(ko_mean_net) else None,
            "status": "CONTROLS_COMPLETE_EVALUABLE" if controls_ok else "INSUFFICIENT_CONTROLS_OR_DONORS",
        },
        "donor_summary": pd.DataFrame(donor_rows),
        "annotated_rows": d,
    }


def evaluate_dose_time_washout(
    doses_nm: list[float],
    antigen_responses: list[float],
    viability_pct: list[float],
    *,
    washout_retention_pct: float | None = None,
    normal_cell_ic50_nm: float | None = None,
    n_bootstrap: int = 200,
    seed: int = 48,
) -> dict[str, Any]:
    """Fit antigen EC50 + viability IC50 with bootstrap CIs & therapeutic-window check."""
    if not (len(doses_nm) == len(antigen_responses) == len(viability_pct)):
        return {"valid": False, "error": "Input arrays must have equal length."}
    if len(set(doses_nm)) < 4:
        return {
            "valid": False,
            "error": f"Insufficient distinct doses ({len(set(doses_nm))} < 4); refusing to extrapolate EC50/IC50.",
            "max_observed_response": round(float(np.max(antigen_responses)), 4) if antigen_responses else None,
        }

    ag_fit = fit_hill_dose_response(doses_nm, antigen_responses)
    viab_fit = fit_hill_dose_response(doses_nm, viability_pct)
    viab_adj = [round(float(a) * max(0.0, float(v) / 100.0), 4) for a, v in zip(antigen_responses, viability_pct)]

    # Bootstrap CI on EC50 if converged (requires noisy/multi-point curve; safe fallback if degenerate)
    ec50_ci = None
    if ag_fit.get("fit_converged") and len(doses_nm) >= 5:
        rng = np.random.default_rng(seed)
        arr_x = np.asarray(doses_nm, dtype=float)
        arr_y = np.asarray(antigen_responses, dtype=float)
        boots: list[float] = []
        for _ in range(n_bootstrap):
            idx = rng.integers(0, len(arr_x), size=len(arr_x))
            if len(np.unique(arr_x[idx])) < 4:
                continue
            bf = fit_hill_dose_response(arr_x[idx].tolist(), arr_y[idx].tolist())
            if bf.get("fit_converged") and bf["ec50"] is not None:
                boots.append(float(bf["ec50"]))
        if len(boots) >= 20:
            ec50_ci = [round(float(np.percentile(boots, 2.5)), 4), round(float(np.percentile(boots, 97.5)), 4)]

    tw_index = None
    if ag_fit.get("ec50") and viab_fit.get("ec50") and ag_fit["ec50"] > 0:
        # In-vitro selectivity ratio (viability IC50 / antigen EC50) -- NOT a clinical safe dose!
        tw_index = round(float(viab_fit["ec50"] / ag_fit["ec50"]), 3)
    norm_tw = None
    if normal_cell_ic50_nm is not None and ag_fit.get("ec50") and ag_fit["ec50"] > 0:
        norm_tw = round(float(normal_cell_ic50_nm / ag_fit["ec50"]), 3)

    return {
        "valid": True,
        "antigen_fit": ag_fit,
        "viability_fit": viab_fit,
        "ec50_bootstrap_95ci": ec50_ci,
        "max_observed_response": round(float(np.max(antigen_responses)), 4),
        "viability_adjusted_responses": viab_adj,
        "in_vitro_viab_ic50_over_ag_ec50": tw_index,
        "normal_cell_ic50_over_ag_ec50": norm_tw,
        "washout_retention_pct": washout_retention_pct,
        "clinical_dose_claim": False,
        "note": "In-vitro estimates ONLY; never infer a safe clinical dose from cell-line curves.",
    }


def validate_combination_matrix_submission(
    dose_a_vals: list[float],
    dose_b_vals: list[float],
    effect_matrix: np.ndarray,
    *,
    is_real_paired_matrix: bool = True,
) -> dict[str, Any]:
    """Validate and compute Bliss/HSA/ZIP metrics strictly for genuine paired nA x nB dose matrices."""
    if not is_real_paired_matrix:
        return {"valid": False, "error": "Refusing synergy calculation: independent single-drug data cannot yield synergy."}
    if 0.0 not in [float(x) for x in dose_a_vals] or 0.0 not in [float(x) for x in dose_b_vals]:
        return {"valid": False, "error": "Combination matrix must include 0.0 single-agent control margins for both drugs."}
    try:
        z = compute_zip_delta_matrix(dose_a_vals, dose_b_vals, effect_matrix)
        mat = np.asarray(effect_matrix, dtype=float)
        # Corner check at max doses
        bl = compute_bliss_excess(float(mat[-1, 0]), float(mat[0, -1]), float(mat[-1, -1]))
        hsa = compute_hsa_excess(float(mat[-1, 0]), float(mat[0, -1]), float(mat[-1, -1]))
    except ValueError as exc:
        return {"valid": False, "error": str(exc)}
    return {"valid": True, "zip": z, "max_dose_bliss": bl, "max_dose_hsa": hsa, "clinical_synergy_claimed": False}


def compute_pilot_sample_size_guidance(
    *,
    observed_delta_log2: float,
    observed_sd_diff: float,
    alpha: float = 0.05,
    power: float = 0.80,
) -> dict[str, Any]:
    """Normal-approximation paired sample-size planning anchored to observed RNA SD (pilot flow still required)."""
    if observed_sd_diff <= 0 or observed_delta_log2 == 0:
        return {"valid": False, "error": "Need non-zero effect size and positive SD."}
    d = abs(float(observed_delta_log2)) / float(observed_sd_diff)
    z_a = float(stats.norm.ppf(1.0 - alpha / 2.0))
    z_b = float(stats.norm.ppf(power))
    n_approx = int(np.ceil(((z_a + z_b) / d) ** 2)) + 1  # +1 finite-sample t adjustment
    return {
        "valid": True,
        "cohens_dz": round(d, 3),
        "estimated_paired_n_per_line": max(3, n_approx),
        "alpha": alpha,
        "power": power,
        "caveat": "Anchored to observed mRNA variance only; pilot surface-flow cytometry data are required for definitive power calculations.",
    }
