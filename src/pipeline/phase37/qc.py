"""Independent Phase 37 QC engines for RNA, surface protein, cell health, and CAR-T assays.

QC failures are never silently dropped: every excluded record is written to ``excluded_audit``.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

import numpy as np
import pandas as pd

from .ingestion import IngestedPackage
from .schemas import FLOW_MIN_LIVE_SINGLETS, QPCR_TECH_SD_MAX, VIABILITY_MIN_PCT


@dataclass
class QCBundle:
    """Outputs of independent Tier A–D quality control with complete exclusion audit."""

    rna_clean: pd.DataFrame
    rna_deltas: pd.DataFrame
    surface_clean: pd.DataFrame
    cell_health_clean: pd.DataFrame
    cart_clean: pd.DataFrame
    excluded_audit: pd.DataFrame
    qc_summary: dict[str, Any] = field(default_factory=dict)
    warnings: list[str] = field(default_factory=list)


def _audit_row(
    tier: str,
    sample_id: object,
    cell_line: object,
    bio_rep_id: object,
    condition: object,
    target: object,
    reason: str,
    detail: str,
) -> dict[str, Any]:
    return {
        "tier": tier,
        "sample_id": str(sample_id),
        "cell_line": str(cell_line),
        "bio_rep_id": str(bio_rep_id),
        "condition": str(condition),
        "target": str(target),
        "exclusion_reason": reason,
        "detail": detail,
    }


def _flask_key(row: pd.Series) -> tuple[str, str, str, float, float]:
    return (
        str(row["cell_line_canon"]),
        str(row["bio_rep_id"]).strip(),
        str(row["condition_role"]),
        float(row["dose_nM"]) if pd.notna(row["dose_nM"]) else -1.0,
        float(row["time_h"]) if pd.notna(row["time_h"]) else -1.0,
    )


def run_cell_health_qc(
    ch_df: pd.DataFrame,
    audit_rows: list[dict[str, Any]],
    warnings: list[str],
) -> tuple[pd.DataFrame, set[tuple[str, str, str, float, float]], dict[str, Any]]:
    """Enforce Phase 36 70% viability threshold and record excluded flasks."""
    kept: list[int] = []
    failed_flask_keys: set[tuple[str, str, str, float, float]] = set()
    n_viab_fail = 0
    n_missing = 0

    for idx, row in ch_df.iterrows():
        annv = row["annv_neg_7aad_neg_pct"]
        ctg = row["ctg_pct_vehicle"]
        flag = row["viability_gate_ge_70_pass"]
        reasons: list[str] = []

        if pd.isna(annv) and pd.isna(ctg):
            n_missing += 1
            reasons.append("CELL_HEALTH_MISSING_VIABILITY")
        else:
            if pd.notna(annv) and float(annv) < VIABILITY_MIN_PCT:
                reasons.append(f"VIABILITY_ANNV_LT_{int(VIABILITY_MIN_PCT)}_PCT")
            if pd.notna(ctg) and float(ctg) < VIABILITY_MIN_PCT:
                reasons.append(f"VIABILITY_CTG_LT_{int(VIABILITY_MIN_PCT)}_PCT")
        if pd.notna(flag) and not bool(flag):
            reasons.append("VIABILITY_GATE_FLAG_FALSE")

        if pd.notna(annv) and pd.notna(row["early_apop_pct"]) and pd.notna(row["late_apop_pct"]):
            total_quad = float(annv) + float(row["early_apop_pct"]) + float(row["late_apop_pct"])
            if total_quad > 105.0 or total_quad < 90.0:
                warnings.append(
                    f"cell_health sample {row['sample_id']}: Annexin/7-AAD quadrants sum to {total_quad:.1f}%."
                )

        if reasons:
            n_viab_fail += 1
            failed_flask_keys.add(_flask_key(row))
            audit_rows.append(_audit_row(
                "TIER_C_CELL_HEALTH",
                row["sample_id"],
                row["cell_line_canon"],
                row["bio_rep_id"],
                row["condition"],
                "PANEL_VIABILITY",
                ";".join(reasons),
                f"annv_live={annv}, ctg_pct_veh={ctg}, gate_flag={flag}",
            ))
        else:
            kept.append(idx)

    clean = ch_df.loc[kept].copy().reset_index(drop=True)
    summary = {
        "rows_total": int(len(ch_df)),
        "rows_passed": int(len(clean)),
        "rows_excluded": int(n_viab_fail),
        "rows_missing_viability": int(n_missing),
        "viability_threshold_pct": VIABILITY_MIN_PCT,
    }
    return clean, failed_flask_keys, summary


def run_rna_qc(
    rna_df: pd.DataFrame,
    failed_flask_keys: set[tuple[str, str, str, float, float]],
    audit_rows: list[dict[str, Any]],
    warnings: list[str],
) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    """Validate RT-qPCR Cq consistency, reference genes, dCq, and paired ddCq (never impute 0)."""
    kept: list[dict[str, Any]] = []
    n_undet = 0
    n_tech_sd = 0
    n_ref_fail = 0
    n_viab_prop = 0
    has_ref_list_col = "reference_genes" in rna_df.columns
    if not has_ref_list_col:
        warnings.append(
            "rna_rtqpcr_results.csv lacks optional 'reference_genes' list column; "
            "cannot independently verify >= 2 distinct stable reference genes."
        )

    for _, row in rna_df.iterrows():
        gene = str(row["gene_symbol_canon"])
        reasons: list[str] = []
        details: list[str] = []

        tech_vals = [
            float(row[c])
            for c in ("tech_rep_cq_1", "tech_rep_cq_2", "tech_rep_cq_3")
            if pd.notna(row[c])
        ]
        undet_flag = bool(row["undetermined_flag"]) if pd.notna(row["undetermined_flag"]) else False
        if undet_flag or (not tech_vals and pd.isna(row["mean_cq"])):
            n_undet += 1
            reasons.append("RNA_UNDETERMINED_OR_MISSING_CQ")
            details.append("undetermined/NaN preserved (never imputed as 0)")
            recomputed_mean = float("nan")
            recomputed_sd = float("nan")
        else:
            recomputed_mean = float(np.mean(tech_vals)) if tech_vals else float(row["mean_cq"])
            recomputed_sd = float(np.std(tech_vals, ddof=1)) if len(tech_vals) >= 2 else (
                float(row["sd_cq"]) if pd.notna(row["sd_cq"]) else float("nan")
            )
            if pd.notna(recomputed_sd) and recomputed_sd > QPCR_TECH_SD_MAX:
                n_tech_sd += 1
                reasons.append(f"RNA_TECH_REP_SD_GT_{QPCR_TECH_SD_MAX}")
                details.append(f"recomputed_sd_cq={recomputed_sd:.3f}")
            if pd.notna(row["mean_cq"]) and pd.notna(recomputed_mean) and abs(float(row["mean_cq"]) - recomputed_mean) > 0.05:
                warnings.append(
                    f"rna sample {row['sample_id']} gene {gene}: supplied mean_cq={row['mean_cq']:.3f} "
                    f"differs from tech-rep mean={recomputed_mean:.3f}."
                )

        ref_cq = row["ref_geomean_cq"]
        if pd.isna(ref_cq) or float(ref_cq) <= 0.0 or float(ref_cq) >= 45.0:
            n_ref_fail += 1
            reasons.append("RNA_INVALID_REF_GEOMEAN_CQ")
            details.append(f"ref_geomean_cq={ref_cq}")
        elif has_ref_list_col:
            raw_refs = str(row["reference_genes"] if pd.notna(row["reference_genes"]) else "")
            ref_list = [r.strip().upper() for r in raw_refs.replace(",", ";").split(";") if r.strip()]
            if len(set(ref_list)) < 2:
                n_ref_fail += 1
                reasons.append("RNA_INSUFFICIENT_REFERENCE_GENES_LT_2")
                details.append(f"reference_genes='{raw_refs}'")

        if _flask_key(row) in failed_flask_keys:
            n_viab_prop += 1
            reasons.append("TOXICITY_CONFOUNDED_LT_70_VIAB")
            details.append("excluded because matched cell-health flask failed 70% viability gate")

        if reasons:
            audit_rows.append(_audit_row(
                "TIER_A_RNA",
                row["sample_id"],
                row["cell_line_canon"],
                row["bio_rep_id"],
                row["condition"],
                gene,
                ";".join(reasons),
                "; ".join(details),
            ))
            continue

        recomputed_dcq = recomputed_mean - float(ref_cq)
        if pd.notna(row["delta_cq"]) and abs(float(row["delta_cq"]) - recomputed_dcq) > 0.05:
            warnings.append(
                f"rna sample {row['sample_id']} gene {gene}: supplied delta_cq={row['delta_cq']:.3f} "
                f"differs from recomputed={recomputed_dcq:.3f} (using recomputed)."
            )

        rec = row.to_dict()
        rec["recomputed_mean_cq"] = recomputed_mean
        rec["recomputed_sd_cq"] = recomputed_sd
        rec["recomputed_delta_cq"] = recomputed_dcq
        rec["n_tech_reps_used"] = len(tech_vals)
        kept.append(rec)

    clean = pd.DataFrame(kept)
    if not clean.empty:
        # Collapse strictly to 1 row per biological replicate x condition x dose x time x gene
        group_cols = [
            "cell_line_canon",
            "bio_rep_id",
            "pairing_id",
            "condition_role",
            "dose_nM",
            "time_h",
            "gene_symbol_canon",
        ]
        clean = (
            clean.groupby(group_cols, as_index=False, dropna=False)
            .agg(
                sample_id=("sample_id", "first"),
                recomputed_mean_cq=("recomputed_mean_cq", "mean"),
                recomputed_sd_cq=("recomputed_sd_cq", "mean"),
                ref_geomean_cq=("ref_geomean_cq", "mean"),
                delta_cq=("recomputed_delta_cq", "mean"),
                n_tech_rows_collapsed=("n_tech_reps_used", "sum"),
            )
        )

    # Compute paired ddCq and log2FC (-ddCq) ONLY where genuine pairing_id matches VEHICLE
    delta_rows: list[dict[str, Any]] = []
    if not clean.empty:
        veh = clean[clean["condition_role"] == "VEHICLE"]
        veh_map = {
            (str(r["cell_line_canon"]), str(r["pairing_id"]).strip(), str(r["gene_symbol_canon"])): float(r["delta_cq"])
            for _, r in veh.iterrows()
        }
        trt = clean[clean["condition_role"] == "PANOBINOSTAT"]
        for _, r in trt.iterrows():
            pk = (str(r["cell_line_canon"]), str(r["pairing_id"]).strip(), str(r["gene_symbol_canon"]))
            if pk in veh_map:
                ddcq = float(r["delta_cq"]) - veh_map[pk]
                delta_rows.append({
                    "cell_line": r["cell_line_canon"],
                    "bio_rep_id": r["bio_rep_id"],
                    "pairing_id": r["pairing_id"],
                    "dose_nM": r["dose_nM"],
                    "time_h": r["time_h"],
                    "gene_symbol": r["gene_symbol_canon"],
                    "delta_cq_treated": float(r["delta_cq"]),
                    "delta_cq_vehicle": veh_map[pk],
                    "delta_delta_cq": ddcq,
                    "log2fc_rna": -ddcq,
                    "fold_change_rna": float(2.0 ** (-ddcq)),
                })

    deltas_df = pd.DataFrame(delta_rows)
    summary = {
        "rows_total": int(len(rna_df)),
        "bio_rep_rows_passed": int(len(clean)),
        "paired_delta_rows": int(len(deltas_df)),
        "excluded_undetermined_cq": int(n_undet),
        "excluded_tech_sd_gt_0_3": int(n_tech_sd),
        "excluded_ref_gene_invalid": int(n_ref_fail),
        "excluded_viability_lt_70": int(n_viab_prop),
        "reference_gene_list_reported": bool(has_ref_list_col),
    }
    return clean, deltas_df, summary


def run_surface_flow_qc(
    flow_df: pd.DataFrame,
    failed_flask_keys: set[tuple[str, str, str, float, float]],
    audit_rows: list[dict[str, Any]],
    warnings: list[str],
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Validate live-singlet surface flow, controls, and MESF calibration (missing != 0)."""
    kept: list[dict[str, Any]] = []
    n_events = 0
    n_ctrl_fail = 0
    n_viab_prop = 0
    n_uncalibrated = 0
    n_missing_ctrl_meta = 0

    meta_cols = (
        "viability_dye_gated",
        "singlet_gated",
        "fmo_control_present",
        "isotype_control_present",
        "ab_pos_control_pass",
        "ko_neg_control_pass",
        "compensation_applied",
    )
    absent_meta = [c for c in meta_cols if c not in flow_df.columns]
    if absent_meta:
        n_missing_ctrl_meta = len(absent_meta)
        warnings.append(
            f"surface_flow_results.csv omits optional control metadata column(s) {absent_meta}; "
            "recorded as NOT_REPORTED (never silently assumed passed)."
        )

    for _, row in flow_df.iterrows():
        ag = str(row["target_antigen_canon"])
        reasons: list[str] = []
        details: list[str] = []

        events = row["live_singlet_events"]
        if pd.isna(events) or int(events) < FLOW_MIN_LIVE_SINGLETS:
            n_events += 1
            reasons.append(f"FLOW_LIVE_EVENTS_LT_{FLOW_MIN_LIVE_SINGLETS}")
            details.append(f"live_singlet_events={events}")

        for mc in meta_cols:
            if mc in flow_df.columns and pd.notna(row[mc]) and not bool(row[mc]):
                n_ctrl_fail += 1
                reasons.append(f"FLOW_CONTROL_FAILED_{mc.upper()}")
                details.append(f"{mc}=False")

        if _flask_key(row) in failed_flask_keys:
            n_viab_prop += 1
            reasons.append("TOXICITY_CONFOUNDED_LT_70_VIAB")
            details.append("excluded because matched cell-health flask failed 70% viability gate")

        if pd.isna(row["pct_positive_fmo"]) and pd.isna(row["mesf_bgsub"]) and pd.isna(row["gmfi_raw"]):
            reasons.append("FLOW_ALL_READOUTS_MISSING")
            details.append("pct_positive_fmo, mesf_bgsub, gmfi_raw all NaN")

        if reasons:
            audit_rows.append(_audit_row(
                "TIER_B_SURFACE_FLOW",
                row["sample_id"],
                row["cell_line_canon"],
                row["bio_rep_id"],
                row["condition"],
                ag,
                ";".join(reasons),
                "; ".join(details),
            ))
            continue

        rec = row.to_dict()
        # Distinguish missing MESF calibration from a genuine measured zero
        if pd.isna(row["mesf_bgsub"]):
            n_uncalibrated += 1
            rec["mesf_calibration_status"] = "MISSING_CALIBRATION_NOT_ZERO"
            rec["fsc_norm_density_recomputed"] = float("nan")
        else:
            rec["mesf_calibration_status"] = "MESF_CALIBRATED"
            fsc = row["median_fsc_a"]
            if pd.notna(fsc) and float(fsc) > 0:
                rec["fsc_norm_density_recomputed"] = float(row["mesf_bgsub"]) / (float(fsc) ** 2)
            else:
                rec["fsc_norm_density_recomputed"] = float("nan")

        if pd.notna(rec["mesf_bgsub"]) and float(rec["mesf_bgsub"]) > 0:
            rec["log2_mesf_bgsub"] = float(np.log2(float(rec["mesf_bgsub"])))
        else:
            # 0 or negative background-subtracted MESF stays NaN in log2 space (never silently offset/fabricated)
            rec["log2_mesf_bgsub"] = float("nan")

        kept.append(rec)

    clean = pd.DataFrame(kept)
    summary = {
        "rows_total": int(len(flow_df)),
        "rows_passed": int(len(clean)),
        "excluded_low_events": int(n_events),
        "excluded_control_failed": int(n_ctrl_fail),
        "excluded_viability_lt_70": int(n_viab_prop),
        "rows_missing_mesf_calibration": int(n_uncalibrated),
        "optional_control_meta_columns_absent": n_missing_ctrl_meta,
    }
    return clean, summary


def run_cart_qc(
    cart_df: pd.DataFrame | None,
    audit_rows: list[dict[str, Any]],
    warnings: list[str],
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Validate optional Tier D CAR-T cytotoxicity data while separating KO-NEG & UTD controls."""
    if cart_df is None or cart_df.empty:
        return pd.DataFrame(), {
            "provided": False,
            "rows_total": 0,
            "rows_passed": 0,
            "unique_donors": 0,
            "has_utd_control": False,
            "has_ko_neg_control": False,
        }

    kept: list[dict[str, Any]] = []
    n_excl = 0
    for _, row in cart_df.iterrows():
        reasons: list[str] = []
        eff = str(row["effector_type_canon"])
        if eff not in {"CART", "UTD", "NONE"}:
            reasons.append(f"CART_UNKNOWN_EFFECTOR_{eff}")
        if eff in {"CART", "UTD"} and (pd.isna(row["donor_id"]) or str(row["donor_id"]).strip() == ""):
            reasons.append("CART_MISSING_DONOR_ID")
        if pd.isna(row["et_ratio_num"]) or float(row["et_ratio_num"]) < 0:
            reasons.append("CART_INVALID_ET_RATIO")
        if pd.isna(row["pct_specific_lysis"]):
            reasons.append("CART_MISSING_LYSIS")
        if "washout_supernatant_safe" in cart_df.columns and pd.notna(row["washout_supernatant_safe"]) and not bool(row["washout_supernatant_safe"]):
            reasons.append("CART_WASHOUT_RESIDUAL_DRUG_TOXICITY")

        if reasons:
            n_excl += 1
            audit_rows.append(_audit_row(
                "TIER_D_CART_FUNCTIONAL",
                row["sample_id"],
                row["cell_line_canon"],
                row["bio_rep_id"],
                row["effector_type"],
                row["target_antigen_canon"],
                ";".join(reasons),
                f"donor={row['donor_id']}, et={row['et_ratio']}, lysis={row['pct_specific_lysis']}",
            ))
            continue

        rec = row.to_dict()
        # Explicitly detect KO-NEG targets separately from WT B-ALL targets
        is_ko = False
        if "is_ko_neg_target" in cart_df.columns and pd.notna(row["is_ko_neg_target"]):
            is_ko = bool(row["is_ko_neg_target"])
        elif "KO-NEG" in str(row["cell_line"]).upper() or "KO_NEG" in str(row["sample_id"]).upper() or "KO-NEG" in str(row["qc_notes"]).upper():
            is_ko = True
        rec["is_ko_neg_target_resolved"] = is_ko
        kept.append(rec)

    clean = pd.DataFrame(kept)
    donors = sorted({str(d).strip() for d in clean.loc[clean["effector_type_canon"].isin({"CART", "UTD"}), "donor_id"].dropna()}) if not clean.empty else []
    has_utd = bool((clean["effector_type_canon"] == "UTD").any()) if not clean.empty else False
    has_ko = bool(clean["is_ko_neg_target_resolved"].any()) if not clean.empty else False
    if not has_utd:
        warnings.append("cart_cytotoxicity_results.csv has no UTD control rows; antigen-specific lysis cannot be isolated.")
    if not has_ko:
        warnings.append("cart_cytotoxicity_results.csv has no KO-NEG specificity control rows.")

    summary = {
        "provided": True,
        "rows_total": int(len(cart_df)),
        "rows_passed": int(len(clean)),
        "rows_excluded": int(n_excl),
        "unique_donors": len(donors),
        "donor_ids": donors,
        "has_utd_control": has_utd,
        "has_ko_neg_control": has_ko,
        "et_ratios_present": sorted({str(x) for x in clean["et_ratio"].dropna()}) if not clean.empty else [],
    }
    return clean, summary


def run_full_qc(pkg: IngestedPackage) -> QCBundle:
    """Run independent Tier C -> A -> B -> D QC checks with complete exclusion auditing."""
    audit_rows: list[dict[str, Any]] = []
    warnings: list[str] = list(pkg.warnings)

    ch_clean, failed_flasks, ch_sum = run_cell_health_qc(pkg.tables["cell_health_results"], audit_rows, warnings)
    rna_clean, rna_deltas, rna_sum = run_rna_qc(pkg.tables["rna_rtqpcr_results"], failed_flasks, audit_rows, warnings)
    surf_clean, surf_sum = run_surface_flow_qc(pkg.tables["surface_flow_results"], failed_flasks, audit_rows, warnings)
    cart_clean, cart_sum = run_cart_qc(pkg.tables.get("cart_cytotoxicity_results"), audit_rows, warnings)

    audit_cols = [
        "tier",
        "sample_id",
        "cell_line",
        "bio_rep_id",
        "condition",
        "target",
        "exclusion_reason",
        "detail",
    ]
    excluded_df = pd.DataFrame(audit_rows, columns=audit_cols)

    return QCBundle(
        rna_clean=rna_clean,
        rna_deltas=rna_deltas,
        surface_clean=surf_clean,
        cell_health_clean=ch_clean,
        cart_clean=cart_clean,
        excluded_audit=excluded_df,
        qc_summary={
            "data_provenance_class": pkg.data_provenance_class,
            "total_excluded_records": int(len(excluded_df)),
            "failed_viability_flasks": int(len(failed_flasks)),
            "tier_a_rna": rna_sum,
            "tier_b_surface_flow": surf_sum,
            "tier_c_cell_health": ch_sum,
            "tier_d_cart": cart_sum,
        },
        warnings=warnings,
    )
