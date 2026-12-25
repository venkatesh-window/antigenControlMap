"""Four-tier endpoint evaluation and Phase 37 outcome classification logic.

Outcome taxonomy (strictly one of):
- SUCCESS
- PARTIAL_SUCCESS
- FAILURE
- INSUFFICIENT_DATA

RNA evidence alone can NEVER yield ``SUCCESS``.
"""

from __future__ import annotations

from typing import Any

import pandas as pd

from .schemas import (
    ALPHA_FDR,
    CART_MIN_DONORS,
    CD276_SURGE_FOLD_THRESHOLD,
    COLLATERAL_LOSS_PCT_THRESHOLD,
    KO_NEG_MAX_EXCESS_LYSIS_PP,
    MIN_BIO_REPS_FOR_TEST,
    POWERED_BIO_REPS_FOR_FAILURE,
    PRIMARY_HYPOTHESES,
    RNA_LOG2FC_MIN,
    SECONDARY_ANTIGENS,
    SURFACE_MESF_LOG2FC_MIN,
    SURFACE_PCT_POS_DELTA_MIN,
)
from .statistics import StatsBundle


def _eval_tier_a_rna(row: pd.Series | None, *, powered_min_n: int) -> tuple[str, str]:
    if row is None:
        return "NOT_PROVIDED", "No QC-passed RNA rows for this (cell_line, target)."
    n = int(row["n_genuine_pairs"]) if int(row["n_genuine_pairs"]) >= MIN_BIO_REPS_FOR_TEST else min(
        int(row["n_treated_bio_reps"]), int(row["n_vehicle_bio_reps"])
    )
    q = row.get("q_bh_fdr")
    l2fc = row.get("log2fc_rna")
    if n < MIN_BIO_REPS_FOR_TEST or pd.isna(q) or pd.isna(l2fc):
        return "INSUFFICIENT_DATA", f"n={n} (<{MIN_BIO_REPS_FOR_TEST}) or missing p/q/log2FC."
    if float(q) < ALPHA_FDR and float(l2fc) >= RNA_LOG2FC_MIN:
        return "PASS", f"log2FC={float(l2fc):+.3f}, q_BH={float(q):.4g} (n={n})."
    if n < powered_min_n:
        return "INSUFFICIENT_DATA", f"Underpowered null (n={n} < {powered_min_n}); log2FC={float(l2fc):+.3f}, q_BH={float(q):.4g}."
    return "FAIL", f"log2FC={float(l2fc):+.3f}, q_BH={float(q):.4g} (n={n}) failed >=+{RNA_LOG2FC_MIN} & q<{ALPHA_FDR}."


def _eval_tier_b_surface(row: pd.Series | None, *, powered_min_n: int) -> tuple[str, str]:
    if row is None:
        return "NOT_PROVIDED", "No QC-passed surface-flow rows for this (cell_line, target)."
    n = int(row["n_genuine_pairs"]) if int(row["n_genuine_pairs"]) >= MIN_BIO_REPS_FOR_TEST else min(
        int(row["n_treated_bio_reps"]), int(row["n_vehicle_bio_reps"])
    )
    q = row.get("q_bh_fdr")
    cal_status = str(row.get("mesf_calibration_status", "MISSING_CALIBRATION_NOT_ZERO"))
    mesf_l2 = row.get("mesf_log2fc")
    pct_delta = row.get("pct_pos_delta_pp")
    fsc_ok = row.get("fsc_density_concordant")

    if n < MIN_BIO_REPS_FOR_TEST or pd.isna(q):
        return "INSUFFICIENT_DATA", f"n={n} (<{MIN_BIO_REPS_FOR_TEST}) or missing q_BH; calibration={cal_status}."

    mesf_pass = (cal_status == "MESF_CALIBRATED") and pd.notna(mesf_l2) and float(mesf_l2) >= SURFACE_MESF_LOG2FC_MIN
    pct_pass = pd.notna(pct_delta) and float(pct_delta) >= SURFACE_PCT_POS_DELTA_MIN

    if float(q) < ALPHA_FDR and (mesf_pass or pct_pass):
        if fsc_ok is False:
            return "INSUFFICIENT_DATA", "Surface gain fails FSC-A cell-size normalization check (possible swelling artifact)."
        if cal_status != "MESF_CALIBRATED" and not pct_pass:
            return "INSUFFICIENT_DATA", "Missing MESF calibration (not zero) and % positive < +20 pp."
        return "PASS", (
            f"cal={cal_status}, mesf_log2FC={mesf_l2 if pd.notna(mesf_l2) else 'NA'}, "
            f"delta_pct_pos={pct_delta if pd.notna(pct_delta) else 'NA'} pp, q_BH={float(q):.4g} (n={n})."
        )

    if cal_status != "MESF_CALIBRATED":
        return "INSUFFICIENT_DATA", f"MESF calibration missing (NOT treated as zero); delta_pct_pos={pct_delta} pp, q_BH={float(q):.4g}."
    if n < powered_min_n:
        return "INSUFFICIENT_DATA", f"Underpowered null (n={n} < {powered_min_n}); mesf_log2FC={mesf_l2}, q_BH={float(q):.4g}."
    return "FAIL", f"mesf_log2FC={mesf_l2}, delta_pct_pos={pct_delta} pp, q_BH={float(q):.4g} (n={n}) failed primary surface gate."


def _eval_tier_c_health(ch_sum: pd.DataFrame, cell_line: str) -> tuple[str, str]:
    if ch_sum.empty:
        return "INSUFFICIENT_DATA", "No cell-health records available."
    trt = ch_sum[(ch_sum["cell_line"] == cell_line) & (ch_sum["condition_role"] == "PANOBINOSTAT")]
    if trt.empty:
        return "INSUFFICIENT_DATA", f"No Panobinostat cell-health summary for {cell_line}."
    r = trt.iloc[0]
    annv_min = r["annv_live_min_pct"]
    ctg_min = r["ctg_min_pct_veh"]
    if bool(r["all_reps_ge_70_pass"]):
        return "PASS", f"All treated reps >=70% viable (min AnnV-={annv_min:.1f}%, min CTG={ctg_min:.1f}%)."
    return "FAIL", f"Viability <70% threshold violated (min AnnV-={annv_min}, min CTG={ctg_min})."


def _eval_tier_d_cart(row: pd.Series | None) -> tuple[str, str]:
    if row is None:
        return "NOT_PROVIDED", "Optional CAR-T cytotoxicity file not supplied or no rows for this target."
    n_donors = int(row["n_donors"])
    has_utd = bool(row["has_utd_control"])
    has_ko = bool(row["has_ko_neg_control"])
    converged = bool(row["model_converged"])
    est = row["interaction_pano_x_cart_pp"]
    q = row.get("q_bh_fdr")
    donors_pos = int(row["donors_positive_did"])
    ko_excess = row["ko_neg_excess_lysis_pp"]
    wt_pano_excess = row["mean_wt_excess_lysis_pano_pp"]

    if not has_utd or not has_ko or n_donors < CART_MIN_DONORS or not converged or pd.isna(q) or pd.isna(est):
        return "INSUFFICIENT_DATA", (
            f"n_donors={n_donors} (req>={CART_MIN_DONORS}), has_UTD={has_utd}, has_KO_NEG={has_ko}, "
            f"converged={converged}, note={row.get('assumptions_note', '')}."
        )

    ko_abolished = False
    if pd.notna(ko_excess):
        ko_abolished = abs(float(ko_excess)) <= KO_NEG_MAX_EXCESS_LYSIS_PP or (
            pd.notna(wt_pano_excess) and float(wt_pano_excess) > 0 and float(ko_excess) <= 0.25 * float(wt_pano_excess)
        )

    if float(q) < ALPHA_FDR and float(est) > 0.0 and donors_pos >= CART_MIN_DONORS and ko_abolished:
        return "PASS", (
            f"interaction={float(est):+.2f} pp, q_BH={float(q):.4g}, donors_pos={donors_pos}/{n_donors}, "
            f"KO_NEG_excess={float(ko_excess):.2f} pp."
        )
    if float(q) < ALPHA_FDR and float(est) > 0.0 and not ko_abolished:
        return "INSUFFICIENT_DATA", f"Positive CAR-T interaction but KO-NEG excess lysis not abolished ({ko_excess} pp)."
    return "FAIL", (
        f"interaction={float(est):+.2f} pp, q_BH={float(q):.4g}, donors_pos={donors_pos}/{n_donors}, "
        f"KO_NEG_excess={ko_excess} pp."
    )


def _check_collateral_flags(surf_stats: pd.DataFrame, cell_line: str, primary_ag: str) -> list[str]:
    flags: list[str] = []
    if surf_stats.empty:
        return flags
    sub = surf_stats[surf_stats["cell_line"] == cell_line]
    for _, r in sub.iterrows():
        ag = str(r["target_antigen"])
        q = r.get("q_bh_fdr")
        fc = r.get("mesf_fold_change")
        if ag == primary_ag or pd.isna(q) or pd.isna(fc) or float(q) >= ALPHA_FDR:
            continue
        if ag == "CD276" and float(fc) >= CD276_SURGE_FOLD_THRESHOLD:
            flags.append(f"COLLATERAL_CD276_SURGE_{float(fc):.2f}X")
        elif ag in SECONDARY_ANTIGENS and ag != "CD276" and float(fc) <= (1.0 - COLLATERAL_LOSS_PCT_THRESHOLD / 100.0):
            flags.append(f"COLLATERAL_{ag}_SURFACE_LOSS_FC_{float(fc):.2f}")
    return flags


def classify_hypotheses_and_outcomes(
    stats_bundle: StatsBundle,
    *,
    data_provenance_class: str,
    powered_min_n: int = POWERED_BIO_REPS_FOR_FAILURE,
) -> pd.DataFrame:
    """Evaluate every primary hypothesis per cell line and assign Phase 37 + Phase 36 outcome labels."""
    cell_lines = sorted(
        set(stats_bundle.rna_stats["cell_line"].tolist() if not stats_bundle.rna_stats.empty else [])
        | set(stats_bundle.surface_stats["cell_line"].tolist() if not stats_bundle.surface_stats.empty else [])
        | set(stats_bundle.cell_health_summary["cell_line"].tolist() if not stats_bundle.cell_health_summary.empty else [])
    )
    if not cell_lines:
        return pd.DataFrame()

    rows: list[dict[str, Any]] = []
    for cl in cell_lines:
        tier_c_status, tier_c_detail = _eval_tier_c_health(stats_bundle.cell_health_summary, cl)
        for drug, ag in PRIMARY_HYPOTHESES:
            r_sub = stats_bundle.rna_stats[
                (stats_bundle.rna_stats["cell_line"] == cl) & (stats_bundle.rna_stats["target_gene"] == ag)
            ] if not stats_bundle.rna_stats.empty else pd.DataFrame()
            s_sub = stats_bundle.surface_stats[
                (stats_bundle.surface_stats["cell_line"] == cl) & (stats_bundle.surface_stats["target_antigen"] == ag)
            ] if not stats_bundle.surface_stats.empty else pd.DataFrame()
            c_sub = stats_bundle.cart_stats[
                (stats_bundle.cart_stats["cell_line"] == cl) & (stats_bundle.cart_stats["target_antigen"] == ag)
            ] if not stats_bundle.cart_stats.empty else pd.DataFrame()

            r_row = r_sub.iloc[0] if not r_sub.empty else None
            s_row = s_sub.iloc[0] if not s_sub.empty else None
            c_row = c_sub.iloc[0] if not c_sub.empty else None

            tier_a_status, tier_a_detail = _eval_tier_a_rna(r_row, powered_min_n=powered_min_n)
            tier_b_status, tier_b_detail = _eval_tier_b_surface(s_row, powered_min_n=powered_min_n)
            tier_d_status, tier_d_detail = _eval_tier_d_cart(c_row)
            collateral_flags = _check_collateral_flags(stats_bundle.surface_stats, cl, ag)

            # Strict Phase 37 4-label outcome classification (RNA alone NEVER yields SUCCESS!)
            if tier_c_status == "FAIL":
                outcome = "INSUFFICIENT_DATA"
                sub_label = "INCONCLUSIVE_TOXICITY_CONFOUNDED"
            elif tier_b_status == "PASS" and tier_c_status == "PASS" and tier_d_status == "PASS":
                if collateral_flags:
                    outcome = "PARTIAL_SUCCESS"
                    sub_label = "ANTIGEN_TRADEOFF_OR_ESCAPE_RISK"
                else:
                    outcome = "SUCCESS"
                    sub_label = "FUNCTIONALLY_VALIDATED_CART_SENSITIZATION_IN_VITRO"
            elif tier_b_status == "PASS" and tier_c_status == "PASS":
                outcome = "PARTIAL_SUCCESS"
                sub_label = (
                    "ANTIGEN_TRADEOFF_OR_ESCAPE_RISK"
                    if collateral_flags
                    else "SURFACE_GAIN_NO_FUNCTIONAL_PROOF"
                )
            elif tier_a_status == "PASS" and tier_c_status == "PASS":
                outcome = "PARTIAL_SUCCESS"
                sub_label = (
                    "RNA_ONLY_EFFECT_NOT_SURFACE_RESTORED"
                    if tier_b_status == "FAIL"
                    else "RNA_ONLY_SURFACE_INCOMPLETE"
                )
            elif tier_b_status == "FAIL" and tier_c_status == "PASS":
                outcome = "FAILURE"
                sub_label = "NULL_OR_NO_RESTORATION"
            else:
                outcome = "INSUFFICIENT_DATA"
                sub_label = "INSUFFICIENT_DATA_OR_INCOMPLETE_CONTROLS"

            rows.append({
                "data_provenance_class": data_provenance_class,
                "hypothesis_id": f"DIRECT::{drug.upper()}::{ag}",
                "drug": drug,
                "target_antigen": ag,
                "cell_line": cl,
                "tier_a_rna_status": tier_a_status,
                "tier_a_detail": tier_a_detail,
                "tier_b_surface_status": tier_b_status,
                "tier_b_detail": tier_b_detail,
                "tier_c_health_status": tier_c_status,
                "tier_c_detail": tier_c_detail,
                "tier_d_cart_status": tier_d_status,
                "tier_d_detail": tier_d_detail,
                "collateral_flags": ";".join(collateral_flags) if collateral_flags else "NONE",
                "final_outcome": outcome,
                "phase36_detailed_label": sub_label,
                "rna_alone_treated_as_success": False,
                "clinical_efficacy_claimed": False,
            })

    return pd.DataFrame(rows)
