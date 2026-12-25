"""Conservative fail-closed hypothesis scoring, watchlist separation, and Phase 27 delta audit."""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd

from src.pipeline.phase29.inventory import POST_TREATMENT_NOT_MEASURED

SCORE_CEILING = 0.70
WATCHLIST_ROLES = frozenset(
    {
        "ADVERSE_SIGNAL_RNA_DOWN",
        "MIXED_LINE_DISCORDANT_RNA",
        "CHECKPOINT_UP_CAUTION_RNA_ONLY",
    }
)


def assign_role_and_confidence(
    hyp: dict[str, Any],
    *,
    post_treatment_surface_protein_verified: bool = False,
    cellgemma_weight: float = 0.0,
) -> dict[str, Any]:
    """Classify directional role separately from confidence tier (fail-closed, HIGH blocked)."""
    if float(cellgemma_weight) != 0.0:
        raise ValueError(f"Phase 29 requires cellgemma_weight == 0.0; got {cellgemma_weight}.")
    if post_treatment_surface_protein_verified:
        raise ValueError("No post-treatment surface-protein restoration assay exists in Phase 29 local evidence.")

    ag = str(hyp["target_antigen"])
    n_up = int(hyp["n_b_all_rna_up_lines"])
    n_dn = int(hyp["n_b_all_rna_down_lines"])
    n_up_n3 = int(hyp["n_b_all_rna_up_n_ge3"])
    n_indep_ds = int(hyp.get("n_independent_rna_up_datasets", 0))
    same_ds_cd19_cd22_down = bool(hyp.get("same_dataset_cd19_or_cd22_down", False))
    is_dir_only = bool(hyp["is_direction_only_source"])
    resolved = bool(hyp["chembl_id_resolved"])
    coll_score = float(hyp["collateral_risk_score"])
    path_type = str(hyp["hypothesis_path_type"])
    per_line = str(hyp["per_line_rna_summary"])
    best_p = hyp.get("best_human_pchembl")
    has_pchembl = best_p is not None and str(best_p) != "" and not (isinstance(best_p, float) and np.isnan(best_p))
    n_bio = int(hyp["n_human_pchembl_records"])

    # 1. Determine directional role strictly independently of confidence
    if path_type == "INDIRECT_CHEMBL_TARGET_TO_ANTIGEN_HYPOTHESIS":
        role = "EXPLORATORY_MECHANISTIC_ONLY"
    elif ag == "CD276" and (n_up > 0 or "RNA_UP" in per_line or "TREND_UP_NS" in per_line):
        role = "CHECKPOINT_UP_CAUTION_RNA_ONLY"
    elif n_up > 0 and n_dn > 0:
        role = "MIXED_LINE_DISCORDANT_RNA"
    elif n_dn > 0 and n_up == 0:
        role = "ADVERSE_SIGNAL_RNA_DOWN"
    elif n_up > 0 and n_dn == 0:
        role = "RESTORATION_HYPOTHESIS_RNA_ONLY"
    elif is_dir_only and "RNA_DOWN" in per_line:
        role = "ADVERSE_SIGNAL_RNA_DOWN"
    elif is_dir_only and "TREND_UP_NS" in per_line:
        role = "EXPLORATORY_MECHANISTIC_ONLY"
    elif "LOW_COUNT_FILTERED" in per_line or "NOT_TESTED" in per_line or (n_up == 0 and n_dn == 0):
        role = "INSUFFICIENT_DATA"
    else:
        role = "INSUFFICIENT_DATA"

    # 2. Determine confidence tier (HIGH strictly unreachable without post-treatment surface protein!)
    # MODERATE requires: n>=3 qualifying evidence OR >=2 genuinely independent datasets (NOT two sublines
    # from one n=2 vs 2 dataset), AND no significant CD19/CD22 downregulation by the same drug in the same dataset.
    if (
        role == "RESTORATION_HYPOTHESIS_RNA_ONLY"
        and resolved
        and coll_score < 0.8
        and not is_dir_only
        and not same_ds_cd19_cd22_down
        and (n_up_n3 >= 1 or n_indep_ds >= 2)
    ):
        confidence = "MODERATE"
    elif role in {
        "RESTORATION_HYPOTHESIS_RNA_ONLY",
        "EXPLORATORY_MECHANISTIC_ONLY",
        "MIXED_LINE_DISCORDANT_RNA",
        "ADVERSE_SIGNAL_RNA_DOWN",
        "CHECKPOINT_UP_CAUTION_RNA_ONLY",
    } and (n_up > 0 or n_dn > 0 or is_dir_only or has_pchembl or n_bio > 0):
        confidence = "LOW"
    else:
        confidence = "INSUFFICIENT_EVIDENCE"

    if confidence == "HIGH":
        raise RuntimeError("Scientific safeguard violation: HIGH confidence is forbidden in Phase 29.")

    # 3. Conservative score capped at 0.70 (cellgemma_weight = 0.0 strictly!)
    rna_pts = 0.0
    if role == "RESTORATION_HYPOTHESIS_RNA_ONLY":
        rna_pts = 0.25 if n_up_n3 >= 1 else (0.14 if n_up >= 1 else 0.06)
    elif role == "EXPLORATORY_MECHANISTIC_ONLY" and is_dir_only:
        rna_pts = 0.05

    bio_pts = 0.0
    if resolved and has_pchembl:
        p_val = float(best_p)
        bio_pts = 0.12 if p_val >= 8.0 else (0.09 if p_val >= 6.5 else 0.05)
    elif resolved and str(hyp["mechanisms_of_action"]) not in ("NOT_LISTED_IN_CHEMBL", "NOT_LISTED_IN_STAGE_D_MECH", ""):
        bio_pts = 0.05

    safety_pen = 0.08 if "UBIQUITOUS" in str(hyp["antigen_safety_tier"]) else 0.0
    coll_pen = round(0.15 * coll_score, 4)
    same_ds_coll_pen = 0.08 if (same_ds_cd19_cd22_down and role == "RESTORATION_HYPOTHESIS_RNA_ONLY") else 0.0
    disp_pen = 0.06 if ("FLAG_SMALL_N_DISPERSION_SENSITIVE" in str(hyp["uncertainty_flags"])) else 0.0
    unres_pen = 0.12 if not resolved else 0.0
    cellgemma_pts = 0.0  # STRICTLY ZERO

    raw_score = rna_pts + bio_pts + cellgemma_pts - safety_pen - coll_pen - same_ds_coll_pen - disp_pen - unres_pen
    if role in WATCHLIST_ROLES or role == "INSUFFICIENT_DATA" or not resolved:
        score = 0.0
    else:
        score = round(float(min(SCORE_CEILING, max(0.0, raw_score))), 4)

    # Watchlist captures adverse signals, discordant lines, checkpoint induction, and unresolved compound IDs
    on_watchlist = (role in WATCHLIST_ROLES) or (not resolved) or (coll_score >= 0.8)

    return {
        "hypothesis_direction_role": role,
        "confidence_tier": confidence,
        "conservative_score_0_to_0_70": score,
        "score_ceiling_enforced": SCORE_CEILING,
        "rna_component": round(rna_pts, 4),
        "chembl_bioactivity_component": round(bio_pts, 4),
        "chembl_bioactivity_scope": "biochemical_potency_primary_drug_target_not_direct_antigen_binding",
        "cellgemma_component": 0.0,
        "cellgemma_weight": 0.0,
        "safety_penalty": round(safety_pen, 4),
        "collateral_penalty": round(coll_pen, 4),
        "same_dataset_cd19_cd22_down_penalty": round(same_ds_coll_pen, 4),
        "dispersion_small_n_penalty": round(disp_pen, 4),
        "unresolved_id_penalty": round(unres_pen, 4),
        "on_adverse_or_unresolved_watchlist": on_watchlist,
        "post_treatment_surface_protein_status": POST_TREATMENT_NOT_MEASURED,
        "car_t_efficacy_claimed": False,
        "clinical_efficacy_claimed": False,
    }


def score_and_partition_hypotheses(
    hyp_df: pd.DataFrame,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """Score all hypotheses and partition cleanly into prioritization queue vs watchlist."""
    prio: list[dict[str, Any]] = []
    watch: list[dict[str, Any]] = []
    for rec in hyp_df.to_dict(orient="records"):
        sc = assign_role_and_confidence(rec)
        merged = {**rec, **sc}
        if sc["on_adverse_or_unresolved_watchlist"]:
            watch.append(merged)
        else:
            prio.append(merged)

    tier_ord = {"MODERATE": 0, "LOW": 1, "INSUFFICIENT_EVIDENCE": 2}
    role_ord = {
        "RESTORATION_HYPOTHESIS_RNA_ONLY": 0,
        "EXPLORATORY_MECHANISTIC_ONLY": 1,
        "INSUFFICIENT_DATA": 2,
        "MIXED_LINE_DISCORDANT_RNA": 3,
        "CHECKPOINT_UP_CAUTION_RNA_ONLY": 4,
        "ADVERSE_SIGNAL_RNA_DOWN": 5,
    }
    prio.sort(
        key=lambda x: (
            tier_ord[x["confidence_tier"]],
            role_ord[x["hypothesis_direction_role"]],
            -float(x["conservative_score_0_to_0_70"]),
            str(x["hypothesis_id"]),
        )
    )
    for i, r in enumerate(prio, start=1):
        r["priority_rank"] = i

    watch.sort(
        key=lambda x: (
            0 if not bool(x["chembl_id_resolved"]) else 1,
            role_ord[x["hypothesis_direction_role"]],
            -float(x["collateral_risk_score"]),
            str(x["hypothesis_id"]),
        )
    )
    for i, r in enumerate(watch, start=1):
        r["watchlist_rank"] = i
    return prio, watch


def build_phase27_comparison_delta(
    *,
    p27_shortlist_df: pd.DataFrame,
    prio_rows: list[dict[str, Any]],
    watch_rows: list[dict[str, Any]],
) -> list[dict[str, Any]]:
    """Audit classification changes vs historical Phase 27 shortlist without altering Phase 27."""
    # Focus on all Phase 27 MODERATE rows + key flagged rows (cohort drugs)
    p29_all = {
        (str(r["compound_name_norm"]), str(r["target_antigen"])): r
        for r in (prio_rows + watch_rows)
        if r["hypothesis_path_type"] == "DIRECT_DRUG_TO_ANTIGEN_RNA"
    }
    rows: list[dict[str, Any]] = []
    cohort_sub = p27_shortlist_df[
        p27_shortlist_df["discovery_source"].astype(str).str.contains("public_ball_drug_rna_cohort", na=False)
    ]
    for r in cohort_sub.itertuples():
        cname_raw = str(r.candidate_name)
        cname_norm = cname_raw.upper().replace("5-AZACYTIDINE", "AZACITIDINE")
        ag = str(r.target_antigen)
        p29 = p29_all.get((cname_norm, ag))
        if p29 is None:
            continue
        p27_conf = str(r.confidence_category)
        p27_role = str(r.role_classification)
        p29_conf = str(p29["confidence_tier"])
        p29_role = str(p29["hypothesis_direction_role"])
        p29_dest = "ADVERSE_OR_UNRESOLVED_WATCHLIST" if bool(p29["on_adverse_or_unresolved_watchlist"]) else "PRIORITIZATION_QUEUE"
        changed = (p27_conf != p29_conf) or (p27_role != p29_role) or (p27_conf == "MODERATE" and p29_dest != "PRIORITIZATION_QUEUE")
        rows.append(
            {
                "candidate_name": cname_raw,
                "target_antigen": ag,
                "phase27_corrected_rank": int(r.corrected_rank),
                "phase27_role": p27_role,
                "phase27_confidence": p27_conf,
                "phase27_cellgemma_status": str(r.cellgemma_status),
                "phase29_role": p29_role,
                "phase29_confidence": p29_conf,
                "phase29_destination": p29_dest,
                "phase29_cellgemma_weight": 0.0,
                "classification_changed": changed,
                "reason_for_change": (
                    "Separated adverse/unresolved/discordant signals into watchlist; updated CellGemma status from NOT_EXECUTED to OOC_EXECUTED_WEIGHT_0; excluded n=2 dispersion-sensitive alone from MODERATE."
                    if changed
                    else "Consistent directional role and confidence ceiling preserved."
                ),
            }
        )
    return rows


def validate_phase29_scientific_invariants(
    *,
    rna_df: pd.DataFrame,
    protein_df: pd.DataFrame,
    cellgemma_df: pd.DataFrame,
    prio_df: pd.DataFrame,
    watch_df: pd.DataFrame,
) -> dict[str, Any]:
    """Fail-closed invariant verification enforcing all mandatory Phase 29 scientific rules."""
    errors: list[str] = []

    # 1. No GSE214319 double-counting in primary RNA rows
    p_gse = rna_df[(rna_df["dataset_id"] == "GSE214319") & (rna_df["is_primary_for_dataset"] == True)]  # noqa: E712
    if (p_gse["modality_platform"] != "rnaseq_gpl24676_ncbi_raw_counts_pydeseq2").any():
        errors.append("GSE214319 primary flag leaked onto non-PyDESeq2 VST modality.")

    # 2. CCLE total lysate must never be labeled surface protein
    ccle_rows = protein_df[protein_df["dataset_id"] == "CCLE_PROTEOMICS_2020"]
    if not (ccle_rows["protein_measurement_tier"] == "TOTAL_LYSATE_BASELINE_ONLY_NOT_SURFACE").all():
        errors.append("CCLE total lysate row mislabeled as surface protein.")

    # 3. Post-treatment surface protein must stay NOT_EXPERIMENTALLY_MEASURED
    for nm, df in [("rna", rna_df), ("protein", protein_df), ("prio", prio_df), ("watch", watch_df)]:
        if not df.empty and (df["post_treatment_surface_protein_status"] != POST_TREATMENT_NOT_MEASURED).any():
            errors.append(f"{nm}: post_treatment_surface_protein_status mutated away from NOT_EXPERIMENTALLY_MEASURED.")

    # 4. CellGemma weight strictly 0.0 and b_all_decoder_matched False everywhere
    for nm, df in [("cellgemma", cellgemma_df), ("prio", prio_df), ("watch", watch_df)]:
        if not df.empty:
            if (df["cellgemma_weight"].astype(float) != 0.0).any():
                errors.append(f"{nm}: non-zero cellgemma_weight detected.")
            if (df["b_all_decoder_matched"] != False).any():  # noqa: E712
                errors.append(f"{nm}: b_all_decoder_matched must be False.")

    # 5. Zero HIGH confidence, zero CAR-T/clinical efficacy claims
    for nm, df in [("prio", prio_df), ("watch", watch_df)]:
        if not df.empty:
            if (df["confidence_tier"] == "HIGH").any():
                errors.append(f"{nm}: forbidden HIGH confidence assigned.")
            if (df["car_t_efficacy_claimed"] != False).any() or (df["clinical_efficacy_claimed"] != False).any():  # noqa: E712
                errors.append(f"{nm}: forbidden efficacy claim detected.")

    # 6. No adverse / discordant / checkpoint / unresolved rows in prioritization queue
    if not prio_df.empty:
        bad_roles = prio_df["hypothesis_direction_role"].isin(WATCHLIST_ROLES)
        if bad_roles.any():
            errors.append("Watchlist role leaked into prioritization queue.")
        if (prio_df["chembl_id_resolved"] != True).any():  # noqa: E712
            errors.append("Unresolved ChEMBL compound leaked into prioritization queue.")
        # MODERATE fail-closed eligibility checks
        mod = prio_df[prio_df["confidence_tier"] == "MODERATE"]
        if not mod.empty:
            if "same_dataset_cd19_or_cd22_down" in mod.columns and (mod["same_dataset_cd19_or_cd22_down"] == True).any():  # noqa: E712
                errors.append("MODERATE row violates fail-closed rule: same drug significantly downregulates CD19/CD22 in same dataset.")
            if "n_independent_rna_up_datasets" in mod.columns and "n_b_all_rna_up_n_ge3" in mod.columns:
                bad_rep = (mod["n_b_all_rna_up_n_ge3"].astype(int) < 1) & (mod["n_independent_rna_up_datasets"].astype(int) < 2)
                if bad_rep.any():
                    errors.append("MODERATE row lacks qualifying n>=3 context or >=2 independent datasets.")

    if errors:
        raise ValueError("Phase 29 scientific invariant failure: " + " | ".join(errors))
    return {"all_invariants_passed": True, "errors": []}
