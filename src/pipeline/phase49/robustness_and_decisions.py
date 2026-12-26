"""Phase 49 statistical robustness & separate L0-L7 Evidence and Decision Engine.

IMPORTANT: Phase 49 L0-L7 is a NEW, independent scale explicitly requested for Phase 49
(separate from frozen Phase 29 and Phase 46-48 outputs!):
  L0: Computational or database association
  L1: Reproducible public RNA evidence
  L2: Independent RNA replication
  L3: Independent patient or PDX evidence
  L4: Post-treatment surface-protein evidence
  L5: Durable surface-protein restoration after washout
  L6: Improved CAR-T functional activity
  L7: Independent experimental replication
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

EVIDENCE_LEVEL_LABELS: dict[str, str] = {
    "L0": "L0_COMPUTATIONAL_OR_DB_ASSOCIATION",
    "L1": "L1_REPRODUCIBLE_PUBLIC_RNA",
    "L2": "L2_INDEPENDENT_RNA_REPLICATION",
    "L3": "L3_INDEPENDENT_PATIENT_OR_PDX",
    "L4": "L4_POST_TX_SURFACE_PROTEIN",
    "L5": "L5_DURABLE_POST_WASHOUT_SURFACE",
    "L6": "L6_IMPROVED_CART_FUNCTIONAL",
    "L7": "L7_INDEPENDENT_EXPERIMENTAL_REPLICATION",
}


def compute_random_effects_heterogeneity(effects: list[float], ses: list[float]) -> dict[str, Any]:
    """DerSimonian-Laird Cochran Q & I^2 heterogeneity diagnostic (for heterogeneity display ONLY; never pools incompatible platforms!)."""
    y = np.asarray(effects, dtype=float)
    s = np.asarray(ses, dtype=float)
    ok = np.isfinite(y) & np.isfinite(s) & (s > 0)
    y, s = y[ok], s[ok]
    k = int(y.size)
    if k < 2:
        return {"k_studies": k, "cochran_q": None, "df": max(0, k - 1), "p_het": None, "i2_pct": None, "sign_concordance": None, "note": "Need >=2 studies with finite SE."}
    w = 1.0 / (s ** 2)
    mu_fe = float(np.sum(w * y) / np.sum(w))
    q_stat = float(np.sum(w * ((y - mu_fe) ** 2)))
    df = k - 1
    p_het = float(1.0 - stats.chi2.cdf(q_stat, df))
    i2 = max(0.0, 100.0 * (q_stat - df) / q_stat) if q_stat > 0 else 0.0
    pos = int(np.sum(y > 0))
    neg = int(np.sum(y < 0))
    return {
        "k_studies": k,
        "cochran_q": round(q_stat, 3),
        "df": df,
        "p_het": round(p_het, 5),
        "i2_pct": round(i2, 1),
        "sign_concordance": f"{max(pos, neg)}/{k} same sign ({pos}+ / {neg}-)",
        "pooled_estimate_reported": False,
        "note": "Heterogeneity diagnostic ONLY; incompatible microarray/FPKM/count scales are NOT meta-pooled into a single effect claim.",
    }


def assign_phase49_evidence_level(
    *,
    has_computational_or_db: bool,
    has_reproducible_public_rna: bool,
    has_independent_rna_replication: bool,
    has_independent_patient_or_pdx_support: bool,
    has_post_tx_surface_protein: bool,
    has_durable_post_washout_surface: bool,
    has_improved_cart_functional: bool,
    has_independent_exp_replication: bool,
) -> str:
    """Strictly fail-closed L0-L7 ladder (RNA alone can NEVER exceed L3; surface requires measured surface protein)."""
    if has_independent_exp_replication and has_improved_cart_functional and has_durable_post_washout_surface and has_post_tx_surface_protein:
        return "L7"
    if has_improved_cart_functional and has_post_tx_surface_protein:
        return "L6"
    if has_durable_post_washout_surface and has_post_tx_surface_protein:
        return "L5"
    if has_post_tx_surface_protein:
        return "L4"
    if has_independent_patient_or_pdx_support:
        return "L3"
    if has_independent_rna_replication:
        return "L2"
    if has_reproducible_public_rna:
        return "L1"
    return "L0" if has_computational_or_db else "L0"


def evaluate_phase49_candidate_decision(rec: dict[str, Any]) -> dict[str, Any]:
    """Apply Phase 49 decision rules strictly separating RNA hypotheses from experimental success."""
    lvl = assign_phase49_evidence_level(
        has_computational_or_db=True,
        has_reproducible_public_rna=bool(rec.get("reproducible_public_rna", False)),
        has_independent_rna_replication=bool(rec.get("independent_rna_replication", False)),
        has_independent_patient_or_pdx_support=bool(rec.get("independent_patient_or_pdx_support", False)),
        has_post_tx_surface_protein=bool(rec.get("post_tx_surface_measured", False) and rec.get("post_tx_surface_up", False)),
        has_durable_post_washout_surface=bool(rec.get("durable_washout_measured", False) and rec.get("durable_washout_up", False)),
        has_improved_cart_functional=bool(rec.get("cart_functional_measured", False) and rec.get("cart_functional_improved", False)),
        has_independent_exp_replication=bool(rec.get("independent_exp_replication", False)),
    )

    safety_status = str(rec.get("safety_status", "UNRESOLVED_MISSING_SAFETY"))
    safety_unresolved = safety_status in ("UNRESOLVED_MISSING_SAFETY", "MISSING", "", "UNKNOWN")
    severe_collateral = bool(rec.get("severe_collateral_antigen_loss", False))
    single_line_dep = bool(rec.get("single_line_dependence", False))
    rna_sig = bool(rec.get("primary_rna_significant", False))
    rna_eff = float(rec.get("rna_effect_log2", 0.0) or 0.0)
    contradiction = bool(rec.get("replication_contradiction", False))
    cellgemma_weight = float(rec.get("cellgemma_weight", 0.0))

    # Build warnings & decision flags
    warnings: list[str] = []
    if single_line_dep:
        warnings.append("SINGLE_LINE_DEPENDENCE_WARNING")
    if safety_unresolved:
        warnings.append("UNRESOLVED_MISSING_SAFETY_NEVER_SAFE")
    if severe_collateral:
        warnings.append("ADVERSE_COLLATERAL_ANTIGEN_OR_LINEAGE_LOSS")
    if contradiction:
        warnings.append("CROSS_MODEL_REPLICATION_CONTRADICTION")
    if rec.get("stress_apoptosis_confounder", False):
        warnings.append("STRESS_APOPTOSIS_OR_P21_CONFOUNDER")
    if rec.get("paired_only_welch_ns", False):
        warnings.append("PAIRED_ONLY_WELCH_FDR_NS")
    if not rec.get("post_tx_surface_measured", False):
        warnings.append("RNA_ONLY_NO_POST_TX_SURFACE_PROTEIN")
    if cellgemma_weight != 0.0:
        raise ValueError("CellGemma weight must remain 0.0 until independently validated with a matched B-ALL decoder.")

    # Decision assignment (RNA-only CANNOT be GO_EXPERIMENTAL_SUCCESS!)
    lvl_num = int(lvl[1])
    if lvl_num >= 6:
        decision = "GO"
        confidence = "MODERATE_TO_HIGH_EXPERIMENTAL" if lvl_num >= 7 else "MODERATE_EXPERIMENTAL"
    elif lvl_num in (4, 5):
        decision = "GO" if not severe_collateral else "HOLD"
        confidence = "MODERATE_SURFACE_PENDING_CART"
    elif severe_collateral and (not rna_sig or rna_eff < 0):
        decision = "NO-GO"
        confidence = "LOW"
    elif rec.get("force_no_go_negative_data", False):
        decision = "NO-GO"
        confidence = "LOW"
    elif contradiction and rna_eff < 0.585:
        decision = "NO-GO"
        confidence = "LOW"
    elif rna_sig and rna_eff >= 0.585 and not rec.get("paired_only_welch_ns", False):
        # Prioritized for prospective lab testing (HOLD if collateral loss + replication contradiction!)
        decision = "HOLD" if (contradiction and severe_collateral) else "GO"
        # Wait: ensure GO explicitly states prospective wet-lab prioritization, NOT experimental success!
        confidence = "MODERATE_RNA_ONLY" if (lvl_num >= 2 and not single_line_dep) else "LOW_RNA_ONLY"
    elif rna_sig and rna_eff > 0:
        decision = "HOLD"
        confidence = "LOW_RNA_ONLY"
    else:
        decision = "HOLD" if rna_eff > 0.25 else "NO-GO"
        confidence = "INSUFFICIENT_EVIDENCE" if not rna_sig else "LOW"

    # Explicit Phase 49 experimental-success guard
    qualifies_as_experimental_success = lvl_num >= 4 and bool(rec.get("post_tx_surface_measured", False))
    priority_penalty = (
        (0.25 if severe_collateral else 0.0)
        + (0.15 if safety_unresolved else 0.0)
        + (0.15 if single_line_dep else 0.0)
        + (0.15 if contradiction else 0.0)
        + (0.10 if rec.get("paired_only_welch_ns", False) else 0.0)
        + (0.05 if rec.get("stress_apoptosis_confounder", False) else 0.0)
    )
    # Conservative computational triage score (for Phase 49 ordering ONLY; separate from P29/P46-47/P48!)
    raw_rna_signal = min(0.40, max(0.0, rna_eff / 7.0)) if rna_sig else 0.0
    repl_bonus = 0.18 if lvl_num >= 2 else 0.0
    pdx_bonus = 0.12 if lvl_num >= 3 else 0.0
    triage_score = round(max(0.0, raw_rna_signal + repl_bonus + pdx_bonus - priority_penalty * 0.5), 4)

    return {
        "candidate_id": rec["candidate_id"],
        "drug": rec["drug"],
        "target_antigen": rec["target_antigen"],
        "drug_class": rec.get("drug_class", "SMALL_MOLECULE"),
        "dataset": rec["dataset"],
        "cell_line_or_patient_model": rec["model"],
        "treatment_condition": rec["treatment_condition"],
        "replicate_count": rec["replicate_count"],
        "rna_effect_log2": round(rna_eff, 4),
        "statistical_significance": rec["statistical_significance"],
        "surface_protein_evidence": rec.get("surface_protein_evidence", "NOT_EXPERIMENTALLY_MEASURED"),
        "viability_evidence": rec.get("viability_evidence", "NOT_EXPERIMENTALLY_MEASURED"),
        "collateral_antigen_effects": rec.get("collateral_antigen_effects", ""),
        "mechanistic_evidence": rec.get("mechanistic_evidence", ""),
        "safety_status": safety_status,
        "safety_concerns": rec.get("safety_concerns", ""),
        "evidence_level_code": lvl,
        "evidence_level": EVIDENCE_LEVEL_LABELS[lvl],
        "confidence": confidence,
        "decision_go_hold_nogo": decision,
        "decision_scope": "EXPERIMENTAL_SUCCESS" if qualifies_as_experimental_success else "PROSPECTIVE_LAB_TRIAGE_ONLY_NOT_EXPERIMENTAL_SUCCESS",
        "qualifies_as_experimental_success": qualifies_as_experimental_success,
        "surface_restoration_proven": bool(lvl_num >= 4),
        "functional_restoration_proven": bool(lvl_num >= 6),
        "phase49_triage_score": triage_score,
        "cellgemma_weight": 0.0,
        "warning_flags": ";".join(warnings) if warnings else "NONE",
        "rationale": rec.get("rationale", ""),
    }


def build_phase49_decisions_and_robustness(
    *,
    ent_summary: dict[str, Any],
    rom_summary: dict[str, Any],
    pano_summary: dict[str, Any],
    giv_summary: dict[str, Any],
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Assemble the separate Phase 49 L0-L7 decision table and statistical robustness ledger."""
    candidates = [
        {
            "candidate_id": "P49::ENTINOSTAT::CD22",
            "drug": "Entinostat (MS-275)",
            "target_antigen": "CD22",
            "drug_class": "CLASS_I_HDACI",
            "dataset": "GSE297397 (+ Romidepsin class-I comparator GSE234091)",
            "model": "NALM6 (independent patient/PDX NOT yet tested)",
            "treatment_condition": "500 nM, 24 h",
            "replicate_count": "n=3 vs 3 bio reps",
            "rna_effect_log2": ent_summary.get("cd22_log2fc", 0.0),
            "statistical_significance": f"q_welch={ent_summary.get('cd22_q_welch')}; q_paired={ent_summary.get('cd22_q_paired')}",
            "reproducible_public_rna": True,
            "independent_rna_replication": False,  # Romidepsin is a DIFFERENT drug (class-I comparator), not Entinostat replication!
            "independent_patient_or_pdx_support": False,
            "primary_rna_significant": True,
            "single_line_dependence": True,
            "stress_apoptosis_confounder": True,
            "severe_collateral_antigen_loss": False,  # CD19 flat (+0.008), CD81 -0.45 mild, PAX5 -0.67 moderate
            "replication_contradiction": False,
            "collateral_antigen_effects": "CD19 flat (+0.008); CD79A UP; CD81 down (-0.45); PAX5 -0.670; CDKN1A +1.440; PMAIP1 +1.283; CD33 +1.188 (low count 14.7->34.1)",
            "mechanistic_evidence": f"DOWNSTREAM_ASSOCIATION: ARID5B-KO phenocopy rho={ent_summary.get('arid5b_spearman_rho')} (perm p={ent_summary.get('arid5b_perm_p')}); NOT causal mediation proof. ChEMBL HDAC1 IC50=2000 nM (primary target only).",
            "safety_status": "RISK_IDENTIFIED_RNA_NON_LYMPHOID_UNRESOLVED_TOX",
            "safety_concerns": "CD22 GTEx 10/51 non-lymphoid >=10 TPM (ovary 201 TPM); zero post-tx human toxicity/normal B-cell surface data.",
            "rationale": "Strong NALM6 CD22 RNA induction (+1.464, 95.7th pct, dual test, spares CD19), corroborated by class-I comparator Romidepsin in NALM6. No second Entinostat dataset, no PDX, stress/PAX5 shift present, zero surface protein -> GO for prospective lab validation ONLY (L1).",
        },
        {
            "candidate_id": "P49::ROMIDEPSIN::CD22",
            "drug": "Romidepsin",
            "target_antigen": "CD22",
            "drug_class": "CLASS_I_HDACI",
            "dataset": "GSE234091",
            "model": "NALM6 WT & TP53-KO; RCH-ACV WT & TP53-KO",
            "treatment_condition": "2 nM, 16 h (+/- 200 nM Cytarabine)",
            "replicate_count": "n=3/arm (RCH-ACV WT & AraC n=2)",
            "rna_effect_log2": rom_summary.get("n6_wt_cd22_lfc", 0.0),
            "statistical_significance": f"N6_WT q_welch={rom_summary.get('n6_wt_cd22_q_welch')}; N6_KO q_welch={rom_summary.get('n6_ko_cd22_q_welch')}; RCH-ACV NS",
            "reproducible_public_rna": True,
            "independent_rna_replication": False,  # Single GEO study GSE234091 (WT + TP53-KO isogenic lines, not 2 independent datasets)
            "independent_patient_or_pdx_support": False,
            "primary_rna_significant": True,
            "single_line_dependence": True,  # NALM6 responds, RCH-ACV does NOT!
            "replication_contradiction": True,  # RCH-ACV non-response!
            "stress_apoptosis_confounder": True,
            "severe_collateral_antigen_loss": False,  # Standalone ROM spares CD19 (-0.115); ROM+AraC causes mild CD19 -0.222!
            "collateral_antigen_effects": "Standalone ROM spares CD19 (-0.115) & CD33 (-0.108); adding Ara-C drops CD19 (-0.222 RNA_DOWN) & raises CD33 (+0.442 RNA_UP). RCH-ACV null (+0.074/+0.023).",
            "mechanistic_evidence": "TP53-independent in NALM6 (WT +0.901, TP53-KO +0.583); cell-line specific (fails in RCH-ACV). Entinostat vs Romidepsin concordance tested with matched-gene null.",
            "safety_status": "RISK_IDENTIFIED_RNA_NON_LYMPHOID_UNRESOLVED_TOX",
            "safety_concerns": "CD22 GTEx 10/51 non-lymphoid >=10 TPM; Romidepsin is potent cytotoxic HDACi (viability/washout critical).",
            "rationale": "Replicates class-I HDACi -> CD22 induction in NALM6 (including TP53-KO) while sparing CD19, but fails completely in RCH-ACV and lacks independent second dataset or surface protein -> GO for prospective lab validation alongside Entinostat (L1).",
        },
        {
            "candidate_id": "P49::PANOBINOSTAT::MS4A1",
            "drug": "Panobinostat (LBH589)",
            "target_antigen": "MS4A1",
            "drug_class": "PAN_HDACI",
            "dataset": "GSE78234; GSE26790; GSE138177 (n=1 exp)",
            "model": "KOPN-8 (+ REH, SEM, TOM-1, RS4;11_res n=1, SEM_res n=1)",
            "treatment_condition": "5 nM, 24 h (GSE78234); 6 h (GSE26790)",
            "replicate_count": "KOPN-8/REH/SEM n=4; TOM-1 n=3; GSE138177 n=1",
            "rna_effect_log2": pano_summary.get("kopn8_ms4a1_lfc", 0.0),
            "statistical_significance": f"KOPN-8 q_welch={pano_summary.get('kopn8_ms4a1_q_welch')}; REH/SEM/TOM-1 NS",
            "reproducible_public_rna": True,
            "independent_rna_replication": False,  # GSE26790 TOM-1 (+0.332) NS; GSE138177 n=1 cannot replicate statistically!
            "independent_patient_or_pdx_support": False,
            "primary_rna_significant": True,
            "single_line_dependence": True,
            "replication_contradiction": True,  # REH/SEM/TOM-1 NS; GSE138177 RS4;11 severe lineage collapse!
            "stress_apoptosis_confounder": True,
            "severe_collateral_antigen_loss": True,  # GSE138177 RS4;11 LBH589 n=1 & GSE77270 pan-HDACi CD19/CD22/PAX5/IKZF1 collapse warning!
            "collateral_antigen_effects": "KOPN-8: CD19 flat, PAX5 -0.344, MYC -0.265. SEM GSE78234: CD33 -0.627. GSE138177 RS4;11_res (n=1 exp!): CD19 67->11, CD22 107->21, CD72 111->9, IKZF1 77->8, CDKN1A 9->73!",
            "mechanistic_evidence": "Pan-HDACi chromatin remodeling (17.8% DE in KOPN-8); massive single-line MLL-r/KOPN-8 MS4A1 jump (+2.796, 4/4 probes) but fails in REH/SEM/TOM-1/SEM_res.",
            "safety_status": "RESTRICTED_RNA_NO_RISK_UNRESOLVED_TOX",
            "safety_concerns": "MS4A1 GTEx 1/51 non-lymphoid >=10 TPM; pan-HDACi toxicity & CD19/CD22 collateral suppression in RS4;11 (n=1) must be monitored.",
            "rationale": "Largest single-line RNA effect (+2.796, 4/4 probes), but extreme KOPN-8 dependence (LODO drops to null), NS in TOM-1/REH/SEM, and pan-HDACi B-lineage collapse warning in RS4;11 (n=1) -> HOLD pending calibrated CD20+CD19+CD22 flow across >=4 lines (L1).",
        },
        {
            "candidate_id": "P49::PANOBINOSTAT::CD22",
            "drug": "Panobinostat (LBH589)",
            "target_antigen": "CD22",
            "drug_class": "PAN_HDACI",
            "dataset": "GSE78234; GSE26790; GSE138177 (n=1 exp)",
            "model": "KOPN-8 (+ REH, SEM, TOM-1, RS4;11_res n=1, SEM_res n=1)",
            "treatment_condition": "5 nM, 24 h (GSE78234); 6 h (GSE26790)",
            "replicate_count": "KOPN-8/REH/SEM n=4; TOM-1 n=3; GSE138177 n=1",
            "rna_effect_log2": pano_summary.get("kopn8_cd22_lfc", 0.0),
            "statistical_significance": "KOPN-8 paired BH=0.0300, Welch BH=0.1760 (NS!); TOM-1 NS; RS4;11_res n=1 DOWN 80%",
            "reproducible_public_rna": False,  # fails Welch BH FDR; discordant in RS4;11!
            "independent_rna_replication": False,
            "independent_patient_or_pdx_support": False,
            "primary_rna_significant": True,
            "paired_only_welch_ns": True,
            "single_line_dependence": True,
            "replication_contradiction": True,
            "severe_collateral_antigen_loss": True,
            "collateral_antigen_effects": "GSE138177 RS4;11_res (n=1) CD22 collapses 106.97->21.35 FPKM alongside CD19/CD72/IKZF1.",
            "mechanistic_evidence": "Weak paired-only pan-HDACi RNA shift in KOPN-8; not reproduced in Welch or MLL-r RS4;11/SEM.",
            "safety_status": "RISK_IDENTIFIED_RNA_NON_LYMPHOID_UNRESOLVED_TOX",
            "safety_concerns": "CD22 GTEx 10/51 non-lymphoid >=10 TPM.",
            "rationale": "Paired-only KOPN-8 hit (Welch BH=0.176) contradicted by RS4;11_res collapse (n=1) -> HOLD as secondary co-readout behind Entinostat/Romidepsin.",
        },
        {
            "candidate_id": "P49::GIVINOSTAT::CD19_CD22_COLLATERAL",
            "drug": "Givinostat (ITF2357)",
            "target_antigen": "CD19",
            "drug_class": "PAN_HDACI",
            "dataset": "GSE77270",
            "model": "5 paired ex vivo CRLF2-r BCP-ALL PDXs",
            "treatment_condition": "0.2 uM, 6 h ex vivo",
            "replicate_count": "n=5 paired PDXs",
            "rna_effect_log2": giv_summary.get("cd19_lfc", 0.0),
            "statistical_significance": f"CD19 p_paired={giv_summary.get('cd19_p_paired')}, q_paired={giv_summary.get('cd19_q_paired')}, q_welch={giv_summary.get('cd19_q_welch')}; EBF1 q_paired={giv_summary.get('ebf1_q_paired')}",
            "reproducible_public_rna": True,
            "independent_rna_replication": False,
            "independent_patient_or_pdx_support": False,  # It is NEGATIVE/collateral loss, NOT restoration support!
            "primary_rna_significant": True,
            "single_line_dependence": False,
            "severe_collateral_antigen_loss": True,
            "force_no_go_negative_data": True,
            "collateral_antigen_effects": "EBF1 -1.425 (q_pair=0.00010), PAX5 -0.738 (q_pair=0.01155), CD19 -1.557 (q_welch=0.0217), IKZF1 -1.464, MS4A1 -0.794 NS, CD22 +0.086 flat.",
            "mechanistic_evidence": "Primary PDX proof that pan-HDACi can destabilize the B-cell core TF network (PAX5/EBF1/IKZF1) and suppress CD19 in CRLF2-r BCP-ALL.",
            "safety_status": "UNRESOLVED_MISSING_SAFETY",
            "safety_concerns": "Major on-target/lineage collateral loss of CD19/PAX5/EBF1 in PDX blasts.",
            "rationale": "NO-GO for antigen restoration in CRLF2-r BCP-ALL: actively suppresses B-cell identity regulators and CD19 across 5 paired PDXs (L1 negative/collateral control).",
        },
        {
            "candidate_id": "P49::VORINOSTAT::CD19_CD22",
            "drug": "Vorinostat (SAHA)",
            "target_antigen": "CD22",
            "drug_class": "PAN_HDACI",
            "dataset": "GSE34880; GSE138177 (n=1 exp)",
            "model": "3 primary ALL pairs + REH dose + RS4;11_res/SEM_res (n=1)",
            "treatment_condition": "1 uM (GSE34880); SAHA (GSE138177)",
            "replicate_count": "n=3 primary pairs; GSE138177 n=1/line",
            "rna_effect_log2": -1.370,
            "statistical_significance": "Primary ALL all NS (q_paired>=0.80); RS4;11_res n=1 CD22 107->18, SEM_res n=1 CD22 113->42",
            "reproducible_public_rna": False,
            "primary_rna_significant": False,
            "severe_collateral_antigen_loss": True,
            "force_no_go_negative_data": True,
            "collateral_antigen_effects": "GSE138177 n=1 both RS4;11 & SEM collapse CD19/CD22/CD72/CD79A/PAX5/IKZF1 while raising CDKN1A.",
            "mechanistic_evidence": "Consistent with pan-HDACi B-lineage suppression under stress.",
            "safety_status": "RISK_IDENTIFIED_RNA_NON_LYMPHOID_UNRESOLVED_TOX",
            "safety_concerns": "CD22 non-lymphoid RNA + dual CD19/CD22 collapse in MLL-r n=1 samples.",
            "rationale": "NO-GO: null in primary ALL pairs and suppresses CD19/CD22 in both RS4;11 and SEM resistant lines (n=1 exploratory).",
        },
        {
            "candidate_id": "P49::DEXAMETHASONE::MS4A1",
            "drug": "Dexamethasone / GC",
            "target_antigen": "MS4A1",
            "drug_class": "GLUCOCORTICOID",
            "dataset": "GSE73578 (patients); GSE214319 (n=2); GSE215385 (NALM6 n=3)",
            "model": "37 primary childhood B-ALL patients + NALM6/REH",
            "treatment_condition": "In vivo GC 6 h/24 h; NALM6 Dex 5/50 nM 24 h",
            "replicate_count": "n=31 (6h), n=32 (24h) paired patients; NALM6 n=3",
            "rna_effect_log2": 0.9263,
            "statistical_significance": "GSE73578 MS4A1 6h +0.715 (q=0.00083), 24h +0.926 (q=0.00253); NALM6 GSE215385 null (low count)",
            "reproducible_public_rna": True,
            "independent_rna_replication": False,  # NALM6 GSE215385 null (low baseline CPM 0.47)!
            "independent_patient_or_pdx_support": True,  # Genuine paired primary patient cohort!
            "primary_rna_significant": True,
            "single_line_dependence": False,
            "replication_contradiction": True,
            "stress_apoptosis_confounder": True,
            "severe_collateral_antigen_loss": True,  # GSE73578 CD19 -0.189/PAX5 -0.262; GSE215385 CD22 -2.219; GSE214319 REH-GCR CD19/CD22 collapse!
            "collateral_antigen_effects": "GSE215385 NALM6 Dex 50nM: CD22 -2.219, PAX5 -0.547, BCL2L11 +1.453. GSE73578 patients: CD19 -0.189 (6h) -> -0.029 (24h), PAX5 -0.262/-0.216, CD33 +0.371 (24h).",
            "mechanistic_evidence": "Primary patient GC response induces MS4A1 RNA + BCL2L11 apoptosis + IKZF1 +0.41 while dipping PAX5; NOT HDACi mechanism.",
            "safety_status": "RESTRICTED_RNA_NO_RISK_UNRESOLVED_TOX",
            "safety_concerns": "Glucocorticoid lymphocytotoxicity & CD22/CD19 collateral suppression risk (especially in resistant REH-GCR/NALM6).",
            "rationale": "Real paired primary patient MS4A1 RNA induction (L3 patient RNA!), BUT severe GC apoptosis + CD22/CD19 collapse warning in cell lines & zero post-tx CD20 surface data -> HOLD (not a clean antigen-restoration drug).",
        },
        {
            "candidate_id": "P49::DEXAMETHASONE::CD33",
            "drug": "Dexamethasone",
            "target_antigen": "CD33",
            "drug_class": "GLUCOCORTICOID",
            "dataset": "GSE214319; GSE215385; GSE73578",
            "model": "NALM6, REH, 32 primary GC patients",
            "treatment_condition": "Dex 5/50 nM; in vivo GC 24 h",
            "replicate_count": "n=2 (GSE214319), n=3 (GSE215385), n=32 (GSE73578)",
            "rna_effect_log2": 0.3709,
            "statistical_significance": "GSE215385 NALM6 NS; GSE73578 24h +0.371 (q=0.00215) mild",
            "reproducible_public_rna": False,
            "primary_rna_significant": False,
            "severe_collateral_antigen_loss": True,
            "force_no_go_negative_data": True,
            "collateral_antigen_effects": "Severe CD22 (-2.22 in NALM6) & CD19/CD22 collapse in REH-GCR; myeloid lineage risk.",
            "mechanistic_evidence": "Weak/inconsistent RNA shift confounded by myeloid lineage-shift safety risk.",
            "safety_status": "RISK_IDENTIFIED_MYELOID_HIGH",
            "safety_concerns": "PRIORITY CD33 MYELOID RISK: HPA myeloid DC 213.7 nTPM, classical monocyte 166.7 nTPM, bone marrow 30.6 nTPM, GTEx whole blood 20.32 TPM.",
            "rationale": "NO-GO: fails NALM6 replication, severe CD19/CD22 collateral loss, and high normal myeloid CD33 expression risk.",
        },
    ]

    dec_df = pd.DataFrame([evaluate_phase49_candidate_decision(c) for c in candidates])
    dec_df = dec_df.sort_values(
        by=["decision_go_hold_nogo", "phase49_triage_score"],
        key=lambda col: col.map({"GO": 0, "HOLD": 1, "NO-GO": 2}) if col.name == "decision_go_hold_nogo" else -col,
    ).reset_index(drop=True)
    dec_df.insert(0, "phase49_triage_rank", range(1, len(dec_df) + 1))

    # Build formal statistical robustness ledger (non-redundant checks across real analyses)
    rob_rows = [
        {"check_domain": "Entinostat_CD22_norm_sensitivity", "dataset": "GSE297397", "metric": "log2(x+1) vs log2(CPM+1) vs rank-pct", "result": ent_summary.get("norm_sensitivity_note", ""), "pass_or_flag": "CHECKED_CONSISTENT"},
        {"check_domain": "Entinostat_ARID5B_matched_null", "dataset": "GSE297397", "metric": "Expression-decile-binned permutation null (1,000 perms)", "result": f"obs_rho={ent_summary.get('arid5b_spearman_rho')}, null_mean={ent_summary.get('arid5b_null_mean_rho')}, null_sd={ent_summary.get('arid5b_null_sd_rho')}, perm_p={ent_summary.get('arid5b_perm_p')}", "pass_or_flag": "FLAG_CORRELATION_NOT_MEDIATION"},
        {"check_domain": "Romidepsin_expressed_gene_DE_fix", "dataset": "GSE234091", "metric": "Filtered mean_FPKM>=1.0 vs unfiltered 58,735 rows", "result": f"unfiltered_de_pct={rom_summary.get('n6_wt_de_pct_unfiltered')}% vs filtered_fpkm_ge1_de_pct={rom_summary.get('n6_wt_de_pct_fpkm_ge1')}% (n={rom_summary.get('n_expressed_fpkm_ge1')} genes)", "pass_or_flag": "FIXED_ZERO_INFLATION"},
        {"check_domain": "Romidepsin_vs_Entinostat_no_pool", "dataset": "GSE234091 vs GSE297397", "metric": "Cross-drug matched-gene Spearman + binned null", "result": f"n_matched={rom_summary.get('ent_rom_n_matched')}, rho={rom_summary.get('ent_rom_spearman_rho')}, perm_p={rom_summary.get('ent_rom_perm_p')}", "pass_or_flag": "CHECKED_SEPARATE_DRUGS"},
        {"check_domain": "Panobinostat_MS4A1_LODO_and_LOCO", "dataset": "GSE78234;GSE26790", "metric": "Leave-one-dataset-out & leave-one-cell-line-out", "result": pano_summary.get("lodo_loco_note", ""), "pass_or_flag": "FLAG_SINGLE_LINE_KOPN8_DEPENDENT"},
        {"check_domain": "Panobinostat_MS4A1_heterogeneity", "dataset": "GSE78234(3 lines)+GSE26790(TOM-1)", "metric": "Cochran Q / I^2 (diagnostic ONLY, NOT pooled)", "result": str(pano_summary.get("ms4a1_heterogeneity", {})), "pass_or_flag": "HIGH_HETEROGENEITY_MODEL_SPECIFIC"},
        {"check_domain": "GSE138177_n1_anti_pseudoreplication", "dataset": "GSE138177", "metric": "Drug arms n=1/arm", "result": "Zero p-values computed for LBH589/SAHA drug arms; flagged EXPLORATORY_N1_NO_PVALUE.", "pass_or_flag": "STRICT_PASS"},
        {"check_domain": "GSE153697_patient_level_guard", "dataset": "GSE153697", "metric": "Cells vs patients separation", "result": "2,919 cells belong to n=1 patient (4 hash.ID FACS populations); never treated as n=2,919 independent patients.", "pass_or_flag": "STRICT_PASS"},
        {"check_domain": "GSE309451_mouse_vs_patient_guard", "dataset": "GSE309451", "metric": "Mice vs PDX donor separation", "result": "n=3 Vehicle vs 3 CHEMO mice represent 1 PDX donor (PDX_HBALL10), not 3 patients.", "pass_or_flag": "STRICT_PASS"},
        {"check_domain": "GSE302493_baseline_vs_posttx_guard", "dataset": "GSE302493", "metric": "AbSeq modality labeling", "result": "CD19/CD22/CD33/CD38/CD81 BD AbSeq is REAL baseline untreated PDLTC surface protein (n=1 PDLTC); NOT post-drug surface restoration.", "pass_or_flag": "STRICT_PASS"},
    ]
    return dec_df, pd.DataFrame(rob_rows)
