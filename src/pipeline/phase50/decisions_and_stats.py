"""Phase 50 predefined statistical endpoints, biological-replicate test engine & separate L0-L7 decisions."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from src.pipeline.phase46_47.public_datasets import _ci95_diff
from src.pipeline.phase49.robustness_and_decisions import EVIDENCE_LEVEL_LABELS, assign_phase49_evidence_level

PREDEFINED_PRIMARY_ENDPOINTS: tuple[dict[str, str], ...] = (
    {"endpoint_id": "EP1_SURFACE_DENSITY", "definition": "Calibrated MESF (or ABC) log2FC >= +0.585 (1.5x) vs matched vehicle at live-singlet viability >= 70% (paired/Welch BH q < 0.05 across n>=3 bio reps).", "level_unlocked": "L4"},
    {"endpoint_id": "EP2_PCT_POSITIVE", "definition": "Background-subtracted FMO-gated % antigen-positive increase >= +20 percentage points across n>=3 bio reps.", "level_unlocked": "L4"},
    {"endpoint_id": "EP3_WASHOUT_DURABILITY", "definition": ">=50% of endpoint MESF gain AND log2FC >= +0.585 retained >=24 h post-washout at viability >= 70%.", "level_unlocked": "L5"},
    {"endpoint_id": "EP4_CART_FUNCTIONAL", "definition": "Net immune killing DiD (CAR-T - UTD) >= +10 pp vs vehicle across >=2 independent donors, KO-NEG excess <= +10 pp, carryover excess <= +5 pp.", "level_unlocked": "L6"},
    {"endpoint_id": "EP5_COLLATERAL_GUARD", "definition": "No severe collateral loss (CD19, PAX5, EBF1, CD79A drop <= -0.5 log2 or >=25% surface loss) and no unflagged myeloid CD33 shift.", "level_unlocked": "GATE_MODIFIER"},
)


def run_biorep_statistical_test(
    control_vals: list[float],
    treated_vals: list[float],
    *,
    paired: bool = False,
    viability_weights: list[float] | None = None,
) -> dict[str, Any]:
    """Rigorous biological-replicate-level test returning effect size, Hedges' g / Cohen's dz, 95% CI, Welch/paired & nonparametric p."""
    c = np.asarray(control_vals, dtype=float)
    t = np.asarray(treated_vals, dtype=float)
    if viability_weights is not None:
        w = np.asarray(viability_weights, dtype=float)
        if w.size == t.size:
            t = t * np.clip(w / 100.0, 0.0, 1.0)
    ok = np.isfinite(c) & np.isfinite(t) if paired else (np.isfinite(c) & True)
    if paired:
        if c.size != t.size:
            raise ValueError("Paired test requires equal-length biological replicate arrays.")
        c, t = c[ok], t[ok]
        n = int(c.size)
        if n < 3:
            return {"valid": False, "reason": f"Insufficient paired bio reps (n={n} < 3)."}
        diff = t - c
        eff = float(np.mean(diff))
        sd_d = float(np.std(diff, ddof=1))
        dz = eff / sd_d if sd_d > 0 else np.nan
        ci_lo, ci_hi = _ci95_diff(diff)
        _, pp = stats.ttest_rel(t, c)
        _, pw = stats.ttest_ind(t, c, equal_var=False)
        try:
            _, pwx = stats.wilcoxon(t, c)
        except ValueError:
            pwx = np.nan
        return {
            "valid": True, "design": "PAIRED_BIO_REPS", "n_per_arm": n,
            "mean_diff": round(eff, 4), "ci95_low": ci_lo, "ci95_high": ci_hi,
            "cohens_dz": round(dz, 3) if np.isfinite(dz) else None,
            "p_paired": float(pp), "p_welch": float(pw), "p_wilcoxon": float(pwx) if np.isfinite(pwx) else None,
        }
    c = c[np.isfinite(c)]
    t = t[np.isfinite(t)]
    if c.size < 3 or t.size < 3:
        return {"valid": False, "reason": f"Insufficient bio reps (ctrl={c.size}, trt={t.size}; need >=3/arm)."}
    eff = float(np.mean(t) - np.mean(c))
    sp = np.sqrt((((c.size - 1) * np.var(c, ddof=1)) + ((t.size - 1) * np.var(t, ddof=1))) / (c.size + t.size - 2))
    j = 1.0 - (3.0 / (4.0 * (c.size + t.size - 2) - 1.0))
    hg = (eff / sp) * j if sp > 0 else np.nan
    se = np.sqrt(np.var(c, ddof=1) / c.size + np.var(t, ddof=1) / t.size)
    df_w = ((np.var(c, ddof=1) / c.size + np.var(t, ddof=1) / t.size) ** 2) / (
        ((np.var(c, ddof=1) / c.size) ** 2) / (c.size - 1) + ((np.var(t, ddof=1) / t.size) ** 2) / (t.size - 1)
    ) if se > 0 else 1.0
    tc = float(stats.t.ppf(0.975, max(df_w, 1.0)))
    _, pw = stats.ttest_ind(t, c, equal_var=False)
    _, pmw = stats.mannwhitneyu(t, c, alternative="two-sided")
    return {
        "valid": True, "design": "INDEPENDENT_BIO_REPS", "n_ctrl": int(c.size), "n_trt": int(t.size),
        "mean_diff": round(eff, 4), "ci95_low": round(eff - tc * se, 4), "ci95_high": round(eff + tc * se, 4),
        "hedges_g": round(hg, 3) if np.isfinite(hg) else None,
        "p_welch": float(pw), "p_mann_whitney": float(pmw),
    }


def build_phase50_priority_decisions(repo_root: Path) -> pd.DataFrame:
    """Separate Phase 50 L0-L7 decision table for the 5 prompt priority candidates (zero auto-promotion!)."""
    p49 = pd.read_csv(repo_root / "reports" / "phase49" / "phase49_l0_l7_go_hold_nogo_decisions.csv").set_index("candidate_id")

    specs = [
        ("P50::ENTINOSTAT::CD22", "P49::ENTINOSTAT::CD22", "Entinostat (MS-275)", "CD22", "NALM6 WT (+ TP53-KO / KOPN-8 repl.)", "500 nM (range 50-5000 nM)", "24 h (+ 24/48/72 h washout)", "GO", "GO_PROSPECTIVE_LAB_TEST_ONLY", "Retains GO (prospective lab test ONLY, L1): strongest class-I HDACi CD22 RNA hit (+1.464, spares CD19, Entinostat-vs-Romidepsin rho=0.713), but PAX5 -0.670 & CDKN1A/PMAIP1 stress require calibrated MESF flow + viability + washout."),
        ("P50::ROMIDEPSIN::CD22", "P49::ROMIDEPSIN::CD22", "Romidepsin", "CD22", "NALM6 WT/TP53-KO (RCH-ACV neg ctrl)", "2 nM (range 0.25-10 nM)", "16 h (+ 24/48 h washout)", "GO", "GO_PROSPECTIVE_LAB_TEST_ONLY", "Retains GO (prospective lab test ONLY, L1): TP53-independent CD22 RNA jump in NALM6 (+0.901/+0.583, spares CD19 standalone), fails in RCH-ACV; test standalone without Ara-C."),
        ("P50::PANOBINOSTAT::MS4A1", "P49::PANOBINOSTAT::MS4A1", "Panobinostat (LBH589)", "MS4A1", "KOPN-8 (+ REH/SEM/RS4;11 sentinels)", "5 nM (range 0.5-25 nM)", "24 h (+ 24/48/72 h washout)", "HOLD", "HOLD_PENDING_HETEROGENEITY_AND_COLLATERAL", "Retains HOLD (L1): extreme KOPN-8 dependence (I^2=98.8%, LODO 1->0) and RS4;11 n=1 CD19/CD22/CD72/IKZF1 collapse warning; do NOT promote above class-I CD22 leads until CD20+CD19+CD22 MESF flow resolves heterogeneity."),
        ("P50::PANOBINOSTAT::CD22", "P49::PANOBINOSTAT::CD22", "Panobinostat (LBH589)", "CD22", "KOPN-8 (co-readout only)", "5 nM", "24 h", "HOLD", "HOLD_SECONDARY_CO_READOUT", "Retains HOLD (L0): paired-only KOPN-8 hit (Welch BH=0.176), contradicted by RS4;11 n=1 CD22 collapse (107->21 FPKM)."),
        ("P50::DEXAMETHASONE::CD33", "P49::DEXAMETHASONE::CD33", "Dexamethasone", "CD33", "NALM6 / REH-GCR sentinel only", "5; 50 nM", "24 h", "NO-GO", "NO-GO_SAFETY_AND_COLLATERAL", "Retains NO-GO (L0): failed NALM6 replication, CD19/CD22 collapse, and high normal myeloid CD33 RNA/protein risk (HPA myeloid DC 213.7 nTPM)."),
    ]

    rows: list[dict[str, Any]] = []
    for p50_id, p49_id, drug, ag, model, dose, dur, dec, status_lbl, reason in specs:
        pr = p49.loc[p49_id]
        lvl = assign_phase49_evidence_level(
            has_computational_or_db=True,
            has_reproducible_public_rna=bool(pr["evidence_level_code"] in ("L1", "L2", "L3")),
            has_independent_rna_replication=False,
            has_independent_patient_or_pdx_support=False,
            has_post_tx_surface_protein=False,
            has_durable_post_washout_surface=False,
            has_improved_cart_functional=False,
            has_independent_exp_replication=False,
        )
        rows.append({
            "phase50_candidate_id": p50_id,
            "frozen_phase49_ref": p49_id,
            "drug": drug,
            "target_antigen": ag,
            "cell_model": model,
            "planned_dose": dose,
            "planned_duration": dur,
            "rna_evidence": f"log2FC={float(pr['rna_effect_log2']):+.4f} | {pr['statistical_significance']}",
            "surface_protein_evidence": "AWAITING_REAL_EXPERIMENTAL_DATA",
            "washout_durability": "AWAITING_REAL_EXPERIMENTAL_DATA",
            "viability_evidence": "NOT_EXPERIMENTALLY_MEASURED",
            "collateral_antigen_effects": str(pr["collateral_antigen_effects"]),
            "cart_functional_evidence": "AWAITING_REAL_EXPERIMENTAL_DATA",
            "safety_assessment": str(pr["safety_status"]),
            "replicate_count": str(pr["replicate_count"]),
            "evidence_level_code": lvl,
            "evidence_level": EVIDENCE_LEVEL_LABELS[lvl],
            "confidence": str(pr["confidence"]),
            "status_changed_from_p49": False,
            "decision": dec,
            "decision_scope": status_lbl,
            "experimental_success_proven": False,
            "cellgemma_weight": 0.0,
            "reason": reason,
        })
    return pd.DataFrame(rows)
