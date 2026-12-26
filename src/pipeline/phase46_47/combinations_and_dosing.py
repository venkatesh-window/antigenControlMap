"""Phase 46-47 drug combination synergy (Bliss/HSA/Loewe/ZIP), dose-response & therapeutic window.

Strict scientific rules:
- Never calculate synergy from single-drug independent datasets.
- Clearly distinguish transcriptional RNA interaction from viability, surface-protein, or CAR-T synergy.
- All combination hypotheses remain PROVISIONAL_UNTESTED_FOR_ANTIGEN_RESTORATION until wet-lab tested.
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd
from scipy.optimize import curve_fit


def _validate_fractional_effect(val: float, name: str) -> float:
    f = float(val)
    if not np.isfinite(f):
        raise ValueError(f"{name} must be finite; got {val}.")
    return f


def compute_bliss_excess(effect_a: float, effect_b: float, effect_ab: float) -> dict[str, float]:
    """Compute Bliss independence excess for fractional normalized effects in [0, 1].

    E_Bliss = E_A + E_B - E_A * E_B
    Bliss excess > 0 indicates greater-than-expected combined effect; < 0 antagonism.
    """
    ea = _validate_fractional_effect(effect_a, "effect_a")
    eb = _validate_fractional_effect(effect_b, "effect_b")
    eab = _validate_fractional_effect(effect_ab, "effect_ab")
    if not (0.0 <= ea <= 1.0 and 0.0 <= eb <= 1.0 and 0.0 <= eab <= 1.0):
        raise ValueError("Bliss fractional effects must lie in [0, 1].")
    expected = ea + eb - ea * eb
    return {"bliss_expected": round(expected, 6), "bliss_excess": round(eab - expected, 6)}


def compute_hsa_excess(effect_a: float, effect_b: float, effect_ab: float) -> dict[str, float]:
    """Compute Highest Single Agent (HSA) excess."""
    ea = _validate_fractional_effect(effect_a, "effect_a")
    eb = _validate_fractional_effect(effect_b, "effect_b")
    eab = _validate_fractional_effect(effect_ab, "effect_ab")
    hsa = max(ea, eb)
    return {"hsa_expected": round(hsa, 6), "hsa_excess": round(eab - hsa, 6)}


def compute_additive_log2fc_interaction(lfc_a: float, lfc_b: float, lfc_ab: float) -> dict[str, Any]:
    """Compute transcriptional Bliss-equivalent (additive log2FC) & HSA interaction on RNA log2FC.

    NOTE: On log2 scale, multiplicative independence (Bliss) equals additive log2FC:
      expected_log2FC_AB = log2FC_A + log2FC_B
    This is strictly a TRANSCRIPTIONAL interaction metric, NOT viability or CAR-T synergy!
    """
    la = _validate_fractional_effect(lfc_a, "lfc_a")
    lb = _validate_fractional_effect(lfc_b, "lfc_b")
    lab = _validate_fractional_effect(lfc_ab, "lfc_ab")
    expected_add = la + lb
    excess_add = lab - expected_add
    hsa_ref = la if abs(la) >= abs(lb) else lb
    if lab > hsa_ref and excess_add > 0.25:
        call = "RNA_GREATER_THAN_ADDITIVE_PROVISIONAL"
    elif excess_add < -0.25:
        call = "RNA_SUB_ADDITIVE_OR_ANTAGONISTIC_PROVISIONAL"
    else:
        call = "RNA_NEAR_ADDITIVE_PROVISIONAL"
    return {
        "lfc_a": round(la, 4),
        "lfc_b": round(lb, 4),
        "lfc_ab": round(lab, 4),
        "expected_additive_lfc": round(expected_add, 4),
        "excess_over_additive_lfc": round(excess_add, 4),
        "hsa_reference_lfc": round(hsa_ref, 4),
        "excess_over_hsa_lfc": round(lab - max(la, lb), 4),
        "interaction_call": call,
        "modality_scope": "RNA_LOG2FC_INTERACTION_ONLY_NOT_VIABILITY_OR_CART_SYNERGY",
    }


def compute_loewe_ci(
    dose_a: float,
    dose_b: float,
    d_eff_a: float,
    d_eff_b: float,
) -> dict[str, float]:
    """Compute Loewe Combination Index (CI = dA/DA + dB/DB) when single-agent iso-effective doses exist."""
    for nm, v in [("dose_a", dose_a), ("dose_b", dose_b), ("d_eff_a", d_eff_a), ("d_eff_b", d_eff_b)]:
        fv = float(v)
        if not np.isfinite(fv) or fv < 0.0:
            raise ValueError(f"{nm} must be finite and >= 0; got {v}.")
    if d_eff_a <= 0.0 or d_eff_b <= 0.0:
        raise ValueError("Iso-effective single-agent doses d_eff_a and d_eff_b must be > 0.")
    ci = (dose_a / d_eff_a) + (dose_b / d_eff_b)
    return {"loewe_ci": round(float(ci), 6), "loewe_synergy_score": round(float(1.0 - ci), 6)}


def compute_zip_delta_matrix(
    dose_a_vals: list[float],
    dose_b_vals: list[float],
    effect_matrix: np.ndarray,
) -> dict[str, Any]:
    """Compute a conservative ZIP-style Bliss residual delta matrix for a real (nA x nB) dose grid.

    Requires row 0 (dose_a == 0) and col 0 (dose_b == 0) with valid single-agent curves in [0, 1].
    """
    mat = np.asarray(effect_matrix, dtype=float)
    if mat.ndim != 2 or mat.shape != (len(dose_a_vals), len(dose_b_vals)):
        raise ValueError("effect_matrix shape must match (len(dose_a_vals), len(dose_b_vals)).")
    if mat.shape[0] < 2 or mat.shape[1] < 2:
        raise ValueError("ZIP dose matrix requires at least 2x2 grid including zero-dose margins.")
    if not np.all(np.isfinite(mat)) or np.any(mat < 0.0) or np.any(mat > 1.0):
        raise ValueError("ZIP effect_matrix entries must be finite and within [0, 1].")

    ea = mat[:, 0]
    eb = mat[0, :]
    bliss_ref = ea[:, None] + eb[None, :] - ea[:, None] * eb[None, :]
    delta = mat - bliss_ref
    interior = delta[1:, 1:]
    return {
        "delta_matrix": np.round(delta, 6).tolist(),
        "mean_zip_delta": round(float(np.mean(interior)), 6),
        "max_zip_delta": round(float(np.max(interior)), 6),
        "note": "Reference zero-interaction surface computed from single-agent margins (simplified ZIP/Bliss delta).",
    }


def _hill_4pl(x: np.ndarray, bottom: float, top: float, ec50: float, hill: float) -> np.ndarray:
    x_safe = np.maximum(x, 1e-12)
    return bottom + (top - bottom) / (1.0 + np.power(np.maximum(ec50, 1e-12) / x_safe, hill))


def fit_hill_dose_response(doses: list[float], responses: list[float]) -> dict[str, Any]:
    """Fit a 4-parameter Hill log-logistic curve when >= 4 distinct doses exist."""
    x = np.asarray(doses, dtype=float)
    y = np.asarray(responses, dtype=float)
    if len(x) != len(y) or len(x) < 4 or len(np.unique(x)) < 4:
        return {
            "fit_converged": False,
            "reason": f"Requires >= 4 distinct doses; got {len(np.unique(x))}.",
            "ec50": None,
            "hill_slope": None,
            "r_squared": None,
        }
    pos_x = x[x > 0]
    init_ec50 = float(np.median(pos_x)) if len(pos_x) else 1.0
    p0 = [float(np.min(y)), float(np.max(y)), init_ec50, 1.0]
    try:
        popt, _ = curve_fit(
            _hill_4pl,
            x,
            y,
            p0=p0,
            bounds=([-np.inf, -np.inf, 1e-12, 0.05], [np.inf, np.inf, np.inf, 10.0]),
            maxfev=10000,
        )
        yhat = _hill_4pl(x, *popt)
        ss_res = float(np.sum((y - yhat) ** 2))
        ss_tot = float(np.sum((y - np.mean(y)) ** 2))
        r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0
        return {
            "fit_converged": True,
            "bottom": round(float(popt[0]), 4),
            "top": round(float(popt[1]), 4),
            "ec50": round(float(popt[2]), 6),
            "hill_slope": round(float(popt[3]), 4),
            "r_squared": round(float(r2), 4),
        }
    except Exception as exc:
        return {"fit_converged": False, "reason": str(exc), "ec50": None, "hill_slope": None, "r_squared": None}


def build_provisional_combination_hypotheses() -> pd.DataFrame:
    """Return scientifically grounded, strictly PROVISIONAL combination hypotheses (zero fake synergy)."""
    rows = [
        {
            "combination_id": "COMBO::PANOBINOSTAT+AZACITIDINE",
            "drug_a": "Panobinostat (HDACi, CHEMBL483254)",
            "drug_b": "5-Azacytidine (DNMTi, CHEMBL1489)",
            "target_antigens": "MS4A1;CD22;CD19",
            "biological_rationale": "Complementary epigenetic priming: HDAC inhibition (chromatin acetylation) + DNA hypomethylation; distinct molecular targets.",
            "potential_antagonism_or_risk": "Dual cytotoxicity / myelosuppression; CD276 checkpoint trend-up caution from Azacitidine (watchlist #9); Panobinostat SEM CD33 loss watch.",
            "matrix_data_available": False,
            "synergy_calculated": False,
            "status": "PROVISIONAL_UNTESTED_FOR_ANTIGEN_RESTORATION",
            "required_experiment": "4x4 or 5x5 sub-IC30 dose matrix in KOPN-8 & NALM6 with Annexin V >=70% viability, multiplex CD19/CD22/MS4A1/CD33/CD276 MESF flow, Bliss/ZIP analysis.",
        },
        {
            "combination_id": "COMBO::PANOBINOSTAT+DECITABINE",
            "drug_a": "Panobinostat (HDACi, CHEMBL483254)",
            "drug_b": "Decitabine (DNMTi, CHEMBL1201129)",
            "target_antigens": "MS4A1;CD22;CD19",
            "biological_rationale": "Sequential hypomethylation -> HDAC inhibition epigenetic priming hypothesis.",
            "potential_antagonism_or_risk": "Decitabine triggers CD276 checkpoint induction risk (watchlist #8) and cytotoxicity; no B-ALL antigen-restoration matrix exists.",
            "matrix_data_available": False,
            "synergy_calculated": False,
            "status": "PROVISIONAL_UNTESTED_FOR_ANTIGEN_RESTORATION",
            "required_experiment": "Sequential schedule (Decitabine priming -> low-dose Panobinostat) with CD276 checkpoint monitoring and viability gating.",
        },
        {
            "combination_id": "COMBO::DEXAMETHASONE+IDELALISIB",
            "drug_a": "Dexamethasone (GR agonist, CHEMBL384467)",
            "drug_b": "Idelalisib (PI3K-delta inhibitor)",
            "target_antigens": "MS4A1;CD22;CD19;CD33",
            "biological_rationale": "Direct public RNA-seq dataset GSE215385 exists in NALM6 (24 h, vehicle, Idelalisib 250 nM, Dex 5/50 nM, combo); PI3K-delta inhibition modulates GR phosphorylation.",
            "potential_antagonism_or_risk": "Glucocorticoids cause CD19/CD22 RNA suppression & apoptosis in GR-sensitive models (GSE214319); evaluate strictly for transcriptional interaction, NOT restoration safety.",
            "matrix_data_available": True,
            "synergy_calculated": True,
            "status": "RNA_TRANSCRIPTIONAL_INTERACTION_ONLY_NOT_SURFACE_VALIDATED",
            "required_experiment": "Post-treatment surface flow cytometry (MESF), viability (>=70%), and CD19/CD22 collateral monitoring in NALM6 & primary blasts.",
        },
        {
            "combination_id": "COMBO::PANOBINOSTAT+DEXAMETHASONE",
            "drug_a": "Panobinostat (HDACi, CHEMBL483254)",
            "drug_b": "Dexamethasone (GR agonist, CHEMBL384467)",
            "target_antigens": "CD19;CD22;MS4A1",
            "biological_rationale": "Evaluated as a CAUTION comparator because both drugs are clinically used in ALL regimens.",
            "potential_antagonism_or_risk": "HIGH COLLATERAL RISK: Dexamethasone strongly downregulates CD19/CD22 RNA in REH-GCR/NALM6 (GSE214319) and causes massive apoptosis/lineage collapse.",
            "matrix_data_available": False,
            "synergy_calculated": False,
            "status": "CAUTION_HIGH_COLLATERAL_LOSS_RISK_UNTESTED",
            "required_experiment": "Only evaluate as negative/collateral-interaction benchmark alongside Panobinostat monotherapy.",
        },
    ]
    return pd.DataFrame(rows)
