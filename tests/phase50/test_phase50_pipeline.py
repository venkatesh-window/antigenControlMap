"""Phase 50 tests: FCS 3.1 parsing, compensation/gating, MESF calibration, washout, CAR-T carryover, outcomes, ingestion & AppTest.

NOTE: Temporary arrays created inside pytest `tmp_path` are strictly synthetic software-validation
fixtures and NEVER written to reports/phase50/.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from src.pipeline.phase49.dataset_discovery import sha256_file
from src.pipeline.phase50.cart_and_ingestion import (
    classify_experimental_outcome,
    evaluate_cart_with_carryover_controls,
    validate_phase50_lab_upload,
)
from src.pipeline.phase50.decisions_and_stats import run_biorep_statistical_test
from src.pipeline.phase50.experimental_program import select_viability_aware_optimal_dose
from src.pipeline.phase50.flow_cytometry import (
    aggregate_flow_biological_replicates,
    apply_compensation,
    convert_mfi_to_mesf,
    fit_mesf_bead_calibration,
    gate_live_singlets_and_quantify,
    parse_fcs_file,
    validate_compensation_matrix,
    write_fcs_3_1_file,
)
from src.pipeline.phase50.rna_protein_and_washout import (
    classify_washout_durability_outcome,
    evaluate_matched_rna_protein_concordance,
)

REPO_ROOT = Path(__file__).resolve().parents[2]
P50_DIR = REPO_ROOT / "reports" / "phase50"


def test_phase50_summary_manifest_figures_and_templates() -> None:
    s = json.loads((P50_DIR / "phase50_summary.json").read_text(encoding="utf-8"))
    assert s["all_qc_passed"] is True, s["qc_checks"]
    assert s["cellgemma_weight"] == 0.0
    assert s["experimental_data_status"] == "AWAITING_REAL_EXPERIMENTAL_DATA"
    assert s["historical_manifests"]["bad"] == 0
    assert s["historical_manifests"]["missing"] == 0

    mf = json.loads((P50_DIR / "phase50_manifest.json").read_text(encoding="utf-8"))
    for ent in mf["artifacts"]:
        fp = REPO_ROOT / ent["path"]
        assert fp.exists() and fp.stat().st_size == ent["bytes"]
        assert sha256_file(fp) == ent["sha256"]

    for fn in s["figures"]:
        assert (P50_DIR / "figures" / fn).stat().st_size > 10_000
    for tn in s["templates"]:
        tp = P50_DIR / "templates" / tn
        assert tp.exists() and len(pd.read_csv(tp)) == 0  # strictly empty templates (zero fake data!)


def test_phase50_fcs_3_1_roundtrip_comp_gating_and_mesf(tmp_path: Path) -> None:
    # Software unit-test fixture ONLY inside tmp_path
    rng = np.random.default_rng(50)
    n = 12_000
    fsc_h = rng.normal(50_000, 3_000, n)
    fsc_a = fsc_h * rng.normal(1.02, 0.04, n)
    live_dead = np.concatenate([rng.normal(200, 50, 10_500), rng.normal(5_000, 300, 1_500)])
    cd22_true = rng.normal(4_000, 400, n)
    cd19_true = rng.normal(10_000, 800, n)
    # Apply 20% spillover CD19 -> CD22
    cd22_obs = cd22_true + 0.20 * cd19_true
    df_ev = pd.DataFrame({"FSC-A": fsc_a, "FSC-H": fsc_h, "LIVE_DEAD": live_dead, "FL1-CD19": cd19_true, "FL2-CD22": cd22_obs})
    spill = "2,FL1-CD19,FL2-CD22,1.0,0.2,0.0,1.0"
    fcs_p = write_fcs_3_1_file(tmp_path / "unit_test.fcs", df_ev, spillover=spill)

    parsed = parse_fcs_file(fcs_p)
    assert parsed["fcs_version"] == "FCS3.1"
    assert parsed["n_events"] == n
    assert parsed["spillover_validation"]["valid"] is True

    comp = apply_compensation(parsed["events"], parsed["spillover_validation"])
    assert abs(float(np.median(comp["FL2-CD22"])) - 4_000.0) < 120.0

    q = gate_live_singlets_and_quantify(comp, target_channel="FL2-CD22", fmo_threshold=2_000.0, unstained_median=100.0, min_live_singlets=10_000)
    assert q["qc_pass"] is True
    assert q["measurement_type"] == "ORDINARY_FLUORESCENCE_INTENSITY_NOT_CALIBRATED_MESF"
    assert q["pct_positive_vs_fmo"] > 95.0

    # Bad spillover matrix rejected
    assert validate_compensation_matrix("2,A,B,1.0,1.0,1.0,1.0")["valid"] is False
    assert validate_compensation_matrix("")["valid"] is False

    # Bead calibration R^2 gate
    cal_ok = fit_mesf_bead_calibration([100, 1_000, 10_000, 100_000], [500, 4_900, 48_000, 490_000])
    assert cal_ok["valid"] is True
    assert convert_mfi_to_mesf(3_900.0, cal_ok) is not None
    cal_bad = fit_mesf_bead_calibration([100, 200, 300], [50_000, 500, 10_000])
    assert cal_bad["valid"] is False
    assert convert_mfi_to_mesf(3_900.0, cal_bad) is None


def test_phase50_biorep_aggregation_no_pseudoreplication() -> None:
    rows = []
    for br in (1, 2, 3, 4):
        for tr in (1, 2, 3):  # technical triplicates collapsed BEFORE hypothesis testing!
            rows.append({"cell_line": "NALM6", "drug": "Entinostat", "dose_nm": 500, "time_h": 24, "condition": "VEHICLE", "bio_rep_id": f"B{br}", "target_antigen": "CD22", "pct_positive": 40 + br, "mfi_bg_sub": 1000 + br * 10, "calibrated_mesf": 2000 + br * 20, "viability_pct": 92})
            rows.append({"cell_line": "NALM6", "drug": "Entinostat", "dose_nm": 500, "time_h": 24, "condition": "TREATED", "bio_rep_id": f"B{br}", "target_antigen": "CD22", "pct_positive": 80 + br * 1.4, "mfi_bg_sub": 2500 + br * 18, "calibrated_mesf": 5000 + br * 110, "viability_pct": 85})
    agg = aggregate_flow_biological_replicates(pd.DataFrame(rows))
    assert len(agg) == 1
    assert agg.loc[0, "n_bio_reps_veh"] == 4  # NOT 12!
    assert agg.loc[0, "n_bio_reps_trt"] == 4
    assert agg.loc[0, "density_unit"] == "CALIBRATED_MESF"
    assert agg.loc[0, "log2fc_density"] > 1.2


def test_phase50_concordance_washout_and_viability_dose_selection() -> None:
    rna = pd.DataFrame({"sample_id": ["S1", "S2", "S3", "S4"], "target_antigen": ["CD22"] * 4, "rna_log2fc": [1.5, 1.2, 0.1, -0.2]})
    surf = pd.DataFrame({"sample_id": ["S1", "S2", "S3", "S4"], "target_antigen": ["CD22"] * 4, "surface_mesf_log2fc": [1.1, 0.1, 0.0, -0.1]})
    c = evaluate_matched_rna_protein_concordance(rna, surf)
    assert c["valid"] is True and c["rna_up_surface_flat_discordant_count"] == 1
    assert c["surface_restoration_proven_by_correlation_alone"] is False

    # Washout with no data -> transient RNA only
    assert classify_washout_durability_outcome(rna_up_significant=True, post_tx_surface_df=None)["outcome"] == "TRANSIENT_RNA_INDUCTION"

    # Durable restoration
    w_dur = pd.DataFrame([
        {"cell_line": "NALM6", "drug": "Entino", "dose_nm": 500, "treatment_h": 24, "washout_h": 48, "bio_replicate": i, "target_antigen": "CD22", "baseline_mesf": 1000, "post_tx_mesf": 3000, "post_washout_mesf": 2600, "viability_pct": 85}
        for i in (1, 2, 3)
    ])
    assert classify_washout_durability_outcome(rna_up_significant=True, post_tx_surface_df=w_dur)["outcome"] == "DURABLE_SURFACE_RESTORATION"

    # Viability-aware selector MUST reject toxic max-RNA dose
    dt = pd.DataFrame([
        {"dose_nm": 500, "surface_or_rna_delta_log2": 1.4, "viability_pct": 84, "collateral_cd19_delta_log2": 0.01, "collateral_pax5_delta_log2": -0.2},
        {"dose_nm": 5000, "surface_or_rna_delta_log2": 2.9, "viability_pct": 42, "collateral_cd19_delta_log2": -1.2, "collateral_pax5_delta_log2": -1.5},
    ])
    sel = select_viability_aware_optimal_dose(dt)
    assert sel["selected"] is True and sel["selected_dose_nm"] == 500.0 and sel["raw_max_dose_differs"] is True


def test_phase50_cart_carryover_outcomes_stats_and_uploads() -> None:
    def _make_cart(carry_lysis: float) -> pd.DataFrame:
        rows = []
        for d in ("D1", "D2"):
            for eff, add in [("CART", 20.0), ("UTD", 2.0)]:
                rows.append({"donor_id": d, "cell_line": "NALM6", "condition": "VEHICLE", "is_ko_neg_control": False, "effector_type": eff, "et_ratio": "1:1", "time_h": 24, "target_antigen": "CD22", "pre_coculture_surface_mesf": 1500, "direct_drug_lysis_pct": 0.0, "measured_lysis_pct": 10.0 + (5 if eff == "CART" else 0), "is_washout_arm": False, "carryover_supernatant_ctrl": False, "cart_construct": "CD22"})
                rows.append({"donor_id": d, "cell_line": "NALM6", "condition": "ENTINO_WO", "is_ko_neg_control": False, "effector_type": eff, "et_ratio": "1:1", "time_h": 24, "target_antigen": "CD22", "pre_coculture_surface_mesf": 4000, "direct_drug_lysis_pct": 2.0, "measured_lysis_pct": 10.0 + add + (5 if eff == "CART" else 0), "is_washout_arm": True, "carryover_supernatant_ctrl": False, "cart_construct": "CD22"})
            rows.append({"donor_id": d, "cell_line": "NALM6", "condition": "UNTREATED", "is_ko_neg_control": False, "effector_type": "CART", "et_ratio": "1:1", "time_h": 24, "target_antigen": "CD22", "pre_coculture_surface_mesf": 1500, "direct_drug_lysis_pct": 0.0, "measured_lysis_pct": 14.0, "is_washout_arm": False, "carryover_supernatant_ctrl": False, "cart_construct": "CD22"})
            rows.append({"donor_id": d, "cell_line": "NALM6", "condition": "CART_ONLY", "is_ko_neg_control": False, "effector_type": "CART", "et_ratio": "1:1", "time_h": 24, "target_antigen": "CD22", "pre_coculture_surface_mesf": 0, "direct_drug_lysis_pct": 0.0, "measured_lysis_pct": 1.0, "is_washout_arm": False, "carryover_supernatant_ctrl": False, "cart_construct": "CD22"})
            rows.append({"donor_id": d, "cell_line": "NALM6", "condition": "VEHICLE", "is_ko_neg_control": True, "effector_type": "CART", "et_ratio": "1:1", "time_h": 24, "target_antigen": "CD22", "pre_coculture_surface_mesf": 50, "direct_drug_lysis_pct": 0.0, "measured_lysis_pct": 2.0, "is_washout_arm": False, "carryover_supernatant_ctrl": False, "cart_construct": "CD22"})
            rows.append({"donor_id": d, "cell_line": "NALM6", "condition": "ENTINO_WO", "is_ko_neg_control": True, "effector_type": "CART", "et_ratio": "1:1", "time_h": 24, "target_antigen": "CD22", "pre_coculture_surface_mesf": 50, "direct_drug_lysis_pct": 2.0, "measured_lysis_pct": 5.0, "is_washout_arm": True, "carryover_supernatant_ctrl": False, "cart_construct": "CD22"})
            rows.append({"donor_id": d, "cell_line": "NALM6", "condition": "CARRY_SUP", "is_ko_neg_control": False, "effector_type": "CART", "et_ratio": "1:1", "time_h": 24, "target_antigen": "CD22", "pre_coculture_surface_mesf": 1500, "direct_drug_lysis_pct": 0.0, "measured_lysis_pct": carry_lysis, "is_washout_arm": True, "carryover_supernatant_ctrl": True, "cart_construct": "CD22"})
        return pd.DataFrame(rows)

    clean = evaluate_cart_with_carryover_controls(_make_cart(14.0))
    assert clean["four_factor_attribution"] == "ANTIGEN_ASSOCIATED_FUNCTIONAL_GAIN"
    assert clean["cart_efficacy_claimed"] is True

    carry_bad = evaluate_cart_with_carryover_controls(_make_cart(32.0))
    assert carry_bad["four_factor_attribution"] == "CONFOUNDED_BY_DRUG_CARRYOVER"
    assert carry_bad["cart_efficacy_claimed"] is False

    # Outcome classifier: RNA-only never succeeds!
    assert classify_experimental_outcome(rna_sig_up=True, rna_lfc=2.5, surface_measured=False)["experimental_success"] is False
    assert classify_experimental_outcome(rna_sig_up=True, rna_lfc=1.4, surface_measured=True, surface_sig_up=True, surface_mesf_lfc=1.2, durable_washout_ok=True, cart_functional_ok=True, n_bio_reps=3, controls_complete=True)["outcome_class"] == "FUNCTIONAL_RESTORATION"

    # Bio-rep stat guard rejects n<3
    assert run_biorep_statistical_test([1.0, 2.0], [3.0, 4.0], paired=True)["valid"] is False
    st_ok = run_biorep_statistical_test([1.0, 1.1, 0.9, 1.0], [2.5, 2.7, 2.4, 2.6], paired=True)
    assert st_ok["valid"] is True and st_ok["cohens_dz"] > 5.0

    # Upload guards reject executable extensions, synthetic markers, and bad FCS headers
    assert validate_phase50_lab_upload(b"print(1)", "bad.py", "flow")["valid"] is False
    assert validate_phase50_lab_upload(b"SYNTHETIC TEST FIXTURE", "real.csv", "flow")["valid"] is False
    assert validate_phase50_lab_upload(b"NOT_FCS_BYTES", "x.fcs", "flow")["valid"] is False


def test_phase50_dashboard_apptest_all_four_modes() -> None:
    from streamlit.testing.v1 import AppTest

    page = REPO_ROOT / "dashboard" / "pages" / "phase46_47_corrected_discovery_page.py"
    at = AppTest.from_file(str(page), default_timeout=30).run()
    assert not at.exception and len(at.tabs) == 10

    at.radio(key="p46_p48_mode").set_value("Phase 48 Extended Validation (6 Tabs)").run()
    assert not at.exception and len(at.tabs) == 6

    at.radio(key="p46_p48_mode").set_value("Phase 49 Patient, Escape & Evidence (10 Tabs)").run()
    assert not at.exception and len(at.tabs) == 10

    at.radio(key="p46_p48_mode").set_value("Phase 50 Experimental, Flow & CAR-T (10 Tabs)").run()
    assert not at.exception and len(at.tabs) == 10
