"""Comprehensive Phase 48 tests: surface flow, CAR-T, dosing, combos, scRNA escape, Entinostat & AppTest."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from streamlit.testing.v1 import AppTest

from src.pipeline.phase48.surface_and_cart_workflows import (
    analyze_cart_functional_table,
    compute_pilot_sample_size_guidance,
    evaluate_dose_time_washout,
    validate_combination_matrix_submission,
    validate_surface_flow_table,
)

ROOT = Path(__file__).resolve().parents[2]
P48_DIR = ROOT / "reports" / "phase48"


def test_phase48_summary_and_10_qc_rules_pass() -> None:
    sj = P48_DIR / "phase48_summary.json"
    assert sj.exists()
    s = json.loads(sj.read_text(encoding="utf-8"))
    assert s["phase29_and_phase46_47_frozen_modified"] is False
    assert s["experimental_data_status"] == "AWAITING_REAL_EXPERIMENTAL_DATA"
    assert s["cellgemma_weight"] == 0.0
    assert s["all_qc_passed"] is True, s["qc_checks"]
    assert s["qc_passed"] == s["qc_total"] == 10


def test_entinostat_independent_record_and_datasets() -> None:
    ent = json.loads((P48_DIR / "phase48_entinostat_candidate_record.json").read_text(encoding="utf-8"))
    assert ent["merged_into_phase29_or_p46"] is False
    assert ent["molecule_chembl_id"] == "CHEMBL27759"
    assert ent["cd22_log2fc_verified"] > 1.4
    assert ent["cd19_unchanged_verified"] is True
    assert ent["surface_protein_status"] == "NOT_EXPERIMENTALLY_MEASURED"
    assert ent["scientific_evidence_level"] == "L2_QUANTITATIVE_RNA_RESPONSE"

    romi = pd.read_csv(P48_DIR / "phase48_gse234091_romidepsin.csv")
    assert not romi.empty and (romi["surface_protein_status"] == "NOT_EXPERIMENTALLY_MEASURED").all()
    givi = pd.read_csv(P48_DIR / "phase48_gse77270_givinostat_pdx.csv")
    assert not givi.empty and (givi["n_paired_pdx"] == 5).all()
    cat = pd.read_csv(P48_DIR / "phase48_drug_class_catalog.csv")
    assert "CYTOLYTIC_TARGETING_BIOLOGIC" in set(cat["modality_class"])
    gng = pd.read_csv(P48_DIR / "phase48_go_no_go_decisions.csv")
    assert not gng["evidence_level"].str.startswith(("L3", "L4", "L5", "L6", "L7")).any()
    assert (gng["cellgemma_weight"] == 0.0).all()

    sc_dist = pd.read_csv(P48_DIR / "phase48_gse153697_single_cell_distributions.csv")
    sc_co = pd.read_csv(P48_DIR / "phase48_gse153697_coexpression_neg_fracs.csv")
    assert not sc_dist.empty and not sc_co.empty
    assert (sc_dist["gini"] >= 0.0).all() and (sc_dist["gini"] <= 1.0).all()


def test_surface_flow_qc_rejects_missing_uncalibrated_or_toxic() -> None:
    good_df = pd.DataFrame([{
        "cell_line": "KOPN-8", "treatment": "Panobinostat", "dose_nm": 5.0, "duration_h": 24,
        "bio_replicate": 1, "target_antigen": "MS4A1", "antibody_clone": "2H7", "instrument": "Fortessa",
        "calibration_standard": "MESF_BEADS_QSC", "fmo_control_pass": True, "compensation_pass": True,
        "live_singlet_viability_pct": 82.0, "pct_positive": 55.0, "gmfi": 1200.0,
    }])
    res_ok = validate_surface_flow_table(good_df)
    assert res_ok["valid"] is True and res_ok["n_passed"] == 1

    bad_df = pd.DataFrame([
        {**good_df.iloc[0].to_dict(), "pct_positive": np.nan, "calibration_standard": "UNCALIBRATED", "live_singlet_viability_pct": 55.0, "fmo_control_pass": False}
    ])
    res_bad = validate_surface_flow_table(bad_df)
    assert res_bad["valid"] is False and res_bad["n_rejected"] == 1
    flags = res_bad["qc_rows"].iloc[0]["qc_flags"]
    assert "MISSING_SURFACE_VALUE_NOT_ZERO" in flags
    assert "UNCALIBRATED_NO_MESF_STANDARD" in flags
    assert "VIABILITY_BELOW_70_OR_MISSING" in flags


def test_cart_functional_separates_drug_toxicity_and_requires_controls() -> None:
    rows = []
    for donor in ("D1", "D2"):
        for cond, mesf, cl, ul, dl in [
            ("VEHICLE", 1000.0, 20.0, 5.0, 0.0),
            ("PANOBINOSTAT", 3000.0, 55.0, 12.0, 10.0),
        ]:
            rows.append({"donor_id": donor, "cell_line": "KOPN-8", "condition": cond, "is_ko_neg_control": False, "effector_type": "CART", "et_ratio": 1.0, "time_h": 24, "target_antigen": "MS4A1", "pre_coculture_surface_mesf": mesf, "direct_drug_lysis_pct": dl, "measured_lysis_pct": cl})
            rows.append({"donor_id": donor, "cell_line": "KOPN-8", "condition": cond, "is_ko_neg_control": False, "effector_type": "UTD", "et_ratio": 1.0, "time_h": 24, "target_antigen": "MS4A1", "pre_coculture_surface_mesf": mesf, "direct_drug_lysis_pct": dl, "measured_lysis_pct": ul})
            rows.append({"donor_id": donor, "cell_line": "KOPN-8_KO", "condition": cond, "is_ko_neg_control": True, "effector_type": "CART", "et_ratio": 1.0, "time_h": 24, "target_antigen": "MS4A1", "pre_coculture_surface_mesf": 50.0, "direct_drug_lysis_pct": dl, "measured_lysis_pct": dl + 2.0})
    res = analyze_cart_functional_table(pd.DataFrame(rows))
    assert res["valid"] is True
    assert res["summary"]["controls_complete_for_l5"] is True
    assert res["summary"]["n_donors"] == 2
    assert res["summary"]["ko_neg_mean_net_lysis_pp"] == pytest.approx(2.0)


def test_dose_washout_combo_and_power_helpers() -> None:
    d_bad = evaluate_dose_time_washout([0.0, 5.0, 50.0], [0.1, 0.4, 0.8], [100.0, 90.0, 60.0])
    assert d_bad["valid"] is False

    d_ok = evaluate_dose_time_washout(
        [0.1, 1.0, 10.0, 100.0, 1000.0],
        [0.05, 0.15, 0.50, 0.85, 0.95],
        [98.0, 95.0, 88.0, 65.0, 30.0],
        washout_retention_pct=72.0,
        normal_cell_ic50_nm=200.0,
        n_bootstrap=40,
    )
    assert d_ok["valid"] is True and d_ok["clinical_dose_claim"] is False
    assert d_ok["antigen_fit"]["fit_converged"] is True

    # Combo validator rejects non-paired fake data and missing zero margin
    mat = np.array([[0.0, 0.2], [0.3, 0.6]])
    assert validate_combination_matrix_submission([0.0, 1.0], [0.0, 1.0], mat, is_real_paired_matrix=False)["valid"] is False
    assert validate_combination_matrix_submission([1.0, 5.0], [0.0, 1.0], mat)["valid"] is False
    assert validate_combination_matrix_submission([0.0, 1.0], [0.0, 1.0], mat)["valid"] is True

    pw = compute_pilot_sample_size_guidance(observed_delta_log2=0.7361, observed_sd_diff=0.1904)
    assert pw["valid"] is True and pw["estimated_paired_n_per_line"] >= 3


def test_phase48_dashboard_view_switch_apptest() -> None:
    at = AppTest.from_file(str(ROOT / "dashboard" / "pages" / "phase46_47_corrected_discovery_page.py"), default_timeout=30)
    at.run()
    assert not at.exception, at.exception
    # Switch to Phase 48 Extended Validation mode
    sw = next(r for r in at.radio if r.key == "p46_p48_mode")
    sw.set_value("Phase 48 Extended Validation (6 Tabs)")
    at.run()
    assert not at.exception, at.exception
    assert len(at.tabs) == 6
