"""Comprehensive regression, scientific-control, math, and AppTest suite for Phase 46-47."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from streamlit.testing.v1 import AppTest

from src.pipeline.phase46_47.combinations_and_dosing import (
    compute_additive_log2fc_interaction,
    compute_bliss_excess,
    compute_hsa_excess,
    compute_loewe_ci,
    compute_zip_delta_matrix,
    fit_hill_dose_response,
)
from src.pipeline.phase46_47.scoring_v2 import (
    UNMAPPED_INDIRECT_BUCKET,
    classify_safety_state,
    deduplicate_and_reroute_hypotheses,
    score_and_rank_v2,
    score_v2_row,
)
from src.visualization.phase46_47_views import filter_v2_df, load_phase46_47_bundle

ROOT = Path(__file__).resolve().parents[2]
P46_DIR = ROOT / "reports" / "phase46_47"


def test_phase46_47_artifacts_and_16_qc_rules_pass() -> None:
    sj = P46_DIR / "phase46_47_summary.json"
    assert sj.exists()
    data = json.loads(sj.read_text(encoding="utf-8"))
    assert data["phase29_frozen_outputs_modified"] is False
    assert data["cellgemma_weight"] == 0.0
    assert data["post_treatment_surface_protein_status"] == "NOT_EXPERIMENTALLY_MEASURED"
    qc = data["qc_controls"]
    assert qc["all_critical_passed"] is True, qc["checks"]
    assert qc["passed_checks"] == 16 and qc["total_checks"] == 16


def test_scoring_v2_fixes_all_phase45_findings() -> None:
    q = pd.read_csv(P46_DIR / "phase46_47_v2_prioritization_queue.csv")
    w = pd.read_csv(P46_DIR / "phase46_47_v2_quarantined_watchlist.csv")
    u = pd.read_csv(P46_DIR / "phase46_47_v2_unmapped_indirect_review.csv")
    all_v2 = pd.concat([q, w, u], ignore_index=True)

    # Disjoint & exact universe conservation
    assert len(all_v2) == 296
    assert len(q) == 120 and len(w) == 11 and len(u) == 165
    assert all_v2["v2_hypothesis_id"].is_unique

    # Exact arithmetic on 100% of rows (including forced zeros!)
    assert (all_v2["arithmetic_check_diff"].abs() <= 1e-4).all()

    # Zero CellGemma weight & zero primary-potency restoration weight
    assert (all_v2["cellgemma_weight"].astype(float) == 0.0).all()
    assert (all_v2["potency_restoration_weight"].astype(float) == 0.0).all()

    # No L3+ without post-treatment surface protein
    assert not all_v2["scientific_evidence_level"].astype(str).str.startswith(("L3", "L4", "L5", "L6", "L7")).any()

    # MS4A1 strictly outranks CD22; CD22 is HOLD / LOW; Dexamethasone -> CD33 is NO_GO / 0.0 with RISK_IDENTIFIED
    ms4a1 = q[q["v2_hypothesis_id"] == "V2::DIRECT::PANOBINOSTAT::MS4A1"].iloc[0]
    cd22 = q[q["v2_hypothesis_id"] == "V2::DIRECT::PANOBINOSTAT::CD22"].iloc[0]
    dex33 = q[q["v2_hypothesis_id"] == "V2::DIRECT::DEXAMETHASONE::CD33"].iloc[0]
    assert int(ms4a1["v2_rank"]) == 1 and ms4a1["confidence_tier_v2"] == "MODERATE" and ms4a1["go_no_go_decision"] == "CONDITIONAL_GO"
    assert int(cd22["v2_rank"]) == 2 and cd22["confidence_tier_v2"] == "LOW" and cd22["go_no_go_decision"] == "HOLD"
    assert float(ms4a1["v2_score"]) > float(cd22["v2_score"])
    assert dex33["go_no_go_decision"] == "NO_GO" and float(dex33["v2_score"]) == 0.0 and dex33["safety_state"] == "RISK_IDENTIFIED"
    assert int(dex33["v2_rank"]) > 20

    # No unsupported CD19 routing left anywhere
    bad_cd19 = all_v2[
        (all_v2["hypothesis_path_type"] == "INDIRECT_CHEMBL_TARGET_TO_ANTIGEN_HYPOTHESIS")
        & (all_v2["routed_target_antigen"] == "CD19")
        & (all_v2["linked_intermediate_target"].astype(str).str.upper() != "CD19")
    ]
    assert bad_cd19.empty
    assert (u["routed_target_antigen"] == UNMAPPED_INDIRECT_BUCKET).all()

    # Zero within-tier score inversions
    for tier in ("MODERATE", "LOW", "INSUFFICIENT_EVIDENCE"):
        sc = q[q["confidence_tier_v2"] == tier]["v2_score"].astype(float).tolist()
        assert all(sc[i] >= sc[i + 1] - 1e-9 for i in range(len(sc) - 1))


def test_fail_closed_missing_safety_never_gets_free_pass() -> None:
    sf = classify_safety_state("FAKE_UNKNOWN_ANTIGEN", p29_safety_df=pd.DataFrame(), p35_safety_df=pd.DataFrame())
    assert sf["safety_state"] == "RISK_DATA_MISSING"

    rec = {
        "v2_hypothesis_id": "V2::DIRECT::TEST::FAKE",
        "hypothesis_path_type": "DIRECT_DRUG_TO_ANTIGEN_RNA",
        "compound_name_norm": "TESTDRUG",
        "routed_target_antigen": "FAKE",
        "chembl_id_resolved": True,
        "is_direction_only_source": False,
        "n_b_all_rna_up_lines": 1,
        "n_b_all_rna_down_lines": 0,
        "n_b_all_rna_up_n_ge3": 1,
        "n_independent_rna_up_datasets_v2": 1,
        "n_independent_rna_down_datasets_v2": 0,
        "collateral_risk_score": 0.0,
        "collateral_risk_class": "NOT_IN_PHASE14_RISK_TABLE",
        "same_dataset_b_cell_down": False,
        "same_dataset_cd33_down": False,
        "per_line_rna_summary": "KOPN-8:RNA_UP(n=4)",
        "safety_state": "RISK_DATA_MISSING",
        "stat_robustness": "DUAL_PAIRED_AND_WELCH_FDR_LT_0_05",
        "primary_effect_abs_log2": 1.5,
        "max_global_de_storm_pct": 5.0,
        "moa_present": False,
        "best_human_pchembl": 10.0,
        "uncertainty_flags": "",
        "cellgemma_weight": 0.0,
    }
    scored_fc = score_v2_row(rec, optimistic_missing_data=False)
    scored_opt = score_v2_row(rec, optimistic_missing_data=True)
    assert scored_fc["eff_safety_penalty"] > 0.0
    assert scored_fc["eff_collateral_penalty"] > 0.0
    assert scored_fc["v2_score"] < scored_opt["v2_score"]

    # Non-zero cellgemma_weight MUST raise ValueError
    bad = dict(rec, cellgemma_weight=0.05)
    with pytest.raises(ValueError, match="cellgemma_weight"):
        score_v2_row(bad)


def test_deduplication_and_tie_flags() -> None:
    sample = pd.DataFrame([
        {
            "hypothesis_id": "INDIRECT::CHEMBL1::STAT1::CD19",
            "hypothesis_path_type": "INDIRECT_CHEMBL_TARGET_TO_ANTIGEN_HYPOTHESIS",
            "compound_name": "CompA",
            "compound_name_norm": "COMPA",
            "molecule_chembl_id": "CHEMBL1",
            "chembl_id_resolved": True,
            "linked_intermediate_target": "STAT1",
            "target_antigen": "CD19",
            "supporting_rna_datasets": "",
            "per_line_rna_summary": "NO_BALL_DRUG_RNA_TESTED",
            "n_b_all_rna_up_lines": 0,
            "n_b_all_rna_down_lines": 0,
            "n_b_all_rna_up_n_ge3": 0,
            "is_direction_only_source": False,
            "best_human_pchembl": 9.0,
            "mechanisms_of_action": "NOT_LISTED_IN_CHEMBL",
            "collateral_risk_score": 0.0,
            "collateral_risk_class": "NOT_TESTED_IN_BALL_RNA",
            "same_dataset_cd19_or_cd22_down": False,
            "uncertainty_flags": "",
        },
        {
            "hypothesis_id": "INDIRECT::CHEMBL1::STAT1::CD19_DUP",
            "hypothesis_path_type": "INDIRECT_CHEMBL_TARGET_TO_ANTIGEN_HYPOTHESIS",
            "compound_name": "CompA",
            "compound_name_norm": "COMPA",
            "molecule_chembl_id": "CHEMBL1",
            "chembl_id_resolved": True,
            "linked_intermediate_target": "STAT1",
            "target_antigen": "CD19",
            "supporting_rna_datasets": "",
            "per_line_rna_summary": "NO_BALL_DRUG_RNA_TESTED",
            "n_b_all_rna_up_lines": 0,
            "n_b_all_rna_down_lines": 0,
            "n_b_all_rna_up_n_ge3": 0,
            "is_direction_only_source": False,
            "best_human_pchembl": 9.0,
            "mechanisms_of_action": "NOT_LISTED_IN_CHEMBL",
            "collateral_risk_score": 0.0,
            "collateral_risk_class": "NOT_TESTED_IN_BALL_RNA",
            "same_dataset_cd19_or_cd22_down": False,
            "uncertainty_flags": "",
        },
    ])
    hyp_v2, log_df = deduplicate_and_reroute_hypotheses(sample)
    assert len(hyp_v2) == 1
    assert int(hyp_v2.iloc[0]["n_source_records_merged"]) == 2
    assert hyp_v2.iloc[0]["routed_target_antigen"] == UNMAPPED_INDIRECT_BUCKET
    assert "DEDUPLICATED_INDIRECT_DUPLICATE" in set(log_df["action"])
    _, _, u = score_and_rank_v2(hyp_v2)
    assert len(u) == 1


def test_independent_public_and_patient_datasets_integrity() -> None:
    pub = pd.read_csv(P46_DIR / "phase46_47_public_drug_rna_validation.csv")
    assert {"GSE26790", "GSE297397", "GSE215385"}.issubset(set(pub["dataset_id"]))
    assert (pub["surface_protein_status"] == "NOT_EXPERIMENTALLY_MEASURED").all()
    # Non-B-ALL MOLT-4 must stay flagged is_b_all == False
    molt = pub[pub["canonical_cell_line"] == "MOLT-4"]
    assert not molt.empty and (molt["is_b_all"] == False).all()  # noqa: E712

    pat = pd.read_csv(P46_DIR / "phase46_47_patient_cohorts_validation.csv")
    assert {"GSE222685", "GSE73578", "GSE153670", "GSE309375"}.issubset(set(pat["dataset_id"]))
    g222 = pat[pat["dataset_id"] == "GSE222685"]
    assert (g222["n_group_a"] == 12).all() and (g222["n_group_b"] == 12).all()
    g73 = pat[(pat["dataset_id"] == "GSE73578") & (pat["target_gene"] == "MS4A1")]
    assert len(g73) == 2 and (g73["evidence_label"] == "RNA_UP").all()
    # GSE309375 must stay descriptive (no confounded p-value)
    g309 = pat[pat["dataset_id"] == "GSE309375"]
    assert g309["p_primary"].isna().all()


def test_combinations_and_dose_response_math_and_invalid_inputs() -> None:
    bl = compute_bliss_excess(0.3, 0.4, 0.7)
    assert bl["bliss_expected"] == pytest.approx(0.58)
    assert bl["bliss_excess"] == pytest.approx(0.12)
    hsa = compute_hsa_excess(0.3, 0.4, 0.7)
    assert hsa["hsa_excess"] == pytest.approx(0.3)
    lo = compute_loewe_ci(1.0, 2.0, 4.0, 4.0)
    assert lo["loewe_ci"] == pytest.approx(0.75)
    inter = compute_additive_log2fc_interaction(1.0, 0.5, 2.0)
    assert inter["interaction_call"] == "RNA_GREATER_THAN_ADDITIVE_PROVISIONAL"

    mat = np.array([[0.0, 0.2, 0.4], [0.3, 0.55, 0.72]])
    zd = compute_zip_delta_matrix([0.0, 1.0], [0.0, 1.0, 5.0], mat)
    assert zd["mean_zip_delta"] > 0.0

    # Invalid input rejections
    with pytest.raises(ValueError):
        compute_bliss_excess(1.2, 0.2, 0.5)
    with pytest.raises(ValueError):
        compute_loewe_ci(1.0, 1.0, 0.0, 2.0)
    with pytest.raises(ValueError):
        compute_zip_delta_matrix([0.0, 1.0], [0.0, 1.0], np.array([[0.0, 0.5], [0.5, 1.5]]))

    # Hill 4PL fit & <4-dose rejection
    x = [0.1, 1.0, 10.0, 100.0, 1000.0]
    y = [0.05, 0.12, 0.50, 0.88, 0.95]
    fit = fit_hill_dose_response(x, y)
    assert fit["fit_converged"] is True and 5.0 <= fit["ec50"] <= 20.0 and fit["r_squared"] > 0.98
    bad_fit = fit_hill_dose_response([0.0, 5.0, 50.0], [0.0, 0.3, 0.8])
    assert bad_fit["fit_converged"] is False


def test_phase46_47_dashboard_apptest_and_filters() -> None:
    bundle = load_phase46_47_bundle()
    assert bundle.is_ready and bundle.missing == []
    filt = filter_v2_df(bundle.v2_queue, antigens=["MS4A1"], drug_query="Panobinostat")
    assert len(filt) == 1 and filt.iloc[0]["go_no_go_decision"] == "CONDITIONAL_GO"

    at_app = AppTest.from_file(str(ROOT / "app.py"), default_timeout=30)
    at_app.run()
    assert not at_app.exception, at_app.exception

    at = AppTest.from_file(str(ROOT / "dashboard" / "pages" / "phase46_47_corrected_discovery_page.py"), default_timeout=30)
    at.run()
    assert not at.exception, at.exception
    assert len(at.tabs) == 10
    next(m for m in at.multiselect if m.key == "p46_ags").set_value(["MS4A1", "CD22"])
    next(t for t in at.text_input if t.key == "p46_drug_q").set_value("Panobinostat")
    at.run()
    assert not at.exception, at.exception
