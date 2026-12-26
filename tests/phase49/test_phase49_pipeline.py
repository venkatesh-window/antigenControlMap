"""Phase 49 unit, scientific-safeguard, manifest, figure & Streamlit AppTest suite."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from src.pipeline.phase49.dataset_discovery import sha256_file
from src.pipeline.phase49.hdac_validation import expression_binned_permutation_spearman
from src.pipeline.phase49.robustness_and_decisions import (
    assign_phase49_evidence_level,
    compute_random_effects_heterogeneity,
    evaluate_phase49_candidate_decision,
)
from src.pipeline.phase49.surface_dose_cart_safety import (
    validate_cytokine_table,
    validate_phase49_real_upload,
    validate_washout_durability_table,
)

REPO_ROOT = Path(__file__).resolve().parents[2]
P49_DIR = REPO_ROOT / "reports" / "phase49"


def test_phase49_summary_and_all_qc_checks_pass() -> None:
    sj = P49_DIR / "phase49_summary.json"
    assert sj.exists(), "Run python -m src.pipeline.phase49.run_phase49 first"
    s = json.loads(sj.read_text(encoding="utf-8"))
    assert s["all_qc_passed"] is True, s["qc_checks"]
    assert s["qc_passed"] == s["qc_total"]
    assert s["cellgemma_weight"] == 0.0
    assert s["phase29_p46_p48_frozen_modified"] is False
    assert s["historical_manifests"]["bad"] == 0
    assert s["historical_manifests"]["missing"] == 0
    assert s["raw_download_verification"]["total_bad"] == 0
    assert s["raw_download_verification"]["total_missing"] == 0


def test_phase49_manifest_sha256_integrity() -> None:
    mf = json.loads((P49_DIR / "phase49_manifest.json").read_text(encoding="utf-8"))
    assert mf["n_artifacts"] >= 25
    for ent in mf["artifacts"]:
        fp = REPO_ROOT / ent["path"]
        assert fp.exists(), f"Missing artifact: {ent['path']}"
        assert fp.stat().st_size == ent["bytes"]
        assert sha256_file(fp) == ent["sha256"]


def test_phase49_figures_exist_and_non_empty() -> None:
    fig_dir = P49_DIR / "figures"
    expected = [
        "fig1_hdaci_class_comparison_heatmap.png",
        "fig2_entinostat_arid5b_romidepsin_concordance.png",
        "fig3_gse73578_patient_gc_trajectories.png",
        "fig4_gse153697_hash_escape_dropout_caveat.png",
        "fig5_panobinostat_ms4a1_probeset_forest.png",
        "fig6_expanded_10antigen_safety_rna.png",
    ]
    for fn in expected:
        fp = fig_dir / fn
        assert fp.exists() and fp.stat().st_size > 10_000, f"Figure missing or tiny: {fn}"


def test_phase49_expression_binned_permutation_null() -> None:
    rng = np.random.default_rng(7)
    base = np.linspace(1.0, 10.0, 400)
    # Null case: independent noise
    x_null = rng.normal(0.0, 1.0, 400)
    y_null = rng.normal(0.0, 1.0, 400)
    r_null = expression_binned_permutation_spearman(x_null, y_null, base, n_bins=8, n_perm=120, seed=7)
    assert abs(r_null["spearman_rho"]) < 0.25
    assert r_null["perm_p_two_sided"] > 0.01
    # Strong signal case
    y_sig = 0.8 * x_null + rng.normal(0.0, 0.3, 400)
    r_sig = expression_binned_permutation_spearman(x_null, y_sig, base, n_bins=8, n_perm=120, seed=7)
    assert r_sig["spearman_rho"] > 0.8
    assert r_sig["perm_p_two_sided"] < 0.02


def test_phase49_l0_l7_rules_and_missing_safety_unresolved() -> None:
    # RNA-only cannot reach L4+
    assert assign_phase49_evidence_level(
        has_computational_or_db=True,
        has_reproducible_public_rna=True,
        has_independent_rna_replication=True,
        has_independent_patient_or_pdx_support=True,
        has_post_tx_surface_protein=False,
        has_durable_post_washout_surface=True,
        has_improved_cart_functional=True,
        has_independent_exp_replication=True,
    ) == "L3"

    dec = evaluate_phase49_candidate_decision({
        "candidate_id": "TEST::DRUG::AG",
        "drug": "TestDrug",
        "target_antigen": "CD22",
        "dataset": "DS1",
        "model": "NALM6",
        "treatment_condition": "10 nM",
        "replicate_count": "n=3",
        "rna_effect_log2": 1.2,
        "statistical_significance": "q=0.01",
        "reproducible_public_rna": True,
        "primary_rna_significant": True,
        "single_line_dependence": True,
        "safety_status": "UNRESOLVED_MISSING_SAFETY",
    })
    assert dec["evidence_level_code"] == "L1"
    assert dec["qualifies_as_experimental_success"] is False
    assert "UNRESOLVED_MISSING_SAFETY_NEVER_SAFE" in dec["warning_flags"]
    assert "SINGLE_LINE_DEPENDENCE_WARNING" in dec["warning_flags"]
    assert "RNA_ONLY_NO_POST_TX_SURFACE_PROTEIN" in dec["warning_flags"]

    # Non-zero CellGemma weight must raise ValueError
    with pytest.raises(ValueError, match="CellGemma weight must remain 0.0"):
        evaluate_phase49_candidate_decision({
            "candidate_id": "BAD", "drug": "X", "target_antigen": "CD19",
            "dataset": "D", "model": "M", "treatment_condition": "T",
            "replicate_count": "3", "statistical_significance": "q=1",
            "cellgemma_weight": 0.1,
        })


def test_phase49_heterogeneity_never_reports_pooled_estimate() -> None:
    h = compute_random_effects_heterogeneity([2.8, 0.1, -0.2, 0.3], [0.2, 0.2, 0.2, 0.2])
    assert h["k_studies"] == 4
    assert h["i2_pct"] > 90.0
    assert h["pooled_estimate_reported"] is False


def test_phase49_scientific_outputs_anti_pseudoreplication_and_separation() -> None:
    dec = pd.read_csv(P49_DIR / "phase49_l0_l7_go_hold_nogo_decisions.csv")
    assert not dec["evidence_level_code"].isin(["L4", "L5", "L6", "L7"]).any()
    assert (dec["cellgemma_weight"] == 0.0).all()
    assert (~dec["surface_restoration_proven"]).all()
    assert (~dec["functional_restoration_proven"]).all()

    g138 = pd.read_csv(P49_DIR / "phase49_gse138177_mllr_hdaci_exploratory.csv")
    assert not g138.empty
    assert (g138["n_bio_reps_per_arm"] == 1).all()
    assert g138["p_value"].isna().all()

    sc_co = pd.read_csv(P49_DIR / "phase49_gse153697_coexpression_escape.csv")
    assert "FACS_HASH_POPULATION" in set(sc_co["grouping_type"])
    assert "T1-CD19pos" in set(sc_co["group_name"])
    assert "T2-CD19neg" in set(sc_co["group_name"])
    assert (sc_co["patient_count"] == 1).all()

    five = pd.read_csv(P49_DIR / "phase49_five_tier_antigen_matrix.csv")
    assert len(five) == 50
    assert (~five["counts_as_surface_restoration"]).all()
    assert (five[five["evidence_category"].isin(["D_POST_TREATMENT_SURFACE_PROTEIN", "E_DURABLE_POST_WASHOUT_SURFACE_PROTEIN"])]["status"] == "NOT_EXPERIMENTALLY_MEASURED").all()

    ab = pd.read_csv(P49_DIR / "phase49_gse302493_abseq_baseline.csv")
    if not ab.empty:
        assert (~ab["is_post_treatment_surface"]).all()
        assert {"CD19", "CD22", "CD33", "CD38", "CD81"}.issubset(set(ab["gene_symbol"]))

    # Verify GSE234091 expressed-gene DE filter fixed zero inflation
    rom_s = json.loads((P49_DIR / "phase49_summary.json").read_text(encoding="utf-8"))["romidepsin_summary"]
    assert rom_s["n_expressed_fpkm_ge1"] > 5000
    assert rom_s["n6_wt_de_pct_fpkm_ge1"] > 0.0


def test_phase49_washout_cytokine_and_synthetic_rejection() -> None:
    wdf = pd.DataFrame([
        {"cell_line": "NALM6", "drug": "Entinostat", "dose_nm": 500, "treatment_h": 24, "washout_h": 48, "bio_replicate": 1, "target_antigen": "CD22", "baseline_mesf": 1000, "post_tx_mesf": 2500, "post_washout_mesf": 2200, "viability_pct": 85.0},
        {"cell_line": "NALM6", "drug": "Entinostat", "dose_nm": 500, "treatment_h": 24, "washout_h": 12, "bio_replicate": 2, "target_antigen": "CD22", "baseline_mesf": 1000, "post_tx_mesf": 2500, "post_washout_mesf": 2000, "viability_pct": 55.0},
    ])
    wres = validate_washout_durability_table(wdf)
    assert wres["valid"] is False
    assert wres["n_rows"] == 2  # failed sample retained, never silently dropped!
    assert wres["n_retained_failed"] == 1
    assert wres["qc_rows"].loc[0, "washout_retention_pct"] == 80.0

    cdf = pd.DataFrame([
        {"donor_id": "D1", "cell_line": "NALM6", "condition": "Entino", "effector_type": "CART", "et_ratio": "1:1", "time_h": 24, "cytokine": "IFNg", "concentration_pg_ml": 50.0, "lloq_pg_ml": 100.0, "bio_replicate": 1},
    ])
    cres = validate_cytokine_table(cdf)
    assert cres["valid"] is True
    assert cres["qc_rows"].loc[0, "qc_flags"] == "BELOW_LLOQ_RETAINED"

    # Synthetic watermark rejected inside REAL_EXPERIMENTAL_DATA
    bad_syn = validate_phase49_real_upload(b"SYNTHETIC TEST FIXTURE - NOT EXPERIMENTAL DATA\ncol1\n1\n", "flow.csv", "surface_flow")
    assert bad_syn["valid"] is False
    assert bad_syn["rejected_reason"] == "SYNTHETIC_DATA_REJECTED_IN_REAL_DIR"

    bad_fn = validate_phase49_real_upload(b"a,b\n1,2\n", "mock_data_flow.csv", "surface_flow")
    assert bad_fn["valid"] is False
    assert bad_fn["rejected_reason"] == "SYNTHETIC_DATA_REJECTED_IN_REAL_DIR"


def test_phase49_dashboard_apptest_all_three_modes() -> None:
    from streamlit.testing.v1 import AppTest

    page = REPO_ROOT / "dashboard" / "pages" / "phase46_47_corrected_discovery_page.py"
    # Default: Phase 46-47 (10 tabs)
    at = AppTest.from_file(str(page), default_timeout=30).run()
    assert not at.exception
    assert len(at.tabs) == 10

    # Phase 48 (6 tabs)
    at.radio(key="p46_p48_mode").set_value("Phase 48 Extended Validation (6 Tabs)").run()
    assert not at.exception
    assert len(at.tabs) == 6

    # Phase 49 (10 tabs)
    at.radio(key="p46_p48_mode").set_value("Phase 49 Patient, Escape & Evidence (10 Tabs)").run()
    assert not at.exception
    assert len(at.tabs) == 10
