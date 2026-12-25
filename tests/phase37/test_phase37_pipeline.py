"""Comprehensive Phase 37 tests using strictly isolated SYNTHETIC_TEST_FIXTURE packages."""

from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

import pandas as pd
import pytest
from statsmodels.stats.multitest import multipletests

from src.pipeline.phase37 import (
    IngestionError,
    ingest_experimental_package,
    load_phase37_dashboard_state,
    run_phase37_pipeline,
)
from tests.phase37.fixture_builder import write_synthetic_package

ROOT = Path(__file__).resolve().parents[2]


def _dir_hashes(folder: Path) -> dict[str, str]:
    return {
        fp.name: hashlib.sha256(fp.read_bytes()).hexdigest()
        for fp in sorted(folder.iterdir())
        if fp.is_file()
    }


def test_valid_ingestion_success_outcome_and_raw_immutability(tmp_path: Path) -> None:
    in_dir = tmp_path / "in_success"
    out_dir = tmp_path / "out_success"
    write_synthetic_package(in_dir, scenario="success", n_pairs=4, include_cart=True)
    before = _dir_hashes(in_dir)

    res = run_phase37_pipeline(in_dir, out_dir, data_provenance_class="SYNTHETIC_TEST_FIXTURE")
    after = _dir_hashes(in_dir)
    assert before == after, "Raw input directory was mutated!"
    assert res["ingestion_status"] == "VALID"
    assert res["sha256_verified"] is True
    assert res["is_real_experimental_data"] is False
    assert res["data_provenance_class"] == "SYNTHETIC_TEST_FIXTURE"
    assert res["phase29_scores_modified"] is False

    outcomes = {r["target_antigen"]: r for r in res["outcomes"]}
    assert outcomes["CD22"]["final_outcome"] == "SUCCESS"
    assert outcomes["MS4A1"]["final_outcome"] == "SUCCESS"
    assert outcomes["CD22"]["phase36_detailed_label"] == "FUNCTIONALLY_VALIDATED_CART_SENSITIZATION_IN_VITRO"
    assert outcomes["CD22"]["tier_a_rna_status"] == "PASS"
    assert outcomes["CD22"]["tier_b_surface_status"] == "PASS"
    assert outcomes["CD22"]["tier_c_health_status"] == "PASS"
    assert outcomes["CD22"]["tier_d_cart_status"] == "PASS"

    # Output artifacts + manifest + figures exist and verify
    for fname in (
        "phase37_results.json",
        "phase37_rna_stats.csv",
        "phase37_surface_stats.csv",
        "phase37_cell_health_summary.csv",
        "phase37_cart_stats.csv",
        "phase37_qc_summary.json",
        "phase37_excluded_samples_audit.csv",
        "phase37_hypothesis_evidence.csv",
        "phase37_outcomes_report.md",
        "phase37_statistical_methods.md",
        "phase37_run_manifest.json",
        "figures/fig1_rna_log2fc.png",
        "figures/fig2_surface_mesf_and_pctpos.png",
        "figures/fig3_cell_health_viability.png",
        "figures/fig4_cart_cytotoxicity_et.png",
    ):
        assert (out_dir / fname).exists(), f"Missing output: {fname}"

    man = json.loads((out_dir / "phase37_run_manifest.json").read_text(encoding="utf-8"))
    assert man["data_provenance_class"] == "SYNTHETIC_TEST_FIXTURE"
    for item in man["generated_files"]:
        fp = out_dir / item["path"]
        assert hashlib.sha256(fp.read_bytes()).hexdigest() == item["sha256"]

    # Confirm explicit synthetic labeling in Markdown reports
    md_out = (out_dir / "phase37_outcomes_report.md").read_text(encoding="utf-8")
    assert "SYNTHETIC TEST FIXTURE" in md_out


def test_ingestion_rejects_missing_columns_bad_ids_duplicates_hash_mismatch_and_missing_groups(tmp_path: Path) -> None:
    # 1. Missing mandatory column
    d1 = tmp_path / "missing_col"
    write_synthetic_package(d1, scenario="success")
    (d1 / "sha256sums.txt").unlink()
    df_rna = pd.read_csv(d1 / "rna_rtqpcr_results.csv").drop(columns=["delta_cq"])
    df_rna.to_csv(d1 / "rna_rtqpcr_results.csv", index=False)
    with pytest.raises(IngestionError) as e1:
        ingest_experimental_package(d1, data_provenance_class="SYNTHETIC_TEST_FIXTURE")
    assert "delta_cq" in str(e1.value)

    # 2. Hash mismatch specifically
    d2 = tmp_path / "bad_hash"
    write_synthetic_package(d2, scenario="success")
    (d2 / "cell_health_results.csv").write_text(
        (d2 / "cell_health_results.csv").read_text(encoding="utf-8") + "\n",
        encoding="utf-8",
    )
    with pytest.raises(IngestionError) as e2:
        ingest_experimental_package(d2, data_provenance_class="SYNTHETIC_TEST_FIXTURE")
    assert "SHA-256 mismatch" in str(e2.value)

    # 3. Incorrect foreign-key sample_id
    d3 = tmp_path / "bad_fk"
    write_synthetic_package(d3, scenario="success")
    (d3 / "sha256sums.txt").unlink()
    df_f = pd.read_csv(d3 / "surface_flow_results.csv")
    df_f.loc[0, "sample_id"] = "UNKNOWN_SAMPLE_999"
    df_f.to_csv(d3 / "surface_flow_results.csv", index=False)
    with pytest.raises(IngestionError) as e3:
        ingest_experimental_package(d3, data_provenance_class="SYNTHETIC_TEST_FIXTURE")
    assert "UNKNOWN_SAMPLE_999" in str(e3.value)

    # 4. Duplicate primary-key record
    d4 = tmp_path / "dup"
    write_synthetic_package(d4, scenario="success")
    (d4 / "sha256sums.txt").unlink()
    df_ch = pd.read_csv(d4 / "cell_health_results.csv")
    pd.concat([df_ch, df_ch.iloc[[0]]], ignore_index=True).to_csv(d4 / "cell_health_results.csv", index=False)
    with pytest.raises(IngestionError) as e4:
        ingest_experimental_package(d4, data_provenance_class="SYNTHETIC_TEST_FIXTURE")
    assert "duplicate record" in str(e4.value).lower()

    # 5. Missing VEHICLE control group
    d5 = tmp_path / "missing_group"
    write_synthetic_package(d5, scenario="success", include_cart=False)
    (d5 / "sha256sums.txt").unlink()
    df_t = pd.read_csv(d5 / "sample_tracking_log.csv")
    df_t = df_t[df_t["condition"] != "VEH-DMSO"]
    df_t.to_csv(d5 / "sample_tracking_log.csv", index=False)
    with pytest.raises(IngestionError) as e5:
        ingest_experimental_package(d5, data_provenance_class="SYNTHETIC_TEST_FIXTURE")
    assert "VEHICLE" in str(e5.value)


def test_qc_exclusions_missing_mesf_and_tech_rep_collapse(tmp_path: Path) -> None:
    in_dir = tmp_path / "in_qc"
    out_dir = tmp_path / "out_qc"
    write_synthetic_package(
        in_dir,
        scenario="surface_only_no_cart",
        n_pairs=4,
        include_cart=False,
        include_qc_defects=True,
        missing_mesf_cal=True,
    )
    res = run_phase37_pipeline(in_dir, out_dir, data_provenance_class="SYNTHETIC_TEST_FIXTURE")
    audit = pd.read_csv(out_dir / "phase37_excluded_samples_audit.csv")
    reasons = set(audit["exclusion_reason"].astype(str))
    assert any("RNA_UNDETERMINED_OR_MISSING_CQ" in r for r in reasons)
    assert any("RNA_TECH_REP_SD_GT_0.3" in r for r in reasons)
    assert any("FLOW_LIVE_EVENTS_LT_10000" in r for r in reasons)
    assert any("FLOW_CONTROL_FAILED_AB_POS_CONTROL_PASS" in r for r in reasons)

    # Missing MESF calibration must NEVER be treated as zero
    surf = pd.read_csv(out_dir / "phase37_surface_stats.csv")
    assert (surf["mesf_calibration_status"] == "MISSING_CALIBRATION_NOT_ZERO").all()
    assert surf["mesf_log2fc"].isna().all()

    # Technical reps must never inflate biological replicate count
    rna = pd.read_csv(out_dir / "phase37_rna_stats.csv")
    cd22_rna = rna[rna["target_gene"] == "CD22"].iloc[0]
    assert int(cd22_rna["n_genuine_pairs"]) == 4

    # Missing optional CAR-T file cannot yield SUCCESS
    outcomes = {r["target_antigen"]: r for r in res["outcomes"]}
    assert outcomes["CD22"]["final_outcome"] == "PARTIAL_SUCCESS"
    assert outcomes["CD22"]["tier_d_cart_status"] == "NOT_PROVIDED"


def test_all_four_outcomes_and_statistical_test_selection(tmp_path: Path) -> None:
    # A. RNA-only -> PARTIAL_SUCCESS (NEVER SUCCESS!)
    write_synthetic_package(tmp_path / "in_rna_only", scenario="rna_only", n_pairs=4, include_cart=False)
    r_rna = run_phase37_pipeline(
        tmp_path / "in_rna_only",
        tmp_path / "out_rna_only",
        data_provenance_class="SYNTHETIC_TEST_FIXTURE",
    )
    oc_rna = {r["target_antigen"]: r for r in r_rna["outcomes"]}
    assert oc_rna["CD22"]["tier_a_rna_status"] == "PASS"
    assert oc_rna["CD22"]["tier_b_surface_status"] == "FAIL"
    assert oc_rna["CD22"]["final_outcome"] == "PARTIAL_SUCCESS"
    assert oc_rna["CD22"]["phase36_detailed_label"] == "RNA_ONLY_EFFECT_NOT_SURFACE_RESTORED"

    # B. Adequately powered n=4 failure -> FAILURE
    write_synthetic_package(tmp_path / "in_fail", scenario="failure", n_pairs=4, include_cart=False)
    r_fail = run_phase37_pipeline(tmp_path / "in_fail", tmp_path / "out_fail", data_provenance_class="SYNTHETIC_TEST_FIXTURE")
    oc_fail = {r["target_antigen"]: r for r in r_fail["outcomes"]}
    assert oc_fail["CD22"]["final_outcome"] == "FAILURE"
    assert oc_fail["MS4A1"]["final_outcome"] == "FAILURE"

    # C. Low viability (<70%) -> INSUFFICIENT_DATA (toxicity-confounded)
    write_synthetic_package(tmp_path / "in_tox", scenario="success", n_pairs=4, low_viability=True)
    r_tox = run_phase37_pipeline(tmp_path / "in_tox", tmp_path / "out_tox", data_provenance_class="SYNTHETIC_TEST_FIXTURE")
    oc_tox = {r["target_antigen"]: r for r in r_tox["outcomes"]}
    assert oc_tox["CD22"]["tier_c_health_status"] == "FAIL"
    assert oc_tox["CD22"]["final_outcome"] == "INSUFFICIENT_DATA"
    assert oc_tox["CD22"]["phase36_detailed_label"] == "INCONCLUSIVE_TOXICITY_CONFOUNDED"

    # D. Insufficient sample size (n=2) -> INSUFFICIENT_DATA & no fabricated p-values
    write_synthetic_package(tmp_path / "in_n2", scenario="success", n_pairs=2, include_cart=False)
    r_n2 = run_phase37_pipeline(tmp_path / "in_n2", tmp_path / "out_n2", data_provenance_class="SYNTHETIC_TEST_FIXTURE")
    rna_n2 = pd.read_csv(tmp_path / "out_n2" / "phase37_rna_stats.csv")
    assert (rna_n2["primary_test"] == "INSUFFICIENT_SAMPLE_SIZE").all()
    assert rna_n2["p_primary"].isna().all()
    assert {r["final_outcome"] for r in r_n2["outcomes"]} == {"INSUFFICIENT_DATA"}

    # E. Unpaired design -> Welch's t-test selected (NEVER paired t-test!)
    write_synthetic_package(tmp_path / "in_unp", scenario="surface_only_no_cart", n_pairs=4, genuine_pairing=False, include_cart=False)
    run_phase37_pipeline(tmp_path / "in_unp", tmp_path / "out_unp", data_provenance_class="SYNTHETIC_TEST_FIXTURE")
    rna_unp = pd.read_csv(tmp_path / "out_unp" / "phase37_rna_stats.csv")
    assert (rna_unp["primary_test"] == "welch_t_two_sided_unpaired").all()
    assert rna_unp["p_paired_t"].isna().all()

    # F. Verify BH-FDR and Holm match statsmodels directly on paired run
    rna_df = pd.read_csv(tmp_path / "out_rna_only" / "phase37_rna_stats.csv")
    _, exp_bh, _, _ = multipletests(rna_df["p_primary"].to_numpy(float), method="fdr_bh")
    assert all(abs(a - b) < 1e-12 for a, b in zip(rna_df["q_bh_fdr"], exp_bh))
    cop = rna_df[rna_df["target_gene"].isin(["CD22", "MS4A1"])]
    _, exp_holm, _, _ = multipletests(cop["p_primary"].to_numpy(float), method="holm")
    assert all(abs(a - b) < 1e-12 for a, b in zip(cop["p_holm_coprimary"], exp_holm))

    # G. Reproducibility across two runs (numerical equality of stats & outcomes)
    run_phase37_pipeline(tmp_path / "in_fail", tmp_path / "out_fail_2", data_provenance_class="SYNTHETIC_TEST_FIXTURE")
    s1 = (tmp_path / "out_fail" / "phase37_rna_stats.csv").read_text(encoding="utf-8")
    s2 = (tmp_path / "out_fail_2" / "phase37_rna_stats.csv").read_text(encoding="utf-8")
    assert s1 == s2


def test_collateral_drop_and_synthetic_guard_and_dashboard_block(tmp_path: Path) -> None:
    # Collateral CD33 surface loss prevents clean SUCCESS
    in_col = tmp_path / "in_col"
    out_col = tmp_path / "out_col"
    write_synthetic_package(in_col, scenario="success", n_pairs=4, collateral_cd33_drop=True)
    res_col = run_phase37_pipeline(in_col, out_col, data_provenance_class="SYNTHETIC_TEST_FIXTURE")
    cd22 = next(r for r in res_col["outcomes"] if r["target_antigen"] == "CD22")
    assert "COLLATERAL_CD33_SURFACE_LOSS" in cd22["collateral_flags"]
    assert cd22["final_outcome"] == "PARTIAL_SUCCESS"

    # Synthetic output guard blocks writing into real experimental directory
    with pytest.raises(IngestionError):
        run_phase37_pipeline(in_col, ROOT / "data" / "experimental", data_provenance_class="SYNTHETIC_TEST_FIXTURE")

    # Dashboard loader reports AWAITING_REAL_EXPERIMENTAL_DATA when absent
    st_empty = load_phase37_dashboard_state(reports_dir=tmp_path / "no_reports")
    assert st_empty["status"] == "AWAITING_REAL_EXPERIMENTAL_DATA"
    assert st_empty["is_real_experimental_data"] is False

    # Dashboard loader blocks SYNTHETIC_TEST_FIXTURE from ever displaying as real data
    fake_dir = tmp_path / "rep" / "phase37" / "runtime_real_run"
    fake_dir.mkdir(parents=True)
    (fake_dir / "phase37_results.json").write_text(
        json.dumps({"data_provenance_class": "SYNTHETIC_TEST_FIXTURE"}), encoding="utf-8"
    )
    st_blocked = load_phase37_dashboard_state(reports_dir=tmp_path / "rep")
    assert st_blocked["status"] == "BLOCKED_NON_REAL_DATA"
    assert st_blocked["payload"] is None


def test_dashboard_tab_and_no_windows_paths_and_phase29_frozen() -> None:
    from streamlit.testing.v1 import AppTest

    at = AppTest.from_file(str(ROOT / "dashboard/pages/phase29_drug_prioritization_page.py"), default_timeout=30)
    at.run()
    assert not at.exception, f"AppTest raised: {at.exception}"
    tab_labels = [t.label for t in at.tabs]
    assert any("Phase 37 Experimental Validation" in lbl for lbl in tab_labels)
    metric_vals = [m.value for m in at.metric]
    for expected in ("296", "268", "224", "70", "AWAITING_REAL_EXPERIMENTAL_DATA", "NONE_SUPPLIED"):
        assert expected in metric_vals, f"Missing dashboard metric: {expected}"

    # Zero hardcoded Windows paths in Phase 37 source code
    for fp in sorted((ROOT / "src" / "pipeline" / "phase37").glob("*.py")):
        assert re.search(r"[A-Za-z]:\\Users\\", fp.read_text(encoding="utf-8")) is None

    # Verify frozen Phase 29 scores unchanged
    prio = pd.read_csv(ROOT / "reports/phase29/phase29_candidate_prioritization.csv")
    assert float(prio.loc[prio["hypothesis_id"] == "DIRECT::PANOBINOSTAT::CD22", "conservative_score_0_to_0_70"].iloc[0]) == 0.355
    assert float(prio.loc[prio["hypothesis_id"] == "DIRECT::PANOBINOSTAT::MS4A1", "conservative_score_0_to_0_70"].iloc[0]) == 0.355
    assert float(prio.loc[prio["hypothesis_id"] == "DIRECT::DEXAMETHASONE::CD33", "conservative_score_0_to_0_70"].iloc[0]) == 0.12
    assert (prio["cellgemma_weight"].astype(float) == 0.0).all()
