"""Tests for Phase 32 unified Phase 29 Drug Prioritization Explorer."""

from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

import pandas as pd

from src.visualization.phase29_views import (
    CORE5_ANTIGENS,
    EXPECTED_PHASE29_COUNTS,
    available_risk_statuses,
    build_candidate_evidence_detail,
    build_markdown_export,
    compute_phase29_summary,
    filter_prioritization_df,
    filter_watchlist_df,
    format_ranking_export_df,
    load_phase29_bundle,
)

ROOT = Path(__file__).resolve().parents[2]


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def test_load_authoritative_csvs_and_live_summary_invariants() -> None:
    bundle = load_phase29_bundle()
    assert bundle.is_ready
    assert bundle.missing_required == []
    assert bundle.errors == []

    summary = compute_phase29_summary(bundle)
    assert summary["matches_expected_invariants"], summary["discrepancies"]
    for key, exp in EXPECTED_PHASE29_COUNTS.items():
        assert summary[key] == exp, f"{key}: {summary[key]} != {exp}"
    assert summary["max_cellgemma_weight"] == 0.0
    assert summary["queue_watchlist_id_overlap"] == 0
    assert summary["post_treatment_surface_statuses"] == ["NOT_EXPERIMENTALLY_MEASURED"]


def test_antigen_drug_tier_evidence_and_risk_filtering() -> None:
    bundle = load_phase29_bundle()
    assert bundle.prioritization is not None

    # Antigen filtering across all Core-5 targets
    for ag in CORE5_ANTIGENS:
        sub = filter_prioritization_df(bundle.prioritization, antigens=[ag])
        assert not sub.empty and set(sub["target_antigen"].unique()) == {ag}
    assert filter_prioritization_df(bundle.prioritization, antigens=[]).empty

    # Drug-name & ChEMBL ID search
    pano = filter_prioritization_df(bundle.prioritization, drug_query="panobinostat")
    assert not pano.empty and set(pano["molecule_chembl_id"].unique()) == {"CHEMBL483254"}
    dex_id = filter_prioritization_df(bundle.prioritization, drug_query="CHEMBL384467")
    assert not dex_id.empty and set(dex_id["compound_name"].unique()) == {"Dexamethasone"}
    assert filter_prioritization_df(bundle.prioritization, drug_query="__nonexistent_compound__").empty

    # Confidence tier filtering
    mod = filter_prioritization_df(bundle.prioritization, confidence_tiers=["MODERATE"])
    assert len(mod) == 2
    assert set(mod["hypothesis_id"]) == {
        "DIRECT::PANOBINOSTAT::CD22",
        "DIRECT::PANOBINOSTAT::MS4A1",
    }
    assert filter_prioritization_df(bundle.prioritization, confidence_tiers=["HIGH"]).empty

    # Evidence-type filtering
    direct = filter_prioritization_df(bundle.prioritization, evidence_types=["DIRECT_DRUG_TO_ANTIGEN_RNA"])
    indirect = filter_prioritization_df(
        bundle.prioritization, evidence_types=["INDIRECT_CHEMBL_TARGET_TO_ANTIGEN_HYPOTHESIS"]
    )
    assert len(direct) == 19
    assert len(indirect) == 266
    assert len(direct) + len(indirect) == 285

    # Risk status filtering
    risks = available_risk_statuses(bundle.prioritization)
    assert "NOT_IN_PHASE14_RISK_TABLE" in risks
    not_in_p14 = filter_prioritization_df(bundle.prioritization, risk_statuses=["NOT_IN_PHASE14_RISK_TABLE"])
    assert len(not_in_p14) == 3
    same_ds = filter_prioritization_df(bundle.prioritization, same_dataset_down_only=True)
    assert not same_ds.empty and (same_ds["same_dataset_cd19_or_cd22_down"].astype(str).str.lower() == "true").all()


def test_watchlist_strict_separation() -> None:
    bundle = load_phase29_bundle()
    assert bundle.prioritization is not None and bundle.watchlist is not None
    assert len(bundle.watchlist) == 11
    # Malt1-Mi2 must never enter prioritization queue
    assert "MALT1-MI2" not in set(bundle.prioritization["compound_name_norm"].astype(str))
    assert "MALT1-MI2" in set(bundle.watchlist["compound_name_norm"].astype(str))
    assert set(bundle.prioritization["hypothesis_id"]).isdisjoint(set(bundle.watchlist["hypothesis_id"]))

    wl_cd276 = filter_watchlist_df(bundle.watchlist, antigens=["CD276"])
    assert len(wl_cd276) == 4


def test_evidence_modality_separation_and_zero_cellgemma_weight() -> None:
    bundle = load_phase29_bundle()
    assert bundle.prioritization is not None

    # Direct candidate: Panobinostat -> CD22
    pano_cd22 = bundle.prioritization[bundle.prioritization["hypothesis_id"] == "DIRECT::PANOBINOSTAT::CD22"].iloc[0]
    d1 = build_candidate_evidence_detail(bundle, pano_cd22)
    assert d1["cellgemma_weight"] == 0.0
    assert d1["b_all_decoder_matched"] is False
    assert "NOT_EXPERIMENTALLY_MEASURED" in d1["experimental_validation_status"]
    assert not d1["rna_evidence"].empty
    assert float(d1["welch_fdr_kopn8"]) == 0.176
    assert set(d1["baseline_surface_protein"]["modality_platform"]).isdisjoint(
        set(d1["baseline_total_lysate_protein"]["modality_platform"])
    )
    assert "lcms_total_lysate_proteomics" in set(d1["baseline_total_lysate_protein"]["modality_platform"])
    assert "flow_cytometry_or_post_tx_abseq_missing" in set(d1["post_tx_or_unprocessed_protein"]["modality_platform"])

    # Indirect candidate: zero fabricated RNA attribution
    ind_row = bundle.prioritization[
        bundle.prioritization["hypothesis_path_type"] == "INDIRECT_CHEMBL_TARGET_TO_ANTIGEN_HYPOTHESIS"
    ].iloc[0]
    d2 = build_candidate_evidence_detail(bundle, ind_row)
    assert d2["rna_evidence"].empty
    assert "No direct B-ALL drug-treatment RNA" in d2["rna_note"]
    assert d2["cellgemma_weight"] == 0.0


def test_csv_and_markdown_export_correctness() -> None:
    bundle = load_phase29_bundle()
    assert bundle.prioritization is not None
    summary = compute_phase29_summary(bundle)

    filtered = filter_prioritization_df(bundle.prioritization, confidence_tiers=["MODERATE"])
    exp_df = format_ranking_export_df(filtered)
    assert len(exp_df) == 2
    assert "conservative_score_0_to_0_70" in exp_df.columns
    assert (exp_df["cellgemma_weight"].astype(float) == 0.0).all()

    md = build_markdown_export(
        filtered,
        filters_applied={"confidence_tiers": ["MODERATE"]},
        summary=summary,
        watchlist_count_visible=0,
    )
    for token in (
        "reports/phase29/phase29_candidate_prioritization.csv",
        "reports/phase29/phase29_adverse_and_unresolved_watchlist.csv",
        "NOT_EXPERIMENTALLY_MEASURED",
        "NOT_PERFORMED",
        "cellgemma_weight = 0.0",
        "Panobinostat",
        "CD22",
        "MS4A1",
        "0.355",
    ):
        assert token in md, f"Missing export token: {token}"


def test_missing_file_handling_graceful(tmp_path: Path) -> None:
    bundle = load_phase29_bundle(reports_dir=tmp_path)
    assert not bundle.is_ready
    assert len(bundle.missing_required) == 3
    summary = compute_phase29_summary(bundle)
    assert not summary["ready"]
    assert not summary["matches_expected_invariants"]


def test_phase29_scores_and_provenance_unchanged_and_no_windows_paths() -> None:
    bundle = load_phase29_bundle()
    assert bundle.prioritization is not None
    prio = bundle.prioritization

    p_cd22 = prio[prio["hypothesis_id"] == "DIRECT::PANOBINOSTAT::CD22"].iloc[0]
    p_ms4a1 = prio[prio["hypothesis_id"] == "DIRECT::PANOBINOSTAT::MS4A1"].iloc[0]
    d_cd33 = prio[prio["hypothesis_id"] == "DIRECT::DEXAMETHASONE::CD33"].iloc[0]
    assert p_cd22["confidence_tier"] == "MODERATE" and float(p_cd22["conservative_score_0_to_0_70"]) == 0.355
    assert p_ms4a1["confidence_tier"] == "MODERATE" and float(p_ms4a1["conservative_score_0_to_0_70"]) == 0.355
    assert d_cd33["confidence_tier"] == "LOW" and float(d_cd33["conservative_score_0_to_0_70"]) == 0.12

    # Confirm authoritative Phase 29 provenance manifest hashes remain untouched
    prov = json.loads((ROOT / "reports/phase29/phase29_provenance_report.json").read_text(encoding="utf-8"))
    for it in prov["generated_artifacts"]:
        fp = ROOT / it["path"]
        assert fp.exists() and fp.stat().st_size == it["bytes"] and _sha256(fp) == it["sha256"]

    # Confirm zero hardcoded Windows user paths in new Phase 32 source code
    for rel in ("src/visualization/phase29_views.py", "dashboard/pages/phase29_drug_prioritization_page.py"):
        txt = (ROOT / rel).read_text(encoding="utf-8")
        assert re.search(r"[A-Za-z]:\\Users\\", txt) is None, f"Hardcoded Windows path in {rel}"


def test_streamlit_apptest_smoke_renders_phase29_page() -> None:
    from streamlit.testing.v1 import AppTest

    at = AppTest.from_file(str(ROOT / "dashboard/pages/phase29_drug_prioritization_page.py"), default_timeout=30)
    at.run()
    assert not at.exception, f"Streamlit AppTest raised: {at.exception}"
    titles = [t.value for t in at.title]
    assert any("Phase 29 Drug Prioritization Explorer" in t for t in titles)
    metric_vals = [m.value for m in at.metric]
    assert "296" in metric_vals and "268" in metric_vals and "224" in metric_vals and "70" in metric_vals
