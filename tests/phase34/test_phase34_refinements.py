"""Tests for Phase 34 documentation fixes, Phase 32 dashboard refinements, and GSE302493 prep."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

from src.visualization.phase29_views import (
    COMPACT_RANKING_COLUMNS,
    DISPLAY_RANKING_COLUMNS,
    build_candidate_evidence_detail,
    build_markdown_export,
    compute_phase29_summary,
    filter_watchlist_df,
    format_ranking_export_df,
    load_phase29_bundle,
)

ROOT = Path(__file__).resolve().parents[2]


def test_documentation_gse272398_and_stage_d_clarifications() -> None:
    for rel in (
        "docs/phase30_final_manuscript.md",
        "DATA_PROVENANCE.md",
        "docs/phase30_presentation_outline.md",
        "SCIENTIFIC_VALIDATION_REPORT.md",
        "README.md",
    ):
        txt = (ROOT / rel).read_text(encoding="utf-8")
        assert "GSE272398" in txt or rel == "README.md"
        assert "n=3 vs 3" not in txt, f"Stale n=3 vs 3 found in {rel}"
        if "GSE272398" in txt and rel != "README.md":
            assert "n=2 vs 2" in txt, f"Missing corrected n=2 vs 2 in {rel}"
        if rel != "SCIENTIFIC_VALIDATION_REPORT.md":
            assert "263" in txt, f"Missing 263 total Stage D molecule clarification in {rel}"


def test_dashboard_six_added_audit_columns_and_exports() -> None:
    bundle = load_phase29_bundle()
    assert bundle.prioritization is not None
    summary = compute_phase29_summary(bundle)

    exp_df = format_ranking_export_df(bundle.prioritization)
    assert len(exp_df) == 285
    assert len(DISPLAY_RANKING_COLUMNS) == 26
    for col in (
        "hypothesis_id",
        "hypothesis_direction_role",
        "welch_fdr_kopn8",
        "same_dataset_cd19_or_cd22_down",
        "per_line_rna_summary",
        "n_independent_rna_up_datasets",
    ):
        assert col in exp_df.columns, f"Missing audit column {col}"
    assert set(COMPACT_RANKING_COLUMNS).issubset(set(exp_df.columns))

    md = build_markdown_export(
        bundle.prioritization[bundle.prioritization["confidence_tier"] == "MODERATE"],
        filters_applied={"confidence_tiers": ["MODERATE"]},
        summary=summary,
    )
    for col in ("hypothesis_id", "hypothesis_direction_role", "welch_fdr_kopn8", "per_line_rna_summary"):
        assert col in md


def test_watchlist_risk_status_and_combined_filtering() -> None:
    bundle = load_phase29_bundle()
    assert bundle.prioritization is not None and bundle.watchlist is not None

    # Risk-status filtering on watchlist (previously missing!)
    unacc = filter_watchlist_df(bundle.watchlist, risk_statuses=["UNACCEPTABLE_COLLATERAL_LOSS"])
    assert len(unacc) == 5
    assert set(unacc["compound_name_norm"].unique()) == {"MALT1-MI2"}

    # Combined antigen + risk + tier filter on watchlist
    comb = filter_watchlist_df(
        bundle.watchlist,
        antigens=["CD276"],
        confidence_tiers=["LOW"],
        risk_statuses=["CHECKPOINT_INDUCTION_RISK"],
    )
    assert len(comb) == 1
    assert set(comb["compound_name_norm"].unique()) == {"DECITABINE"}

    # Confirm zero leakage into prioritization queue
    assert set(bundle.watchlist["hypothesis_id"]).isdisjoint(set(bundle.prioritization["hypothesis_id"]))
    assert "MALT1-MI2" not in set(bundle.prioritization["compound_name_norm"])


def test_cellgemma_not_emitted_placeholder_suppressed_in_inspector() -> None:
    bundle = load_phase29_bundle()
    assert bundle.prioritization is not None

    # CD33 and CD19 had NOT_EMITTED_0_OF_17 placeholder rows in source CSV
    dex_cd33 = bundle.prioritization[bundle.prioritization["hypothesis_id"] == "DIRECT::DEXAMETHASONE::CD33"].iloc[0]
    d33 = build_candidate_evidence_detail(bundle, dex_cd33)
    assert d33["cellgemma_antigen_emissions"].empty
    assert d33["cellgemma_emission_status"] == "NOT_EMITTED_0_OF_17"
    assert d33["cellgemma_antigen_rank_tok_source"] == "9321"
    assert d33["cellgemma_weight"] == 0.0

    # CD22 actually had 3 technical emission rows
    pano_cd22 = bundle.prioritization[bundle.prioritization["hypothesis_id"] == "DIRECT::PANOBINOSTAT::CD22"].iloc[0]
    d22 = build_candidate_evidence_detail(bundle, pano_cd22)
    assert len(d22["cellgemma_antigen_emissions"]) == 3
    assert d22["cellgemma_emission_status"] == "EMITTED_TECHNICAL_ONLY_3_OF_17"
    assert d22["cellgemma_weight"] == 0.0


def test_phase29_exact_scores_and_gse302493_output_if_present() -> None:
    bundle = load_phase29_bundle()
    assert bundle.prioritization is not None
    prio = bundle.prioritization
    assert float(prio[prio["hypothesis_id"] == "DIRECT::PANOBINOSTAT::CD22"].iloc[0]["conservative_score_0_to_0_70"]) == 0.355
    assert float(prio[prio["hypothesis_id"] == "DIRECT::PANOBINOSTAT::MS4A1"].iloc[0]["conservative_score_0_to_0_70"]) == 0.355
    assert float(prio[prio["hypothesis_id"] == "DIRECT::DEXAMETHASONE::CD33"].iloc[0]["conservative_score_0_to_0_70"]) == 0.12

    g30_csv = ROOT / "reports/phase34/gse302493_baseline_abseq_rna_concordance.csv"
    if g30_csv.exists():
        df = pd.read_csv(g30_csv)
        assert len(df) == 14  # 7 pAbO epitopes x 2 PDX mice (M72, M73)
        assert (df["is_post_treatment_restoration_assay"] == False).all()  # noqa: E712
        assert (df["post_treatment_surface_protein_status"] == "NOT_EXPERIMENTALLY_MEASURED").all()
        assert set(df["gsm_accession"]) == {"GSM9104967", "GSM9104969"}
        summary = json.loads((ROOT / "reports/phase34/gse302493_baseline_summary.json").read_text(encoding="utf-8"))
        assert summary["is_post_treatment_restoration_assay"] is False
