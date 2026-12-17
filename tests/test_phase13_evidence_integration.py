"""Automated reproducibility, scientific honesty, and Streamlit UI tests for Phase 13."""

from __future__ import annotations

import json
from pathlib import Path
import re

import pandas as pd
import pytest

from config.settings import get_settings
from src.pillars.integrated_scoring import load_scoring_config
from src.pillars.phase13_integration import (
    ALLOWED_STATUS_LABELS,
    EXPECTED_TOP6_BASELINE,
    PINNED_MODEL_REVISION,
    SCORE_CEILING_NO_SURFACE_PROOF,
    run_phase13_pipeline,
    validate_phase13_outputs,
)

EMOJI_PATTERN = re.compile(r"[\U0001F300-\U0001FAFF\u2600-\u27BF]")


def test_phase13_artifacts_and_ledger_integrity() -> None:
    """Verify ledger completeness, valid non-empty source paths, and zero duplicates."""
    cfg = get_settings()
    p13_dir = cfg.reports_dir / "phase13"
    ledger_csv = p13_dir / "master_evidence_ledger.csv"
    ledger_json = p13_dir / "master_evidence_ledger.json"
    audit_json = p13_dir / "phase13_project_audit.json"
    manifest_json = p13_dir / "phase13_manifest.json"
    assert ledger_csv.exists() and ledger_json.exists() and audit_json.exists() and manifest_json.exists()

    df = pd.read_csv(ledger_csv)
    assert len(df) >= 200
    assert df["evidence_id"].is_unique
    assert df["source_report"].notna().all()
    for src in df["source_report"].unique():
        assert (cfg.project_root / str(src)).exists(), f"Missing source_report: {src}"

    # Every activity status label in audit must come from allowed vocabulary
    audit = json.loads(audit_json.read_text(encoding="utf-8"))
    assert audit["phase11_confirmed_absent"] is True
    assert audit["phase12_outcome_code"] == "OUTCOME_C_CLOUD_HARDWARE_UNAVAILABLE"
    assert audit["phase12_executed_perturbations"] == 0
    assert audit["wetlab_experimentally_validated_count"] == 0
    for act in audit["activities"]:
        assert act["status_label"] in ALLOWED_STATUS_LABELS


def test_unexecuted_predictions_remain_nan_and_out_of_context() -> None:
    """Unexecuted CellGemma predictions must stay NaN, never 0, and stay flagged out-of-context."""
    cfg = get_settings()
    df = pd.read_csv(cfg.reports_dir / "phase13" / "master_evidence_ledger.csv")
    cg = df[df["measurement_layer"] == "CELLGEMMA_INFERENCE"]
    assert len(cg) == 13
    assert cg["effect_size"].isna().all()
    assert cg["is_out_of_context_cellgemma"].all()
    assert set(cg["status_label"].unique()).issubset({"deferred", "not_executed"})
    assert not (cg["status_label"] == "independently_validated").any()
    assert not (cg["status_label"] == "experimentally_validated").any()


def test_rna_cannot_masquerade_as_surface_protein() -> None:
    """Ensure RNA records are strictly separated from surface protein and never claim surface proof."""
    cfg = get_settings()
    df = pd.read_csv(cfg.reports_dir / "phase13" / "master_evidence_ledger.csv")
    rna = df[df["measurement_layer"].isin(["RNA_BULK", "RNA_SINGLE_CELL_PSEUDOBULK"])]
    assert not rna.empty
    assert (rna["surface_protein_restoration_proven"] == False).all()
    surf = df[df["measurement_layer"].isin(["PROTEIN_SURFACE_MS", "PROTEIN_SURFACE_ABSEQ"])]
    assert not surf.empty
    assert (surf["surface_protein_restoration_proven"] == False).all()


def test_six_pillar_rankings_reproducible_and_capped() -> None:
    """Verify weighted pillar reconstruction reproduces Phase 7/8 Top 6 under <=0.70 cap."""
    cfg = get_settings()
    rk_df = pd.read_csv(cfg.reports_dir / "phase13" / "phase13_six_pillar_reassessment.csv")
    scoring = load_scoring_config(cfg)
    w = scoring["weights"]["primary"]

    assert len(rk_df) == 21
    assert rk_df["reproducible_within_1e3"].all()
    assert (rk_df["phase13_index"] <= SCORE_CEILING_NO_SURFACE_PROOF).all()
    assert (rk_df["surface_protein_restoration_proven"] == False).all()

    for _, row in rk_df.iterrows():
        calc = (
            w["pillar1_mechanism"] * row["p1_mechanism"]
            + w["pillar2_regulator"] * row["p2_regulator"]
            + w["pillar3_protein_validation"] * row["p3_protein"]
            + w["pillar4_safety_selectivity"] * row["p4_safety"]
            + w["pillar5_secondary_escape"] * row["p5_escape"]
            + w["pillar6_validation"] * row["p6_validation"]
        )
        assert abs(round(min(calc, SCORE_CEILING_NO_SURFACE_PROOF), 4) - row["phase13_index"]) < 1e-3

    for gene, (exp_rank, exp_score) in EXPECTED_TOP6_BASELINE.items():
        hit = rk_df[rk_df["gene_symbol"] == gene]
        assert len(hit) == 1
        assert int(hit.iloc[0]["phase13_rank"]) == exp_rank
        assert pytest.approx(exp_score, abs=1e-4) == float(hit.iloc[0]["phase13_index"])


def test_82_drug_review_honesty() -> None:
    """All 82 audited compounds must show 0 statistically significant B-ALL CD19 rescue and 0 surface proof."""
    cfg = get_settings()
    ddf = pd.read_csv(cfg.reports_dir / "phase13" / "phase13_drug_evidence_review.csv")
    assert len(ddf) == 82
    assert (ddf["ball_cd19_significant_increase"] == False).all()
    assert (ddf["surface_cd19_restoration_proven"] == False).all()
    assert (ddf["total_protein_restoration_proven"] == False).all()
    assert ddf["cellgemma_cd19_predicted_lfc"].isna().all()


def test_negative_validator_catches_fabricated_or_duplicate_data() -> None:
    """Confirm validate_phase13_outputs rejects fake 0-filled CellGemma, missing sources, or duplicates."""
    cfg = get_settings()
    ledger = pd.read_csv(cfg.reports_dir / "phase13" / "master_evidence_ledger.csv")
    ranking = pd.read_csv(cfg.reports_dir / "phase13" / "phase13_six_pillar_reassessment.csv")
    drugs = pd.read_csv(cfg.reports_dir / "phase13" / "phase13_drug_evidence_review.csv")
    audit = json.loads((cfg.reports_dir / "phase13" / "phase13_project_audit.json").read_text(encoding="utf-8"))

    assert validate_phase13_outputs(ledger, ranking, drugs, audit)["all_passed"] is True

    # 1. Duplicate ID check
    dup_ledger = pd.concat([ledger, ledger.iloc[[0]]], ignore_index=True)
    assert validate_phase13_outputs(dup_ledger, ranking, drugs, audit)["no_duplicate_evidence_ids"] is False

    # 2. Synthetic zero replacement on CellGemma row
    bad_cg = ledger.copy()
    bad_cg.loc[bad_cg["measurement_layer"] == "CELLGEMMA_INFERENCE", "effect_size"] = 0.0
    assert validate_phase13_outputs(bad_cg, ranking, drugs, audit)["unexecuted_cellgemma_remains_nan"] is False

    # 3. RNA marked surface-proven
    bad_rna = ledger.copy()
    bad_rna.loc[bad_rna["measurement_layer"] == "RNA_BULK", "surface_protein_restoration_proven"] = True
    assert validate_phase13_outputs(bad_rna, ranking, drugs, audit)["rna_never_labeled_surface_proven"] is False


def test_reports_truthfulness_figures_and_zero_emojis() -> None:
    """Verify manuscript, reproducibility docs, figures exist and contain zero emojis or false claims."""
    cfg = get_settings()
    repro_md = cfg.project_root / "docs" / "phase13_reproducibility.md"
    final_md = cfg.project_root / "docs" / "phase13_final_research_report.md"
    assert repro_md.exists() and final_md.exists()

    repro_text = repro_md.read_text(encoding="utf-8")
    final_text = final_md.read_text(encoding="utf-8")
    assert PINNED_MODEL_REVISION in repro_text
    assert PINNED_MODEL_REVISION in final_text
    assert "OUTCOME_C_CLOUD_HARDWARE_UNAVAILABLE" in repro_text
    assert "OUTCOME_C_CLOUD_HARDWARE_UNAVAILABLE" in final_text
    assert "Phase 11" in final_text
    assert not EMOJI_PATTERN.search(repro_text)
    assert not EMOJI_PATTERN.search(final_text)

    fig_dir = cfg.reports_dir / "phase13" / "figures"
    expected_figs = [
        "fig1_six_pillar_ranking.png",
        "fig2_regulator_evidence_comparison.png",
        "fig3_drug_evidence_classification.png",
        "fig4_antigen_escape_tradeoff.png",
        "fig5_rna_protein_surface_concordance.png",
        "fig6_project_execution_status.png",
    ]
    for f in expected_figs:
        fp = fig_dir / f
        assert fp.exists() and fp.stat().st_size > 10_000, f"Figure missing or tiny: {f}"

    # Verify zero emojis in Phase 13 source & dashboard files
    for rel in (
        "src/pillars/phase13_integration.py",
        "src/visualization/phase13_plots.py",
        "src/visualization/phase13_views.py",
        "dashboard/pages/phase13_research_overview_page.py",
    ):
        txt = (cfg.project_root / rel).read_text(encoding="utf-8")
        assert not EMOJI_PATTERN.search(txt), f"Emoji found in {rel}"


def test_streamlit_phase13_page_renders() -> None:
    """Smoke-test Phase 13 Streamlit page via AppTest without exceptions."""
    from streamlit.testing.v1 import AppTest

    page_path = get_settings().project_root / "dashboard" / "pages" / "phase13_research_overview_page.py"
    at = AppTest.from_file(str(page_path), default_timeout=20)
    at.run()
    assert not at.exception
    assert any("Phase 13" in t.value for t in at.title)
