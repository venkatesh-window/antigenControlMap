"""Phase 14 comprehensive automated test suite (Section 11 acceptance coverage)."""

from __future__ import annotations

import json
from pathlib import Path
import re

import numpy as np
import pandas as pd
import pytest

from config.settings import get_settings
from src.data.phase14_dataset_registry import (
    ALLOWED_REGISTRY_STATUSES,
    REQUIRED_REGISTRY_FIELDS,
    build_phase14_dataset_registry,
)
from src.preprocessing.phase14_multimodal import harmonize_gene_symbol, _clr_normalize, _log1p_cp10k
from src.cellgemma.phase14_inference_audit import run_phase14_cellgemma_audit
from src.pillars.phase14_scoring_and_validation import SCORE_CEILING_NO_SURFACE_PROOF

EMOJI_PATTERN = re.compile(r"[\U0001F300-\U0001FAFF\u2600-\u27BF]")


def test_phase14_dataset_registry_validity_and_counts() -> None:
    """Validate required fields, status vocabulary, patient vs sample vs cell distinction, and blocked entries."""
    cfg = get_settings()
    reg_p = cfg.registry_dir / "phase14_dataset_registry.json"
    yaml_p = cfg.project_root / "data" / "dataset_registry.yaml"
    assert reg_p.exists() and yaml_p.exists()
    data = json.loads(reg_p.read_text(encoding="utf-8"))
    records = data["datasets"]
    assert len(records) >= 20

    by_acc = {r["accession"]: r for r in records}
    for r in records:
        for f in REQUIRED_REGISTRY_FIELDS:
            assert f in r, f"Missing {f} in {r['accession']}"
        assert r["integration_status"] in ALLOWED_REGISTRY_STATUSES
        assert r["download_status"] in ALLOWED_REGISTRY_STATUSES

    # Explicit scientific count distinction guards
    assert by_acc["GSE153697"]["patient_count"] == 1
    assert by_acc["GSE153697"]["cell_count"] == 2919
    assert by_acc["GSE176418"]["patient_count"] == 0
    assert by_acc["GSE176418"]["sample_count"] == 973
    assert by_acc["GSE235760"]["dataset_role"] == "secondary_cart_product_immune"
    assert by_acc["GSE197215"]["dataset_role"] == "secondary_cart_product_immune"
    for cb in ("CYTOBANK_121064", "CYTOBANK_121078", "CYTOBANK_121091"):
        assert by_acc[cb]["integration_status"] == "BLOCKED"


def test_gene_harmonization_and_assay_specific_normalization() -> None:
    """Verify HGNC alias mapping and distinct RNA CP10k vs AbSeq CLR normalizations."""
    assert harmonize_gene_symbol("CD20") == "MS4A1"
    assert harmonize_gene_symbol("b7-h3") == "CD276"
    assert harmonize_gene_symbol("IKAROS") == "IKZF1"
    raw = np.array([[10.0, 20.0, 70.0], [0.0, 0.0, 0.0]])
    norm_rna = _log1p_cp10k(raw)
    assert np.isfinite(norm_rna).all()
    assert norm_rna[1].sum() == 0.0
    clr = _clr_normalize(np.array([[1.0, 5.0, 25.0]]))
    assert abs(float(clr.mean())) < 1e-9


def test_multimodal_outputs_integrity_and_separation() -> None:
    """Verify GSE153697, GSE176418, IKAROS ATAC+RNA, CITE-seq & GSE235760 outputs and role separation."""
    cfg = get_settings()
    rep14 = cfg.reports_dir / "phase14"
    g153 = pd.read_csv(rep14 / "gse153697_subclone_contrasts.csv")
    assert (g153["patient_count"] == 1).all()
    assert "T1_CD19neg_vs_T1_CD19pos_preexisting" in set(g153["contrast"])
    assert "T2_CD19neg_vs_T1_CD19pos_relapse_vs_pre" in set(g153["contrast"])

    g176 = pd.read_csv(rep14 / "gse176418_rna_atac_programs.csv")
    assert (g176["patient_count"] == 0).all()
    assert "CD19" in set(g176["gene_symbol"])

    ik = pd.read_csv(rep14 / "ikaros_2025_rna_atac_integration.csv")
    assert len(ik) >= 15 and "atac_log2fc_kd_vs_wt_cis25kb" in ik.columns

    g235 = pd.read_csv(rep14 / "gse235760_cart_product_immune_context.csv")
    assert (g235["dataset_role"] == "secondary_cart_product_immune").all()
    assert g235["patient_id"].nunique() == 5

    gtex = pd.read_csv(rep14 / "gtex_v8_safety_summary.csv")
    assert len(gtex) >= 20 and "gtex_non_lymphoid_ge_10_tpm" in gtex.columns

    cite_p = rep14 / "mendeley_citeseq_paired_concordance.csv"
    if cite_p.exists():
        cite = pd.read_csv(cite_p)
        assert not cite.empty and "sc_rna_vs_abseq_spearman_rho" in cite.columns


def test_cellgemma_audit_honesty_and_decoder_rules() -> None:
    """Ensure CellGemma remains NOT EXECUTED with NaN predictions and zero false B-ALL decoder claims."""
    cfg = get_settings()
    rep14 = cfg.reports_dir / "phase14"
    audit = json.loads((rep14 / "phase14_cellgemma_audit.json").read_text(encoding="utf-8"))
    assert audit["execution_status"] == "NOT EXECUTED"
    assert audit["b_all_decoder_exists"] is False
    assert audit["executed_perturbations"] == 0

    dec = pd.read_csv(rep14 / "phase14_decoder_compatibility.csv")
    assert len(dec) == 13
    assert (dec["is_b_all_matched"] == False).all()

    pred = pd.read_csv(rep14 / "phase14_cellgemma_pilot_predictions.csv")
    assert pred["predicted_expression"].isna().all()
    assert pred["predicted_log2_fc"].isna().all()
    assert set(pred["execution_status"].unique()).issubset({"NOT EXECUTED", "UNSUPPORTED"})
    assert (pred["b_all_decoder_match"] == False).all()


def test_two_route_scoring_secondary_risk_antigenbench_and_leakage() -> None:
    """Verify no HIGH_CONFIDENCE_TWO_ROUTE without CellGemma, 0.70 cap, MI-2 collateral loss, and leakage audit."""
    cfg = get_settings()
    rep14 = cfg.reports_dir / "phase14"

    rk = pd.read_csv(rep14 / "phase14_regulator_ranking.csv")
    assert (rk["phase14_index"] <= SCORE_CEILING_NO_SURFACE_PROOF).all()
    assert (rk["surface_protein_restoration_proven"] == False).all()
    assert rk["cellgemma_direct_score"].isna().all()
    assert (rk["bootstrap_ci95_low"] <= rk["bootstrap_ci95_high"]).all()

    dr = pd.read_csv(rep14 / "phase14_two_route_drug_ranking.csv")
    assert not (dr["two_route_agreement_tier"] == "HIGH_CONFIDENCE_TWO_ROUTE").any()
    assert (dr["surface_cd19_restoration_proven"] == False).all()
    assert (dr["clinical_treatment_recommendation"] == False).all()
    assert dr["direct_cellgemma_route_score"].isna().all()

    sec = pd.read_csv(rep14 / "phase14_secondary_antigen_risk.csv")
    mi2 = sec[sec["dataset_accession"] == "GSE221273"]
    assert not mi2.empty and mi2.iloc[0]["risk_classification"] == "UNACCEPTABLE_COLLATERAL_LOSS"

    ab = pd.read_csv(rep14 / "antigenbench.csv")
    assert len(ab) == 6
    lk = pd.read_csv(rep14 / "phase14_leakage_audit.csv")
    ov = lk[lk["cellgemma_pretraining_overlap"] == True]
    assert (ov["eligible_for_independent_claim"] == False).all()


def test_phase14_dashboard_pages_and_zero_emojis() -> None:
    """Smoke-test all 4 Phase 14 Streamlit pages and enforce zero emojis across Phase 14 code."""
    from streamlit.testing.v1 import AppTest

    cfg = get_settings()
    for rel in (
        "dashboard/pages/phase14_overview_and_datasets_page.py",
        "dashboard/pages/phase14_multimodal_explorer_page.py",
        "dashboard/pages/phase14_cellgemma_and_ranking_page.py",
        "dashboard/pages/phase14_safety_validation_exports_page.py",
    ):
        p = cfg.project_root / rel
        at = AppTest.from_file(str(p), default_timeout=25)
        at.run()
        assert not at.exception, f"Exception in {rel}: {at.exception}"
        assert not EMOJI_PATTERN.search(p.read_text(encoding="utf-8")), f"Emoji in {rel}"

    for rel in (
        "src/data/phase14_downloader.py",
        "src/data/phase14_dataset_registry.py",
        "src/preprocessing/phase14_multimodal.py",
        "src/cellgemma/phase14_inference_audit.py",
        "src/pillars/phase14_scoring_and_validation.py",
        "src/visualization/phase14_plots.py",
        "src/visualization/phase14_views.py",
    ):
        assert not EMOJI_PATTERN.search((cfg.project_root / rel).read_text(encoding="utf-8")), f"Emoji in {rel}"


def test_phase14_notebook_valid_json() -> None:
    cfg = get_settings()
    nb_p = cfg.project_root / "notebooks" / "phase14_cellgemma_pilot.ipynb"
    nb = json.loads(nb_p.read_text(encoding="utf-8"))
    assert nb["nbformat"] == 4 and len(nb["cells"]) >= 4
