"""Tests for Phase 18 external B-ALL RNA evidence integrity, deduplication, missingness & modality separation."""

from __future__ import annotations

import json
from pathlib import Path
import re

import numpy as np
import pandas as pd
import pytest

from config.settings import get_settings
from src.validation.phase18_external_evidence import (
    TARGET_ANTIGENS,
    VALID_EVIDENCE_LABELS,
    _label_gse214319,
    _label_standard,
    build_cross_dataset_consistency_table,
)

EMOJI_RE = re.compile(r"[\U0001F300-\U0001FAFF\u2600-\u27BF]")


def test_phase18_outputs_exist_and_schema_integrity() -> None:
    rep = get_settings().reports_dir / "phase18"
    csv_p = rep / "ball_external_evidence.csv"
    json_p = rep / "ball_external_evidence.json"
    cons_p = rep / "ball_cross_dataset_consistency.csv"
    prov_p = rep / "phase18_provenance.json"
    md_p = rep / "ball_external_evidence_integration.md"

    for p in (csv_p, json_p, cons_p, prov_p, md_p):
        assert p.exists() and p.stat().st_size > 0, f"Missing Phase 18 output: {p}"

    df = pd.read_csv(csv_p)
    assert len(df) == 45  # 15 GSE214319 + 20 GSE78234 + 10 GSE272398

    req_cols = {
        "dataset_id",
        "modality_platform_group",
        "assay_type",
        "cell_line",
        "canonical_cell_line",
        "is_b_all_context",
        "perturbation",
        "control",
        "gene_symbol",
        "original_gene_id",
        "hgnc_mapping_source",
        "n_treated",
        "n_control",
        "mean_control",
        "mean_treated",
        "raw_values_control",
        "raw_values_treated",
        "effect_size",
        "effect_size_unit",
        "statistical_method",
        "p_value",
        "adjusted_p_value",
        "evidence_label",
        "total_protein_status",
        "surface_protein_status",
        "decoder_training_eligible",
        "source_sha256",
        "limitations",
    }
    assert req_cols.issubset(df.columns)
    assert set(df["dataset_id"].unique()) == {"GSE214319", "GSE78234", "GSE272398"}
    assert set(df["gene_symbol"].unique()) == set(TARGET_ANTIGENS)
    assert set(df["evidence_label"].astype(str)).issubset(VALID_EVIDENCE_LABELS)
    # All 5 requested evidence labels should be exercised honestly by these 3 datasets
    assert set(df["evidence_label"].unique()) == VALID_EVIDENCE_LABELS

    payload = json.loads(json_p.read_text(encoding="utf-8"))
    assert payload["record_count"] == 45
    assert payload["duplicate_count"] == 0
    assert payload["decoder_training_eligible"] is False
    assert payload["pooled_effect_size_computed"] is False
    assert payload["surface_protein_measured"] is False


def test_phase18_zero_duplicates_and_missing_value_honesty() -> None:
    rep = get_settings().reports_dir / "phase18"
    df = pd.read_csv(rep / "ball_external_evidence.csv")

    dup_key = ["dataset_id", "cell_line", "perturbation", "control", "gene_symbol"]
    assert int(df.duplicated(subset=dup_key).sum()) == 0

    # CD276 in GSE272398 has all-zero RSEM counts and MUST stay NOT_MEASURED with NaN effect size/p-values
    cd276_272 = df[(df["dataset_id"] == "GSE272398") & (df["gene_symbol"] == "CD276")]
    assert len(cd276_272) == 2
    assert (cd276_272["evidence_label"] == "NOT_MEASURED").all()
    assert cd276_272["effect_size"].isna().all()
    assert cd276_272["p_value"].isna().all()
    assert cd276_272["adjusted_p_value"].isna().all()

    # Check non-empty SHA-256 provenance on every row
    assert df["source_sha256"].astype(str).str.len().eq(64).all()


def test_phase18_modality_lineage_and_protein_separation() -> None:
    rep = get_settings().reports_dir / "phase18"
    df = pd.read_csv(rep / "ball_external_evidence.csv")
    cons = pd.read_csv(rep / "ball_cross_dataset_consistency.csv")

    # Each dataset stays strictly in its own platform/modality group and unit
    by_ds_mod = df.groupby("dataset_id")["modality_platform_group"].unique().to_dict()
    assert list(by_ds_mod["GSE214319"]) == ["rnaseq_gpl24676_deseq2_vst"]
    assert list(by_ds_mod["GSE78234"]) == ["microarray_gpl570_rma_log2"]
    assert list(by_ds_mod["GSE272398"]) == ["rnaseq_gpl24676_rsem_deseq2"]

    by_ds_unit = df.groupby("dataset_id")["effect_size_unit"].unique().to_dict()
    assert list(by_ds_unit["GSE214319"]) == ["delta_deseq2_vst"]
    assert list(by_ds_unit["GSE78234"]) == ["delta_rma_log2"]
    assert list(by_ds_unit["GSE272398"]) == ["deseq2_log2fc"]

    # Jurkat T-ALL must stay non-B-ALL
    jurkat = df[df["cell_line"] == "Jurkat"]
    assert len(jurkat) == 5
    assert (~jurkat["is_b_all_context"]).all()

    # Zero decoder eligibility, zero total/surface protein claims across every single row
    assert (~df["decoder_training_eligible"]).all()
    assert (df["total_protein_status"] == "NOT_MEASURED").all()
    assert (df["surface_protein_status"] == "NOT_MEASURED").all()

    # Consistency table must NEVER compute a pooled effect size
    assert "pooled_effect_size" not in cons.columns
    assert (~cons["pooled_effect_size_computed"]).all()
    assert (cons["surface_protein_status"] == "NOT_MEASURED").all()

    # KOPN-8 MS4A1 shows opposite directions between Panobinostat (microarray) and ZNF217 KO (RNA-seq)
    kopn_ms4a1 = cons[(cons["canonical_cell_line"] == "KOPN-8") & (cons["gene_symbol"] == "MS4A1")].iloc[0]
    assert kopn_ms4a1["consistency_status"] == "DISCORDANT_ACROSS_DISTINCT_PERTURBATIONS_AND_MODALITIES"


def test_phase18_labeling_helpers_and_zero_emojis() -> None:
    assert _label_gse214319(-2.1, 0.01, 0.09, 0.12) == "INSUFFICIENT_EVIDENCE"
    assert _label_gse214319(-2.1, 0.01, 0.02, 0.03) == "RNA_DOWN"
    assert _label_gse214319(0.2, 0.3, 0.4, 0.5) == "RNA_NO_SIGNIFICANT_CHANGE"
    assert _label_standard(np.nan, 0.01) == "INSUFFICIENT_EVIDENCE"
    assert _label_standard(1.5, np.nan) == "INSUFFICIENT_EVIDENCE"
    assert _label_standard(1.5, 0.001) == "RNA_UP"
    assert _label_standard(-1.5, 0.001) == "RNA_DOWN"
    assert _label_standard(-1.5, 0.2) == "RNA_NO_SIGNIFICANT_CHANGE"

    # Synthetic consistency check confirms cell lines stay separated
    syn = pd.DataFrame([
        {
            "dataset_id": "D1", "cell_line": "A", "canonical_cell_line": "A", "is_b_all_context": True,
            "perturbation": "P1", "gene_symbol": "CD19", "modality_platform_group": "m1", "evidence_label": "RNA_UP",
        },
        {
            "dataset_id": "D2", "cell_line": "B", "canonical_cell_line": "B", "is_b_all_context": True,
            "perturbation": "P2", "gene_symbol": "CD19", "modality_platform_group": "m2", "evidence_label": "RNA_DOWN",
        },
    ])
    out = build_cross_dataset_consistency_table(syn)
    assert len(out) == 2
    assert (out["pooled_effect_size_computed"] == False).all()  # noqa: E712

    # Zero emojis in Phase 18 module, test, and report
    root = get_settings().project_root
    for rel in (
        "src/validation/phase18_external_evidence.py",
        "tests/test_phase18_external_evidence.py",
        "reports/phase18/ball_external_evidence_integration.md",
    ):
        txt = (root / rel).read_text(encoding="utf-8")
        assert not EMOJI_RE.findall(txt), f"Emoji found in {rel}"
