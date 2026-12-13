"""Data loaders and formatting helpers for Phase 2 and Phase 3 Streamlit pages.

Strictly reads actual artifacts from data/processed/ and reports/phase2/, reports/phase3/.
Never fabricates illustrative values when datasets or analyses are unavailable.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pandas as pd

from config.settings import AppSettings, get_settings


def load_json_if_exists(path: Path) -> dict[str, Any] | None:
    """Load a JSON file if present and non-empty."""
    if not path.exists() or path.stat().st_size == 0:
        return None
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return None


def load_csv_if_exists(path: Path) -> pd.DataFrame:
    """Load a CSV report table if present; return empty DataFrame when absent."""
    if not path.exists() or path.stat().st_size == 0:
        return pd.DataFrame()
    try:
        return pd.read_csv(path, low_memory=False)
    except Exception:
        return pd.DataFrame()


def load_phase2_artifacts(settings: AppSettings | None = None) -> dict[str, Any]:
    """Load Phase 2 preprocessing manifest, availability tables, and download manifest."""
    cfg = settings or get_settings()
    rep_dir = cfg.reports_dir / "phase2"
    return {
        "pipeline_manifest": load_json_if_exists(cfg.processed_data_dir / "phase2_pipeline_manifest.json"),
        "download_manifest": load_json_if_exists(cfg.raw_data_dir / "download_manifest.json"),
        "dataset_availability": load_csv_if_exists(rep_dir / "dataset_availability.csv"),
        "sample_metadata_summary": load_csv_if_exists(rep_dir / "sample_metadata_summary.csv"),
        "antigen_availability": load_csv_if_exists(rep_dir / "antigen_measurement_availability.csv"),
    }


def list_antigen_state_tables(settings: AppSettings | None = None) -> dict[str, Path]:
    """Return mapping of dataset accession -> *_antigen_states.csv path."""
    cfg = settings or get_settings()
    ag_dir = cfg.processed_data_dir / "antigen_states"
    if not ag_dir.exists():
        return {}
    return {
        p.name.replace("_antigen_states.csv", ""): p
        for p in sorted(ag_dir.glob("*_antigen_states.csv"))
    }


def list_de_contrast_tables(settings: AppSettings | None = None) -> dict[str, Path]:
    """Return mapping of contrast_id -> DE CSV path under reports/phase3/de_tables/."""
    cfg = settings or get_settings()
    de_dir = cfg.reports_dir / "phase3" / "de_tables"
    if not de_dir.exists():
        return {}
    return {
        p.stem: p
        for p in sorted(de_dir.glob("*.csv"))
        if p.name != "de_contrasts_summary.csv"
    }


def list_correlation_tables(settings: AppSettings | None = None) -> dict[str, Path]:
    """Return mapping of correlation dataset label -> CSV path under reports/phase3/correlations/."""
    cfg = settings or get_settings()
    corr_dir = cfg.reports_dir / "phase3" / "correlations"
    if not corr_dir.exists():
        return {}
    return {
        p.stem.replace("_cd19_spearman_correlations", ""): p
        for p in sorted(corr_dir.glob("*_cd19_spearman_correlations.csv"))
    }


def load_phase3_artifacts(settings: AppSettings | None = None) -> dict[str, Any]:
    """Load Phase 3 baseline reports, tables, and figure paths."""
    cfg = settings or get_settings()
    rep_dir = cfg.reports_dir / "phase3"
    fig_dir = rep_dir / "figures"
    return {
        "phase3_manifest": load_json_if_exists(rep_dir / "phase3_manifest.json"),
        "cd19_summary": load_csv_if_exists(rep_dir / "cd19_expression_summary.csv"),
        "cd19_comparisons": load_csv_if_exists(rep_dir / "cd19_group_comparisons.csv"),
        "de_summary": load_csv_if_exists(rep_dir / "de_tables" / "de_contrasts_summary.csv"),
        "de_tables": list_de_contrast_tables(cfg),
        "corr_tables": list_correlation_tables(cfg),
        "regulator_candidates": load_csv_if_exists(rep_dir / "regulator_candidates.csv"),
        "evidence_classification": load_csv_if_exists(rep_dir / "evidence_classification.csv"),
        "pathway_enrichment": load_csv_if_exists(rep_dir / "pathway_enrichment.csv"),
        "multi_antigen": load_csv_if_exists(rep_dir / "multi_antigen_comparison.csv"),
        "gse191007_perturbation": load_csv_if_exists(rep_dir / "gse191007_perturbation_effects.csv"),
        "gse130819_crispr": load_csv_if_exists(rep_dir / "gse130819_crispr_priority_genes.csv"),
        "gse190841_apa": load_csv_if_exists(cfg.processed_data_dir / "perturbation" / "GSE190841" / "GSE190841_target_panel_apa_events.csv"),
        "depmap_crispr": load_csv_if_exists(rep_dir / "depmap_crispr_essentiality.csv"),
        "pairwise_validation": load_csv_if_exists(rep_dir / "cross_dataset_pairwise_validation.csv"),
        "rna_to_total_protein": load_csv_if_exists(rep_dir / "correlations" / "depmap_rna_vs_ccle_total_protein_concordance.csv"),
        "figures": sorted(fig_dir.glob("*.png")) if fig_dir.exists() else [],
    }
