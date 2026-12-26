"""Read-only view & filter helpers for the Phase 46-47 Corrected Drug Discovery (v2) dashboard."""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import pandas as pd

DEFAULT_P46_DIR = Path("reports/phase46_47")


@dataclass(frozen=True)
class Phase46Bundle:
    is_ready: bool
    missing: list[str]
    summary: dict[str, Any]
    v2_queue: pd.DataFrame
    v2_watchlist: pd.DataFrame
    v2_unmapped: pd.DataFrame
    reroute_log: pd.DataFrame
    comparison: pd.DataFrame
    sensitivity: pd.DataFrame
    benchmark: pd.DataFrame
    public_drug_rna: pd.DataFrame
    dose_response: pd.DataFrame
    combo_rna: pd.DataFrame
    pdx: pd.DataFrame
    patients: pd.DataFrame
    mechanisms: pd.DataFrame
    cellgemma_audit: pd.DataFrame
    modality_matrix: pd.DataFrame
    safety_panel: pd.DataFrame
    combo_hypotheses: pd.DataFrame


def _safe_csv(path: Path, missing: list[str]) -> pd.DataFrame:
    if not path.exists():
        missing.append(path.name)
        return pd.DataFrame()
    return pd.read_csv(path)


def load_phase46_47_bundle(reports_dir: Path | None = None) -> Phase46Bundle:
    """Load all versioned Phase 46-47 computational artifacts read-only."""
    d = reports_dir or DEFAULT_P46_DIR
    missing: list[str] = []
    sj = d / "phase46_47_summary.json"
    summary: dict[str, Any] = {}
    if sj.exists():
        summary = json.loads(sj.read_text(encoding="utf-8"))
    else:
        missing.append(sj.name)

    return Phase46Bundle(
        is_ready=(len(missing) == 0),
        missing=missing,
        summary=summary,
        v2_queue=_safe_csv(d / "phase46_47_v2_prioritization_queue.csv", missing),
        v2_watchlist=_safe_csv(d / "phase46_47_v2_quarantined_watchlist.csv", missing),
        v2_unmapped=_safe_csv(d / "phase46_47_v2_unmapped_indirect_review.csv", missing),
        reroute_log=_safe_csv(d / "phase46_47_rerouting_and_dedup_log.csv", missing),
        comparison=_safe_csv(d / "phase46_47_p29_vs_v2_comparison.csv", missing),
        sensitivity=_safe_csv(d / "phase46_47_sensitivity_analysis.csv", missing),
        benchmark=_safe_csv(d / "phase46_47_benchmark_comparison.csv", missing),
        public_drug_rna=_safe_csv(d / "phase46_47_public_drug_rna_validation.csv", missing),
        dose_response=_safe_csv(d / "phase46_47_gse215385_dose_response_rna.csv", missing),
        combo_rna=_safe_csv(d / "phase46_47_gse215385_combo_interaction_rna.csv", missing),
        pdx=_safe_csv(d / "phase46_47_gse309451_pdx_validation.csv", missing),
        patients=_safe_csv(d / "phase46_47_patient_cohorts_validation.csv", missing),
        mechanisms=_safe_csv(d / "phase46_47_antigen_loss_mechanisms.csv", missing),
        cellgemma_audit=_safe_csv(d / "phase46_47_cellgemma_context_audit.csv", missing),
        modality_matrix=_safe_csv(d / "phase46_47_seven_category_modality_matrix.csv", missing),
        safety_panel=_safe_csv(d / "phase46_47_expanded_safety_panel.csv", missing),
        combo_hypotheses=_safe_csv(d / "phase46_47_combination_hypotheses.csv", missing),
    )


def filter_v2_df(
    df: pd.DataFrame,
    *,
    antigens: list[str] | None = None,
    drug_query: str = "",
    tiers: list[str] | None = None,
    decisions: list[str] | None = None,
    safety_states: list[str] | None = None,
) -> pd.DataFrame:
    """Filter v2 queue/watchlist/unmapped DataFrames without mutating inputs."""
    if df.empty:
        return df.copy()
    out = df.copy()
    if antigens is not None and "routed_target_antigen" in out.columns:
        out = out[out["routed_target_antigen"].astype(str).isin(antigens)]
    q = str(drug_query or "").strip().lower()
    if q:
        mask = (
            out["compound_name"].astype(str).str.lower().str.contains(q, regex=False, na=False)
            | out["molecule_chembl_id"].astype(str).str.lower().str.contains(q, regex=False, na=False)
            | out["linked_intermediate_target"].astype(str).str.lower().str.contains(q, regex=False, na=False)
        )
        out = out[mask]
    if tiers is not None and "confidence_tier_v2" in out.columns:
        out = out[out["confidence_tier_v2"].astype(str).isin(tiers)]
    if decisions is not None and "go_no_go_decision" in out.columns:
        out = out[out["go_no_go_decision"].astype(str).isin(decisions)]
    if safety_states is not None and "safety_state" in out.columns:
        out = out[out["safety_state"].astype(str).isin(safety_states)]
    return out.reset_index(drop=True)
