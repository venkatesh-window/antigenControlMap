"""Shared Streamlit UI helpers, theme bridge, and verified data loaders."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import pandas as pd
import streamlit as st

from config.settings import get_settings, load_project_config
from dashboard.theme import inject_design_system
from src.data.dataset_registry import DatasetRegistry

_REPO_ROOT = Path(__file__).resolve().parents[1]

_SIDEBAR_BRAND_HTML = """
<div style="display:flex;align-items:center;gap:0.55rem;padding:0.15rem 0 0.55rem 0;">
  <svg width="24" height="24" viewBox="0 0 24 24" fill="none" xmlns="http://www.w3.org/2000/svg" aria-hidden="true">
    <rect x="1" y="1" width="22" height="22" rx="6" fill="rgba(34,211,238,0.10)" stroke="rgba(34,211,238,0.38)" stroke-width="1.2"/>
    <circle cx="12" cy="7.5" r="2" fill="#22D3EE"/>
    <circle cx="7.5" cy="16" r="1.9" fill="#8B5CF6"/>
    <circle cx="16.5" cy="16" r="1.9" fill="#34D399"/>
    <line x1="12" y1="7.5" x2="7.5" y2="16" stroke="rgba(148,163,184,0.55)" stroke-width="1.1"/>
    <line x1="12" y1="7.5" x2="16.5" y2="16" stroke="rgba(148,163,184,0.55)" stroke-width="1.1"/>
  </svg>
  <span style="font-size:0.93rem;font-weight:660;letter-spacing:-0.015em;color:#F3F4F6;">AntigenControlMap</span>
</div>
"""

_SHORT_REASON: dict[str, str] = {
    "P50::ENTINOSTAT::CD22": "Strongest class-I CD22 RNA hit; spares CD19; awaits flow & washout.",
    "P50::ROMIDEPSIN::CD22": "TP53-independent CD22 RNA increase; test without Ara-C.",
    "P50::PANOBINOSTAT::MS4A1": "KOPN-8 only (high heterogeneity); collateral risk in RS4;11.",
    "P50::PANOBINOSTAT::CD22": "Paired-only KOPN-8 hit (Welch NS); contradicted in RS4;11.",
    "P50::DEXAMETHASONE::CD33": "Failed NALM6 replication, CD19/CD22 loss, high myeloid CD33 risk.",
}


def inject_research_css() -> None:
    """Apply the unified restrained dark design system."""
    inject_design_system()


@st.cache_data(ttl=30)
def load_cached_project_config() -> dict[str, Any]:
    """Load YAML project configuration with short cache TTL."""
    return load_project_config()


def load_verified_registry() -> tuple[DatasetRegistry | None, str | None]:
    """Load the verified dataset registry from disk without fabricating fallback records."""
    settings = get_settings()
    if not settings.registry_json_path.exists():
        return None, (
            f"Verified registry file not found at {settings.registry_json_path}. "
            "Run Phase 1 dataset discovery to generate it."
        )
    try:
        reg = DatasetRegistry.load_from_json(settings.registry_json_path, allow_synthetic=False)
        return reg, None
    except Exception as exc:
        return None, f"Failed to load dataset registry: {exc}"


@st.cache_data(ttl=60)
def load_priority_candidates_df() -> pd.DataFrame:
    """Load the five authoritative Phase 50 priority candidates unchanged."""
    fp = _REPO_ROOT / "reports" / "phase50" / "phase50_l0_l7_priority_decisions.csv"
    if not fp.exists():
        return pd.DataFrame()
    df = pd.read_csv(fp)
    df["main_reason"] = df["phase50_candidate_id"].map(_SHORT_REASON).fillna(df["reason"])
    return df


def format_candidate_summary_table(df: pd.DataFrame) -> pd.DataFrame:
    """Return the simplified five-column candidate table (no statistical overload)."""
    if df.empty:
        return df
    return pd.DataFrame(
        {
            "Drug": df["drug"].astype(str),
            "Target antigen": df["target_antigen"].astype(str),
            "Evidence level": df["evidence_level_code"].astype(str),
            "Decision": df["decision"].astype(str),
            "Main reason": df["main_reason"].astype(str),
        }
    )


def render_sidebar_status(cfg: dict[str, Any], registry: DatasetRegistry | None) -> None:
    """Render minimal brand mark, subtle presentation toggle, and quiet research caption."""
    with st.sidebar:
        st.markdown(_SIDEBAR_BRAND_HTML, unsafe_allow_html=True)
        if st.button("Presentation mode", key="cg_sb_pres_btn", width="stretch"):
            st.session_state["cg_presentation_mode"] = True
            st.rerun()
        st.divider()
        st.caption(
            f"Focus: {cfg['project']['initial_focus']['target_antigen']} in B-ALL  |  "
            "Validation: Awaiting lab data"
        )
        st.caption("Research use only. Not for clinical decisions.")
