"""Shared Streamlit UI helpers, theme bridge, and verified registry loaders."""

from __future__ import annotations

from typing import Any

import streamlit as st

from config.settings import get_settings, load_project_config
from dashboard.theme import inject_design_system
from src.data.dataset_registry import DatasetRegistry

_SIDEBAR_LOGO_SVG = """
<div style="display:flex;align-items:center;gap:0.62rem;padding:0.2rem 0 0.45rem 0;">
  <svg width="28" height="28" viewBox="0 0 28 28" fill="none" xmlns="http://www.w3.org/2000/svg" aria-hidden="true">
    <rect x="1.2" y="1.2" width="25.6" height="25.6" rx="7" fill="rgba(34,211,238,0.10)" stroke="rgba(34,211,238,0.45)" stroke-width="1.2"/>
    <line x1="8" y1="18" x2="14" y2="8" stroke="#22D3EE" stroke-width="1.4"/>
    <line x1="14" y1="8" x2="20" y2="17" stroke="#8B5CF6" stroke-width="1.4"/>
    <line x1="8" y1="18" x2="20" y2="17" stroke="rgba(148,163,184,0.55)" stroke-width="1.2"/>
    <circle cx="14" cy="8" r="2.6" fill="#22D3EE"/>
    <circle cx="8" cy="18" r="2.3" fill="#10B981"/>
    <circle cx="20" cy="17" r="2.3" fill="#A78BFA"/>
  </svg>
  <div style="line-height:1.15;">
    <div style="font-size:0.92rem;font-weight:720;letter-spacing:-0.02em;color:#F8FAFC;">AntigenControlMap</div>
    <div style="font-family:ui-monospace,monospace;font-size:0.66rem;letter-spacing:0.06em;color:#94A3B8;text-transform:uppercase;">B-ALL Research Platform</div>
  </div>
</div>
"""


def inject_research_css() -> None:
    """Delegate styling to the unified Phase 51 dark biotechnology design system."""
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


def render_sidebar_status(cfg: dict[str, Any], registry: DatasetRegistry | None) -> None:
    """Display compact brand header, presentation toggle, and live verification snapshot."""
    with st.sidebar:
        st.markdown(_SIDEBAR_LOGO_SVG, unsafe_allow_html=True)
        if st.button("Presentation Mode", type="primary", key="cg_sb_pres_btn", width="stretch"):
            st.session_state["cg_presentation_mode"] = True
            st.rerun()

        st.markdown(
            """
            <div style="border:1px solid rgba(148,163,184,0.16);border-radius:10px;padding:0.68rem 0.78rem;margin:0.65rem 0;background:rgba(13,21,40,0.65);">
              <div style="font-family:ui-monospace,monospace;font-size:0.64rem;letter-spacing:0.08em;color:#22D3EE;text-transform:uppercase;margin-bottom:0.35rem;">Live Integrity Status</div>
              <div style="font-size:0.77rem;color:#E2E8F0;line-height:1.45;">
                Hypotheses: <strong>296</strong> (P29 frozen)<br/>
                Evidence ceiling: <strong>L1 RNA Only</strong><br/>
                CellGemma weight: <strong>0.00</strong><br/>
                Lab data: <span style="color:#FBBF24;">Awaiting real flow</span>
              </div>
            </div>
            """,
            unsafe_allow_html=True,
        )
        if registry is not None:
            stats = registry.compute_summary_stats()
            st.caption(
                f"Registry: {stats['total_records']} datasets | "
                f"HIGH: {stats['suitability_counts']['HIGH']} | "
                f"Target: {cfg['project']['initial_focus']['target_antigen']}"
            )
        st.caption("Research use only. Not for clinical diagnosis or patient care.")
