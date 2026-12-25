"""Shared Streamlit UI helpers, theme styling, and registry loaders for the dashboard."""

from __future__ import annotations

from typing import Any

import streamlit as st

from config.settings import get_settings, load_project_config
from src.data.dataset_registry import DatasetRegistry


def inject_research_css() -> None:
    """Apply clean, hairline-bordered, responsive scientific dashboard styles."""
    st.markdown(
        """
        <style>
        .block-container {
            padding-top: 2rem;
            padding-bottom: 3rem;
            max-width: 1220px;
        }
        .cg-hero-title {
            font-size: clamp(1.85rem, 3vw, 2.55rem);
            font-weight: 700;
            letter-spacing: -0.02em;
            line-height: 1.15;
            margin-bottom: 0.45rem;
        }
        .cg-hero-subtitle {
            font-size: 1.02rem;
            line-height: 1.55;
            opacity: 0.86;
            max-width: 78ch;
            margin-bottom: 1.25rem;
        }
        .cg-card {
            border: 1px solid rgba(148, 163, 184, 0.35);
            border-radius: 6px;
            padding: 1rem 1.1rem;
            margin-bottom: 0.85rem;
        }
        .cg-card-title {
            font-size: 0.98rem;
            font-weight: 650;
            margin-bottom: 0.3rem;
        }
        .cg-card-meta {
            font-size: 0.83rem;
            opacity: 0.78;
            margin-bottom: 0.45rem;
        }
        .cg-badge {
            display: inline-block;
            font-size: 0.75rem;
            font-weight: 600;
            letter-spacing: 0.02em;
            padding: 0.14rem 0.5rem;
            border-radius: 4px;
            border: 1px solid rgba(148, 163, 184, 0.45);
            margin-right: 0.35rem;
        }
        .cg-badge-accent {
            border-color: rgba(13, 148, 136, 0.6);
            color: #0f766e;
            background-color: rgba(13, 148, 136, 0.08);
        }
        .cg-badge-warn {
            border-color: rgba(180, 83, 9, 0.55);
            color: #b45309;
            background-color: rgba(217, 119, 6, 0.08);
        }
        .cg-mono {
            font-family: ui-monospace, SFMono-Regular, Menlo, Monaco, Consolas, monospace;
            font-size: 0.86rem;
        }
        </style>
        """,
        unsafe_allow_html=True,
    )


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
    """Display concise scope and implementation status in the navigation sidebar."""
    with st.sidebar:
        st.markdown("**Project Scope**")
        st.caption(
            f"Target: {cfg['project']['initial_focus']['target_antigen']} | "
            f"Budget: INR {cfg['project']['budget_limit']}"
        )
        st.caption(
            "Phases 0-30 complete (Phase 11 consolidated in Phase 13). "
            "Authoritative view: Phase 29 Explorer (296 hypotheses, HIGH=0, MODERATE=2, cellgemma_weight=0.0)."
        )
        if registry is not None:
            stats = registry.compute_summary_stats()
            st.markdown("---")
            st.markdown("**Registry Snapshot**")
            st.caption(
                f"Verified datasets: {stats['total_records']} | "
                f"HIGH: {stats['suitability_counts']['HIGH']} | "
                f"MEDIUM: {stats['suitability_counts']['MEDIUM']}"
            )
        st.markdown("---")
        st.caption("Research use only. Not for clinical diagnosis or patient care.")
