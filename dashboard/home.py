"""Section 1 — Minimal Overview homepage (5 KPIs, workflow, 5 candidates, status)."""

from __future__ import annotations

import streamlit as st

from dashboard.components import (
    format_candidate_summary_table,
    load_cached_project_config,
    load_priority_candidates_df,
)
from dashboard.presentation_mode import render_presentation_mode
from dashboard.ui_components import (
    animated_metric_card,
    animated_section_header,
    glass_panel,
    page_header,
    workflow_timeline,
)
from src.visualization.phase51_charts import load_platform_live_stats

_SIMPLE_WORKFLOW: list[dict[str, str]] = [
    {"title": "Antigen analysis", "state": "done", "badge": "DONE", "detail": "Escape & baseline AbSeq"},
    {"title": "CellGemma check", "state": "done", "badge": "AUDIT ONLY", "detail": "Zero ranking weight"},
    {"title": "Drug discovery", "state": "done", "badge": "DONE", "detail": "5 prioritized hypotheses"},
    {"title": "Safety review", "state": "partial", "badge": "RNA / IHC", "detail": "Lab toxicity pending"},
    {"title": "Lab validation", "state": "await", "badge": "AWAITING", "detail": "Upload flow & CAR-T data"},
]


def _safe_switch(page_path: str) -> None:
    try:
        st.switch_page(page_path)
    except Exception:
        pass


def render_home() -> None:
    """Render the simplified, uncluttered Overview page."""
    if st.session_state.get("cg_presentation_mode", False):
        render_presentation_mode()
        return

    stats = load_platform_live_stats()
    cand_df = load_priority_candidates_df()

    hdr_l, hdr_r = st.columns([4.0, 1.1], vertical_alignment="center")
    with hdr_l:
        page_header(
            "Antigen Control Map",
            "Find and evaluate drugs that may restore CAR-T target antigens in treatment-resistant B-ALL.",
        )
    with hdr_r:
        if st.button("Presentation mode", key="hm_pres_btn", width="stretch"):
            st.session_state["cg_presentation_mode"] = True
            st.rerun()

    k1, k2, k3, k4, k5 = st.columns(5, gap="small")
    with k1:
        animated_metric_card("Biological datasets", stats["datasets_inventoried"], "Public GEO & PDX", tone="cyan", delay_ms=0)
    with k2:
        animated_metric_card("Analysed genes", f"{stats['genes_profiled_max']:,}", "Largest cohort", tone="violet", delay_ms=30)
    with k3:
        animated_metric_card("Drug candidates", stats["unique_drug_candidates"], "Unique compounds", tone="cyan", delay_ms=60)
    with k4:
        animated_metric_card("Antigen targets", stats["antigen_targets_monitored"], "Monitored targets", tone="violet", delay_ms=90)
    with k5:
        animated_metric_card("Validation status", "Awaiting Lab", "No wet-lab data yet", tone="amber", delay_ms=120)

    animated_section_header("", "Research Workflow")
    workflow_timeline(_SIMPLE_WORKFLOW)

    animated_section_header("", "Priority Drug Candidates", "Five Phase 50 hypotheses ranked for prospective lab testing only.")
    if not cand_df.empty:
        st.dataframe(format_candidate_summary_table(cand_df), width="stretch", hide_index=True)
        if st.button("Open candidate details in Drug Discovery", key="hm_open_dd"):
            _safe_switch("dashboard/pages/drug_discovery_hub_page.py")

    animated_section_header("", "Research Status")
    s1, s2 = st.columns(2, gap="medium")
    with s1:
        glass_panel(
            "Computational findings (complete)",
            f"<strong>{stats['drug_antigen_hypotheses']}</strong> drug-antigen hypotheses audited across public RNA, "
            f"baseline AbSeq, and normal-tissue atlases. <strong>{stats['verified_artifact_hashes']}</strong> artifact hashes verified. "
            "CellGemma technical weight remains <strong>0.00</strong>.",
            badge=("COMPLETE", "emerald"),
        )
    with s2:
        glass_panel(
            "Laboratory evidence (awaiting validation)",
            "Zero post-treatment HDACi B-ALL flow cytometry (.fcs/MESF), washout durability, or CAR-T killing datasets "
            "are currently available. Upload real assay files in <strong>Experiments</strong> when ready.",
            badge=("AWAITING LAB", "amber"),
        )

    with st.expander("Learn more"):
        cfg = load_cached_project_config()
        st.write(
            "This platform connects six computational pillars: antigen-loss mechanisms, transcriptional regulators, "
            "RNA-to-protein checks, normal-tissue safety, secondary antigen escape, and independent dataset validation."
        )
        for p in cfg["pillars"]:
            st.caption(f"Pillar {p['number']}: {p['name']} — {p['summary']}")


render_home()
