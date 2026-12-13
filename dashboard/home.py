"""Home overview page displaying research objective, six pillars, and phase tracker."""

from __future__ import annotations

import html

import streamlit as st

from dashboard.components import load_cached_project_config, load_verified_registry


def render_home() -> None:
    """Render the primary overview screen."""
    cfg = load_cached_project_config()
    project = cfg["project"]
    registry, reg_err = load_verified_registry()

    st.markdown(
        f'<div class="cg-hero-title">{html.escape(project["name"])}</div>',
        unsafe_allow_html=True,
    )
    st.markdown(
        f'<div class="cg-hero-subtitle">{html.escape(project["full_title"])}</div>',
        unsafe_allow_html=True,
    )

    st.info(
        "Current Implementation Stage: Phases 0-3 (Baseline Setup, Verified Dataset Registry, Assay-Specific Preprocessing, "
        "and Baseline Biological Analysis) and Phase 4 (Cloud Colab/Kaggle Infrastructure, Six-Pillar Evidence Framework, "
        "INR 0 Public Drug Discovery, and Resource-Gated CellGemma Integration) are implemented. "
        "Heavy GPU CellGemma inference runs cleanly on Google Colab Free / Kaggle Free and is safely skipped on local CPU."
    )

    # Lead Summary Metrics (computed from verified registry)
    col_obj, col_metrics = st.columns([1.45, 1.0], gap="large")
    with col_obj:
        st.subheader("Research Objective")
        st.write(
            "Develop an open, zero-budget computational research framework using public cancer datasets "
            "and CellGemma capabilities to investigate CAR-T target-antigen loss, identify molecular "
            "regulators that control antigen abundance, prioritize candidate antigen-restoring compounds "
            "via two-route agreement, and audit biological evidence across RNA, protein, genetic, and "
            "healthy-tissue selectivity layers."
        )
        focus = project["initial_focus"]
        st.markdown(
            f"""
            - **Initial Antigen Focus:** {focus['target_antigen']}
            - **Primary Disease Focus:** {focus['disease_context']}
            - **Core Problem:** {focus['resistance_mechanism']}
            - **Future Target Expansion:** {', '.join(a['symbol'] + ' (' + a['hgnc_symbol'] + ')' for a in project['future_antigens'])}
            """
        )

    with col_metrics:
        st.subheader("Verified Data Snapshot")
        if reg_err:
            st.warning(reg_err)
        elif registry is not None:
            stats = registry.compute_summary_stats()
            m1, m2 = st.columns(2)
            m1.metric("Cataloged Datasets", stats["total_records"])
            m2.metric("Verified Records", stats["verification_counts"]["VERIFIED"])
            m3, m4 = st.columns(2)
            m3.metric("HIGH Suitability", stats["suitability_counts"]["HIGH"])
            m4.metric("MEDIUM Suitability", stats["suitability_counts"]["MEDIUM"])
            st.caption(
                f"LOW: {stats['suitability_counts']['LOW']} | "
                f"UNSUITABLE: {stats['suitability_counts']['UNSUITABLE']} | "
                f"Sources: {len(stats['source_counts'])}"
            )

    st.markdown("---")
    st.subheader("Six-Pillar Computational Framework")
    st.caption(
        "Each pillar below represents a modular research pipeline under src/pillars/. "
        "Phases 2-4 preprocessed cohorts, baseline analyses, six-pillar scoring tables, and drug hypotheses are available in the sidebar pages."
    )

    pillars = cfg["pillars"]
    for row_start in range(0, len(pillars), 2):
        cols = st.columns(2, gap="medium")
        for idx, pillar in enumerate(pillars[row_start : row_start + 2]):
            with cols[idx]:
                st.markdown(
                    f"""
                    <div class="cg-card">
                        <div class="cg-card-title">Pillar {pillar['number']}: {html.escape(pillar['name'])}</div>
                        <div class="cg-card-meta">
                            <span class="cg-badge cg-badge-accent">{html.escape(pillar['status'])}</span>
                            <span class="cg-mono">{html.escape(pillar['module'])}</span>
                        </div>
                        <div>{html.escape(pillar['summary'])}</div>
                    </div>
                    """,
                    unsafe_allow_html=True,
                )

    st.markdown("---")
    st.subheader("Development Phase Tracker")
    for phase in cfg["phases"]:
        status_label = phase["status"].upper()
        badge_cls = "cg-badge-accent" if phase["status"] == "completed" else "cg-badge"
        st.markdown(
            f"""
            <div class="cg-card">
                <div class="cg-card-title">{html.escape(phase['name'])}</div>
                <div class="cg-card-meta"><span class="cg-badge {badge_cls}">{html.escape(status_label)}</span></div>
                <div>{html.escape(phase['description'])}</div>
            </div>
            """,
            unsafe_allow_html=True,
        )


render_home()
