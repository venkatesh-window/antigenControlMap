"""Simplified 6-scene Presentation Mode (1920x1080) mirroring the six main sections."""

from __future__ import annotations

import streamlit as st

from dashboard.components import format_candidate_summary_table, load_priority_candidates_df
from dashboard.theme import inject_presentation_chrome
from dashboard.ui_components import (
    animated_metric_card,
    glass_panel,
    page_header,
    scientific_chart_container,
    scientific_disclaimer,
    workflow_timeline,
)
from src.visualization.phase51_charts import (
    chart_collateral_tradeoff_interactive,
    chart_l0_l7_priority_bar,
    chart_rna_vs_abseq_gse302493,
    load_platform_live_stats,
)

SCENES: tuple[str, ...] = (
    "1. Overview",
    "2. Antigen Analysis",
    "3. Drug Discovery",
    "4. Safety & Evidence",
    "5. Experiments",
    "6. Reports & Conclusions",
)


def render_presentation_mode() -> None:
    """Render full-screen 6-scene walkthrough with hidden navigation chrome."""
    inject_presentation_chrome()
    idx = max(0, min(len(SCENES) - 1, int(st.session_state.get("cg_pres_scene", 0))))

    top_l, top_m, top_r = st.columns([1.1, 3.8, 1.1], vertical_alignment="center")
    with top_l:
        st.markdown(f'<div class="cg-pres-meta">{idx + 1} / {len(SCENES)}</div>', unsafe_allow_html=True)
    with top_m:
        chosen = st.selectbox(
            "Section",
            options=list(range(len(SCENES))),
            index=idx,
            format_func=lambda i: SCENES[i],
            label_visibility="collapsed",
            key="cg_pres_jump",
        )
        if chosen != idx:
            st.session_state["cg_pres_scene"] = chosen
            st.rerun()
    with top_r:
        if st.button("Exit", key="cg_pres_exit", width="stretch"):
            st.session_state["cg_presentation_mode"] = False
            st.rerun()

    st.progress((idx + 1) / len(SCENES))
    stats = load_platform_live_stats()

    if idx == 0:
        page_header(
            "Antigen Control Map",
            "Computational discovery of drugs that may restore CAR-T target antigens in treatment-resistant B-ALL.",
        )
        c1, c2, c3, c4, c5 = st.columns(5, gap="medium")
        with c1:
            animated_metric_card("Biological datasets", stats["datasets_inventoried"], "Public cohorts", tone="cyan")
        with c2:
            animated_metric_card("Analysed genes", f"{stats['genes_profiled_max']:,}", "Max feature count", tone="violet")
        with c3:
            animated_metric_card("Drug candidates", stats["unique_drug_candidates"], "Unique compounds", tone="cyan")
        with c4:
            animated_metric_card("Antigen targets", stats["antigen_targets_monitored"], "Monitored targets", tone="violet")
        with c5:
            animated_metric_card("Validation status", "Awaiting Lab", "RNA evidence only", tone="amber")
        workflow_timeline([
            {"title": "Antigen analysis", "state": "done", "badge": "DONE", "detail": "Escape & AbSeq"},
            {"title": "CellGemma check", "state": "done", "badge": "WEIGHT 0", "detail": "Audited only"},
            {"title": "Drug discovery", "state": "done", "badge": "DONE", "detail": "5 candidates"},
            {"title": "Safety review", "state": "partial", "badge": "RNA / IHC", "detail": "Tox pending"},
            {"title": "Lab validation", "state": "await", "badge": "AWAITING", "detail": "Flow & CAR-T"},
        ])

    elif idx == 1:
        page_header(
            "Antigen Analysis",
            "Baseline RNA alone misses substantial surface protein variation across B-ALL targets.",
        )
        ch = chart_rna_vs_abseq_gse302493()
        if ch is not None:
            scientific_chart_container(
                "RNA vs surface protein at untreated baseline (GSE302493, 21,522 cells)",
                "CD33 shows 92.9% BD AbSeq surface detection versus 7.0% scRNA.",
                lambda: st.altair_chart(ch, width="stretch"),
            )

    elif idx == 2:
        page_header(
            "Drug Discovery",
            "Five Phase 50 priority candidates evaluated strictly for prospective laboratory testing.",
        )
        df = load_priority_candidates_df()
        if not df.empty:
            st.dataframe(format_candidate_summary_table(df), width="stretch", hide_index=True)
        ch = chart_l0_l7_priority_bar()
        if ch is not None:
            scientific_chart_container(
                "Evidence ceiling vs laboratory proof thresholds",
                "Zero candidates have crossed L4 (surface protein) or L6 (CAR-T killing).",
                lambda: st.altair_chart(ch, width="stretch"),
            )

    elif idx == 3:
        page_header(
            "Safety & Evidence",
            "Class-I selective HDACi largely spare CD19, while pan-HDACi risks collateral identity suppression.",
        )
        ch = chart_collateral_tradeoff_interactive()
        if ch is not None:
            scientific_chart_container(
                "CD22 RNA gain vs PAX5 B-cell identity shift",
                "Normal-tissue toxicity and clinical safety remain unresolved without experiments.",
                lambda: st.altair_chart(ch, width="stretch"),
            )

    elif idx == 4:
        page_header(
            "Experiments",
            "Seven-step guided upload workflow ready for gene expression, RT-qPCR, flow cytometry, cell health, and CAR-T data.",
        )
        workflow_timeline([
            {"title": "Select type", "state": "done", "badge": "STEP 1", "detail": "5 assay types"},
            {"title": "Upload data", "state": "await", "badge": "STEP 2", "detail": "CSV / TSV / FCS"},
            {"title": "Validate", "state": "await", "badge": "STEP 3", "detail": "Schema & format"},
            {"title": "Review QC", "state": "await", "badge": "STEP 4", "detail": "Replicates & ctrls"},
            {"title": "Run analysis", "state": "await", "badge": "STEP 5", "detail": "User confirmed"},
            {"title": "Results", "state": "await", "badge": "STEP 6", "detail": "Plain summary"},
            {"title": "Export", "state": "await", "badge": "STEP 7", "detail": "JSON / CSV"},
        ])
        glass_panel(
            "Ready for real laboratory uploads",
            "Zero fabricated fluorescence, washout, or CAR-T killing values are shown. All five assay templates are downloadable in the Experiments section.",
            badge=("AWAITING LAB DATA", "amber"),
        )

    else:
        page_header(
            "Reports & Conclusions",
            "Computational triage is verified and reproducible. Wet-lab validation is the decisive next step.",
        )
        c1, c2, c3 = st.columns(3, gap="medium")
        with c1:
            animated_metric_card("GO (lab test only)", "2", "Entinostat & Romidepsin -> CD22", tone="emerald")
        with c2:
            animated_metric_card("HOLD", "2", "Panobinostat -> MS4A1 & CD22", tone="amber")
        with c3:
            animated_metric_card("NO-GO", "1", "Dexamethasone -> CD33", tone="coral")
        scientific_disclaimer(
            "Final proof of CAR-T antigen restoration requires post-treatment calibrated surface density (MESF/ABC), "
            "durability after washout without CD19 loss, and donor-replicated CAR-T killing free of drug carryover."
        )

    st.markdown("<div style='height:1rem'></div>", unsafe_allow_html=True)
    b1, _, b2 = st.columns([1.1, 3.8, 1.1])
    with b1:
        if st.button("Previous", disabled=(idx == 0), key="cg_pres_prev", width="stretch"):
            st.session_state["cg_pres_scene"] = idx - 1
            st.rerun()
    with b2:
        if st.button("Next", type="primary", disabled=(idx == len(SCENES) - 1), key="cg_pres_next", width="stretch"):
            st.session_state["cg_pres_scene"] = idx + 1
            st.rerun()
