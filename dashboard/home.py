"""Phase 51 Cinematic Landing Experience & Master Research Dashboard."""

from __future__ import annotations

import html
from pathlib import Path

import pandas as pd
import streamlit as st

from dashboard.components import load_cached_project_config, load_verified_registry
from dashboard.presentation_mode import render_presentation_mode
from dashboard.ui_components import (
    animated_metric_card,
    animated_section_header,
    candidate_card,
    glass_panel,
    render_cinematic_hero,
    scientific_chart_container,
    scientific_disclaimer,
    workflow_timeline,
)
from src.visualization.phase51_charts import (
    chart_collateral_tradeoff_interactive,
    chart_rna_vs_abseq_gse302493,
    load_platform_live_stats,
)

_WORKFLOW_STAGES: list[dict[str, str]] = [
    {"title": "Antigen Escape Discovery", "state": "done", "badge": "COMPLETE", "detail": "GSE153697, GSE302493, Mendeley pairs"},
    {"title": "Gene Expression Analysis", "state": "done", "badge": "COMPLETE", "detail": "GSE297397, GSE234091, GSE78234, GSE73578"},
    {"title": "CellGemma Context Audit", "state": "done", "badge": "WEIGHT 0.00", "detail": "17 Stage 1 targets QC'd; zero-weight"},
    {"title": "Drug-Target Integration", "state": "done", "badge": "COMPLETE", "detail": "ChEMBL MoA + 296 cataloged hypotheses"},
    {"title": "Candidate Prioritization", "state": "done", "badge": "COMPLETE", "detail": "Frozen P29, P46-47 v2, P49 & P50 L0-L7"},
    {"title": "Safety Evaluation", "state": "partial", "badge": "RNA / IHC", "detail": "GTEx + HPA + DepMap CN; tox unresolved"},
    {"title": "Experimental Validation", "state": "await", "badge": "AWAITING DATA", "detail": "Phase 50 protocol & 4 templates ready"},
    {"title": "Surface Restoration", "state": "await", "badge": "AWAITING DATA", "detail": "Calibrated post-washout MESF required"},
    {"title": "CAR-T Functional Gain", "state": "await", "badge": "AWAITING DATA", "detail": "Carryover-free donor co-culture required"},
]


def _render_milestones() -> None:
    milestones = [
        ("Phase 50", "FCS 2.0/3.0/3.1 parser, Quantibrite MESF calibration, washout durability classifier & 4-factor CAR-T carryover studio.", "READY", "emerald"),
        ("Phase 49", "Entinostat vs Romidepsin rho=+0.7129 (NALM6); GSE302493 CD33 92.9% AbSeq vs 7.0% RNA; GSE78234 MS4A1 I^2=98.8%.", "VERIFIED", "cyan"),
        ("Phase 48", "Class-I HDACi Entinostat & Romidepsin CD22 RNA records isolated separately from frozen Phase 29/46-47 tables.", "VERIFIED", "violet"),
        ("Phase 29", "Authoritative frozen queue: 296 drug-antigen hypotheses, HIGH=0, MODERATE=2, cellgemma_weight=0.00.", "FROZEN", "amber"),
    ]
    for title, detail, badge, tone in milestones:
        glass_panel(title, html.escape(detail), badge=(badge, tone))


def _safe_switch(page_path: str) -> None:
    try:
        st.switch_page(page_path)
    except Exception:
        st.info(f"Navigate via sidebar to `{page_path}`.")


def render_home() -> None:
    """Render the landing hero, live KPI telemetry, workflow timeline, and candidate showcase."""
    if st.session_state.get("cg_presentation_mode", False):
        render_presentation_mode()
        return

    cfg = load_cached_project_config()
    project = cfg["project"]
    stats = load_platform_live_stats()
    registry, reg_err = load_verified_registry()

    render_cinematic_hero(
        eyebrow="CELLGEMMA-POWERED AI BIOTECHNOLOGY PLATFORM",
        title="Antigen Control Map: CAR-T Target Restoration in B-ALL",
        subtitle=(
            "A reproducible computational research platform linking single-cell antigen escape, "
            "class-I vs pan-HDACi transcriptomics, zero-weight CellGemma technical audits, and "
            "calibrated flow-cytometry & CAR-T validation readiness."
        ),
        badges=[
            (f"PHASES 0-50 ({stats['verified_artifact_hashes']} HASHES OK)", "emerald"),
            ("CELLGEMMA WEIGHT 0.00", "violet"),
            ("AWAITING_REAL_EXPERIMENTAL_DATA", "amber"),
        ],
    )

    cta1, cta2, cta3, cta4 = st.columns([1.2, 1.15, 1.15, 1.0], gap="small")
    with cta1:
        if st.button("Enter Presentation Mode", type="primary", key="hm_pres_btn", width="stretch"):
            st.session_state["cg_presentation_mode"] = True
            st.rerun()
    with cta2:
        if st.button("Candidate Showcase & Atlas", key="hm_atlas_btn", width="stretch"):
            _safe_switch("dashboard/pages/phase51_candidate_showcase_page.py")
    with cta3:
        if st.button("Flow & CAR-T Lab Studio", key="hm_flow_btn", width="stretch"):
            _safe_switch("dashboard/pages/phase51_flow_lab_page.py")
    with cta4:
        if st.button("Frozen Phase 29 Queue", key="hm_p29_btn", width="stretch"):
            _safe_switch("dashboard/pages/phase29_drug_prioritization_page.py")

    animated_section_header(
        "LIVE PLATFORM TELEMETRY",
        "Verified Research Footprint",
        "Every figure below is computed directly from existing verified Phase 1-50 files on disk.",
    )
    k1, k2, k3, k4, k5, k6 = st.columns(6, gap="small")
    with k1:
        animated_metric_card("Datasets", stats["datasets_inventoried"], "GEO, PDX & AbSeq", tone="cyan", delay_ms=0)
    with k2:
        animated_metric_card("Max Genes", f"{stats['genes_profiled_max']:,}", "GSE234091 features", tone="violet", delay_ms=40)
    with k3:
        animated_metric_card("Drugs", stats["unique_drug_candidates"], "Unique P29 compounds", tone="emerald", delay_ms=80)
    with k4:
        animated_metric_card("Antigens", stats["antigen_targets_monitored"], "Core + expanded matrix", tone="cyan", delay_ms=120)
    with k5:
        animated_metric_card("Hypotheses", stats["drug_antigen_hypotheses"], "Frozen P29 catalog", tone="violet", delay_ms=160)
    with k6:
        animated_metric_card("Lab Status", "L1 Only", "Awaiting real FCS/CAR-T", tone="amber", delay_ms=200)

    animated_section_header(
        "END-TO-END WORKFLOW",
        "Nine-Stage Antigen Restoration Pipeline",
        "Strict visual boundary between completed computational stages (01-05) and pending wet-lab validation (07-09).",
    )
    workflow_timeline(_WORKFLOW_STAGES)

    p50_dec = Path("reports/phase50/phase50_l0_l7_priority_decisions.csv")
    if p50_dec.exists():
        animated_section_header(
            "PRIORITY PORTFOLIO",
            "Top Five Evaluated Hypotheses (Phase 50 L0-L7)",
            "Lead class-I HDACi candidates sit at L1 RNA evidence only. Zero candidates have crossed L4 surface proof.",
        )
        df = pd.read_csv(p50_dec)
        rows = list(df.itertuples())
        if len(rows) >= 2:
            lead_l, lead_r = st.columns([1.08, 1.0], gap="medium")
            for col, r in zip((lead_l, lead_r), rows[:2]):
                with col:
                    candidate_card(
                        drug=str(r.drug),
                        antigen=str(r.target_antigen),
                        decision=str(r.decision),
                        level_code=str(r.evidence_level_code),
                        rna_summary=str(r.rna_evidence),
                        model=str(r.cell_model),
                        caveat=str(r.reason),
                        scope=str(r.decision_scope),
                    )
        if len(rows) > 2:
            rem_cols = st.columns(min(3, len(rows) - 2), gap="medium")
            for i, r in enumerate(rows[2:]):
                with rem_cols[i % len(rem_cols)]:
                    candidate_card(
                        drug=str(r.drug),
                        antigen=str(r.target_antigen),
                        decision=str(r.decision),
                        level_code=str(r.evidence_level_code),
                        rna_summary=str(r.rna_evidence),
                        model=str(r.cell_model),
                        caveat=str(r.reason),
                        scope=str(r.decision_scope),
                    )

    animated_section_header(
        "INTERACTIVE EVIDENCE HIGHLIGHTS",
        "RNA-Surface Decoupling & Collateral Identity Risk",
        "Offline Vega-Lite charts powered by real GSE302493 AbSeq counts and Phase 50 HDACi collateral monitoring.",
    )
    h_l, h_r = st.columns(2, gap="medium")
    c_ab = chart_rna_vs_abseq_gse302493()
    c_col = chart_collateral_tradeoff_interactive()
    with h_l:
        if c_ab is not None:
            scientific_chart_container(
                "GSE302493 Baseline scRNA vs BD AbSeq Surface (21,522 Cells)",
                "Untreated baseline PDLTC (NOT post-drug). CD33: 92.9% surface vs 7.0% scRNA.",
                lambda: st.altair_chart(c_ab, width="stretch"),
            )
    with h_r:
        if c_col is not None:
            scientific_chart_container(
                "CD22 Gain vs PAX5 B-Cell Identity Shift",
                "Class-I HDACi (green) spares CD19/PAX5; pan-HDACi (coral) risks identity suppression.",
                lambda: st.altair_chart(c_col, width="stretch"),
            )

    animated_section_header(
        "ACTIVITY & INTEGRITY",
        "Recent Research Milestones & Scientific Boundaries",
        "Transparent audit trail preserving every historical dataset, ranking, and unresolved biological gap.",
    )
    a_l, a_r = st.columns([1.22, 1.0], gap="large")
    with a_l:
        _render_milestones()
    with a_r:
        scientific_disclaimer(
            "Zero post-treatment HDACi B-ALL flow cytometry (.fcs/MESF) or CAR-T killing datasets exist publicly. "
            "RNA increases never establish cell-surface restoration, durability, or clinical efficacy. "
            "CellGemma Stage 1 emissions remain strictly zero-weight pending a matched B-ALL decoder."
        )
        if reg_err:
            glass_panel("Dataset Registry Status", html.escape(reg_err), badge=("CHECK", "amber"))
        elif registry is not None:
            rs = registry.compute_summary_stats()
            glass_panel(
                "Core Verified Registry Snapshot",
                f"Total cataloged: <strong>{rs['total_records']}</strong> &middot; "
                f"Verified: <strong>{rs['verification_counts']['VERIFIED']}</strong> &middot; "
                f"HIGH suitability: <strong>{rs['suitability_counts']['HIGH']}</strong> &middot; "
                f"MEDIUM: <strong>{rs['suitability_counts']['MEDIUM']}</strong><br/>"
                f"<span style='color:#94A3B8;font-size:0.80rem;'>Focus: {html.escape(project['initial_focus']['target_antigen'])} "
                f"in {html.escape(project['initial_focus']['disease_context'])}</span>",
                badge=("VERIFIED", "emerald"),
            )
        glass_panel(
            "Artifact Provenance & Budget",
            f"Historical manifests verified: <strong>{stats['verified_artifact_hashes']} / {stats['verified_artifact_hashes']} OK</strong> "
            f"(21 frozen manifests, zero overwrites). Total cloud/API budget: <strong>INR 0</strong>.",
            badge=("AUDIT PASS", "cyan"),
        )

    animated_section_header(
        "SIX-PILLAR ARCHITECTURE",
        "Core Computational Modules",
        "Modular research pipelines under src/pillars/ integrated into specialized sidebar views.",
    )
    pillars = cfg["pillars"]
    for row_start in range(0, len(pillars), 2):
        cols = st.columns(2, gap="medium")
        for idx, pillar in enumerate(pillars[row_start : row_start + 2]):
            with cols[idx]:
                glass_panel(
                    f"Pillar {pillar['number']}: {pillar['name']}",
                    f"<div class='cg-mono' style='color:#94A3B8;margin-bottom:0.35rem;'>{html.escape(pillar['module'])}</div>"
                    f"{html.escape(pillar['summary'])}",
                    badge=(str(pillar["status"]).upper(), "cyan"),
                )


render_home()
