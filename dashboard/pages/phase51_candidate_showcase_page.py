"""Phase 51 Candidate Showcase, Antigen Escape & CellGemma Intelligence Atlas."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import streamlit as st

from dashboard.ui_components import (
    animated_section_header,
    candidate_card,
    interactive_data_table,
    research_module_header,
    scientific_chart_container,
    scientific_disclaimer,
)
from src.visualization.phase51_charts import (
    chart_cellgemma_benchmark,
    chart_collateral_tradeoff_interactive,
    chart_gse153697_escape,
    chart_gse73578_patient_ms4a1,
    chart_l0_l7_priority_bar,
    chart_p29_vs_v2_scores,
    chart_probeset_forest_gse78234,
    chart_rna_vs_abseq_gse302493,
    chart_safety_atlas_10antigens,
)


def main() -> None:
    research_module_header(
        "CANDIDATE INTELLIGENCE & VISUAL ATLAS",
        "Five-Candidate Showcase, Escape Heterogeneity & CellGemma Audit",
        "Interactive evidence synthesis drawn verbatim from verified Phase 27-50 outputs. "
        "Zero scores modified; CellGemma contribution strictly 0.00.",
        badges=[
            ("PHASE 50 L0-L7", "cyan"),
            ("CELLGEMMA WEIGHT 0.00", "violet"),
            ("AWAITING SURFACE FLOW", "amber"),
        ],
    )
    scientific_disclaimer(
        "GO denotes prospective laboratory validation ONLY (L1 RNA evidence), never experimental success "
        "or clinical efficacy. Entinostat -> CD22 and Romidepsin -> CD22 remain L1 candidates; "
        "Panobinostat -> MS4A1/CD22 remain HOLD; Dexamethasone -> CD33 remains NO-GO."
    )

    p50_dec = Path("reports/phase50/phase50_l0_l7_priority_decisions.csv")
    if p50_dec.exists():
        df = pd.read_csv(p50_dec)
        animated_section_header("PRIORITY PORTFOLIO", "Phase 50 Priority Candidate Cards", "Actual L0-L7 ceiling, RNA evidence, and unresolved experimental gates.")
        cols = st.columns(2, gap="medium")
        for idx, r in enumerate(df.itertuples()):
            with cols[idx % 2]:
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

    c_l0 = chart_l0_l7_priority_bar()
    if c_l0 is not None:
        scientific_chart_container(
            "L0-L7 Evidence Ceiling vs Experimental Proof Thresholds",
            "Dashed amber = L4 (post-treatment surface protein); dashed cyan = L6 (functional CAR-T killing). Zero candidates reach L4-L7 yet.",
            lambda: st.altair_chart(c_l0, width="stretch"),
        )

    tabs = st.tabs([
        "Antigen Escape & AbSeq",
        "Drug Discovery & Probesets",
        "CellGemma Audit (Weight 0)",
        "Patient Trajectories & Safety",
    ])
    with tabs[0]:
        col1, col2 = st.columns(2, gap="medium")
        c_ab = chart_rna_vs_abseq_gse302493()
        c_sc = chart_gse153697_escape()
        with col1:
            if c_ab is not None:
                scientific_chart_container(
                    "GSE302493 Baseline RNA vs BD AbSeq Surface (21,522 Cells)",
                    "Untreated adult B-ALL PDLTC (n=1 model, NOT post-drug). CD33 shows 92.9% surface vs 7.0% scRNA detection.",
                    lambda: st.altair_chart(c_ab, width="stretch"),
                )
        with col2:
            if c_sc is not None:
                scientific_chart_container(
                    "GSE153697 FACS-Sorted Antigen-Zero Heterogeneity",
                    "n=1 patient only. Zero scRNA counts reflect dropout + transcriptional loss, NOT surface protein negativity.",
                    lambda: st.altair_chart(c_sc, width="stretch"),
                )
        c_col = chart_collateral_tradeoff_interactive()
        if c_col is not None:
            scientific_chart_container(
                "CD22 Gain vs PAX5 B-Cell Identity Collateral Tradeoff",
                "Green = class-I selective HDACi (Entinostat, Romidepsin); coral = pan-HDACi (Panobinostat, Givinostat, Vorinostat).",
                lambda: st.altair_chart(c_col, width="stretch"),
            )

    with tabs[1]:
        col1, col2 = st.columns(2, gap="medium")
        c_p29 = chart_p29_vs_v2_scores()
        c_prb = chart_probeset_forest_gse78234()
        with col1:
            if c_p29 is not None:
                scientific_chart_container(
                    "Phase 29 (Frozen) vs Phase 46-47 v2 Score Delta",
                    "Direct comparison of top queue entries showing penalty corrections without altering frozen Phase 29 files.",
                    lambda: st.altair_chart(c_p29, width="stretch"),
                )
        with col2:
            if c_prb is not None:
                scientific_chart_container(
                    "GSE78234 MS4A1 Probeset Forest Plot (KOPN-8 vs REH/SEM)",
                    "All 4 KOPN-8 probesets rise (+2.6 to +2.9 log2); REH and SEM probesets straddle zero (I^2 = 98.8%).",
                    lambda: st.altair_chart(c_prb, width="stretch"),
                )
        p49_mech = Path("reports/phase49/phase49_mechanisms_table.csv")
        if p49_mech.exists():
            interactive_data_table(pd.read_csv(p49_mech), key="show_mech", export_name="phase49_mechanisms_table.csv", search_label="Search mechanisms or genes")

    with tabs[2]:
        c_cg = chart_cellgemma_benchmark()
        if c_cg is not None:
            scientific_chart_container(
                "CellGemma Stage 1 Multi-Signature Overlap Benchmark (Weight = 0.00)",
                "Same-line NALM6 baseline expression confounds overlap OR=1.77 against GSE297397; NOT validated for antigen-restoration ranking.",
                lambda: st.altair_chart(c_cg, width="stretch"),
            )
        p28_p = Path("reports/phase28/phase28_qc_summary.csv")
        if p28_p.exists():
            interactive_data_table(pd.read_csv(p28_p), key="cg_p28_qc", export_name="phase28_qc_summary.csv", search_label="Filter 17 Stage 1 targets")

    with tabs[3]:
        col1, col2 = st.columns(2, gap="medium")
        c_pat = chart_gse73578_patient_ms4a1()
        c_saf = chart_safety_atlas_10antigens()
        with col1:
            if c_pat is not None:
                scientific_chart_container(
                    "GSE73578 Primary B-ALL GC Patient Trajectories (MS4A1, n=36)",
                    "Glucocorticoid monotherapy in vivo (NOT HDACi); patient median reaches +1.05 log2 at 24 h (65.6% up >= +0.585).",
                    lambda: st.altair_chart(c_pat, width="stretch"),
                )
        with col2:
            if c_saf is not None:
                scientific_chart_container(
                    "Expanded Safety Atlas: GTEx Non-Lymphoid RNA Breadth",
                    "Normal-tissue RNA only — NOT proven clinical toxicity. CD33 carries priority myeloid risk (HPA DC 213.7 nTPM).",
                    lambda: st.altair_chart(c_saf, width="stretch"),
                )


main()
