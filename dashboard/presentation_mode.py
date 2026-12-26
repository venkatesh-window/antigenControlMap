"""Phase 51 dedicated 11-scene Presentation Mode for 1920x1080 screen recording.

Hides sidebar and toolbar chrome cleanly, maximizes readable typography and interactive
Altair charts, never fabricates results, and provides unobtrusive navigation + exit controls.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import streamlit as st

from dashboard.theme import inject_presentation_chrome
from dashboard.ui_components import (
    animated_metric_card,
    animated_section_header,
    candidate_card,
    empty_state_panel,
    render_cinematic_hero,
    scientific_chart_container,
    scientific_disclaimer,
    workflow_timeline,
)
from src.visualization.phase51_charts import (
    chart_cellgemma_benchmark,
    chart_collateral_tradeoff_interactive,
    chart_gse153697_escape,
    chart_l0_l7_priority_bar,
    chart_p29_vs_v2_scores,
    chart_rna_vs_abseq_gse302493,
    chart_safety_atlas_10antigens,
    load_platform_live_stats,
)

SCENES: tuple[str, ...] = (
    "1. Cinematic Introduction",
    "2. Research Overview",
    "3. Antigen Escape Problem",
    "4. CellGemma Analysis",
    "5. Drug Discovery Workflow",
    "6. Candidate Comparison",
    "7. Safety Analysis",
    "8. Phase 50 Experimental Validation",
    "9. Flow Cytometry & Surface Antigen",
    "10. CAR-T Functional Validation",
    "11. Limitations & Conclusion",
)


def _default_workflow_stages() -> list[dict[str, str]]:
    return [
        {"title": "Antigen Escape Discovery", "state": "done", "badge": "COMPLETE", "detail": "GSE153697, GSE302493, Mendeley relapse cohorts"},
        {"title": "Gene Expression Analysis", "state": "done", "badge": "COMPLETE", "detail": "GSE297397, GSE234091, GSE78234, GSE73578"},
        {"title": "CellGemma Context Audit", "state": "done", "badge": "WEIGHT 0.00", "detail": "17 Stage 1 targets QC'd; out-of-context"},
        {"title": "Drug-Target Integration", "state": "done", "badge": "COMPLETE", "detail": "ChEMBL MoA + 296 hypotheses cataloged"},
        {"title": "Candidate Prioritization", "state": "done", "badge": "COMPLETE", "detail": "Frozen P29, P46-47 v2, P49 & P50 L0-L7"},
        {"title": "Safety Evaluation", "state": "partial", "badge": "RNA / IHC ONLY", "detail": "GTEx + HPA + DepMap CN; tox unresolved"},
        {"title": "Experimental Validation", "state": "await", "badge": "AWAITING DATA", "detail": "Phase 50 protocol & 4 templates ready"},
        {"title": "Surface Restoration", "state": "await", "badge": "AWAITING DATA", "detail": "Requires calibrated post-washout MESF flow"},
        {"title": "CAR-T Functional Gain", "state": "await", "badge": "AWAITING DATA", "detail": "Carryover-free donor co-culture required"},
    ]


def render_presentation_mode() -> None:
    """Render full-screen 11-scene curated demonstration path using genuine project data."""
    inject_presentation_chrome()
    idx = int(st.session_state.get("cg_pres_scene", 0))
    idx = max(0, min(len(SCENES) - 1, idx))

    top_l, top_m, top_r = st.columns([1.2, 3.6, 1.2])
    with top_l:
        st.markdown(f'<div class="cg-pres-stage">SCENE {idx + 1:02d} / {len(SCENES):02d}</div>', unsafe_allow_html=True)
    with top_m:
        chosen = st.selectbox(
            "Jump to scene",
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
        if st.button("Exit Presentation", key="cg_pres_exit", width="stretch"):
            st.session_state["cg_presentation_mode"] = False
            st.rerun()

    st.progress((idx + 1) / len(SCENES))
    stats = load_platform_live_stats()

    if idx == 0:
        render_cinematic_hero(
            eyebrow="AI BIOTECHNOLOGY RESEARCH PLATFORM",
            title="CellGemma-Guided Discovery of Drugs That Restore CAR-T Target Antigens",
            subtitle="From single-cell antigen escape and class-I HDACi transcriptomics to calibrated flow-cytometry readiness and carryover-controlled CAR-T validation in treatment-resistant B-ALL.",
            badges=[("PHASES 0-50 VERIFIED", "emerald"), ("CELLGEMMA WEIGHT 0.00", "violet"), ("AWAITING LAB DATA", "amber")],
        )
    elif idx == 1:
        animated_section_header("SCENE 02", "Platform Research Overview", "Live verified metrics computed from existing repository outputs.")
        c1, c2, c3, c4 = st.columns(4)
        with c1:
            animated_metric_card("Integrated Datasets", stats["datasets_inventoried"], "GEO, PDX, AbSeq & proteomics", tone="cyan", delay_ms=0)
        with c2:
            animated_metric_card("Genes Profiled", f"{stats['genes_profiled_max']:,}", "GSE234091 max feature count", tone="violet", delay_ms=60)
        with c3:
            animated_metric_card("Drug-Antigen Hypotheses", stats["drug_antigen_hypotheses"], f"{stats['unique_drug_candidates']} unique compounds", tone="emerald", delay_ms=120)
        with c4:
            animated_metric_card("Verified Artifact Hashes", stats["verified_artifact_hashes"], "21 frozen historical manifests", tone="amber", delay_ms=180)
    elif idx == 2:
        animated_section_header("SCENE 03", "The Antigen Escape & RNA-Surface Decoupling Problem", "Bulk RNA never proves intact cell-surface target antigen across every clone.")
        a, b = st.columns(2, gap="large")
        ca, cb = chart_rna_vs_abseq_gse302493(), chart_gse153697_escape()
        with a:
            if ca is not None:
                scientific_chart_container("GSE302493 Baseline RNA vs BD AbSeq (21,522 Cells)", "CD33: 92.9% surface vs 7.0% scRNA.", lambda: st.altair_chart(ca, width="stretch"))
        with b:
            if cb is not None:
                scientific_chart_container("GSE153697 Sorted Escape Populations (n=1 Patient)", "Dropout inflates zero RNA counts.", lambda: st.altair_chart(cb, width="stretch"))
    elif idx == 3:
        animated_section_header("SCENE 04", "CellGemma Stage 1 Intelligence Audit", "Transparent technical evaluation keeping CellGemma weight strictly at 0.00.")
        ccg = chart_cellgemma_benchmark()
        if ccg is not None:
            scientific_chart_container("Multi-Signature Overlap Benchmark (Fisher OR)", "Same-line NALM6 expression confounds overlap; B-ALL-matched decoder still unavailable.", lambda: st.altair_chart(ccg, width="stretch"))
        scientific_disclaimer("CellGemma Stage 1 executed technically on 17 NALM6 targets, but remains zero-weight pending independent matched-decoder validation.")
    elif idx == 4:
        animated_section_header("SCENE 05", "End-to-End 9-Stage Research Workflow", "Clear visual separation between completed computational stages and pending wet-lab validation.")
        workflow_timeline(_default_workflow_stages())
        cp = chart_p29_vs_v2_scores()
        if cp is not None:
            scientific_chart_container("Phase 29 (Frozen) vs Phase 46-47 v2 Score Audit", "Zero historical artifacts overwritten.", lambda: st.altair_chart(cp, width="stretch"))
    elif idx == 5:
        animated_section_header("SCENE 06", "Priority Candidate Comparison (Phase 50)", "Five core candidates evaluated on the L0-L7 evidence ladder without auto-promotion.")
        dec_p = Path("reports/phase50/phase50_l0_l7_priority_decisions.csv")
        if dec_p.exists():
            cols = st.columns(2, gap="medium")
            for i, r in enumerate(pd.read_csv(dec_p).itertuples()):
                with cols[i % 2]:
                    candidate_card(drug=str(r.drug), antigen=str(r.target_antigen), decision=str(r.decision), level_code=str(r.evidence_level_code), rna_summary=str(r.rna_evidence), model=str(r.cell_model), caveat=str(r.reason), scope=str(r.decision_scope))
    elif idx == 6:
        animated_section_header("SCENE 07", "Normal-Tissue Safety & Collateral Identity Risk", "CD33 myeloid expression priority and class-I vs pan-HDACi B-cell identity comparison.")
        a, b = st.columns(2, gap="large")
        cs, cc = chart_safety_atlas_10antigens(), chart_collateral_tradeoff_interactive()
        with a:
            if cs is not None:
                scientific_chart_container("GTEx v8 Non-Lymphoid RNA Breadth", "RNA only — NOT proven clinical toxicity.", lambda: st.altair_chart(cs, width="stretch"))
        with b:
            if cc is not None:
                scientific_chart_container("CD22 Gain vs PAX5 Identity Collateral Risk", "Class-I spares CD19; pan-HDACi suppresses PAX5/CD19 in key models.", lambda: st.altair_chart(cc, width="stretch"))
    elif idx == 7:
        animated_section_header("SCENE 08", "Phase 50 Executable Experimental Validation Program", "Pre-registered endpoints EP1-EP5 across n>=3 independent biological replicates (n=4 preferred).")
        p_prog = Path("reports/phase50/phase50_experimental_program.csv")
        if p_prog.exists():
            st.dataframe(pd.read_csv(p_prog), width="stretch", hide_index=True)
        cl = chart_l0_l7_priority_bar()
        if cl is not None:
            scientific_chart_container("Current Evidence Ceiling vs L4/L6 Proof Thresholds", "Zero candidates have crossed L4 yet.", lambda: st.altair_chart(cl, width="stretch"))
    elif idx == 8:
        animated_section_header("SCENE 09", "Flow Cytometry & Calibrated Surface-Antigen Readiness", "Pure-Python FCS 2.0/3.0/3.1 parser, spillover QC, singlet/live gating & MESF bead regression.")
        empty_state_panel("Awaiting real post-treatment FCS files", "Zero public post-HDACi B-ALL .fcs or Quantibrite MESF datasets exist across GEO, PRIDE, Zenodo, Figshare, or BioStudies. Use the Phase 50 Flow Studio to ingest real lab files.")
    elif idx == 9:
        animated_section_header("SCENE 10", "Carryover-Controlled CAR-T Functional Validation", "4-factor killing attribution separating antigen density gain, direct toxicity, KO-NEG susceptibility, and drug carryover.")
        empty_state_panel("Awaiting real donor-replicated CAR-T co-culture data", "Mandatory controls: untreated, vehicle, washout, KO-NEG, UTD, CAR-T-only, direct-drug-only, and conditioned washout supernatant (<= +5 pp carryover threshold).")
    else:
        animated_section_header("SCENE 11", "Final Scientific Limitations & Proof Required", "Computational triage is complete; wet-lab validation is the decisive milestone.")
        scientific_disclaimer(
            "Final proof of CAR-T antigen restoration requires: (1) increased target-antigen expression, "
            "(2) increased and durable post-washout calibrated cell-surface density (MESF/ABC) without collateral "
            "CD19/PAX5/EBF1 loss, and (3) improved donor-replicated CAR-T killing free of direct drug toxicity or carryover."
        )
        c1, c2, c3 = st.columns(3)
        with c1:
            animated_metric_card("Phase 50 GO (Lab Only)", "2", "Entinostat & Romidepsin -> CD22 (L1)", tone="emerald")
        with c2:
            animated_metric_card("HOLD", "2", "Panobinostat -> MS4A1 & CD22", tone="amber")
        with c3:
            animated_metric_card("NO-GO", "1", "Dexamethasone -> CD33 (myeloid risk)", tone="coral")

    st.markdown("<div style='height:0.8rem'></div>", unsafe_allow_html=True)
    b1, _, b2 = st.columns([1.2, 3.6, 1.2])
    with b1:
        if st.button("Previous Scene", disabled=(idx == 0), key="cg_pres_prev", width="stretch"):
            st.session_state["cg_pres_scene"] = idx - 1
            st.rerun()
    with b2:
        if st.button("Next Scene", type="primary", disabled=(idx == len(SCENES) - 1), key="cg_pres_next", width="stretch"):
            st.session_state["cg_pres_scene"] = idx + 1
            st.rerun()
