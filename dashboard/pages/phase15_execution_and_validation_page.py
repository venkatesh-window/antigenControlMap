"""Streamlit page for Phase 15 CellGemma compatibility, preflight, validation & drug-route ablations."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import streamlit as st

from config.settings import get_settings


def _load_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8")) if path.exists() else {}


def _load_csv(path: Path) -> pd.DataFrame:
    return pd.read_csv(path) if path.exists() else pd.DataFrame()


def render() -> None:
    cfg = get_settings()
    rep15 = cfg.reports_dir / "phase15"

    st.title("Phase 15: CellGemma Compatibility, Preflight & Scientific Validation")
    st.caption(
        "Zero-budget (INR 0) compatibility verification, free-cloud execution readiness, non-CellGemma "
        "baseline validation, Monte Carlo random-baseline comparisons, and biological gap tracking."
    )

    inf_man = _load_json(rep15 / "phase15_inference_manifest.json")
    comp = _load_json(rep15 / "phase15_compatibility_audit.json")
    mc = _load_json(rep15 / "phase15_random_baseline_mc.json")
    gaps = _load_json(rep15 / "phase15_bio_gaps_summary.json")

    c1, c2, c3, c4 = st.columns(4)
    c1.metric("CellGemma Status", str(inf_man.get("execution_status", "NOT EXECUTED")))
    c2.metric("B-ALL Decoder Exists", "No (0/13)")
    c3.metric("Live Pinned SHA Match", "Yes" if (comp.get("live_repo") or {}).get("matches_pinned_revision") else "Check")
    c4.metric("Surface Restoration Proven", "False")

    st.warning(
        "Local execution outcome: "
        + str(inf_man.get("outcome_code", "BLOCKED_LOCAL_CPU_TORCH_AND_LOW_VRAM_GPU"))
        + ". Zero fabricated predictions exist; run notebooks/phase15_colab_cellgemma_pilot.ipynb or "
        "notebooks/phase15_kaggle_cellgemma_pilot.ipynb on a free T4 GPU to execute real inference."
    )

    tab1, tab2, tab3, tab4 = st.tabs([
        "Compatibility & Memory",
        "Validation & Baselines",
        "Drug Routes & Ablation",
        "Biological Gaps & Exports",
    ])

    with tab1:
        st.subheader("13-Decoder Architecture & 22-Gene Coverage")
        st.dataframe(_load_csv(rep15 / "phase15_decoder_tensor_audit.csv"), use_container_width=True)
        st.subheader("Tokenizer, kg_sentences & GSE153670 top_k=1000 Visibility")
        st.dataframe(_load_csv(rep15 / "phase15_gene_token_compatibility.csv"), use_container_width=True)
        fig1 = rep15 / "figures" / "p15_fig1_memory_and_prompt_visibility.png"
        if fig1.exists():
            st.image(str(fig1), caption="Verified CellGemma E4B VRAM math and 22-gene prompt visibility.")

    with tab2:
        st.subheader("Non-CellGemma Independent B-ALL Empirical Benchmarks (CellGemma = NOT EXECUTED)")
        st.dataframe(_load_csv(rep15 / "phase15_baseline_benchmark.csv"), use_container_width=True)
        st.subheader("Pilot Gene-Level Validation Slots (NaN Preserved)")
        st.dataframe(_load_csv(rep15 / "phase15_prediction_validation_table.csv"), use_container_width=True)
        fig3 = rep15 / "figures" / "p15_fig3_empirical_ball_benchmarks.png"
        if fig3.exists():
            st.image(str(fig3), caption="Empirical sample-level CD19 RNA log2FC benchmarks across independent B-ALL cohorts.")

    with tab3:
        st.subheader("Route 1 (Direct) vs Route 2 (Regulator-Mediated) — 85 Compounds")
        st.dataframe(_load_csv(rep15 / "phase15_drug_route_comparison.csv"), use_container_width=True)
        st.subheader("Leave-One-Component-Out Ablation Study")
        st.dataframe(_load_csv(rep15 / "phase15_drug_ablation_study.csv"), use_container_width=True)
        if mc:
            st.json({
                "mc_drugs_grade_c_85": mc.get("mc_drugs_grade_c_85"),
                "mc_regulators_all5_21": mc.get("mc_regulators_all5_21"),
                "mc_regulators_grade_a_2_21": mc.get("mc_regulators_grade_a_2_21"),
                "important_caveat": mc.get("important_caveat"),
            })
        fig2 = rep15 / "figures" / "p15_fig2_mc_baseline_and_ablation.png"
        if fig2.exists():
            st.image(str(fig2), caption="Observed Top-5 recovery vs 30,000-draw Monte Carlo random baseline and Route 2 ablation.")

    with tab4:
        st.subheader("RNA vs Total Protein vs Surface Protein Evidence Matrix")
        st.dataframe(_load_csv(rep15 / "phase15_modality_evidence_matrix.csv"), use_container_width=True)
        st.subheader("Partner Wet-Lab Experiment Matrix (WL-01 to WL-05)")
        st.dataframe(_load_csv(rep15 / "phase15_wetlab_experiment_plan.csv"), use_container_width=True)
        if gaps:
            st.subheader("ENA/SRA Raw FASTQ Probe (PRJNA643723 / GSE153697) & Cytobank Gates")
            st.json(gaps)
        st.subheader("Download Reports")
        for fname in ("phase15_baseline_benchmark.csv", "phase15_drug_ablation_study.csv", "phase15_modality_evidence_matrix.csv", "phase15_wetlab_experiment_plan.csv"):
            fp = rep15 / fname
            if fp.exists():
                st.download_button(f"Download {fname}", data=fp.read_bytes(), file_name=fname, mime="text/csv")


render()
