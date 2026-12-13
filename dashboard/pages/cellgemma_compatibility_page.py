"""CellGemma model compatibility inventory and decoder coverage view (no live inference)."""

from __future__ import annotations

import pandas as pd
import streamlit as st

from config.settings import PROJECT_ROOT
from dashboard.components import load_cached_project_config


def render_page() -> None:
    st.title("CellGemma Compatibility Inventory")
    st.caption(
        "Verified technical assessment of Google DeepMind's CellGemma (google/cellgemma-e4b) "
        "for Phase 2-5 compatibility. Model inference is NOT executed in Phase 0 or Phase 1."
    )

    cfg = load_cached_project_config()
    cg = cfg["cellgemma"]

    st.info(
        "Compatibility Check Only: No CellGemma weights are downloaded or committed to Git, and no "
        "predictions are generated in Phase 0-1. Note that no B-ALL-specific ExpressionDecoder exists."
    )

    m1, m2, m3, m4 = st.columns(4)
    m1.metric("Model ID", cg["model_id"])
    m2.metric("License", cg["license"])
    m3.metric("Total / Effective Params", "8B / 4.5B")
    m4.metric("Verified Decoders", "13")

    st.subheader("Verified Pretrained ExpressionDecoders & Target Gene Coverage")
    decoder_rows = [
        {"Decoder": "tahoe", "Assay Type": "Single-cell drug screen", "Cell Context": "Tahoe-100M cancer cell lines", "Decoder Genes": 19720, "CD19/CD22/MS4A1/CD79A": "All present", "Missing Key Targets": "None", "B-ALL Direct Match": "No (solid/pan-cancer focus)"},
        {"Decoder": "sciplex", "Assay Type": "Single-cell drug screen", "Cell Context": "A549, K562, MCF7", "Decoder Genes": 18947, "CD19/CD22/MS4A1/CD79A": "All present", "Missing Key Targets": "None", "B-ALL Direct Match": "No (K562 is CML)"},
        {"Decoder": "emeraldbay", "Assay Type": "Single-cell drug screen", "Cell Context": "EmeraldBay cancer pharmacology", "Decoder Genes": 19860, "CD19/CD22/MS4A1/CD79A": "All present", "Missing Key Targets": "None", "B-ALL Direct Match": "No"},
        {"Decoder": "l1000", "Assay Type": "Bulk microarray/L1000", "Cell Context": "LINCS L1000 cancer lines", "Decoder Genes": 11923, "CD19/CD22/MS4A1/CD79A": "All present", "Missing Key Targets": "CD276, SPPL3", "B-ALL Direct Match": "No (bulk assay; do not mix with scRNA)"},
        {"Decoder": "k562", "Assay Type": "Single-cell CRISPRi", "Cell Context": "K562 (CML)", "Decoder Genes": 18238, "CD19/CD22/MS4A1/CD79A": "All present", "Missing Key Targets": "None", "B-ALL Direct Match": "No (myeloid/erythroid CML)"},
        {"Decoder": "jurkat", "Assay Type": "Single-cell CRISPRi", "Cell Context": "Jurkat (T-ALL)", "Decoder Genes": 18238, "CD19/CD22/MS4A1/CD79A": "All present", "Missing Key Targets": "None", "B-ALL Direct Match": "No (T-cell lineage, not B-ALL)"},
        {"Decoder": "hepg2", "Assay Type": "Single-cell CRISPRi", "Cell Context": "HepG2 (Hepatocellular)", "Decoder Genes": 18238, "CD19/CD22/MS4A1/CD79A": "All present", "Missing Key Targets": "None", "B-ALL Direct Match": "No"},
        {"Decoder": "rpe1", "Assay Type": "Single-cell CRISPRi", "Cell Context": "RPE1 (Retinal epithelial)", "Decoder Genes": 18238, "CD19/CD22/MS4A1/CD79A": "All present", "Missing Key Targets": "None", "B-ALL Direct Match": "No"},
        {"Decoder": "norman", "Assay Type": "Single-cell CRISPRa", "Cell Context": "K562 combinatorial CRISPRa", "Decoder Genes": 18149, "CD19/CD22/MS4A1/CD79A": "All present", "Missing Key Targets": "None", "B-ALL Direct Match": "No (CML)"},
        {"Decoder": "vcc", "Assay Type": "Single-cell CRISPR KD", "Cell Context": "Human embryonic stem cells", "Decoder Genes": 18080, "CD19/CD22/MS4A1/CD79A": "All present", "Missing Key Targets": "None", "B-ALL Direct Match": "No"},
        {"Decoder": "parse", "Assay Type": "Single-cell cytokine", "Cell Context": "PBMC 10M (includes normal B cells)", "Decoder Genes": 18330, "CD19/CD22/MS4A1/CD79A": "All present", "Missing Key Targets": "None", "B-ALL Direct Match": "Partial (healthy PBMCs, not B-ALL)"},
        {"Decoder": "dong", "Assay Type": "Single-cell cytokine", "Cell Context": "PBMC cytokine stimulation", "Decoder Genes": 14985, "CD19/CD22/MS4A1/CD79A": "All present", "Missing Key Targets": "None", "B-ALL Direct Match": "Partial (healthy PBMCs)"},
        {"Decoder": "tisch", "Assay Type": "Single-cell clinical TME", "Cell Context": "TISCH2 patient tumor cohorts", "Decoder Genes": 18542, "CD19/CD22/MS4A1/CD79A": "All present", "Missing Key Targets": "None", "B-ALL Direct Match": "Context-dependent (check TME cohorts)"},
    ]
    st.dataframe(pd.DataFrame(decoder_rows), width="stretch", hide_index=True)

    compat_doc = PROJECT_ROOT / "docs" / "cellgemma_compatibility.md"
    if compat_doc.exists():
        with st.expander("Full CellGemma Compatibility Report (docs/cellgemma_compatibility.md)", expanded=False):
            st.markdown(compat_doc.read_text(encoding="utf-8"))


render_page()
