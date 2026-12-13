"""Streamlit page 10: Cross-Dataset Validation, RNA-Protein Concordance, and Reproducibility."""

from __future__ import annotations

import pandas as pd
import streamlit as st

from src.visualization.phase2_phase3_views import load_phase3_artifacts


def render_page() -> None:
    st.title("Cross-Dataset Validation and Reproducibility (Phase 3)")
    st.caption(
        "Evaluates whether CD19 transcriptional correlates and differential-expression signatures reproduce "
        "across independent patient cohorts, B-cell lines, and total proteomics without merging incompatible matrices."
    )

    p3 = load_phase3_artifacts()
    pair_df = p3["pairwise_validation"]
    r2p_df = p3["rna_to_total_protein"]
    manifest = p3["phase3_manifest"]

    if manifest is None and pair_df.empty and r2p_df.empty:
        st.warning(
            "Phase 3 validation outputs are not yet generated. "
            "Run `python -m src.baseline.cross_dataset_validation` after Phase 2."
        )
        return

    st.subheader("Pairwise Independent Dataset Replication")
    if pair_df.empty:
        st.info("No cross-dataset validation pairs available.")
    else:
        st.dataframe(pair_df, width="stretch", hide_index=True)
        st.download_button(
            "Download Pairwise Validation CSV",
            data=pair_df.to_csv(index=False).encode("utf-8"),
            file_name="cross_dataset_pairwise_validation.csv",
            mime="text/csv",
        )

    st.markdown("---")
    st.subheader("RNA-to-Total-Protein Concordance (DepMap 24Q4 RNA vs. CCLE 2020 Proteomics)")
    st.info(
        "CCLE TMT-MS3 measures whole-cell lysate total protein abundance, not CAR-T accessible cell-surface protein. "
        "High RNA-to-total-protein correlation does not substitute for surface proteomics or flow cytometry."
    )
    if r2p_df.empty:
        st.info("RNA-to-total-protein comparison table unavailable.")
    else:
        st.dataframe(r2p_df, width="stretch", hide_index=True)
        r2p_figs = [p for p in p3["figures"] if p.name == "rna_vs_total_protein_concordance.png"]
        if r2p_figs:
            st.image(str(r2p_figs[0]), caption="DepMap RNA vs. CCLE Total Lysate Protein Spearman Correlation")

    st.markdown("---")
    st.subheader("Pipeline Reproducibility and Audit Trail")
    if manifest:
        audit_rows = [
            {"Field": "Generated UTC", "Value": manifest.get("generated_at_utc")},
            {"Field": "Python Version", "Value": manifest.get("python_version")},
            {"Field": "Platform", "Value": manifest.get("platform")},
            {"Field": "Random Seed", "Value": manifest.get("random_seed")},
            {"Field": "CellGemma Inference Executed", "Value": manifest.get("cellgemma_inference_executed")},
            {"Field": "Saved Figures", "Value": len(manifest.get("figures", []))},
        ]
        st.dataframe(pd.DataFrame(audit_rows), width="stretch", hide_index=True)


render_page()
