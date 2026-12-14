"""Phase 8 CellGemma Prediction Validation & Conventional B-ALL Computational Benchmark."""

from __future__ import annotations

import streamlit as st

from src.visualization.phase8_views import (
    load_phase8_csv,
    load_phase8_figure,
    render_p8_csv_download,
    render_phase8_status_banner,
)


def main() -> None:
    st.title("Phase 8: Prediction Validation, Conventional B-ALL Benchmark & Trade-Offs")
    render_phase8_status_banner()

    pval_df, _ = load_phase8_csv("phase8_prediction_validation.csv")
    bench_df, _ = load_phase8_csv("phase8_conventional_ball_benchmark.csv")
    net_df, _ = load_phase8_csv("phase8_regulator_antigen_network.csv")
    conc_df, _ = load_phase8_csv("phase8_rna_protein_surface_concordance.csv")
    trade_df, _ = load_phase8_csv("phase8_secondary_antigen_tradeoffs.csv")

    st.subheader("1. CellGemma Prediction Validation (Strict No-Fabrication Rules)")
    if pval_df is not None:
        st.dataframe(pval_df, use_container_width=True, hide_index=True)
        render_p8_csv_download(pval_df, "phase8_prediction_validation.csv")

    fig2 = load_phase8_figure("phase8_conventional_tradeoffs_and_concordance.png")
    if fig2 is not None:
        st.image(str(fig2), caption="Conventional B-ALL Line Heterogeneity and RNA-vs-Total vs Surface-Epitope Concordance (Non-CellGemma)")

    st.subheader("2. Matched Cell-Line RNA -> Total Protein (CCLE) vs Single-Cell Surface Epitope (AbSeq)")
    if conc_df is not None:
        st.dataframe(conc_df, use_container_width=True, hide_index=True)
        render_p8_csv_download(conc_df, "phase8_rna_protein_surface_concordance.csv")

    st.subheader("3. Secondary Antigen Escape & Immune Checkpoint Trade-Off Matrix")
    if trade_df is not None:
        st.dataframe(trade_df, use_container_width=True, hide_index=True)
        render_p8_csv_download(trade_df, "phase8_secondary_antigen_tradeoffs.csv")

    st.subheader("4. Non-CellGemma B-ALL Regulator-Antigen Network & Chronos Dependency")
    if net_df is not None:
        cd19_net = net_df[net_df["target_antigen"] == "CD19"]
        st.dataframe(cd19_net.sort_values(["cohort_id", "bh_fdr"]), use_container_width=True, hide_index=True)
        render_p8_csv_download(net_df, "phase8_regulator_antigen_network.csv")

    st.subheader("5. GSE191007 Line-Resolved Heterogeneity (`697` vs `NALM6` vs `Reh`)")
    if bench_df is not None:
        st.dataframe(bench_df, use_container_width=True, hide_index=True)
        render_p8_csv_download(bench_df, "phase8_conventional_ball_benchmark.csv")


main()
