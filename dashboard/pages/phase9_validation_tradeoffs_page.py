"""Phase 9 Stage 1 Emission Audit, Predictions, Validation & Six-Antigen Trade-offs."""

from __future__ import annotations

from pathlib import Path
import streamlit as st

from src.visualization.phase9_views import (
    format_nan_honest_table,
    load_phase9_csv,
    load_phase9_json,
    render_phase9_status_banner,
)


def main() -> None:
    st.title("Phase 9: Stage 1 Emission, Validation & Six-Antigen Trade-offs")
    manifest = render_phase9_status_banner()
    if not manifest:
        return

    st.subheader("Stage 1 Target Emission vs. Mean-Global Fallback Summary")
    em_df, _ = load_phase9_csv("phase9_stage1_emission_summary.csv")
    if em_df is not None and not em_df.empty:
        st.dataframe(format_nan_honest_table(em_df), use_container_width=True, hide_index=True)

    st.subheader("All 78 Planned Perturbation x Antigen Prediction Rows")
    pred_df, _ = load_phase9_csv("phase9_cellgemma_predictions.csv")
    if pred_df is not None and not pred_df.empty:
        cats = ["ALL"] + sorted(pred_df["prediction_category"].astype(str).unique().tolist())
        sel_cat = st.selectbox("Filter by Prediction Category (never merging residual with fallback):", cats)
        view_df = pred_df if sel_cat == "ALL" else pred_df[pred_df["prediction_category"].astype(str) == sel_cat]
        st.dataframe(format_nan_honest_table(view_df), use_container_width=True, hide_index=True)

    figs = manifest.get("figures") or []
    for fpath in figs:
        p = Path(fpath)
        if p.exists():
            st.image(str(p), caption="Phase 9 Prediction Category Breakdown & Six-Pillar Comparison (0.70 Surface Ceiling)")

    st.subheader("Dual-Track Independent B-ALL Validation (Residual-Only vs. Full-with-Fallback)")
    val_df, _ = load_phase9_csv("phase9_prediction_validation.csv")
    if val_df is not None and not val_df.empty:
        st.warning(
            "Validation tracks are strictly separated: `strict_genuine_residual_only` includes only genuine Stage 1 residual outputs; "
            "unexecuted rows remain NaN / `not_executed`."
        )
        st.dataframe(format_nan_honest_table(val_df), use_container_width=True, hide_index=True)

    st.subheader("Six-Antigen Trade-off Audit (CD19, CD22, MS4A1, CD79A, CD72, CD276)")
    tr_df, _ = load_phase9_csv("phase9_six_antigen_tradeoffs.csv")
    if tr_df is not None and not tr_df.empty:
        sel_ant = st.multiselect(
            "Filter secondary antigens:",
            sorted(tr_df["secondary_antigen"].astype(str).unique().tolist()),
            default=sorted(tr_df["secondary_antigen"].astype(str).unique().tolist()),
        )
        tr_view = tr_df[tr_df["secondary_antigen"].isin(sel_ant)] if sel_ant else tr_df
        st.dataframe(format_nan_honest_table(tr_view), use_container_width=True, hide_index=True)

    st.subheader("Strict Three-Level Evidence Matrix (RNA vs. Total Protein vs. Surface Epitope)")
    mat_df, _ = load_phase9_csv("phase9_antigen_evidence_matrix.csv")
    if mat_df is not None and not mat_df.empty:
        st.dataframe(format_nan_honest_table(mat_df), use_container_width=True, hide_index=True)

    dec_compat, _ = load_phase9_json("phase9_decoder_compatibility.json")
    if dec_compat:
        with st.expander("Decoder Biological Context & Mismatch Details"):
            st.json(dec_compat)


if __name__ == "__main__":
    main()
