"""Phase 12 Cloud Inference Recovery, Execution Decision & Prediction Validation Page."""

from __future__ import annotations

from pathlib import Path
import pandas as pd
import streamlit as st

from src.visualization.phase12_views import (
    format_nan_honest_table,
    format_phase9_status_pill,
    load_phase12_csv,
    load_phase12_json,
    load_phase12_text,
    render_phase12_decision_banner,
)


def main() -> None:
    st.title("Phase 12: CellGemma Cloud Recovery & Prediction Validation")
    st_json = render_phase12_decision_banner()
    if not st_json:
        return

    pf = st_json.get("preflight") or {}
    dec = st_json.get("decision") or {}
    lr = st_json.get("model_loading_report") or {}

    c1, c2, c3, c4 = st.columns(4)
    c1.metric("Phase 11 Found in Git", str(st_json.get("phase11_implemented", False)))
    c2.metric("Weights Downloaded / Loaded", f"{lr.get('weights_downloaded', False)} / {lr.get('model_loaded', False)}")
    c3.metric("Executed Perturbations", f"{dec.get('executed_perturbations', 0)}/{dec.get('planned_perturbations', 13)}")
    c4.metric(
        "Genuine Residual / Fallback",
        f"{dec.get('genuine_residual_rows', 0)} / {dec.get('mean_global_fallback_rows', 0)}",
    )

    st.subheader("Status Classification Ledger (Implemented vs. Locally Tested vs. Cloud Executed)")
    st_map = st_json.get("status_classification") or {}
    if st_map:
        st.dataframe(
            pd.DataFrame(
                [
                    {"Item": k.replace("_", " ").title(), "Status Key": v, "Badge": format_phase9_status_pill(v)}
                    for k, v in st_map.items()
                ]
            ),
            use_container_width=True,
            hide_index=True,
        )

    figs = st_json.get("figures") or []
    for fp in figs:
        p = Path(fp)
        if p.exists():
            st.image(str(p), caption="Phase 12 Cloud VRAM Envelope vs Candidate Ranking Integrity")

    st.subheader("Stage 1 Target Emissions & Predictions Table (`NaN` Preserved Cleanly)")
    em_df, _ = load_phase12_csv("phase12_stage1_emission_summary.csv")
    if em_df is not None and not em_df.empty:
        st.dataframe(format_nan_honest_table(em_df), use_container_width=True, hide_index=True)

    pred_df, _ = load_phase12_csv("phase12_predictions.csv")
    if pred_df is not None and not pred_df.empty:
        st.dataframe(format_nan_honest_table(pred_df.head(24)), use_container_width=True, hide_index=True)

    val_md, _ = load_phase12_text("phase12_validation_report.md")
    if val_md:
        st.markdown(val_md)

    val_df, _ = load_phase12_csv("phase12_validation_metrics.csv")
    if val_df is not None and not val_df.empty:
        st.dataframe(format_nan_honest_table(val_df), use_container_width=True, hide_index=True)

    with st.expander("Hardware, Preflight & Model Loading Telemetry JSON"):
        st.json({"preflight": pf, "model_loading_report": lr, "decision": dec})


if __name__ == "__main__":
    main()
