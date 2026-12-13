"""Phase 6 Cloud Inference Execution status page."""

from __future__ import annotations

import streamlit as st

from src.visualization.phase6_views import (
    get_phase6_dir,
    load_phase6_csv,
    load_phase6_json,
    render_p6_csv_download,
    render_phase6_status_banner,
)

st.title("Phase 6: Cloud Inference Execution & Gemma4 Readiness")
st.caption("Audits actual GPU/VRAM, transformers>=5.18.0 gemma4_text compatibility, pinned Hugging Face SHA revision, and per-perturbation statuses.")

render_phase6_status_banner()
cman, cerr = load_phase6_json("phase6_cellgemma_manifest.json")
if cerr:
    st.warning(cerr)
elif cman:
    c1, c2, c3, c4 = st.columns(4)
    c1.metric("Weights Downloaded", str(cman.get("weights_downloaded")))
    c2.metric("Inference Executed", str(cman.get("cellgemma_inference_executed")))
    c3.metric("Gemma4 Compatible", str(cman.get("model_compatibility", {}).get("gemma4_transformers_compatible")))
    c4.metric("Pinned Revision", str(cman.get("model_revision", ""))[:10])
    st.json(cman.get("model_compatibility", {}))

pred_df, perr = load_phase6_csv("phase6_cellgemma_predictions.csv")
if perr:
    st.warning(perr)
elif pred_df is not None:
    st.dataframe(pred_df, use_container_width=True)
    render_p6_csv_download(pred_df, "phase6_cellgemma_predictions.csv")

rep_md = get_phase6_dir() / "phase6_cloud_execution_report.md"
if rep_md.exists():
    st.markdown(rep_md.read_text(encoding="utf-8"))
