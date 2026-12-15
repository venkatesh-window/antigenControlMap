"""Phase 10 Cloud Execution Preflight, Model Feasibility Decision & Research Closure Page."""

from __future__ import annotations

from pathlib import Path
import pandas as pd
import streamlit as st

from src.visualization.phase10_views import (
    format_nan_honest_table,
    format_phase9_status_pill,
    load_phase10_csv,
    load_phase10_json,
    render_phase10_decision_banner,
)


def main() -> None:
    st.title("Phase 10: Cloud Execution & CellGemma Feasibility Decision")
    manifest = render_phase10_decision_banner()
    if not manifest:
        return

    pf = manifest.get("preflight") or {}
    dec = manifest.get("feasibility_decision") or {}

    c1, c2, c3, c4 = st.columns(4)
    c1.metric("Preflight Verdict", str(pf.get("feasibility_verdict", "unknown")))
    c2.metric("Weights Loaded", f"{manifest.get('weights_downloaded', False)} / {manifest.get('model_loaded', False)}")
    c3.metric("Executed Perturbations", f"{manifest.get('executed_perturbations', 0)}/{manifest.get('planned_perturbations', 13)}")
    c4.metric(
        "Genuine Residual / Fallback",
        f"{manifest.get('genuine_residual_prediction_rows', 0)} / {manifest.get('mean_global_fallback_rows', 0)}",
    )

    st.subheader("Verified Pinned Model & Memory Breakdown (`google/cellgemma-e4b`)")
    up, _ = load_phase10_json("phase10_upstream_requirements.json")
    if up:
        sb = up.get("safetensors_memory_breakdown") or {}
        st.write(
            f"- **Revision:** `{up.get('pinned_revision')}` (`{up.get('verified_config', {}).get('architectures')}` | `min_transformers={up.get('official_stage1_inference_spec', {}).get('min_transformers_version')}`)"
        )
        st.write(
            f"- **Exact Footprint:** `{sb.get('total_gib')} GiB` (`{sb.get('total_bytes'):,}` bytes) | Unquantized Embed+PLE: `{sb.get('unquantized_total_gib')} GiB` | Est. 4-bit NF4 Static: `{sb.get('estimated_4bit_nf4_static_total_gib')} GiB` | Est. Peak +KV: `{sb.get('estimated_peak_vram_with_kv_gib')} GiB`"
        )

    st.subheader("7-Status Component Registry")
    st_map = manifest.get("status_classification") or {}
    if st_map:
        st.dataframe(
            pd.DataFrame(
                [
                    {"Component": k.replace("_", " ").title(), "Status Key": v, "Badge": format_phase9_status_pill(v)}
                    for k, v in st_map.items()
                ]
            ),
            use_container_width=True,
            hide_index=True,
        )

    figs = manifest.get("figures") or []
    for fpath in figs:
        p = Path(fpath)
        if p.exists():
            st.image(str(p), caption="Phase 10 Memory vs Free-Cloud Capacity & Six-Pillar Candidate Ranking")

    st.subheader("Stage 1 Emission vs. Fallback & Independent B-ALL Validation")
    em_df, _ = load_phase10_csv("phase10_stage1_emission_summary.csv")
    if em_df is not None and not em_df.empty:
        st.dataframe(format_nan_honest_table(em_df), use_container_width=True, hide_index=True)

    val_df, _ = load_phase10_csv("phase10_prediction_validation.csv")
    if val_df is not None and not val_df.empty:
        st.dataframe(format_nan_honest_table(val_df), use_container_width=True, hide_index=True)

    st.subheader("Six-Pillar Candidate Ranking (Baseline Preserved Unless New Residual Evidence)")
    six_df, _ = load_phase10_csv("phase10_six_pillar_comparison.csv")
    if six_df is not None and not six_df.empty:
        st.dataframe(format_nan_honest_table(six_df.head(10)), use_container_width=True, hide_index=True)

    load_rep, _ = load_phase10_json("phase10_model_loading_report.json")
    with st.expander("Preflight, Model Loading & Feasibility Details JSON"):
        st.json({"preflight": pf, "model_loading_report": load_rep, "feasibility_decision": dec})


if __name__ == "__main__":
    main()
