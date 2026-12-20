"""Phase 9 Overview, Cloud Hardware Audit, Model Loading & Pilot Gate Page."""

from __future__ import annotations

import pandas as pd
import streamlit as st

from src.visualization.phase9_views import (
    format_nan_honest_table,
    format_phase9_status_pill,
    load_phase9_csv,
    load_phase9_json,
    render_phase9_status_banner,
)


def main() -> None:
    st.title("Phase 9: Live CellGemma Inference Readiness & Pilot Gate")
    manifest = render_phase9_status_banner()
    if not manifest:
        return

    c1, c2, c3, c4 = st.columns(4)
    c1.metric("Cloud Execution", str(manifest.get("cloud_execution_status", "deferred")))
    c2.metric("Technical Pilot Gate", "TECH PASS" if manifest.get("pilot_passed") else "NO-GO")
    c3.metric("B-ALL Eligibility Gate", "ELIGIBLE" if manifest.get("ball_prediction_eligible") else "NOT ELIGIBLE")
    c4.metric("Genuine Residual / Fallback", f"{manifest.get('genuine_residual_prediction_rows', 0)} / {manifest.get('mean_global_fallback_rows', 0)}")

    st.subheader("7-Status Component Registry")
    st_map = manifest.get("status_classification") or {}
    if st_map:
        st.dataframe(
            pd.DataFrame(
                [
                    {
                        "Component": k.replace("_", " ").title(),
                        "Status Key": v,
                        "Indicator Badge": format_phase9_status_pill(v),
                    }
                    for k, v in st_map.items()
                ]
            ),
            use_container_width=True,
            hide_index=True,
        )

    st.subheader("Cloud Runtime & Hardware Audit")
    hw = manifest.get("hardware") or {}
    p7q = hw.get("phase7_quantization_audit") or {}
    p6m = hw.get("phase6_model_compatibility") or {}
    hc1, hc2, hc3, hc4 = st.columns(4)
    hc1.metric("Detected Platform", str(hw.get("platform_detected", "unknown")))
    hc2.metric("CUDA / GPUs", f"{hw.get('cuda_available', False)} ({hw.get('gpu_count', 0)})")
    hc3.metric("Total VRAM (GB)", "None (CPU)" if hw.get("total_gpu_vram_gb") is None else f"{hw.get('total_gpu_vram_gb'):.2f}")
    hc4.metric("System RAM (GB)", f"{hw.get('system_ram_total_gb', 0):.2f}")

    with st.expander("Hardware, Quantization & Gemma 4 Model Compatibility Details", expanded=False):
        st.json(
            {
                "packages": hw.get("packages"),
                "cellgemma_feasibility": hw.get("cellgemma_feasibility"),
                "gemma4_compatibility": p6m,
                "quantization_audit": p7q,
            }
        )

    st.subheader("Model Loading & Ephemeral Cache Report")
    cg_man, _ = load_phase9_json("phase9_cellgemma_manifest.json")
    if cg_man:
        mc1, mc2, mc3 = st.columns(3)
        mc1.metric("Weights Downloaded", str(cg_man.get("weights_downloaded", False)))
        mc2.metric("Model Loaded", str(cg_man.get("model_loaded", False)))
        mc3.metric("CD19 Visible (top_k=1000)", str(cg_man.get("cd19_visible_in_primary_baseline", False)))
        st.write(f"- **Model & Revision:** `{cg_man.get('model_id')}` @ `{cg_man.get('model_revision')}`")
        st.write(f"- **Baseline Selected:** `{cg_man.get('baseline_input_id')}` (`normalization={cg_man.get('input_normalization_mode')}`)")
        st.write(f"- **CD19 Source Ranks:** `{cg_man.get('cd19_source_ranks')}` | **Mean-Global Ranks:** `{cg_man.get('cd19_mean_global_ranks')}`")
        if cg_man.get("load_info"):
            st.json(cg_man["load_info"])

    st.subheader("7-Criterion Technical Pilot Gate (Execution Only)")
    gate, _ = load_phase9_json("phase9_pilot_gate.json")
    if gate:
        if gate.get("passed"):
            st.success(f"Technical Gate Decision: `{gate.get('decision')}` ({gate.get('status')}) — technical execution only; not B-ALL scientific validity.")
        else:
            st.error(f"Technical Gate Decision: `{gate.get('decision')}` ({gate.get('status')}) — {gate.get('reason')}")
        crit = gate.get("criteria") or {}
        st.dataframe(
            pd.DataFrame(
                [{"Criterion": k, "Passed": bool(v), "Indicator": "PASS" if v else "BLOCKED / PENDING"} for k, v in crit.items()]
            ),
            use_container_width=True,
            hide_index=True,
        )

    st.subheader("Separate B-ALL Prediction Eligibility Gate (Fail-Closed)")
    ball_gate, _ = load_phase9_json("phase9_ball_eligibility_gate.json")
    if not ball_gate:
        ball_gate = manifest.get("ball_eligibility_gate")
    if ball_gate:
        if ball_gate.get("passed"):
            st.info(
                f"B-ALL Eligibility Decision: `{ball_gate.get('decision')}` — decoder-context eligibility only; "
                "does NOT prove antigen restoration or therapeutic efficacy."
            )
        else:
            st.warning(f"B-ALL Eligibility Decision: `{ball_gate.get('decision')}` — {ball_gate.get('reason')}")
        b_crit = ball_gate.get("criteria") or {}
        st.dataframe(
            pd.DataFrame(
                [{"Criterion": k, "Passed": bool(v), "Indicator": "PASS" if v else "NOT ELIGIBLE"} for k, v in b_crit.items()]
            ),
            use_container_width=True,
            hide_index=True,
        )
    else:
        st.warning("B-ALL Eligibility Decision: `NOT_ELIGIBLE_FOR_BALL_PREDICTION` (gate record unavailable; failing closed).")

    pred_df, _ = load_phase9_csv("phase9_cellgemma_predictions.csv")
    if pred_df is not None and not pred_df.empty:
        st.subheader("Pilot A (ZNF143 KD / Jurkat) & Pilot B (Panobinostat / Tahoe)")
        st.info(
            "Both Jurkat (T-ALL leukemic line) and Tahoe (solid tumor lines) are out-of-context decoders for B-ALL. "
            "Missing or unexecuted prediction metrics are displayed explicitly as NaN (never zero)."
        )
        pilots = pred_df[pred_df["experiment_stage"] == "pilot"]
        st.dataframe(format_nan_honest_table(pilots), use_container_width=True, hide_index=True)


if __name__ == "__main__":
    main()
