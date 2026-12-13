"""Page 1: Cloud Execution, Runtime Hardware Audit, and Dataset Readiness."""

from __future__ import annotations

import streamlit as st

from src.visualization.phase4_views import (
    load_phase4_csv,
    load_phase4_json,
    render_csv_download,
    render_phase4_status_banner,
)


def render_page() -> None:
    st.title("Cloud Execution & Runtime Status")
    st.caption(
        "Displays verified CPU/RAM/GPU/disk runtime characteristics, Colab/Kaggle readiness, "
        "and Phase 2/3 input verification status (zero-budget INR 0 architecture)."
    )
    render_phase4_status_banner()

    rt, err = load_phase4_json("runtime_resource_report.json")
    manifest, _ = load_phase4_json("phase4_manifest.json")
    audit_df, audit_err = load_phase4_csv("cloud_input_audit.csv")

    if err or not rt:
        st.warning(err or "Runtime report unavailable.")
    else:
        c1, c2, c3, c4 = st.columns(4)
        c1.metric("Platform", str(rt.get("platform_detected", "unknown")))
        c2.metric("CUDA GPU Available", "Yes" if rt.get("cuda_available") else "No (CPU-only)")
        c3.metric("System RAM (Total / Avail)", f"{rt.get('system_ram_total_gb')} / {rt.get('system_ram_available_gb')} GB")
        c4.metric("Free Disk", f"{rt.get('disk_free_gb')} GB")

        feas = rt.get("cellgemma_feasibility", {})
        st.subheader("CellGemma Hardware Feasibility Decision")
        st.json(
            {
                "recommended_execution_mode": feas.get("recommended_execution_mode"),
                "bf16_supported": feas.get("bf16_supported"),
                "quantized_4bit_supported": feas.get("quantized_4bit_supported"),
                "feasibility_note": feas.get("feasibility_note"),
                "installed_packages": rt.get("packages"),
            }
        )

    if manifest:
        st.subheader("Phase 4 Reproducibility Provenance")
        st.markdown(
            f"- **Git Commit:** `{manifest.get('git_commit')}`  \n"
            f"- **Execution Timestamp (UTC):** `{manifest.get('execution_timestamp_utc')}`  \n"
            f"- **Random Seed:** `{manifest.get('random_seed')}`  \n"
            f"- **Colab Notebook:** `notebooks/phase4_colab.ipynb` | **Kaggle Notebook:** `notebooks/phase4_kaggle.ipynb`"
        )

    st.subheader("Verified Phase 2/3 Input Readiness (`cloud_input_audit.csv`)")
    if audit_err:
        st.warning(audit_err)
    elif audit_df is not None:
        st.dataframe(audit_df, width="stretch", hide_index=True)
        render_csv_download(audit_df, "cloud_input_audit.csv")


render_page()
