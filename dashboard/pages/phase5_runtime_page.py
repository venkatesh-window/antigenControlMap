"""Phase 5 Page 2: Live Cloud Runtime & Memory Feasibility Status."""

from __future__ import annotations

import streamlit as st

from src.visualization.phase5_views import load_phase5_json, render_phase5_status_banner


def render_page() -> None:
    st.title("Phase 5 Live Cloud Runtime & Memory Feasibility")
    st.caption(
        "Reports hardware telemetry, 15.46 GB BF16 vs 4-bit NF4 VRAM budgets, runtime quota notes, and package state."
    )
    render_phase5_status_banner()

    rt, err = load_phase5_json("phase5_runtime_report.json")
    if err or not rt:
        st.warning(err or "Phase 5 runtime report missing.")
        return

    c1, c2, c3, c4 = st.columns(4)
    c1.metric("Platform", str(rt.get("platform_detected")))
    c2.metric("CUDA Available", str(rt.get("cuda_available")))
    c3.metric("RAM Total / Avail", f"{rt.get('system_ram_total_gb')} / {rt.get('system_ram_available_gb')} GB")
    c4.metric("Free Disk", f"{rt.get('disk_free_gb')} GB")

    st.subheader("Phase 5 Memory Feasibility Breakdown")
    st.json(rt.get("phase5_memory_analysis", {}))

    st.subheader("CellGemma Hardware Gate & Packages")
    st.json({"cellgemma_feasibility": rt.get("cellgemma_feasibility"), "packages": rt.get("packages")})


render_page()
