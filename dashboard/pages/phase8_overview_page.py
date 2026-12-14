"""Phase 8 Overview & Lifecycle Status Page."""

from __future__ import annotations

import pandas as pd
import streamlit as st

from src.visualization.phase8_views import (
    format_phase8_status_pill,
    load_phase8_json,
    render_phase8_status_banner,
)


def main() -> None:
    st.title("Phase 8: CD19 Target Visibility, Cloud Execution & B-ALL Benchmark")
    manifest = render_phase8_status_banner()
    if not manifest:
        return

    vis_meta = manifest.get("cd19_target_visibility") or {}
    ranks = vis_meta.get("cd19_source_ranks") or {}
    c1, c2, c3, c4 = st.columns(4)
    c1.metric("CD19 Visible (top_k=1000)", str(vis_meta.get("cd19_visible_in_primary_top1000", False)))
    c2.metric("Primary Rank (Jurkat / Tahoe)", f"#{ranks.get('jurkat', '?')} / #{ranks.get('tahoe', '?')}")
    c3.metric("Cloud Inference Status", str(manifest.get("cloud_execution_status", "deferred")))
    c4.metric("Perturbations Executed", f"{manifest.get('executed_perturbations', 0)}/{manifest.get('planned_perturbations', 13)}")

    st.subheader("Component Status Registry (Strict Honesty Classification)")
    st_map = manifest.get("status_classification") or {}
    if st_map:
        st.dataframe(
            pd.DataFrame(
                [
                    {
                        "Component": k.replace("_", " ").title(),
                        "Official Status": v,
                        "Display Badge": format_phase8_status_pill(v),
                    }
                    for k, v in st_map.items()
                ]
            ),
            use_container_width=True,
            hide_index=True,
        )

    st.subheader("Primary Baseline Resolution")
    st.json(vis_meta)
    cg_man, _ = load_phase8_json("phase8_cellgemma_manifest.json")
    if cg_man:
        st.subheader("Hardware & Compatibility Gate")
        st.json(
            {
                "model_id": cg_man.get("model_id"),
                "model_revision": cg_man.get("model_revision"),
                "weights_downloaded": cg_man.get("weights_downloaded"),
                "hardware_feasibility": cg_man.get("hardware_feasibility"),
                "model_compatibility": cg_man.get("model_compatibility"),
                "status_note": cg_man.get("status_note"),
            }
        )


main()
