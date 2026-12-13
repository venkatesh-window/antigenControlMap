"""Phase 6 Research Overview page."""

from __future__ import annotations

import streamlit as st

from src.visualization.phase6_views import (
    get_phase6_dir,
    load_phase6_csv,
    render_p6_csv_download,
    render_phase6_status_banner,
)

st.title("Phase 6: Research Translation & Independent Validation Overview")
st.caption("Tracks genuine CellGemma execution readiness, independent B-ALL/AbSeq validation, strict 7-tier drug audit, and manuscript deliverables.")

manifest = render_phase6_status_banner()
if manifest:
    c1, c2, c3, c4 = st.columns(4)
    c1.metric("CellGemma Executed", f"{manifest.get('executed_perturbations', 0)} / {manifest.get('planned_perturbations', 13)}")
    c2.metric("New B-ALL Cohorts", str(len(manifest.get("new_cohorts_included", []))))
    c3.metric("Excluded Bad/Large Cohorts", str(len(manifest.get("cohorts_excluded", []))))
    c4.metric("Wet-Lab Experiments", "Not executed")

    st.subheader("Key Phase 6 Status Taxonomy")
    st.markdown(
        "- **Implemented & Executed Locally (CPU):** `GSE212591` (Azacitidine/Decitabine), `GSE176418` (CAR-T escape scRNA), `GSE302493` (paired BCP-ALL PDX scRNA + BD AbSeq `CD19:SJ25C1`/`CD22`/`CD81`), `GSE221273` (`MI-2`), strict 7-tier Drug Audit, Six-Pillar Sensitivity Consolidation, and Research Manuscript.\n"
        "- **Audited & Rejected:** `GSE169152` (98.8% corrupted European decimal strings); `GSE229617` (`722 MB > 550 MB` free-tier limit).\n"
        "- **Deferred / Not Executed Locally:** `google/cellgemma-e4b` (`15.46 GB` BF16 / `gemma4_text` `transformers >= 5.18.0`) weight download & GPU inference (`skipped_hardware`), plus wet-lab FMC63 CAR-T co-culture assays."
    )

sum_md = get_phase6_dir() / "phase6_summary.md"
if sum_md.exists():
    st.markdown(sum_md.read_text(encoding="utf-8"))

six_df, _ = load_phase6_csv("phase6_six_pillar_comparison.csv")
if six_df is not None and not six_df.empty:
    render_p6_csv_download(six_df, "phase6_six_pillar_comparison.csv", "Download Six-Pillar Comparison CSV")
