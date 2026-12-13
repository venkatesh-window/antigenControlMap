"""Phase 5 Page 8: Refined Drug Candidates & Strict Evidence Categories."""

from __future__ import annotations

import streamlit as st

from src.visualization.phase5_views import (
    load_phase5_csv,
    render_p5_csv_download,
    render_phase5_status_banner,
)


def render_page() -> None:
    st.title("Phase 5 Refined Drug Candidate Discovery")
    st.caption(
        "Integrates 20-gene HPA immune/normal safety, DepMap copy number, and real B-ALL GEO drug expression data "
        "(`GSE78234` Panobinostat, `GSE34880` Vorinostat) without inflating unproven candidates."
    )
    render_phase5_status_banner()

    df, err = load_phase5_csv("phase5_drug_candidates.csv")
    if err or df is None:
        st.warning(err)
        return

    st.warning(
        "Clinical & Surface Proof Disclaimer: `surface_cd19_restoration_proven = False` for ALL candidates. "
        "Negative or neutral experimental RNA shifts (e.g., if HDACi fails to elevate CD19 mRNA) are preserved transparently."
    )

    focus_only = st.checkbox("Focus on 9 Priority Drugs (`Panobinostat, Decitabine, 5-Azacytidine, Tucidinostat, Belinostat, Tirabrutinib, Fostamatinib, Imatinib, Fludarabine`)", value=False)
    cats = sorted(df["evidence_category"].dropna().unique().tolist())
    sel_cats = st.multiselect("Filter Evidence Category", cats, default=cats)

    view = df[df["evidence_category"].isin(sel_cats)]
    if focus_only:
        view = view[view["is_phase5_focus_compound"] == True]  # noqa: E712

    st.dataframe(view, width="stretch", hide_index=True)
    render_p5_csv_download(view, "phase5_drug_candidates.csv")


render_page()
