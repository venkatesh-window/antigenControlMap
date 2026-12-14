"""Phase 7 Three-Level Antigen Evidence (RNA/Total/Surface) & Audited Drug Hierarchy."""

from __future__ import annotations

import streamlit as st

from src.visualization.phase7_views import (
    load_phase7_csv,
    render_p7_csv_download,
    render_phase7_status_banner,
)


def main() -> None:
    st.title("Phase 7 RNA vs. Total Protein vs. Surface Evidence & Drug Audit")
    render_phase7_status_banner()

    ag_df, _ = load_phase7_csv("phase7_antigen_evidence.csv")
    ab_cd44, _ = load_phase7_csv("phase7_gse302493_cd44_abseq_addendum.csv")
    drug_df, _ = load_phase7_csv("phase7_drug_evidence_audit.csv")

    st.subheader("Stratified Antigen Evidence Table (Level 1 RNA | Level 2 CCLE Lysate | Level 3 Surface AbSeq/MS)")
    if ag_df is not None:
        st.dataframe(ag_df, use_container_width=True, hide_index=True)
        render_p7_csv_download(ag_df, "phase7_antigen_evidence.csv")

    if ab_cd44 is not None and not ab_cd44.empty:
        st.subheader("GSE302493 BD AbSeq Surface-vs-Surface Concordance (`CD44:L178` vs `CD19:SJ25C1`/`CD22`)")
        st.dataframe(ab_cd44, use_container_width=True, hide_index=True)

    st.subheader("7-Tier Audited Drug Candidate Evidence Against Sample-Level B-ALL Contrasts")
    if drug_df is not None:
        foc = st.checkbox("Focus Compounds Only", value=True, key="p7_drug_foc")
        view = drug_df[drug_df["is_focus_compound"] == True] if foc else drug_df  # noqa: E712
        st.dataframe(view, use_container_width=True, hide_index=True)
        render_p7_csv_download(view, "phase7_drug_evidence_audit.csv")


main()
