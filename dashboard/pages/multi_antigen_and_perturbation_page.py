"""Streamlit page 9: Multi-Antigen Comparison and Perturbation Evidence."""

from __future__ import annotations

import streamlit as st

from src.visualization.phase2_phase3_views import load_phase3_artifacts


def render_page() -> None:
    st.title("Multi-Antigen Comparison and Perturbation Evidence (Phase 3)")
    st.caption(
        "Evaluates co-expression across CD19, CD22, MS4A1/CD20, CD79A, CD72, and CD276 alongside "
        "experimental CRISPR/APA perturbations and essentiality controls."
    )

    p3 = load_phase3_artifacts()
    multi_df = p3["multi_antigen"]
    pert_191 = p3["gse191007_perturbation"]
    crispr_130 = p3["gse130819_crispr"]
    apa_190 = p3["gse190841_apa"]
    depmap_crispr = p3["depmap_crispr"]

    if p3["phase3_manifest"] is None and multi_df.empty and pert_191.empty:
        st.warning(
            "Phase 3 multi-antigen and perturbation outputs are not yet generated. "
            "Run `python -m src.baseline.cross_dataset_validation`."
        )
        return

    tab_multi, tab_pert = st.tabs(["Multi-Antigen Comparison", "Perturbation Evidence"])

    with tab_multi:
        st.subheader("Secondary CAR-T Target Antigen Measurements")
        st.warning(
            "RNA abundance (log2 CPM / TPM), total whole-cell lysate protein (CCLE TMT-MS3), and cell-surface "
            "N-glycoprotein enrichment (PXD016800) represent distinct biological compartments. Missing antigens "
            "are displayed explicitly rather than assumed absent biologically or equal to zero."
        )
        if multi_df.empty:
            st.info("Multi-antigen comparison table unavailable.")
        else:
            f1, f2 = st.columns(2)
            with f1:
                ags = sorted(multi_df["antigen"].dropna().astype(str).unique().tolist())
                sel_ags = st.multiselect("Filter Antigens", options=ags, default=ags)
            with f2:
                dss = sorted(multi_df["dataset_accession"].dropna().astype(str).unique().tolist())
                sel_dss = st.multiselect("Filter Datasets", options=dss, default=dss)

            m_filt = multi_df[
                multi_df["antigen"].isin(sel_ags) & multi_df["dataset_accession"].isin(sel_dss)
            ].copy()
            st.dataframe(m_filt, width="stretch", hide_index=True)
            st.download_button(
                "Download Multi-Antigen Comparison CSV",
                data=m_filt.to_csv(index=False).encode("utf-8"),
                file_name="multi_antigen_comparison.csv",
                mime="text/csv",
            )

        heatmap_figs = [p for p in p3["figures"] if p.name == "multi_antigen_cd19_correlation_heatmap.png"]
        if heatmap_figs:
            st.image(str(heatmap_figs[0]), caption="Co-correlation of Secondary Antigens with CD19 RNA")

    with tab_pert:
        st.subheader("GSE191007: CRISPR Knockout RNA Effects (NUDT21 and ZNF143)")
        if pert_191.empty:
            st.info("GSE191007 perturbation summary unavailable.")
        else:
            ags_p = sorted(pert_191["target_antigen"].dropna().astype(str).unique().tolist())
            sel_ag_p = st.multiselect("Filter Target Antigen (GSE191007)", options=ags_p, default=ags_p)
            p_view = pert_191[pert_191["target_antigen"].isin(sel_ag_p)].copy()
            st.dataframe(p_view, width="stretch", hide_index=True)
            st.download_button(
                "Download GSE191007 Perturbation Effects CSV",
                data=p_view.to_csv(index=False).encode("utf-8"),
                file_name="gse191007_perturbation_effects.csv",
                mime="text/csv",
            )

        pert_figs = [p for p in p3["figures"] if p.name == "gse191007_regulator_cd19_log2fc.png"]
        if pert_figs:
            st.image(str(pert_figs[0]), caption="GSE191007 CD19 mRNA log2FC by Cell Line and Perturbation")

        st.markdown("---")
        st.subheader("GSE190841: 3'-UTR PolyA Usage (NUDT21 KO vs. Control MACE-seq)")
        if apa_190.empty:
            st.info("GSE190841 PAU summary unavailable.")
        else:
            st.caption(
                "CD19 itself has 0 multi-PAS events in GSE190841_pau_results.tsv.gz; secondary antigens and regulators "
                "with quantified proximal/distal PAU shifts (such as SPPL3 and MS4A1) are shown below."
            )
            st.dataframe(apa_190, width="stretch", hide_index=True)

        st.markdown("---")
        c_left, c_right = st.columns(2)
        with c_left:
            st.subheader("GSE130819: Nalm6 CART19 Screen")
            if crispr_130.empty:
                st.info("GSE130819 screen summary unavailable.")
            else:
                st.dataframe(crispr_130, width="stretch", hide_index=True)
        with c_right:
            st.subheader("DepMap 24Q4 Chronos Essentiality")
            if depmap_crispr.empty:
                st.info("DepMap CRISPR essentiality summary unavailable.")
            else:
                st.dataframe(depmap_crispr, width="stretch", hide_index=True)


render_page()
