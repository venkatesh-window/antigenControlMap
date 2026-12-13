"""Streamlit page 8: Candidate Regulator Explorer and Pathway Enrichment."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import streamlit as st

from src.visualization.phase2_phase3_views import load_phase3_artifacts


def render_page() -> None:
    st.title("Candidate Regulators and Pathway Enrichment (Phase 3)")
    st.caption(
        "Explores prioritized and data-driven CD19 regulator candidates across explicit non-combined evidence "
        "layers, alongside Reactome and Gene Ontology pathway enrichment."
    )

    p3 = load_phase3_artifacts()
    reg_df = p3["regulator_candidates"]
    evid_df = p3["evidence_classification"]
    path_df = p3["pathway_enrichment"]

    if p3["phase3_manifest"] is None and reg_df.empty and path_df.empty:
        st.warning(
            "Phase 3 regulator and pathway tables are not yet generated. "
            "Run `python -m src.baseline.cross_dataset_validation` after Phase 2 preprocessing."
        )
        return

    tab_reg, tab_path = st.tabs(["Candidate Regulator Explorer", "Pathway Enrichment"])

    with tab_reg:
        st.subheader("Candidate Regulator Explorer")
        st.info(
            "Observational RNA correlation does not prove causal regulation. Direct perturbation support "
            "(GSE191007 knockout, GSE130819 CART19 screen) is kept strictly distinct from correlative associations "
            "and post-translational evidence."
        )
        if reg_df.empty:
            st.info("No regulator candidate table available.")
        else:
            c1, c2 = st.columns(2)
            with c1:
                ev_types = sorted(reg_df["evidence_type"].dropna().astype(str).unique().tolist())
                sel_ev = st.multiselect("Filter by Evidence Type", options=ev_types, default=ev_types)
            with c2:
                gene_q = st.text_input("Search Candidate Gene", value="", placeholder="e.g., NUDT21, ZNF143, PAX5, SRSF3, SPPL3").strip().upper()

            filt = reg_df[reg_df["evidence_type"].astype(str).isin(sel_ev)].copy() if sel_ev else reg_df.copy()
            if gene_q:
                filt = filt[filt["gene_symbol"].astype(str).str.upper().str.contains(gene_q, na=False)]

            st.dataframe(filt, width="stretch", hide_index=True)
            st.download_button(
                "Download Candidate Regulators CSV",
                data=filt.to_csv(index=False).encode("utf-8"),
                file_name="regulator_candidates.csv",
                mime="text/csv",
            )

        st.markdown("---")
        st.subheader("Explicit Six-Category Evidence Classification")
        st.caption(
            "Evidence categories (observational RNA, genetic alteration, perturbation, total protein, surface protein, "
            "and independent replication) are never collapsed into an arbitrary composite score."
        )
        if evid_df.empty:
            st.info("Evidence classification table not yet available.")
        else:
            st.dataframe(evid_df, width="stretch", hide_index=True)
            st.download_button(
                "Download Six-Category Evidence CSV",
                data=evid_df.to_csv(index=False).encode("utf-8"),
                file_name="evidence_classification.csv",
                mime="text/csv",
            )

    with tab_path:
        st.subheader("Pathway Enrichment (Reactome & GO Biological Process)")
        if path_df.empty:
            st.info("No pathway enrichment results available.")
        else:
            f1, f2, f3 = st.columns(3)
            with f1:
                contrasts = ["All"] + sorted(path_df["analysis_label"].dropna().astype(str).unique().tolist())
                sel_c = st.selectbox("Filter Signature / Analysis", options=contrasts)
            with f2:
                dbs = sorted(path_df["source_database"].dropna().astype(str).unique().tolist())
                sel_dbs = st.multiselect("Source Database", options=dbs, default=dbs)
            with f3:
                only_relevant = st.checkbox("Domain-Relevant Biological Themes Only", value=True)

            p_filt = path_df.copy()
            if sel_c != "All":
                p_filt = p_filt[p_filt["analysis_label"] == sel_c]
            if sel_dbs:
                p_filt = p_filt[p_filt["source_database"].isin(sel_dbs)]
            if only_relevant and "domain_relevant_topic" in p_filt.columns:
                p_filt = p_filt[p_filt["domain_relevant_topic"] == True]  # noqa: E712

            p_filt = p_filt.sort_values("adjusted_p_value", ascending=True)
            if not p_filt.empty:
                top_n = p_filt.head(12).iloc[::-1]
                fig, ax = plt.subplots(figsize=(8.5, max(3.5, 0.38 * len(top_n))))
                scores = -np.log10(np.clip(top_n["adjusted_p_value"].astype("float64"), 1e-300, 1.0))
                labels = [str(t)[:55] for t in top_n["pathway_name"]]
                ax.barh(labels, scores, color="#0f766e")
                ax.set_xlabel("-log10(Adjusted P-value)")
                ax.set_title("Top Enriched Pathways by BH-Adjusted Significance", fontweight="bold")
                fig.tight_layout()
                st.pyplot(fig)
                plt.close(fig)

            st.write(f"Showing **{len(p_filt):,}** enriched pathways.")
            st.dataframe(p_filt.head(300), width="stretch", hide_index=True)
            st.download_button(
                "Download Filtered Pathways CSV",
                data=p_filt.to_csv(index=False).encode("utf-8"),
                file_name="pathway_enrichment_filtered.csv",
                mime="text/csv",
            )


render_page()
