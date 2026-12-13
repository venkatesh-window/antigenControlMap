"""Streamlit page 7: CD19 Expression Analysis, High/Low Comparison, and Differential Expression."""

from __future__ import annotations

import matplotlib.pyplot as plt
import pandas as pd
import streamlit as st

from src.visualization.phase2_phase3_views import (
    list_antigen_state_tables,
    load_phase3_artifacts,
)


def render_page() -> None:
    st.title("CD19 Expression and Differential Expression (Phase 3)")
    st.caption(
        "Evaluates CD19 expression within compatible assay scales, compares CD19-high vs. CD19-low / clinical response groups, "
        "and reports replicate-aware differential expression results."
    )

    p3 = load_phase3_artifacts()
    if p3["phase3_manifest"] is None and p3["cd19_summary"].empty:
        st.warning(
            "Phase 3 baseline outputs were not found under reports/phase3/. "
            "Run `python -m src.baseline.cross_dataset_validation` after Phase 2 preprocessing."
        )
        return

    tab_expr, tab_comp, tab_de = st.tabs(
        [
            "CD19 Expression Analysis",
            "CD19-High vs. CD19-Low Comparison",
            "Differential Expression Results",
        ]
    )

    with tab_expr:
        st.subheader("CD19 Distribution Summary (Unit-Stratified)")
        st.info(
            "Bulk log2(CPM+1), single-cell pseudobulk log2(CPM+1), and DepMap log2(TPM+1) are displayed separately "
            "and never pooled without unit calibration."
        )
        cd19_sum = p3["cd19_summary"]
        if not cd19_sum.empty:
            st.dataframe(cd19_sum, width="stretch", hide_index=True)
            st.download_button(
                "Download CD19 Summary CSV",
                data=cd19_sum.to_csv(index=False).encode("utf-8"),
                file_name="cd19_expression_summary.csv",
                mime="text/csv",
            )

        state_tables = list_antigen_state_tables()
        if state_tables:
            st.subheader("Interactive Per-Dataset CD19 Distribution")
            sel_ds = st.selectbox("Select Dataset for CD19 Plot", options=list(state_tables.keys()))
            df_st = pd.read_csv(state_tables[sel_ds], low_memory=False)
            if "CD19_expr" in df_st.columns and df_st["CD19_expr"].notna().any():
                unit = str(df_st["measurement_unit"].iloc[0]) if "measurement_unit" in df_st.columns else ""
                group_col_candidates = [
                    c for c in ("response_group", "perturbation_target", "sorted_cd19_status", "treatment_cohort", "cd19_state")
                    if c in df_st.columns and df_st[c].nunique(dropna=True) >= 1
                ]
                if "cancer_type" in df_st.columns and df_st["cancer_type"].nunique(dropna=True) > 1 and sel_ds == "DEPMAP_24Q4_PUBLIC":
                    top_types = ["All Lineages", "B-ALL / Lymphoid Only"]
                    lin_filter = st.radio("DepMap Lineage Filter", options=top_types, horizontal=True)
                    if lin_filter == "B-ALL / Lymphoid Only" and "is_lymphoid_lineage" in df_st.columns:
                        df_st = df_st[df_st["is_lymphoid_lineage"] == True]  # noqa: E712

                grp_col = st.selectbox("Group Samples By", options=group_col_candidates) if group_col_candidates else None
                fig, ax = plt.subplots(figsize=(8.0, 4.0))
                if grp_col:
                    plot_df = df_st.dropna(subset=["CD19_expr", grp_col]).copy()
                    groups = sorted(plot_df[grp_col].astype(str).unique().tolist())[:12]
                    data = [plot_df[plot_df[grp_col].astype(str) == g]["CD19_expr"].to_numpy() for g in groups]
                    ax.boxplot(data, tick_labels=groups, showfliers=True)
                    ax.tick_params(axis="x", rotation=25)
                else:
                    ax.hist(df_st["CD19_expr"].dropna().to_numpy(), bins=25, color="#0f766e", edgecolor="white")
                ax.set_title(f"{sel_ds}: CD19 RNA Distribution ({unit})", fontweight="bold")
                ax.set_ylabel(unit or "Normalized CD19 RNA")
                fig.tight_layout()
                st.pyplot(fig)
                plt.close(fig)
            else:
                st.info(f"CD19 measurement is missing or constant in {sel_ds}.")

    with tab_comp:
        st.subheader("Within-Dataset CD19-High vs. CD19-Low & Experimental Comparisons")
        comp_df = p3["cd19_comparisons"]
        if comp_df.empty:
            st.info("No CD19 group comparisons available.")
        else:
            st.dataframe(comp_df, width="stretch", hide_index=True)
            st.download_button(
                "Download Group Comparisons CSV",
                data=comp_df.to_csv(index=False).encode("utf-8"),
                file_name="cd19_group_comparisons.csv",
                mime="text/csv",
            )
        fig_dir = [
            p
            for p in p3["figures"]
            if p.name in {
                "cd19_expression_distributions.png",
                "gse191007_cd19_cellline_heatmap.png",
                "gse153670_cd19_cr_vs_nr_violin.png",
            }
        ]
        if fig_dir:
            cols = st.columns(min(2, len(fig_dir)))
            for idx, fp in enumerate(fig_dir):
                with cols[idx % len(cols)]:
                    st.image(str(fp), caption=fp.stem.replace("_", " "))

    with tab_de:
        st.subheader("Differential Expression Summary Across Contrasts")
        de_sum = p3["de_summary"]
        de_tables = p3["de_tables"]
        if not de_sum.empty:
            st.dataframe(de_sum, width="stretch", hide_index=True)

        if not de_tables:
            st.info("No differential expression result tables found under reports/phase3/de_tables/.")
        else:
            sel_contrast = st.selectbox("Select DE Contrast", options=list(de_tables.keys()))
            de_df = pd.read_csv(de_tables[sel_contrast], low_memory=False)
            method_note = str(de_df["statistical_method"].iloc[0]) if not de_df.empty and "statistical_method" in de_df.columns else ""
            st.caption(f"Statistical Method: {method_note}")

            if de_df["p_value"].isna().all():
                st.warning(
                    "This contrast has n < 2 biological replicates in at least one group (e.g., GSE255306 n=1 vs 1). "
                    "Only descriptive log2 fold change is reported; p-values are intentionally omitted."
                )

            c1, c2, c3 = st.columns(3)
            with c1:
                min_abs_lfc = st.slider("Minimum |log2 FC|", min_value=0.0, max_value=4.0, value=0.5, step=0.1)
            with c2:
                max_fdr = st.slider("Max BH-Adjusted FDR (when computed)", min_value=0.01, max_value=1.0, value=0.25, step=0.01)
            with c3:
                gene_q = st.text_input("Filter Gene Symbol", value="", placeholder="e.g., CD19, NUDT21, PAX5").strip().upper()

            filt = de_df[de_df["log2_fc"].abs() >= min_abs_lfc].copy()
            if not de_df["adj_p_value"].isna().all():
                filt = filt[filt["adj_p_value"].fillna(1.0) <= max_fdr]
            if gene_q:
                filt = filt[filt["gene_symbol"].astype(str).str.upper().str.contains(gene_q, na=False)]

            st.write(f"Showing **{len(filt):,}** of **{len(de_df):,}** genes.")
            st.dataframe(filt.head(500), width="stretch", hide_index=True)
            st.download_button(
                f"Download {sel_contrast} DE CSV",
                data=de_df.to_csv(index=False).encode("utf-8"),
                file_name=f"{sel_contrast}.csv",
                mime="text/csv",
            )


render_page()
