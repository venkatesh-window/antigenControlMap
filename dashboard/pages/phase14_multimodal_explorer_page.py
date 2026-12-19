"""Phase 14 Page 2: CD19 Escape, Pre/Post CAR-T, Single-Cell, RNA-vs-Protein & ATAC Explorer."""

from __future__ import annotations

from pathlib import Path
import pandas as pd
import streamlit as st

from config.settings import get_settings
from src.visualization.phase14_views import (
    format_nan_honest_table,
    load_p14_csv,
    load_p14_json,
    render_p14_csv_download,
    render_p14_header_banner,
)


def main() -> None:
    st.title("Phase 14: Multi-Modal Antigen Escape & Regulatory Explorer")
    render_p14_header_banner()
    fig_dir = get_settings().reports_dir / "phase14" / "figures"

    tabs = st.tabs(
        [
            "5. CD19 Escape Explorer",
            "6. Pre-vs-Post CAR-T",
            "7. Single-Cell Analysis",
            "8. RNA-vs-Protein (CITE-seq)",
            "9. ATAC & Regulatory Evidence",
        ]
    )

    with tabs[0]:
        st.subheader("GSE153697 Pre-Existing & Relapse CD19-Negative Subclones (n=1 Patient, 2,919 Cells)")
        s153, _ = load_p14_json("multimodal_analysis_manifest.json")
        if s153 and "GSE153697" in s153:
            st.caption(s153["GSE153697"].get("intron_retention_note", ""))
            st.dataframe(pd.DataFrame(s153["GSE153697"].get("population_summary", [])), use_container_width=True, hide_index=True)
        g153_df, _ = load_p14_csv("gse153697_subclone_contrasts.csv")
        if g153_df is not None:
            ctrs = sorted(g153_df["contrast"].unique().tolist())
            sel_c = st.selectbox("Select Contrast", ctrs, key="p14_153_ctr")
            sub = g153_df[g153_df["contrast"] == sel_c]
            st.dataframe(format_nan_honest_table(sub), use_container_width=True, hide_index=True)
            render_p14_csv_download(sub, "Download Contrast CSV", f"gse153697_{sel_c}.csv", "p14_dl_153")
        f1 = fig_dir / "p14_fig1_gse153697_subclones.png"
        if f1.exists():
            st.image(str(f1), caption="GSE153697 single-patient CD19-negative subclone contrast heatmap")

    with tabs[1]:
        st.subheader("Paired Pre- vs Post-Treatment Primary B-ALL Pairs (Mendeley x6kkjp7xyv/1 CITE-seq)")
        pairs_df, _ = load_p14_csv("mendeley_pre_vs_relapse_pairs.csv")
        if pairs_df is not None and not pairs_df.empty:
            st.dataframe(format_nan_honest_table(pairs_df), use_container_width=True, hide_index=True)
            render_p14_csv_download(pairs_df, "Download Paired Relapse CSV", "mendeley_pre_vs_relapse_pairs.csv", "p14_dl_pairs")
        else:
            st.info("Paired CITE-seq cartridge summary not yet generated or missing.")

    with tabs[2]:
        st.subheader("Secondary CAR-T Product Immune Context (GSE235760 — Strictly Separate from Tumor Data)")
        g235, _ = load_p14_csv("gse235760_cart_product_immune_context.csv")
        if g235 is not None and not g235.empty:
            st.caption("Profiles CARpos/CARneg patient T cells (5 patients), NEVER mixed with B-ALL tumor antigen expression.")
            st.dataframe(format_nan_honest_table(g235), use_container_width=True, hide_index=True)
            render_p14_csv_download(g235, "Download GSE235760 Immune Summary", "gse235760_cart_product_immune_context.csv", "p14_dl_235")
        else:
            st.info("GSE235760 summary unavailable.")

    with tabs[3]:
        st.subheader("Paired Single-Cell RNA vs Antibody-Derived Surface Protein (AbSeq CLR)")
        conc, _ = load_p14_csv("mendeley_citeseq_paired_concordance.csv")
        if conc is not None and not conc.empty:
            st.dataframe(format_nan_honest_table(conc), use_container_width=True, hide_index=True)
            render_p14_csv_download(conc, "Download CITE-seq Concordance CSV", "mendeley_citeseq_paired_concordance.csv", "p14_dl_cite")
        f2 = fig_dir / "p14_fig2_citeseq_rna_vs_abseq.png"
        if f2.exists():
            st.image(str(f2), caption="Paired RNA vs AbSeq surface protein Spearman rho across Mendeley x6kkjp7xyv samples")

    with tabs[4]:
        st.subheader("Chromatin Accessibility Integration: GSE176418 scATAC & GSE225752/GSE225754 IKAROS")
        ik_df, _ = load_p14_csv("ikaros_2025_rna_atac_integration.csv")
        if ik_df is not None and not ik_df.empty:
            st.markdown("**GSE225755 SuperSeries (12 ATAC narrowPeak.gz + 12 RNA-seq; NALM6, REH, SUP-B15):**")
            st.dataframe(format_nan_honest_table(ik_df), use_container_width=True, hide_index=True)
        f3 = fig_dir / "p14_fig3_ikaros_atac_vs_rna.png"
        if f3.exists():
            st.image(str(f3), caption="GSE225752 ATAC +-25kb signal log2FC vs GSE225754 shIKZF1 RNA log2FC")
        g176, _ = load_p14_csv("gse176418_rna_atac_programs.csv")
        if g176 is not None and not g176.empty:
            st.markdown("**GSE176418 NALM-6 CAR-T Exposure (728 scRNA + 245 scATAC; 0 patients):**")
            st.dataframe(format_nan_honest_table(g176), use_container_width=True, hide_index=True)


if __name__ == "__main__":
    main()
