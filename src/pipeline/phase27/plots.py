"""Publication-quality Phase 27 figures (300 DPI, colorblind-safe, zero emojis)."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from src.pipeline.phase27.common import (
    DEFAULT_PATHS,
    TARGET_ANTIGENS,
    TARGET_DISPLAY_MAP,
    Phase27Paths,
    file_provenance_entry,
    setup_logger,
)

# Okabe-Ito colorblind-safe palette
OK_BLUE = "#0072B2"
OK_ORANGE = "#E69F00"
OK_VERM = "#D55E00"
OK_GREEN = "#009E73"
OK_PURPLE = "#CC79A7"
OK_SKY = "#56B4E9"
OK_GREY = "#7A7A7A"


def _style() -> None:
    plt.rcParams.update(
        {
            "font.size": 9.5,
            "axes.titlesize": 10.5,
            "axes.titleweight": "bold",
            "axes.labelsize": 9.5,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "savefig.dpi": 300,
            "savefig.bbox": "tight",
        }
    )


def generate_phase27_figures(paths: Phase27Paths = DEFAULT_PATHS) -> list[dict[str, Any]]:
    """Generate all 6 Phase 27 research figures from validated CSV outputs."""
    _style()
    paths.ensure_dirs()
    logger = setup_logger("phase27.plots", paths.logs_dir / "plots.log")
    generated: list[Path] = []

    # Fig 1: Stage A NCBI log2(TPM+1) vs author DESeq2 VST concordance
    s_corr = paths.reports_dir / "stage_a_ncbi_vs_author_vst_samples.csv"
    a_cmp = paths.reports_dir / "stage_a_ncbi_vs_author_vst_antigens.csv"
    if s_corr.exists() and a_cmp.exists():
        df_s = pd.read_csv(s_corr)
        df_a = pd.read_csv(a_cmp)
        fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4))
        labels = [f"{r.sample_group}\n{r.condition[:3]}-R{r.replicate}" for r in df_s.itertuples()]
        x = np.arange(len(df_s))
        axes[0].bar(x - 0.18, df_s["spearman_rho_log2tpm_vs_vst"], width=0.35, color=OK_BLUE, label="Spearman rho")
        axes[0].bar(x + 0.18, df_s["pearson_r_log2tpm_vs_vst"], width=0.35, color=OK_SKY, label="Pearson r")
        axes[0].set_ylim(0.80, 1.0)
        axes[0].set_xticks(x)
        axes[0].set_xticklabels(labels, rotation=45, ha="right", fontsize=7.5)
        axes[0].set_ylabel("Correlation coefficient")
        axes[0].set_title("A. Sample-level: NCBI log2(TPM+1) vs Author VST")
        axes[0].legend(frameon=False, fontsize=8)
        axes[0].grid(axis="y", alpha=0.25)

        colors = {"NALM6": OK_BLUE, "REH-WT": OK_GREY, "REH-GCR": OK_VERM}
        for grp, sub in df_a.groupby("cell_line"):
            axes[1].scatter(sub["author_delta_vst"], sub["ncbi_delta_log2tpm1"], color=colors.get(grp, OK_BLUE), s=55, label=grp, edgecolor="white", linewidth=0.5)
            for r in sub.itertuples():
                axes[1].annotate(r.hgnc_symbol, (r.author_delta_vst, r.ncbi_delta_log2tpm1), fontsize=6.5, xytext=(3, 3), textcoords="offset points")
        lim = max(abs(df_a[["author_delta_vst", "ncbi_delta_log2tpm1"]].to_numpy()).max(), 0.5) * 1.15
        axes[1].plot([-lim, lim], [-lim, lim], "--", color=OK_GREY, linewidth=0.9)
        axes[1].axhline(0, color="#CCCCCC", linewidth=0.8)
        axes[1].axvline(0, color="#CCCCCC", linewidth=0.8)
        axes[1].set_xlim(-lim, lim)
        axes[1].set_ylim(-lim, lim)
        axes[1].set_xlabel("Author DESeq2 VST delta (dex - veh)")
        axes[1].set_ylabel("NCBI log2(TPM+1) delta (dex - veh)")
        axes[1].set_title("B. 5-Antigen Delta Concordance (RNA only)")
        axes[1].legend(frameon=False, fontsize=8)
        fig.suptitle("Stage A: GSE214319 NCBI Raw-Count Pipeline vs Author-Provided VST Excel (12/12 Cell Lines)", y=1.02, fontweight="bold")
        out = paths.figures_dir / "fig1_gse214319_vst_vs_ncbi_counts.png"
        fig.savefig(out)
        plt.close(fig)
        generated.append(out)

    # Fig 2: Stage B PyDESeq2 volcano panels + 5-antigen forest plot
    ant_b = paths.reports_dir / "stage_b_gse214319_target_antigens_deseq2.csv"
    if ant_b.exists():
        df_ant = pd.read_csv(ant_b)
        fig, axes = plt.subplots(1, 4, figsize=(18.0, 4.6), gridspec_kw={"width_ratios": [1, 1, 1, 1.3], "wspace": 0.45})
        for idx, line in enumerate(("NALM6", "REH-WT", "REH-GCR")):
            ax = axes[idx]
            de_p = paths.reports_dir / f"stage_b_gse214319_{line.lower().replace('-', '_')}_deseq2_full.csv"
            if not de_p.exists():
                continue
            de = pd.read_csv(de_p)
            pv = pd.to_numeric(de["padj"], errors="coerce").clip(lower=1e-30)
            y = -np.log10(pv)
            x = pd.to_numeric(de["log2FoldChange"], errors="coerce")
            ok = np.isfinite(x) & np.isfinite(y)
            sig_up = ok & (pv < 0.05) & (x >= 1.0)
            sig_dn = ok & (pv < 0.05) & (x <= -1.0)
            ns = ok & ~(sig_up | sig_dn)
            ax.scatter(x[ns], y[ns], s=4, color="#CFCFCF", alpha=0.5, rasterized=True)
            ax.scatter(x[sig_up], y[sig_up], s=7, color=OK_VERM, alpha=0.75, label="padj<0.05, LFC>=1", rasterized=True)
            ax.scatter(x[sig_dn], y[sig_dn], s=7, color=OK_BLUE, alpha=0.75, label="padj<0.05, LFC<=-1", rasterized=True)
            ax.axhline(-np.log10(0.05), ls="--", color=OK_GREY, lw=0.8)
            ax.axvline(-1.0, ls=":", color=OK_GREY, lw=0.8)
            ax.axvline(1.0, ls=":", color=OK_GREY, lw=0.8)
            # Highlight 5 target antigens with clean non-overlapping label offsets
            offsets = {
                ("REH-WT", "CD19"): (-30, 8),
                ("REH-WT", "CD22"): (6, -10),
                ("REH-GCR", "CD19"): (-32, -12),
                ("REH-GCR", "CD22"): (6, -12),
                ("REH-GCR", "MS4A1"): (6, 4),
            }
            sub_a = df_ant[df_ant["cell_line"] == line]
            for r in sub_a.itertuples():
                if pd.notna(r.log2FoldChange) and pd.notna(r.padj):
                    ry = -np.log10(max(float(r.padj), 1e-30))
                    ox, oy = offsets.get((line, r.target_antigen), (4, 4))
                    ax.scatter([float(r.log2FoldChange)], [ry], s=48, color=OK_ORANGE, edgecolor="black", lw=0.7, zorder=5)
                    ax.annotate(r.target_antigen, (float(r.log2FoldChange), ry), fontsize=6.5, fontweight="bold", xytext=(ox, oy), textcoords="offset points")
            ax.set_xlabel("PyDESeq2 log2FC (dex vs veh)")
            ax.set_ylabel("-log10(padj)" if idx == 0 else "")
            ax.set_title(f"{line} (n=2 vs 2)")
            ax.set_xlim(-10, 10)
            ax.set_ylim(-0.8, 32)
        # Forest plot of 5 target antigens (Wald 95% CI)
        axf = axes[3]
        ypos = np.arange(len(df_ant))[::-1]
        c_map = {"NALM6": OK_BLUE, "REH-WT": OK_GREY, "REH-GCR": OK_VERM}
        for i, (_, r) in enumerate(df_ant.iterrows()):
            if pd.isna(r["log2FoldChange"]):
                continue
            yp = ypos[i]
            col = c_map.get(r["cell_line"], OK_BLUE)
            axf.errorbar(
                r["log2FoldChange"], yp,
                xerr=[[max(0.0, r["log2FoldChange"] - r["ci95_low_wald"])], [max(0.0, r["ci95_high_wald"] - r["log2FoldChange"])]],
                fmt="o", color=col, capsize=2.5, markersize=4.5, lw=1.1,
            )
        axf.axvline(0, ls="--", color=OK_GREY, lw=0.9)
        axf.set_yticks(ypos)
        axf.set_yticklabels([f"{r['cell_line']} | {r['target_antigen']}" for _, r in df_ant.iterrows()], fontsize=6.5)
        axf.set_xlabel("log2FC +/- 95% Wald CI")
        axf.set_title("5 Antigens (Exploratory n=2)")
        fig.suptitle("Stage B: GSE214319 Count-Based PyDESeq2 (Dexamethasone 48h vs Vehicle; RNA Only, Exploratory n=2 vs 2)", y=1.03, fontweight="bold")
        out = paths.figures_dir / "fig2_gse214319_pydeseq2_volcano_and_antigens.png"
        fig.savefig(out)
        plt.close(fig)
        generated.append(out)

    # Fig 3: Stage C NALM6 CROP-seq 17 targets x 5 antigens heatmap
    sc_ant = paths.reports_dir / "stage_c_nalm6_cropseq_5antigens.csv"
    if sc_ant.exists():
        df = pd.read_csv(sc_ant)
        piv = df.pivot(index="resolved_hgnc_symbol", columns="target_antigen", values="delta_log1p_cp10k")
        piv = piv[[c for c in TARGET_ANTIGENS if c in piv.columns]]
        fig, ax = plt.subplots(figsize=(7.6, 6.2))
        mat = piv.to_numpy(dtype=np.float64)
        vmax = max(float(np.nanmax(np.abs(mat))), 0.05)
        im = ax.imshow(mat, cmap="RdBu_r", vmin=-vmax, vmax=vmax, aspect="auto")
        ax.set_xticks(np.arange(len(piv.columns)))
        ax.set_xticklabels([TARGET_DISPLAY_MAP[c] for c in piv.columns], fontsize=9)
        ax.set_yticks(np.arange(len(piv.index)))
        ax.set_yticklabels(piv.index.tolist(), fontsize=8.5)
        for i in range(mat.shape[0]):
            for j in range(mat.shape[1]):
                val = mat[i, j]
                ax.text(j, i, f"{val:+.3f}", ha="center", va="center", fontsize=6.5, color="white" if abs(val) > vmax * 0.55 else "black")
        cb = fig.colorbar(im, ax=ax, shrink=0.8)
        cb.set_label("Pseudobulk delta log1p(CP10k) vs sgCtrl.1-6")
        ax.set_title("Stage C: CROPseq_NALM6_noNK (17 Targets x 5 Antigens)\nDescriptive Only — 1 Pooled 10x Lane, 0 NK Cells, RNA Only")
        out = paths.figures_dir / "fig3_nalm6_cropseq_17targets_antigens.png"
        fig.savefig(out)
        plt.close(fig)
        generated.append(out)

    # Fig 4: Stage C pathway cross-dataset overlap & GSE214319 robustness
    ov_p = paths.reports_dir / "stage_c_pathway_cross_dataset_overlap.csv"
    rob_p = paths.reports_dir / "stage_c_pathway_robustness.csv"
    if ov_p.exists() and rob_p.exists():
        ov = pd.read_csv(ov_p).head(15)
        rob = pd.read_csv(rob_p)
        fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.2), gridspec_kw={"width_ratios": [1.55, 1]})
        if not ov.empty:
            y = np.arange(len(ov))[::-1]
            names = [str(s)[:48] + ("..." if len(str(s)) > 48 else "") for s in ov["pathway_name"]]
            axes[0].barh(y, ov["n_distinct_datasets"], color=OK_BLUE, edgecolor="none")
            axes[0].set_yticks(y)
            axes[0].set_yticklabels(names, fontsize=7.5)
            axes[0].set_xlabel("Distinct datasets (FDR < 0.05)")
            axes[0].set_title("A. Top Enriched Pathways Shared Across Datasets")
            axes[0].grid(axis="x", alpha=0.25)

        rob_sub = rob[rob["threshold_setting"] != "padj005_lfc05"].copy()
        if not rob_sub.empty:
            lbls = [f"{r.cell_line} {r.direction}\n{r.threshold_setting}" for r in rob_sub.itertuples()]
            xr = np.arange(len(rob_sub))
            axes[1].bar(xr, rob_sub["jaccard_vs_padj005_lfc05"], color=OK_GREEN)
            axes[1].set_ylim(0, 1.05)
            axes[1].set_xticks(xr)
            axes[1].set_xticklabels(lbls, rotation=45, ha="right", fontsize=6.8)
            axes[1].set_ylabel("Jaccard vs padj<0.05 & |LFC|>=0.5")
            axes[1].set_title("B. GSE214319 Pathway Threshold Robustness")
            axes[1].grid(axis="y", alpha=0.25)
        fig.suptitle("Stage C: GO Biological Process 2025 & Reactome 2024 Enrichment + Robustness", y=1.02, fontweight="bold")
        out = paths.figures_dir / "fig4_pathway_enrichment_and_robustness.png"
        fig.savefig(out)
        plt.close(fig)
        generated.append(out)

    # Fig 5: Stage D dynamic ChEMBL targets & bioactivity quality
    dt_p = paths.reports_dir / "stage_d_chembl_targets.csv"
    da_p = paths.reports_dir / "stage_d_chembl_bioactivities.csv"
    if dt_p.exists():
        dt = pd.read_csv(dt_p).sort_values("n_bioactivity_records", ascending=True)
        fig, axes = plt.subplots(1, 2, figsize=(12.8, 5.6), gridspec_kw={"width_ratios": [1.3, 1]})
        y = np.arange(len(dt))
        axes[0].barh(y, dt["n_bioactivity_records"], color=OK_SKY, label="All retrieved potency records")
        axes[0].barh(y, dt["n_high_confidence_exact_records"], color=OK_BLUE, label="High-conf single-protein exact (=)")
        axes[0].set_yticks(y)
        axes[0].set_yticklabels(dt["gene_symbol"].tolist(), fontsize=7.5)
        axes[0].set_xlabel("ChEMBL bioactivity record count (capped 80/target)")
        axes[0].set_title("A. Dynamically Derived Targets: ChEMBL Coverage")
        axes[0].legend(frameon=False, fontsize=7.5, loc="lower right")
        axes[0].grid(axis="x", alpha=0.25)

        if da_p.exists() and da_p.stat().st_size > 2:
            da = pd.read_csv(da_p)
            tiers = [
                ("HIGH_CONFIDENCE_SINGLE_PROTEIN_EXACT", OK_BLUE),
                ("MODERATE_CONFIDENCE", OK_ORANGE),
                ("LOW_CONFIDENCE_OR_NON_EXACT", OK_GREY),
            ]
            for tname, col in tiers:
                vals = pd.to_numeric(da.loc[da["assay_quality_tier"] == tname, "pchembl_value"], errors="coerce").dropna()
                if not vals.empty:
                    axes[1].hist(vals, bins=18, alpha=0.65, color=col, label=f"{tname[:18]} (n={len(vals)})")
            axes[1].set_xlabel("pChEMBL value (-log10 molar potency)")
            axes[1].set_ylabel("Assay record count")
            axes[1].set_title("B. Biochemical Potency Distribution\n(NOT B-ALL cellular efficacy)")
            axes[1].legend(frameon=False, fontsize=7)
            axes[1].grid(axis="y", alpha=0.25)
        fig.suptitle("Stage D: Dynamic UniProt -> ChEMBL Target & Bioactivity Discovery (Zero Hardcoded Drugs)", y=1.02, fontweight="bold")
        out = paths.figures_dir / "fig5_chembl_dynamic_bioactivity.png"
        fig.savefig(out)
        plt.close(fig)
        generated.append(out)

    # Fig 6: Stage E transparent score decomposition (top 16 non-adverse pairs)
    re_p = paths.reports_dir / "stage_e_compound_antigen_rankings.csv"
    if re_p.exists():
        re_df = pd.read_csv(re_p)
        top = re_df.head(16).iloc[::-1]
        fig, ax = plt.subplots(figsize=(11.2, 6.2))
        y = np.arange(len(top))
        comps = [
            ("genetic_evidence_score", OK_GREEN, "Genetic"),
            ("drug_rna_expression_score", OK_BLUE, "Drug RNA"),
            ("pathway_support_score", OK_SKY, "Pathway"),
            ("bioactivity_quality_score", OK_PURPLE, "ChEMBL Bioact"),
            ("cell_line_compat_score", OK_ORANGE, "B-ALL Compat"),
        ]
        left = np.zeros(len(top))
        for col, color, lbl in comps:
            vals = top[col].to_numpy(dtype=np.float64)
            ax.barh(y, vals, left=left, color=color, height=0.68, label=lbl)
            left = left + vals
        # Show final capped score marker (after penalties)
        ax.scatter(top["priority_score_0_to_0_70"], y, color="black", zorder=5, s=28, label="Final net score (after penalties)")
        ax.axvline(0.70, ls="--", color=OK_VERM, lw=1.1, label="0.70 Ceiling (no surface proof)")
        ylabels = [
            f"{str(r.candidate_name if pd.notna(r.candidate_name) else r.molecule_chembl_id)[:22]} -> {r.target_antigen} [{r.confidence_category}]"
            for r in top.itertuples()
        ]
        ax.set_yticks(y)
        ax.set_yticklabels(ylabels, fontsize=7.8)
        ax.set_xlim(0, 0.78)
        ax.set_xlabel("Heuristic evidence score (CellGemma = 0.00 / NOT_EXECUTED)")
        ax.set_title("Stage E: Top 16 Dynamically Ranked Compound-Antigen Hypotheses\n(RNA / Biochemical Evidence Only — Zero Surface-Protein Validation)")
        ax.legend(frameon=False, fontsize=7.5, loc="lower right", ncol=2)
        ax.grid(axis="x", alpha=0.25)
        out = paths.figures_dir / "fig6_stage_e_candidate_ranking_breakdown.png"
        fig.savefig(out)
        plt.close(fig)
        generated.append(out)

    logger.info("Generated %d Phase 27 figures in %s", len(generated), paths.figures_dir)
    return [file_provenance_entry(p, paths.root) for p in generated]
