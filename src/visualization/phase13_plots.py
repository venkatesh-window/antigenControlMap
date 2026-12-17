"""Publication-quality static figures for Phase 13 research consolidation."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from config.settings import AppSettings, get_settings

# Okabe-Ito colorblind-safe palette
PALETTE = {
    "blue": "#0072B2",
    "sky": "#56B4E9",
    "orange": "#E69F00",
    "vermillion": "#D55E00",
    "green": "#009E73",
    "purple": "#CC79A7",
    "yellow": "#F0E442",
    "slate": "#4D4D4D",
    "lightgray": "#CCCCCC",
}


def _configure_style() -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
            "axes.edgecolor": "#333333",
            "axes.linewidth": 0.8,
            "axes.titlesize": 11.5,
            "axes.titleweight": "bold",
            "axes.labelsize": 9.5,
            "xtick.labelsize": 8.5,
            "ytick.labelsize": 8.5,
            "figure.facecolor": "white",
            "axes.facecolor": "white",
        }
    )


def plot_fig1_six_pillar_ranking(fig_dir: Path, ranking_df: pd.DataFrame) -> str:
    """Plot all 21 Six-Pillar candidates colored by safety concern tier with 0.70 cap."""
    df = ranking_df.sort_values("phase13_rank", ascending=False).reset_index(drop=True)
    tier_colors = {
        "FAVORABLE_PRECLINICAL_SELECTIVITY": PALETTE["green"],
        "MODERATE_CAUTION": PALETTE["blue"],
        "LOW_SAFETY_ESSENTIAL": PALETTE["vermillion"],
    }
    colors = [tier_colors.get(str(t), PALETTE["slate"]) for t in df["safety_concern_tier"]]

    fig, ax = plt.subplots(figsize=(10.5, 7.6), dpi=300)
    y = np.arange(len(df))
    bars = ax.barh(y, df["phase13_index"], color=colors, height=0.68, edgecolor="none", alpha=0.92)
    ax.axvline(0.70, color="#B22222", linestyle="--", linewidth=1.4, label="Surface-Proof Ceiling (0.70)")

    labels = [
        f"#{int(r['phase13_rank'])} {r['gene_symbol']}"
        + (" [Pan-Ess]" if r["pan_essential_flag"] is True else "")
        for _, r in df.iterrows()
    ]
    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    ax.set_xlim(0.0, 0.84)
    ax.set_xlabel("Weighted Six-Pillar Evidence Index (0 to 1 scale; capped at 0.70 without surface-protein proof)")
    ax.set_title(
        "Fig 1. Reassessed Six-Pillar Candidate Ranking Across 21 Regulators (Phase 13)\n"
        "Preserved from Phase 7/8 under OUTCOME_C_CLOUD_HARDWARE_UNAVAILABLE; surface_restoration_proven = False",
        pad=12,
    )
    ax.grid(axis="x", linestyle=":", alpha=0.5)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    for bar, (_, r) in zip(bars, df.iterrows()):
        val = float(r["phase13_index"])
        ax.text(val + 0.008, bar.get_y() + bar.get_height() / 2.0, f"{val:.4f}", va="center", ha="left", fontsize=8)

    from matplotlib.patches import Patch

    legend_handles = [
        Patch(facecolor=PALETTE["green"], label="Favorable Preclinical Selectivity (PAX5, EBF1, BTK, EZH2)"),
        Patch(facecolor=PALETTE["blue"], label="Moderate Safety Caution"),
        Patch(facecolor=PALETTE["vermillion"], label="Low Safety / Pan-Essential (ZNF143, NUDT21, CUL1, SRSF3)"),
        plt.Line2D([0], [0], color="#B22222", linestyle="--", lw=1.4, label="0.70 Surface-Protein Ceiling"),
    ]
    ax.legend(handles=legend_handles, loc="lower right", frameon=True, fontsize=8)
    fig.tight_layout()
    out = fig_dir / "fig1_six_pillar_ranking.png"
    fig.savefig(out, bbox_inches="tight", dpi=300)
    plt.close(fig)
    return str(out)


def plot_fig2_regulator_evidence(fig_dir: Path, ranking_df: pd.DataFrame, settings: AppSettings) -> str:
    """Compare DepMap CD19 RNA association vs Chronos essentiality and HPA off-tumor burden."""
    focus = ["PAX5", "EBF1", "BTK", "ZNF143", "PRDX1", "IKZF1", "CD81", "SPPL3", "NUDT21", "SRSF3"]
    reg_df = pd.read_csv(settings.reports_dir / "phase3" / "regulator_candidates.csv").set_index("gene_symbol")
    sub = ranking_df.set_index("gene_symbol").loc[[g for g in focus if g in ranking_df["gene_symbol"].values]]
    sub = sub.iloc[::-1]  # Top rank on top

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.0, 6.4), dpi=300, sharey=True)
    y = np.arange(len(sub))

    # Panel A: DepMap Lymphoid CD19 r vs ENSIGN/ELIANA r
    dep_r = [float(reg_df.loc[g, "depmap_lymphoid_cd19_spearman_r"]) if g in reg_df.index else np.nan for g in sub.index]
    g15_r = [float(reg_df.loc[g, "gse153670_cd19_spearman_r"]) if g in reg_df.index else np.nan for g in sub.index]
    ax1.barh(y + 0.17, dep_r, height=0.32, color=PALETTE["blue"], label="DepMap Lymphoid CD19 r (n=186 lines)")
    ax1.barh(y - 0.17, g15_r, height=0.32, color=PALETTE["sky"], label="GSE153670 ENSIGN/ELIANA r (n=27 patients)")
    ax1.axvline(0.0, color="#333333", linewidth=0.9)
    ax1.set_yticks(y)
    ax1.set_yticklabels([f"#{int(sub.loc[g, 'phase13_rank'])} {g}" for g in sub.index])
    ax1.set_xlim(-0.32, 1.05)
    ax1.set_xlabel("Spearman Correlation (r) with CD19 mRNA")
    ax1.set_title("A. CD19 Co-Expression (RNA Only)", pad=10)
    ax1.grid(axis="x", linestyle=":", alpha=0.5)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=1, fontsize=8.0, frameon=True)

    # Panel B: Chronos B-Cell vs Pan-Cancer & HPA non-lymphoid count
    ch_all = [float(sub.loc[g, "depmap_chronos_all"]) if pd.notna(sub.loc[g, "depmap_chronos_all"]) else np.nan for g in sub.index]
    ch_b = [float(sub.loc[g, "depmap_chronos_b_cell"]) if pd.notna(sub.loc[g, "depmap_chronos_b_cell"]) else np.nan for g in sub.index]
    hpa_cnt = [sub.loc[g, "hpa_non_lymphoid_tissues_ge_10ntpm"] for g in sub.index]

    ax2.barh(y + 0.17, np.nan_to_num(ch_all, nan=0.0), height=0.32, color=PALETTE["vermillion"], alpha=0.88, label="Pan-Cancer Chronos (n=1,178 lines)")
    ax2.barh(y - 0.17, np.nan_to_num(ch_b, nan=0.0), height=0.32, color=PALETTE["orange"], alpha=0.88, label="B-Cell Chronos (n=70 lines)")
    ax2.axvline(-0.5, color="#B22222", linestyle="--", linewidth=1.2, label="Essentiality Caution (-0.5)")
    ax2.axvline(0.0, color="#333333", linewidth=0.9)
    ax2.set_xlim(-3.2, 1.05)
    ax2.set_xlabel("Median DepMap CRISPR Chronos Effect Score")
    ax2.set_title("B. Genetic Dependency & HPA Tissues (>=10 nTPM)", pad=10)
    ax2.grid(axis="x", linestyle=":", alpha=0.5)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    for yi, g in enumerate(sub.index):
        cnt = hpa_cnt[yi]
        tag = f"HPA: {int(cnt)}/46" if pd.notna(cnt) else "HPA: N/A (not in 20g)"
        if pd.isna(ch_all[yi]):
            tag = "Chronos N/A | " + tag
        ax2.text(0.06, yi, tag, va="center", ha="left", fontsize=7.6, color="#222222")

    ax2.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=1, fontsize=8.0, frameon=True)
    fig.suptitle(
        "Fig 2. Priority Candidate Regulator Evidence: Transcriptional Association vs Essentiality & Normal-Tissue Selectivity",
        fontsize=12,
        fontweight="bold",
        y=0.98,
    )
    fig.tight_layout(rect=(0, 0.04, 1, 0.94), w_pad=3.0)
    out = fig_dir / "fig2_regulator_evidence_comparison.png"
    fig.savefig(out, bbox_inches="tight", dpi=300)
    plt.close(fig)
    return str(out)


def plot_fig3_drug_classification(fig_dir: Path, drug_df: pd.DataFrame, settings: AppSettings) -> str:
    """Plot 82-compound classification breakdown and tested B-ALL CD19 RNA response waterfall."""
    cat_order = [
        "Direct B-ALL CD19 RNA restoration",
        "Surface-protein evidence",
        "Secondary-antigen effects (CD276 +1.30 LFC; no sig CD19 rescue)",
        "Secondary-antigen effects (CD72 -0.49 LFC; CD19 -0.10 LFC)",
        "Secondary-antigen effects (tested in B-ALL RNA; non-sig CD19)",
        "Essentiality and toxicity concerns",
        "Insufficient evidence (mechanistic hypothesis)",
        "Insufficient evidence (unsupported target association)",
    ]
    raw_counts = drug_df["phase13_review_category"].value_counts().to_dict()
    labels = [c for c in cat_order]
    counts = [int(raw_counts.get(c, 0)) for c in labels]
    bar_colors = [
        PALETTE["green"],
        PALETTE["green"],
        PALETTE["orange"],
        PALETTE["orange"],
        PALETTE["orange"],
        PALETTE["vermillion"],
        PALETTE["blue"],
        PALETTE["slate"],
    ]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.4), dpi=300, gridspec_kw={"width_ratios": [1.15, 1.0]})
    y = np.arange(len(labels))
    bars = ax1.barh(y, counts, color=bar_colors, height=0.62)
    ax1.set_yticks(y)
    ax1.set_yticklabels(labels)
    ax1.invert_yaxis()
    ax1.set_xlim(0, max(counts) + 8)
    ax1.set_xlabel("Number of Audited Compounds (Total n = 82)")
    ax1.set_title("A. Review of 82 Compound Hypotheses", pad=10)
    ax1.grid(axis="x", linestyle=":", alpha=0.5)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    for b, c in zip(bars, counts):
        ax1.text(c + 0.8, b.get_y() + b.get_height() / 2, str(c), va="center", ha="left", fontsize=8.5, fontweight="bold")

    # Panel B: Experimental B-ALL Drug Cohorts (all FDR >= 0.05 for CD19)
    val_df = pd.read_csv(settings.reports_dir / "phase7" / "phase7_sample_level_ball_validation.csv")
    cd19_drugs = [
        ("Decitabine (GSE212591, n=6 lines)", "GSE212591", "Phase7_Decitabine_LinePseudobulk_KMT2A_ALL"),
        ("5-Azacytidine (GSE212591, n=6 lines)", "GSE212591", "Phase7_Azacitidine_LinePseudobulk_KMT2A_ALL"),
        ("MI-2 (GSE221273, n=12 lines)", "GSE221273", "Phase7_MALT1_MI2_MatchedPairs_12_BALL_Lines"),
        ("Vorinostat (GSE34880, n=6 pts)", "GSE34880", "Phase7_Vorinostat_PrimaryPatient_Only_BALL"),
        ("Panobinostat (GSE78234, n=3 lines)", "GSE78234", "Phase7_Panobinostat_LinePseudobulk_BALL"),
    ]
    d_names, d_lfc, d_fdr = [], [], []
    for label, acc, ctr in cd19_drugs:
        hit = val_df[(val_df["dataset_accession"] == acc) & (val_df["contrast"] == ctr) & (val_df["gene_symbol"] == "CD19")]
        if not hit.empty:
            d_names.append(label)
            d_lfc.append(float(hit.iloc[0]["log2_fc_a_vs_b"]))
            d_fdr.append(float(hit.iloc[0]["sample_level_adj_p_value"]))

    y2 = np.arange(len(d_names))
    d_colors = [PALETTE["orange"] if v > 0 else PALETTE["vermillion"] for v in d_lfc]
    b2 = ax2.barh(y2, d_lfc, color=d_colors, height=0.52)
    ax2.axvline(0.0, color="#333333", linewidth=1.0)
    ax2.set_yticks(y2)
    ax2.set_yticklabels(d_names)
    ax2.invert_yaxis()
    ax2.set_xlim(-0.28, 0.48)
    ax2.set_xlabel("Sample-Level / Pseudobulk CD19 RNA log2 Fold Change")
    ax2.set_title("B. Tested B-ALL Small Molecules (0/5 FDR < 0.05 for CD19)")
    ax2.grid(axis="x", linestyle=":", alpha=0.5)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    for bar, lfc, fdr in zip(b2, d_lfc, d_fdr):
        x_pos = max(lfc, 0.0) + 0.015
        ax2.text(x_pos, bar.get_y() + bar.get_height() / 2, f"LFC={lfc:+.3f} (FDR={fdr:.2f})", va="center", ha="left", fontsize=7.8)

    fig.suptitle(
        "Fig 3. Drug Candidate Evidence Audit (n=82 Compounds) and Experimental B-ALL CD19 RNA Contrasts",
        fontsize=12,
        fontweight="bold",
        y=0.98,
    )
    fig.tight_layout(rect=(0, 0.02, 1, 0.94), w_pad=3.2)
    out = fig_dir / "fig3_drug_evidence_classification.png"
    fig.savefig(out, bbox_inches="tight", dpi=300)
    plt.close(fig)
    return str(out)


def plot_fig4_antigen_escape_tradeoff(fig_dir: Path, settings: AppSettings) -> str:
    """Plot six-antigen B-ALL log2FC heatmap highlighting collateral loss vs CD276 induction."""
    val_df = pd.read_csv(settings.reports_dir / "phase7" / "phase7_sample_level_ball_validation.csv")
    antigens = ["CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276"]
    contrasts = [
        ("GSE191007 sgNUDT21 (n=3 lines)", "GSE191007", "Phase7_sgNUDT21_vs_ROSA_LinePseudobulk_BCP_ALL"),
        ("GSE191007 sgZNF143 (n=3 lines)", "GSE191007", "Phase7_sgZNF143_vs_sgROSA_LinePseudobulk_BCP_ALL"),
        ("GSE225754 shIKZF1 (n=3 lines)", "GSE225754", "Phase7_shIKZF1_LinePseudobulk_BALL"),
        ("GSE212591 Decitabine (n=6 lines)", "GSE212591", "Phase7_Decitabine_LinePseudobulk_KMT2A_ALL"),
        ("GSE212591 Azacitidine (n=6 lines)", "GSE212591", "Phase7_Azacitidine_LinePseudobulk_KMT2A_ALL"),
        ("GSE221273 MI-2 MALT1i (n=12 lines)", "GSE221273", "Phase7_MALT1_MI2_MatchedPairs_12_BALL_Lines"),
        ("GSE78234 Panobinostat (n=3 lines)", "GSE78234", "Phase7_Panobinostat_LinePseudobulk_BALL"),
        ("GSE34880 Vorinostat (n=6 patients)", "GSE34880", "Phase7_Vorinostat_PrimaryPatient_Only_BALL"),
        ("GSE302493 CD44+ vs CD44- PDX (n=3 mice)", "GSE302493", "PDLTC_CR_CD44pos_vs_CD44neg_Paired_PDX_Mice"),
    ]
    mat = np.full((len(contrasts), len(antigens)), np.nan)
    sig = np.full((len(contrasts), len(antigens)), False)
    for i, (_, acc, ctr) in enumerate(contrasts):
        for j, ag in enumerate(antigens):
            sub = val_df[(val_df["dataset_accession"] == acc) & (val_df["contrast"] == ctr) & (val_df["gene_symbol"] == ag)]
            if not sub.empty:
                mat[i, j] = float(sub.iloc[0]["log2_fc_a_vs_b"])
                fdr = sub.iloc[0]["sample_level_adj_p_value"]
                sig[i, j] = bool(pd.notna(fdr) and float(fdr) < 0.05)

    fig, ax = plt.subplots(figsize=(10.2, 6.2), dpi=300)
    cmap = plt.get_cmap("RdBu_r").copy()
    cmap.set_bad(color="#E8E8E8")
    im = ax.imshow(mat, cmap=cmap, vmin=-2.0, vmax=2.0, aspect="auto")

    ax.set_xticks(np.arange(len(antigens)))
    ax.set_xticklabels(antigens, fontweight="bold")
    ax.set_yticks(np.arange(len(contrasts)))
    ax.set_yticklabels([c[0] for c in contrasts])

    for i in range(len(contrasts)):
        for j in range(len(antigens)):
            v = mat[i, j]
            if np.isnan(v):
                txt = "N/A"
                col = "#555555"
            else:
                txt = f"{v:+.2f}" + ("*" if sig[i, j] else "")
                col = "white" if abs(v) > 1.1 else "#111111"
            ax.text(j, i, txt, ha="center", va="center", color=col, fontsize=8.5, fontweight="bold" if sig[i, j] else "normal")

    cbar = fig.colorbar(im, ax=ax, shrink=0.85, pad=0.03)
    cbar.set_label("RNA log2 Fold Change (* indicates sample-level BH-FDR < 0.05)", fontsize=8.5)
    ax.set_title(
        "Fig 4. Six-Antigen Trade-Off & Collateral Escape Matrix Across Independent B-ALL Cohorts\n"
        "RNA measurements only (surface_protein_verified = False); MI-2 drives collateral loss of CD22/MS4A1/CD79A/CD72",
        pad=10,
    )
    fig.tight_layout()
    out = fig_dir / "fig4_antigen_escape_tradeoff.png"
    fig.savefig(out, bbox_inches="tight", dpi=300)
    plt.close(fig)
    return str(out)


def plot_fig5_rna_protein_surface_concordance(fig_dir: Path, settings: AppSettings) -> str:
    """Visualize separation across Level 1 RNA, Level 2 CCLE Total Protein, and Level 3 Surface."""
    df = pd.read_csv(settings.reports_dir / "phase8" / "phase8_rna_protein_surface_concordance.csv")
    antigens = ["CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276"]
    sub = df.set_index("gene_symbol").loc[antigens]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.0, 5.9), dpi=300, sharey=True)
    y = np.arange(len(antigens))
    h = 0.25

    r_all = sub["rna_vs_ccle_total_all_spearman_r"].fillna(0.0).values
    r_lym = sub["rna_vs_ccle_total_lymphoid_spearman_r"].fillna(0.0).values
    r_abseq = sub["gse302493_sc_rna_vs_abseq_surface_rho"].values

    ax1.barh(y - h, r_all, height=h, color=PALETTE["sky"], label="Level 2: CCLE RNA vs Total Lysate (All lines n=52..370)")
    ax1.barh(y, r_lym, height=h, color=PALETTE["blue"], label="Level 2: CCLE RNA vs Total Lysate (Lymphoid n=9..24)")
    for idx, val in enumerate(r_abseq):
        if pd.notna(val):
            ax1.barh(idx + h, float(val), height=h, color=PALETTE["vermillion"], label="Level 3: GSE302493 scRNA vs Surface AbSeq (42,999 cells, 2 mice)" if idx == 0 else None)
    ax1.axvline(0.0, color="#333333", linewidth=0.9)
    ax1.set_yticks(y)
    ax1.set_yticklabels(antigens, fontweight="bold")
    ax1.invert_yaxis()
    ax1.set_xlim(-0.05, 1.05)
    ax1.set_xlabel("Spearman Correlation Coefficient (r or rho)")
    ax1.set_title("A. RNA vs Total-Cell Lysate vs Surface AbSeq", pad=10)
    ax1.grid(axis="x", linestyle=":", alpha=0.5)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    for idx in range(len(antigens)):
        if pd.notna(r_abseq[idx]):
            ax1.text(float(r_abseq[idx]) + 0.02, idx + h, f"rho={float(r_abseq[idx]):.4f} (DECOUPLED)", va="center", ha="left", fontsize=7.6, color=PALETTE["vermillion"], fontweight="bold")
        else:
            ax1.text(0.02, idx + h, "AbSeq surface not in panel", va="center", ha="left", fontsize=7.3, color="#666666")
    ax1.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=1, fontsize=7.8, frameon=True)

    # Panel B: PXD016800 Cell-Surface MS N-glycoprotein sample coverage (/27 samples) & mean intensity
    px_n = sub["pxd016800_surface_n"].fillna(0).astype(int).values
    px_m = sub["pxd016800_surface_mean_log2"].fillna(0.0).values
    bars2 = ax2.barh(y, px_n, height=0.52, color=PALETTE["green"], alpha=0.88)
    ax2.axvline(27, color="#333333", linestyle=":", linewidth=1.0)
    ax2.set_xlim(0, 38)
    ax2.set_xlabel("PXD016800 Cell-Surface Detection Count (out of 27 Samples)")
    ax2.set_title("B. PXD016800 Baseline Surfaceome Coverage", pad=10)
    ax2.grid(axis="x", linestyle=":", alpha=0.5)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    for bar, n_val, m_val in zip(bars2, px_n, px_m):
        ax2.text(n_val + 0.8, bar.get_y() + bar.get_height() / 2, f"{n_val}/27 (log2={m_val:.1f})", va="center", ha="left", fontsize=8)

    fig.suptitle(
        "Fig 5. Three-Level Separation: RNA Co-Expression, Whole-Cell Total Lysate Protein, and Cell-Surface Epitopes",
        fontsize=12,
        fontweight="bold",
        y=0.98,
    )
    fig.tight_layout(rect=(0, 0.05, 1, 0.94), w_pad=3.0)
    out = fig_dir / "fig5_rna_protein_surface_concordance.png"
    fig.savefig(out, bbox_inches="tight", dpi=300)
    plt.close(fig)
    return str(out)


def plot_fig6_project_execution_status(fig_dir: Path, audit: dict[str, Any]) -> str:
    """Plot overall Phase 0-13 workflow status distinguishing verified compute vs deferred GPU/wet-lab."""
    acts = list(audit.get("activities") or [])
    status_palette = {
        "independently_validated": PALETTE["green"],
        "tested_locally": PALETTE["blue"],
        "implemented": PALETTE["sky"],
        "hypothesis": PALETTE["orange"],
        "deferred": PALETTE["vermillion"],
        "not_executed": PALETTE["slate"],
        "executed_in_cloud": PALETTE["purple"],
        "experimentally_validated": PALETTE["yellow"],
    }
    short_names = {
        "phase0_project_setup": "Phase 0: Project Setup & Dashboard",
        "phase1_dataset_discovery": "Phase 1: Dataset Discovery (29 Entries)",
        "phase2_acquisition_preprocessing": "Phase 2: Acquisition & Preprocessing",
        "phase3_baseline_biology": "Phase 3: Baseline Biological Analysis",
        "phase4_cloud_cellgemma_arch": "Phase 4: Cloud & Six-Pillar Framework",
        "phase5_expanded_hpa_cnv": "Phase 5: DepMap CN & 20-Gene HPA",
        "phase6_drug_audit_abseq": "Phase 6: 82-Drug Audit & AbSeq Surface",
        "phase7_pseudoreplication_closure": "Phase 7: Sample-Level B-ALL & NF4 Audit",
        "phase8_target_visibility_benchmark": "Phase 8: CD19 Top-1000 & Benchmark",
        "phase9_pilot_gate_design": "Phase 9: 2-Pilot Gate & Stage 1 Parser",
        "phase10_cloud_preflight": "Phase 10: Preflight & Bundle Ingestion",
        "phase11_missing_legacy_slot": "Phase 11: Legacy Slot (Absent in Git)",
        "phase12_cloud_inference_recovery": "Phase 12: Live Cloud Recovery Gate",
        "cellgemma_weights_and_gpu_inference": "CellGemma-E4B 0/13 GPU Inference",
        "drug_restoration_mechanistic_hypotheses": "82 Drug-Target Restoration Hypotheses",
        "wetlab_surface_cd19_validation": "Wet-Lab Flow CD19 / CAR-T Cytolysis",
        "phase13_evidence_integration": "Phase 13: Evidence Ledger & Manuscript",
    }
    labels = [short_names.get(str(a["id"]), f"{a['phase']}: {a['id']}") for a in acts]
    statuses = [str(a["status_label"]) for a in acts]
    y = np.arange(len(acts))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 6.8), dpi=300, gridspec_kw={"width_ratios": [1.35, 1.0]})
    colors = [status_palette.get(s, PALETTE["slate"]) for s in statuses]
    ax1.barh(y, np.ones(len(acts)), color=colors, height=0.68, edgecolor="white")
    ax1.set_yticks(y)
    ax1.set_yticklabels(labels, fontsize=8.3)
    ax1.invert_yaxis()
    ax1.set_xticks([])
    ax1.set_xlim(0, 1.02)
    ax1.set_title("A. Phase 0-13 Workstream Status Audit", pad=10)
    for yi, st_lbl in enumerate(statuses):
        ax1.text(0.5, yi, st_lbl.upper(), ha="center", va="center", color="white", fontsize=8.0, fontweight="bold")
    for s in ("top", "right", "bottom"):
        ax1.spines[s].set_visible(False)

    # Panel B: Status distribution bar chart + explicit zero counts
    order_s = ["independently_validated", "tested_locally", "implemented", "hypothesis", "deferred", "not_executed", "executed_in_cloud", "experimentally_validated"]
    sc = audit.get("status_counts") or {}
    cnts = [int(sc.get(k, 0)) for k in order_s]
    y2 = np.arange(len(order_s))
    c2 = [status_palette[k] for k in order_s]
    b2 = ax2.barh(y2, cnts, color=c2, height=0.6)
    ax2.set_yticks(y2)
    ax2.set_yticklabels(order_s, fontsize=8.5)
    ax2.invert_yaxis()
    ax2.set_xlim(0, max(cnts) + 2)
    ax2.set_xlabel("Workstream Count (Total Audits = 17)")
    ax2.set_title("B. Status Counts (GPU & Wet-Lab = 0)", pad=10)
    ax2.grid(axis="x", linestyle=":", alpha=0.5)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    for bar, val in zip(b2, cnts):
        ax2.text(val + 0.15, bar.get_y() + bar.get_height() / 2, str(val), va="center", ha="left", fontsize=8.5, fontweight="bold")

    fig.suptitle(
        "Fig 6. Project Execution Transparency Matrix: Budget INR 0 | OUTCOME_C_CLOUD_HARDWARE_UNAVAILABLE (0/13 GPU Runs) | Phase 11 Absent",
        fontsize=11.5,
        fontweight="bold",
        y=0.98,
    )
    fig.tight_layout(rect=(0, 0.02, 1, 0.94), w_pad=4.5)
    out = fig_dir / "fig6_project_execution_status.png"
    fig.savefig(out, bbox_inches="tight", dpi=300)
    plt.close(fig)
    return str(out)


def generate_all_phase13_figures(
    fig_dir: Path,
    audit: dict[str, Any],
    ranking_df: pd.DataFrame,
    drug_df: pd.DataFrame,
    drug_counts: dict[str, int],
    settings: AppSettings | None = None,
) -> list[str]:
    """Generate all 6 publication-ready figures for Phase 13 and return saved paths."""
    cfg = settings or get_settings()
    fig_dir.mkdir(parents=True, exist_ok=True)
    _configure_style()
    return [
        plot_fig1_six_pillar_ranking(fig_dir, ranking_df),
        plot_fig2_regulator_evidence(fig_dir, ranking_df, cfg),
        plot_fig3_drug_classification(fig_dir, drug_df, cfg),
        plot_fig4_antigen_escape_tradeoff(fig_dir, cfg),
        plot_fig5_rna_protein_surface_concordance(fig_dir, cfg),
        plot_fig6_project_execution_status(fig_dir, audit),
    ]
