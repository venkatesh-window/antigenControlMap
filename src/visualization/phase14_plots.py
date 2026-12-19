"""Phase 14 publication-quality 300 DPI research figures (zero emojis, Okabe-Ito palette)."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from config.settings import AppSettings, get_settings

PAL = {
    "blue": "#0072B2",
    "sky": "#56B4E9",
    "orange": "#E69F00",
    "vermillion": "#D55E00",
    "green": "#009E73",
    "purple": "#CC79A7",
    "slate": "#4D4D4D",
}


def _style() -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans", "Arial"],
            "axes.edgecolor": "#333333",
            "axes.linewidth": 0.8,
            "axes.titlesize": 11,
            "axes.titleweight": "bold",
            "axes.labelsize": 9.2,
            "xtick.labelsize": 8.2,
            "ytick.labelsize": 8.2,
            "figure.facecolor": "white",
        }
    )


def plot_p14_gse153697_subclones(fig_dir: Path, rep14: Path) -> str | None:
    p = rep14 / "gse153697_subclone_contrasts.csv"
    if not p.exists():
        return None
    df = pd.read_csv(p)
    genes = ["CD19", "CD22", "MS4A1", "CD79A", "CD72", "PAX5", "EBF1", "IKZF1", "BTK", "ZNF143", "NUDT21", "CD81"]
    c_order = [
        ("T1_CD19neg_vs_T1_CD19pos_preexisting", "Pre: T1-CD19neg vs T1-CD19pos\n(n=524 vs 1,189 cells)"),
        ("T2_CD19neg_vs_T1_CD19pos_relapse_vs_pre", "Relapse: T2-CD19neg vs T1-CD19pos\n(n=764 vs 1,189 cells)"),
        ("T2_CD19neg_vs_T2_CD19pos_relapse_sorted", "Relapse: T2-CD19neg vs T2-CD19pos\n(n=764 vs 442 cells)"),
    ]
    mat = np.full((len(genes), len(c_order)), np.nan)
    for j, (ck, _) in enumerate(c_order):
        sub = df[df["contrast"] == ck].set_index("gene_symbol")
        for i, g in enumerate(genes):
            if g in sub.index:
                mat[i, j] = float(sub.loc[g, "approx_log2fc"])

    fig, ax = plt.subplots(figsize=(9.5, 6.2), dpi=300)
    im = ax.imshow(mat, cmap="RdBu_r", vmin=-2.0, vmax=2.0, aspect="auto")
    ax.set_xticks(range(len(c_order)))
    ax.set_xticklabels([x[1] for x in c_order], fontsize=8.4)
    ax.set_yticks(range(len(genes)))
    ax.set_yticklabels(genes, fontweight="bold")
    for i in range(len(genes)):
        for j in range(len(c_order)):
            v = mat[i, j]
            if np.isfinite(v):
                ax.text(j, i, f"{v:+.2f}", ha="center", va="center", color="white" if abs(v) > 1.1 else "#111111", fontsize=8.5)
    cb = fig.colorbar(im, ax=ax, shrink=0.82, pad=0.03)
    cb.set_label("Approx. log2 Fold Change (log1p CP10k / ln2)", fontsize=8.5)
    ax.set_title(
        "Phase 14 Fig 1. GSE153697 Pre-Existing & Relapse CD19-Negative Subclones\n"
        "Descriptive single-patient analysis (n=1 patient, 2,919 cells; NOT multi-patient clinical cohort)",
        pad=10,
    )
    fig.tight_layout()
    out = fig_dir / "p14_fig1_gse153697_subclones.png"
    fig.savefig(out, bbox_inches="tight", dpi=300)
    plt.close(fig)
    return str(out)


def plot_p14_citeseq_rna_vs_surface(fig_dir: Path, rep14: Path) -> str | None:
    p = rep14 / "mendeley_citeseq_paired_concordance.csv"
    if not p.exists():
        return None
    df = pd.read_csv(p)
    sub = df[df["gene_symbol"].isin(["CD19", "CD22", "MS4A1", "CD20", "CD81"]) & df["sc_rna_vs_abseq_spearman_rho"].notna()]
    if sub.empty:
        return None
    fig, ax = plt.subplots(figsize=(10.4, 5.2), dpi=300)
    piv = sub.pivot_table(index="sample_name", columns="gene_symbol", values="sc_rna_vs_abseq_spearman_rho", aggfunc="mean")
    x = np.arange(len(piv.index))
    width = 0.78 / max(len(piv.columns), 1)
    colors = [PAL["vermillion"], PAL["blue"], PAL["green"], PAL["orange"]]
    for j, col in enumerate(piv.columns):
        vals = piv[col].fillna(0.0).values
        ax.bar(x + (j - (len(piv.columns) - 1) / 2.0) * width, vals, width=width, color=colors[j % len(colors)], label=f"{col} (RNA vs AbSeq CLR)")
    ax.axhline(0.0, color="#333333", lw=0.9)
    ax.set_xticks(x)
    ax.set_xticklabels(piv.index, rotation=28, ha="right")
    ax.set_ylabel("Within-Sample Single-Cell Spearman rho\n(RNA log1p vs AbSeq Surface Protein CLR)")
    ax.set_ylim(-0.30, max(0.65, float(sub["sc_rna_vs_abseq_spearman_rho"].max()) + 0.15))
    ax.set_title(
        "Phase 14 Fig 2. Domizi et al. (2025) CITE-seq Paired RNA vs Surface AbSeq Protein Concordance\n"
        "Mendeley 10.17632/x6kkjp7xyv.1 (Singlets only; n_cells != independent patients)",
        pad=10,
    )
    ax.grid(axis="y", linestyle=":", alpha=0.5)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="upper right", frameon=True, fontsize=8.0)
    fig.tight_layout()
    out = fig_dir / "p14_fig2_citeseq_rna_vs_abseq.png"
    fig.savefig(out, bbox_inches="tight", dpi=300)
    plt.close(fig)
    return str(out)


def plot_p14_ikaros_atac_vs_rna(fig_dir: Path, rep14: Path) -> str | None:
    p = rep14 / "ikaros_2025_rna_atac_integration.csv"
    if not p.exists() or "rna_shIKZF1_pooled_log2fc" not in pd.read_csv(p, nrows=1).columns:
        return None
    df = pd.read_csv(p).dropna(subset=["atac_log2fc_kd_vs_wt_cis25kb", "rna_shIKZF1_pooled_log2fc"])
    if df.empty:
        return None
    fig, ax = plt.subplots(figsize=(9.0, 6.0), dpi=300)
    ax.axhline(0.0, color="#666666", lw=0.8, linestyle="--")
    ax.axvline(0.0, color="#666666", lw=0.8, linestyle="--")
    is_ag = df["gene_symbol"].isin(["CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276", "GPNMB"])
    ax.scatter(df.loc[~is_ag, "atac_log2fc_kd_vs_wt_cis25kb"], df.loc[~is_ag, "rna_shIKZF1_pooled_log2fc"], c=PAL["blue"], s=65, label="Candidate Regulators")
    ax.scatter(df.loc[is_ag, "atac_log2fc_kd_vs_wt_cis25kb"], df.loc[is_ag, "rna_shIKZF1_pooled_log2fc"], c=PAL["vermillion"], s=95, marker="D", label="CAR-T Target Antigens")
    label_offsets = {
        "ZNF143": (-12, 8),
        "CUL1": (6, -10),
        "SYK": (6, -10),
        "EZH2": (6, 8),
    }
    for _, r in df.iterrows():
        sym = str(r["gene_symbol"])
        dx, dy = label_offsets.get(sym, (5, 4))
        ha = "right" if dx < 0 else "left"
        ax.annotate(sym, (r["atac_log2fc_kd_vs_wt_cis25kb"], r["rna_shIKZF1_pooled_log2fc"]), xytext=(dx, dy), textcoords="offset points", ha=ha, fontsize=7.8)
    ax.set_xlabel("GSE225752 ATAC-seq Accessibility log2FC (shIKZF1 / WT, +-25kb cis window)")
    ax.set_ylabel("GSE225754 Bulk RNA-seq log2FC (shIKZF1 / WT, n=3 B-ALL lines)")
    ax.set_title(
        "Phase 14 Fig 3. IKAROS 2025 SuperSeries (GSE225755): Chromatin Accessibility vs RNA Change\n"
        "Paired NALM6, REH, and SUP-B15 B-ALL lines (12 narrowPeak files + 12 RNA libraries; 0 patients)",
        pad=10,
    )
    ax.grid(linestyle=":", alpha=0.4)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="upper left", frameon=True, fontsize=8.2)
    fig.tight_layout()
    out = fig_dir / "p14_fig3_ikaros_atac_vs_rna.png"
    fig.savefig(out, bbox_inches="tight", dpi=300)
    plt.close(fig)
    return str(out)


def plot_p14_gtex_vs_hpa_safety(fig_dir: Path, rep14: Path) -> str | None:
    p_rk = rep14 / "phase14_regulator_ranking.csv"
    if not p_rk.exists():
        return None
    df = pd.read_csv(p_rk)
    sub = df.dropna(subset=["gtex_v8_non_lymphoid_ge10_tpm"]).sort_values("phase14_rank").head(12).iloc[::-1]
    if sub.empty:
        return None
    fig, ax = plt.subplots(figsize=(10.2, 5.8), dpi=300)
    y = np.arange(len(sub))
    ax.barh(y + 0.18, sub["gtex_v8_non_lymphoid_ge10_tpm"].fillna(0.0), height=0.34, color=PAL["vermillion"], label="GTEx v8 Non-Lymphoid Tissues >=10 TPM (max 51)")
    ax.barh(y - 0.18, sub["hpa_non_lymphoid_ge_10ntpm"].fillna(0.0), height=0.34, color=PAL["blue"], label="HPA v24+ Non-Lymphoid Tissues >=10 nTPM (max 46)")
    ax.set_yticks(y)
    ax.set_yticklabels([f"#{int(r['phase14_rank'])} {r['gene_symbol']}" for _, r in sub.iterrows()])
    ax.set_xlabel("Count of Healthy Non-Lymphoid Tissues with Moderate/High Expression (>=10 TPM/nTPM)")
    ax.set_title(
        "Phase 14 Fig 4. Dual-Atlas Healthy-Tissue Selectivity: GTEx v8 (54 Tissues) vs HPA v24+ (51 Tissues)\n"
        "Lower bar count = more B-lineage restricted safety profile (RNA only; not CAR-T toxicity proof)",
        pad=10,
    )
    ax.grid(axis="x", linestyle=":", alpha=0.5)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=2, frameon=True, fontsize=8.0)
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    out = fig_dir / "p14_fig4_gtex_vs_hpa_safety.png"
    fig.savefig(out, bbox_inches="tight", dpi=300)
    plt.close(fig)
    return str(out)


def plot_p14_ranking_with_ci(fig_dir: Path, rep14: Path) -> str | None:
    p_rk = rep14 / "phase14_regulator_ranking.csv"
    if not p_rk.exists():
        return None
    df = pd.read_csv(p_rk).sort_values("phase14_rank").head(15).iloc[::-1]
    fig, ax = plt.subplots(figsize=(10.2, 6.2), dpi=300)
    y = np.arange(len(df))
    x = df["phase14_index"].values
    err_lo = np.maximum(0.0, x - df["bootstrap_ci95_low"].values)
    err_hi = np.maximum(0.0, df["bootstrap_ci95_high"].values - x)
    colors = [PAL["green"] if t == "FAVORABLE_PRECLINICAL_SELECTIVITY" else (PAL["vermillion"] if t == "LOW_SAFETY_ESSENTIAL" else PAL["blue"]) for t in df["safety_concern_tier"]]
    ax.barh(y, x, xerr=[err_lo, err_hi], capsize=3, color=colors, alpha=0.90, height=0.64, ecolor="#333333", error_kw={"lw": 1.0})
    ax.axvline(0.70, color="#B22222", linestyle="--", lw=1.4, label="Surface-Proof Ceiling (0.70)")
    ax.set_yticks(y)
    ax.set_yticklabels([f"#{int(r['phase14_rank'])} {r['gene_symbol']}" for _, r in df.iterrows()])
    ax.set_xlim(0.0, 0.85)
    ax.set_xlabel("Phase 14 Six-Pillar Evidence Index with 95% Inter-Pillar Bootstrap CI")
    ax.set_title(
        "Phase 14 Fig 5. Top 15 Regulators with Bootstrap Uncertainty & 0.70 Surface-Proof Cap\n"
        "CellGemma direct scores = NOT EXECUTED (NaN); surface_protein_restoration_proven = False",
        pad=10,
    )
    ax.grid(axis="x", linestyle=":", alpha=0.5)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="lower right", frameon=True, fontsize=8.2)
    fig.tight_layout()
    out = fig_dir / "p14_fig5_ranking_bootstrap_ci.png"
    fig.savefig(out, bbox_inches="tight", dpi=300)
    plt.close(fig)
    return str(out)


def generate_phase14_figures(settings: AppSettings | None = None) -> list[str]:
    cfg = settings or get_settings()
    rep14 = cfg.reports_dir / "phase14"
    fig_dir = rep14 / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    _style()
    paths = [
        plot_p14_gse153697_subclones(fig_dir, rep14),
        plot_p14_citeseq_rna_vs_surface(fig_dir, rep14),
        plot_p14_ikaros_atac_vs_rna(fig_dir, rep14),
        plot_p14_gtex_vs_hpa_safety(fig_dir, rep14),
        plot_p14_ranking_with_ci(fig_dir, rep14),
    ]
    return [p for p in paths if p]
