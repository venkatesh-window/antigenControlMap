"""Phase 15 publication-quality 300 DPI figures (zero emojis, Okabe-Ito palette)."""

from __future__ import annotations

from pathlib import Path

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
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial"],
        "axes.edgecolor": "#333333",
        "axes.linewidth": 0.8,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.0,
        "xtick.labelsize": 8.0,
        "ytick.labelsize": 8.0,
        "figure.facecolor": "white",
    })


def plot_p15_memory_and_visibility(fig_dir: Path, rep15: Path) -> str | None:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.0, 4.9), dpi=300)

    # Panel A: Hardware VRAM feasibility (exact Range-verified safetensors math)
    labels = ["Unquantized\nPLE+Embed", "4-bit NF4\nStatic", "4-bit NF4\nEst. Peak", "Local RTX\n3050 (6G)", "Colab T4\n(15G)", "Kaggle T4x2\n(30G)"]
    vals = [6.999, 9.071, 12.2, 6.0, 15.0, 30.0]
    cols = [PAL["slate"], PAL["blue"], PAL["orange"], PAL["vermillion"], PAL["green"], PAL["green"]]
    x = np.arange(len(labels))
    ax1.bar(x, vals, color=cols, alpha=0.92, width=0.68, edgecolor="#222222", lw=0.6)
    ax1.axhline(12.2, color=PAL["vermillion"], linestyle="--", lw=1.1, label="Est. Peak NF4 VRAM (12.2 GiB)")
    for xi, vi in zip(x, vals):
        ax1.text(xi, vi + 0.6, f"{vi:.2f}", ha="center", va="bottom", fontsize=7.6)
    ax1.set_xticks(x)
    ax1.set_xticklabels(labels, fontsize=7.4)
    ax1.set_ylim(0, 34.5)
    ax1.set_ylabel("Memory / VRAM (GiB)")
    ax1.set_title("A. Verified CellGemma E4B VRAM vs Hardware\n(15,461,062,740 B BF16; 0 B Weights Downloaded)", pad=8)
    ax1.grid(axis="y", linestyle=":", alpha=0.5)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="upper left", fontsize=7.6, frameon=True)

    # Panel B: GSE153670 top_k=1000 baseline gene rank (Jurkat vs Tahoe)
    gp = rep15 / "phase15_gene_token_compatibility.csv"
    if gp.exists():
        gdf = pd.read_csv(gp).sort_values("gse153670_jurkat_rank")
        y = np.arange(len(gdf))
        ax2.scatter(gdf["gse153670_jurkat_rank"], y, color=PAL["blue"], s=32, label="Jurkat decoder (T-ALL)")
        ax2.scatter(gdf["gse153670_tahoe_rank"], y, color=PAL["vermillion"], s=28, marker="x", label="Tahoe decoder (solid)")
        ax2.axvline(1000, color="#B22222", linestyle="--", lw=1.2, label="Official top_k=1,000 cutoff")
        ax2.set_xscale("log")
        ax2.set_yticks(y)
        ax2.set_yticklabels(gdf["gene_symbol"], fontsize=7.0)
        ax2.set_xlabel("GSE153670 Median-CPM Rank (log scale; left = visible)")
        ax2.set_title("B. 22 Panel Genes in Official top_k=1,000 Window\n(12/22 visible; CD19 #325/#356; ZNF143 #6844/#7248)", pad=8)
        ax2.grid(axis="x", linestyle=":", alpha=0.5)
        ax2.spines["top"].set_visible(False)
        ax2.spines["right"].set_visible(False)
        ax2.legend(loc="lower right", fontsize=7.3, frameon=True)

    fig.tight_layout()
    out = fig_dir / "p15_fig1_memory_and_prompt_visibility.png"
    fig.savefig(out, bbox_inches="tight", dpi=300)
    plt.close(fig)
    return str(out)


def plot_p15_mc_baseline_and_ablation(fig_dir: Path, rep15: Path) -> str | None:
    mc_p = rep15 / "phase15_random_baseline_mc.json"
    ab_p = rep15 / "phase15_drug_ablation_study.csv"
    if not mc_p.exists() or not ab_p.exists():
        return None
    import json
    mc = json.loads(mc_p.read_text(encoding="utf-8"))
    ab = pd.read_csv(ab_p)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 5.0), dpi=300)

    # Panel A: Observed Top-5 hits vs 30,000-draw Monte Carlo random baseline
    cats = ["Grade-C Drugs\n(k=3 of 85; NOT validated)", "All-5 Bench Regs\n(k=5 of 21)", "Grade-A Regs\n(k=2 of 21: NUDT21/ZNF143)"]
    obs = [mc["mc_drugs_grade_c_85"]["observed_top5_hits"], mc["mc_regulators_all5_21"]["observed_top5_hits"], mc["mc_regulators_grade_a_2_21"]["observed_top5_hits"]]
    rnd = [mc["mc_drugs_grade_c_85"]["random_mean_top5_hits"], mc["mc_regulators_all5_21"]["random_mean_top5_hits"], mc["mc_regulators_grade_a_2_21"]["random_mean_top5_hits"]]
    pvals = [mc["mc_drugs_grade_c_85"]["empirical_p_top5_ge_obs"], mc["mc_regulators_all5_21"]["empirical_p_top5_ge_obs"], mc["mc_regulators_grade_a_2_21"]["empirical_p_top5_ge_obs"]]
    x = np.arange(len(cats))
    w = 0.34
    ax1.bar(x - w / 2, obs, width=w, color=PAL["blue"], label="Observed Top-5 Hits")
    ax1.bar(x + w / 2, rnd, width=w, color=PAL["orange"], label="Random Mean (30k draws)")
    for xi, ov, pv in zip(x, obs, pvals):
        ax1.text(xi, max(ov, rnd[xi]) + 0.14, f"p={pv:.3f}", ha="center", fontsize=8.0, fontweight="bold")
    ax1.set_xticks(x)
    ax1.set_xticklabels(cats, fontsize=7.6)
    ax1.set_ylim(0, 2.7)
    ax1.set_ylabel("Top-5 Benchmark Recovery (Count)")
    ax1.set_title("A. Observed vs Random Monte Carlo Top-5 Hits\n(CellGemma Route 1 = NOT EXECUTED)", pad=8)
    ax1.grid(axis="y", linestyle=":", alpha=0.5)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="upper right", fontsize=7.6, frameon=True)

    # Panel B: Leave-one-component-out ablation Spearman rho vs full model
    d_ab = ab[ab["entity"] == "drug_route2_85"].iloc[::-1]
    y = np.arange(len(d_ab))
    cols = [PAL["vermillion"] if v < 0.7 else (PAL["orange"] if v < 0.95 else PAL["green"]) for v in d_ab["spearman_rho_vs_full"]]
    ax2.barh(y, d_ab["spearman_rho_vs_full"], color=cols, height=0.62, edgecolor="#222222", lw=0.5)
    for yi, val in zip(y, d_ab["spearman_rho_vs_full"]):
        ax2.text(val + 0.015, yi, f"{val:.3f}", va="center", fontsize=7.6)
    ax2.set_yticks(y)
    ax2.set_yticklabels(d_ab["ablation"], fontsize=7.4)
    ax2.set_xlim(0.0, 1.16)
    ax2.set_xlabel("Spearman rho vs Full Route 2 Ranking (85 Compounds)")
    ax2.set_title("B. Route 2 Drug Ranking Ablation Sensitivity\n(Exposes ChEMBL MoA Annotation Dominance)", pad=8)
    ax2.grid(axis="x", linestyle=":", alpha=0.5)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    fig.tight_layout()
    out = fig_dir / "p15_fig2_mc_baseline_and_ablation.png"
    fig.savefig(out, bbox_inches="tight", dpi=300)
    plt.close(fig)
    return str(out)


def plot_p15_empirical_ball_contrasts(fig_dir: Path, rep15: Path) -> str | None:
    bp = rep15 / "phase15_baseline_benchmark.csv"
    if not bp.exists():
        return None
    df = pd.read_csv(bp).dropna(subset=["cd19_empirical_log2fc"]).sort_values("cd19_empirical_log2fc")
    fig, ax = plt.subplots(figsize=(10.4, 5.2), dpi=300)
    y = np.arange(len(df))
    x = df["cd19_empirical_log2fc"].to_numpy(dtype=float)
    lo = np.maximum(0.0, x - df["cd19_ci95_low"].to_numpy(dtype=float))
    hi = np.maximum(0.0, df["cd19_ci95_high"].to_numpy(dtype=float) - x)
    colors = [
        PAL["green"] if "POSITIVE_CONTROL_REPRESSOR" in r else (PAL["vermillion"] if "POSITIVE_CONTROL_ACTIVATOR" in r else (PAL["purple"] if "NEGATIVE" in r else PAL["blue"]))
        for r in df["control_or_cohort_role"]
    ]
    ax.barh(y, x, xerr=[lo, hi], capsize=3, color=colors, height=0.62, alpha=0.90, ecolor="#333333", error_kw={"lw": 0.9})
    ax.axvline(0.0, color="#222222", lw=0.9)
    labels = [f"{r['dataset_accession']} | {r['contrast'].replace('Phase7_', '')[:30]} (n={int(r['n_biological_units'])}, FDR={r['cd19_bh_fdr']:.3f})" for _, r in df.iterrows()]
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=7.6)
    ax.set_xlabel("Empirical Sample-Level CD19 RNA log2FC (95% CI; NOT Surface Protein)")
    ax.set_title(
        "Phase 15 Fig 3. Independent B-ALL Empirical CD19 RNA Benchmark Contrasts\n"
        "Non-CellGemma Reference Bars (0 pretraining-overlapping datasets; CellGemma = NOT EXECUTED)",
        pad=10,
    )
    ax.grid(axis="x", linestyle=":", alpha=0.5)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout()
    out = fig_dir / "p15_fig3_empirical_ball_benchmarks.png"
    fig.savefig(out, bbox_inches="tight", dpi=300)
    plt.close(fig)
    return str(out)


def generate_phase15_figures(settings: AppSettings | None = None) -> list[str]:
    cfg = settings or get_settings()
    rep15 = cfg.reports_dir / "phase15"
    fig_dir = rep15 / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    _style()
    paths = [
        plot_p15_memory_and_visibility(fig_dir, rep15),
        plot_p15_mc_baseline_and_ablation(fig_dir, rep15),
        plot_p15_empirical_ball_contrasts(fig_dir, rep15),
    ]
    return [p for p in paths if p]
