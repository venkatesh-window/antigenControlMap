"""Baseline CD19 expression profiling and visualization across processed datasets."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns

from config.settings import AppSettings, get_settings
from src.baseline.statistical_utils import two_group_comparison


def summarize_cd19_by_dataset(settings: AppSettings | None = None) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Summarize CD19 expression distributions across every processed antigen-state table.

    Strictly preserves measurement units (never merges bulk log2(CPM+1), scRNA pseudobulk,
    and DepMap log2(TPM+1) into one combined distribution).
    """
    cfg = settings or get_settings()
    ag_dir = cfg.processed_data_dir / "antigen_states"
    all_rows: list[pd.DataFrame] = []
    summary_rows: list[dict[str, Any]] = []

    for csv_p in sorted(ag_dir.glob("*_antigen_states.csv")):
        df = pd.read_csv(csv_p, low_memory=False)
        if df.empty or "CD19_expr" not in df.columns:
            continue
        all_rows.append(df)
        acc = str(df["dataset_accession"].iloc[0])
        unit = str(df["measurement_unit"].iloc[0])
        vals = df["CD19_expr"].dropna().astype("float64")
        summary_rows.append(
            {
                "dataset_accession": acc,
                "measurement_unit": unit,
                "n_samples_total": int(len(df)),
                "n_cd19_measured": int(len(vals)),
                "n_cd19_missing": int(df["CD19_expr"].isna().sum()),
                "mean": float(vals.mean()) if len(vals) else float("nan"),
                "median": float(vals.median()) if len(vals) else float("nan"),
                "std": float(vals.std(ddof=1)) if len(vals) > 1 else float("nan"),
                "iqr": float(vals.quantile(0.75) - vals.quantile(0.25)) if len(vals) else float("nan"),
                "min": float(vals.min()) if len(vals) else float("nan"),
                "max": float(vals.max()) if len(vals) else float("nan"),
            }
        )

    combined_df = pd.concat(all_rows, ignore_index=True) if all_rows else pd.DataFrame()
    summary_df = pd.DataFrame(summary_rows)
    return summary_df, combined_df


def run_cd19_group_comparisons(settings: AppSettings | None = None) -> pd.DataFrame:
    """Compute within-dataset CD19 expression comparisons across valid biological strata."""
    cfg = settings or get_settings()
    ag_dir = cfg.processed_data_dir / "antigen_states"
    comparisons: list[dict[str, Any]] = []

    # 1. GSE153670: CR vs NR pre-CART19 B-ALL patients
    p153670 = ag_dir / "GSE153670_antigen_states.csv"
    if p153670.exists():
        df = pd.read_csv(p153670)
        cr = df[df["response_group"] == "CR"]["CD19_expr"].to_numpy()
        nr = df[df["response_group"] == "NR"]["CD19_expr"].to_numpy()
        stat = two_group_comparison(cr, nr)
        comparisons.append(
            {
                "dataset_accession": "GSE153670",
                "comparison": "CR vs NR (pre-CART19 B-ALL bone marrow)",
                "measurement_unit": "log2(CPM+1) bulk RNA-seq",
                "evidence_type": "Observational clinical cohort association",
                **stat,
            }
        )

    # 2. GSE191007: sgNUDT21 vs sgROSA and sgZNF143 vs sgROSA (BCP-ALL lines & all B-cell lines)
    p191007 = ag_dir / "GSE191007_antigen_states.csv"
    if p191007.exists():
        df = pd.read_csv(p191007)
        for subset_name, sub_df in [("All B-cell lines", df), ("BCP-ALL lines only", df[df["cancer_type"] == "BCP-ALL"])]:
            rosa = sub_df[sub_df["perturbation_target"] == "ROSA26 (control)"]["CD19_expr"].to_numpy()
            for target in ("NUDT21", "ZNF143"):
                ko = sub_df[sub_df["perturbation_target"] == target]["CD19_expr"].to_numpy()
                stat = two_group_comparison(ko, rosa)
                comparisons.append(
                    {
                        "dataset_accession": "GSE191007",
                        "comparison": f"sg{target} vs sgROSA ({subset_name})",
                        "measurement_unit": "log2(CPM+1) bulk RNA-seq",
                        "evidence_type": "Experimental CRISPR perturbation RNA",
                        **stat,
                    }
                )

    # 3. GSE153697: T2-CD19neg vs T1-CD19pos pseudobulk (descriptive n=1 vs 1)
    p153697 = ag_dir / "GSE153697_antigen_states.csv"
    if p153697.exists():
        df = pd.read_csv(p153697)
        pos = df[df["sorted_cd19_status"] == "CD19pos"]["CD19_expr"].to_numpy()
        neg = df[df["sorted_cd19_status"] == "CD19neg"]["CD19_expr"].to_numpy()
        stat = two_group_comparison(neg, pos)
        comparisons.append(
            {
                "dataset_accession": "GSE153697",
                "comparison": "CD19neg vs CD19pos hash pseudobulk (1 patient, T1 & T2)",
                "measurement_unit": "log2(CPM+1) scRNA pseudobulk",
                "evidence_type": "Experimental FACS/hash-sorted scRNA pseudobulk",
                **stat,
            }
        )

    # 4. GSE255306: Resistant REH vs Parental REH (descriptive n=1 vs 1)
    p255306 = ag_dir / "GSE255306_antigen_states.csv"
    if p255306.exists():
        df = pd.read_csv(p255306)
        res = df[df["response_group"] == "resistant_CD19low_CD22low"]["CD19_expr"].to_numpy()
        par = df[df["response_group"] == "parental_CD19high"]["CD19_expr"].to_numpy()
        stat = two_group_comparison(res, par)
        comparisons.append(
            {
                "dataset_accession": "GSE255306",
                "comparison": "Resistant REH vs Parental REH",
                "measurement_unit": "log2(CPM+1) bulk RNA-seq",
                "evidence_type": "Experimental adaptive resistance RNA (n=1 vs 1)",
                **stat,
            }
        )

    # 5. DepMap 24Q4: Lymphoid B-cell malignancy lines vs non-lymphoid lines
    pdm = ag_dir / "DEPMAP_24Q4_PUBLIC_antigen_states.csv"
    if pdm.exists():
        df = pd.read_csv(pdm, low_memory=False)
        b_lines = df[df["is_b_all_or_b_lymphoma"] == True]["CD19_expr"].to_numpy()  # noqa: E712
        other = df[df["is_lymphoid_lineage"] == False]["CD19_expr"].to_numpy()  # noqa: E712
        stat = two_group_comparison(b_lines, other)
        comparisons.append(
            {
                "dataset_accession": "DEPMAP_24Q4_PUBLIC",
                "comparison": "B-ALL / B-lymphoma cell lines vs Non-lymphoid cell lines",
                "measurement_unit": "log2(TPM+1) bulk RNA-seq",
                "evidence_type": "Observational cancer cell-line reference",
                **stat,
            }
        )

    return pd.DataFrame(comparisons)


def generate_cd19_expression_figures(settings: AppSettings | None = None) -> list[Path]:
    """Generate clean CD19 distribution, box/violin, and heatmap figures into reports/phase3/figures/."""
    cfg = settings or get_settings()
    fig_dir = cfg.reports_dir / "phase3" / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    ag_dir = cfg.processed_data_dir / "antigen_states"
    saved: list[Path] = []
    sns.set_theme(style="whitegrid", context="notebook")

    # Figure 1: Multi-panel CD19 distributions across datasets (separate axes per unit!)
    panels = [
        ("GSE191007", "GSE191007 (B-cell CRISPR KO, log2 CPM+1)", "perturbation_target"),
        ("GSE153670", "GSE153670 (Pre-CART19 CR vs NR, log2 CPM+1)", "response_group"),
        ("GSE153697", "GSE153697 (scRNA Pseudobulk, log2 CPM+1)", "sorted_cd19_status"),
        ("DEPMAP_24Q4_PUBLIC", "DepMap 24Q4 (B-cell vs Non-lymphoid, log2 TPM+1)", "is_b_all_or_b_lymphoma"),
    ]
    fig, axes = plt.subplots(2, 2, figsize=(13, 9))
    axes_flat = axes.ravel()
    for ax, (acc, title, grp_col) in zip(axes_flat, panels):
        csv_p = ag_dir / f"{acc}_antigen_states.csv"
        if not csv_p.exists():
            ax.set_title(f"{acc} (unavailable)")
            ax.axis("off")
            continue
        df = pd.read_csv(csv_p, low_memory=False)
        sub = df.dropna(subset=["CD19_expr"]).copy()
        if sub.empty:
            ax.set_title(f"{acc} (no CD19 measurements)")
            continue
        sub[grp_col] = sub[grp_col].fillna("Unknown").astype(str)
        sns.boxplot(data=sub, x=grp_col, y="CD19_expr", ax=ax, color="#99f6e4", width=0.5, fliersize=2)
        if len(sub) <= 150:
            sns.stripplot(data=sub, x=grp_col, y="CD19_expr", ax=ax, color="#0f766e", size=4, alpha=0.8)
        ax.set_title(title, fontsize=10.5, fontweight="bold")
        ax.set_xlabel("")
        ax.set_ylabel("CD19 Expression")
        ax.tick_params(axis="x", rotation=20)

    fig.suptitle("CD19 RNA Expression Across Verified Contexts (Units Kept Separate)", fontsize=13, fontweight="bold")
    fig.tight_layout()
    fig1_path = fig_dir / "cd19_expression_distributions.png"
    fig.savefig(fig1_path, dpi=180)
    plt.close(fig)
    saved.append(fig1_path)

    # Figure 2: GSE191007 cell-line x perturbation CD19 heatmap
    p191 = ag_dir / "GSE191007_antigen_states.csv"
    if p191.exists():
        df191 = pd.read_csv(p191)
        piv = df191.pivot_table(index="cell_type_or_line", columns="perturbation_target", values="CD19_expr", aggfunc="mean")
        if not piv.empty:
            fig2, ax2 = plt.subplots(figsize=(7.5, 4.5))
            sns.heatmap(piv, annot=True, fmt=".2f", cmap="YlGnBu", ax=ax2, cbar_kws={"label": "Mean CD19 log2(CPM+1)"})
            ax2.set_title("GSE191007: Mean CD19 Expression by Cell Line and CRISPR Perturbation", fontweight="bold")
            ax2.set_xlabel("sgRNA Target")
            ax2.set_ylabel("B-Cell Line")
            fig2.tight_layout()
            fig2_path = fig_dir / "gse191007_cd19_cellline_heatmap.png"
            fig2.savefig(fig2_path, dpi=180)
            plt.close(fig2)
            saved.append(fig2_path)

    # Figure 3: GSE153670 violin plot of CD19 in CR vs NR
    p153 = ag_dir / "GSE153670_antigen_states.csv"
    if p153.exists():
        df153 = pd.read_csv(p153).dropna(subset=["CD19_expr", "response_group"])
        if not df153.empty:
            fig3, ax3 = plt.subplots(figsize=(6.5, 4.5))
            sns.violinplot(data=df153, x="response_group", y="CD19_expr", ax=ax3, inner="box", color="#ccfbf1")
            sns.swarmplot(data=df153, x="response_group", y="CD19_expr", ax=ax3, color="#0f766e", size=6)
            ax3.set_title("GSE153670: Pre-CART19 Bone Marrow CD19 RNA by Response (CR vs NR)", fontweight="bold")
            ax3.set_xlabel("Clinical Outcome")
            ax3.set_ylabel("CD19 log2(CPM+1)")
            fig3.tight_layout()
            fig3_path = fig_dir / "gse153670_cd19_cr_vs_nr_violin.png"
            fig3.savefig(fig3_path, dpi=180)
            plt.close(fig3)
            saved.append(fig3_path)

    return saved
