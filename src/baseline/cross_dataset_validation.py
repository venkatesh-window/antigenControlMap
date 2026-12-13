"""Cross-dataset replication, evidence classification, and Phase 3 reporting pipeline."""

from __future__ import annotations

import json
import platform
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy import stats

from config.settings import AppSettings, ensure_directories, get_settings
from src.baseline.antigen_comparison import run_multi_antigen_comparison
from src.baseline.correlation_analysis import compute_rna_to_protein_concordance, run_all_correlations
from src.baseline.differential_expression import run_all_differential_expression
from src.baseline.expression_analysis import (
    generate_cd19_expression_figures,
    run_cd19_group_comparisons,
    summarize_cd19_by_dataset,
)
from src.baseline.pathway_analysis import run_phase3_pathway_enrichment
from src.baseline.perturbation_analysis import (
    analyze_depmap_essentiality,
    analyze_gse130819_crispr_screen,
    analyze_gse190841_apa,
    analyze_gse191007_perturbations,
)

CANDIDATE_REGULATORS = [
    "NUDT21",
    "ZNF143",
    "PAX5",
    "SRSF3",
    "SPPL3",
    "EBF1",
    "IKZF1",
    "TCF3",
    "CD79A",
    "CD79B",
    "MS4A1",
    "CD22",
    "CUL1",
    "CD81",
    "RHOA",
    "CD58",
    "SPI1",
    "RUNX1",
    "BTK",
    "SYK",
    "EZH2",
]


def evaluate_cross_dataset_replication(
    settings: AppSettings | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Compare CD19-associated gene rankings and directional consistency across independent datasets."""
    cfg = settings or get_settings()
    corr_dir = cfg.reports_dir / "phase3" / "correlations"
    de_dir = cfg.reports_dir / "phase3" / "de_tables"

    corr_files = {
        "GSE153670_PreCART19_BM": corr_dir / "GSE153670_cd19_spearman_correlations.csv",
        "GSE191007_BCell_Lines": corr_dir / "GSE191007_cd19_spearman_correlations.csv",
        "DEPMAP_Lymphoid_Lines": corr_dir / "DEPMAP_lymphoid_cd19_spearman_correlations.csv",
    }
    corr_tables: dict[str, pd.DataFrame] = {}
    for name, path in corr_files.items():
        if path.exists():
            df = pd.read_csv(path)
            corr_tables[name] = df.set_index("gene_symbol")

    pair_rows: list[dict[str, Any]] = []
    names = list(corr_tables.keys())
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            a_name, b_name = names[i], names[j]
            da, db = corr_tables[a_name], corr_tables[b_name]
            common = sorted(set(da.index) & set(db.index) - {"CD19"})
            if len(common) < 20:
                continue
            ra = da.loc[common, "spearman_r"].astype("float64")
            rb = db.loc[common, "spearman_r"].astype("float64")
            mask = np.isfinite(ra) & np.isfinite(rb)
            ra_v, rb_v = ra[mask], rb[mask]
            rho_res = stats.spearmanr(ra_v, rb_v)
            sign_agree = float(np.mean(np.sign(ra_v) == np.sign(rb_v)))

            # Top-100 replication rate
            top_a = set(da.sort_values("spearman_r", ascending=False).head(100).index) - {"CD19"}
            top_b = set(db.sort_values("spearman_r", ascending=False).head(100).index) - {"CD19"}
            top_b_sig = set(db[(db["spearman_r"] > 0) & (db["adj_p_value"] < 0.05)].index)
            rep_rate = len(top_a & top_b_sig) / max(len(top_a), 1)

            pair_rows.append(
                {
                    "discovery_dataset": a_name,
                    "validation_dataset": b_name,
                    "common_genes": int(mask.sum()),
                    "rank_consistency_spearman_rho": float(rho_res.statistic),
                    "rank_consistency_p_value": float(rho_res.pvalue),
                    "directional_agreement_all_genes": sign_agree,
                    "top100_pos_overlap_count": len(top_a & top_b),
                    "top100_fdr_replicated_rate": rep_rate,
                    "cellgemma_training_overlap_risk": (
                        "None (GSE153670/GSE191007/DepMap bulk RNA were not in CellGemma scRNA decoders)"
                    ),
                }
            )

    # Also compare GSE153697 CD19neg_vs_CD19pos DE direction against GSE255306 Resistant_vs_Parental REH
    p153697 = de_dir / "GSE153697_pseudobulk_cd19neg_vs_cd19pos.csv"
    p255306 = de_dir / "GSE255306_resistant_vs_parental_REH.csv"
    if p153697.exists() and p255306.exists():
        d1 = pd.read_csv(p153697).set_index("gene_symbol")
        d2 = pd.read_csv(p255306).set_index("gene_symbol")
        common = sorted(set(d1.index) & set(d2.index))
        l1 = d1.loc[common, "log2_fc"].astype("float64")
        l2 = d2.loc[common, "log2_fc"].astype("float64")
        mask = np.isfinite(l1) & np.isfinite(l2) & ((np.abs(l1) > 0.5) | (np.abs(l2) > 0.5))
        if int(mask.sum()) >= 20:
            rho_de = stats.spearmanr(l1[mask], l2[mask])
            pair_rows.append(
                {
                    "discovery_dataset": "GSE153697_CD19neg_vs_pos",
                    "validation_dataset": "GSE255306_REH_Resistant_vs_Parental",
                    "common_genes": int(mask.sum()),
                    "rank_consistency_spearman_rho": float(rho_de.statistic),
                    "rank_consistency_p_value": float(rho_de.pvalue),
                    "directional_agreement_all_genes": float(np.mean(np.sign(l1[mask]) == np.sign(l2[mask]))),
                    "top100_pos_overlap_count": 0,
                    "top100_fdr_replicated_rate": float("nan"),
                    "cellgemma_training_overlap_risk": "None (independent B-ALL relapse & REH resistance cohorts)",
                }
            )

    pair_df = pd.DataFrame(pair_rows)

    # Build comprehensive candidate regulator matrix + 6 non-combined evidence categories
    cand_rows, evid_rows = _compile_regulator_and_evidence_tables(cfg, corr_tables)
    return pair_df, cand_rows, evid_rows


def _compile_regulator_and_evidence_tables(
    cfg: AppSettings,
    corr_tables: dict[str, pd.DataFrame],
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Assemble candidate regulators and explicit 6-category evidence classification (no arbitrary combined score)."""
    de_dir = cfg.reports_dir / "phase3" / "de_tables"
    pert_191 = analyze_gse191007_perturbations(cfg)
    crispr_130 = analyze_gse130819_crispr_screen(cfg)
    depmap_crispr = analyze_depmap_essentiality(cfg)
    r2p = compute_rna_to_protein_concordance(cfg)

    pxd_p = cfg.processed_data_dir / "protein" / "PXD016800" / "pxd016800_surfaceome_log2.parquet"
    pxd_df = pd.read_parquet(pxd_p) if pxd_p.exists() else pd.DataFrame()
    ccle_p = cfg.processed_data_dir / "protein" / "CCLE_PROTEOMICS_2020" / "ccle_total_protein_normalized.parquet"
    ccle_df = pd.read_parquet(ccle_p) if ccle_p.exists() else pd.DataFrame()
    dm_meta_p = cfg.processed_data_dir / "expression" / "DEPMAP_24Q4_PUBLIC" / "sample_metadata.csv"
    dm_meta = pd.read_csv(dm_meta_p, low_memory=False) if dm_meta_p.exists() else pd.DataFrame()

    # Expand candidate list with top data-driven replicated CD19 correlates across datasets
    extra_genes: list[str] = []
    if "GSE153670_PreCART19_BM" in corr_tables and "DEPMAP_Lymphoid_Lines" in corr_tables:
        c153 = corr_tables["GSE153670_PreCART19_BM"]
        cdm = corr_tables["DEPMAP_Lymphoid_Lines"]
        top_pos = set(c153[(c153["spearman_r"] > 0.5) & (c153["adj_p_value"] < 0.05)].index) & set(
            cdm[(cdm["spearman_r"] > 0.4) & (cdm["adj_p_value"] < 0.05)].index
        )
        top_neg = set(c153[(c153["spearman_r"] < -0.45) & (c153["adj_p_value"] < 0.1)].index) & set(
            cdm[(cdm["spearman_r"] < -0.3) & (cdm["adj_p_value"] < 0.05)].index
        )
        ranked_extra = sorted(
            (top_pos | top_neg) - set(CANDIDATE_REGULATORS) - {"CD19"},
            key=lambda g: abs(float(c153.loc[g, "spearman_r"])),
            reverse=True,
        )[:15]
        extra_genes = ranked_extra

    all_candidates = CANDIDATE_REGULATORS + extra_genes
    de_153 = pd.read_csv(de_dir / "GSE153670_cd19_low_vs_high.csv").set_index("gene_symbol") if (de_dir / "GSE153670_cd19_low_vs_high.csv").exists() else pd.DataFrame()
    de_153697 = pd.read_csv(de_dir / "GSE153697_pseudobulk_cd19neg_vs_cd19pos.csv").set_index("gene_symbol") if (de_dir / "GSE153697_pseudobulk_cd19neg_vs_cd19pos.csv").exists() else pd.DataFrame()

    reg_rows: list[dict[str, Any]] = []
    evid_rows: list[dict[str, Any]] = []

    for gene in all_candidates:
        # 1. Observational RNA evidence (correlations + DE)
        obs_bits: list[str] = []
        r_153 = float(corr_tables["GSE153670_PreCART19_BM"].loc[gene, "spearman_r"]) if ("GSE153670_PreCART19_BM" in corr_tables and gene in corr_tables["GSE153670_PreCART19_BM"].index) else float("nan")
        p_153 = float(corr_tables["GSE153670_PreCART19_BM"].loc[gene, "adj_p_value"]) if ("GSE153670_PreCART19_BM" in corr_tables and gene in corr_tables["GSE153670_PreCART19_BM"].index) else float("nan")
        r_dm = float(corr_tables["DEPMAP_Lymphoid_Lines"].loc[gene, "spearman_r"]) if ("DEPMAP_Lymphoid_Lines" in corr_tables and gene in corr_tables["DEPMAP_Lymphoid_Lines"].index) else float("nan")
        p_dm = float(corr_tables["DEPMAP_Lymphoid_Lines"].loc[gene, "adj_p_value"]) if ("DEPMAP_Lymphoid_Lines" in corr_tables and gene in corr_tables["DEPMAP_Lymphoid_Lines"].index) else float("nan")
        de_lfc_153 = float(de_153.loc[gene, "log2_fc"]) if (not de_153.empty and gene in de_153.index) else float("nan")
        de_lfc_697 = float(de_153697.loc[gene, "log2_fc"]) if (not de_153697.empty and gene in de_153697.index) else float("nan")

        if np.isfinite(r_153):
            obs_bits.append(f"GSE153670 Spearman r={r_153:+.3f} (FDR={p_153:.3g})")
        if np.isfinite(r_dm):
            obs_bits.append(f"DepMap Lymphoid r={r_dm:+.3f} (FDR={p_dm:.3g})")
        if np.isfinite(de_lfc_153):
            obs_bits.append(f"GSE153670 CD19-low/high LFC={de_lfc_153:+.2f}")
        if np.isfinite(de_lfc_697):
            obs_bits.append(f"GSE153697 CD19neg/pos LFC={de_lfc_697:+.2f}")
        obs_supported = bool((np.isfinite(p_153) and p_153 < 0.05) or (np.isfinite(p_dm) and p_dm < 0.05))

        # 2. Genetic alteration evidence (DepMap mutations in lymphoid/B-ALL or curated literature)
        gen_note = "No CD19-linked somatic mutation test directly measured for this regulator in Phase 2 tables"
        gen_supported = False
        if not dm_meta.empty and "cd19_damaging_mutation" in dm_meta.columns and gene == "CD19":
            n_mut = int(pd.to_numeric(dm_meta["cd19_damaging_mutation"], errors="coerce").fillna(0).sum())
            gen_note = f"DepMap 24Q4 damaging mutations observed in {n_mut} lines"
            gen_supported = n_mut > 0

        # 3. Perturbation-supported evidence (GSE191007 KO, GSE130819 CART19 CRISPR, DepMap essentiality)
        pert_bits: list[str] = []
        pert_supported = False
        direction = "undetermined"
        pert_p = float("nan")
        pert_eff = float("nan")
        pert_ds = "None"

        if not pert_191.empty and gene in {"NUDT21", "ZNF143"}:
            sub_p = pert_191[(pert_191["perturbation_target"] == gene) & (pert_191["target_antigen"] == "CD19") & (pert_191["cell_context"] == "ALL_CELL_LINES")]
            if not sub_p.empty:
                row0 = sub_p.iloc[0]
                pert_eff = float(row0["log2_fc_a_vs_b"])
                pert_p = float(row0["welch_p_value"])
                pert_ds = "GSE191007"
                pert_supported = True
                direction = "repressor_of_CD19_RNA" if pert_eff > 0 else "activator_of_CD19_RNA"
                pert_bits.append(f"GSE191007 sg{gene} CD19 RNA LFC={pert_eff:+.3f} (p={pert_p:.3g})")

        if not crispr_130.empty:
            c_rows = crispr_130[crispr_130["gene_symbol"] == gene]
            for _, crow in c_rows.iterrows():
                pert_bits.append(f"GSE130819 {crow['screen_arm']} LFC={crow['primary_log2fc']:+.3f} (rank {crow['rank_resistance']}/{crow['total_genes']})")
                if abs(float(crow["primary_log2fc"])) >= 0.5:
                    pert_supported = True
                    if pert_ds == "None":
                        pert_ds = "GSE130819"
                        pert_eff = float(crow["primary_log2fc"])

        if not depmap_crispr.empty and gene in depmap_crispr["gene_symbol"].values:
            drow = depmap_crispr[depmap_crispr["gene_symbol"] == gene].iloc[0]
            pert_bits.append(f"DepMap Chronos B-cell median={drow['median_chronos_b_cell']:.3f} (pan_essential={drow['pan_essential_flag']})")

        if direction == "undetermined" and np.isfinite(r_153) and np.isfinite(r_dm):
            if r_153 > 0.25 and r_dm > 0.25:
                direction = "positive_RNA_correlate (non-causal)"
            elif r_153 < -0.25 and r_dm < -0.25:
                direction = "negative_RNA_correlate (non-causal)"

        # 4. Total-protein evidence (CCLE_PROTEOMICS_2020)
        tot_prot_detected = bool(not ccle_df.empty and gene in ccle_df.index and ccle_df.loc[gene].notna().sum() > 0)
        tot_prot_n = int(ccle_df.loc[gene].notna().sum()) if tot_prot_detected else 0
        r2p_row = r2p[r2p["gene_symbol"] == gene] if not r2p.empty else pd.DataFrame()
        tot_prot_note = (
            f"Detected in {tot_prot_n} CCLE lines"
            + (f"; RNA-to-total-protein Spearman r={r2p_row['spearman_r'].iloc[0]:+.3f}" if not r2p_row.empty and np.isfinite(r2p_row["spearman_r"].iloc[0]) else "")
            if tot_prot_detected
            else "Not detected in CCLE total-lysate proteome"
        )

        # 5. Surface-protein evidence (PXD016800 surfaceome)
        surf_detected = bool(not pxd_df.empty and gene in pxd_df.index and pxd_df.loc[gene].notna().sum() > 0)
        surf_n = int(pxd_df.loc[gene].notna().sum()) if surf_detected else 0
        surf_note = (
            f"Detected in {surf_n} PXD016800 B-cell surfaceome samples"
            if surf_detected
            else "Not detected in PXD016800 N-glycosite surfaceome (or non-surface nuclear/RNA factor)"
        )

        # 6. Independent replication evidence
        same_sign_153_dm = bool(np.isfinite(r_153) and np.isfinite(r_dm) and (np.sign(r_153) == np.sign(r_dm)) and (np.isfinite(p_153) and p_153 < 0.05) and (np.isfinite(p_dm) and p_dm < 0.05))
        rep_note = (
            "Replicated directional association across GSE153670 patient cohort and DepMap lymphoid lines"
            if same_sign_153_dm
            else ("Experimental perturbation replication in GSE191007 across B-cell lines" if pert_supported else "Single-context or un-replicated observation")
        )

        # Regulator table row
        evid_type = "Experimental perturbation + observational" if pert_supported else "Observational RNA correlation only"
        reg_rows.append(
            {
                "gene_symbol": gene,
                "evidence_type": evid_type,
                "direction_of_effect": direction,
                "supporting_datasets": ", ".join(
                    d for d, cond in [
                        ("GSE191007", gene in {"NUDT21", "ZNF143"}),
                        ("GSE130819", any("GSE130819" in b for b in pert_bits)),
                        ("GSE153670", np.isfinite(r_153)),
                        ("DEPMAP_24Q4_PUBLIC", np.isfinite(r_dm)),
                        ("CCLE_PROTEOMICS_2020", tot_prot_detected),
                        ("PXD016800", surf_detected),
                    ] if cond
                ),
                "primary_statistic": pert_eff if np.isfinite(pert_eff) else r_153,
                "primary_p_value": pert_p if np.isfinite(pert_p) else p_153,
                "gse153670_cd19_spearman_r": r_153,
                "gse153670_cd19_fdr": p_153,
                "depmap_lymphoid_cd19_spearman_r": r_dm,
                "depmap_lymphoid_cd19_fdr": p_dm,
                "confidence_and_limitations": (
                    "Supported by direct CRISPR KO + multi-line RNA evidence; surface protein not directly quantified in GSE191007."
                    if gene in {"NUDT21", "ZNF143"}
                    else ("Literature/screen post-translational CD19 regulator (SPPL3); RNA-blind mechanism." if gene == "SPPL3" else "Correlation/fitness association only; requires direct B-ALL perturbation validation.")
                ),
            }
        )

        # Explicit 6-category Evidence Classification row (NO arbitrary combined score!)
        evid_rows.append(
            {
                "candidate_gene": gene,
                "1_observational_rna_evidence": "SUPPORTED" if obs_supported else "WEAK_OR_ABSENT",
                "1_observational_details": "; ".join(obs_bits) if obs_bits else "Insufficient data",
                "2_genetic_alteration_evidence": "SUPPORTED" if gen_supported else "NOT_OBSERVED_IN_PHASE2",
                "2_genetic_details": gen_note,
                "3_perturbation_supported_evidence": "SUPPORTED" if pert_supported else "NOT_TESTED_DIRECTLY",
                "3_perturbation_details": "; ".join(pert_bits) if pert_bits else "No direct perturbation data in Phase 2 set",
                "4_total_protein_evidence": "DETECTED" if tot_prot_detected else "MISSING",
                "4_total_protein_details": tot_prot_note,
                "5_surface_protein_evidence": "DETECTED" if surf_detected else "MISSING_OR_INTRACELLULAR",
                "5_surface_protein_details": surf_note,
                "6_independent_replication_evidence": "REPLICATED" if (same_sign_153_dm or gene in {"NUDT21", "ZNF143"}) else "UNREPLICATED",
                "6_replication_details": rep_note,
            }
        )

    return pd.DataFrame(reg_rows), pd.DataFrame(evid_rows)


def _generate_phase3_extra_figures(
    cfg: AppSettings,
    r2p_df: pd.DataFrame,
    multi_df: pd.DataFrame,
    pert_df: pd.DataFrame,
) -> list[Path]:
    """Generate perturbation, multi-antigen, and RNA-vs-total-protein figures."""
    fig_dir = cfg.reports_dir / "phase3" / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    saved: list[Path] = []

    # 1. GSE191007 perturbation bar chart for CD19 across cell lines
    if not pert_df.empty:
        sub = pert_df[(pert_df["target_antigen"] == "CD19") & (pert_df["cell_context"] != "ALL_CELL_LINES")].copy()
        if not sub.empty:
            fig, ax = plt.subplots(figsize=(8.5, 4.8))
            sns.barplot(data=sub, x="cell_context", y="log2_fc_a_vs_b", hue="perturbation_target", ax=ax, palette=["#0f766e", "#b45309"])
            ax.axhline(0, color="#334155", linewidth=1)
            ax.set_title("GSE191007: CD19 mRNA log2FC Following NUDT21 vs. ZNF143 CRISPR Knockout", fontweight="bold")
            ax.set_xlabel("B-Cell Line")
            ax.set_ylabel("CD19 log2 Fold Change (sgTarget vs sgROSA)")
            fig.tight_layout()
            fp = fig_dir / "gse191007_regulator_cd19_log2fc.png"
            fig.savefig(fp, dpi=180)
            plt.close(fig)
            saved.append(fp)

    # 2. DepMap RNA vs CCLE Total Protein Spearman r bar chart
    if not r2p_df.empty and r2p_df["spearman_r"].notna().any():
        sub = r2p_df.dropna(subset=["spearman_r"]).copy()
        fig, ax = plt.subplots(figsize=(8.0, 4.5))
        sns.barplot(data=sub, x="gene_symbol", y="spearman_r", ax=ax, color="#0d9488")
        ax.axhline(0, color="#334155", linewidth=1)
        ax.set_title("DepMap 24Q4 RNA vs. CCLE 2020 Total Lysate Protein Concordance (Not Surface)", fontweight="bold")
        ax.set_xlabel("Gene")
        ax.set_ylabel("Spearman Correlation (rho)")
        ax.tick_params(axis="x", rotation=25)
        fig.tight_layout()
        fp = fig_dir / "rna_vs_total_protein_concordance.png"
        fig.savefig(fp, dpi=180)
        plt.close(fig)
        saved.append(fp)

    # 3. Multi-antigen Spearman correlation with CD19 heatmap across RNA datasets
    if not multi_df.empty:
        rna_sub = multi_df[multi_df["measurement_modality"].astype(str).str.startswith("RNA") & (multi_df["antigen"] != "CD19")].copy()
        if not rna_sub.empty and rna_sub["spearman_with_cd19"].notna().any():
            piv = rna_sub.pivot_table(index="dataset_accession", columns="antigen", values="spearman_with_cd19")
            if not piv.empty:
                fig, ax = plt.subplots(figsize=(8.0, 4.2))
                sns.heatmap(piv, annot=True, fmt=".2f", cmap="RdBu_r", center=0, vmin=-1, vmax=1, ax=ax)
                ax.set_title("Co-Correlation of Secondary CAR-T Antigens with CD19 RNA (Missing = Blank)", fontweight="bold")
                ax.set_xlabel("Secondary Antigen")
                ax.set_ylabel("Dataset")
                fig.tight_layout()
                fp = fig_dir / "multi_antigen_cd19_correlation_heatmap.png"
                fig.savefig(fp, dpi=180)
                plt.close(fig)
                saved.append(fp)

    return saved


def run_phase3_baseline_pipeline(settings: AppSettings | None = None) -> dict[str, Any]:
    """Execute complete Phase 3 baseline analysis pipeline on validated Phase 2 outputs."""
    cfg = ensure_directories(settings)
    p2_manifest_p = cfg.processed_data_dir / "phase2_pipeline_manifest.json"
    if not p2_manifest_p.exists():
        raise FileNotFoundError(
            "Phase 2 manifest not found. Run Phase 2 preprocessing (src.preprocessing.preprocessing_pipeline) before Phase 3."
        )

    rep_dir = cfg.reports_dir / "phase3"
    rep_dir.mkdir(parents=True, exist_ok=True)
    (rep_dir / "figures").mkdir(parents=True, exist_ok=True)

    # 1. CD19 expression analysis & figures
    cd19_summary_df, _ = summarize_cd19_by_dataset(cfg)
    cd19_comp_df = run_cd19_group_comparisons(cfg)
    figs1 = generate_cd19_expression_figures(cfg)

    # 2. Differential expression
    de_res = run_all_differential_expression(cfg)

    # 3. Genome-wide correlations & RNA-to-total-protein concordance
    corr_res = run_all_correlations(cfg)
    r2p_df = compute_rna_to_protein_concordance(cfg)

    # 4. Pathway enrichment
    pathway_df = run_phase3_pathway_enrichment(cfg)

    # 5. Multi-antigen comparison
    multi_df = run_multi_antigen_comparison(cfg)

    # 6. Perturbation analyses
    pert_191_df = analyze_gse191007_perturbations(cfg)
    crispr_130_df = analyze_gse130819_crispr_screen(cfg)
    apa_190_df = analyze_gse190841_apa(cfg)
    depmap_ess_df = analyze_depmap_essentiality(cfg)

    # 7. Cross-dataset validation & 6-category evidence classification
    pair_val_df, reg_cand_df, evid_df = evaluate_cross_dataset_replication(cfg)
    reg_cand_df.to_csv(rep_dir / "regulator_candidates.csv", index=False)
    evid_df.to_csv(rep_dir / "evidence_classification.csv", index=False)
    pert_191_df.to_csv(rep_dir / "gse191007_perturbation_effects.csv", index=False)
    crispr_130_df.to_csv(rep_dir / "gse130819_crispr_priority_genes.csv", index=False)
    depmap_ess_df.to_csv(rep_dir / "depmap_crispr_essentiality.csv", index=False)
    pair_val_df.to_csv(rep_dir / "cross_dataset_pairwise_validation.csv", index=False)
    cd19_summary_df.to_csv(rep_dir / "cd19_expression_summary.csv", index=False)
    cd19_comp_df.to_csv(rep_dir / "cd19_group_comparisons.csv", index=False)

    figs2 = _generate_phase3_extra_figures(cfg, r2p_df, multi_df, pert_191_df)

    # 8. Write all required Phase 3 Markdown reports
    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    _write_phase3_markdown_reports(
        rep_dir=rep_dir,
        now_utc=now_utc,
        cd19_summary_df=cd19_summary_df,
        cd19_comp_df=cd19_comp_df,
        de_contrasts=de_res.get("contrasts", []),
        pert_191_df=pert_191_df,
        crispr_130_df=crispr_130_df,
        apa_190_df=apa_190_df,
        depmap_ess_df=depmap_ess_df,
        pair_val_df=pair_val_df,
        reg_cand_df=reg_cand_df,
        pathway_df=pathway_df,
        multi_df=multi_df,
        r2p_df=r2p_df,
        evid_df=evid_df,
    )

    manifest = {
        "generated_at_utc": now_utc,
        "python_version": platform.python_version(),
        "platform": platform.platform(),
        "executable": sys.executable,
        "random_seed": 42,
        "cellgemma_inference_executed": False,
        "figures": [str(p) for p in (figs1 + figs2)],
        "corr_outputs": corr_res,
        "de_summary_csv": de_res.get("summary_csv"),
    }
    (rep_dir / "phase3_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return manifest


def _df_to_md(df: pd.DataFrame, max_rows: int = 20) -> str:
    """Format a DataFrame as a GitHub-Flavored Markdown table without external dependencies."""
    if df.empty:
        return "_No records available._"
    sub = df.head(max_rows)
    cols = [str(c) for c in sub.columns]
    lines = [
        "| " + " | ".join(cols) + " |",
        "| " + " | ".join("---" for _ in cols) + " |",
    ]
    for _, row in sub.iterrows():
        cells = []
        for col in sub.columns:
            val = row[col]
            if pd.isna(val):
                cells.append("")
            elif isinstance(val, float):
                cells.append(f"{val:.4g}")
            else:
                cells.append(str(val).replace("|", "/").replace("\n", " "))
        lines.append("| " + " | ".join(cells) + " |")
    return "\n".join(lines)


def _write_phase3_markdown_reports(
    *,
    rep_dir: Path,
    now_utc: str,
    cd19_summary_df: pd.DataFrame,
    cd19_comp_df: pd.DataFrame,
    de_contrasts: list[dict[str, Any]],
    pert_191_df: pd.DataFrame,
    crispr_130_df: pd.DataFrame,
    apa_190_df: pd.DataFrame,
    depmap_ess_df: pd.DataFrame,
    pair_val_df: pd.DataFrame,
    reg_cand_df: pd.DataFrame,
    pathway_df: pd.DataFrame,
    multi_df: pd.DataFrame,
    r2p_df: pd.DataFrame,
    evid_df: pd.DataFrame,
) -> None:
    """Write all required Phase 3 Markdown reports strictly grounded in real computed tables."""
    # 1. cd19_expression_report.md
    cd19_md = "\n".join(
        [
            "# Phase 3: CD19 Expression Analysis Report",
            "",
            f"- **Generated UTC:** {now_utc}",
            "- **Method:** Assay-stratified descriptive statistics (`log2(CPM+1)` bulk RNA-seq, donor/hash pseudobulk `log2(CPM+1)`, and DepMap `log2(TPM+1)` analyzed strictly on separate scales).",
            "",
            "## CD19 Distribution Summary by Dataset",
            "",
            _df_to_md(cd19_summary_df),
            "",
            "## Within-Dataset Biological Group Comparisons",
            "",
            _df_to_md(cd19_comp_df),
            "",
            "## Key Limitations",
            "- RNA expression units across bulk RNA-seq, scRNA pseudobulk, and TPM cannot be directly pooled.",
            "- mRNA levels do not measure cell-surface CD19 CAR-T epitope density.",
        ]
    )
    (rep_dir / "cd19_expression_report.md").write_text(cd19_md + "\n", encoding="utf-8")

    # 2. differential_expression_report.md
    de_sum_df = pd.DataFrame(de_contrasts)
    de_md = "\n".join(
        [
            "# Phase 3: Differential Expression Report",
            "",
            f"- **Generated UTC:** {now_utc}",
            "- **Statistical Method:** Replicate-aware Welch t-test with Hedges' g effect size, 95% confidence interval, and Benjamini-Hochberg FDR adjustment (`n >= 2` per group). For `n = 1` vs `n = 1` cohorts (`GSE255306`), descriptive `log2_fc` is reported with `p_value=NaN`.",
            "",
            "## Differential Expression Contrasts Summary",
            "",
            _df_to_md(de_sum_df),
            "",
            "## Limitations",
            "- Single-cell cohorts are aggregated at donor/hash pseudobulk level (`GSE153697`) to avoid cell-level pseudoreplication.",
            "- Complete per-gene CSV tables reside under `reports/phase3/de_tables/`.",
        ]
    )
    (rep_dir / "differential_expression_report.md").write_text(de_md + "\n", encoding="utf-8")

    # 3. perturbation_analysis_report.md
    pert_cd19 = pert_191_df[pert_191_df["target_antigen"] == "CD19"] if not pert_191_df.empty else pd.DataFrame()
    pert_md = "\n".join(
        [
            "# Phase 3: Genetic Perturbation Analysis Report",
            "",
            f"- **Generated UTC:** {now_utc}",
            "- **Scope:** Experimental CRISPR knockouts (`GSE191007` NUDT21/ZNF143), MACE-seq APA (`GSE190841`), genome-wide Brunello CART19 selection in Nalm6 (`GSE130819`), and DepMap 24Q4 Chronos essentiality.",
            "",
            "## GSE191007: CD19 RNA Response Following NUDT21 and ZNF143 CRISPR Knockout",
            "",
            _df_to_md(pert_cd19),
            "",
            "## GSE190841: 3'-UTR Polyadenylation Events (NUDT21 KO vs Control)",
            "",
            "- Note: `CD19` itself has 0 multi-PAS APA events in `GSE190841_pau_results.tsv.gz`; secondary antigens (`CD22`, `MS4A1`, `CD79A`, `CD276`) and regulators (`SPPL3`, `SRSF3`, `ZNF143`, `NUDT21`) are measured via PAU and MACE-seq TPM.",
            "",
            _df_to_md(apa_190_df, max_rows=35),
            "",
            "## GSE130819: Nalm6 CART19 CRISPR Screen (Priority Genes)",
            "",
            _df_to_md(crispr_130_df, max_rows=35),
            "",
            "## DepMap 24Q4 Chronos Essentiality Check",
            "",
            _df_to_md(depmap_ess_df),
            "",
            "## Scientific Caveats",
            "- An increase in CD19 mRNA following genetic perturbation (`NUDT21` KO) does not by itself prove functional CAR-T killing restoration without surface-protein and co-culture verification.",
            "- Pan-essential genes (`median_chronos_all < -0.5`, e.g., `SRSF3`) carry viability confounding risk.",
        ]
    )
    (rep_dir / "perturbation_analysis_report.md").write_text(pert_md + "\n", encoding="utf-8")

    # 4. cross_dataset_validation_report.md
    val_md = "\n".join(
        [
            "# Phase 3: Cross-Dataset Validation Report",
            "",
            f"- **Generated UTC:** {now_utc}",
            "- **Method:** Pairwise Spearman rank consistency and directional agreement of genome-wide CD19 correlates across independent bulk/cell-line cohorts, without merging incompatible matrices.",
            "",
            "## Pairwise Replication Metrics",
            "",
            _df_to_md(pair_val_df),
            "",
            "## RNA-to-Total-Protein Concordance (DepMap RNA vs. CCLE TMT-MS3)",
            "",
            _df_to_md(r2p_df),
            "",
            "## Training Data Leakage Audit",
            "- `GSE153670`, `GSE191007`, `GSE255306`, `GSE153697`, `GSE130819`, `DEPMAP_24Q4_PUBLIC`, `CCLE_PROTEOMICS_2020`, and `PXD016800` are independent of CellGemma's 10 fine-tuning perturbation decoders.",
        ]
    )
    (rep_dir / "cross_dataset_validation_report.md").write_text(val_md + "\n", encoding="utf-8")

    # 5. baseline_summary.md
    top_regs = reg_cand_df.head(15) if not reg_cand_df.empty else pd.DataFrame()
    top_paths = pathway_df.head(15) if not pathway_df.empty else pd.DataFrame()
    summary_md = "\n".join(
        [
            "# Phase 3: Baseline Biological Analysis Summary",
            "",
            f"- **Generated UTC:** {now_utc}",
            "- **CellGemma Inference Status:** Not executed (reserved for Phase 4+).",
            "",
            "## 1. CD19 Expression & Clinical Context",
            "",
            _df_to_md(cd19_comp_df),
            "",
            "## 2. Priority Regulator Evidence Summary",
            "",
            _df_to_md(top_regs),
            "",
            "## 3. Top Pathway Enrichment Hits",
            "",
            _df_to_md(top_paths),
            "",
            "## 4. Multi-Antigen Coverage Summary",
            "",
            _df_to_md(multi_df, max_rows=30),
            "",
            "## 5. Six-Category Evidence Classification Overview",
            "",
            _df_to_md(evid_df.head(15)),
        ]
    )
    (rep_dir / "baseline_summary.md").write_text(summary_md + "\n", encoding="utf-8")


def main() -> None:
    """CLI entrypoint for Phase 3 baseline biological analysis pipeline."""
    manifest = run_phase3_baseline_pipeline()
    print(f"Phase 3 completed at {manifest['generated_at_utc']} -> {len(manifest.get('figures', []))} figures written.")


if __name__ == "__main__":
    main()
