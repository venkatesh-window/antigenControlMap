"""Pillar 6: Independent Validation, Reproducibility, and Anti-Leakage Auditing."""

from __future__ import annotations

from datetime import datetime, timezone
from typing import Any

import numpy as np
import pandas as pd

from config.settings import AppSettings, get_settings

CORE_FIVE_REGULATORS = ["ZNF143", "NUDT21", "PAX5", "SRSF3", "SPPL3"]
COHORT_AUDIT_IDS = [
    "GSE153670",
    "GSE153697",
    "GSE255306",
    "GSE309375",
    "GSE191007",
    "GSE130819",
    "GSE190841",
    "DEPMAP_24Q4_PUBLIC",
    "CCLE_PROTEOMICS_2020",
    "PXD016800",
    "HPA_ANTIGEN_PANEL",
]


def _audit_cohort_independence(settings: AppSettings) -> pd.DataFrame:
    """Summarize availability, effective independent N, and CellGemma leakage risk for validation cohorts."""
    avail_p = settings.reports_dir / "phase2" / "dataset_availability.csv"
    avail_df = pd.read_csv(avail_p) if avail_p.exists() else pd.DataFrame()
    sample_p = settings.reports_dir / "phase2" / "sample_metadata_summary.csv"
    sample_df = pd.read_csv(sample_p) if sample_p.exists() else pd.DataFrame()

    rows: list[dict[str, Any]] = []
    for ds_id in COHORT_AUDIT_IDS:
        avail_status = "NOT_IN_PHASE2_PROCESSED"
        n_samples = 0
        independent_unit = "Unverified / missing"
        leakage_note = "Verify provenance"

        if not avail_df.empty:
            mask = (avail_df.get("dataset_key", pd.Series(dtype=str)) == ds_id) | (
                avail_df.get("registry_accession", pd.Series(dtype=str)) == ds_id
            )
            if mask.any():
                ar = avail_df[mask].iloc[0]
                proc = str(ar.get("processing_status", "UNKNOWN"))
                qc = ar.get("qc_passed", "")
                avail_status = f"{proc} (qc_passed={qc})"

        if not sample_df.empty and "dataset_accession" in sample_df.columns and (sample_df["dataset_accession"] == ds_id).any():
            sr = sample_df[sample_df["dataset_accession"] == ds_id].iloc[0]
            if pd.notna(sr.get("processed_samples")):
                n_samples = int(sr["processed_samples"])

        if ds_id == "GSE153670":
            independent_unit = "27 pre-CART19 B-ALL patients (19 CR, 8 NR)"
            leakage_note = "Low leakage risk (bulk RNA-seq; not among CellGemma single-cell decoders)"
        elif ds_id == "GSE153697":
            independent_unit = "1 unique patient across T1/T2 (4 FACS/hash pseudobulk groups - do NOT treat cells or T1/T2 as independent patients)"
            leakage_note = "Underpowered (N=1 donor; exploratory relapse validation only)"
        elif ds_id == "GSE255306":
            independent_unit = "2 REH conditions (n=1 resistant vs n=1 parental - descriptive only)"
            leakage_note = "Underpowered (n=1 vs 1; no variance estimate possible)"
        elif ds_id == "GSE309375":
            independent_unit = "7 B-ALL scRNA pseudobulk donor/condition profiles"
            leakage_note = "Independent patient scRNA cohort; donor-level pseudobulk prevents cell-inflation"
        elif ds_id == "GSE191007":
            independent_unit = "41 bulk RNA-seq replicates across 5 B-cell lines (697, NALM6, Reh, HG3, TMD8)"
            leakage_note = "Line-stratified BCP-ALL vs lymphoma replicates; distinct from DepMap baseline"
        elif ds_id == "GSE130819":
            n_samples = n_samples or 19112
            independent_unit = "19,112 genes across short-term d1 & long-term d36 Nalm6 CART19 CRISPR screens"
            leakage_note = "CRISPR fitness/surface selection screen; independent of transcriptional cohorts"
        elif ds_id == "GSE190841":
            independent_unit = "APA DaPars2 ratio perturbation matrix (linked to GSE190844, sgNUDT21)"
            leakage_note = "Mechanistic APA validation supporting Pillar 1/2 (not general CD19 DE expression matrix)"
        elif ds_id == "DEPMAP_24Q4_PUBLIC":
            n_samples = n_samples or 1673
            independent_unit = "186 lymphoid / 136 B-cell cancer cell lines (1,673 total DepMap bulk RNA + Chronos)"
            leakage_note = "Cell line overlap risk with CCLE_PROTEOMICS_2020 (must NOT treat same cell lines as independent without flagging)"
        elif ds_id == "CCLE_PROTEOMICS_2020":
            n_samples = n_samples or 375
            independent_unit = "375 CCLE cell lines (total whole-cell TMT-MS3 protein; partial overlap with DepMap cell lines)"
            leakage_note = "Overlaps DepMap cell line panel (same cell lines, orthogonal proteomics assay)"
        elif ds_id == "PXD016800":
            n_samples = n_samples or 27
            independent_unit = "27 B-cell leukemia/lymphoma cell-surface N-glycoproteome MS samples"
            leakage_note = "Independent surfaceome proteomic cohort (NALM6/REH/etc. B-cell models)"
        elif ds_id == "HPA_ANTIGEN_PANEL":
            n_samples = 50
            independent_unit = "50 normal tissues (consensus RNA, 561 rows) + immune cells (209 rows) + IHC (1,009 rows)"
            leakage_note = "Independent normal human reference (selectivity benchmark)"

        rows.append(
            {
                "dataset_accession": ds_id,
                "availability_status": avail_status,
                "reported_sample_count": n_samples,
                "independent_biological_unit": independent_unit,
                "leakage_and_power_note": leakage_note,
            }
        )
    return pd.DataFrame(rows)


def run_pillar6_validation(
    *,
    settings: AppSettings | None = None,
    candidate_genes: list[str] | None = None,
    cellgemma_comparison_df: pd.DataFrame | None = None,
) -> dict[str, Any]:
    """Audit cross-dataset replication, directional agreement, RNA/protein concordance, and CellGemma compatibility."""
    cfg = settings or get_settings()
    p3_dir = cfg.reports_dir / "phase3"
    p4_dir = cfg.reports_dir / "phase4"
    p4_dir.mkdir(parents=True, exist_ok=True)

    evid_df = pd.read_csv(p3_dir / "evidence_classification.csv") if (p3_dir / "evidence_classification.csv").exists() else pd.DataFrame()
    reg_df = pd.read_csv(p3_dir / "regulator_candidates.csv") if (p3_dir / "regulator_candidates.csv").exists() else pd.DataFrame()
    pair_df = pd.read_csv(p3_dir / "cross_dataset_pairwise_validation.csv") if (p3_dir / "cross_dataset_pairwise_validation.csv").exists() else pd.DataFrame()
    r2p_df = pd.read_csv(p3_dir / "correlations" / "depmap_rna_vs_ccle_total_protein_concordance.csv") if (p3_dir / "correlations" / "depmap_rna_vs_ccle_total_protein_concordance.csv").exists() else pd.DataFrame()
    ess_df = pd.read_csv(p3_dir / "depmap_crispr_essentiality.csv") if (p3_dir / "depmap_crispr_essentiality.csv").exists() else pd.DataFrame()

    cohort_audit_df = _audit_cohort_independence(cfg)
    cohort_audit_path = p4_dir / "pillar6_cohort_independence_audit.csv"
    cohort_audit_df.to_csv(cohort_audit_path, index=False)

    genes = candidate_genes or (reg_df["gene_symbol"].tolist() if not reg_df.empty else CORE_FIVE_REGULATORS)
    genes = [g for g in genes if g not in {"CD58"}]

    rows: list[dict[str, Any]] = []
    for gene in genes:
        r_row = reg_df[reg_df["gene_symbol"] == gene].iloc[0] if (not reg_df.empty and (reg_df["gene_symbol"] == gene).any()) else None
        e_row = evid_df[evid_df["candidate_gene"] == gene].iloc[0] if (not evid_df.empty and (evid_df["candidate_gene"] == gene).any()) else None
        rp_row = r2p_df[r2p_df["gene_symbol"] == gene].iloc[0] if (not r2p_df.empty and (r2p_df["gene_symbol"] == gene).any()) else None

        dm_r = float(r_row["depmap_lymphoid_cd19_spearman_r"]) if r_row is not None else float("nan")
        dm_fdr = float(r_row["depmap_lymphoid_cd19_fdr"]) if r_row is not None else float("nan")
        g153_r = float(r_row["gse153670_cd19_spearman_r"]) if r_row is not None else float("nan")
        g153_fdr = float(r_row["gse153670_cd19_fdr"]) if r_row is not None else float("nan")
        direction = str(r_row["direction_of_effect"]) if r_row is not None else "undetermined"

        repl_label = str(e_row["6_independent_replication_evidence"]) if e_row is not None else "UNREPLICATED"
        pert_label = str(e_row["3_perturbation_supported_evidence"]) if e_row is not None else "NOT_TESTED"
        tot_prot_label = str(e_row["4_total_protein_evidence"]) if e_row is not None else "MISSING"
        surf_prot_label = str(e_row["5_surface_protein_evidence"]) if e_row is not None else "MISSING"

        r2p_col = "spearman_r" if (rp_row is not None and "spearman_r" in rp_row.index) else "spearman_r_rna_vs_total_protein"
        r2p_rho = float(rp_row[r2p_col]) if (rp_row is not None and r2p_col in rp_row.index and pd.notna(rp_row[r2p_col])) else float("nan")

        # Directional agreement across GSE153670 (clinical patient BM) and DepMap Lymphoid (cell lines)
        directional_agreement = "Incomplete / Missing"
        same_sign = False
        if np.isfinite(dm_r) and np.isfinite(g153_r):
            if np.sign(dm_r) == np.sign(g153_r) and abs(dm_r) > 0.1 and abs(g153_r) > 0.1:
                directional_agreement = "Concordant sign across GSE153670 (patient) & DepMap (lymphoid lines)"
                same_sign = True
            elif np.sign(dm_r) != np.sign(g153_r):
                directional_agreement = "Discordant sign between GSE153670 & DepMap"
            else:
                directional_agreement = "Near-zero / weak correlation in >=1 cohort"

        # Independent Validation Score (0..1, conservative)
        val_score = 0.0
        if same_sign:
            val_score += 0.25
        if np.isfinite(dm_fdr) and dm_fdr < 0.05:
            val_score += 0.15
        if np.isfinite(g153_fdr) and g153_fdr < 0.10:
            val_score += 0.15
        if repl_label == "REPLICATED":
            val_score += 0.20
        elif pert_label == "SUPPORTED":
            val_score += 0.10
        if np.isfinite(r2p_rho) and r2p_rho > 0.25:
            val_score += 0.15
        elif tot_prot_label == "DETECTED":
            val_score += 0.05

        cg_compat = "Not executed locally (CPU-only; no B-ALL decoder in google/cellgemma-e4b)"
        if cellgemma_comparison_df is not None and not cellgemma_comparison_df.empty:
            m = cellgemma_comparison_df[cellgemma_comparison_df["perturbation_target"].astype(str).str.upper() == gene]
            if not m.empty and (m["execution_status"] == "executed").any():
                val_score += 0.05
                cg_compat = f"Out-of-context CellGemma run executed ({m['baseline_concordance_status'].iloc[0]})"

        uncertainties: list[str] = []
        if np.isfinite(g153_fdr) and g153_fdr >= 0.05:
            uncertainties.append(f"GSE153670 N=27 FDR={g153_fdr:.3f} (>0.05; underpowered patient cohort)")
        if surf_prot_label != "DETECTED":
            uncertainties.append("Not detected in PXD016800 B-cell surfaceome (expected for nuclear factors)")
        if gene == "NUDT21":
            uncertainties.append("HG3/TMD8 KO direction conflicts with 697/NALM6/Reh BCP-ALL KO")
        if not ess_df.empty and (ess_df["gene_symbol"] == gene).any():
            if bool(ess_df[ess_df["gene_symbol"] == gene]["pan_essential_flag"].iloc[0]):
                uncertainties.append("DepMap pan-essential gene (viability confounding risk)")

        rows.append(
            {
                "gene_symbol": gene,
                "pillar6_validation_score_0_to_1": round(float(np.clip(val_score, 0.0, 1.0)), 4),
                "replication_status": repl_label,
                "perturbation_status": pert_label,
                "gse153670_r": g153_r,
                "gse153670_fdr": g153_fdr,
                "depmap_lymphoid_r": dm_r,
                "depmap_lymphoid_fdr": dm_fdr,
                "rna_vs_ccle_protein_rho": r2p_rho,
                "directional_consistency": directional_agreement,
                "cellgemma_decoder_context_status": cg_compat,
                "sample_size_and_uncertainty_notes": "; ".join(uncertainties) if uncertainties else "Concordant across discovery cohorts; prospective perturbation surface validation still needed",
            }
        )

    out_df = pd.DataFrame(rows).sort_values("pillar6_validation_score_0_to_1", ascending=False).reset_index(drop=True)
    csv_path = p4_dir / "pillar6_validation.csv"
    out_df.to_csv(csv_path, index=False)

    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    md_lines = [
        "# Pillar 6: Independent Validation, Reproducibility, and Anti-Leakage Report",
        "",
        f"- **Generated UTC:** {now_utc}",
        "- **Leakage Rule:** Same-donor longitudinal timepoints (`GSE153697` T1/T2) and `n=1` comparisons (`GSE255306`) are never treated as independent statistically powered cohorts; `DepMap` RNA and `CCLE` proteomics cell-line overlap is explicitly disclosed.",
        "",
        "## 1. Validation Cohort Independence & Sample-Size Audit",
        "",
        "| Cohort | Availability | N | Independent Biological Unit | Leakage & Power Assessment |",
        "| --- | --- | ---: | --- | --- |",
    ]
    for _, r in cohort_audit_df.iterrows():
        md_lines.append(
            f"| `{r['dataset_accession']}` | {r['availability_status']} | {r['reported_sample_count']} | "
            f"{r['independent_biological_unit']} | {r['leakage_and_power_note']} |"
        )

    if not pair_df.empty:
        md_lines.extend([
            "",
            "## 2. Transcriptome-Wide Cross-Dataset Pairwise Concordance (from Phase 3)",
            "",
            "| Discovery | Validation | Common Genes | Spearman rho | Directional Agreement | Top-100 FDR Replicated | Leakage Risk |",
            "| --- | --- | ---: | ---: | ---: | ---: | --- |",
        ])
        for _, r in pair_df.iterrows():
            top_rep = f"{float(r['top100_fdr_replicated_rate']):.3f}" if pd.notna(r["top100_fdr_replicated_rate"]) else "NA"
            md_lines.append(
                f"| `{r['discovery_dataset']}` | `{r['validation_dataset']}` | {int(r['common_genes'])} | "
                f"{float(r['rank_consistency_spearman_rho']):.3f} | {float(r['directional_agreement_all_genes']):.3f} | "
                f"{top_rep} | {r['cellgemma_training_overlap_risk']} |"
            )

    md_lines.extend([
        "",
        "## 3. Candidate Validation Summary",
        "",
        "| Gene | Validation Score (0-1) | Replication | GSE153670 r (FDR) | DepMap r (FDR) | RNA-Protein rho | Directional Consistency | Uncertainty / Limitations |",
        "| --- | ---: | --- | --- | --- | ---: | --- | --- |",
    ])
    for _, r in out_df.head(18).iterrows():
        g_s = f"{r['gse153670_r']:+.3f} ({r['gse153670_fdr']:.3f})" if np.isfinite(r["gse153670_r"]) and np.isfinite(r["gse153670_fdr"]) else "NA"
        d_s = f"{r['depmap_lymphoid_r']:+.3f} ({r['depmap_lymphoid_fdr']:.2e})" if np.isfinite(r["depmap_lymphoid_r"]) and np.isfinite(r["depmap_lymphoid_fdr"]) else "NA"
        rp_s = f"{r['rna_vs_ccle_protein_rho']:+.3f}" if np.isfinite(r["rna_vs_ccle_protein_rho"]) else "NA"
        md_lines.append(
            f"| `{r['gene_symbol']}` | {r['pillar6_validation_score_0_to_1']:.3f} | {r['replication_status']} | "
            f"{g_s} | {d_s} | {rp_s} | {r['directional_consistency']} | {r['sample_size_and_uncertainty_notes']} |"
        )

    md_path = p4_dir / "pillar6_validation_report.md"
    md_path.write_text("\n".join(md_lines) + "\n", encoding="utf-8")

    return {
        "scores_df": out_df,
        "cohort_audit_df": cohort_audit_df,
        "csv_path": str(csv_path),
        "cohort_audit_csv": str(cohort_audit_path),
        "report_md": str(md_path),
    }
