"""Pillar 4: Biological Safety, HPA Normal-Tissue Selectivity, and Essentiality Risk."""

from __future__ import annotations

from datetime import datetime, timezone
from typing import Any

import numpy as np
import pandas as pd

from config.settings import AppSettings, get_settings

CRITICAL_ORGANS = {"brain", "cerebral cortex", "heart muscle", "liver", "kidney", "lung", "bone marrow", "pancreas"}


def run_pillar4_safety_selectivity(
    *,
    settings: AppSettings | None = None,
    candidate_genes: list[str] | None = None,
) -> dict[str, Any]:
    """Assess normal-tissue expression (HPA), Chronos essentiality, and broad transcriptional footprint."""
    cfg = settings or get_settings()
    p3_dir = cfg.reports_dir / "phase3"
    p4_dir = cfg.reports_dir / "phase4"
    p4_dir.mkdir(parents=True, exist_ok=True)

    hpa_dir = cfg.processed_data_dir / "protein" / "HPA_ANTIGEN_PANEL"
    tis_df = pd.read_csv(hpa_dir / "hpa_tissue_rna_consensus_targets.csv") if (hpa_dir / "hpa_tissue_rna_consensus_targets.csv").exists() else pd.DataFrame()
    imm_df = pd.read_csv(hpa_dir / "hpa_immune_cell_rna_targets.csv") if (hpa_dir / "hpa_immune_cell_rna_targets.csv").exists() else pd.DataFrame()
    ihc_df = pd.read_csv(hpa_dir / "hpa_normal_ihc_protein_targets.csv") if (hpa_dir / "hpa_normal_ihc_protein_targets.csv").exists() else pd.DataFrame()
    ess_df = pd.read_csv(p3_dir / "depmap_crispr_essentiality.csv") if (p3_dir / "depmap_crispr_essentiality.csv").exists() else pd.DataFrame()
    de_sum = pd.read_csv(p3_dir / "de_tables" / "de_contrasts_summary.csv") if (p3_dir / "de_tables" / "de_contrasts_summary.csv").exists() else pd.DataFrame()

    default_genes = [
        "CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276",
        "ZNF143", "NUDT21", "PAX5", "SRSF3", "SPPL3", "EBF1", "CUL1", "CD81",
    ]
    genes = candidate_genes or default_genes

    rows: list[dict[str, Any]] = []
    for gene in genes:
        # 1. HPA Consensus Normal Tissue RNA
        max_non_lymph_ntpm = float("nan")
        n_tissues_gt_10 = None
        top_non_lymph_tissue = "Not in HPA target export"
        if not tis_df.empty and "Gene name" in tis_df.columns:
            gt = tis_df[tis_df["Gene name"].astype(str).str.upper() == gene].copy()
            if not gt.empty:
                gt["nTPM"] = pd.to_numeric(gt["nTPM"], errors="coerce")
                non_lymph = gt[~gt["Tissue"].astype(str).str.lower().isin({"lymph node", "tonsil", "spleen", "appendix", "bone marrow"})]
                if not non_lymph.empty and non_lymph["nTPM"].notna().any():
                    idx_max = non_lymph["nTPM"].idxmax()
                    max_non_lymph_ntpm = float(non_lymph.loc[idx_max, "nTPM"])
                    top_non_lymph_tissue = f"{non_lymph.loc[idx_max, 'Tissue']} ({max_non_lymph_ntpm:.1f} nTPM)"
                    n_tissues_gt_10 = int((non_lymph["nTPM"] >= 10.0).sum())

        # 2. HPA Immune Cell Specificity (B-cell vs T-cell / Myeloid)
        b_cell_max_ntpm = float("nan")
        t_cell_max_ntpm = float("nan")
        if not imm_df.empty and "Gene name" in imm_df.columns:
            gi = imm_df[imm_df["Gene name"].astype(str).str.upper() == gene].copy()
            if not gi.empty:
                gi["nTPM"] = pd.to_numeric(gi["nTPM"], errors="coerce")
                b_rows = gi[gi["Immune cell"].astype(str).str.contains("B-cell", case=False, na=False)]
                t_rows = gi[gi["Immune cell"].astype(str).str.contains("T-cell|NK-cell", case=False, na=False)]
                if b_rows["nTPM"].notna().any():
                    b_cell_max_ntpm = float(b_rows["nTPM"].max())
                if t_rows["nTPM"].notna().any():
                    t_cell_max_ntpm = float(t_rows["nTPM"].max())

        # 3. HPA Normal IHC Protein High/Medium detection count in non-lymphoid tissues
        ihc_non_lymph_high_med = None
        if not ihc_df.empty and "Gene name" in ihc_df.columns:
            g_ihc = ihc_df[ihc_df["Gene name"].astype(str).str.upper() == gene]
            if not g_ihc.empty:
                non_l = g_ihc[~g_ihc["Tissue"].astype(str).str.lower().isin({"lymph node", "tonsil", "spleen", "appendix", "bone marrow"})]
                ihc_non_lymph_high_med = int(non_l["Level"].astype(str).isin({"High", "Medium"}).sum())

        # 4. DepMap Chronos Essentiality
        chronos_all = float("nan")
        chronos_b = float("nan")
        pan_ess = False
        if not ess_df.empty and (ess_df["gene_symbol"] == gene).any():
            er = ess_df[ess_df["gene_symbol"] == gene].iloc[0]
            chronos_all = float(er["median_chronos_all"])
            chronos_b = float(er["median_chronos_b_cell"])
            pan_ess = bool(er["pan_essential_flag"])

        # 5. Broad transcriptional footprint from GSE191007 KO if tested
        broad_deg_count = None
        if not de_sum.empty:
            m_de = de_sum[de_sum["contrast_id"] == f"GSE191007_BCPALL_sg{gene}_vs_sgROSA"]
            if not m_de.empty:
                broad_deg_count = int(m_de["fdr_lt_0_05"].iloc[0])

        # Transparent Selectivity & Risk Score (higher = safer/more selective, NOT clinical safety!)
        # Missing HPA data receives neutral lower confidence rather than artificially inflating safety!
        safety_score = 0.70 if np.isfinite(max_non_lymph_ntpm) else 0.45
        risk_flags: list[str] = []

        if pan_ess:
            if np.isfinite(chronos_all) and chronos_all < -1.5:
                safety_score -= 0.45
                risk_flags.append(f"SEVERE_PAN_ESSENTIAL (Chronos={chronos_all:.2f})")
            else:
                safety_score -= 0.25
                risk_flags.append(f"PAN_ESSENTIAL (Chronos={chronos_all:.2f})")

        if n_tissues_gt_10 is not None and n_tissues_gt_10 >= 25:
            safety_score -= 0.20
            risk_flags.append(f"UBIQUITOUS_NORMAL_EXPRESSION ({n_tissues_gt_10} non-lymphoid tissues >=10 nTPM)")
        elif n_tissues_gt_10 is not None and n_tissues_gt_10 <= 3:
            safety_score += 0.20

        if np.isfinite(b_cell_max_ntpm) and np.isfinite(t_cell_max_ntpm) and b_cell_max_ntpm > 5.0 * max(t_cell_max_ntpm, 1.0):
            safety_score += 0.10
        elif np.isfinite(t_cell_max_ntpm) and t_cell_max_ntpm > 20.0:
            safety_score -= 0.05
            risk_flags.append(f"EXPRESSED_IN_T_NK_CELLS (max={t_cell_max_ntpm:.1f} nTPM; CAR-T fratricide/fitness caution)")

        if broad_deg_count is not None and broad_deg_count > 2000:
            safety_score -= 0.15
            risk_flags.append(f"BROAD_TRANSCRIPTIONAL_DISRUPTION ({broad_deg_count} FDR<0.05 genes upon KO)")

        if not risk_flags and not np.isfinite(max_non_lymph_ntpm):
            risk_flags.append("HPA_HEALTHY_DATA_NOT_EXPORTED (requires HPA lookup)")

        rows.append(
            {
                "gene_symbol": gene,
                "pillar4_selectivity_score_0_to_1": round(float(np.clip(safety_score, 0.0, 1.0)), 4),
                "pan_essential_flag": pan_ess,
                "chronos_median_all": chronos_all,
                "chronos_median_b_cell": chronos_b,
                "hpa_max_non_lymphoid_ntpm": max_non_lymph_ntpm,
                "hpa_non_lymphoid_tissues_ge_10ntpm": n_tissues_gt_10,
                "hpa_top_non_lymphoid_tissue": top_non_lymph_tissue,
                "hpa_b_cell_max_ntpm": b_cell_max_ntpm,
                "hpa_t_nk_cell_max_ntpm": t_cell_max_ntpm,
                "hpa_non_lymphoid_ihc_high_med_count": ihc_non_lymph_high_med,
                "broad_ko_fdr_deg_count": broad_deg_count,
                "risk_flags": "; ".join(risk_flags) if risk_flags else "Lineage-restricted profile (preclinical RNA/IHC only; NOT clinical safety proof)",
            }
        )

    out_df = pd.DataFrame(rows).sort_values("pillar4_selectivity_score_0_to_1", ascending=False).reset_index(drop=True)
    csv_path = p4_dir / "pillar4_safety_selectivity.csv"
    out_df.to_csv(csv_path, index=False)

    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    md_lines = [
        "# Pillar 4: Biological Safety and Healthy-Tissue Selectivity Report",
        "",
        f"- **Generated UTC:** {now_utc}",
        "- **Disclaimer:** Higher selectivity scores reflect restricted HPA normal-tissue RNA/IHC expression and lack of DepMap pan-essentiality; this is NOT clinical toxicology or human safety validation.",
        "",
        "| Gene | Selectivity Score (0-1) | Chronos All | HPA Non-Lymph Tissues >=10 nTPM | Top Non-Lymph Tissue | IHC Non-Lymph High/Med | Risk Flags |",
        "| --- | ---: | ---: | ---: | --- | ---: | --- |",
    ]
    for _, r in out_df.iterrows():
        ch_s = f"{r['chronos_median_all']:.3f}" if np.isfinite(r["chronos_median_all"]) else "NA"
        t_cnt = r["hpa_non_lymphoid_tissues_ge_10ntpm"] if pd.notna(r["hpa_non_lymphoid_tissues_ge_10ntpm"]) else "NA"
        ihc_c = r["hpa_non_lymphoid_ihc_high_med_count"] if pd.notna(r["hpa_non_lymphoid_ihc_high_med_count"]) else "NA"
        md_lines.append(
            f"| `{r['gene_symbol']}` | {r['pillar4_selectivity_score_0_to_1']:.3f} | {ch_s} | {t_cnt} | {r['hpa_top_non_lymphoid_tissue']} | {ihc_c} | {r['risk_flags']} |"
        )
    md_path = p4_dir / "pillar4_safety_report.md"
    md_path.write_text("\n".join(md_lines) + "\n", encoding="utf-8")

    return {"scores_df": out_df, "csv_path": str(csv_path), "report_md": str(md_path)}
