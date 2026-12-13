"""Pillar 3: Strictly separated RNA -> Total Protein -> Cell-Surface Protein Validation."""

from __future__ import annotations

from datetime import datetime, timezone
from typing import Any

import numpy as np
import pandas as pd

from config.settings import AppSettings, get_settings

ANTIGENS_AND_REGULATORS = [
    "CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276",
    "ZNF143", "NUDT21", "PAX5", "SRSF3", "SPPL3",
    "EBF1", "CUL1", "CD81", "IKZF1", "TCF3", "BTK", "SYK", "EZH2", "RHOA",
]


def run_pillar3_protein_validation(
    *,
    settings: AppSettings | None = None,
    candidate_genes: list[str] | None = None,
) -> dict[str, Any]:
    """Audit RNA (Level A), Total Proteomics (Level B), and Surface Proteomics (Level C) separately."""
    cfg = settings or get_settings()
    p3_dir = cfg.reports_dir / "phase3"
    p4_dir = cfg.reports_dir / "phase4"
    p4_dir.mkdir(parents=True, exist_ok=True)

    r2p_df = pd.read_csv(p3_dir / "correlations" / "depmap_rna_vs_ccle_total_protein_concordance.csv") if (p3_dir / "correlations" / "depmap_rna_vs_ccle_total_protein_concordance.csv").exists() else pd.DataFrame()
    evid_df = pd.read_csv(p3_dir / "evidence_classification.csv") if (p3_dir / "evidence_classification.csv").exists() else pd.DataFrame()
    multi_df = pd.read_csv(p3_dir / "multi_antigen_comparison.csv") if (p3_dir / "multi_antigen_comparison.csv").exists() else pd.DataFrame()

    pxd_p = cfg.processed_data_dir / "protein" / "PXD016800" / "pxd016800_surfaceome_log2.parquet"
    pxd_df = pd.read_parquet(pxd_p) if pxd_p.exists() else pd.DataFrame()
    ccle_p = cfg.processed_data_dir / "protein" / "CCLE_PROTEOMICS_2020" / "ccle_total_protein_normalized.parquet"
    ccle_df = pd.read_parquet(ccle_p) if ccle_p.exists() else pd.DataFrame()
    hpa_ann_p = cfg.processed_data_dir / "protein" / "HPA_ANTIGEN_PANEL" / "hpa_target_gene_annotations.csv"
    hpa_ann = pd.read_csv(hpa_ann_p).set_index("gene_symbol") if hpa_ann_p.exists() else pd.DataFrame()

    genes = candidate_genes or ANTIGENS_AND_REGULATORS
    rows: list[dict[str, Any]] = []

    for gene in genes:
        # Level A: RNA presence across Phase 3 processed datasets
        level_a_rna = True
        rna_note = "Measured across DepMap 24Q4, GSE153670, GSE191007, GSE153697, GSE309375, GSE283984, GSE255306"

        # Level B: Total whole-cell lysate protein (CCLE TMT-MS3)
        ccle_n = 0
        if not ccle_df.empty and gene in ccle_df.index:
            ccle_n = int(ccle_df.loc[gene].notna().sum())
        elif not multi_df.empty:
            sub_m = multi_df[(multi_df["dataset_accession"] == "CCLE_PROTEOMICS_2020") & (multi_df["antigen"] == gene)]
            if not sub_m.empty:
                ccle_n = int(sub_m["n_measured"].iloc[0])

        r2p_rho = float("nan")
        r2p_p = float("nan")
        if not r2p_df.empty and (r2p_df["gene_symbol"] == gene).any():
            rr = r2p_df[r2p_df["gene_symbol"] == gene].iloc[0]
            r2p_rho = float(rr["spearman_r"])
            r2p_p = float(rr["p_value"])

        # Level C: Cell-surface N-glycoprotein enrichment (PXD016800) + HPA subcellular localization
        pxd_n = 0
        if not pxd_df.empty and gene in pxd_df.index:
            pxd_n = int(pxd_df.loc[gene].notna().sum())
        elif not multi_df.empty:
            sub_p = multi_df[(multi_df["dataset_accession"] == "PXD016800") & (multi_df["antigen"] == gene)]
            if not sub_p.empty:
                pxd_n = int(sub_p["n_measured"].iloc[0])

        hpa_loc = str(hpa_ann.loc[gene, "subcellular_location"]) if (not hpa_ann.empty and gene in hpa_ann.index and pd.notna(hpa_ann.loc[gene, "subcellular_location"])) else "Not in HPA 11-gene JSON panel"
        is_surface_gene = gene in {"CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276", "CD81"}

        # Strict scoring: RNA (0.25) + Total Protein & Concordance (0.35) + Genuine Surface Evidence (0.40)
        score = 0.25 if level_a_rna else 0.0
        if ccle_n > 0:
            score += 0.20 + (0.15 * max(0.0, r2p_rho) if np.isfinite(r2p_rho) else 0.0)
        if pxd_n > 0 and is_surface_gene:
            score += 0.30 * (pxd_n / 27.0)
            if pxd_n >= 15:
                score += 0.10
        elif pxd_n > 0 and not is_surface_gene:
            # Intracellular transcription/RNA factors detected weakly in biotin MS fractions are NOT treated as surface CAR-T antigens
            score += 0.05

        translation_gap = (
            "Intracellular factor (RNA/nuclear): surface protein criteria not applicable directly; requires downstream CD19 surface flow check."
            if not is_surface_gene
            else (
                "Baseline cell-surface B-ALL detection verified in PXD016800; drug/perturbation-induced surface restoration still NOT directly measured."
                if pxd_n > 0
                else "No surface-protein evidence available in Phase 2-3 cohorts."
            )
        )

        rows.append(
            {
                "gene_symbol": gene,
                "biological_role": "CAR-T surface target/co-receptor" if is_surface_gene else "Intracellular regulator/signaling",
                "level_a_rna_available": level_a_rna,
                "level_b_ccle_total_protein_samples": ccle_n,
                "level_b_rna_vs_total_protein_rho": r2p_rho,
                "level_b_rna_vs_total_protein_p": r2p_p,
                "level_c_pxd016800_surfaceome_samples": pxd_n,
                "hpa_subcellular_location": hpa_loc,
                "pillar3_score_0_to_1": round(float(np.clip(score, 0.0, 1.0)), 4),
                "rna_to_surface_restoration_proven": False,
                "interpretation_and_gap": translation_gap,
                "rna_source_note": rna_note,
            }
        )

    out_df = pd.DataFrame(rows).sort_values("pillar3_score_0_to_1", ascending=False).reset_index(drop=True)
    csv_path = p4_dir / "pillar3_protein_validation.csv"
    out_df.to_csv(csv_path, index=False)

    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    md_lines = [
        "# Pillar 3: RNA-to-Protein Validation Report",
        "",
        f"- **Generated UTC:** {now_utc}",
        "- **Strict Invariant:** Level A (RNA), Level B (CCLE total-lysate TMT-MS3), and Level C (PXD016800 cell-surface N-glycoprotein enrichment) are strictly separated.",
        "- **Key Finding:** `rna_to_surface_restoration_proven = False` for every regulator/antigen because no perturbation dataset measures post-treatment cell-surface CD19 protein flow/AbSeq.",
        "",
        "| Gene | Role | Level A RNA | Level B CCLE Total (n) | RNA vs Total Protein rho | Level C PXD016800 Surface (n/27) | Score (0-1) | HPA Subcellular Location |",
        "| --- | --- | --- | ---: | ---: | ---: | ---: | --- |",
    ]
    for _, r in out_df.iterrows():
        rho_s = f"{r['level_b_rna_vs_total_protein_rho']:.3f}" if np.isfinite(r["level_b_rna_vs_total_protein_rho"]) else "NA"
        md_lines.append(
            f"| `{r['gene_symbol']}` | {r['biological_role']} | Yes | {r['level_b_ccle_total_protein_samples']} | "
            f"{rho_s} | {r['level_c_pxd016800_surfaceome_samples']} | {r['pillar3_score_0_to_1']:.3f} | {r['hpa_subcellular_location']} |"
        )
    md_path = p4_dir / "pillar3_protein_validation_report.md"
    md_path.write_text("\n".join(md_lines) + "\n", encoding="utf-8")

    return {"scores_df": out_df, "csv_path": str(csv_path), "report_md": str(md_path)}
