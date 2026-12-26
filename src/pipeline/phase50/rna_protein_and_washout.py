"""Phase 50 cross-modality RNA-protein concordance & 5-class washout durability classifier.

Reuses verified local pairings (GSE302493 ALL-BV AbSeq, MENDELEY_X6KKJP7XYV pre/relapse pairs,
PXD016800 baseline surfaceome, CCLE_PROTEOMICS_2020 total lysate) strictly without equating
RNA induction or baseline surface protein with post-drug surface restoration.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from src.pipeline.phase49.surface_dose_cart_safety import validate_washout_durability_table

WASHOUT_CLASSES: tuple[str, ...] = (
    "TRANSIENT_RNA_INDUCTION",
    "TRANSIENT_SURFACE_INDUCTION",
    "DURABLE_SURFACE_RESTORATION",
    "NO_RESTORATION",
    "INCONCLUSIVE",
)


def build_real_local_rna_protein_concordance(repo_root: Path) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Consolidate ALL genuinely measured local RNA-vs-protein pairings (strictly baseline/relapse, NOT post-HDACi!)."""
    rows: list[dict[str, Any]] = []

    # 1. GSE302493 ALL-BV BD AbSeq + paired WTA RNA (21,522 cells, n=1 untreated PDLTC)
    ab_p = repo_root / "reports" / "phase49" / "phase49_gse302493_abseq_baseline.csv"
    if ab_p.exists():
        ab = pd.read_csv(ab_p)
        adt = ab[ab["modality_category"] == "C_BASELINE_SURFACE_PROTEIN_ABSEQ"]
        rna = ab[ab["modality_category"] == "A_BASELINE_SCRNA_MOLECULES"].set_index("gene_symbol")
        for r in adt.itertuples():
            g = str(r.gene_symbol).upper()
            rna_pct = float(rna.loc[g, "pct_nonzero"]) if g in rna.index else np.nan
            rna_mean = float(rna.loc[g, "mean_mols_per_cell"]) if g in rna.index else np.nan
            rows.append({
                "dataset_id": "GSE302493",
                "context": "Adult_B_ALL_PDLTC_BV_untreated_baseline",
                "target_antigen": g,
                "feature_or_clone": str(r.feature_name),
                "rna_modality": "scRNA_WTA_mols",
                "protein_modality": "BASELINE_SURFACE_ABSEQ_ADT",
                "rna_pct_pos_or_level": rna_pct,
                "protein_pct_pos_or_level": float(r.pct_nonzero),
                "rna_vs_protein_spearman_rho": float(r.paired_rna_adt_spearman_rho) if pd.notna(r.paired_rna_adt_spearman_rho) else np.nan,
                "decoupling_gap_pp": round(float(r.pct_nonzero) - rna_pct, 2) if pd.notna(rna_pct) else np.nan,
                "is_post_treatment_drug_flow": False,
                "unit_note": "n=1 PDLTC (21,522 cells); baseline untreated RNA vs surface AbSeq.",
            })

    # 2. MENDELEY_X6KKJP7XYV paired pre vs relapse (RNA vs AbSeq surface, 3 patients)
    m_p = repo_root / "reports" / "phase48" / "phase48_mendeley_pre_relapse_decoupling.csv"
    if m_p.exists():
        m_df = pd.read_csv(m_p)
        if not m_df.empty:
            for r in m_df.itertuples():
                rows.append({
                    "dataset_id": "MENDELEY_X6KKJP7XYV",
                    "context": f"Paired_pre_vs_relapse_{getattr(r, 'patient_id', getattr(r, 'sample_pair', 'pair'))}",
                    "target_antigen": str(getattr(r, "gene_symbol", getattr(r, "target_antigen", "CD19"))),
                    "feature_or_clone": "RNA_vs_AbSeq_delta",
                    "rna_modality": "scRNA_relapse_minus_pre",
                    "protein_modality": "RELAPSE_SURFACE_ABSEQ_CLR",
                    "rna_pct_pos_or_level": pd.to_numeric(getattr(r, "rna_delta", getattr(r, "rna_log2fc", np.nan)), errors="coerce"),
                    "protein_pct_pos_or_level": pd.to_numeric(getattr(r, "abseq_delta", getattr(r, "adt_clr_delta", np.nan)), errors="coerce"),
                    "rna_vs_protein_spearman_rho": np.nan,
                    "decoupling_gap_pp": np.nan,
                    "is_post_treatment_drug_flow": False,
                    "unit_note": "3 patient pre/relapse pairs (non-HDACi relapse); demonstrates CD19 surface drop despite minimal RNA shift.",
                })

    # 3. CCLE total lysate vs PXD016800 baseline surfaceome presence matrix
    five_p = repo_root / "reports" / "phase46_47" / "phase46_47_seven_category_modality_matrix.csv"
    if five_p.exists():
        fm = pd.read_csv(five_p)
        for ag in ("CD19", "CD22", "MS4A1", "CD33", "CD276"):
            tot = fm[(fm["target_antigen"] == ag) & (fm["modality_category"] == "3_BASELINE_TOTAL_PROTEIN_NOT_SURFACE")]
            surf = fm[(fm["target_antigen"] == ag) & (fm["modality_category"] == "4_BASELINE_SURFACE_PROTEIN")]
            rows.append({
                "dataset_id": "CCLE_vs_PXD016800",
                "context": "Untreated_cell_line_baseline_summary",
                "target_antigen": ag,
                "feature_or_clone": "Lysate_vs_Surfaceome_coverage",
                "rna_modality": "BASELINE_RNA_AVAILABLE",
                "protein_modality": "BASELINE_TOTAL_LYSATE_AND_SURFACEOME_SEPARATED",
                "rna_pct_pos_or_level": np.nan,
                "protein_pct_pos_or_level": np.nan,
                "rna_vs_protein_spearman_rho": np.nan,
                "decoupling_gap_pp": np.nan,
                "is_post_treatment_drug_flow": False,
                "unit_note": f"Total lysate: {tot['summary'].iloc[0] if not tot.empty else 'N/A'} | Surfaceome: {surf['summary'].iloc[0] if not surf.empty else 'N/A'}",
            })

    out_df = pd.DataFrame(rows)
    ab_only = out_df[out_df["dataset_id"] == "GSE302493"]
    summary = {
        "n_real_pairings": int(len(out_df)),
        "post_treatment_drug_flow_pairings": 0,
        "status_post_tx_concordance": "AWAITING_REAL_EXPERIMENTAL_DATA",
        "gse302493_median_rna_adt_rho": round(float(ab_only["rna_vs_protein_spearman_rho"].dropna().median()), 4) if not ab_only.empty else None,
        "gse302493_max_dropout_gap_pp": round(float(ab_only["decoupling_gap_pp"].dropna().max()), 2) if not ab_only.empty else None,
    }
    return out_df, summary


def evaluate_matched_rna_protein_concordance(
    rna_df: pd.DataFrame,
    surface_df: pd.DataFrame,
    *,
    join_keys: tuple[str, ...] = ("sample_id", "target_antigen"),
) -> dict[str, Any]:
    """Compute matched-sample treatment-induced RNA vs calibrated surface-protein concordance for future real uploads."""
    for k in join_keys:
        if k not in rna_df.columns or k not in surface_df.columns:
            return {"valid": False, "error": f"Missing join key '{k}' in RNA or surface table."}
    if "rna_log2fc" not in rna_df.columns or "surface_mesf_log2fc" not in surface_df.columns:
        return {"valid": False, "error": "Need 'rna_log2fc' and 'surface_mesf_log2fc' columns."}
    m = rna_df.merge(surface_df, on=list(join_keys), how="inner", suffixes=("_rna", "_surf"))
    m = m[m["rna_log2fc"].notna() & m["surface_mesf_log2fc"].notna()].copy()
    if len(m) < 3:
        return {"valid": False, "error": f"Only {len(m)} matched finite RNA-protein pairs (<3).", "n_matched": len(m)}
    sr = stats.spearmanr(m["rna_log2fc"].astype(float), m["surface_mesf_log2fc"].astype(float))
    concordant_up = int(((m["rna_log2fc"] >= 0.585) & (m["surface_mesf_log2fc"] >= 0.585)).sum())
    rna_only_discordant = int(((m["rna_log2fc"] >= 0.585) & (m["surface_mesf_log2fc"] < 0.25)).sum())
    return {
        "valid": True,
        "n_matched": int(len(m)),
        "spearman_rho": round(float(sr.statistic), 4) if np.isfinite(sr.statistic) else None,
        "spearman_p": round(float(sr.pvalue), 5) if np.isfinite(sr.pvalue) else None,
        "concordant_up_count": concordant_up,
        "rna_up_surface_flat_discordant_count": rna_only_discordant,
        "surface_restoration_proven_by_correlation_alone": False,
    }


def classify_washout_durability_outcome(
    *,
    rna_up_significant: bool,
    post_tx_surface_df: pd.DataFrame | None = None,
    min_mesf_log2fc: float = 0.585,
    min_retention_pct: float = 50.0,
    min_washout_h: float = 24.0,
) -> dict[str, Any]:
    """Classify durability strictly into 5 Phase 50 outcomes from REAL post-washout surface measurements."""
    if post_tx_surface_df is None or post_tx_surface_df.empty:
        return {
            "outcome": "TRANSIENT_RNA_INDUCTION" if rna_up_significant else "INCONCLUSIVE",
            "durable_surface_proven": False,
            "reason": "No post-washout surface-protein measurements supplied (AWAITING_REAL_EXPERIMENTAL_DATA).",
        }
    val = validate_washout_durability_table(post_tx_surface_df)
    qdf = val["qc_rows"]
    if qdf.empty:
        return {"outcome": "INCONCLUSIVE", "durable_surface_proven": False, "reason": "Empty washout QC rows."}

    passed = qdf[qdf["qc_status"] == "PASS"]
    if len(passed) < 3:
        return {
            "outcome": "INCONCLUSIVE",
            "durable_surface_proven": False,
            "n_total_rows_retained": len(qdf),
            "n_qc_passed": len(passed),
            "reason": "Fewer than 3 QC-passing post-washout biological replicates (failed rows retained, not discarded).",
        }
    base = passed["baseline_mesf"].to_numpy(dtype=float)
    ptx = passed["post_tx_mesf"].to_numpy(dtype=float)
    pwo = passed["post_washout_mesf"].to_numpy(dtype=float)
    end_lfc = float(np.mean(np.log2(np.maximum(ptx, 1e-6) / np.maximum(base, 1e-6))))
    wo_lfc = float(np.mean(np.log2(np.maximum(pwo, 1e-6) / np.maximum(base, 1e-6))))
    ret_med = float(np.nanmedian(passed["washout_retention_pct"].to_numpy(dtype=float)))
    max_wo_h = float(passed["washout_h"].max())

    if end_lfc < min_mesf_log2fc:
        out = "TRANSIENT_RNA_INDUCTION" if rna_up_significant else "NO_RESTORATION"
        durable = False
    elif max_wo_h >= min_washout_h and wo_lfc >= min_mesf_log2fc and np.isfinite(ret_med) and ret_med >= min_retention_pct:
        out = "DURABLE_SURFACE_RESTORATION"
        durable = True
    else:
        out = "TRANSIENT_SURFACE_INDUCTION"
        durable = False

    return {
        "outcome": out,
        "durable_surface_proven": durable,
        "n_total_rows_retained": len(qdf),
        "n_qc_passed": len(passed),
        "endpoint_mesf_log2fc": round(end_lfc, 4),
        "post_washout_mesf_log2fc": round(wo_lfc, 4),
        "median_retention_pct": round(ret_med, 1) if np.isfinite(ret_med) else None,
        "max_washout_h": max_wo_h,
        "reason": f"Endpoint LFC={end_lfc:+.3f}, washout LFC={wo_lfc:+.3f}, median retention={ret_med:.1f}%.",
    }
