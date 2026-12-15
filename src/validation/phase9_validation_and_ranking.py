"""Phase 9 Independent B-ALL Validation (Residual vs. Fallback), Six-Antigen Trade-Offs & Six-Pillar Ranking."""

from __future__ import annotations

from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

from config.settings import AppSettings, get_settings
from src.baseline.statistical_utils import benjamini_hochberg_fdr
from src.validation.b_all_validation import ANTIGEN_PANEL


def _bh_adjust(df: pd.DataFrame, col_in: str, col_out: str) -> pd.DataFrame:
    if df.empty or col_in not in df.columns:
        return df
    out = df.copy()
    vals = pd.to_numeric(out[col_in], errors="coerce").to_numpy(dtype=float)
    valid_idx = [i for i, v in enumerate(vals) if np.isfinite(v)]
    adj = np.full(len(out), np.nan, dtype=float)
    if valid_idx:
        bh = benjamini_hochberg_fdr([float(vals[i]) for i in valid_idx])
        for pos, fv in zip(valid_idx, bh):
            adj[pos] = float(fv) if np.isfinite(fv) else np.nan
    out[col_out] = adj
    return out


def validate_phase9_predictions_against_ball(
    *,
    cellgemma_predictions_df: pd.DataFrame,
    sample_level_ball_df: pd.DataFrame,
    settings: AppSettings | None = None,
) -> dict[str, Any]:
    """Compare CellGemma outputs vs independent non-pseudoreplicated B-ALL cohorts across Residual-Only and Full tracks."""
    cfg = settings or get_settings()
    p9_dir = cfg.reports_dir / "phase9"
    p9_dir.mkdir(parents=True, exist_ok=True)

    pairings = [
        ("CRISPR_KD_ZNF143_jurkat", "GSE191007", "Phase7_sgZNF143_vs_sgROSA_LinePseudobulk_BCP_ALL", "Genetic KD (jurkat T-ALL vs 3 BCP-ALL lines 697/NALM6/Reh)", 3, 1),
        ("CRISPR_KD_NUDT21_jurkat", "GSE191007", "Phase7_sgNUDT21_vs_ROSA_LinePseudobulk_BCP_ALL", "Genetic KD (jurkat T-ALL vs 3 BCP-ALL lines 697/NALM6/Reh)", 3, 1),
        ("DRUG_Panobinostat_tahoe", "GSE78234", "Phase7_Panobinostat_LinePseudobulk_BALL", "Small molecule (tahoe solid tumor vs 3 B-ALL lines SEM/KOPN8/REH)", 3, 1),
        ("DRUG_Decitabine_tahoe", "GSE212591", "Phase7_Decitabine_LinePseudobulk_KMT2A_ALL", "Small molecule (tahoe solid tumor vs 6 KMT2A-r ALL lines)", 6, 1),
        ("DRUG_5_Azacytidine_tahoe", "GSE212591", "Phase7_Azacitidine_LinePseudobulk_KMT2A_ALL", "Small molecule (tahoe solid tumor vs 6 KMT2A-r ALL lines)", 6, 1),
    ]

    executed_cg = (
        cellgemma_predictions_df[cellgemma_predictions_df["execution_status"] == "executed"].copy()
        if (cellgemma_predictions_df is not None and not cellgemma_predictions_df.empty)
        else pd.DataFrame()
    )

    rows: list[dict[str, Any]] = []
    for track_name in ("strict_genuine_residual_only", "full_output_including_fallback"):
        track_cg = (
            executed_cg[executed_cg["prediction_category"] == "genuine_stage1_residual_prediction"]
            if (not executed_cg.empty and track_name == "strict_genuine_residual_only" and "prediction_category" in executed_cg.columns)
            else executed_cg
        )

        for pid, acc, cname, ctx_desc, n_bio, n_rep_exp in pairings:
            sub_exp = (
                sample_level_ball_df[
                    (sample_level_ball_df["dataset_accession"] == acc)
                    & (sample_level_ball_df["contrast"] == cname)
                    & (sample_level_ball_df["gene_symbol"].isin(ANTIGEN_PANEL))
                    & (sample_level_ball_df["excluded_from_validation_score"] == False)  # noqa: E712
                ]
                if (sample_level_ball_df is not None and not sample_level_ball_df.empty and "gene_symbol" in sample_level_ball_df.columns)
                else pd.DataFrame()
            )
            exp_cd19 = (
                float(sub_exp[sub_exp["gene_symbol"] == "CD19"]["log2_fc_a_vs_b"].iloc[0])
                if (not sub_exp.empty and not sub_exp[sub_exp["gene_symbol"] == "CD19"].empty)
                else float("nan")
            )
            sub_cg = track_cg[track_cg["perturbation_id"] == pid] if not track_cg.empty else pd.DataFrame()
            all_pid_cg = executed_cg[executed_cg["perturbation_id"] == pid] if not executed_cg.empty else pd.DataFrame()
            cd19_cat = (
                str(all_pid_cg[all_pid_cg["target_antigen"] == "CD19"]["prediction_category"].iloc[0])
                if (not all_pid_cg.empty and not all_pid_cg[all_pid_cg["target_antigen"] == "CD19"].empty and "prediction_category" in all_pid_cg.columns)
                else "not_executed"
            )

            if sub_cg.empty:
                st_lbl = "not_executed" if executed_cg.empty else "no_genuine_stage1_residuals_in_track"
                rows.append(
                    {
                        "validation_track": track_name,
                        "perturbation_id": pid,
                        "benchmark_accession": acc,
                        "benchmark_contrast": cname,
                        "n_biological_units": n_bio,
                        "n_independent_replicated_experiments": n_rep_exp,
                        "context_comparison": ctx_desc,
                        "decoder_b_all_compatible": False,
                        "cd19_prediction_category": cd19_cat,
                        "evaluation_status": st_lbl,
                        "n_matched_observations": 0,
                        "gene_coverage_fraction": 0.0,
                        "spearman_r": float("nan"),
                        "spearman_p": float("nan"),
                        "pearson_r": float("nan"),
                        "pearson_p": float("nan"),
                        "direction_agreement": float("nan"),
                        "mae": float("nan"),
                        "rmse": float("nan"),
                        "cd19_predicted_lfc": float("nan"),
                        "cd19_experimental_lfc": exp_cd19,
                        "note": (
                            "CellGemma inference not executed (0 executed rows); NaN preserved cleanly."
                            if executed_cg.empty
                            else "Stage 1 emitted 0 active residuals for evaluated antigens (all fallback only)."
                        ),
                    }
                )
                continue

            merged = sub_cg.merge(sub_exp, left_on="target_antigen", right_on="gene_symbol", how="inner")
            valid_pairs = merged.dropna(subset=["predicted_log2_fc", "log2_fc_a_vs_b"])
            n_pairs = int(len(valid_pairs))
            cov = float(n_pairs / len(ANTIGEN_PANEL))
            if n_pairs >= 4:
                yp = valid_pairs["predicted_log2_fc"].to_numpy(dtype=float)
                ye = valid_pairs["log2_fc_a_vs_b"].to_numpy(dtype=float)
                if np.std(yp) > 0 and np.std(ye) > 0:
                    sp, pe = spearmanr(yp, ye), pearsonr(yp, ye)
                    r_sp, p_sp, r_pe, p_pe = float(sp.statistic), float(sp.pvalue), float(pe.statistic), float(pe.pvalue)
                else:
                    r_sp = p_sp = r_pe = p_pe = float("nan")
                dir_ag = float((np.sign(yp) == np.sign(ye)).mean())
                mae = float(np.mean(np.abs(yp - ye)))
                rmse = float(np.sqrt(np.mean((yp - ye) ** 2)))
                st_lbl = "evaluated_out_of_context"
                note = f"Cross-context comparison only (out-of-context decoder vs biological-unit RNA; track={track_name})."
            elif n_pairs > 0:
                yp = valid_pairs["predicted_log2_fc"].to_numpy(dtype=float)
                ye = valid_pairs["log2_fc_a_vs_b"].to_numpy(dtype=float)
                r_sp = p_sp = r_pe = p_pe = float("nan")
                dir_ag = float((np.sign(yp) == np.sign(ye)).mean())
                mae = float(np.mean(np.abs(yp - ye)))
                rmse = float(np.sqrt(np.mean((yp - ye) ** 2)))
                st_lbl = "insufficient_pairs_for_correlation"
                note = f"Only {n_pairs} paired gene(s); correlation omitted (<4 paired observations)."
            else:
                r_sp = p_sp = r_pe = p_pe = dir_ag = mae = rmse = float("nan")
                st_lbl = "no_overlapping_genes"
                note = "No overlapping target measurements."

            m19 = valid_pairs[valid_pairs["target_antigen"] == "CD19"]
            rows.append(
                {
                    "validation_track": track_name,
                    "perturbation_id": pid,
                    "benchmark_accession": acc,
                    "benchmark_contrast": cname,
                    "n_biological_units": n_bio,
                    "n_independent_replicated_experiments": n_rep_exp,
                    "context_comparison": ctx_desc,
                    "decoder_b_all_compatible": False,
                    "cd19_prediction_category": cd19_cat,
                    "evaluation_status": st_lbl,
                    "n_matched_observations": n_pairs,
                    "gene_coverage_fraction": round(cov, 4),
                    "spearman_r": r_sp,
                    "spearman_p": p_sp,
                    "pearson_r": r_pe,
                    "pearson_p": p_pe,
                    "direction_agreement": dir_ag,
                    "mae": mae,
                    "rmse": rmse,
                    "cd19_predicted_lfc": float(m19["predicted_log2_fc"].iloc[0]) if not m19.empty else float("nan"),
                    "cd19_experimental_lfc": float(m19["log2_fc_a_vs_b"].iloc[0]) if not m19.empty else exp_cd19,
                    "note": note,
                }
            )

    vdf = pd.DataFrame(rows)
    vdf = _bh_adjust(vdf, "spearman_p", "spearman_bh_fdr")
    out_csv = p9_dir / "phase9_prediction_validation.csv"
    vdf.to_csv(out_csv, index=False)
    return {"validation_df": vdf, "validation_csv": str(out_csv)}


def build_phase9_six_antigen_matrices(
    *,
    settings: AppSettings,
    cellgemma_predictions_df: pd.DataFrame,
) -> dict[str, Any]:
    """Consolidate 6-antigen trade-offs and strict Level 1/2/3 separated multi-omic matrix."""
    p9_dir = settings.reports_dir / "phase9"
    p9_dir.mkdir(parents=True, exist_ok=True)

    p8_tr_p = settings.reports_dir / "phase8" / "phase8_secondary_antigen_tradeoffs.csv"
    tr_df = pd.read_csv(p8_tr_p) if p8_tr_p.exists() else pd.DataFrame()
    if not tr_df.empty:
        # Annotate CellGemma prediction status cleanly without conflating with experimental B-ALL measurements
        cg_exec = (
            cellgemma_predictions_df[cellgemma_predictions_df["execution_status"] == "executed"]
            if (cellgemma_predictions_df is not None and not cellgemma_predictions_df.empty)
            else pd.DataFrame()
        )
        tr_df["cellgemma_status"] = "executed_in_cloud_out_of_context" if not cg_exec.empty else "not_executed"
        tr_df["restoration_claim_allowed"] = False
    tr_csv = p9_dir / "phase9_six_antigen_tradeoffs.csv"
    tr_df.to_csv(tr_csv, index=False)

    p7_ag_p = settings.reports_dir / "phase7" / "phase7_antigen_evidence.csv"
    p8_conc_p = settings.reports_dir / "phase8" / "phase8_rna_protein_surface_concordance.csv"
    ag7 = pd.read_csv(p7_ag_p) if p7_ag_p.exists() else pd.DataFrame({"antigen_symbol": ANTIGEN_PANEL})
    conc = pd.read_csv(p8_conc_p) if p8_conc_p.exists() else pd.DataFrame()

    cg_sub = (
        cellgemma_predictions_df[cellgemma_predictions_df["execution_status"] == "executed"]
        if (cellgemma_predictions_df is not None and not cellgemma_predictions_df.empty)
        else pd.DataFrame()
    )
    mat_rows: list[dict[str, Any]] = []
    for ag in ANTIGEN_PANEL:
        a7 = ag7[ag7["antigen_symbol"] == ag].iloc[0].to_dict() if (not ag7.empty and not ag7[ag7["antigen_symbol"] == ag].empty) else {}
        c8 = conc[conc["gene_symbol"] == ag].iloc[0].to_dict() if (not conc.empty and not conc[conc["gene_symbol"] == ag].empty) else {}
        cg_ag = cg_sub[cg_sub["target_antigen"] == ag] if not cg_sub.empty else pd.DataFrame()
        res_rows = cg_ag[cg_ag["prediction_category"] == "genuine_stage1_residual_prediction"] if ("prediction_category" in cg_ag.columns and not cg_ag.empty) else pd.DataFrame()

        mat_rows.append(
            {
                "antigen_symbol": ag,
                "level1_rna_depmap_lymphoid_mean": a7.get("level1_depmap_lymphoid_rna_mean", float("nan")),
                "level1_rna_decitabine_6line_lfc": a7.get("phase7_decitabine_6line_rna_lfc", float("nan")),
                "level1_rna_mi2_12line_lfc": a7.get("phase7_mi2_12line_rna_lfc", float("nan")),
                "level1_rna_pdx_cd44pos_lfc": a7.get("phase7_gse302493_cd44pos_vs_neg_lfc", float("nan")),
                "level2_total_protein_ccle_n": a7.get("level2_ccle_total_protein_n", 0),
                "level2_total_protein_ccle_mean": a7.get("level2_ccle_total_protein_mean", float("nan")),
                "level2_rna_vs_ccle_total_lymphoid_rho": c8.get("rna_vs_ccle_total_lymphoid_spearman_r", float("nan")),
                "level3_surface_pxd016800_n": a7.get("level3_pxd016800_surface_n", 0),
                "level3_surface_pxd016800_mean_log2": a7.get("level3_pxd016800_surface_mean_log2", float("nan")),
                "level3_surface_abseq_n_cells": a7.get("level3_gse302493_abseq_n_cells", 0),
                "level3_surface_abseq_rna_surface_rho": a7.get("level3_gse302493_abseq_rna_surface_rho", float("nan")),
                "genetic_b_all_deep_del": a7.get("genetic_b_all_deep_del", float("nan")),
                "genetic_b_all_het_loss": a7.get("genetic_b_all_het_loss", float("nan")),
                "divergent_tradeoff_contrasts_vs_cd19": a7.get("divergent_tradeoff_contrasts_vs_cd19", 0),
                "cellgemma_executed_count": int(len(cg_ag)),
                "cellgemma_genuine_residual_count": int(len(res_rows)),
                "cellgemma_mean_residual_lfc": float(res_rows["predicted_log2_fc"].mean()) if not res_rows.empty else float("nan"),
                "drug_induced_surface_restoration_proven": False,
                "modality_separation_note": "Level 1 RNA, Level 2 CCLE Total Lysate, and Level 3 PXD016800/AbSeq Surface Epitope kept strictly separated.",
            }
        )
    ev_df = pd.DataFrame(mat_rows)
    ev_csv = p9_dir / "phase9_antigen_evidence_matrix.csv"
    ev_df.to_csv(ev_csv, index=False)
    return {
        "tradeoffs_df": tr_df,
        "tradeoffs_csv": str(tr_csv),
        "antigen_matrix_df": ev_df,
        "antigen_matrix_csv": str(ev_csv),
    }


def compute_phase9_six_pillar_ranking(
    *,
    settings: AppSettings,
    cellgemma_predictions_df: pd.DataFrame,
    validation_df: pd.DataFrame,
) -> pd.DataFrame:
    """Update Six-Pillar ranking only when genuine new residual/validated evidence arrives; otherwise preserve Phase 8."""
    p9_dir = settings.reports_dir / "phase9"
    p9_dir.mkdir(parents=True, exist_ok=True)
    p8_p = settings.reports_dir / "phase8" / "phase8_six_pillar_comparison.csv"
    out_csv = p9_dir / "phase9_six_pillar_comparison.csv"
    if not p8_p.exists():
        df = pd.DataFrame()
        df.to_csv(out_csv, index=False)
        return df

    p8_df = pd.read_csv(p8_p)
    res_df = (
        cellgemma_predictions_df[
            (cellgemma_predictions_df["execution_status"] == "executed")
            & (cellgemma_predictions_df.get("prediction_category", "") == "genuine_stage1_residual_prediction")
            & (cellgemma_predictions_df["target_antigen"] == "CD19")
        ]
        if (cellgemma_predictions_df is not None and not cellgemma_predictions_df.empty)
        else pd.DataFrame()
    )
    val_ok = (
        validation_df[
            (validation_df["validation_track"] == "strict_genuine_residual_only")
            & (validation_df["evaluation_status"] == "evaluated_out_of_context")
        ]
        if (validation_df is not None and not validation_df.empty)
        else pd.DataFrame()
    )
    res_by_gene: dict[str, float] = {}
    for _, r in res_df.iterrows():
        tgt = str(r.get("perturbation_target") or "").upper()
        val = pd.to_numeric(r.get("predicted_log2_fc"), errors="coerce")
        if tgt and np.isfinite(val):
            res_by_gene[tgt] = float(val)

    rows: list[dict[str, Any]] = []
    for _, r in p8_df.iterrows():
        gene = str(r["gene_symbol"]).upper()
        base_idx = float(r["phase8_index"])
        cg_res_lfc = res_by_gene.get(gene, float("nan"))
        # Only adjust slightly (+0.015 max, capped <= 0.70) if genuine residual DEG agrees with valid directional evidence
        has_genuine_res = np.isfinite(cg_res_lfc)
        adj = 0.0
        if has_genuine_res and not val_ok.empty:
            adj = 0.01 if cg_res_lfc > 0 else -0.005
        p9_idx = min(0.70, max(0.0, base_idx + adj))

        rows.append(
            {
                "gene_symbol": gene,
                "phase8_rank": int(r["phase8_rank"]),
                "phase9_rank": int(r["phase8_rank"]),
                "phase8_index": round(base_idx, 4),
                "phase9_index": round(p9_idx, 4),
                "delta_p9_minus_p8": round(p9_idx - base_idx, 4),
                "antigen_loss_mechanism_p1": float(r["biological_plausibility_p1_mech"]),
                "regulator_evidence_p2": float(r["independent_rna_and_reg_p2"]),
                "rna_to_protein_p3": float(r["total_vs_surface_protein_p3"]),
                "safety_selectivity_p4": float(r["safety_selectivity_p4"]),
                "secondary_escape_p5": float(r["secondary_escape_p5"]),
                "independent_validation_p6": float(r["independent_validation_p6"]),
                "cellgemma_cd19_genuine_residual_lfc": cg_res_lfc,
                "cellgemma_prediction_status": (
                    "executed_in_cloud" if has_genuine_res else "not_executed"
                ),
                "surface_protein_restoration_proven": False,
                "surface_cap_0_70_enforced": True,
                "score_update_rationale": (
                    "Phase 8 baseline preserved identically (0 genuine cloud Stage 1 residual CD19 outputs and 0 new surface assays)."
                    if adj == 0.0
                    else f"Out-of-context CellGemma Stage 1 CD19 residual ({cg_res_lfc:+.3f}) applied under <=0.70 cap."
                ),
            }
        )
    out = pd.DataFrame(rows).sort_values(["phase9_index", "phase8_rank"], ascending=[False, True]).reset_index(drop=True)
    out["phase9_rank"] = np.arange(1, len(out) + 1)
    out.to_csv(out_csv, index=False)
    return out


def write_phase9_wetlab_validation_boundary(settings: AppSettings) -> Path:
    """Write Task 10 strict wet-lab boundary & shareable prospective validation plan."""
    p9_dir = settings.reports_dir / "phase9"
    p9_dir.mkdir(parents=True, exist_ok=True)
    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    lines = [
        "# Phase 9 Wet-Lab Validation Boundary & Prospective Protocol Plan",
        "",
        f"- **Generated UTC:** {now_utc}",
        "- **Status Classification:** `not_executed` (strictly zero laboratory experiments performed in this zero-budget computational study).",
        "",
        "## Strict Scientific Boundary (Task 10)",
        "",
        "Computational signatures and public RNA cohorts **DO NOT** establish:",
        "1. Cell-surface `CD19` protein restoration.",
        "2. Improved CAR-T recognition, synapse formation, or cytotoxicity.",
        "3. Clinical safety or therapeutic efficacy in patients.",
        "",
        "## Shareable Laboratory Validation Plan (Preclinical Proposal Only)",
        "",
        "Full SOP, controls, BD Quantibrite flow-cytometry gating, apoptosis gating (>=70% viable gate), washout CAR-T co-culture design, and mixed-effects statistical criteria are maintained in [docs/phase5_validation_protocol.md](docs/phase5_validation_protocol.md) and [reports/phase5/phase5_validation_readiness.md](reports/phase5/phase5_validation_readiness.md):",
        "- **Models:** Isogenic `NALM-6` (WT vs low-CD19 / KO), `REH`, `697`, `SUP-B15` verified `CD19` CN=2.",
        "- **Targets & Drugs:** Priority genetic regulators (`PAX5`, `EBF1`, `SPPL3`, `NUDT21` rescue/KD with viability control) and compound probes (`Panobinostat`, `Decitabine`, `5-Azacytidine`, `MI-2` secondary loss guard).",
        "- **Orthogonal Readouts Required Together:** `RT-qPCR` (`CD19`, `CD22`, `MS4A1`, `CD79A`, `CD72`, `CD276`), cytoplasmic Western blot (pre-Golgi vs mature glycosylated protein), non-permeabilized FMC63-matched surface flow cytometry, viability/cell-size normalization, and washed `CD19-41BBz` CAR-T cytolysis (`n >= 3` independent biological passages).",
    ]
    out_p = p9_dir / "phase9_wetlab_validation_plan.md"
    out_p.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out_p
