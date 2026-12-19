"""Phase 15 prediction validation metrics, baseline benchmarks & pretraining-overlap guards."""

from __future__ import annotations

from datetime import datetime, timezone
import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

from config.settings import AppSettings, get_settings

OVERLAP_DATASETS: frozenset[str] = frozenset({
    "TAHOE_100M", "FIGSHARE_29498366", "GSE92742", "GSE139944", "GSE133344",
})


def _utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def compute_regression_and_direction_metrics(
    y_pred: np.ndarray,
    y_true: np.ndarray,
    *,
    n_bootstrap: int = 1000,
    seed: int = 42,
    zero_tol: float = 1e-6,
) -> dict[str, Any]:
    """Compute MAE, RMSE, Pearson, Spearman, directional agreement, sign flips & bootstrap 95% CIs."""
    yp = np.asarray(y_pred, dtype=float)
    yt = np.asarray(y_true, dtype=float)
    mask = np.isfinite(yp) & np.isfinite(yt)
    yp, yt = yp[mask], yt[mask]
    n = int(len(yp))
    if n == 0:
        return {
            "n_paired": 0, "mae": np.nan, "rmse": np.nan,
            "pearson_r": np.nan, "spearman_rho": np.nan,
            "directional_agreement": np.nan, "sign_flip_count": np.nan,
            "mae_ci95_low": np.nan, "mae_ci95_high": np.nan,
            "dir_ci95_low": np.nan, "dir_ci95_high": np.nan,
            "status": "no_paired_observations",
        }
    err = yp - yt
    mae = float(np.mean(np.abs(err)))
    rmse = float(np.sqrt(np.mean(err ** 2)))
    nz = (np.abs(yp) > zero_tol) & (np.abs(yt) > zero_tol)
    if nz.any():
        agree = (np.sign(yp[nz]) == np.sign(yt[nz])).astype(float)
        dir_acc = float(np.mean(agree))
        sign_flips = int(np.sum(agree == 0.0))
    else:
        dir_acc = np.nan
        sign_flips = 0

    pr = float(pearsonr(yp, yt).statistic) if (n >= 3 and np.std(yp) > 0 and np.std(yt) > 0) else np.nan
    sr = float(spearmanr(yp, yt).statistic) if (n >= 3 and np.std(yp) > 0 and np.std(yt) > 0) else np.nan

    rng = np.random.default_rng(seed)
    if n >= 3:
        mae_draws = []
        dir_draws = []
        for _ in range(n_bootstrap):
            idx = rng.integers(0, n, size=n)
            mae_draws.append(float(np.mean(np.abs(yp[idx] - yt[idx]))))
            nzi = (np.abs(yp[idx]) > zero_tol) & (np.abs(yt[idx]) > zero_tol)
            if nzi.any():
                dir_draws.append(float(np.mean(np.sign(yp[idx][nzi]) == np.sign(yt[idx][nzi]))))
        mae_lo, mae_hi = float(np.percentile(mae_draws, 2.5)), float(np.percentile(mae_draws, 97.5))
        dir_lo, dir_hi = (float(np.percentile(dir_draws, 2.5)), float(np.percentile(dir_draws, 97.5))) if dir_draws else (np.nan, np.nan)
    else:
        mae_lo = mae_hi = dir_lo = dir_hi = np.nan

    return {
        "n_paired": n,
        "mae": round(mae, 4),
        "rmse": round(rmse, 4),
        "pearson_r": round(pr, 4) if np.isfinite(pr) else np.nan,
        "spearman_rho": round(sr, 4) if np.isfinite(sr) else np.nan,
        "directional_agreement": round(dir_acc, 4) if np.isfinite(dir_acc) else np.nan,
        "sign_flip_count": sign_flips,
        "mae_ci95_low": round(mae_lo, 4) if np.isfinite(mae_lo) else np.nan,
        "mae_ci95_high": round(mae_hi, 4) if np.isfinite(mae_hi) else np.nan,
        "dir_ci95_low": round(dir_lo, 4) if np.isfinite(dir_lo) else np.nan,
        "dir_ci95_high": round(dir_hi, 4) if np.isfinite(dir_hi) else np.nan,
        "status": "evaluated",
    }


def compute_seed_stability(df: pd.DataFrame) -> dict[str, Any]:
    """Evaluate repeated-seed stability across genuine executed CellGemma predictions only."""
    if df.empty or "execution_status" not in df.columns or "random_seed" not in df.columns:
        return {"status": "NOT EXECUTED", "seed_count": 0, "mean_pairwise_spearman": np.nan, "mean_abs_diff": np.nan}
    ex = df[df["execution_status"].astype(str) == "executed"].copy()
    ex["predicted_log2_fc"] = pd.to_numeric(ex["predicted_log2_fc"], errors="coerce")
    ex = ex.dropna(subset=["predicted_log2_fc", "random_seed"])
    seeds = sorted(ex["random_seed"].unique().tolist())
    if len(seeds) < 2:
        return {"status": "INSUFFICIENT_SEEDS" if len(seeds) == 1 else "NOT EXECUTED", "seed_count": len(seeds), "mean_pairwise_spearman": np.nan, "mean_abs_diff": np.nan}
    piv = ex.pivot_table(index=["perturbation_id", "target_antigen"], columns="random_seed", values="predicted_log2_fc", aggfunc="mean")
    rhos, diffs = [], []
    cols = list(piv.columns)
    for i in range(len(cols)):
        for j in range(i + 1, len(cols)):
            sub = piv[[cols[i], cols[j]]].dropna()
            if len(sub) >= 3:
                rhos.append(float(spearmanr(sub[cols[i]], sub[cols[j]]).statistic))
                diffs.append(float(np.mean(np.abs(sub[cols[i]] - sub[cols[j]]))))
    return {
        "status": "evaluated",
        "seed_count": len(seeds),
        "seeds": seeds,
        "mean_pairwise_spearman": round(float(np.mean(rhos)), 4) if rhos else np.nan,
        "mean_abs_diff": round(float(np.mean(diffs)), 4) if diffs else np.nan,
    }


def run_phase15_prediction_validation(
    *,
    settings: AppSettings | None = None,
    ingested_predictions_csv: Path | None = None,
) -> dict[str, Any]:
    """Build honest CellGemma validation slots (NaN when NOT EXECUTED) + non-CellGemma empirical B-ALL baselines."""
    cfg = settings or get_settings()
    out_dir = cfg.reports_dir / "phase15"
    out_dir.mkdir(parents=True, exist_ok=True)

    # Load genuine ingested predictions if available, else local preflight NOT EXECUTED table
    ing_p = ingested_predictions_csv or (out_dir / "cloud_ingested" / "phase15_ingested_predictions.csv")
    pred_p = ing_p if ing_p.exists() else (out_dir / "phase15_pilot_predictions.csv")
    pred_df = pd.read_csv(pred_p) if pred_p.exists() else pd.DataFrame()
    val_df = pd.read_csv(cfg.reports_dir / "phase7" / "phase7_sample_level_ball_validation.csv") if (cfg.reports_dir / "phase7" / "phase7_sample_level_ball_validation.csv").exists() else pd.DataFrame()
    leak_df = pd.read_csv(cfg.reports_dir / "phase14" / "phase14_leakage_audit.csv") if (cfg.reports_dir / "phase14" / "phase14_leakage_audit.csv").exists() else pd.DataFrame()

    # Check which cohorts are strictly independent (NOT CellGemma pretraining overlap)
    overlap_set = set(OVERLAP_DATASETS)
    if not leak_df.empty and "cellgemma_pretraining_overlap" in leak_df.columns:
        overlap_set |= set(leak_df.loc[leak_df["cellgemma_pretraining_overlap"].astype(str).str.lower() == "true", "dataset_accession"].astype(str))

    # 1. Empirical non-CellGemma B-ALL baseline table (positive controls, negative controls, drug cohorts)
    control_tags = {
        "Phase7_sgZNF143_vs_sgROSA_LinePseudobulk_BCP_ALL": ("POSITIVE_CONTROL_ACTIVATOR_KO", "CRISPR_KD_ZNF143_jurkat", "Expected CD19 RNA decrease upon ZNF143 KO in BCP-ALL"),
        "Phase7_sgNUDT21_vs_ROSA_LinePseudobulk_BCP_ALL": ("POSITIVE_CONTROL_REPRESSOR_KO", "CRISPR_KD_NUDT21_jurkat", "Expected CD19 RNA increase upon NUDT21 KO in BCP-ALL"),
        "Phase7_MALT1_MI2_MatchedPairs_12_BALL_Lines": ("NEGATIVE_CONTROL_COLLATERAL_LOSS", None, "Non-restoring; significant collateral loss of CD22/MS4A1/CD79A/CD72"),
        "Phase7_Panobinostat_LinePseudobulk_BALL": ("DRUG_COMPARATOR_BALL_RNA", "DRUG_Panobinostat_tahoe", "Empirical Panobinostat B-ALL RNA response (n=3 lines; Jurkat excluded)"),
        "Phase7_Decitabine_LinePseudobulk_KMT2A_ALL": ("DRUG_COMPARATOR_BALL_RNA", None, "Empirical Decitabine KMT2A-r ALL RNA (CD276 +1.30 checkpoint watch)"),
        "Phase7_Azacitidine_LinePseudobulk_KMT2A_ALL": ("DRUG_COMPARATOR_BALL_RNA", None, "Empirical Azacitidine KMT2A-r ALL RNA (non-sig CD19 +0.08)"),
        "Phase7_Vorinostat_PrimaryPatient_Only_BALL": ("DRUG_COMPARATOR_PRIMARY_RNA", None, "Empirical Vorinostat primary pre-B ALL (n=6 patients; CD22 -1.37)"),
        "Phase7_shIKZF1_LinePseudobulk_BALL": ("GENETIC_COMPARATOR_IKAROS", None, "Empirical shIKZF1 B-ALL RNA (n=3 lines; SPPL3 FDR=0.0187)"),
        "PDLTC_CR_CD44pos_vs_CD44neg_Paired_PDX_Mice": ("PDX_STATE_REFERENCE", None, "Adult BCP-ALL PDX paired state reference (1 donor PDLTC-CR)"),
    }

    baseline_rows: list[dict[str, Any]] = []
    if not val_df.empty:
        for (acc, ctr), grp in val_df.groupby(["dataset_accession", "contrast"]):
            if bool(grp["excluded_from_validation_score"].iloc[0]):
                continue
            is_overlap = str(acc) in overlap_set
            role, cg_pid, note = control_tags.get(str(ctr), ("OTHER_BALL_COMPARATOR", None, ""))
            r19 = grp[grp["gene_symbol"] == "CD19"]
            cd19_lfc = float(r19["log2_fc_a_vs_b"].iloc[0]) if not r19.empty else np.nan
            cd19_p = float(r19["sample_level_p_value"].iloc[0]) if (not r19.empty and pd.notna(r19["sample_level_p_value"].iloc[0])) else np.nan
            cd19_fdr = float(r19["sample_level_adj_p_value"].iloc[0]) if (not r19.empty and pd.notna(r19["sample_level_adj_p_value"].iloc[0])) else np.nan
            cd19_lo = float(r19["ci95_low"].iloc[0]) if (not r19.empty and "ci95_low" in r19.columns and pd.notna(r19["ci95_low"].iloc[0])) else np.nan
            cd19_hi = float(r19["ci95_high"].iloc[0]) if (not r19.empty and "ci95_high" in r19.columns and pd.notna(r19["ci95_high"].iloc[0])) else np.nan

            # Zero-change null baseline MAE/RMSE across all genes in contrast (gives real benchmark bar to beat!)
            all_lfc = pd.to_numeric(grp["log2_fc_a_vs_b"], errors="coerce").dropna().to_numpy(dtype=float)
            null_metrics = compute_regression_and_direction_metrics(np.zeros_like(all_lfc), all_lfc, n_bootstrap=500, seed=42)

            # Evaluate genuine CellGemma predictions ONLY if executed AND NOT pretraining-overlapping
            cg_metrics: dict[str, Any] = {"status": "NOT EXECUTED", "n_paired": 0, "mae": np.nan, "rmse": np.nan, "pearson_r": np.nan, "spearman_rho": np.nan, "directional_agreement": np.nan, "sign_flip_count": np.nan}
            if cg_pid and not pred_df.empty and not is_overlap:
                sub_cg = pred_df[(pred_df["perturbation_id"] == cg_pid) & (pred_df["execution_status"].astype(str) == "executed")]
                if not sub_cg.empty:
                    sub_cg_res = sub_cg[sub_cg["prediction_category"] == "genuine_stage1_residual_prediction"] if "prediction_category" in sub_cg.columns else sub_cg
                    merged = sub_cg_res.merge(grp[["gene_symbol", "log2_fc_a_vs_b"]], left_on="target_antigen", right_on="gene_symbol", how="inner")
                    if not merged.empty:
                        cg_metrics = compute_regression_and_direction_metrics(
                            pd.to_numeric(merged["predicted_log2_fc"], errors="coerce").to_numpy(dtype=float),
                            pd.to_numeric(merged["log2_fc_a_vs_b"], errors="coerce").to_numpy(dtype=float),
                        )
                        cg_metrics["status"] = "evaluated_out_of_context_residual_only"

            baseline_rows.append({
                "dataset_accession": acc,
                "contrast": ctr,
                "control_or_cohort_role": role,
                "pretraining_overlap_excluded": is_overlap,
                "eligible_for_independent_validation": not is_overlap,
                "n_biological_units": int(grp["n_biological_units"].iloc[0]),
                "n_genes_in_contrast": int(len(all_lfc)),
                "cd19_empirical_log2fc": round(cd19_lfc, 4) if np.isfinite(cd19_lfc) else np.nan,
                "cd19_ci95_low": round(cd19_lo, 4) if np.isfinite(cd19_lo) else np.nan,
                "cd19_ci95_high": round(cd19_hi, 4) if np.isfinite(cd19_hi) else np.nan,
                "cd19_sample_p": round(cd19_p, 4) if np.isfinite(cd19_p) else np.nan,
                "cd19_bh_fdr": round(cd19_fdr, 4) if np.isfinite(cd19_fdr) else np.nan,
                "zero_change_null_mae": null_metrics["mae"],
                "zero_change_null_rmse": null_metrics["rmse"],
                "matched_cellgemma_pid": cg_pid,
                "cellgemma_context_compatibility": "OUT_OF_CONTEXT_DECODER" if cg_pid else "NO_MATCHED_PILOT",
                "cellgemma_validation_status": cg_metrics["status"],
                "cellgemma_n_paired": cg_metrics["n_paired"],
                "cellgemma_mae": cg_metrics["mae"],
                "cellgemma_rmse": cg_metrics["rmse"],
                "cellgemma_pearson_r": cg_metrics["pearson_r"],
                "cellgemma_spearman_rho": cg_metrics["spearman_rho"],
                "cellgemma_directional_agreement": cg_metrics["directional_agreement"],
                "cellgemma_sign_flip_count": cg_metrics["sign_flip_count"],
                "note": note,
            })

    b_df = pd.DataFrame(baseline_rows)
    b_df.to_csv(out_dir / "phase15_baseline_benchmark.csv", index=False)

    # 2. Dedicated gene-level prediction validation table (all NaN when CellGemma is NOT EXECUTED)
    pv_rows: list[dict[str, Any]] = []
    if not pred_df.empty:
        pid_to_ctr = {
            "CRISPR_KD_ZNF143_jurkat": ("GSE191007", "Phase7_sgZNF143_vs_sgROSA_LinePseudobulk_BCP_ALL"),
            "DRUG_Panobinostat_tahoe": ("GSE78234", "Phase7_Panobinostat_LinePseudobulk_BALL"),
        }
        for _, r in pred_df.iterrows():
            pid = str(r["perturbation_id"])
            ag = str(r["target_antigen"])
            emp_lfc = np.nan
            emp_fdr = np.nan
            acc, ctr = pid_to_ctr.get(pid, (None, None))
            if acc and not val_df.empty:
                m = val_df[(val_df["dataset_accession"] == acc) & (val_df["contrast"] == ctr) & (val_df["gene_symbol"] == ag)]
                if not m.empty:
                    emp_lfc = round(float(m["log2_fc_a_vs_b"].iloc[0]), 4)
                    fv = m["sample_level_adj_p_value"].iloc[0]
                    emp_fdr = round(float(fv), 4) if pd.notna(fv) else np.nan
            pred_lfc = pd.to_numeric(r.get("predicted_log2_fc"), errors="coerce")
            abs_err = round(float(abs(pred_lfc - emp_lfc)), 4) if (np.isfinite(pred_lfc) and np.isfinite(emp_lfc)) else np.nan
            dir_match = bool(np.sign(pred_lfc) == np.sign(emp_lfc)) if (np.isfinite(pred_lfc) and np.isfinite(emp_lfc) and pred_lfc != 0 and emp_lfc != 0) else None
            pv_rows.append({
                "perturbation_id": pid,
                "decoder": r.get("decoder"),
                "context_match": r.get("context_match"),
                "target_antigen": ag,
                "comparator_dataset": acc,
                "comparator_contrast": ctr,
                "empirical_ball_rna_lfc": emp_lfc,
                "empirical_ball_bh_fdr": emp_fdr,
                "cellgemma_predicted_lfc": pred_lfc if np.isfinite(pred_lfc) else np.nan,
                "absolute_error": abs_err,
                "directional_agreement": dir_match,
                "prediction_category": r.get("prediction_category"),
                "execution_status": r.get("execution_status"),
                "surface_protein_equivalent": False,
            })
    pv_df = pd.DataFrame(pv_rows)
    pv_df.to_csv(out_dir / "phase15_prediction_validation_table.csv", index=False)

    # 3. Empirical surface-vs-RNA validation summary from Mendeley CITE-seq (non-CellGemma)
    mend_p = cfg.reports_dir / "phase14" / "mendeley_pre_vs_relapse_pairs.csv"
    mend_summary: dict[str, Any] = {"available": False}
    if mend_p.exists():
        mdf = pd.read_csv(mend_p)
        mend_summary = {
            "available": True,
            "paired_patients": int(len(mdf)),
            "cd19_rna_delta_range": [round(float(mdf["delta_rna_CD19_mean_log1p"].min()), 4), round(float(mdf["delta_rna_CD19_mean_log1p"].max()), 4)],
            "cd19_abseq_delta_range": [round(float(mdf["delta_abseq_CD19_mean_clr"].min()), 4), round(float(mdf["delta_abseq_CD19_mean_clr"].max()), 4)],
            "note": "Demonstrates why RNA-only model validation cannot establish surface CD19 restoration.",
        }

    seed_stab = compute_seed_stability(pred_df)
    summary = {
        "generated_at_utc": _utc_now(),
        "cellgemma_predictions_source": str(pred_p) if pred_p.exists() else None,
        "cellgemma_executed_rows": int((pred_df["execution_status"].astype(str) == "executed").sum()) if (not pred_df.empty and "execution_status" in pred_df.columns) else 0,
        "cellgemma_validation_status": "EXECUTED_OUT_OF_CONTEXT" if (not pred_df.empty and (pred_df["execution_status"].astype(str) == "executed").any()) else "NOT EXECUTED",
        "independent_ball_contrasts_benchmarked": int(len(b_df)),
        "pretraining_overlap_datasets_excluded": sorted(overlap_set),
        "repeated_seed_stability": seed_stab,
        "mendeley_surface_vs_rna_check": mend_summary,
        "surface_restoration_proven": False,
    }
    (out_dir / "phase15_validation_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


if __name__ == "__main__":
    print(json.dumps(run_phase15_prediction_validation(), indent=2))
