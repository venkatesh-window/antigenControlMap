"""Stage B: Per-cell-line PyDESeq2 differential expression and sensitivity checks on GSE214319."""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from pydeseq2.ds import DeseqStats
from scipy import stats

from src.pipeline.phase27.common import (
    DEFAULT_PATHS,
    TARGET_ANTIGENS,
    TARGET_DISPLAY_MAP,
    Phase27Paths,
    file_provenance_entry,
    setup_logger,
    utc_now_iso,
    write_json_atomic,
)
from src.validation.phase27.validators import validate_stage_b_outputs

CELL_LINES: tuple[str, ...] = ("NALM6", "REH-WT", "REH-GCR")
PRIMARY_MIN_TOTAL = 10
PRIMARY_ALPHA = 0.05
PRIMARY_FIT_TYPE = "parametric"


def _run_single_deseq2(
    counts_genes_by_samples: pd.DataFrame,
    meta_sub: pd.DataFrame,
    *,
    min_total_count: int,
    fit_type: str,
    alpha: float,
    compute_shrinkage: bool,
    logger: Any,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Fit PyDESeq2 for one cell line (dexamethasone vs vehicle) without pooling cell lines."""
    sub_counts = counts_genes_by_samples[meta_sub.index].round().astype(np.int64)
    totals = sub_counts.sum(axis=1)
    keep_mask = totals >= min_total_count
    filtered = sub_counts.loc[keep_mask]
    n_filtered_out = int((~keep_mask).sum())

    # PyDESeq2 expects samples x genes
    counts_t = filtered.T.copy()
    meta_fit = meta_sub[["condition"]].copy()
    meta_fit["condition"] = pd.Categorical(
        meta_fit["condition"], categories=["vehicle", "dexamethasone"], ordered=False
    )

    inference = DefaultInference(n_cpus=6, batch_size=512, backend="loky")
    dds = DeseqDataSet(
        counts=counts_t,
        metadata=meta_fit,
        design="~condition",
        ref_level=["condition", "vehicle"],
        fit_type=fit_type,
        inference=inference,
        quiet=True,
    )
    dds.deseq2()

    ds = DeseqStats(
        dds,
        contrast=["condition", "dexamethasone", "vehicle"],
        alpha=alpha,
        cooks_filter=True,
        independent_filter=True,
        inference=inference,
        quiet=True,
    )
    ds.summary()
    res = ds.results_df.copy()
    res.index.name = "entrez_id"
    res = res.reset_index()
    res["entrez_id"] = res["entrez_id"].astype(str)

    # Record normalized mean counts per condition for transparent interpretability
    norm_counts = pd.DataFrame(
        dds.layers["normed_counts"],
        index=dds.obs_names,
        columns=dds.var_names,
    )
    veh_ids = meta_fit.index[meta_fit["condition"] == "vehicle"].tolist()
    dex_ids = meta_fit.index[meta_fit["condition"] == "dexamethasone"].tolist()
    mean_veh = norm_counts.loc[veh_ids].mean(axis=0).rename("mean_norm_count_vehicle")
    mean_dex = norm_counts.loc[dex_ids].mean(axis=0).rename("mean_norm_count_dex")
    res["mean_norm_count_vehicle"] = res["entrez_id"].map(mean_veh)
    res["mean_norm_count_dex"] = res["entrez_id"].map(mean_dex)
    res["raw_total_count"] = res["entrez_id"].map(totals.astype(int))

    # Optional apeGLM-style shrinkage in PyDESeq2 (depends on coefficient naming in 0.7.0)
    shrink_ok = False
    shrink_note = "not_requested"
    if compute_shrinkage:
        try:
            design_cols = list(dds.obsm["design_matrix"].columns)
            dex_cols = [c for c in design_cols if "dexamethasone" in str(c)]
            if dex_cols:
                coeff_name = dex_cols[0]
                ds.lfc_shrink(coeff=coeff_name)
                shr_lfc = ds.results_df["log2FoldChange"].rename("log2FoldChange_shrunk")
                shr_se = ds.results_df["lfcSE"].rename("lfcSE_shrunk")
                res["log2FoldChange_shrunk"] = res["entrez_id"].map(shr_lfc)
                res["lfcSE_shrunk"] = res["entrez_id"].map(shr_se)
                shrink_ok = True
                shrink_note = f"lfc_shrink_ok:{coeff_name}"
            else:
                shrink_note = f"no_dex_coeff_in:{design_cols}"
        except Exception as exc:
            shrink_note = f"lfc_shrink_failed:{type(exc).__name__}:{exc}"
            logger.warning("lfc_shrink skipped (%s)", shrink_note)

    if "log2FoldChange_shrunk" not in res.columns:
        res["log2FoldChange_shrunk"] = np.nan
        res["lfcSE_shrunk"] = np.nan

    # Uncertainty intervals: Wald normal 95% CI (standard DESeq2 output) + cautious t(df=2) interval note
    res["ci95_low_wald"] = res["log2FoldChange"] - 1.959964 * res["lfcSE"]
    res["ci95_high_wald"] = res["log2FoldChange"] + 1.959964 * res["lfcSE"]
    t_crit_df2 = float(stats.t.ppf(0.975, df=2))
    res["ci95_low_t_df2"] = res["log2FoldChange"] - t_crit_df2 * res["lfcSE"]
    res["ci95_high_t_df2"] = res["log2FoldChange"] + t_crit_df2 * res["lfcSE"]

    run_meta = {
        "min_total_count": min_total_count,
        "fit_type": fit_type,
        "alpha": alpha,
        "n_genes_tested": int(len(res)),
        "n_genes_filtered_out": n_filtered_out,
        "n_sig_padj_0_05": int((res["padj"] < 0.05).sum()),
        "n_sig_padj_0_05_abs_lfc_ge_1": int(((res["padj"] < 0.05) & (res["log2FoldChange"].abs() >= 1.0)).sum()),
        "n_up_padj_0_05": int(((res["padj"] < 0.05) & (res["log2FoldChange"] > 0)).sum()),
        "n_down_padj_0_05": int(((res["padj"] < 0.05) & (res["log2FoldChange"] < 0)).sum()),
        "shrinkage_succeeded": shrink_ok,
        "shrinkage_note": shrink_note,
        "size_factors": {str(k): round(float(v), 5) for k, v in zip(dds.obs_names, dds.obs["size_factors"])},
        "n_treated": len(dex_ids),
        "n_control": len(veh_ids),
        "replicate_warning": "n=2 treated vs n=2 control; low statistical power and sensitive dispersion estimates.",
    }
    return res, run_meta


def _label_de_row(row: pd.Series | None) -> str:
    if row is None:
        return "LOW_COUNT_FILTERED"
    padj = row.get("padj")
    lfc = row.get("log2FoldChange")
    if pd.isna(padj) or pd.isna(lfc):
        return "INSUFFICIENT_EVIDENCE"
    if float(padj) < 0.05:
        return "RNA_UP" if float(lfc) > 0 else "RNA_DOWN"
    return "RNA_NO_SIGNIFICANT_CHANGE"


def _jaccard(a: set[str], b: set[str]) -> float:
    if not a and not b:
        return 1.0
    if not a or not b:
        return 0.0
    return round(len(a & b) / len(a | b), 4)


def run_stage_b(paths: Phase27Paths = DEFAULT_PATHS) -> dict[str, Any]:
    """Execute Stage B PyDESeq2 DE and sensitivity checks separately per GSE214319 cell line."""
    paths.ensure_dirs()
    logger = setup_logger("phase27.stage_b", paths.logs_dir / "stage_b.log")
    logger.info("Starting Stage B: Per-cell-line PyDESeq2 DE on GSE214319 NCBI raw counts")

    counts_df = pd.read_parquet(paths.processed_dir / "gse214319_raw_counts.parquet")
    counts_df.index = counts_df.index.astype(str)
    meta_df = pd.read_csv(paths.processed_dir / "gse214319_sample_metadata.csv")
    gene_map_df = pd.read_csv(paths.processed_dir / "gse214319_gene_mapping.csv", dtype={"entrez_id": str})
    tpm_df = pd.read_parquet(paths.processed_dir / "gse214319_tpm.parquet")
    tpm_df.index = tpm_df.index.astype(str)

    gmap_cols = ["entrez_id", "hgnc_symbol", "ensembl_id", "type_of_gene", "chromosome", "description"]

    de_by_line: dict[str, pd.DataFrame] = {}
    run_metas: dict[str, Any] = {}
    sensitivity_rows: list[dict[str, Any]] = []
    antigen_rows: list[dict[str, Any]] = []
    output_files = []

    for line in CELL_LINES:
        logger.info("Fitting PyDESeq2 for %s (dexamethasone n=2 vs vehicle n=2)", line)
        sub_meta = meta_df[meta_df["sample_group"] == line].set_index("gsm_id")
        prim_res, prim_meta = _run_single_deseq2(
            counts_df,
            sub_meta,
            min_total_count=PRIMARY_MIN_TOTAL,
            fit_type=PRIMARY_FIT_TYPE,
            alpha=PRIMARY_ALPHA,
            compute_shrinkage=True,
            logger=logger,
        )
        prim_full = prim_res.merge(gene_map_df[gmap_cols], on="entrez_id", how="left")
        prim_full["cell_line"] = line
        prim_full["modality"] = "rnaseq_gpl24676_ncbi_raw_counts_pydeseq2"
        prim_full["n_treated"] = prim_meta["n_treated"]
        prim_full["n_control"] = prim_meta["n_control"]
        prim_full["surface_protein_status"] = "NOT_MEASURED"
        prim_full = prim_full.sort_values(["padj", "pvalue", "entrez_id"], na_position="last").reset_index(drop=True)

        safe_line = line.lower().replace("-", "_")
        out_csv = paths.reports_dir / f"stage_b_gse214319_{safe_line}_deseq2_full.csv"
        prim_full.to_csv(out_csv, index=False)
        output_files.append(out_csv)
        de_by_line[line] = prim_full
        run_metas[line] = {"primary": prim_meta, "sensitivity": {}}

        prim_sig = set(prim_full.loc[prim_full["padj"] < 0.05, "entrez_id"])
        prim_lfc_map = prim_full.set_index("entrez_id")["log2FoldChange"]

        # Sensitivity configs
        sens_cfgs = [
            ("filter_strict_20", 20, "parametric"),
            ("filter_loose_1", 1, "parametric"),
            ("disp_fit_mean", 10, "mean"),
        ]
        sens_dfs: dict[str, pd.DataFrame] = {}
        for label, min_c, ftype in sens_cfgs:
            s_res, s_meta = _run_single_deseq2(
                counts_df,
                sub_meta,
                min_total_count=min_c,
                fit_type=ftype,
                alpha=PRIMARY_ALPHA,
                compute_shrinkage=False,
                logger=logger,
            )
            sens_dfs[label] = s_res.set_index("entrez_id")
            run_metas[line]["sensitivity"][label] = s_meta

            s_sig = set(s_res.loc[s_res["padj"] < 0.05, "entrez_id"])
            shared = sorted(set(prim_lfc_map.index) & set(sens_dfs[label].index))
            x = prim_lfc_map.loc[shared].to_numpy(dtype=np.float64)
            y = sens_dfs[label].loc[shared, "log2FoldChange"].to_numpy(dtype=np.float64)
            ok = np.isfinite(x) & np.isfinite(y)
            rho = float(stats.spearmanr(x[ok], y[ok]).statistic) if ok.sum() > 2 else float("nan")
            sensitivity_rows.append(
                {
                    "cell_line": line,
                    "sensitivity_setting": label,
                    "min_total_count": min_c,
                    "fit_type": ftype,
                    "n_genes_tested_primary": prim_meta["n_genes_tested"],
                    "n_genes_tested_sensitivity": s_meta["n_genes_tested"],
                    "n_sig_primary_padj005": prim_meta["n_sig_padj_0_05"],
                    "n_sig_sensitivity_padj005": s_meta["n_sig_padj_0_05"],
                    "shared_genes_lfc": int(ok.sum()),
                    "spearman_rho_lfc_vs_primary": round(rho, 6),
                    "jaccard_sig_padj005_vs_primary": _jaccard(prim_sig, s_sig),
                }
            )

        # Extract 5-antigen panel explicitly (never silently omit low-count antigens)
        for sym in TARGET_ANTIGENS:
            g_hits = gene_map_df[gene_map_df["hgnc_symbol"].fillna("").str.upper() == sym]
            if g_hits.empty:
                antigen_rows.append(
                    {
                        "cell_line": line,
                        "target_antigen": sym,
                        "target_antigen_display": TARGET_DISPLAY_MAP[sym],
                        "entrez_id": None,
                        "ensembl_id": None,
                        "evidence_label": "NOT_MEASURED",
                        "surface_protein_status": "NOT_MEASURED",
                    }
                )
                continue
            eid = str(g_hits.iloc[0]["entrez_id"])
            p_match = prim_full[prim_full["entrez_id"] == eid]
            prow = p_match.iloc[0] if not p_match.empty else None
            row_out: dict[str, Any] = {
                "cell_line": line,
                "target_antigen": sym,
                "target_antigen_display": TARGET_DISPLAY_MAP[sym],
                "entrez_id": eid,
                "ensembl_id": g_hits.iloc[0]["ensembl_id"],
                "n_treated": 2,
                "n_control": 2,
                "raw_total_count": int(counts_df.loc[eid, sub_meta.index].sum()) if eid in counts_df.index else 0,
                "baseMean": float(prow["baseMean"]) if prow is not None else np.nan,
                "mean_norm_count_vehicle": float(prow["mean_norm_count_vehicle"]) if prow is not None else np.nan,
                "mean_norm_count_dex": float(prow["mean_norm_count_dex"]) if prow is not None else np.nan,
                "log2FoldChange": float(prow["log2FoldChange"]) if prow is not None else np.nan,
                "log2FoldChange_shrunk": float(prow["log2FoldChange_shrunk"]) if prow is not None else np.nan,
                "lfcSE": float(prow["lfcSE"]) if prow is not None else np.nan,
                "stat": float(prow["stat"]) if prow is not None else np.nan,
                "ci95_low_wald": float(prow["ci95_low_wald"]) if prow is not None else np.nan,
                "ci95_high_wald": float(prow["ci95_high_wald"]) if prow is not None else np.nan,
                "ci95_low_t_df2": float(prow["ci95_low_t_df2"]) if prow is not None else np.nan,
                "ci95_high_t_df2": float(prow["ci95_high_t_df2"]) if prow is not None else np.nan,
                "pvalue": float(prow["pvalue"]) if prow is not None else np.nan,
                "padj": float(prow["padj"]) if prow is not None else np.nan,
                "evidence_label": _label_de_row(prow),
                "modality": "rnaseq_gpl24676_ncbi_raw_counts_pydeseq2",
                "surface_protein_status": "NOT_MEASURED",
                "replicate_uncertainty_note": "n=2 vs n=2 exploratory only; Wald p/CI assumes large-sample asymptotics.",
            }
            for slabel in ("filter_strict_20", "filter_loose_1", "disp_fit_mean"):
                sdf = sens_dfs[slabel]
                if eid in sdf.index:
                    row_out[f"lfc_{slabel}"] = float(sdf.loc[eid, "log2FoldChange"])
                    row_out[f"padj_{slabel}"] = float(sdf.loc[eid, "padj"]) if pd.notna(sdf.loc[eid, "padj"]) else np.nan
                else:
                    row_out[f"lfc_{slabel}"] = np.nan
                    row_out[f"padj_{slabel}"] = np.nan
            antigen_rows.append(row_out)

    antigen_df = pd.DataFrame(antigen_rows)
    sens_df = pd.DataFrame(sensitivity_rows)

    # Healthy donor BM B-cell baseline TPM summary (untreated GPL20301 reference only; NO drug contrast)
    healthy_meta = meta_df[
        (meta_df["sample_class"] == "healthy_donor_bm_b_cell")
        & (meta_df["gsm_id"].isin(tpm_df.columns))
    ]
    healthy_rows: list[dict[str, Any]] = []
    for sym in TARGET_ANTIGENS:
        g_hits = gene_map_df[gene_map_df["hgnc_symbol"].fillna("").str.upper() == sym]
        if g_hits.empty:
            continue
        eid = str(g_hits.iloc[0]["entrez_id"])
        for grp in sorted(healthy_meta["sample_group"].unique()):
            gsms = healthy_meta[healthy_meta["sample_group"] == grp]["gsm_id"].tolist()
            vals = tpm_df.loc[eid, gsms].to_numpy(dtype=np.float64)
            healthy_rows.append(
                {
                    "population": grp,
                    "platform_id": "GPL20301",
                    "target_antigen": sym,
                    "n_donors": len(gsms),
                    "mean_tpm": round(float(np.mean(vals)), 4),
                    "sd_tpm": round(float(np.std(vals, ddof=1)), 4) if len(vals) > 1 else np.nan,
                    "min_tpm": round(float(np.min(vals)), 4),
                    "max_tpm": round(float(np.max(vals)), 4),
                    "treatment_status": "untreated_reference_no_drug_contrast",
                }
            )
    healthy_df = pd.DataFrame(healthy_rows)

    antigen_csv = paths.reports_dir / "stage_b_gse214319_target_antigens_deseq2.csv"
    sens_csv = paths.reports_dir / "stage_b_gse214319_sensitivity.csv"
    healthy_csv = paths.reports_dir / "stage_b_gse214319_healthy_bm_baseline_tpm.csv"
    antigen_df.to_csv(antigen_csv, index=False)
    sens_df.to_csv(sens_csv, index=False)
    healthy_df.to_csv(healthy_csv, index=False)
    output_files.extend([antigen_csv, sens_csv, healthy_csv])

    validation = validate_stage_b_outputs(de_by_line, antigen_df)
    if not validation["valid"]:
        raise ValueError(f"Stage B validation failed: {validation['errors']}")

    summary = {
        "stage": "stage_b",
        "completed_utc": utc_now_iso(),
        "validation": validation,
        "models": run_metas,
        "outputs": [file_provenance_entry(p, paths.root) for p in output_files],
    }
    write_json_atomic(paths.reports_dir / "stage_b_summary.json", summary)
    logger.info("Stage B complete: %d cell lines, %d target-antigen rows.", len(de_by_line), len(antigen_df))
    return summary
