"""Streaming/chunked DepMap 24Q4 absolute copy-number & alteration analysis (no 1.33 GB memory bloat)."""

from __future__ import annotations

from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from config.settings import AppSettings, get_settings
from src.data.depmap_downloader import DEPMAP_24Q4_FIGSHARE_ID, download_figshare_release
from src.data.download_manager import DownloadManager

TARGET_GENES_20 = [
    "CD19", "CD22", "CD79A", "CD72", "MS4A1", "CD276",
    "PAX5", "EBF1", "ZNF143", "NUDT21", "SRSF3", "SPPL3", "CD81",
    "BTK", "SYK", "EZH2", "RHOA", "CUL1", "TCF3", "IKZF1",
]
ANTIGENS_SET = {"CD19", "CD22", "CD79A", "CD72", "MS4A1", "CD276"}


def _stream_selected_cn_columns(
    cn_csv_path: Path,
    target_genes: list[str],
    chunksize: int = 250,
) -> tuple[pd.DataFrame, list[str]]:
    """Read only index column + matched target gene columns from DepMap CN CSV in small chunks."""
    header = pd.read_csv(cn_csv_path, nrows=0).columns.tolist()
    id_col = header[0]
    col_by_gene: dict[str, str] = {}
    upper_targets = {g.upper() for g in target_genes}
    for col in header[1:]:
        sym = str(col).split(" ", 1)[0].strip().upper()
        if sym in upper_targets and sym not in col_by_gene:
            col_by_gene[sym] = col

    use_cols = [id_col] + [col_by_gene[g] for g in target_genes if g in col_by_gene]
    chunks: list[pd.DataFrame] = []
    for chunk in pd.read_csv(cn_csv_path, usecols=use_cols, chunksize=chunksize, low_memory=False):
        chunk = chunk.rename(columns={id_col: "ModelID"})
        rename_map = {col_by_gene[g]: g for g in col_by_gene}
        chunk = chunk.rename(columns=rename_map)
        chunks.append(chunk)

    df = pd.concat(chunks, ignore_index=True) if chunks else pd.DataFrame(columns=["ModelID"])
    missing = [g for g in target_genes if g not in col_by_gene]
    return df, missing


def run_depmap_copy_number_analysis(
    *,
    settings: AppSettings | None = None,
    cn_csv_path: Path | None = None,
    allow_download: bool = True,
    max_file_size_mb: float = 550.0,
) -> dict[str, Any]:
    """Acquire OmicsAbsoluteCNGene.csv (227.75 MB <= 550 MB limit) and correlate CN with RNA + mutations."""
    cfg = settings or get_settings()
    p5_dir = cfg.reports_dir / "phase5"
    proc_gen_dir = cfg.processed_data_dir / "genetics" / "DEPMAP_24Q4_CN"
    p5_dir.mkdir(parents=True, exist_ok=True)
    proc_gen_dir.mkdir(parents=True, exist_ok=True)

    raw_cn_dir = cfg.raw_data_dir / "depmap_24q4"
    abs_cn_p = cn_csv_path or (raw_cn_dir / "OmicsAbsoluteCNGene.csv")
    download_note = "Pre-cached local file used."

    if not abs_cn_p.exists() or abs_cn_p.stat().st_size == 0:
        if not allow_download:
            raise FileNotFoundError(f"Missing {abs_cn_p} and allow_download=False.")
        dm = DownloadManager(settings=cfg, max_file_size_mb=max_file_size_mb)
        dl_res = download_figshare_release(
            dataset_accession="DEPMAP_24Q4_PUBLIC",
            article_id=DEPMAP_24Q4_FIGSHARE_ID,
            target_filenames=["OmicsAbsoluteCNGene.csv"],
            subfolder="depmap_24q4",
            download_manager=dm,
            settings=cfg,
        )
        rec = dl_res["download_records"][0]
        download_note = f"Downloaded OmicsAbsoluteCNGene.csv ({rec.status}, {rec.size_bytes} bytes)"
        if not abs_cn_p.exists():
            raise RuntimeError(f"Failed to acquire OmicsAbsoluteCNGene.csv: {rec.error_message}")

    model_p = raw_cn_dir / "Model.csv"
    expr_p = cfg.processed_data_dir / "expression" / "DEPMAP_24Q4_PUBLIC" / "normalized_expression.parquet"
    meta_p = cfg.processed_data_dir / "expression" / "DEPMAP_24Q4_PUBLIC" / "sample_metadata.csv"
    mut_p = raw_cn_dir / "OmicsSomaticMutationsMatrixDamaging.csv"

    cn_df, missing_cn_genes = _stream_selected_cn_columns(abs_cn_p, TARGET_GENES_20)
    cn_df["ModelID"] = cn_df["ModelID"].astype(str)
    cn_df.to_parquet(proc_gen_dir / "depmap_20gene_absolute_cn.parquet", index=False)

    # Identify lymphoid & B-ALL cell-line subsets using Model.csv
    if model_p.exists():
        mdf = pd.read_csv(model_p, low_memory=False)
        mdf["ModelID"] = mdf["ModelID"].astype(str)
        merged_meta = mdf[["ModelID", "CellLineName", "StrippedCellLineName", "OncotreeLineage", "OncotreePrimaryDisease", "OncotreeSubtype"]].merge(
            cn_df, on="ModelID", how="inner"
        )
    else:
        merged_meta = cn_df.copy()
        merged_meta["OncotreeLineage"] = "Unknown"
        merged_meta["OncotreePrimaryDisease"] = "Unknown"
        merged_meta["OncotreeSubtype"] = "Unknown"

    lymph_mask = merged_meta["OncotreeLineage"].astype(str).str.lower() == "lymphoid"
    ball_mask = merged_meta["OncotreePrimaryDisease"].astype(str).str.contains("B-Lymphoblastic|B-Cell Acute", case=False, na=False) | (
        merged_meta["OncotreeSubtype"].astype(str).str.contains("B-Lymphoblastic|B-ALL", case=False, na=False)
    )
    lymph_cn = merged_meta[lymph_mask].copy()
    ball_cn = merged_meta[ball_mask].copy()

    # Load matching DepMap normalized RNA for CN-to-Expression concordance
    expr_sub = pd.DataFrame()
    if expr_p.exists():
        ep = pd.read_parquet(expr_p)
        keep_g = [g for g in TARGET_GENES_20 if g in ep.index]
        if keep_g:
            expr_sub = ep.loc[keep_g].T
            expr_sub.index = expr_sub.index.astype(str)

    # Load damaging mutations for key genes
    mut_counts_lymph: dict[str, int] = {}
    mut_counts_ball: dict[str, int] = {}
    if mut_p.exists():
        mh = pd.read_csv(mut_p, nrows=0).columns.tolist()
        m_id = mh[0]
        m_cols = {g: next((c for c in mh[1:] if str(c).split(" ", 1)[0].upper() == g), None) for g in TARGET_GENES_20}
        valid_mc = [m_id] + [c for c in m_cols.values() if c is not None]
        if len(valid_mc) > 1:
            mut_raw = pd.read_csv(mut_p, usecols=valid_mc, low_memory=False).rename(columns={m_id: "ModelID"})
            mut_raw["ModelID"] = mut_raw["ModelID"].astype(str)
            lymph_ids = set(lymph_cn["ModelID"].tolist())
            ball_ids = set(ball_cn["ModelID"].tolist())
            for g, col in m_cols.items():
                if not col:
                    continue
                vals = pd.to_numeric(mut_raw[col], errors="coerce").fillna(0.0)
                mut_counts_lymph[g] = int((vals.gt(0) & mut_raw["ModelID"].isin(lymph_ids)).sum())
                mut_counts_ball[g] = int((vals.gt(0) & mut_raw["ModelID"].isin(ball_ids)).sum())

    summary_rows: list[dict[str, Any]] = []
    alt_rows: list[dict[str, Any]] = []

    for gene in TARGET_GENES_20:
        in_cn = gene in cn_df.columns
        all_vals = pd.to_numeric(merged_meta[gene], errors="coerce").dropna() if in_cn else pd.Series(dtype=float)
        lym_vals = pd.to_numeric(lymph_cn[gene], errors="coerce").dropna() if in_cn else pd.Series(dtype=float)
        bal_vals = pd.to_numeric(ball_cn[gene], errors="coerce").dropna() if in_cn else pd.Series(dtype=float)

        deep_del_all = int((all_vals < 0.5).sum()) if len(all_vals) else None
        het_loss_all = int(((all_vals >= 0.5) & (all_vals < 1.5)).sum()) if len(all_vals) else None
        deep_del_lym = int((lym_vals < 0.5).sum()) if len(lym_vals) else None
        het_loss_lym = int(((lym_vals >= 0.5) & (lym_vals < 1.5)).sum()) if len(lym_vals) else None
        deep_del_ball = int((bal_vals < 0.5).sum()) if len(bal_vals) else None
        het_loss_ball = int(((bal_vals >= 0.5) & (bal_vals < 1.5)).sum()) if len(bal_vals) else None
        amp_lym = int((lym_vals > 2.5).sum()) if len(lym_vals) else None

        # Compare CN vs RNA across Lymphoid lines (only if both exist)
        cn_rna_rho = float("nan")
        cn_rna_p = float("nan")
        n_matched_cn_rna = 0
        mean_rna_loss = float("nan")
        mean_rna_neutral_plus = float("nan")
        if in_cn and not expr_sub.empty and gene in expr_sub.columns:
            lym_indexed = lymph_cn.set_index("ModelID")[gene]
            common_ids = sorted(set(lym_indexed.index) & set(expr_sub.index))
            if len(common_ids) >= 5:
                sub_cn = pd.to_numeric(lym_indexed.loc[common_ids], errors="coerce")
                sub_ex = pd.to_numeric(expr_sub.loc[common_ids, gene], errors="coerce")
                mask_ok = sub_cn.notna() & sub_ex.notna()
                if int(mask_ok.sum()) >= 5:
                    n_matched_cn_rna = int(mask_ok.sum())
                    r, p = spearmanr(sub_cn[mask_ok], sub_ex[mask_ok])
                    cn_rna_rho = float(r) if np.isfinite(r) else float("nan")
                    cn_rna_p = float(p) if np.isfinite(p) else float("nan")
                    loss_m = mask_ok & (sub_cn < 1.5)
                    neut_m = mask_ok & (sub_cn >= 1.5)
                    if loss_m.any():
                        mean_rna_loss = float(sub_ex[loss_m].mean())
                    if neut_m.any():
                        mean_rna_neutral_plus = float(sub_ex[neut_m].mean())

        if not in_cn:
            interp = "MISSING_IN_OMICS_ABSOLUTE_CN_GENE (likely chrX / sex-chromosome ploidy omission; do NOT infer absence)"
        elif deep_del_lym and deep_del_lym > 0:
            interp = f"Focal/deep deletion observed in {deep_del_lym} lymphoid lines; CNV loss reduces reversibility in deleted clones"
        elif het_loss_lym and het_loss_lym > 0:
            interp = f"Heterozygous loss (CN<1.5) in {het_loss_lym} lymphoid ({het_loss_ball} B-ALL) lines; diploid CD19 transcriptional targeting still feasible in CN>=2 models"
        else:
            interp = "Intact diploid/gained copy number across lymphoid models; supports non-deletion transcriptional/post-translational regulation"

        summary_rows.append(
            {
                "gene_symbol": gene,
                "is_target_antigen": gene in ANTIGENS_SET,
                "cn_measured_in_depmap_abs": in_cn,
                "n_all_lines": int(len(all_vals)),
                "n_lymphoid_lines": int(len(lym_vals)),
                "n_b_all_lines": int(len(bal_vals)),
                "lymphoid_median_abs_cn": round(float(lym_vals.median()), 3) if len(lym_vals) else float("nan"),
                "b_all_median_abs_cn": round(float(bal_vals.median()), 3) if len(bal_vals) else float("nan"),
                "lymphoid_deep_del_lt_0_5": deep_del_lym,
                "lymphoid_het_loss_lt_1_5": het_loss_lym,
                "lymphoid_gain_gt_2_5": amp_lym,
                "b_all_deep_del_lt_0_5": deep_del_ball,
                "b_all_het_loss_lt_1_5": het_loss_ball,
                "lymphoid_damaging_mutations": mut_counts_lymph.get(gene),
                "b_all_damaging_mutations": mut_counts_ball.get(gene),
                "n_matched_lymphoid_cn_rna": n_matched_cn_rna,
                "lymphoid_cn_vs_rna_spearman_r": round(cn_rna_rho, 4) if np.isfinite(cn_rna_rho) else float("nan"),
                "lymphoid_cn_vs_rna_p": cn_rna_p,
                "mean_rna_when_cn_lt_1_5": round(mean_rna_loss, 4) if np.isfinite(mean_rna_loss) else float("nan"),
                "mean_rna_when_cn_ge_1_5": round(mean_rna_neutral_plus, 4) if np.isfinite(mean_rna_neutral_plus) else float("nan"),
                "scientific_interpretation": interp,
            }
        )

        if gene in ANTIGENS_SET or gene in {"PAX5", "IKZF1", "EBF1"}:
            # Record individual B-ALL or Lymphoid lines carrying loss/damaging alteration
            if in_cn:
                sub_lost = lymph_cn[pd.to_numeric(lymph_cn[gene], errors="coerce") < 1.5]
                for _, lr in sub_lost.iterrows():
                    alt_rows.append(
                        {
                            "ModelID": lr["ModelID"],
                            "cell_line_name": lr.get("CellLineName", lr["ModelID"]),
                            "oncotree_subtype": lr.get("OncotreeSubtype", ""),
                            "gene_symbol": gene,
                            "absolute_cn": float(lr[gene]),
                            "alteration_class": "DEEP_DELETION_LT_0_5" if float(lr[gene]) < 0.5 else "HET_LOSS_LT_1_5",
                            "rna_log2_tpm1": float(expr_sub.loc[lr["ModelID"], gene]) if (not expr_sub.empty and lr["ModelID"] in expr_sub.index and gene in expr_sub.columns) else float("nan"),
                        }
                    )

    sum_df = pd.DataFrame(summary_rows)
    alt_df = pd.DataFrame(alt_rows)
    sum_csv = p5_dir / "phase5_copy_number_summary.csv"
    alt_csv = p5_dir / "phase5_antigen_genetic_alterations.csv"
    sum_df.to_csv(sum_csv, index=False)
    alt_df.to_csv(alt_csv, index=False)

    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    md_lines = [
        "# Phase 5 DepMap 24Q4 Copy-Number & Genetic Alteration Report",
        "",
        f"- **Generated UTC:** {now_utc}",
        f"- **Source File Used:** `OmicsAbsoluteCNGene.csv` (227.75 MB Figshare release `10.25452/figshare.plus.27993248.v1`; chunked streaming reader extracted `{len(TARGET_GENES_20) - len(missing_cn_genes)}/{len(TARGET_GENES_20)}` targets without loading the 1.33 GB `OmicsCNGene.csv` matrix).",
        f"- **Missing from Absolute CN Matrix:** `{', '.join(missing_cn_genes) if missing_cn_genes else 'None'}`.",
        f"- **Cohort Counts:** Lymphoid lines matched = `{len(lymph_cn)}`; B-ALL subset = `{len(ball_cn)}`.",
        "- **Causal Caveat:** Copy-number vs expression correlation alone does NOT establish genetic causality for antigen loss; focal deletions are flagged alongside damaging mutations.",
        "",
        "## Gene-Level Copy Number vs RNA & Mutation Summary",
        "",
        "| Gene | Antigen | N Lymphoid (B-ALL) | Lymph Median CN | Deep Del (<0.5) | Het Loss (<1.5) | Lymph Mut | CN vs RNA rho | Mean RNA (Loss vs Intact) | Interpretation |",
        "| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | --- |",
    ]
    for _, r in sum_df.iterrows():
        med_s = f"{r['lymphoid_median_abs_cn']:.2f}" if np.isfinite(r["lymphoid_median_abs_cn"]) else "NA"
        rho_s = f"{r['lymphoid_cn_vs_rna_spearman_r']:+.3f}" if np.isfinite(r["lymphoid_cn_vs_rna_spearman_r"]) else "NA"
        r_pair = (
            f"{r['mean_rna_when_cn_lt_1_5']:.2f} vs {r['mean_rna_when_cn_ge_1_5']:.2f}"
            if np.isfinite(r["mean_rna_when_cn_lt_1_5"]) and np.isfinite(r["mean_rna_when_cn_ge_1_5"])
            else "NA"
        )
        md_lines.append(
            f"| `{r['gene_symbol']}` | {r['is_target_antigen']} | {r['n_lymphoid_lines']} ({r['n_b_all_lines']}) | "
            f"{med_s} | {r['lymphoid_deep_del_lt_0_5']} | {r['lymphoid_het_loss_lt_1_5']} | "
            f"{r['lymphoid_damaging_mutations']} | {rho_s} | {r_pair} | {r['scientific_interpretation']} |"
        )
    rep_md = p5_dir / "phase5_copy_number_report.md"
    rep_md.write_text("\n".join(md_lines) + "\n", encoding="utf-8")

    return {
        "summary_df": sum_df,
        "alterations_df": alt_df,
        "summary_csv": str(sum_csv),
        "alterations_csv": str(alt_csv),
        "report_md": str(rep_md),
        "download_note": download_note,
        "missing_cn_genes": missing_cn_genes,
    }
