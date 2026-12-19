"""Phase 14 multi-modal bioinformatics pipeline: RNA, AbSeq CITE-seq, ATAC-seq, CAR-T product, GTEx & ChEMBL."""

from __future__ import annotations

from datetime import datetime, timezone
import gzip
import io
import json
from pathlib import Path
import re
import tarfile
from typing import Any

import anndata
import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.stats import mannwhitneyu, spearmanr

from config.settings import AppSettings, get_settings

ANTIGENS_ALL: tuple[str, ...] = ("CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276", "GPNMB")
PRIORITY_REGULATORS: tuple[str, ...] = (
    "PAX5", "EBF1", "BTK", "ZNF143", "PRDX1", "IKZF1",
    "NUDT21", "SRSF3", "SPPL3", "CUL1", "CD81", "SYK", "EZH2", "TCF3", "RHOA", "CD79B", "SPI1", "RUNX1",
)
BCELL_ACTIVATION_GC: tuple[str, ...] = (
    "BCL6", "AICDA", "IRF4", "PRDM1", "CD86", "CD80", "CD83", "CD69", "BLK", "BLNK", "MYC", "CD38", "CD44", "MKI67",
)
CART_IMMUNE_MARKERS: tuple[str, ...] = (
    "CD3D", "CD3E", "CD4", "CD8A", "PDCD1", "LAG3", "HAVCR2", "TIGIT",
    "TCF7", "IL7R", "GZMB", "PRF1", "IFNG", "IKZF1", "PAX5", "CD19",
)
GENE_ALIASES: dict[str, str] = {
    "CD20": "MS4A1",
    "B7-H3": "CD276",
    "B7H3": "CD276",
    "IKAROS": "IKZF1",
    "E2A": "TCF3",
    "PU.1": "SPI1",
    "CPSF5": "NUDT21",
    "SRp20": "SRSF3",
}


def _utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def harmonize_gene_symbol(raw_name: str) -> str:
    sym = str(raw_name).strip().upper()
    return GENE_ALIASES.get(sym, sym)


def _bh_fdr(pvals: list[float | None]) -> list[float | None]:
    valid = [(i, float(p)) for i, p in enumerate(pvals) if p is not None and np.isfinite(p)]
    out: list[float | None] = [None] * len(pvals)
    if not valid:
        return out
    valid.sort(key=lambda x: x[1])
    m = len(valid)
    prev = 1.0
    for rank in range(m - 1, -1, -1):
        idx, p = valid[rank]
        q = min(prev, p * m / (rank + 1))
        out[idx] = round(float(q), 6)
        prev = q
    return out


def _cliffs_delta(a: np.ndarray, b: np.ndarray) -> float | None:
    if len(a) == 0 or len(b) == 0:
        return None
    # Subsample deterministically if huge to keep CPU runtime < 1s
    rng = np.random.default_rng(42)
    xa = a if len(a) <= 400 else rng.choice(a, 400, replace=False)
    xb = b if len(b) <= 400 else rng.choice(b, 400, replace=False)
    diff = xa[:, None] - xb[None, :]
    gt = float(np.sum(diff > 0))
    lt = float(np.sum(diff < 0))
    return round((gt - lt) / float(len(xa) * len(xb)), 4)


def _log1p_cp10k(counts: np.ndarray) -> np.ndarray:
    totals = counts.sum(axis=1, keepdims=True)
    safe_tot = np.where(totals > 0, totals, 1.0)
    return np.log1p((counts / safe_tot) * 10000.0)


def _clr_normalize(mat: np.ndarray) -> np.ndarray:
    """Centered log-ratio (CLR) normalization per cell for antibody-derived tag (ADT) counts."""
    lp = np.log1p(np.maximum(mat, 0.0))
    gm = np.mean(lp, axis=1, keepdims=True)
    return lp - gm


def _parse_peak_coord(text: str) -> tuple[str, int, int] | None:
    m = re.match(r"^(chr[\w]+)[\:\-_](\d+)[\:\-_](\d+)", str(text).strip())
    if not m:
        return None
    return m.group(1), int(m.group(2)), int(m.group(3))


def analyse_gse153697_subclones(settings: AppSettings | None = None) -> dict[str, Any]:
    """Deep subclone analysis of GSE153697 (1 patient, 2,919 cells, 4 FACS/HTO populations)."""
    cfg = settings or get_settings()
    h5_path = cfg.processed_data_dir / "single_cell" / "GSE153697" / "GSE153697_processed.h5ad"
    norm_path = cfg.raw_data_dir / "geo" / "GSE153697" / "GSE153697_filtered_normalized_expression_matrix.tsv.gz"
    out_dir = cfg.processed_data_dir / "phase14"
    rep_dir = cfg.reports_dir / "phase14"
    out_dir.mkdir(parents=True, exist_ok=True)
    rep_dir.mkdir(parents=True, exist_ok=True)

    ad = anndata.read_h5ad(h5_path)
    X_raw = ad.X.toarray() if hasattr(ad.X, "toarray") else np.asarray(ad.X, dtype=np.float64)
    X_log = _log1p_cp10k(X_raw)
    var_upper = [harmonize_gene_symbol(g) for g in ad.var_names]
    gene_to_idx = {}
    for i, g in enumerate(var_upper):
        gene_to_idx.setdefault(g, i)

    # Check explicitly whether intron-retention / splice-junction features exist in normalized matrix
    intron_features_found: list[str] = []
    if norm_path.exists():
        with gzip.open(norm_path, "rt", encoding="utf-8", errors="ignore") as fh:
            header_seen = False
            for line in fh:
                if not header_seen:
                    header_seen = True
                    continue
                feat = line.split("\t", 1)[0].strip().strip('"')
                if re.search(r"CD19.*(INTRON|IVS|RETAIN|EXON|JUNC|UNSPLIC)", feat, re.IGNORECASE):
                    intron_features_found.append(feat)

    groups = ad.obs["hash.ID"].astype(str).values
    pop_counts = pd.Series(groups).value_counts().to_dict()
    panel = list(dict.fromkeys(list(ANTIGENS_ALL) + list(PRIORITY_REGULATORS) + list(BCELL_ACTIVATION_GC)))

    contrasts = [
        ("T1_CD19neg_vs_T1_CD19pos_preexisting", "T1-CD19neg", "T1-CD19pos"),
        ("T2_CD19neg_vs_T1_CD19pos_relapse_vs_pre", "T2-CD19neg", "T1-CD19pos"),
        ("T2_CD19neg_vs_T2_CD19pos_relapse_sorted", "T2-CD19neg", "T2-CD19pos"),
        ("T2_CD19neg_vs_T1_CD19neg_neg_persistence", "T2-CD19neg", "T1-CD19neg"),
    ]

    rows: list[dict[str, Any]] = []
    for cname, grp_a, grp_b in contrasts:
        ma = groups == grp_a
        mb = groups == grp_b
        pvals_raw: list[float | None] = []
        tmp_rows: list[dict[str, Any]] = []
        for g in panel:
            idx = gene_to_idx.get(g)
            if idx is None:
                continue
            va = X_log[ma, idx]
            vb = X_log[mb, idx]
            mean_a = float(np.mean(va))
            mean_b = float(np.mean(vb))
            pct_a = float(np.mean(X_raw[ma, idx] > 0) * 100.0)
            pct_b = float(np.mean(X_raw[mb, idx] > 0) * 100.0)
            lfc = (mean_a - mean_b) / np.log(2.0)  # natural log1p diff -> approx log2 scale
            try:
                _, pval = mannwhitneyu(va, vb, alternative="two-sided")
                pv = float(pval)
            except Exception:
                pv = None
            pvals_raw.append(pv)
            tmp_rows.append(
                {
                    "dataset": "GSE153697",
                    "patient_count": 1,
                    "contrast": cname,
                    "group_a": grp_a,
                    "n_cells_a": int(ma.sum()),
                    "group_b": grp_b,
                    "n_cells_b": int(mb.sum()),
                    "gene_symbol": g,
                    "is_antigen": g in ANTIGENS_ALL,
                    "mean_log1p_a": round(mean_a, 4),
                    "mean_log1p_b": round(mean_b, 4),
                    "pct_expr_a": round(pct_a, 2),
                    "pct_expr_b": round(pct_b, 2),
                    "approx_log2fc": round(float(lfc), 4),
                    "cliffs_delta": _cliffs_delta(va, vb),
                    "cell_level_mw_p": pv,
                    "evidence_caveat": "SINGLE_PATIENT_DESCRIPTIVE_ONLY (n=1 patient; cells are NOT independent patients)",
                }
            )
        fdrs = _bh_fdr(pvals_raw)
        for tr, q in zip(tmp_rows, fdrs):
            tr["cell_level_bh_fdr"] = q
            rows.append(tr)

    df = pd.DataFrame(rows)
    df.to_csv(rep_dir / "gse153697_subclone_contrasts.csv", index=False)

    # B-cell identity module score per population
    id_genes = [g for g in ("CD79A", "CD79B", "MS4A1", "CD22", "PAX5", "EBF1", "BLNK") if g in gene_to_idx]
    id_mat = X_log[:, [gene_to_idx[g] for g in id_genes]]
    bcell_score = id_mat.mean(axis=1)
    pop_summary = []
    for pop in ("T1-CD19pos", "T1-CD19neg", "T2-CD19pos", "T2-CD19neg"):
        m = groups == pop
        cd19_i = gene_to_idx.get("CD19")
        cd22_i = gene_to_idx.get("CD22")
        pop_summary.append(
            {
                "population": pop,
                "n_cells": int(m.sum()),
                "bcell_identity_score_mean": round(float(np.mean(bcell_score[m])), 4),
                "cd19_mean_log1p": round(float(np.mean(X_log[m, cd19_i])), 4) if cd19_i is not None else None,
                "cd19_pct_nonzero": round(float(np.mean(X_raw[m, cd19_i] > 0) * 100.0), 2) if cd19_i is not None else None,
                "cd22_mean_log1p": round(float(np.mean(X_log[m, cd22_i])), 4) if cd22_i is not None else None,
            }
        )

    summary = {
        "analysed_at_utc": _utc_now(),
        "accession": "GSE153697",
        "patient_count": 1,
        "sample_count": 2,
        "cell_count": int(ad.n_obs),
        "gene_count": int(ad.n_vars),
        "population_counts": pop_counts,
        "normalized_matrix_present": norm_path.exists(),
        "intron_retention_features_in_matrix": len(intron_features_found),
        "intron_retention_note": (
            "Intron-retention features detected."
            if intron_features_found
            else "NO intron-level or splice-junction features exist in GSE153697 gene-count matrices; CD19 intron retention cannot be quantified without raw FASTQ/BAM SRA reprocessing (PRJNA643723)."
        ),
        "bcell_identity_genes_used": id_genes,
        "population_summary": pop_summary,
    }
    (out_dir / "gse153697_subclone_analysis.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary


def analyse_gse176418_rna_and_atac(settings: AppSettings | None = None) -> dict[str, Any]:
    """Integrate GSE176418 SMART-seq2 scRNA + scATAC-seq in NALM-6 (0 patients; 1 cell-line experiment)."""
    cfg = settings or get_settings()
    rna_path = cfg.raw_data_dir / "geo" / "phase6" / "GSE176418_052721_countmatrix_scRNAseq.csv.gz"
    atac_path = cfg.raw_data_dir / "geo" / "phase6" / "GSE176418_052721_countmatrix_scATACseq.csv.gz"
    gtex_path = cfg.raw_data_dir / "gtex_v8" / "gtex_v8_median_tpm_panel.json"
    out_dir = cfg.processed_data_dir / "phase14"
    rep_dir = cfg.reports_dir / "phase14"
    out_dir.mkdir(parents=True, exist_ok=True)
    rep_dir.mkdir(parents=True, exist_ok=True)

    rna_df = pd.read_csv(rna_path, index_col=0)
    rna_df.index = [harmonize_gene_symbol(g) for g in rna_df.index]
    rna_df = rna_df.groupby(level=0).sum()
    cols = list(rna_df.columns)
    cart_mask = np.array(["_CART_" in c for c in cols])
    ctrl_mask = np.array(["_Tcell_" in c for c in cols])

    mat = rna_df.to_numpy(dtype=np.float64).T  # cells x genes
    log_mat = _log1p_cp10k(mat)
    gene_idx = {g: i for i, g in enumerate(rna_df.index)}
    panel = list(dict.fromkeys(list(ANTIGENS_ALL) + list(PRIORITY_REGULATORS) + list(BCELL_ACTIVATION_GC)))

    # Also compare CD19-low vs CD19-high within CAR-T-exposed NALM-6
    cd19_i = gene_idx.get("CD19")
    cd19_cart = mat[cart_mask, cd19_i] if cd19_i is not None else np.zeros(int(cart_mask.sum()))
    cart_med = float(np.median(cd19_cart)) if len(cd19_cart) else 0.0
    cart_low_idx = np.where(cart_mask)[0][cd19_cart <= cart_med]
    cart_high_idx = np.where(cart_mask)[0][cd19_cart > cart_med]

    rna_rows: list[dict[str, Any]] = []
    for g in panel:
        idx = gene_idx.get(g)
        if idx is None:
            continue
        vc = log_mat[cart_mask, idx]
        vt = log_mat[ctrl_mask, idx]
        lfc_cart = (float(np.mean(vc)) - float(np.mean(vt))) / np.log(2.0)
        lfc_cd19lo = (
            (float(np.mean(log_mat[cart_low_idx, idx])) - float(np.mean(log_mat[cart_high_idx, idx]))) / np.log(2.0)
            if len(cart_low_idx) > 0 and len(cart_high_idx) > 0
            else None
        )
        rna_rows.append(
            {
                "dataset": "GSE176418",
                "patient_count": 0,
                "modality": "SMARTseq2_scRNA",
                "gene_symbol": g,
                "program": "antigen" if g in ANTIGENS_ALL else ("activation_gc" if g in BCELL_ACTIVATION_GC else "regulator"),
                "n_cart_cells": int(cart_mask.sum()),
                "n_ctrl_cells": int(ctrl_mask.sum()),
                "mean_log1p_cart": round(float(np.mean(vc)), 4),
                "mean_log1p_ctrl": round(float(np.mean(vt)), 4),
                "approx_log2fc_cart_vs_ctrl": round(float(lfc_cart), 4),
                "approx_log2fc_cd19low_vs_high_in_cart": round(float(lfc_cd19lo), 4) if lfc_cd19lo is not None else None,
                "evidence_caveat": "CELL_LINE_MODEL_1_EXP_PER_ARM (0 patients; cell-level p-values suppressed to prevent pseudoreplication)",
            }
        )

    # Process scATAC-seq matrix dynamically
    atac_summary: dict[str, Any] = {"present": atac_path.exists()}
    atac_rows: list[dict[str, Any]] = []
    if atac_path.exists():
        atac_df = pd.read_csv(atac_path, index_col=0)
        acols = list(atac_df.columns)
        ac_cart = np.array([("CART" in c.upper()) for c in acols])
        ac_ctrl = np.array([("TCELL" in c.upper() or "CTRL" in c.upper() or "UNINF" in c.upper()) and ("CART" not in c.upper()) for c in acols])
        sample_idx = [str(x) for x in atac_df.index[:5]]
        looks_like_peaks = sum(1 for x in sample_idx if _parse_peak_coord(x) is not None) >= 2
        atac_summary.update(
            {
                "shape_features_by_cells": [int(atac_df.shape[0]), int(atac_df.shape[1])],
                "feature_format": "peak_coordinates" if looks_like_peaks else "gene_activity_or_symbol",
                "n_cart_cells_detected": int(ac_cart.sum()),
                "n_ctrl_cells_detected": int(ac_ctrl.sum()),
                "sample_features": sample_idx,
                "sample_cell_names": acols[:5],
            }
        )
        amat = atac_df.to_numpy(dtype=np.float64)
        if looks_like_peaks and gtex_path.exists():
            coords = json.loads(gtex_path.read_text(encoding="utf-8")).get("gene_coordinates") or []
            parsed = [_parse_peak_coord(x) for x in atac_df.index]
            for c in coords:
                gsym = str(c["gene_symbol"]).upper()
                chrom = str(c["chromosome"])
                tss = int(c["tss"])
                hits = [
                    i for i, pc in enumerate(parsed)
                    if pc is not None and pc[0] == chrom and not (pc[2] < tss - 25000 or pc[1] > tss + 25000)
                ]
                prom_hits = [
                    i for i, pc in enumerate(parsed)
                    if pc is not None and pc[0] == chrom and not (pc[2] < tss - 2000 or pc[1] > tss + 2000)
                ]
                val_cart = float(np.mean(amat[hits, :][:, ac_cart].sum(axis=0))) if hits and ac_cart.sum() > 0 else np.nan
                val_ctrl = float(np.mean(amat[hits, :][:, ac_ctrl].sum(axis=0))) if hits and ac_ctrl.sum() > 0 else np.nan
                atac_rows.append(
                    {
                        "gene_symbol": gsym,
                        "chromosome": chrom,
                        "tss_hg38": tss,
                        "n_peaks_cis_25kb": len(hits),
                        "n_peaks_promoter_2kb": len(prom_hits),
                        "mean_atac_cart_25kb": round(val_cart, 4) if np.isfinite(val_cart) else None,
                        "mean_atac_ctrl_25kb": round(val_ctrl, 4) if np.isfinite(val_ctrl) else None,
                        "log2fc_atac_cart_vs_ctrl": round(float(np.log2((val_cart + 1.0) / (val_ctrl + 1.0))), 4)
                        if (np.isfinite(val_cart) and np.isfinite(val_ctrl))
                        else None,
                    }
                )
        else:
            # Gene-symbol matrix
            atac_df.index = [harmonize_gene_symbol(g) for g in atac_df.index]
            atac_df = atac_df.groupby(level=0).sum()
            amat = atac_df.to_numpy(dtype=np.float64)
            ag_idx = {g: i for i, g in enumerate(atac_df.index)}
            for g in panel:
                i = ag_idx.get(g)
                if i is None:
                    continue
                vc = float(np.mean(amat[i, ac_cart])) if ac_cart.sum() > 0 else np.nan
                vt = float(np.mean(amat[i, ac_ctrl])) if ac_ctrl.sum() > 0 else np.nan
                atac_rows.append(
                    {
                        "gene_symbol": g,
                        "n_peaks_cis_25kb": 1,
                        "mean_atac_cart_25kb": round(vc, 4) if np.isfinite(vc) else None,
                        "mean_atac_ctrl_25kb": round(vt, 4) if np.isfinite(vt) else None,
                        "log2fc_atac_cart_vs_ctrl": round(float(np.log2((vc + 1.0) / (vt + 1.0))), 4)
                        if (np.isfinite(vc) and np.isfinite(vt))
                        else None,
                    }
                )

    rna_out = pd.DataFrame(rna_rows)
    atac_out = pd.DataFrame(atac_rows)
    merged = rna_out.merge(atac_out, on="gene_symbol", how="left") if not atac_out.empty else rna_out
    merged.to_csv(rep_dir / "gse176418_rna_atac_programs.csv", index=False)

    summary = {
        "analysed_at_utc": _utc_now(),
        "accession": "GSE176418",
        "patient_count": 0,
        "gsm_record_count": 973,
        "rna_cells": int(rna_df.shape[1]),
        "rna_genes": int(rna_df.shape[0]),
        "rna_cart_cells": int(cart_mask.sum()),
        "rna_ctrl_cells": int(ctrl_mask.sum()),
        "atac_summary": atac_summary,
        "note": "NALM-6 cell-line model only (0 patients; GSM=973 is single-cell count, NOT patient count).",
    }
    (out_dir / "gse176418_multimodal_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary


def analyse_gse225752_atac_and_gse225754_rna(settings: AppSettings | None = None) -> dict[str, Any]:
    """Intersect all 12 GSE225752 narrowPeak.gz ATAC files with hg38 TSS windows and join GSE225754 RNA."""
    cfg = settings or get_settings()
    np_dir = cfg.raw_data_dir / "geo" / "phase14" / "GSE225752"
    gtex_path = cfg.raw_data_dir / "gtex_v8" / "gtex_v8_median_tpm_panel.json"
    rna_p = cfg.processed_data_dir / "validation_phase5" / "gse225754_target_panel_log2.parquet"
    out_dir = cfg.processed_data_dir / "phase14"
    rep_dir = cfg.reports_dir / "phase14"
    out_dir.mkdir(parents=True, exist_ok=True)
    rep_dir.mkdir(parents=True, exist_ok=True)

    np_files = sorted(np_dir.glob("*.narrowPeak.gz"))
    coords = json.loads(gtex_path.read_text(encoding="utf-8")).get("gene_coordinates") or [] if gtex_path.exists() else []
    target_chroms = {str(c["chromosome"]) for c in coords}

    # Index coordinates per chromosome for fast intersection
    per_sample_rows: list[dict[str, Any]] = []
    for fp in np_files:
        name = fp.name
        m = re.match(r"^(GSM\d+)_([A-Za-z0-9\-]+)_IKAROS_(WT|KD)_(r\d+)", name)
        if not m:
            continue
        gsm, cline, cond, rep = m.groups()
        # Filter narrowPeak lines to relevant chromosomes cleanly
        peaks_by_chr: dict[str, list[tuple[int, int, float, float]]] = {}
        total_peaks = 0
        with gzip.open(fp, "rt", encoding="utf-8", errors="ignore") as fh:
            for ln in fh:
                parts = ln.split("\t")
                if len(parts) < 9:
                    continue
                total_peaks += 1
                ch = parts[0]
                if ch not in target_chroms:
                    continue
                peaks_by_chr.setdefault(ch, []).append((int(parts[1]), int(parts[2]), float(parts[6]), float(parts[8])))

        for c in coords:
            gsym = str(c["gene_symbol"]).upper()
            ch = str(c["chromosome"])
            tss = int(c["tss"])
            cis_sig, prom_sig, cis_n, prom_n, cis_q = 0.0, 0.0, 0, 0, 0.0
            for st, en, sig, qv in peaks_by_chr.get(ch, []):
                if en >= tss - 25000 and st <= tss + 25000:
                    cis_n += 1
                    cis_sig += sig
                    cis_q = max(cis_q, qv)
                if en >= tss - 2000 and st <= tss + 2000:
                    prom_n += 1
                    prom_sig += sig
            per_sample_rows.append(
                {
                    "gsm": gsm,
                    "cell_line": cline,
                    "condition": cond,
                    "replicate": rep,
                    "total_sample_peaks": total_peaks,
                    "gene_symbol": gsym,
                    "cis_25kb_peak_count": cis_n,
                    "cis_25kb_signal_sum": round(cis_sig, 4),
                    "cis_25kb_max_neglog10q": round(cis_q, 4),
                    "promoter_2kb_peak_count": prom_n,
                    "promoter_2kb_signal_sum": round(prom_sig, 4),
                }
            )

    peak_df = pd.DataFrame(per_sample_rows)
    peak_df.to_csv(out_dir / "gse225752_atac_peak_summary.csv", index=False)

    # Aggregate WT vs KD per cell line & overall paired log2FC across NALM6/REH/SUP-B15
    agg_rows: list[dict[str, Any]] = []
    if not peak_df.empty:
        piv = peak_df.groupby(["cell_line", "gene_symbol", "condition"], as_index=False)[
            ["cis_25kb_signal_sum", "promoter_2kb_signal_sum", "cis_25kb_peak_count", "promoter_2kb_peak_count"]
        ].mean()
        for (cline, gsym), grp in piv.groupby(["cell_line", "gene_symbol"]):
            wt = grp[grp["condition"] == "WT"]
            kd = grp[grp["condition"] == "KD"]
            if wt.empty or kd.empty:
                continue
            wc, kc = float(wt["cis_25kb_signal_sum"].iloc[0]), float(kd["cis_25kb_signal_sum"].iloc[0])
            wp, kp = float(wt["promoter_2kb_signal_sum"].iloc[0]), float(kd["promoter_2kb_signal_sum"].iloc[0])
            agg_rows.append(
                {
                    "cell_line": cline,
                    "gene_symbol": gsym,
                    "atac_wt_cis25kb_sig": round(wc, 4),
                    "atac_kd_cis25kb_sig": round(kc, 4),
                    "atac_log2fc_kd_vs_wt_cis25kb": round(float(np.log2((kc + 1.0) / (wc + 1.0))), 4),
                    "atac_wt_prom2kb_sig": round(wp, 4),
                    "atac_kd_prom2kb_sig": round(kp, 4),
                    "atac_log2fc_kd_vs_wt_prom2kb": round(float(np.log2((kp + 1.0) / (wp + 1.0))), 4),
                }
            )
    atac_agg = pd.DataFrame(agg_rows)

    # Join with GSE225754 RNA-seq log2FC per cell line
    if rna_p.exists() and not atac_agg.empty:
        rna_df = pd.read_parquet(rna_p)
        val_p = cfg.reports_dir / "phase7" / "phase7_sample_level_ball_validation.csv"
        if val_p.exists():
            vdf = pd.read_csv(val_p)
            sub = vdf[vdf["dataset_accession"] == "GSE225754"][["gene_symbol", "log2_fc_a_vs_b", "sample_level_p_value", "sample_level_adj_p_value"]].rename(
                columns={"log2_fc_a_vs_b": "rna_shIKZF1_pooled_log2fc", "sample_level_p_value": "rna_pooled_p", "sample_level_adj_p_value": "rna_pooled_fdr"}
            )
            atac_gene = atac_agg.groupby("gene_symbol", as_index=False)[
                ["atac_log2fc_kd_vs_wt_cis25kb", "atac_log2fc_kd_vs_wt_prom2kb", "atac_wt_cis25kb_sig", "atac_kd_cis25kb_sig"]
            ].mean()
            integ = atac_gene.merge(sub, on="gene_symbol", how="left")
            integ.to_csv(rep_dir / "ikaros_2025_rna_atac_integration.csv", index=False)
        else:
            atac_agg.to_csv(rep_dir / "ikaros_2025_rna_atac_integration.csv", index=False)
    else:
        atac_agg.to_csv(rep_dir / "ikaros_2025_rna_atac_integration.csv", index=False)

    return {
        "analysed_at_utc": _utc_now(),
        "narrowPeak_files_processed": len(np_files),
        "genes_intersected": len(coords),
        "cell_line_records": len(atac_agg),
    }


def analyse_mendeley_ikaros_citeseq(settings: AppSettings | None = None) -> dict[str, Any]:
    """Stream-process Mendeley x6kkjp7xyv/1 BD Rhapsody WTA + AbSeq CITE-seq cartridges."""
    cfg = settings or get_settings()
    mend_dir = cfg.raw_data_dir / "mendeley_ikaros_2025"
    out_dir = cfg.processed_data_dir / "phase14"
    rep_dir = cfg.reports_dir / "phase14"
    out_dir.mkdir(parents=True, exist_ok=True)
    rep_dir.mkdir(parents=True, exist_ok=True)

    keep_rna_genes = set(ANTIGENS_ALL) | set(PRIORITY_REGULATORS) | set(BCELL_ACTIVATION_GC) | {"CD3D", "CD8A", "CD4", "CD14"}
    all_sample_summaries: list[dict[str, Any]] = []
    concordance_rows: list[dict[str, Any]] = []
    total_singlets = 0
    cartridges_processed = 0
    abseq_cols_global: list[str] = []

    for cnum in (1, 2, 3):
        mat_p = mend_dir / f"Combined_Cartridge{cnum}_RSEC_MolsPerCell.csv"
        tag_p = mend_dir / f"Cartridge{cnum}_Sample_Tag_Calls.csv"
        if not (mat_p.exists() and tag_p.exists()):
            continue

        # Load sample tag calls (skip # metadata lines)
        tag_lines = [ln for ln in tag_p.read_text(encoding="utf-8", errors="ignore").splitlines() if not ln.startswith("#")]
        tag_df = pd.read_csv(io.StringIO("\n".join(tag_lines)))
        tag_df["Cell_Index"] = tag_df["Cell_Index"].astype(str)
        tag_map = dict(zip(tag_df["Cell_Index"], tag_df["Sample_Name"].astype(str)))

        # Read header row skipping # BD Rhapsody comment lines
        skip_rows = 0
        header_line = ""
        with mat_p.open("r", encoding="utf-8", errors="ignore") as fh:
            for ln in fh:
                if ln.startswith("#"):
                    skip_rows += 1
                else:
                    header_line = ln.strip()
                    break
        cols = [x.strip('"') for x in header_line.split(",")]
        abseq_cols = [c for c in cols[1:] if "pAbO" in c or "AbSeq" in c]
        if not abseq_cols_global and abseq_cols:
            abseq_cols_global = abseq_cols
        rna_panel_cols = [c for c in cols[1:] if (c not in abseq_cols) and (harmonize_gene_symbol(c) in keep_rna_genes)]
        rna_all_cols = [c for c in cols[1:] if c not in abseq_cols]
        usecols = [cols[0]] + abseq_cols + rna_panel_cols

        # Stream chunks to keep peak RAM < 500 MB (we compute RNA total counts via panel? Better: compute exact RNA library totals in single pass?
        # To keep streaming super fast on 450-980MB CSVs, compute AbSeq CLR across all pAbO and log1p(raw_RSEC) + store panel raw counts cleanly.)
        chunks = []
        for ch in pd.read_csv(mat_p, skiprows=skip_rows, usecols=usecols, chunksize=2000):
            ch[cols[0]] = ch[cols[0]].astype(str)
            ch["Sample_Name"] = ch[cols[0]].map(tag_map).fillna("Undetermined")
            # Drop Multiplets and Undetermined droplets cleanly
            ch = ch[~ch["Sample_Name"].isin(["Multiplet", "Undetermined"])].copy()
            if not ch.empty:
                chunks.append(ch)
        if not chunks:
            continue
        df = pd.concat(chunks, ignore_index=True)
        total_singlets += int(len(df))
        cartridges_processed += 1

        # Compute AbSeq CLR normalization separately from RNA (strict separation!)
        ab_mat = df[abseq_cols].to_numpy(dtype=np.float64) if abseq_cols else np.zeros((len(df), 0))
        ab_clr = _clr_normalize(ab_mat) if abseq_cols else ab_mat
        for j, ac in enumerate(abseq_cols):
            df[f"CLR__{ac}"] = ab_clr[:, j]

        # Identify AbSeq epitope -> HGNC gene mapping cleanly
        epitope_pairs: list[tuple[str, str]] = []
        for ac in abseq_cols:
            gene_guess = harmonize_gene_symbol(ac.split("|")[0].split(":")[0])
            if gene_guess in rna_panel_cols or any(harmonize_gene_symbol(x) == gene_guess for x in rna_panel_cols):
                rcol = next(x for x in rna_panel_cols if harmonize_gene_symbol(x) == gene_guess)
                epitope_pairs.append((gene_guess, ac))

        for sname, sdf in df.groupby("Sample_Name"):
            n_cells = int(len(sdf))
            row_base = {
                "cartridge": f"Cartridge{cnum}",
                "sample_name": sname,
                "is_healthy_bm_bridge": (sname == "BM17492"),
                "is_relapse_pair_member": sname in {"CHP105", "CHP105R", "CHP136", "CHP136R", "UP29B", "UP29BR"},
                "n_singlet_cells": n_cells,
            }
            for gene_sym, rcol in [(harmonize_gene_symbol(x), x) for x in ("CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276", "IKZF1", "PAX5", "EBF1", "BTK", "ZNF143", "NUDT21") if x in rna_panel_cols]:
                rv = sdf[rcol].to_numpy(dtype=np.float64)
                row_base[f"rna_{gene_sym}_mean_log1p"] = round(float(np.mean(np.log1p(rv))), 4)
                row_base[f"rna_{gene_sym}_pct_pos"] = round(float(np.mean(rv > 0) * 100.0), 2)
            for ac in abseq_cols:
                gs = harmonize_gene_symbol(ac.split("|")[0].split(":")[0])
                if gs in {"CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276", "CD81"}:
                    av = sdf[ac].to_numpy(dtype=np.float64)
                    cv = sdf[f"CLR__{ac}"].to_numpy(dtype=np.float64)
                    row_base[f"abseq_{gs}_mean_clr"] = round(float(np.mean(cv)), 4)
                    row_base[f"abseq_{gs}_pct_pos"] = round(float(np.mean(av > 0) * 100.0), 2)
            all_sample_summaries.append(row_base)

            # Paired single-cell RNA vs AbSeq surface protein Spearman rho (strictly per sample!)
            for gsym, ac in epitope_pairs:
                rcol = next(x for x in rna_panel_cols if harmonize_gene_symbol(x) == gsym)
                rv = np.log1p(sdf[rcol].to_numpy(dtype=np.float64))
                cv = sdf[f"CLR__{ac}"].to_numpy(dtype=np.float64)
                if np.std(rv) > 0 and np.std(cv) > 0:
                    rho, pval = spearmanr(rv, cv)
                    rho_v, p_v = round(float(rho), 4), float(pval)
                else:
                    rho_v, p_v = None, None
                # Also compute IKZF1 RNA vs surface AbSeq rho
                ik_rho = None
                if "IKZF1" in rna_panel_cols:
                    ikv = np.log1p(sdf["IKZF1"].to_numpy(dtype=np.float64))
                    if np.std(ikv) > 0 and np.std(cv) > 0:
                        ik_rho = round(float(spearmanr(ikv, cv).statistic), 4)
                concordance_rows.append(
                    {
                        "dataset": "MENDELEY_X6KKJP7XYV",
                        "cartridge": f"Cartridge{cnum}",
                        "sample_name": sname,
                        "is_healthy_bm_bridge": (sname == "BM17492"),
                        "n_singlet_cells": n_cells,
                        "gene_symbol": gsym,
                        "abseq_epitope": ac,
                        "rna_mean_log1p": round(float(np.mean(rv)), 4),
                        "rna_pct_pos": round(float(np.mean(rv > 0) * 100.0), 2),
                        "abseq_mean_clr": round(float(np.mean(cv)), 4),
                        "abseq_pct_pos": round(float(np.mean(sdf[ac].to_numpy(dtype=np.float64) > 0) * 100.0), 2),
                        "sc_rna_vs_abseq_spearman_rho": rho_v,
                        "sc_rna_vs_abseq_p": p_v,
                        "ikzf1_rna_vs_abseq_spearman_rho": ik_rho,
                        "evidence_caveat": "Single-cell paired RSEC/AbSeq within sample (n_cells != independent patients).",
                    }
                )

    sum_df = pd.DataFrame(all_sample_summaries)
    conc_df = pd.DataFrame(concordance_rows)
    sum_df.to_csv(out_dir / "mendeley_citeseq_rna_protein_summary.csv", index=False)
    conc_df.to_csv(rep_dir / "mendeley_citeseq_paired_concordance.csv", index=False)

    # Pre vs Relapse matched patient pair summary (CHP105/R, CHP136/R, UP29B/R)
    pair_rows = []
    for pre, rel in (("CHP105", "CHP105R"), ("CHP136", "CHP136R"), ("UP29B", "UP29BR")):
        sp = sum_df[sum_df["sample_name"] == pre]
        sr = sum_df[sum_df["sample_name"] == rel]
        if sp.empty or sr.empty:
            continue
        pr_entry: dict[str, Any] = {
            "patient_pair": f"{pre}_vs_{rel}",
            "n_cells_pre": int(sp["n_singlet_cells"].iloc[0]),
            "n_cells_relapse": int(sr["n_singlet_cells"].iloc[0]),
        }
        for col in ("rna_CD19_mean_log1p", "abseq_CD19_mean_clr", "rna_CD22_mean_log1p", "abseq_CD22_mean_clr", "rna_IKZF1_mean_log1p"):
            if col in sp.columns and col in sr.columns:
                vp, vr = float(sp[col].iloc[0]), float(sr[col].iloc[0])
                pr_entry[f"pre_{col}"] = vp
                pr_entry[f"rel_{col}"] = vr
                pr_entry[f"delta_{col}"] = round(vr - vp, 4)
        pair_rows.append(pr_entry)
    pd.DataFrame(pair_rows).to_csv(rep_dir / "mendeley_pre_vs_relapse_pairs.csv", index=False)

    return {
        "analysed_at_utc": _utc_now(),
        "cartridges_processed": cartridges_processed,
        "total_singlet_cells": total_singlets,
        "abseq_epitope_count": len(abseq_cols_global),
        "abseq_epitopes_sample": abseq_cols_global[:12],
        "paired_patient_count": len(pair_rows),
        "concordance_records": len(conc_df),
    }


def analyse_gse235760_cart_product(settings: AppSettings | None = None) -> dict[str, Any]:
    """Summarize GSE235760 CAR-T cell product scRNA (5 patients; strictly separate from tumor data)."""
    cfg = settings or get_settings()
    tar_p = cfg.raw_data_dir / "geo" / "phase14" / "GSE235760" / "GSE235760_RAW.tar"
    out_dir = cfg.processed_data_dir / "phase14"
    rep_dir = cfg.reports_dir / "phase14"
    out_dir.mkdir(parents=True, exist_ok=True)
    rep_dir.mkdir(parents=True, exist_ok=True)
    if not tar_p.exists():
        return {"status": "missing_tar"}

    rows: list[dict[str, Any]] = []
    with tarfile.open(tar_p, "r") as tf:
        members = {m.name: m for m in tf.getmembers() if m.isfile()}
        prefixes = sorted({n.replace("_matrix.mtx.gz", "") for n in members if n.endswith("_matrix.mtx.gz")})
        for pref in prefixes:
            f_mtx = members.get(f"{pref}_matrix.mtx.gz")
            f_feat = members.get(f"{pref}_features.tsv.gz")
            f_bc = members.get(f"{pref}_barcodes.tsv.gz")
            if not (f_mtx and f_feat and f_bc):
                continue
            mtx = mmread(gzip.GzipFile(fileobj=tf.extractfile(f_mtx))).tocsr()  # genes x cells
            feats = [ln.split("\t")[1].upper() if "\t" in ln else ln.upper() for ln in gzip.GzipFile(fileobj=tf.extractfile(f_feat)).read().decode("utf-8").splitlines()]
            f_map = {harmonize_gene_symbol(g): i for i, g in enumerate(feats)}
            n_cells = int(mtx.shape[1])
            tot_umi = np.asarray(mtx.sum(axis=0)).ravel().astype(np.float64)
            safe_tot = np.where(tot_umi > 0, tot_umi, 1.0)
            # Parse patient, timepoint, CARpos/CARneg
            m = re.match(r"^(GSM\d+)_(patient\d+)_([A-Za-z]+)(CARTpos|CARTneg)", pref)
            gsm, pat, tp, car_arm = m.groups() if m else (pref, "unknown", "unknown", "unknown")
            row = {
                "dataset": "GSE235760",
                "dataset_role": "secondary_cart_product_immune",
                "gsm": gsm,
                "patient_id": pat,
                "timepoint": tp,
                "car_status": car_arm,
                "n_cells": n_cells,
                "mean_umi_per_cell": round(float(np.mean(tot_umi)), 1),
            }
            for mk in CART_IMMUNE_MARKERS:
                idx = f_map.get(mk)
                if idx is not None:
                    vals = mtx.getrow(idx).toarray().ravel().astype(np.float64)
                    row[f"{mk}_log1p_cp10k"] = round(float(np.mean(np.log1p((vals / safe_tot) * 10000.0))), 4)
            rows.append(row)

    df = pd.DataFrame(rows)
    df.to_csv(out_dir / "gse235760_cart_product_summary.csv", index=False)
    df.to_csv(rep_dir / "gse235760_cart_product_immune_context.csv", index=False)
    return {
        "analysed_at_utc": _utc_now(),
        "dataset_role": "secondary_cart_product_immune",
        "libraries_processed": len(df),
        "patient_count": int(df["patient_id"].nunique()) if not df.empty else 0,
        "total_cells": int(df["n_cells"].sum()) if not df.empty else 0,
    }


def process_gtex_and_chembl_summaries(settings: AppSettings | None = None) -> dict[str, Any]:
    """Flatten live GTEx v8 median TPM and ChEMBL mechanism-of-action JSON caches to CSVs."""
    cfg = settings or get_settings()
    out_dir = cfg.processed_data_dir / "phase14"
    rep_dir = cfg.reports_dir / "phase14"
    out_dir.mkdir(parents=True, exist_ok=True)
    rep_dir.mkdir(parents=True, exist_ok=True)

    gtex_p = cfg.raw_data_dir / "gtex_v8" / "gtex_v8_median_tpm_panel.json"
    gtex_sum_rows = []
    if gtex_p.exists():
        gd = json.loads(gtex_p.read_text(encoding="utf-8"))
        gdf = pd.DataFrame(gd.get("median_tpm_records") or [])
        if not gdf.empty:
            gdf.to_csv(out_dir / "gtex_v8_median_tpm.csv", index=False)
            lymph_tissues = {"Whole_Blood", "Spleen", "Cells_EBV-transformed_lymphocytes"}
            for gsym, grp in gdf.groupby("gene_symbol"):
                non_l = grp[~grp["tissue_site_detail_id"].isin(lymph_tissues)]
                top_row = non_l.sort_values("median_tpm", ascending=False).iloc[0]
                gtex_sum_rows.append(
                    {
                        "gene_symbol": gsym,
                        "gtex_tissues_total": int(len(grp)),
                        "gtex_non_lymphoid_ge_1_tpm": int((non_l["median_tpm"] >= 1.0).sum()),
                        "gtex_non_lymphoid_ge_10_tpm": int((non_l["median_tpm"] >= 10.0).sum()),
                        "gtex_max_non_lymphoid_tpm": round(float(top_row["median_tpm"]), 3),
                        "gtex_top_non_lymphoid_tissue": str(top_row["tissue_site_detail_id"]),
                        "gtex_whole_blood_tpm": round(float(grp[grp["tissue_site_detail_id"] == "Whole_Blood"]["median_tpm"].mean()), 3)
                        if "Whole_Blood" in set(grp["tissue_site_detail_id"]) else None,
                    }
                )
        pd.DataFrame(gtex_sum_rows).to_csv(out_dir / "gtex_v8_safety_summary.csv", index=False)
        pd.DataFrame(gtex_sum_rows).to_csv(rep_dir / "gtex_v8_safety_summary.csv", index=False)

    chem_p = cfg.raw_data_dir / "chembl" / "chembl_phase14_drugs.json"
    chem_rows = []
    if chem_p.exists():
        cd = json.loads(chem_p.read_text(encoding="utf-8"))
        for dr in cd.get("drugs") or []:
            mechs = dr.get("mechanisms") or []
            if not mechs:
                chem_rows.append(
                    {
                        "query_name": dr.get("query_name"),
                        "chembl_id": dr.get("chembl_id"),
                        "pref_name": dr.get("pref_name"),
                        "max_phase": dr.get("max_phase"),
                        "canonical_smiles": dr.get("canonical_smiles"),
                        "action_type": None,
                        "mechanism_of_action": None,
                        "target_chembl_id": None,
                        "target_gene_symbols": "",
                        "direct_interaction": None,
                    }
                )
            for mc in mechs:
                chem_rows.append(
                    {
                        "query_name": dr.get("query_name"),
                        "chembl_id": dr.get("chembl_id"),
                        "pref_name": dr.get("pref_name"),
                        "max_phase": dr.get("max_phase"),
                        "canonical_smiles": dr.get("canonical_smiles"),
                        "action_type": mc.get("action_type"),
                        "mechanism_of_action": mc.get("mechanism_of_action"),
                        "target_chembl_id": mc.get("target_chembl_id"),
                        "target_gene_symbols": ";".join(mc.get("gene_symbols") or []),
                        "direct_interaction": mc.get("direct_interaction"),
                    }
                )
        pd.DataFrame(chem_rows).to_csv(out_dir / "chembl_phase14_moa.csv", index=False)
        pd.DataFrame(chem_rows).to_csv(rep_dir / "chembl_phase14_moa.csv", index=False)

    return {"gtex_genes": len(gtex_sum_rows), "chembl_rows": len(chem_rows)}


def run_phase14_multimodal_pipeline(settings: AppSettings | None = None) -> dict[str, Any]:
    """Run all Stage 3 multi-modal analyses safely and persist manifest."""
    cfg = settings or get_settings()
    gtex_chem = process_gtex_and_chembl_summaries(cfg)
    g153 = analyse_gse153697_subclones(cfg)
    g176 = analyse_gse176418_rna_and_atac(cfg)
    g225 = analyse_gse225752_atac_and_gse225754_rna(cfg)
    mend = analyse_mendeley_ikaros_citeseq(cfg)
    g235 = analyse_gse235760_cart_product(cfg)

    manifest = {
        "generated_at_utc": _utc_now(),
        "gtex_and_chembl": gtex_chem,
        "GSE153697": g153,
        "GSE176418": g176,
        "GSE225752_GSE225754": g225,
        "MENDELEY_X6KKJP7XYV": mend,
        "GSE235760_CAR_T_IMMUNE": g235,
    }
    (cfg.reports_dir / "phase14" / "multimodal_analysis_manifest.json").write_text(
        json.dumps(manifest, indent=2), encoding="utf-8"
    )
    return manifest


if __name__ == "__main__":
    out = run_phase14_multimodal_pipeline()
    print(json.dumps(out, indent=2))
