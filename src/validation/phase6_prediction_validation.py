"""Phase 6 independent B-ALL dataset expansion, AbSeq surface concordance, trade-off & prediction validation."""

from __future__ import annotations

from datetime import datetime, timezone
import gzip
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

from config.settings import AppSettings, get_settings
from src.baseline.statistical_utils import benjamini_hochberg_fdr, two_group_comparison
from src.data.download_manager import DownloadManager
from src.validation.b_all_validation import ANTIGEN_PANEL, TARGET_PANEL_20

TARGET_PANEL_SET = {g.upper() for g in TARGET_PANEL_20}

PHASE6_EXPANDED_COHORTS: list[dict[str, Any]] = [
    {
        "accession": "GSE212591",
        "organism": "Homo sapiens",
        "disease_context": "KMT2A-rearranged infant B-ALL",
        "cell_model": "6 human ALL lines (PER490, PER703, PER784, PER785, etc.; 3 replicates/arm)",
        "sample_count": 54,
        "perturbation": "5-Azacytidine & Decitabine (hypomethylating agents, 72h) vs Control",
        "antigens_measured": "CD19, CD22, MS4A1, CD79A, CD72, CD276 (RNA)",
        "technology": "Bulk Stranded mRNA-seq (TMM normalized counts)",
        "surface_protein_available": False,
        "file_size_mb": 6.31,
        "independence_status": "Independent of Phases 2-5 and CellGemma decoders (PMID 36380143)",
        "validation_status": "INCLUDED",
        "url_matrix": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE212nnn/GSE212591/matrix/GSE212591_series_matrix.txt.gz",
        "url_suppl": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE212nnn/GSE212591/suppl/GSE212591_tmm_counts.txt.gz",
        "filename_matrix": "GSE212591_series_matrix.txt.gz",
        "filename_suppl": "GSE212591_tmm_counts.txt.gz",
    },
    {
        "accession": "GSE176418",
        "organism": "Homo sapiens",
        "disease_context": "B-ALL CAR-T antigen escape",
        "cell_model": "NALM-6 B-ALL cells (728 SMART-seq2 cells: 495 CAR-T vs 233 Ctrl T-cell 24h)",
        "sample_count": 728,
        "perturbation": "Anti-CD19 CAR T-cell co-culture (24h, 5:1) vs untransduced T-cell control",
        "antigens_measured": "CD19, CD22, MS4A1, CD79A, CD72, CD276 (RNA)",
        "technology": "Single-cell SMART-seq2 RNA-seq (log2(CPM+1))",
        "surface_protein_available": False,
        "file_size_mb": 8.00,
        "independence_status": "Independent of Phases 2-5 and CellGemma decoders (single experiment cells != independent patients; PMID 35759797)",
        "validation_status": "INCLUDED_CELL_LEVEL_CAVEAT",
        "url_matrix": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE176nnn/GSE176418/matrix/GSE176418_series_matrix.txt.gz",
        "url_suppl": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE176nnn/GSE176418/suppl/GSE176418_052721_countmatrix_scRNAseq.csv.gz",
        "filename_matrix": "GSE176418_series_matrix.txt.gz",
        "filename_suppl": "GSE176418_052721_countmatrix_scRNAseq.csv.gz",
    },
    {
        "accession": "GSE302493",
        "organism": "Homo sapiens",
        "disease_context": "Adult BCP-ALL clonal hierarchy (PDLTC-CR PDX)",
        "cell_model": "PDLTC-CR primary adult BCP-ALL PDX mice M72 (GSM9104967) & M73 (GSM9104969)",
        "sample_count": 2,
        "perturbation": "Paired unperturbed baseline scRNA + BD AbSeq cell-surface epitope abundance",
        "antigens_measured": "Surface AbSeq CD19:SJ25C1, CD22, CD81 + paired RNA panel",
        "technology": "BD Rhapsody WTA + AbSeq (CITE-seq) single-cell paired surfaceome",
        "surface_protein_available": True,
        "file_size_mb": 113.84,
        "independence_status": "Independent adult BCP-ALL paired RNA+surface cohort; absent from Phase 2-5 & CellGemma",
        "validation_status": "INCLUDED_PAIRED_SURFACE_ABSEQ",
        "url_matrix": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE302nnn/GSE302493/matrix/GSE302493_series_matrix.txt.gz",
        "url_suppl": "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9104nnn/GSM9104967/suppl/GSM9104967_ALL-CR-72_RSEC_MolsPerCell.csv.gz",
        "filename_matrix": "GSE302493_series_matrix.txt.gz",
        "filename_suppl": "GSM9104967_ALL-CR-72_RSEC_MolsPerCell.csv.gz",
        "url_suppl_2": "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9104nnn/GSM9104969/suppl/GSM9104969_ALL-CR-73_RSEC_MolsPerCell.csv.gz",
        "filename_suppl_2": "GSM9104969_ALL-CR-73_RSEC_MolsPerCell.csv.gz",
    },
    {
        "accession": "GSE221273",
        "organism": "Homo sapiens",
        "disease_context": "Precursor B-ALL BCR/MALT1 signaling",
        "cell_model": "12 human B-ALL lines (BV173, HB11;19, HPB-NULL, KASUMI-2, KOPN8, NALM6, RCH-ACV, RS4;11, 697, SMS-SB, TOM1, Z119)",
        "sample_count": 24,
        "perturbation": "Pharmacologic MALT1 inhibitor MI-2 vs DMSO control",
        "antigens_measured": "CD19, CD22, MS4A1, CD79A, CD72, CD276 (RNA)",
        "technology": "Bulk RNA-seq read counts (log2(CPM+1))",
        "surface_protein_available": False,
        "file_size_mb": 2.68,
        "independence_status": "Independent across 12 human B-ALL lines (PMID 37767562)",
        "validation_status": "INCLUDED",
        "url_matrix": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE221nnn/GSE221273/matrix/GSE221273_series_matrix.txt.gz",
        "url_suppl": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE221nnn/GSE221273/suppl/GSE221273_ControlvsMi2.geneExpressionCounts.tsv.gz",
        "filename_matrix": "GSE221273_series_matrix.txt.gz",
        "filename_suppl": "GSE221273_ControlvsMi2.geneExpressionCounts.tsv.gz",
    },
    {
        "accession": "GSE169152",
        "organism": "Homo sapiens",
        "disease_context": "B-ALL BTK inhibitor (Ibrutinib) & Asparaginase",
        "cell_model": "NALM6 & SEM B-ALL cell lines (n=24)",
        "sample_count": 24,
        "perturbation": "10 uM Ibrutinib, Asparaginase, combination vs untreated (24h)",
        "antigens_measured": "RNA matrix rejected: 98.8% multi-dot European thousands-formatted decimals",
        "technology": "Bulk RNA-seq FPKM table (corrupted upstream decimal formatting)",
        "surface_protein_available": False,
        "file_size_mb": 6.71,
        "independence_status": "Independent study, EXCLUDED from quantitative DE due to unrecoverable decimal corruption",
        "validation_status": "EXCLUDED_CORRUPTED_DECIMALS",
        "url_matrix": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE169nnn/GSE169152/matrix/GSE169152_series_matrix.txt.gz",
        "url_suppl": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE169nnn/GSE169152/suppl/GSE169152_fpkm_genename.txt.gz",
        "filename_matrix": "GSE169152_series_matrix.txt.gz",
        "filename_suppl": "GSE169152_fpkm_genename.txt.gz",
    },
]


def _audit_gse169152_decimal_corruption(fpkm_gz: Path, max_lines: int = 500) -> dict[str, Any]:
    """Verify upstream multi-dot numeric corruption without coercing malformed values."""
    multi_dot = 0
    total = 0
    with gzip.open(fpkm_gz, "rt", encoding="utf-8", errors="ignore") as fh:
        fh.readline()
        for _ in range(max_lines):
            ln = fh.readline()
            if not ln:
                break
            for val in ln.rstrip("\r\n").split("\t")[1:25]:
                total += 1
                if val.count(".") > 1:
                    multi_dot += 1
    frac = float(multi_dot / max(1, total))
    return {
        "corrupted": frac > 0.10,
        "malformed_values": multi_dot,
        "checked_values": total,
        "malformed_fraction": frac,
    }


def _extract_target_rows_delimited(
    gz_path: Path,
    *,
    sep: str,
    target_genes: set[str],
    normalize_cpm_log2: bool = False,
) -> pd.DataFrame:
    """Stream a delimited gene x sample matrix once for library sums and extract target panel genes cleanly."""
    header: list[str] | None = None
    col_sums: np.ndarray | None = None
    extracted: list[tuple[str, np.ndarray]] = []

    with gzip.open(gz_path, "rt", encoding="utf-8", errors="ignore") as fh:
        hdr_raw = fh.readline().rstrip("\r\n")
        parts_h = [c.strip().strip('"') for c in hdr_raw.split(sep)]
        header = parts_h[1:]
        n_s = len(header)
        col_sums = np.zeros(n_s, dtype=np.float64)

        for line in fh:
            s = line.rstrip("\r\n")
            if not s:
                continue
            parts = s.split(sep, 1)
            if len(parts) < 2:
                continue
            sym = parts[0].strip().strip('"').upper()
            vals = np.fromstring(parts[1].replace(sep, ","), sep=",", dtype=np.float64) if sep != "," else np.fromstring(parts[1], sep=",", dtype=np.float64)
            if vals.size != n_s:
                vals = pd.to_numeric(parts[1].split(sep), errors="coerce").to_numpy(dtype=np.float64)
            if vals.size != n_s:
                continue
            if normalize_cpm_log2:
                col_sums += np.nan_to_num(vals, nan=0.0)
            if sym in target_genes:
                extracted.append((sym, vals))

    if not extracted or header is None or col_sums is None:
        return pd.DataFrame()

    df = pd.DataFrame([r[1] for r in extracted], columns=header)
    df["gene_symbol"] = [r[0] for r in extracted]
    df = df.groupby("gene_symbol", as_index=True).mean(numeric_only=True)
    if normalize_cpm_log2:
        safe_lib = np.where(col_sums > 0, col_sums, np.nan)
        cpm = (df.to_numpy(dtype=np.float64) / safe_lib[None, :]) * 1e6
        df = pd.DataFrame(np.log2(np.maximum(cpm, 0.0) + 1.0), index=df.index, columns=df.columns)
    elif float(df.max().max()) > 50.0:
        df = pd.DataFrame(np.log2(np.maximum(df.to_numpy(dtype=np.float64), 0.0) + 1.0), index=df.index, columns=df.columns)
    return df


def _analyze_bd_abseq_sample(csv_gz: Path, *, sample_label: str) -> list[dict[str, Any]]:
    """Compute paired single-cell RNA vs BD AbSeq cell-surface protein correlations (CD19/CD22/CD81)."""
    with gzip.open(csv_gz, "rt", encoding="utf-8", errors="ignore") as fh:
        cols: list[str] = []
        for line in fh:
            if not line.startswith("#"):
                cols = [c.strip() for c in line.rstrip("\r\n").split(",")]
                break
    if not cols:
        return []

    ab_targets: dict[str, str] = {}
    rna_cols: dict[str, str] = {}
    for c in cols:
        if c.endswith("|pAbO"):
            if "|CD19|" in c:
                ab_targets["CD19_SURFACE_SJ25C1"] = c
            elif "|CD22|" in c:
                ab_targets["CD22_SURFACE"] = c
            elif "|CD81|" in c:
                ab_targets["CD81_SURFACE"] = c
        elif c.upper() in TARGET_PANEL_SET and "|" not in c:
            rna_cols[c.upper()] = c

    keep_cols = ["Cell_Index", *ab_targets.values(), *rna_cols.values()]
    df = pd.read_csv(csv_gz, comment="#", usecols=[c for c in keep_cols if c in cols])
    if len(df) < 10:
        return []

    pairs: list[tuple[str, str, str]] = [
        ("CD19", "CD19_SURFACE_SJ25C1", "Same-gene paired mRNA vs SJ25C1 cell-surface CD19"),
        ("CD22", "CD22_SURFACE", "Same-gene paired mRNA vs cell-surface CD22"),
        ("CD81", "CD81_SURFACE", "Same-gene paired mRNA vs cell-surface CD81"),
        ("PAX5", "CD19_SURFACE_SJ25C1", "Lineage TF RNA vs cell-surface CD19"),
        ("EBF1", "CD19_SURFACE_SJ25C1", "Lineage TF RNA vs cell-surface CD19"),
        ("IKZF1", "CD19_SURFACE_SJ25C1", "Regulator RNA vs cell-surface CD19"),
        ("ZNF143", "CD19_SURFACE_SJ25C1", "Regulator RNA vs cell-surface CD19"),
        ("SPPL3", "CD19_SURFACE_SJ25C1", "Post-translational protease RNA vs cell-surface CD19"),
        ("NUDT21", "CD19_SURFACE_SJ25C1", "APA factor RNA vs cell-surface CD19"),
        ("SRSF3", "CD19_SURFACE_SJ25C1", "Splicing factor RNA vs cell-surface CD19"),
    ]

    rows: list[dict[str, Any]] = []
    for rna_g, ab_key, desc in pairs:
        rcol = rna_cols.get(rna_g)
        acol = ab_targets.get(ab_key)
        if not rcol or not acol:
            continue
        x = np.log1p(pd.to_numeric(df[rcol], errors="coerce").to_numpy(dtype=float))
        y = np.log1p(pd.to_numeric(df[acol], errors="coerce").to_numpy(dtype=float))
        mask = np.isfinite(x) & np.isfinite(y)
        n = int(mask.sum())
        if n < 10 or np.std(x[mask]) == 0 or np.std(y[mask]) == 0:
            r_sp = p_sp = r_pe = p_pe = float("nan")
        else:
            r_sp, p_sp = spearmanr(x[mask], y[mask])
            r_pe, p_pe = pearsonr(x[mask], y[mask])
        rows.append(
            {
                "dataset_accession": "GSE302493",
                "sample_id": sample_label,
                "cell_context": f"Adult BCP-ALL PDX PDLTC-CR ({sample_label})",
                "rna_gene": rna_g,
                "surface_abseq_epitope": acol,
                "relationship_type": desc,
                "n_cells": n,
                "mean_log1p_rna": float(np.mean(x[mask])) if n else float("nan"),
                "mean_log1p_surface_adt": float(np.mean(y[mask])) if n else float("nan"),
                "frac_cells_rna_gt_0": float((x[mask] > 0).mean()) if n else float("nan"),
                "frac_cells_surface_gt_0": float((y[mask] > 0).mean()) if n else float("nan"),
                "spearman_r": float(r_sp),
                "spearman_p": float(p_sp),
                "pearson_r": float(r_pe),
                "caveat": "Single-cell correlation from one PDX mouse replicate (n_cells != independent patients).",
            }
        )
    return rows


def run_phase6_independent_ball_analyses(
    *,
    settings: AppSettings | None = None,
    allow_download: bool = True,
    max_file_size_mb: float = 550.0,
) -> dict[str, Any]:
    """Process newly discovered Phase 6 B-ALL cohorts + AbSeq surfaceome and compute trade-offs."""
    cfg = settings or get_settings()
    raw_dir = cfg.raw_data_dir / "geo" / "phase6"
    p5_dir = cfg.reports_dir / "phase5"
    p6_dir = cfg.reports_dir / "phase6"
    raw_dir.mkdir(parents=True, exist_ok=True)
    p6_dir.mkdir(parents=True, exist_ok=True)

    dm = DownloadManager(settings=cfg, max_file_size_mb=max_file_size_mb) if allow_download else None
    cat_rows = []
    for c in PHASE6_EXPANDED_COHORTS:
        c_copy = dict(c)
        for u_key, f_key in (("url_matrix", "filename_matrix"), ("url_suppl", "filename_suppl"), ("url_suppl_2", "filename_suppl_2")):
            if u_key in c and f_key in c:
                dest = raw_dir / c[f_key]
                if allow_download and dm is not None and (not dest.exists() or dest.stat().st_size == 0):
                    dm.download_file(
                        dataset_accession=c["accession"],
                        url=c[u_key],
                        destination=dest,
                        notes=f"Phase 6 {c['accession']}",
                    )
        cat_rows.append(
            {
                k: v
                for k, v in c_copy.items()
                if not k.startswith(("url_", "filename_"))
            }
        )

    cat_df = pd.DataFrame(cat_rows)
    cat_csv = p6_dir / "phase6_independent_datasets.csv"
    cat_df.to_csv(cat_csv, index=False)

    comparison_rows: list[dict[str, Any]] = []

    def _add_contrast(
        mat: pd.DataFrame,
        cols_a: list[str],
        cols_b: list[str],
        *,
        accession: str,
        contrast: str,
        context: str,
        is_ball: bool,
        unit: str,
        note: str,
    ) -> None:
        if mat.empty or not cols_a or not cols_b:
            return
        tmp: list[dict[str, Any]] = []
        for g in TARGET_PANEL_20:
            if g not in mat.index:
                continue
            va = mat.loc[g, cols_a].to_numpy(dtype=float)
            vb = mat.loc[g, cols_b].to_numpy(dtype=float)
            stats = two_group_comparison(va, vb)
            tmp.append(
                {
                    "dataset_accession": accession,
                    "contrast": contrast,
                    "cell_context": context,
                    "is_b_all_context": is_ball,
                    "is_target_antigen": g in ANTIGEN_PANEL,
                    "gene_symbol": g,
                    "measurement_unit": unit,
                    "surface_protein_measured": False,
                    **stats,
                    "experimental_note": note,
                }
            )
        if tmp:
            fdrs = benjamini_hochberg_fdr([r["welch_p_value"] for r in tmp])
            for i, r in enumerate(tmp):
                r["adj_p_value"] = float(fdrs[i]) if np.isfinite(fdrs[i]) else float("nan")
            comparison_rows.extend(tmp)

    # 1. GSE212591 (Azacitidine & Decitabine across 6 KMT2A-ALL lines)
    p212 = raw_dir / "GSE212591_tmm_counts.txt.gz"
    if p212.exists():
        m212 = _extract_target_rows_delimited(p212, sep="\t", target_genes=TARGET_PANEL_SET, normalize_cpm_log2=False)
        cols_c = [c for c in m212.columns if "_C" in c]
        cols_az = [c for c in m212.columns if "_AZ" in c]
        cols_de = [c for c in m212.columns if "_DE" in c]
        _add_contrast(
            m212,
            cols_az,
            cols_c,
            accession="GSE212591",
            contrast="Azacitidine_72h_vs_Control_KMT2A_ALL",
            context="6 KMT2A-rearranged ALL cell lines (n=18 vs 18)",
            is_ball=True,
            unit="log2(TMM_counts + 1) bulk RNA-seq",
            note="PMID 36380143: 72h low-dose 5-Azacytidine across 6 infant KMT2A-r ALL lines.",
        )
        _add_contrast(
            m212,
            cols_de,
            cols_c,
            accession="GSE212591",
            contrast="Decitabine_72h_vs_Control_KMT2A_ALL",
            context="6 KMT2A-rearranged ALL cell lines (n=18 vs 18)",
            is_ball=True,
            unit="log2(TMM_counts + 1) bulk RNA-seq",
            note="PMID 36380143: 72h low-dose Decitabine across 6 infant KMT2A-r ALL lines.",
        )

    # 2. GSE176418 (NALM-6 24h anti-CD19 CAR-T vs Tcell control scRNA)
    p176 = raw_dir / "GSE176418_052721_countmatrix_scRNAseq.csv.gz"
    if p176.exists():
        m176 = _extract_target_rows_delimited(p176, sep=",", target_genes=TARGET_PANEL_SET, normalize_cpm_log2=True)
        cols_cart = [c for c in m176.columns if "CART_NALM6" in c]
        cols_tctrl = [c for c in m176.columns if "Tcell_NALM6" in c]
        _add_contrast(
            m176,
            cols_cart,
            cols_tctrl,
            accession="GSE176418",
            contrast="CART19_vs_Tcell_Control_24h_NALM6_scRNA",
            context="NALM-6 B-ALL SMART-seq2 cells (n=495 CAR-T vs n=233 Ctrl T)",
            is_ball=True,
            unit="log2(CPM+1) scRNA-seq (cell-level)",
            note="PMID 35759797: cell-level CAR-T escape stress response (cells != independent donors).",
        )

    # 3. GSE221273 (MALT1 MI-2 across 12 human B-ALL lines)
    p221 = raw_dir / "GSE221273_ControlvsMi2.geneExpressionCounts.tsv.gz"
    if p221.exists():
        m221 = _extract_target_rows_delimited(p221, sep="\t", target_genes=TARGET_PANEL_SET, normalize_cpm_log2=True)
        cols_ctrl = [c for c in m221.columns if "C_hg38gene" in c]
        cols_mi2 = [c for c in m221.columns if "Mi2_hg38gene" in c]
        _add_contrast(
            m221,
            cols_mi2,
            cols_ctrl,
            accession="GSE221273",
            contrast="MALT1_MI2_vs_Control_12_BALL_Lines",
            context="12 human B-ALL lines (n=12 MI-2 vs n=12 DMSO/Ctrl)",
            is_ball=True,
            unit="log2(CPM+1) bulk RNA-seq",
            note="PMID 37767562: MALT1 inhibition across 12 independent human B-ALL lines.",
        )

    # 4. Audit GSE169152 explicitly (corrupted locale decimals)
    p169 = raw_dir / "GSE169152_fpkm_genename.txt.gz"
    gse169_audit = _audit_gse169152_decimal_corruption(p169) if p169.exists() else {"corrupted": False}

    new_df = pd.DataFrame(comparison_rows)
    p5_val_p = p5_dir / "phase5_b_all_validation.csv"
    p5_df = pd.read_csv(p5_val_p) if p5_val_p.exists() else pd.DataFrame()
    combined_df = pd.concat([p5_df, new_df], ignore_index=True) if (not p5_df.empty and not new_df.empty) else (new_df if not new_df.empty else p5_df)

    exp_csv = p6_dir / "phase6_ball_expanded_contrasts.csv"
    combined_df.to_csv(exp_csv, index=False)

    # 5. GSE302493 Paired scRNA + Surface AbSeq
    abseq_rows: list[dict[str, Any]] = []
    for fname, label in (
        ("GSM9104967_ALL-CR-72_RSEC_MolsPerCell.csv.gz", "GSM9104967_PDLTC_CR_Mouse72"),
        ("GSM9104969_ALL-CR-73_RSEC_MolsPerCell.csv.gz", "GSM9104969_PDLTC_CR_Mouse73"),
    ):
        fp = raw_dir / fname
        if fp.exists() and fp.stat().st_size > 0:
            abseq_rows.extend(_analyze_bd_abseq_sample(fp, sample_label=label))
    abseq_df = pd.DataFrame(abseq_rows)
    abseq_csv = p6_dir / "phase6_abseq_surface_concordance.csv"
    abseq_df.to_csv(abseq_csv, index=False)

    # 6. Secondary Antigen Trade-offs (does CD19 shift oppose CD22/MS4A1/CD79A/CD72/CD276?)
    trade_rows: list[dict[str, Any]] = []
    if not combined_df.empty:
        ball_sub = combined_df[combined_df["is_b_all_context"] == True].copy()  # noqa: E712
        for (acc, contrast), grp in ball_sub.groupby(["dataset_accession", "contrast"], sort=False):
            gmap = grp.set_index("gene_symbol").to_dict(orient="index")
            r19 = gmap.get("CD19")
            if not r19:
                continue
            lfc19 = float(r19.get("log2_fc_a_vs_b", float("nan")))
            fdr19 = float(r19.get("adj_p_value", float("nan")))
            for sec in ("CD22", "MS4A1", "CD79A", "CD72", "CD276"):
                rs = gmap.get(sec)
                if not rs:
                    continue
                lfcs = float(rs.get("log2_fc_a_vs_b", float("nan")))
                fdrs = float(rs.get("adj_p_value", float("nan")))
                tradeoff = "SAME_DIRECTION"
                if np.isfinite(lfc19) and np.isfinite(lfcs):
                    if lfc19 > 0.1 and lfcs < -0.1:
                        tradeoff = "DIVERGENT_CD19_UP_SEC_DOWN"
                    elif lfc19 < -0.1 and lfcs > 0.1:
                        tradeoff = "DIVERGENT_CD19_DOWN_SEC_UP"
                    elif abs(lfc19) <= 0.1 and abs(lfcs) <= 0.1:
                        tradeoff = "BOTH_MINIMAL_SHIFT"
                trade_rows.append(
                    {
                        "dataset_accession": acc,
                        "contrast": contrast,
                        "cd19_log2_fc": lfc19,
                        "cd19_adj_p": fdr19,
                        "secondary_antigen": sec,
                        "secondary_log2_fc": lfcs,
                        "secondary_adj_p": fdrs,
                        "tradeoff_pattern": tradeoff,
                        "surface_protein_note": "RNA-level shift only; surface antigen trade-off requires flow cytometry.",
                    }
                )
    trade_df = pd.DataFrame(trade_rows)
    trade_csv = p6_dir / "phase6_secondary_tradeoffs.csv"
    trade_df.to_csv(trade_csv, index=False)

    return {
        "datasets_df": cat_df,
        "datasets_csv": str(cat_csv),
        "expanded_contrasts_df": combined_df,
        "expanded_contrasts_csv": str(exp_csv),
        "abseq_df": abseq_df,
        "abseq_csv": str(abseq_csv),
        "tradeoffs_df": trade_df,
        "tradeoffs_csv": str(trade_csv),
        "gse169152_audit": gse169_audit,
    }


def validate_cellgemma_predictions_against_ball(
    *,
    cellgemma_predictions_df: pd.DataFrame,
    ball_contrasts_df: pd.DataFrame,
    settings: AppSettings | None = None,
) -> dict[str, Any]:
    """Compare executed CellGemma predictions vs independent B-ALL observations; emit honest NaN when unexecuted."""
    cfg = settings or get_settings()
    p6_dir = cfg.reports_dir / "phase6"
    p6_dir.mkdir(parents=True, exist_ok=True)

    pairings = [
        ("DRUG_Panobinostat_tahoe", "GSE78234", "Panobinostat_5nM_vs_Control_BALL", "Small molecule (tahoe solid tumor vs B-ALL)"),
        ("DRUG_Decitabine_tahoe", "GSE212591", "Decitabine_72h_vs_Control_KMT2A_ALL", "Small molecule (tahoe solid tumor vs KMT2A ALL)"),
        ("DRUG_5_Azacytidine_tahoe", "GSE212591", "Azacitidine_72h_vs_Control_KMT2A_ALL", "Small molecule (tahoe solid tumor vs KMT2A ALL)"),
        ("CRISPR_KD_ZNF143_jurkat", "GSE191007", "Phase3_sgZNF143_BCP_ALL", "Genetic KD (jurkat T-ALL vs NALM6/697/REH BCP-ALL)"),
        ("CRISPR_KD_NUDT21_jurkat", "GSE191007", "Phase3_sgNUDT21_BCP_ALL", "Genetic KD (jurkat T-ALL vs NALM6/697/REH BCP-ALL)"),
    ]

    # Optionally incorporate Phase 3 sgZNF143 / sgNUDT21 experimental B-ALL RNA benchmarks
    p3_reg_p = cfg.reports_dir / "phase3" / "regulator_candidates.csv"
    p3_extra_rows: list[dict[str, Any]] = []
    if p3_reg_p.exists():
        reg_df = pd.read_csv(p3_reg_p)
        sym_col = "gene_symbol" if "gene_symbol" in reg_df.columns else ("regulator_gene" if "regulator_gene" in reg_df.columns else None)
        if sym_col is not None:
            for target_g, contrast_nm in (("ZNF143", "Phase3_sgZNF143_BCP_ALL"), ("NUDT21", "Phase3_sgNUDT21_BCP_ALL")):
                sub_r = reg_df[
                    (reg_df[sym_col].astype(str).str.upper() == target_g)
                    & (reg_df.get("supporting_datasets", pd.Series("", index=reg_df.index)).astype(str).str.contains("GSE191007", na=False))
                ]
                if not sub_r.empty:
                    r0 = sub_r.iloc[0]
                    p3_extra_rows.append(
                        {
                            "dataset_accession": "GSE191007",
                            "contrast": contrast_nm,
                            "gene_symbol": "CD19",
                            "log2_fc_a_vs_b": float(r0.get("primary_statistic", float("nan"))),
                            "adj_p_value": float(r0.get("primary_p_value", float("nan"))),
                        }
                    )
    exp_all = pd.concat([ball_contrasts_df, pd.DataFrame(p3_extra_rows)], ignore_index=True) if p3_extra_rows else ball_contrasts_df

    executed_cg = (
        cellgemma_predictions_df[cellgemma_predictions_df["execution_status"] == "executed"].copy()
        if (cellgemma_predictions_df is not None and not cellgemma_predictions_df.empty)
        else pd.DataFrame()
    )

    val_rows: list[dict[str, Any]] = []
    for pid, acc, cname, ctx_desc in pairings:
        sub_exp = exp_all[(exp_all["dataset_accession"] == acc) & (exp_all["contrast"] == cname) & (exp_all["gene_symbol"].isin(ANTIGEN_PANEL))]
        sub_cg = executed_cg[executed_cg["perturbation_id"] == pid] if not executed_cg.empty else pd.DataFrame()

        if sub_cg.empty:
            val_rows.append(
                {
                    "perturbation_id": pid,
                    "benchmark_accession": acc,
                    "benchmark_contrast": cname,
                    "context_comparison": ctx_desc,
                    "decoder_b_all_compatible": False,
                    "evaluation_status": "not_executed",
                    "n_paired_antigens": 0,
                    "gene_coverage_fraction": 0.0,
                    "spearman_r": float("nan"),
                    "pearson_r": float("nan"),
                    "direction_agreement": float("nan"),
                    "mae": float("nan"),
                    "rmse": float("nan"),
                    "cd19_predicted_lfc": float("nan"),
                    "cd19_experimental_lfc": float(sub_exp[sub_exp["gene_symbol"] == "CD19"]["log2_fc_a_vs_b"].iloc[0]) if not sub_exp[sub_exp["gene_symbol"] == "CD19"].empty else float("nan"),
                    "note": "CellGemma cloud GPU inference not yet executed locally (`executed` rows = 0); predictions never fabricated.",
                }
            )
            continue

        merged = sub_cg.merge(sub_exp, left_on="target_antigen", right_on="gene_symbol", how="inner")
        valid_pairs = merged.dropna(subset=["predicted_log2_fc", "log2_fc_a_vs_b"])
        n_pairs = int(len(valid_pairs))
        cov = float(n_pairs / len(ANTIGEN_PANEL))
        if n_pairs >= 3:
            yp = valid_pairs["predicted_log2_fc"].to_numpy(dtype=float)
            ye = valid_pairs["log2_fc_a_vs_b"].to_numpy(dtype=float)
            r_sp = float(spearmanr(yp, ye).statistic) if (np.std(yp) > 0 and np.std(ye) > 0) else float("nan")
            r_pe = float(pearsonr(yp, ye).statistic) if (np.std(yp) > 0 and np.std(ye) > 0) else float("nan")
            dir_ag = float((np.sign(yp) == np.sign(ye)).mean())
            mae = float(np.mean(np.abs(yp - ye)))
            rmse = float(np.sqrt(np.mean((yp - ye) ** 2)))
            st_lbl = "evaluated_out_of_context"
            note = "Cross-context benchmark only (non-B-ALL CellGemma decoder vs B-ALL RNA)."
        elif n_pairs > 0:
            yp = valid_pairs["predicted_log2_fc"].to_numpy(dtype=float)
            ye = valid_pairs["log2_fc_a_vs_b"].to_numpy(dtype=float)
            r_sp = r_pe = float("nan")
            dir_ag = float((np.sign(yp) == np.sign(ye)).mean())
            mae = float(np.mean(np.abs(yp - ye)))
            rmse = float(np.sqrt(np.mean((yp - ye) ** 2)))
            st_lbl = "insufficient_pairs_for_correlation"
            note = f"Only {n_pairs} paired gene(s); correlation omitted (<3 paired antigens)."
        else:
            r_sp = r_pe = dir_ag = mae = rmse = float("nan")
            st_lbl = "no_overlapping_genes"
            note = "No overlapping antigen measurements."

        m19 = valid_pairs[valid_pairs["target_antigen"] == "CD19"]
        val_rows.append(
            {
                "perturbation_id": pid,
                "benchmark_accession": acc,
                "benchmark_contrast": cname,
                "context_comparison": ctx_desc,
                "decoder_b_all_compatible": False,
                "evaluation_status": st_lbl,
                "n_paired_antigens": n_pairs,
                "gene_coverage_fraction": round(cov, 4),
                "spearman_r": r_sp,
                "pearson_r": r_pe,
                "direction_agreement": dir_ag,
                "mae": mae,
                "rmse": rmse,
                "cd19_predicted_lfc": float(m19["predicted_log2_fc"].iloc[0]) if not m19.empty else float("nan"),
                "cd19_experimental_lfc": float(m19["log2_fc_a_vs_b"].iloc[0]) if not m19.empty else float("nan"),
                "note": note,
            }
        )

    vdf = pd.DataFrame(val_rows)
    out_csv = p6_dir / "phase6_prediction_validation.csv"
    vdf.to_csv(out_csv, index=False)
    return {"validation_df": vdf, "validation_csv": str(out_csv)}
