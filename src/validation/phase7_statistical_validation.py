"""Phase 7 sample-level / pseudobulk B-ALL statistical validation, pseudoreplication control & prediction benchmarking."""

from __future__ import annotations

import gzip
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr, t as student_t, ttest_rel

from config.settings import AppSettings, get_settings
from src.baseline.statistical_utils import benjamini_hochberg_fdr, two_group_comparison
from src.validation.b_all_validation import (
    ANTIGEN_PANEL,
    TARGET_PANEL_20,
    _parse_geo_series_matrix_with_meta,
    _parse_gpl570_probe_map,
    _process_gse225754_tar,
)
from src.validation.phase6_prediction_validation import TARGET_PANEL_SET, _extract_target_rows_delimited

_GSE212591_CELL_LINES = ("CL1", "CL2", "CL3", "CL4", "CL5", "CL6")
_GSE221273_PAIR_PREFIXES = (
    ("BV173", "BV173C", "BV173Mi2"),
    ("HB11;19", "HB11_19C", "HB11Mi2"),
    ("HPB-NULL", "HPB_C", "HPB_Mi2"),
    ("KASUMI-2", "Kasumi2C", "KasumMi2"),
    ("KOPN8", "Kopn8C", "Kopn8Mi2"),
    ("NALM6", "Nalm6C", "Nalm6Mi2"),
    ("RCH-ACV", "RCHACVC", "RCHMi2"),
    ("RS4;11", "Rs411C", "RS411Mi2"),
    ("SMS-SB", "SMSSBC", "SMSMi2"),
    ("697", "Six97C", "Six9Mi2"),
    ("TOM1", "Tom1C", "Tom1Mi2"),
    ("Z119", "Z119C", "Z119Mi2"),
)


def compute_paired_unit_statistics(
    vals_a: np.ndarray,
    vals_b: np.ndarray,
) -> dict[str, Any]:
    """Compute paired sample-level stats (mean LFC, 95% t-CI, paired t p-value) on independent units."""
    a = np.asarray(vals_a, dtype=float)
    b = np.asarray(vals_b, dtype=float)
    mask = np.isfinite(a) & np.isfinite(b)
    a, b = a[mask], b[mask]
    n = int(len(a))
    if n < 2:
        lfc = float(a[0] - b[0]) if n == 1 else float("nan")
        return {
            "n_biological_units": n,
            "mean_a": float(a[0]) if n == 1 else float("nan"),
            "mean_b": float(b[0]) if n == 1 else float("nan"),
            "log2_fc_a_vs_b": lfc,
            "sd_diff": float("nan"),
            "ci95_low": float("nan"),
            "ci95_high": float("nan"),
            "paired_t_p": float("nan"),
        }

    diff = a - b
    mean_d = float(np.mean(diff))
    sd_d = float(np.std(diff, ddof=1))
    se_d = sd_d / np.sqrt(n) if sd_d > 0 else 0.0
    if n >= 3 and se_d > 0:
        t_crit = float(student_t.ppf(0.975, df=n - 1))
        ci_lo = mean_d - t_crit * se_d
        ci_hi = mean_d + t_crit * se_d
    else:
        ci_lo = float("nan")
        ci_hi = float("nan")

    if sd_d == 0.0:
        p_val = 1.0 if mean_d == 0.0 else float("nan")
    else:
        _, p_val = ttest_rel(a, b)
        p_val = float(p_val)

    return {
        "n_biological_units": n,
        "mean_a": float(np.mean(a)),
        "mean_b": float(np.mean(b)),
        "log2_fc_a_vs_b": mean_d,
        "sd_diff": sd_d,
        "ci95_low": float(ci_lo),
        "ci95_high": float(ci_hi),
        "paired_t_p": p_val,
    }


def _apply_fdr_and_append(
    rows: list[dict[str, Any]],
    batch_rows: list[dict[str, Any]],
    p_col: str = "sample_level_p_value",
) -> None:
    if not batch_rows:
        return
    pvals = [r[p_col] for r in batch_rows]
    valid_idx = [i for i, p in enumerate(pvals) if p is not None and np.isfinite(p)]
    fdrs = [float("nan")] * len(batch_rows)
    if valid_idx:
        bh = benjamini_hochberg_fdr([float(pvals[i]) for i in valid_idx])
        for pos, val in zip(valid_idx, bh):
            fdrs[pos] = float(val) if np.isfinite(val) else float("nan")
    for idx, r in enumerate(batch_rows):
        r["sample_level_adj_p_value"] = fdrs[idx]
    rows.extend(batch_rows)


def compute_gse191007_pseudobulk_contrasts(settings: AppSettings) -> pd.DataFrame:
    """Compute matched cell-line pseudobulk LFC across ALL 6 antigens + 20 panel genes in GSE191007."""
    e_path = settings.processed_data_dir / "expression" / "GSE191007" / "normalized_expression.parquet"
    m_path = settings.processed_data_dir / "expression" / "GSE191007" / "sample_metadata.csv"
    if not (e_path.exists() and m_path.exists()):
        return pd.DataFrame()

    expr = pd.read_parquet(e_path)
    expr.index = [str(i).upper() for i in expr.index]
    meta = pd.read_csv(m_path)

    rows: list[dict[str, Any]] = []
    # Batch 1: sgZNF143 vs sgROSA across 3 independent BCP-ALL lines (697, NALM6, Reh)
    lines = ["697", "NALM6", "Reh"]
    batch_z: list[dict[str, Any]] = []
    for g in TARGET_PANEL_20:
        if g not in expr.index:
            continue
        va, vb = [], []
        for ln in lines:
            ka = meta[(meta["cell_type_or_line"] == ln) & (meta["perturbation_target"] == "ZNF143")]["sample_id"].tolist()
            kb = meta[(meta["cell_type_or_line"] == ln) & (meta["perturbation_target"] == "ROSA26 (control)") & (meta["sample_id"].str.contains("batch1"))]["sample_id"].tolist()
            if ka and kb:
                va.append(float(expr.loc[g, ka].mean()))
                vb.append(float(expr.loc[g, kb].mean()))
        st = compute_paired_unit_statistics(np.array(va), np.array(vb))
        batch_z.append(
            {
                "dataset_accession": "GSE191007",
                "contrast": "Phase7_sgZNF143_vs_sgROSA_LinePseudobulk_BCP_ALL",
                "unit_definition": "Independent BCP-ALL cell line (697, NALM6, Reh)",
                "gene_symbol": g,
                "is_target_antigen": g in ANTIGEN_PANEL,
                "is_b_all_context": True,
                "analysis_design": "paired_cell_line_pseudobulk",
                "excluded_from_validation_score": False,
                "pseudoreplication_flag": "OK_BIOLOGICAL_LINE_PSEUDOBULK",
                **st,
                "sample_level_p_value": st["paired_t_p"],
                "experimental_note": "PMID 36138187 batch1 paired mean across 697, NALM6, Reh (log2 CPM+1).",
            }
        )
    _apply_fdr_and_append(rows, batch_z)

    # Batch 2 + 3: sgNUDT21 vs ROSA26 across 3 independent BCP-ALL lines
    batch_n: list[dict[str, Any]] = []
    for g in TARGET_PANEL_20:
        if g not in expr.index:
            continue
        va, vb = [], []
        for ln in lines:
            ka = meta[(meta["cell_type_or_line"] == ln) & (meta["perturbation_target"] == "NUDT21")]["sample_id"].tolist()
            kb = meta[(meta["cell_type_or_line"] == ln) & (meta["perturbation_target"] == "ROSA26 (control)") & (~meta["sample_id"].str.contains("batch1"))]["sample_id"].tolist()
            if ka and kb:
                va.append(float(expr.loc[g, ka].mean()))
                vb.append(float(expr.loc[g, kb].mean()))
        st = compute_paired_unit_statistics(np.array(va), np.array(vb))
        batch_n.append(
            {
                "dataset_accession": "GSE191007",
                "contrast": "Phase7_sgNUDT21_vs_ROSA_LinePseudobulk_BCP_ALL",
                "unit_definition": "Independent BCP-ALL cell line (697, NALM6, Reh)",
                "gene_symbol": g,
                "is_target_antigen": g in ANTIGEN_PANEL,
                "is_b_all_context": True,
                "analysis_design": "paired_cell_line_pseudobulk",
                "excluded_from_validation_score": False,
                "pseudoreplication_flag": "OK_BIOLOGICAL_LINE_PSEUDOBULK",
                **st,
                "sample_level_p_value": st["paired_t_p"],
                "experimental_note": "PMID 36138187 batch2+3 paired mean across 697, NALM6, Reh (log2 CPM+1).",
            }
        )
    _apply_fdr_and_append(rows, batch_n)
    return pd.DataFrame(rows)


def _compute_gse302493_cd44_sorted_pdx(settings: AppSettings) -> pd.DataFrame:
    """Mine matched Mouse 60/62/63 CD44-pos vs CD44-neg bulk RNA-seq from cached GSE302493_Matrix_all_samples."""
    fp = settings.raw_data_dir / "geo" / "phase6" / "GSE302493_Matrix_all_samples.csv.gz"
    if not fp.exists():
        return pd.DataFrame()
    df = pd.read_csv(fp, sep=";", low_memory=False)
    neg_cols = ["G1-neg_1", "G1-neg_2", "G1-neg_3"]
    pos_cols = ["G1-pos_1", "G1-pos_2", "G1-pos_3"]
    if not all(c in df.columns for c in neg_cols + pos_cols):
        return pd.DataFrame()

    counts = df[neg_cols + pos_cols].apply(pd.to_numeric, errors="coerce")
    lib = counts.sum(axis=0).replace(0, np.nan)
    cpm = counts.div(lib, axis=1) * 1e6
    log_cpm = np.log2(np.maximum(cpm, 0.0) + 1.0)
    log_cpm["gene_symbol"] = df["Ensembl gene"].astype(str).str.strip().str.upper()

    keep = set(TARGET_PANEL_SET) | {"CD44"}
    sub = log_cpm[log_cpm["gene_symbol"].isin(keep)].groupby("gene_symbol", as_index=True).mean(numeric_only=True)
    batch: list[dict[str, Any]] = []
    for g in ["CD44", *TARGET_PANEL_20]:
        if g not in sub.index:
            continue
        va = sub.loc[g, pos_cols].to_numpy(dtype=float)
        vb = sub.loc[g, neg_cols].to_numpy(dtype=float)
        st = compute_paired_unit_statistics(va, vb)
        batch.append(
            {
                "dataset_accession": "GSE302493",
                "contrast": "PDLTC_CR_CD44pos_vs_CD44neg_Paired_PDX_Mice",
                "unit_definition": "Matched PDX mice (Mouse60, Mouse62, Mouse63)",
                "gene_symbol": g,
                "is_target_antigen": g in ANTIGEN_PANEL,
                "is_b_all_context": True,
                "analysis_design": "paired_mouse_pseudobulk_bulk_rna",
                "excluded_from_validation_score": False,
                "pseudoreplication_flag": "OK_PAIRED_PDX_MICE_N3",
                **st,
                "sample_level_p_value": st["paired_t_p"],
                "experimental_note": "Paired sorted CD44+ stem-like vs CD44- bulk leukemia across 3 matched PDLTC-CR PDX mice (RNA only).",
            }
        )
    out: list[dict[str, Any]] = []
    _apply_fdr_and_append(out, batch)
    return pd.DataFrame(out)


def _compute_gse302493_cd44_abseq_addendum(settings: AppSettings) -> pd.DataFrame:
    """Measure surface CD44:L178 vs surface CD19:SJ25C1 and CD22 AbSeq correlation alongside mouse pseudobulk."""
    p6_dir = settings.raw_data_dir / "geo" / "phase6"
    rows: list[dict[str, Any]] = []
    for fname, label in (
        ("GSM9104967_ALL-CR-72_RSEC_MolsPerCell.csv.gz", "GSM9104967_PDLTC_CR_Mouse72"),
        ("GSM9104969_ALL-CR-73_RSEC_MolsPerCell.csv.gz", "GSM9104969_PDLTC_CR_Mouse73"),
    ):
        fp = p6_dir / fname
        if not fp.exists() or fp.stat().st_size == 0:
            continue
        with gzip.open(fp, "rt", encoding="utf-8", errors="ignore") as fh:
            cols = []
            for line in fh:
                if not line.startswith("#"):
                    cols = [c.strip() for c in line.rstrip("\r\n").split(",")]
                    break
        ab19 = next((c for c in cols if c.endswith("|pAbO") and "|CD19|" in c), None)
        ab22 = next((c for c in cols if c.endswith("|pAbO") and "|CD22|" in c), None)
        ab44 = next((c for c in cols if c.endswith("|pAbO") and "|CD44|" in c), None)
        if not ab44:
            continue
        use = [c for c in ("Cell_Index", ab44, ab19, ab22) if c and c in cols]
        df = pd.read_csv(fp, comment="#", usecols=use)
        x = np.log1p(pd.to_numeric(df[ab44], errors="coerce").to_numpy(dtype=float))
        for tag, acol in (("CD19_SURFACE_SJ25C1", ab19), ("CD22_SURFACE", ab22)):
            if not acol:
                continue
            y = np.log1p(pd.to_numeric(df[acol], errors="coerce").to_numpy(dtype=float))
            mask = np.isfinite(x) & np.isfinite(y)
            r_sp, p_sp = spearmanr(x[mask], y[mask]) if mask.sum() >= 10 else (float("nan"), float("nan"))
            rows.append(
                {
                    "dataset_accession": "GSE302493",
                    "sample_id": label,
                    "surface_x": ab44,
                    "surface_y": acol,
                    "n_cells": int(mask.sum()),
                    "spearman_r": float(r_sp),
                    "spearman_p": float(p_sp),
                    "pseudoreplication_note": "Single-cell surface correlation within 1 PDX mouse (Mouse 72/73 of 1 donor PDLTC-CR; n_mice=2).",
                }
            )
    return pd.DataFrame(rows)


def run_phase7_pseudoreplication_and_cohort_audit(
    *,
    settings: AppSettings | None = None,
) -> dict[str, Any]:
    """Audit all B-ALL validation cohorts at true biological unit level with strict pseudoreplication controls."""
    cfg = settings or get_settings()
    p7_dir = cfg.reports_dir / "phase7"
    p7_dir.mkdir(parents=True, exist_ok=True)
    raw_p5 = cfg.raw_data_dir / "geo" / "phase5"
    raw_p6 = cfg.raw_data_dir / "geo" / "phase6"

    rows: list[dict[str, Any]] = []

    # 1. GSE191007 pseudobulk (697, NALM6, Reh; n=3 BCP-ALL lines)
    g191_df = compute_gse191007_pseudobulk_contrasts(cfg)
    if not g191_df.empty:
        rows.extend(g191_df.to_dict(orient="records"))

    # 2. GSE212591 (6 independent KMT2A-r ALL cell lines: CL1..CL6 paired C vs AZ and C vs DE)
    p212 = raw_p6 / "GSE212591_tmm_counts.txt.gz"
    if p212.exists():
        m212 = _extract_target_rows_delimited(p212, sep="\t", target_genes=TARGET_PANEL_SET, normalize_cpm_log2=False)
        for trt_code, cname in (("AZ", "Phase7_Azacitidine_LinePseudobulk_KMT2A_ALL"), ("DE", "Phase7_Decitabine_LinePseudobulk_KMT2A_ALL")):
            batch_212: list[dict[str, Any]] = []
            for g in TARGET_PANEL_20:
                if g not in m212.index:
                    continue
                va, vb = [], []
                for cl in _GSE212591_CELL_LINES:
                    ca = [c for c in m212.columns if c.startswith(f"{cl}_{trt_code}")]
                    cb = [c for c in m212.columns if c.startswith(f"{cl}_C")]
                    if ca and cb:
                        va.append(float(m212.loc[g, ca].mean()))
                        vb.append(float(m212.loc[g, cb].mean()))
                st = compute_paired_unit_statistics(np.array(va), np.array(vb))
                batch_212.append(
                    {
                        "dataset_accession": "GSE212591",
                        "contrast": cname,
                        "unit_definition": "Independent KMT2A-r ALL cell line (CL1..CL6; 3 reps/arm averaged)",
                        "gene_symbol": g,
                        "is_target_antigen": g in ANTIGEN_PANEL,
                        "is_b_all_context": True,
                        "analysis_design": "paired_cell_line_pseudobulk",
                        "excluded_from_validation_score": False,
                        "pseudoreplication_flag": "OK_BIOLOGICAL_LINE_PSEUDOBULK",
                        **st,
                        "sample_level_p_value": st["paired_t_p"],
                        "experimental_note": "PMID 36380143: paired 6-line mean log2(TMM+1) eliminating within-line replicate inflation.",
                    }
                )
            _apply_fdr_and_append(rows, batch_212)

    # 3. GSE221273 (12 genetically matched B-ALL lines paired Control vs MALT1 MI-2)
    p221 = raw_p6 / "GSE221273_ControlvsMi2.geneExpressionCounts.tsv.gz"
    if p221.exists():
        m221 = _extract_target_rows_delimited(p221, sep="\t", target_genes=TARGET_PANEL_SET, normalize_cpm_log2=True)
        batch_221: list[dict[str, Any]] = []
        for g in TARGET_PANEL_20:
            if g not in m221.index:
                continue
            va, vb = [], []
            for _, p_ctrl, p_mi2 in _GSE221273_PAIR_PREFIXES:
                ca = next((c for c in m221.columns if p_mi2 in c), None)
                cb = next((c for c in m221.columns if p_ctrl in c), None)
                if ca and cb:
                    va.append(float(m221.loc[g, ca]))
                    vb.append(float(m221.loc[g, cb]))
            st = compute_paired_unit_statistics(np.array(va), np.array(vb))
            batch_221.append(
                {
                    "dataset_accession": "GSE221273",
                    "contrast": "Phase7_MALT1_MI2_MatchedPairs_12_BALL_Lines",
                    "unit_definition": "Matched human B-ALL cell line (n=12 lines)",
                    "gene_symbol": g,
                    "is_target_antigen": g in ANTIGEN_PANEL,
                    "is_b_all_context": True,
                    "analysis_design": "paired_cell_line_matched",
                    "excluded_from_validation_score": False,
                    "pseudoreplication_flag": "OK_MATCHED_CELL_LINES_N12",
                    **st,
                    "sample_level_p_value": st["paired_t_p"],
                    "experimental_note": "PMID 37767562: matched-pair t-test across 12 human B-ALL cell lines.",
                }
            )
        _apply_fdr_and_append(rows, batch_221)

    # 4. GSE78234 (3 B-ALL cell lines: SEM, KOPN8, REH; Panobinostat vs Control)
    p782 = raw_p5 / "GSE78234_series_matrix.txt.gz"
    gpl570 = raw_p5 / "GPL570.annot.gz"
    if p782.exists() and gpl570.exists():
        pmap = _parse_gpl570_probe_map(gpl570, TARGET_PANEL_SET)
        m782, meta782 = _parse_geo_series_matrix_with_meta(p782, probe_to_genes=pmap)
        gsms = meta782.get("!Sample_geo_accession", [])
        srcs = meta782.get("!Sample_source_name_ch1", [])
        trts = meta782.get("!Sample_characteristics_ch1_0", [])
        if len(gsms) == len(srcs) == len(trts):
            batch_782: list[dict[str, Any]] = []
            b_lines = ("SEM", "KOPN8", "REH")
            for g in TARGET_PANEL_20:
                if g not in m782.index:
                    continue
                va, vb = [], []
                for ln in b_lines:
                    ca = [gs for gs, s, t in zip(gsms, srcs, trts) if gs in m782.columns and ln in s and "LBH589" in t]
                    cb = [gs for gs, s, t in zip(gsms, srcs, trts) if gs in m782.columns and ln in s and "Control" in t]
                    if ca and cb:
                        va.append(float(m782.loc[g, ca].mean()))
                        vb.append(float(m782.loc[g, cb].mean()))
                st = compute_paired_unit_statistics(np.array(va), np.array(vb))
                batch_782.append(
                    {
                        "dataset_accession": "GSE78234",
                        "contrast": "Phase7_Panobinostat_LinePseudobulk_BALL",
                        "unit_definition": "Independent B-ALL cell line (SEM, KOPN8, REH; 4 reps/arm averaged)",
                        "gene_symbol": g,
                        "is_target_antigen": g in ANTIGEN_PANEL,
                        "is_b_all_context": True,
                        "analysis_design": "paired_cell_line_pseudobulk",
                        "excluded_from_validation_score": False,
                        "pseudoreplication_flag": "OK_BIOLOGICAL_LINE_PSEUDOBULK",
                        **st,
                        "sample_level_p_value": st["paired_t_p"],
                        "experimental_note": "PMID 28690313: Jurkat excluded; paired line-level mean log2 RMA across SEM, KOPN8, REH.",
                    }
                )
            _apply_fdr_and_append(rows, batch_782)

    # 5. GSE225754 (3 B-ALL lines: NALM6, REH, SUP-B15; shIKZF1 vs WT)
    p225 = raw_p5 / "GSE225754_RAW.tar"
    if p225.exists():
        m225, meta225 = _process_gse225754_tar(p225, TARGET_PANEL_SET)
        batch_225: list[dict[str, Any]] = []
        for g in TARGET_PANEL_20:
            if g not in m225.index:
                continue
            va, vb = [], []
            for cl in ("NALM6", "REH", "SUP-B15"):
                ca = meta225[(meta225["cell_line"] == cl) & (meta225["group"] == "IKZF1_KD")]["sample_id"].tolist()
                cb = meta225[(meta225["cell_line"] == cl) & (meta225["group"] == "WT_CTRL")]["sample_id"].tolist()
                if ca and cb:
                    va.append(float(m225.loc[g, ca].mean()))
                    vb.append(float(m225.loc[g, cb].mean()))
            st = compute_paired_unit_statistics(np.array(va), np.array(vb))
            batch_225.append(
                {
                    "dataset_accession": "GSE225754",
                    "contrast": "Phase7_shIKZF1_LinePseudobulk_BALL",
                    "unit_definition": "Independent B-ALL cell line (NALM6, REH, SUP-B15; 2 reps/arm averaged)",
                    "gene_symbol": g,
                    "is_target_antigen": g in ANTIGEN_PANEL,
                    "is_b_all_context": True,
                    "analysis_design": "paired_cell_line_pseudobulk",
                    "excluded_from_validation_score": False,
                    "pseudoreplication_flag": "OK_BIOLOGICAL_LINE_PSEUDOBULK",
                    **st,
                    "sample_level_p_value": st["paired_t_p"],
                    "experimental_note": "PMID 40268897: paired cell-line pseudobulk mean log2 RNA across NALM6, REH, SUP-B15.",
                }
            )
        _apply_fdr_and_append(rows, batch_225)

    # 6. GSE34880 primary patient subset only (n=3 Vorinostat patients vs n=3 untreated pre-B ALL patients)
    p348 = raw_p5 / "GSE34880_series_matrix.txt.gz"
    if p348.exists() and gpl570.exists():
        pmap = _parse_gpl570_probe_map(gpl570, TARGET_PANEL_SET)
        m348_raw, meta348 = _parse_geo_series_matrix_with_meta(p348, probe_to_genes=pmap)
        m348 = np.log2(np.maximum(m348_raw, 0.0) + 1.0) if (not m348_raw.empty and float(m348_raw.max().max()) > 50.0) else m348_raw
        gsms = meta348.get("!Sample_geo_accession", [])
        titles = meta348.get("!Sample_title", [])
        if len(gsms) == len(titles):
            pat_vor = [gs for gs, t in zip(gsms, titles) if gs in m348.columns and "ALL patient" in t and "vorinostat" in t.lower()]
            pat_ctrl = [gs for gs, t in zip(gsms, titles) if gs in m348.columns and "ALL patient" in t and "vorinostat" not in t.lower()]
            if len(pat_vor) >= 2 and len(pat_ctrl) >= 2:
                batch_348: list[dict[str, Any]] = []
                for g in TARGET_PANEL_20:
                    if g not in m348.index:
                        continue
                    cmp = two_group_comparison(m348.loc[g, pat_vor].to_numpy(dtype=float), m348.loc[g, pat_ctrl].to_numpy(dtype=float))
                    batch_348.append(
                        {
                            "dataset_accession": "GSE34880",
                            "contrast": "Phase7_Vorinostat_PrimaryPatient_Only_BALL",
                            "unit_definition": "Unpaired primary pediatric pre-B ALL patients (n=3 vs n=3; Reh dose series separated)",
                            "gene_symbol": g,
                            "is_target_antigen": g in ANTIGEN_PANEL,
                            "is_b_all_context": True,
                            "analysis_design": "unpaired_primary_patient_welch",
                            "excluded_from_validation_score": False,
                            "pseudoreplication_flag": "OK_PRIMARY_PATIENTS_SMALL_N3",
                            "n_biological_units": len(pat_vor) + len(pat_ctrl),
                            "mean_a": cmp["mean_group_a"],
                            "mean_b": cmp["mean_group_b"],
                            "log2_fc_a_vs_b": cmp["log2_fc_a_vs_b"],
                            "sd_diff": float("nan"),
                            "ci95_low": cmp["ci95_low"],
                            "ci95_high": cmp["ci95_high"],
                            "paired_t_p": float("nan"),
                            "sample_level_p_value": cmp["welch_p_value"],
                            "experimental_note": "PMID 22496163: separates primary patients (n=3 vs 3) from Reh/RS4;11 cell-line dose replicates.",
                        }
                    )
                _apply_fdr_and_append(rows, batch_348)

    # 7. GSE302493 Mouse 60/62/63 paired CD44+ vs CD44- sorted bulk RNA-seq
    cd44_df = _compute_gse302493_cd44_sorted_pdx(cfg)
    if not cd44_df.empty:
        cd44_df.to_csv(p7_dir / "phase7_gse302493_cd44_sorted_validation.csv", index=False)
        rows.extend(cd44_df[cd44_df["gene_symbol"] != "CD44"].to_dict(orient="records"))
    else:
        pd.DataFrame().to_csv(p7_dir / "phase7_gse302493_cd44_sorted_validation.csv", index=False)

    # 8. GSE302493 AbSeq CD44:L178 surface correlation addendum
    cd44_ab_df = _compute_gse302493_cd44_abseq_addendum(cfg)
    cd44_ab_df.to_csv(p7_dir / "phase7_gse302493_cd44_abseq_addendum.csv", index=False)

    # 9. GSE176418 Pseudoreplication Flag (n=1 vs n=1 co-culture dish -> inferential p suppressed!)
    p176 = raw_p6 / "GSE176418_052721_countmatrix_scRNAseq.csv.gz"
    if p176.exists():
        m176 = _extract_target_rows_delimited(p176, sep=",", target_genes=TARGET_PANEL_SET, normalize_cpm_log2=True)
        cols_cart = [c for c in m176.columns if "CART_NALM6" in c]
        cols_ctrl = [c for c in m176.columns if "Tcell_NALM6" in c]
        for g in TARGET_PANEL_20:
            if g not in m176.index or not cols_cart or not cols_ctrl:
                continue
            ma = float(m176.loc[g, cols_cart].mean())
            mb = float(m176.loc[g, cols_ctrl].mean())
            rows.append(
                {
                    "dataset_accession": "GSE176418",
                    "contrast": "Phase7_CART19_vs_Tcell_NALM6_DescriptivePseudobulk",
                    "unit_definition": "1 co-culture experiment per arm (728 SMART-seq2 cells = 1 vs 1 biological unit)",
                    "gene_symbol": g,
                    "is_target_antigen": g in ANTIGEN_PANEL,
                    "is_b_all_context": True,
                    "analysis_design": "descriptive_pseudobulk_only_n1_vs_1",
                    "excluded_from_validation_score": True,
                    "pseudoreplication_flag": "PSEUDOREPLICATED_SINGLE_EXPERIMENT_EXCLUDED",
                    "n_biological_units": 2,
                    "mean_a": ma,
                    "mean_b": mb,
                    "log2_fc_a_vs_b": ma - mb,
                    "sd_diff": float("nan"),
                    "ci95_low": float("nan"),
                    "ci95_high": float("nan"),
                    "paired_t_p": float("nan"),
                    "sample_level_p_value": float("nan"),
                    "sample_level_adj_p_value": float("nan"),
                    "experimental_note": "Cell-level p-values suppressed (n_experiments=1 per arm); descriptive mean LFC only.",
                }
            )

    sample_df = pd.DataFrame(rows)
    sample_csv = p7_dir / "phase7_sample_level_ball_validation.csv"
    sample_df.to_csv(sample_csv, index=False)

    # Pseudoreplication & Replication Unit Register across Phases 5-7
    audit_records = [
        {"dataset_accession": "GSE191007", "n_biological_units": 3, "unit_type": "BCP-ALL cell lines (697, NALM6, Reh)", "n_observations": 33, "status": "VALID_PAIRED_LINE_PSEUDOBULK", "excluded_from_inferential_scoring": False},
        {"dataset_accession": "GSE225754", "n_biological_units": 3, "unit_type": "B-ALL cell lines (NALM6, REH, SUP-B15)", "n_observations": 12, "status": "VALID_PAIRED_LINE_PSEUDOBULK", "excluded_from_validation_score": False},
        {"dataset_accession": "GSE78234", "n_biological_units": 3, "unit_type": "B-ALL cell lines (SEM, KOPN8, REH; Jurkat excluded)", "n_observations": 24, "status": "VALID_PAIRED_LINE_PSEUDOBULK", "excluded_from_validation_score": False},
        {"dataset_accession": "GSE34880", "n_biological_units": 6, "unit_type": "Primary pre-B ALL patients (n=3 vs 3; Reh doses separated)", "n_observations": 14, "status": "VALID_SMALL_PATIENT_COHORT", "excluded_from_validation_score": False},
        {"dataset_accession": "GSE212591", "n_biological_units": 6, "unit_type": "KMT2A-r ALL cell lines (CL1..CL6; 3 reps/arm)", "n_observations": 54, "status": "VALID_PAIRED_LINE_PSEUDOBULK", "excluded_from_validation_score": False},
        {"dataset_accession": "GSE221273", "n_biological_units": 12, "unit_type": "Matched human B-ALL cell lines (Control vs MI-2)", "n_observations": 24, "status": "VALID_MATCHED_CELL_LINE_PAIRS", "excluded_from_validation_score": False},
        {"dataset_accession": "GSE304223", "n_biological_units": 1, "unit_type": "Single B-ALL cell line (NALM-6; 3 vs 3 dish replicates)", "n_observations": 6, "status": "SINGLE_LINE_TECHNICAL_REPLICATES", "excluded_from_validation_score": False},
        {"dataset_accession": "GSE176418", "n_biological_units": 2, "unit_type": "1 CAR-T vs 1 Ctrl-T co-culture dish (728 single cells)", "n_observations": 728, "status": "PSEUDOREPLICATED_SINGLE_EXPERIMENT_EXCLUDED", "excluded_from_validation_score": True},
        {"dataset_accession": "GSE302493_AbSeq", "n_biological_units": 2, "unit_type": "2 PDX mice (M72, M73) from 1 donor PDLTC-CR", "n_observations": 42999, "status": "LOW_BIOLOGICAL_N_PDX_SURFACEOME", "excluded_from_validation_score": False},
        {"dataset_accession": "GSE302493_CD44_Sorted", "n_biological_units": 3, "unit_type": "3 matched PDX mice (M60, M62, M63) sorted CD44+/CD44-", "n_observations": 6, "status": "VALID_PAIRED_PDX_MICE", "excluded_from_validation_score": False},
    ]
    # Normalize key spelling consistently
    for a in audit_records:
        if "excluded_from_inferential_scoring" in a:
            a["excluded_from_validation_score"] = a.pop("excluded_from_inferential_scoring")
    audit_df = pd.DataFrame(audit_records)
    audit_csv = p7_dir / "phase7_pseudoreplication_audit.csv"
    audit_df.to_csv(audit_csv, index=False)

    return {
        "sample_level_df": sample_df,
        "sample_level_csv": str(sample_csv),
        "pseudoreplication_df": audit_df,
        "pseudoreplication_csv": str(audit_csv),
        "cd44_sorted_df": cd44_df,
        "cd44_abseq_df": cd44_ab_df,
    }


def validate_phase7_predictions_against_ball(
    *,
    cellgemma_predictions_df: pd.DataFrame,
    sample_level_ball_df: pd.DataFrame,
    settings: AppSettings | None = None,
    output_csv: Path | None = None,
) -> dict[str, Any]:
    """Compare executed CellGemma predictions against sample-level non-pseudoreplicated B-ALL benchmarks."""
    cfg = settings or get_settings()
    p7_dir = cfg.reports_dir / "phase7"
    if output_csv is None:
        p7_dir.mkdir(parents=True, exist_ok=True)
    else:
        output_csv.parent.mkdir(parents=True, exist_ok=True)

    pairings = [
        ("CRISPR_KD_ZNF143_jurkat", "GSE191007", "Phase7_sgZNF143_vs_sgROSA_LinePseudobulk_BCP_ALL", "Genetic KD (jurkat T-ALL vs 3 BCP-ALL lines 697/NALM6/Reh)", 3),
        ("CRISPR_KD_NUDT21_jurkat", "GSE191007", "Phase7_sgNUDT21_vs_ROSA_LinePseudobulk_BCP_ALL", "Genetic KD (jurkat T-ALL vs 3 BCP-ALL lines 697/NALM6/Reh)", 3),
        ("DRUG_Panobinostat_tahoe", "GSE78234", "Phase7_Panobinostat_LinePseudobulk_BALL", "Small molecule (tahoe solid tumor vs 3 B-ALL lines SEM/KOPN8/REH)", 3),
        ("DRUG_Decitabine_tahoe", "GSE212591", "Phase7_Decitabine_LinePseudobulk_KMT2A_ALL", "Small molecule (tahoe solid tumor vs 6 KMT2A-r ALL lines)", 6),
        ("DRUG_5_Azacytidine_tahoe", "GSE212591", "Phase7_Azacitidine_LinePseudobulk_KMT2A_ALL", "Small molecule (tahoe solid tumor vs 6 KMT2A-r ALL lines)", 6),
    ]

    executed_cg = (
        cellgemma_predictions_df[cellgemma_predictions_df["execution_status"] == "executed"].copy()
        if (cellgemma_predictions_df is not None and not cellgemma_predictions_df.empty)
        else pd.DataFrame()
    )

    val_rows: list[dict[str, Any]] = []
    for pid, acc, cname, ctx_desc, n_bio in pairings:
        sub_exp = (
            sample_level_ball_df[
                (sample_level_ball_df["dataset_accession"] == acc)
                & (sample_level_ball_df["contrast"] == cname)
                & (sample_level_ball_df["gene_symbol"].isin(ANTIGEN_PANEL))
                & (sample_level_ball_df["excluded_from_validation_score"] == False)  # noqa: E712
            ]
            if (sample_level_ball_df is not None and not sample_level_ball_df.empty)
            else pd.DataFrame()
        )
        sub_cg = executed_cg[executed_cg["perturbation_id"] == pid] if not executed_cg.empty else pd.DataFrame()
        exp_cd19 = (
            float(sub_exp[sub_exp["gene_symbol"] == "CD19"]["log2_fc_a_vs_b"].iloc[0])
            if (not sub_exp.empty and "gene_symbol" in sub_exp.columns and not sub_exp[sub_exp["gene_symbol"] == "CD19"].empty)
            else float("nan")
        )

        if sub_cg.empty:
            val_rows.append(
                {
                    "perturbation_id": pid,
                    "benchmark_accession": acc,
                    "benchmark_contrast": cname,
                    "n_biological_units": n_bio,
                    "context_comparison": ctx_desc,
                    "decoder_b_all_compatible": False,
                    "evaluation_status": "not_executed",
                    "n_paired_antigens": 0,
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
                    "note": "CellGemma cloud GPU inference not executed (0 executed rows); non-pseudoreplicated B-ALL benchmark ready.",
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
                sp = spearmanr(yp, ye)
                pe = pearsonr(yp, ye)
                r_sp, p_sp = float(sp.statistic), float(sp.pvalue)
                r_pe, p_pe = float(pe.statistic), float(pe.pvalue)
            else:
                r_sp = p_sp = r_pe = p_pe = float("nan")
            dir_ag = float((np.sign(yp) == np.sign(ye)).mean())
            mae = float(np.mean(np.abs(yp - ye)))
            rmse = float(np.sqrt(np.mean((yp - ye) ** 2)))
            st_lbl = "evaluated_out_of_context"
            note = "Cross-context benchmark only (out-of-context decoder vs sample-level B-ALL RNA)."
        elif n_pairs > 0:
            yp = valid_pairs["predicted_log2_fc"].to_numpy(dtype=float)
            ye = valid_pairs["log2_fc_a_vs_b"].to_numpy(dtype=float)
            r_sp = p_sp = r_pe = p_pe = float("nan")
            dir_ag = float((np.sign(yp) == np.sign(ye)).mean())
            mae = float(np.mean(np.abs(yp - ye)))
            rmse = float(np.sqrt(np.mean((yp - ye) ** 2)))
            st_lbl = "insufficient_pairs_for_correlation"
            note = f"Only {n_pairs} paired gene(s); correlation omitted (<4 paired genes to avoid misleading correlation)."
        else:
            r_sp = p_sp = r_pe = p_pe = dir_ag = mae = rmse = float("nan")
            st_lbl = "no_overlapping_genes"
            note = "No overlapping antigen measurements."

        m19 = valid_pairs[valid_pairs["target_antigen"] == "CD19"]
        val_rows.append(
            {
                "perturbation_id": pid,
                "benchmark_accession": acc,
                "benchmark_contrast": cname,
                "n_biological_units": n_bio,
                "context_comparison": ctx_desc,
                "decoder_b_all_compatible": False,
                "evaluation_status": st_lbl,
                "n_paired_antigens": n_pairs,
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

    vdf = pd.DataFrame(val_rows)
    out_csv = output_csv if output_csv is not None else (p7_dir / "phase7_prediction_validation.csv")
    vdf.to_csv(out_csv, index=False)
    return {"validation_df": vdf, "validation_csv": str(out_csv)}
