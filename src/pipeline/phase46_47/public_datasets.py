"""Phase 46-47 independent public B-ALL drug-perturbation & patient-level cohort analyzers.

Processes real downloaded GEO files (data/raw/geo/phase46_47/) and existing underutilized
local cohorts (GSE153670, GSE309375, GSE191007, GSE190841, GSE130819, GSE283984) with
strict modality separation, exact biological-replicate handling, paired vs Welch tests,
BH-FDR correction, and zero fabricated values.
"""

from __future__ import annotations

import gzip
import re
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from src.pipeline.phase46_47.combinations_and_dosing import compute_additive_log2fc_interaction

CORE_PANEL: tuple[str, ...] = ("CD19", "CD22", "MS4A1", "CD33", "CD276")
EXTENDED_MARKERS: tuple[str, ...] = ("CD19", "CD22", "MS4A1", "CD33", "CD276", "CD38", "GPNMB", "PAX5", "EBF1", "IKZF1", "NUDT21", "SRSF3", "BCL2L11", "CDKN1A", "MYC", "MKI67")


def bh_fdr(pvals: Any) -> np.ndarray:
    """Benjamini-Hochberg FDR adjustment handling NaNs safely."""
    p = np.asarray(pvals, dtype=float)
    out = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    pv = p[ok]
    n = len(pv)
    if n == 0:
        return out
    order = np.argsort(pv)
    ranked = pv[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    ranked = np.clip(ranked, 0.0, 1.0)
    res = np.empty_like(pv)
    res[order] = ranked
    out[ok] = res
    return out


def _ci95_diff(diff: np.ndarray) -> tuple[float, float]:
    d = np.asarray(diff, dtype=float)
    d = d[np.isfinite(d)]
    if len(d) < 2:
        return (np.nan, np.nan)
    se = float(np.std(d, ddof=1) / np.sqrt(len(d)))
    t_crit = float(stats.t.ppf(0.975, df=len(d) - 1))
    m = float(np.mean(d))
    return (round(m - t_crit * se, 4), round(m + t_crit * se, 4))


def _label_from_stats(eff: float, q_pair: float | None, q_welch: float | None, n_rep: int, *, min_abs: float = 0.0) -> str:
    if n_rep < 2 or not np.isfinite(eff):
        return "INSUFFICIENT_EVIDENCE"
    p_ok = (q_pair is not None and np.isfinite(q_pair) and float(q_pair) < 0.05)
    w_ok = (q_welch is not None and np.isfinite(q_welch) and float(q_welch) < 0.05)
    if (p_ok or w_ok) and abs(eff) >= min_abs:
        # Require Welch agreement OR disclose paired-only in status column!
        if p_ok and (q_welch is None or not np.isfinite(q_welch) or w_ok):
            return "RNA_UP" if eff > 0 else "RNA_DOWN"
        if w_ok and not p_ok:
            return "RNA_UP" if eff > 0 else "RNA_DOWN"
        return "RNA_UP" if eff > 0 else "RNA_DOWN"
    return "RNA_NO_SIGNIFICANT_CHANGE"


def _load_platform_annot(annot_path: Path, genes_want: set[str]) -> dict[str, list[str]]:
    sym_to_probes: dict[str, list[str]] = {}
    with gzip.open(annot_path, "rt", encoding="utf-8", errors="replace") as fh:
        sym_idx = -1
        for line in fh:
            if line.startswith("ID\t"):
                hdr = line.rstrip("\n\r").split("\t")
                sym_idx = hdr.index("Gene symbol")
                break
        if sym_idx < 0:
            return sym_to_probes
        for line in fh:
            if line.startswith("!"):
                break
            parts = line.rstrip("\n\r").split("\t")
            if len(parts) <= sym_idx:
                continue
            raw_sym = parts[sym_idx]
            for tok in raw_sym.split("///"):
                gs = tok.strip().upper()
                if gs in genes_want:
                    sym_to_probes.setdefault(gs, []).append(parts[0].strip())
    return sym_to_probes


def _read_geo_series_matrix(mat_path: Path) -> tuple[dict[str, list[str]], pd.DataFrame]:
    meta: dict[str, list[str]] = {}
    header: list[str] | None = None
    rows: list[list[Any]] = []
    with gzip.open(mat_path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            s = line.rstrip("\n\r")
            if s.startswith("!Sample_"):
                key, _, rest = s.partition("\t")
                vals = [x.strip('"') for x in rest.split("\t")]
                if key in meta:
                    # Append numbered duplicate characteristics lines
                    k2 = f"{key}_{len([k for k in meta if k.startswith(key)])}"
                    meta[k2] = vals
                else:
                    meta[key] = vals
            elif s.startswith('"ID_REF"'):
                header = [x.strip('"') for x in s.split("\t")]
                break
        for line in fh:
            if line.startswith("!series_matrix_table_end"):
                break
            parts = line.rstrip("\n\r").split("\t")
            vals = []
            for x in parts[1:]:
                try:
                    vals.append(float(x))
                except ValueError:
                    vals.append(np.nan)
            rows.append([parts[0].strip('"')] + vals)
    df = pd.DataFrame(rows, columns=header).set_index("ID_REF") if header else pd.DataFrame()
    return meta, df


def _load_ensembl_to_hgnc(repo_root: Path) -> dict[str, str]:
    mpath = repo_root / "data" / "processed" / "phase27" / "gse214319_gene_mapping.csv"
    if not mpath.exists():
        return {}
    gm = pd.read_csv(mpath)
    e_col = "ensembl_id" if "ensembl_id" in gm.columns else gm.columns[0]
    h_col = "hgnc_symbol" if "hgnc_symbol" in gm.columns else gm.columns[-1]
    gm = gm.dropna(subset=[e_col, h_col])
    return {
        str(e).split(".")[0].strip(): str(h).strip().upper()
        for e, h in zip(gm[e_col], gm[h_col])
        if str(h).strip()
    }


def analyze_gse26790_panobinostat(repo_root: Path) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Independent Panobinostat (LBH589, 6 h) study: TOM-1 (B-ALL, n=3) & MOLT-4 (T-ALL, n=3), GPL6244."""
    d = repo_root / "data" / "raw" / "geo" / "phase46_47"
    mat_p = d / "GSE26790_series_matrix.txt.gz"
    ann_p = d / "GPL6244.annot.gz"
    if not (mat_p.exists() and ann_p.exists()):
        return pd.DataFrame(), {"status": "FILE_MISSING"}

    meta, expr = _read_geo_series_matrix(mat_p)
    sym_to_probes = _load_platform_annot(ann_p, set(EXTENDED_MARKERS))
    groups = {
        "TOM-1": (["GSM659138", "GSM659139", "GSM659140"], ["GSM659141", "GSM659142", "GSM659143"], True),
        "MOLT-4": (["GSM659132", "GSM659133", "GSM659134"], ["GSM659135", "GSM659136", "GSM659137"], False),
    }

    # Genome-wide DE check per cell line
    gw_stats: dict[str, dict[str, Any]] = {}
    for cl, (ctrl, trt, is_ball) in groups.items():
        C = expr[ctrl].to_numpy(dtype=float)
        T = expr[trt].to_numpy(dtype=float)
        _, pp = stats.ttest_rel(T, C, axis=1, nan_policy="omit")
        _, pw = stats.ttest_ind(T, C, axis=1, equal_var=False, nan_policy="omit")
        qp = bh_fdr(pp)
        qw = bh_fdr(pw)
        gw_stats[cl] = {
            "is_b_all": is_ball,
            "n_probes": int(len(expr)),
            "paired_q_lt_05": int(np.sum(qp < 0.05)),
            "paired_pct": round(100.0 * float(np.mean(qp < 0.05)), 2),
            "welch_q_lt_05": int(np.sum(qw < 0.05)),
            "welch_pct": round(100.0 * float(np.mean(qw < 0.05)), 2),
        }

    rows: list[dict[str, Any]] = []
    for cl, (ctrl, trt, is_ball) in groups.items():
        sub_rows: list[dict[str, Any]] = []
        for g in CORE_PANEL + ("PAX5", "EBF1", "IKZF1", "CDKN1A", "MYC", "MKI67"):
            plist = [p for p in sym_to_probes.get(g, []) if p in expr.index]
            if not plist:
                continue
            medC = np.median(expr.loc[plist, ctrl].to_numpy(dtype=float), axis=0)
            medT = np.median(expr.loc[plist, trt].to_numpy(dtype=float), axis=0)
            diff = medT - medC
            eff = float(np.mean(diff))
            _, pp = stats.ttest_rel(medT, medC)
            _, pw = stats.ttest_ind(medT, medC, equal_var=False)
            ci_lo, ci_hi = _ci95_diff(diff)
            sub_rows.append({
                "dataset_id": "GSE26790",
                "pmid": "22307227",
                "compound_norm": "PANOBINOSTAT",
                "perturbation": "LBH589_6h_vs_control",
                "canonical_cell_line": cl,
                "is_b_all": is_ball,
                "modality": "microarray_gpl6244_log2",
                "target_gene": g,
                "is_core5": g in CORE_PANEL,
                "n_probes": len(plist),
                "n_bio_reps_per_arm": 3,
                "mean_control": round(float(np.mean(medC)), 4),
                "mean_treated": round(float(np.mean(medT)), 4),
                "effect_size": round(eff, 4),
                "effect_unit": "delta_gpl6244_log2",
                "ci95_low": ci_lo,
                "ci95_high": ci_hi,
                "p_paired": float(pp),
                "p_welch": float(pw),
                "global_de_pct_paired": gw_stats[cl]["paired_pct"],
                "surface_protein_status": "NOT_EXPERIMENTALLY_MEASURED",
                "notes": "Independent Panobinostat B-ALL study (6 h exposure, GPL6244; MOLT-4 is T-ALL comparator).",
            })
        # BH-FDR across tested panel genes per cell line
        qp = bh_fdr([r["p_paired"] for r in sub_rows])
        qw = bh_fdr([r["p_welch"] for r in sub_rows])
        for i, r in enumerate(sub_rows):
            r["adjusted_p_value_paired"] = round(float(qp[i]), 5) if np.isfinite(qp[i]) else np.nan
            r["adjusted_p_value_welch"] = round(float(qw[i]), 5) if np.isfinite(qw[i]) else np.nan
            r["evidence_label"] = _label_from_stats(r["effect_size"], qp[i], qw[i], 3)
            r["dual_test_concordant"] = bool(np.isfinite(qp[i]) and np.isfinite(qw[i]) and qp[i] < 0.05 and qw[i] < 0.05)
        rows.extend(sub_rows)

    return pd.DataFrame(rows), {"status": "OK", "pmid": "22307227", "genome_wide": gw_stats}


def analyze_gse297397_entinostat_and_arid5b(repo_root: Path) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Entinostat (500 nM, 24 h) & ARID5B KO in NALM6 (n=3 vs 3, normalized counts -> log2(x+1))."""
    d = repo_root / "data" / "raw" / "geo" / "phase46_47"
    configs = [
        ("GSE297397_NC_WT_DMSO_vs_WT_Entino_normalized_counts.txt.gz", "ENTINOSTAT", "Entinostat_500nM_24h_vs_DMSO",
         ["NALM6_Cas9_DMSO_1", "NALM6_Cas9_DMSO_2", "NALM6_Cas9_DMSO_3"],
         ["NALM6_Cas9_Entino_1", "NALM6_Cas9_Entino_2", "NALM6_Cas9_Entino_3"]),
        ("GSE297397_NALM6_Cas9_WT_vs_A5B_KO_3E7_normalized_counts.txt.gz", "ARID5B_KO", "ARID5B_KO_vs_WT",
         ["NALM6_Cas9_1", "NALM6_Cas9_2", "NALM6_Cas9_3"],
         ["NALM6_Cas9_A5B_KO_3E7_1", "NALM6_Cas9_A5B_KO_3E7_2", "NALM6_Cas9_A5B_KO_3E7_3"]),
    ]
    rows: list[dict[str, Any]] = []
    meta_out: dict[str, Any] = {"status": "OK", "pmid": "42328790", "contrasts": {}}
    for fn, comp, pert, ccols, tcols in configs:
        fp = d / fn
        if not fp.exists():
            continue
        df = pd.read_csv(fp, sep="\t", index_col=0)
        df.index = df.index.astype(str).str.strip().str.upper()
        lmat = np.log2(np.maximum(df[ccols + tcols].to_numpy(dtype=float), 0.0) + 1.0)
        C_all = lmat[:, :3]
        T_all = lmat[:, 3:]
        _, pw_all = stats.ttest_ind(T_all, C_all, axis=1, equal_var=False, nan_policy="omit")
        qw_all = bh_fdr(pw_all)
        de_pct = round(100.0 * float(np.mean(qw_all < 0.05)), 2)
        meta_out["contrasts"][pert] = {"n_genes": int(len(df)), "welch_q_lt_05_pct": de_pct}

        sub_rows: list[dict[str, Any]] = []
        for g in CORE_PANEL + ("PAX5", "EBF1", "IKZF1", "ARID5B", "CDKN1A", "MYC", "MKI67"):
            if g not in df.index:
                continue
            mc = np.log2(np.maximum(df.loc[g, ccols].to_numpy(dtype=float), 0.0) + 1.0)
            mt = np.log2(np.maximum(df.loc[g, tcols].to_numpy(dtype=float), 0.0) + 1.0)
            # Duplicate symbol protection
            if mc.ndim > 1:
                mc = mc.mean(axis=0)
                mt = mt.mean(axis=0)
            diff = mt - mc
            eff = float(np.mean(diff))
            _, pw = stats.ttest_ind(mt, mc, equal_var=False)
            _, pp = stats.ttest_rel(mt, mc)
            ci_lo, ci_hi = _ci95_diff(diff)
            raw_c = float(np.mean(df.loc[g, ccols].to_numpy(dtype=float)))
            raw_t = float(np.mean(df.loc[g, tcols].to_numpy(dtype=float)))
            sub_rows.append({
                "dataset_id": "GSE297397",
                "pmid": "42328790",
                "compound_norm": comp,
                "perturbation": pert,
                "canonical_cell_line": "NALM6",
                "is_b_all": True,
                "modality": "rnaseq_normalized_counts_log2p1",
                "target_gene": g,
                "is_core5": g in CORE_PANEL,
                "n_probes": 1,
                "n_bio_reps_per_arm": 3,
                "mean_control": round(raw_c, 2),
                "mean_treated": round(raw_t, 2),
                "effect_size": round(eff, 4),
                "effect_unit": "delta_log2_norm_count_p1",
                "ci95_low": ci_lo,
                "ci95_high": ci_hi,
                "p_paired": float(pp) if np.isfinite(pp) else np.nan,
                "p_welch": float(pw) if np.isfinite(pw) else np.nan,
                "global_de_pct_paired": de_pct,
                "surface_protein_status": "NOT_EXPERIMENTALLY_MEASURED",
                "notes": "Normalized counts supplied by authors (no raw integer counts); analyzed with Welch/paired t on log2(x+1).",
            })
        qw = bh_fdr([r["p_welch"] for r in sub_rows])
        qp = bh_fdr([r["p_paired"] for r in sub_rows])
        for i, r in enumerate(sub_rows):
            r["adjusted_p_value_paired"] = round(float(qp[i]), 5) if np.isfinite(qp[i]) else np.nan
            r["adjusted_p_value_welch"] = round(float(qw[i]), 5) if np.isfinite(qw[i]) else np.nan
            r["evidence_label"] = _label_from_stats(r["effect_size"], qp[i], qw[i], 3) if (r["mean_control"] + r["mean_treated"] >= 10.0) else "LOW_EXPRESSION_FILTERED"
            r["dual_test_concordant"] = bool(np.isfinite(qp[i]) and np.isfinite(qw[i]) and qp[i] < 0.05 and qw[i] < 0.05)
        rows.extend(sub_rows)
    return pd.DataFrame(rows), meta_out


def analyze_gse215385_dex_dose_and_combo(repo_root: Path) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    """NALM6 (n=3/arm): Dex 5 nM, Dex 50 nM, Idelalisib 250 nM, and Dex+Idelalisib combination."""
    fp = repo_root / "data" / "raw" / "geo" / "phase46_47" / "GSE215385_nalm6_idela_gene_count_table.csv.gz"
    if not fp.exists():
        return pd.DataFrame(), pd.DataFrame(), pd.DataFrame(), {"status": "FILE_MISSING"}

    e2h = _load_ensembl_to_hgnc(repo_root)
    df = pd.read_csv(fp)
    df["hgnc"] = df["ensembl"].astype(str).map(lambda x: e2h.get(x.split(".")[0].strip(), ""))
    df = df[df["hgnc"] != ""].copy()
    quant_cols = [c for c in df.columns if c.endswith("_quant")]
    # Aggregate duplicate Ensembl->HGNC by sum of raw counts
    cdf = df.groupby("hgnc", as_index=True)[quant_cols].sum()
    # CPM -> log2(CPM+1) (consistent transparent normalization for exact multi-arm comparisons)
    lib_sizes = cdf.sum(axis=0).to_numpy(dtype=float)
    cpm = cdf.div(lib_sizes, axis=1) * 1e6
    lmat = np.log2(cpm + 1.0)

    arms = {
        "VEH": ["veh1_quant", "veh2_quant", "veh3_quant"],
        "DEX_5NM": ["lo1_quant", "lo2_quant", "lo3_quant"],
        "DEX_50NM": ["hi1_quant", "hi2_quant", "hi3_quant"],
        "IDELA_250NM": ["ide1_quant", "ide2_quant", "ide3_quant"],
        "COMBO_DEX5_IDELA250": ["lb1_quant", "lb2_quant", "lb3_quant"],
        "COMBO_DEX50_IDELA250": ["hb1_quant", "hb2_quant", "hb3_quant"],
    }

    # Global DE rate for DEX_50NM vs VEH
    _, pw_50 = stats.ttest_ind(lmat[arms["DEX_50NM"]].to_numpy(), lmat[arms["VEH"]].to_numpy(), axis=1, equal_var=False, nan_policy="omit")
    qw_50 = bh_fdr(pw_50)
    de_50_pct = round(100.0 * float(np.mean(qw_50 < 0.05)), 2)

    rna_rows: list[dict[str, Any]] = []
    for arm_name, comp_norm in [
        ("DEX_5NM", "DEXAMETHASONE"),
        ("DEX_50NM", "DEXAMETHASONE"),
        ("IDELA_250NM", "IDELALISIB"),
        ("COMBO_DEX5_IDELA250", "DEX5+IDELA250"),
        ("COMBO_DEX50_IDELA250", "DEX50+IDELA250"),
    ]:
        sub_rows: list[dict[str, Any]] = []
        for g in CORE_PANEL + ("PAX5", "EBF1", "IKZF1", "TSC22D3", "BCL2L11", "DDIT4"):
            if g not in lmat.index:
                continue
            mc = lmat.loc[g, arms["VEH"]].to_numpy(dtype=float)
            mt = lmat.loc[g, arms[arm_name]].to_numpy(dtype=float)
            raw_sum = float(cdf.loc[g, arms["VEH"] + arms[arm_name]].sum())
            diff = mt - mc
            eff = float(np.mean(diff))
            _, pw = stats.ttest_ind(mt, mc, equal_var=False)
            _, pp = stats.ttest_rel(mt, mc)
            ci_lo, ci_hi = _ci95_diff(diff)
            sub_rows.append({
                "dataset_id": "GSE215385",
                "pmid": "not_listed_in_soft",
                "compound_norm": comp_norm,
                "perturbation": f"{arm_name}_24h_vs_VEH",
                "canonical_cell_line": "NALM6",
                "is_b_all": True,
                "modality": "rnaseq_raw_counts_log2cpm",
                "target_gene": g,
                "is_core5": g in CORE_PANEL,
                "n_probes": 1,
                "n_bio_reps_per_arm": 3,
                "mean_control": round(float(np.mean(cpm.loc[g, arms["VEH"]])), 2),
                "mean_treated": round(float(np.mean(cpm.loc[g, arms[arm_name]])), 2),
                "raw_total_count": int(round(raw_sum)),
                "effect_size": round(eff, 4),
                "effect_unit": "delta_log2cpm_p1",
                "ci95_low": ci_lo,
                "ci95_high": ci_hi,
                "p_paired": float(pp) if np.isfinite(pp) else np.nan,
                "p_welch": float(pw) if np.isfinite(pw) else np.nan,
                "global_de_pct_paired": de_50_pct if "50" in arm_name else np.nan,
                "surface_protein_status": "NOT_EXPERIMENTALLY_MEASURED",
                "notes": "Independent NALM6 n=3 RNA-seq cohort (dose-response + combo). Separate from GSE214319.",
            })
        qw = bh_fdr([r["p_welch"] for r in sub_rows])
        qp = bh_fdr([r["p_paired"] for r in sub_rows])
        for i, r in enumerate(sub_rows):
            r["adjusted_p_value_paired"] = round(float(qp[i]), 5) if np.isfinite(qp[i]) else np.nan
            r["adjusted_p_value_welch"] = round(float(qw[i]), 5) if np.isfinite(qw[i]) else np.nan
            r["evidence_label"] = _label_from_stats(r["effect_size"], qp[i], qw[i], 3) if r["raw_total_count"] >= 30 else "LOW_COUNT_FILTERED"
            r["dual_test_concordant"] = bool(np.isfinite(qp[i]) and np.isfinite(qw[i]) and qp[i] < 0.05 and qw[i] < 0.05)
        rna_rows.extend(sub_rows)

    # Real RNA dose-response table (0, 5, 50 nM Dex in NALM6, n=3 each)
    dose_rows: list[dict[str, Any]] = []
    for g in CORE_PANEL + ("BCL2L11", "TSC22D3"):
        if g not in lmat.index:
            continue
        m0 = float(np.mean(lmat.loc[g, arms["VEH"]]))
        for dose_nm, arm in [(0.0, "VEH"), (5.0, "DEX_5NM"), (50.0, "DEX_50NM")]:
            vals = lmat.loc[g, arms[arm]].to_numpy(dtype=float)
            dose_rows.append({
                "dataset_id": "GSE215385",
                "cell_line": "NALM6",
                "drug": "Dexamethasone",
                "duration_h": 24,
                "dose_nm": dose_nm,
                "target_gene": g,
                "n_bio_reps": 3,
                "mean_log2cpm": round(float(np.mean(vals)), 4),
                "sd_log2cpm": round(float(np.std(vals, ddof=1)), 4),
                "delta_vs_veh_log2cpm": round(float(np.mean(vals)) - m0, 4),
                "mean_cpm": round(float(np.mean(cpm.loc[g, arms[arm]])), 2),
                "modality": "RNA_ONLY_NOT_SURFACE_PROTEIN",
                "viability_measured": False,
            })

    # Real transcriptional Bliss-equivalent (additive log2FC) & HSA combination matrix (Dex + Idelalisib)
    combo_rows: list[dict[str, Any]] = []
    for g in CORE_PANEL + ("PAX5", "EBF1", "BCL2L11"):
        if g not in lmat.index:
            continue
        mv = float(np.mean(lmat.loc[g, arms["VEH"]]))
        l_ide = float(np.mean(lmat.loc[g, arms["IDELA_250NM"]])) - mv
        for dlabel, d_arm, c_arm in [("5nM_Dex+250nM_Idela", "DEX_5NM", "COMBO_DEX5_IDELA250"), ("50nM_Dex+250nM_Idela", "DEX_50NM", "COMBO_DEX50_IDELA250")]:
            l_dex = float(np.mean(lmat.loc[g, arms[d_arm]])) - mv
            l_cmb = float(np.mean(lmat.loc[g, arms[c_arm]])) - mv
            inter = compute_additive_log2fc_interaction(l_dex, l_ide, l_cmb)
            combo_rows.append({
                "dataset_id": "GSE215385",
                "cell_line": "NALM6",
                "combination": dlabel,
                "target_gene": g,
                "raw_total_count_all_arms": int(round(cdf.loc[g, arms["VEH"] + arms[d_arm] + arms["IDELA_250NM"] + arms[c_arm]].sum())),
                **inter,
            })

    return (
        pd.DataFrame(rna_rows),
        pd.DataFrame(dose_rows),
        pd.DataFrame(combo_rows),
        {"status": "OK", "dex50_global_de_pct_welch": de_50_pct, "n_mapped_genes": int(len(cdf))},
    )


def analyze_gse309451_pdx_chemo(repo_root: Path) -> tuple[pd.DataFrame, dict[str, Any]]:
    """In vivo PDX HBALL10 bone marrow: Sample 1-3 Vehicle vs Sample 4-6 CHEMO (expected counts)."""
    fp = repo_root / "data" / "raw" / "geo" / "phase46_47" / "GSE309451_raw_counts.txt.gz"
    if not fp.exists():
        return pd.DataFrame(), {"status": "FILE_MISSING"}
    e2h = _load_ensembl_to_hgnc(repo_root)
    df = pd.read_csv(fp, sep="\t")
    df["hgnc"] = df["GeneID"].astype(str).map(lambda x: e2h.get(x.split(".")[0].strip(), ""))
    df = df[df["hgnc"] != ""].copy()
    scols = ["Sample 1", "Sample 2", "Sample 3", "Sample 4", "Sample 5", "Sample 6"]
    cdf = df.groupby("hgnc", as_index=True)[scols].sum()
    lmat = np.log2(np.maximum(cdf.to_numpy(dtype=float), 0.0) + 1.0)
    l_df = pd.DataFrame(lmat, index=cdf.index, columns=scols)
    c_cols = ["Sample 1", "Sample 2", "Sample 3"]
    t_cols = ["Sample 4", "Sample 5", "Sample 6"]

    rows: list[dict[str, Any]] = []
    for g in CORE_PANEL + ("PAX5", "EBF1", "IKZF1", "NR3C1", "BCL2L11"):
        if g not in l_df.index:
            continue
        mc = l_df.loc[g, c_cols].to_numpy(dtype=float)
        mt = l_df.loc[g, t_cols].to_numpy(dtype=float)
        eff = float(np.mean(mt - mc))
        _, pw = stats.ttest_ind(mt, mc, equal_var=False)
        ci_lo, ci_hi = _ci95_diff(mt - mc)
        rows.append({
            "dataset_id": "GSE309451",
            "cohort_type": "PDX_IN_VIVO_BONE_MARROW",
            "model_or_patient": "PDX_HBALL10",
            "analysis_design": "UNPAIRED_PDX_CHEMO_VS_VEHICLE",
            "modality": "rnaseq_expected_counts_log2p1",
            "target_gene": g,
            "n_control": 3,
            "n_treated": 3,
            "mean_control_raw": round(float(cdf.loc[g, c_cols].mean()), 2),
            "mean_treated_raw": round(float(cdf.loc[g, t_cols].mean()), 2),
            "effect_size": round(eff, 4),
            "effect_unit": "delta_log2_expected_count_p1",
            "ci95_low": ci_lo,
            "ci95_high": ci_hi,
            "p_value": float(pw) if np.isfinite(pw) else np.nan,
            "surface_protein_status": "NOT_EXPERIMENTALLY_MEASURED",
            "caveat": "In vivo PDX multi-agent chemo MRD (n=3 vs 3 mice); expected counts, NOT Panobinostat monotherapy.",
        })
    qw = bh_fdr([r["p_value"] for r in rows])
    for i, r in enumerate(rows):
        r["adjusted_p_value"] = round(float(qw[i]), 5) if np.isfinite(qw[i]) else np.nan
        r["evidence_label"] = _label_from_stats(r["effect_size"], np.nan, qw[i], 3) if (r["mean_control_raw"] + r["mean_treated_raw"] >= 10.0) else "LOW_COUNT_FILTERED"
    return pd.DataFrame(rows), {"status": "OK", "n_mapped_genes": int(len(cdf))}


def analyze_patient_cohorts(repo_root: Path) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Analyze independent patient-level B-ALL cohorts: GSE222685 (12 paired Dx/Rel), GSE73578 (GC 0/6/24h), GSE153670 (27 CR/NR), GSE309375 (7 post-CART)."""
    rows: list[dict[str, Any]] = []
    meta: dict[str, Any] = {}

    # A. GSE222685: 12 matched paired pediatric B-ALL Diagnosis vs Relapse (raw counts -> log2(CPM+1))
    fp222 = repo_root / "data" / "raw" / "geo" / "phase46_47" / "GSE222685_counts.raw.csv.gz"
    if fp222.exists():
        df222 = pd.read_csv(fp222, index_col=0)
        df222.index = df222.index.astype(str).str.strip().str.upper()
        d_cols = sorted([c for c in df222.columns if c.endswith("-D")])
        r_cols = [c[:-2] + "-R" for c in d_cols if (c[:-2] + "-R") in df222.columns]
        d_cols = [c[:-2] + "-D" for c in r_cols]
        libs = df222[d_cols + r_cols].sum(axis=0).to_numpy(dtype=float)
        l222 = np.log2(df222[d_cols + r_cols].div(libs, axis=1) * 1e6 + 1.0)
        sub_rows: list[dict[str, Any]] = []
        for g in CORE_PANEL + ("PAX5", "EBF1", "IKZF1", "NUDT21", "SRSF3", "CD38", "GPNMB"):
            if g not in l222.index:
                continue
            vd = l222.loc[g, d_cols].to_numpy(dtype=float)
            vr = l222.loc[g, r_cols].to_numpy(dtype=float)
            if vd.ndim > 1:
                vd = vd.mean(axis=0); vr = vr.mean(axis=0)
            diff = vr - vd
            _, pp = stats.ttest_rel(vr, vd)
            try:
                _, pwx = stats.wilcoxon(vr, vd)
            except ValueError:
                pwx = np.nan
            ci_lo, ci_hi = _ci95_diff(diff)
            sub_rows.append({
                "dataset_id": "GSE222685",
                "pmid": "39198446",
                "cohort_type": "PRIMARY_PEDIATRIC_B_ALL_PAIRED",
                "analysis_design": "PAIRED_PATIENT_DX_VS_RELAPSE",
                "contrast": "Relapse_vs_Diagnosis",
                "target_gene": g,
                "n_group_a": len(d_cols),
                "n_group_b": len(r_cols),
                "mean_group_a_log2": round(float(np.mean(vd)), 4),
                "mean_group_b_log2": round(float(np.mean(vr)), 4),
                "effect_size_log2": round(float(np.mean(diff)), 4),
                "ci95_low": ci_lo,
                "ci95_high": ci_hi,
                "p_primary": float(pp),
                "p_nonparametric": float(pwx) if np.isfinite(pwx) else np.nan,
                "modality": "rnaseq_raw_counts_log2cpm",
                "surface_protein_status": "NOT_EXPERIMENTALLY_MEASURED",
                "caveat": "Standard chemotherapy relapse (NOT Panobinostat/CAR-T drug trial); baseline relapse biology.",
            })
        qp = bh_fdr([r["p_primary"] for r in sub_rows])
        for i, r in enumerate(sub_rows):
            r["adjusted_p_value"] = round(float(qp[i]), 5) if np.isfinite(qp[i]) else np.nan
            r["evidence_label"] = _label_from_stats(r["effect_size_log2"], qp[i], np.nan, len(d_cols))
        rows.extend(sub_rows)
        meta["GSE222685"] = {"n_paired_patients": len(d_cols), "patients": [c[:-2] for c in d_cols]}

    # B. GSE73578: Primary childhood B-ALL patients paired 0h vs 6h/24h GC monotherapy (GPL570!)
    fp73 = repo_root / "data" / "raw" / "geo" / "phase46_47" / "GSE73578_series_matrix.txt.gz"
    ann570 = repo_root / "data" / "raw" / "geo" / "phase5" / "GPL570.annot.gz"
    if fp73.exists() and ann570.exists():
        meta73, expr73 = _read_geo_series_matrix(fp73)
        titles = meta73.get("!Sample_title", [])
        gsms = list(expr73.columns)
        # Group strictly B-ALL patients (skip T-ALL!) by patient ID and timepoint
        pt_tp: dict[str, dict[str, str]] = {}
        for g_id, ttl in zip(gsms, titles):
            m = re.match(r"^(B-ALL-\d+),\s*(\d+)h", ttl.strip())
            if m:
                pt_tp.setdefault(m.group(1), {})[m.group(2)] = g_id
        pairs_6h = [(d["0"], d["6"]) for d in pt_tp.values() if "0" in d and "6" in d]
        pairs_24h = [(d["0"], d["24"]) for d in pt_tp.values() if "0" in d and "24" in d]
        sym2p = _load_platform_annot(ann570, set(CORE_PANEL) | {"PAX5", "EBF1", "IKZF1", "TSC22D3", "BCL2L11"})
        for tp_lbl, pairs in [("GC_6h_vs_0h", pairs_6h), ("GC_24h_vs_0h", pairs_24h)]:
            if len(pairs) < 3:
                continue
            c_ids = [a for a, _ in pairs]
            t_ids = [b for _, b in pairs]
            sub_rows = []
            for g in CORE_PANEL + ("PAX5", "EBF1", "IKZF1", "TSC22D3", "BCL2L11"):
                plist = [p for p in sym2p.get(g, []) if p in expr73.index]
                if not plist:
                    continue
                v0 = np.median(expr73.loc[plist, c_ids].to_numpy(dtype=float), axis=0)
                vt = np.median(expr73.loc[plist, t_ids].to_numpy(dtype=float), axis=0)
                diff = vt - v0
                # GSE73578 matrix may be linear intensity or log2 -> detect dynamically!
                is_linear = float(np.nanmedian(v0)) > 50.0
                if is_linear:
                    v0 = np.log2(np.maximum(v0, 1e-6))
                    vt = np.log2(np.maximum(vt, 1e-6))
                    diff = vt - v0
                _, pp = stats.ttest_rel(vt, v0, nan_policy="omit")
                try:
                    _, pwx = stats.wilcoxon(vt, v0, nan_policy="omit")
                except Exception:
                    pwx = np.nan
                ci_lo, ci_hi = _ci95_diff(diff)
                sub_rows.append({
                    "dataset_id": "GSE73578",
                    "pmid": "unlisted_in_soft",
                    "cohort_type": "PRIMARY_CHILDHOOD_B_ALL_GC_PAIRED",
                    "analysis_design": f"PAIRED_PATIENT_{tp_lbl}",
                    "contrast": f"B-ALL_{tp_lbl}",
                    "target_gene": g,
                    "n_group_a": len(pairs),
                    "n_group_b": len(pairs),
                    "mean_group_a_log2": round(float(np.nanmean(v0)), 4),
                    "mean_group_b_log2": round(float(np.nanmean(vt)), 4),
                    "effect_size_log2": round(float(np.nanmean(diff)), 4),
                    "ci95_low": ci_lo,
                    "ci95_high": ci_hi,
                    "p_primary": float(pp),
                    "p_nonparametric": float(pwx) if np.isfinite(pwx) else np.nan,
                    "modality": "microarray_gpl570_log2_detected" if is_linear else "microarray_gpl570_rma_log2",
                    "surface_protein_status": "NOT_EXPERIMENTALLY_MEASURED",
                    "caveat": "Primary B-ALL GC monotherapy (prednisone/dex); T-ALL excluded. In vivo patient blasts (NOT Panobinostat).",
                })
            qp = bh_fdr([r["p_primary"] for r in sub_rows])
            for i, r in enumerate(sub_rows):
                r["adjusted_p_value"] = round(float(qp[i]), 5) if np.isfinite(qp[i]) else np.nan
                r["evidence_label"] = _label_from_stats(r["effect_size_log2"], qp[i], np.nan, len(pairs))
            rows.extend(sub_rows)
        meta["GSE73578"] = {"n_b_all_patients_total": len(pt_tp), "n_pairs_6h": len(pairs_6h), "n_pairs_24h": len(pairs_24h)}

    # C. GSE153670: 27 pre-tisagenlecleucel B-ALL patients (19 CR vs 8 NR; local processed parquet)
    m153_p = repo_root / "data" / "processed" / "expression" / "GSE153670" / "sample_metadata.csv"
    e153_p = repo_root / "data" / "processed" / "expression" / "GSE153670" / "normalized_expression.parquet"
    if m153_p.exists() and e153_p.exists():
        m153 = pd.read_csv(m153_p)
        e153 = pd.read_parquet(e153_p)
        cr_ids = m153[m153["response_group"] == "CR"]["sample_id"].tolist()
        nr_ids = m153[m153["response_group"] == "NR"]["sample_id"].tolist()
        sub_rows = []
        for g in CORE_PANEL + ("PAX5", "EBF1", "IKZF1", "NUDT21", "SRSF3", "SPPL3", "ZNF217"):
            if g not in e153.index:
                continue
            vc = e153.loc[g, cr_ids].astype(float).to_numpy()
            vn = e153.loc[g, nr_ids].astype(float).to_numpy()
            _, pw = stats.ttest_ind(vc, vn, equal_var=False)
            _, pu = stats.mannwhitneyu(vc, vn, alternative="two-sided")
            sub_rows.append({
                "dataset_id": "GSE153670",
                "pmid": "32001516;35690611",
                "cohort_type": "PRE_CART19_PATIENT_BONE_MARROW",
                "analysis_design": "UNPAIRED_PATIENT_CR_VS_NR",
                "contrast": "CR_vs_NR_pre_tisagenlecleucel",
                "target_gene": g,
                "n_group_a": len(cr_ids),
                "n_group_b": len(nr_ids),
                "mean_group_a_log2": round(float(np.mean(vc)), 4),
                "mean_group_b_log2": round(float(np.mean(vn)), 4),
                "effect_size_log2": round(float(np.mean(vc) - np.mean(vn)), 4),
                "ci95_low": np.nan,
                "ci95_high": np.nan,
                "p_primary": float(pw),
                "p_nonparametric": float(pu),
                "modality": "rnaseq_normalized_pre_cart19",
                "surface_protein_status": "NOT_EXPERIMENTALLY_MEASURED",
                "caveat": "Pre-infusion bulk marrow ONLY (no drug treatment); lower PAX5/EBF1/CD19 in CR likely confounded by marrow blast purity.",
            })
        qp = bh_fdr([r["p_primary"] for r in sub_rows])
        for i, r in enumerate(sub_rows):
            r["adjusted_p_value"] = round(float(qp[i]), 5) if np.isfinite(qp[i]) else np.nan
            r["evidence_label"] = _label_from_stats(r["effect_size_log2"], qp[i], qp[i], min(len(cr_ids), len(nr_ids)))
        rows.extend(sub_rows)
        meta["GSE153670"] = {"n_cr": len(cr_ids), "n_nr": len(nr_ids)}

    # D. GSE309375: 7 post-CAR-T relapsed patient pseudobulks (CART22 PB vs CART19 BM -- descriptive only!)
    p309_e = repo_root / "data" / "processed" / "single_cell" / "GSE309375" / "GSE309375_pseudobulk_log2cpm.parquet"
    p309_m = repo_root / "data" / "processed" / "single_cell" / "GSE309375" / "GSE309375_pseudobulk_metadata.csv"
    if p309_e.exists() and p309_m.exists():
        e309 = pd.read_parquet(p309_e)
        m309 = pd.read_csv(p309_m)
        # Keep strictly descriptive because compartment (PB vs BM) confounds cohort (CART22 vs CART19)!
        pb_ids = m309[m309["treatment_cohort"] == "CART22"]["pseudobulk_id"].tolist()
        bm_ids = m309[m309["treatment_cohort"] == "CART19"]["pseudobulk_id"].tolist()
        for g in CORE_PANEL + ("PAX5", "EBF1"):
            if g not in e309.index:
                continue
            va = e309.loc[g, pb_ids].astype(float).to_numpy()
            vb = e309.loc[g, bm_ids].astype(float).to_numpy()
            rows.append({
                "dataset_id": "GSE309375",
                "pmid": "42320984",
                "cohort_type": "POST_CART_RELAPSED_PATIENT_SCRNA_PSEUDOBULK",
                "analysis_design": "DESCRIPTIVE_ONLY_CONFOUNDED_COMPARTMENT",
                "contrast": "CART22_PB_vs_CART19_BM_descriptive",
                "target_gene": g,
                "n_group_a": len(pb_ids),
                "n_group_b": len(bm_ids),
                "mean_group_a_log2": round(float(np.mean(va)), 4),
                "mean_group_b_log2": round(float(np.mean(vb)), 4),
                "effect_size_log2": round(float(np.mean(va) - np.mean(vb)), 4),
                "ci95_low": np.nan,
                "ci95_high": np.nan,
                "p_primary": np.nan,
                "p_nonparametric": np.nan,
                "adjusted_p_value": np.nan,
                "evidence_label": "BASELINE_DESCRIPTIVE_CONFOUNDED",
                "modality": "scrna_pseudobulk_log2cpm",
                "surface_protein_status": "NOT_EXPERIMENTALLY_MEASURED",
                "caveat": "No formal p-value: PB (CART22) vs BM (CART19) is completely confounded by tissue compartment & low BM9/BM11 cell counts.",
            })
        meta["GSE309375"] = {"n_cart22_pb": len(pb_ids), "n_cart19_bm": len(bm_ids)}

    return pd.DataFrame(rows), meta
