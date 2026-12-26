"""Phase 49 independent patient-level & PDX validation (strictly anti-pseudoreplication)."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from src.pipeline.phase46_47.public_datasets import _load_platform_annot, _read_geo_series_matrix, bh_fdr


def analyze_gse73578_patient_trajectories(repo_root: Path) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Compute per-patient paired 0 h -> 6 h / 24 h log2 shifts in 37 primary childhood B-ALL patients (T-ALL excluded)."""
    mat_p = repo_root / "data" / "raw" / "geo" / "phase46_47" / "GSE73578_series_matrix.txt.gz"
    ann_p = repo_root / "data" / "raw" / "geo" / "phase5" / "GPL570.annot.gz"
    if not (mat_p.exists() and ann_p.exists()):
        return pd.DataFrame(), {"status": "FILE_MISSING"}

    meta, expr = _read_geo_series_matrix(mat_p)
    sym2p = _load_platform_annot(ann_p, {"CD19", "CD22", "MS4A1", "CD33", "PAX5", "EBF1", "IKZF1", "BCL2L11"})
    titles = meta.get("!Sample_title", [])
    gsms = meta.get("!Sample_geo_accession", list(expr.columns))

    # Parse patient ID + timepoint from sample titles (e.g., 'B-ALL patient X 0h' / '6h' / '24h')
    import re
    by_pt: dict[str, dict[str, str]] = {}
    for t, g in zip(titles, gsms):
        tu = str(t)
        if "T-ALL" in tu.upper() or "T ALL" in tu.upper():
            continue
        m_tp = re.search(r"\b(0|6|24)\s*h", tu, flags=re.IGNORECASE)
        if not m_tp:
            continue
        tp = f"{m_tp.group(1)}h"
        pid = re.sub(r"[\s_\-]*(0|6|24)\s*h.*$", "", tu, flags=re.IGNORECASE).strip()
        by_pt.setdefault(pid, {})[tp] = g

    gene_med = {}
    for g, plist in sym2p.items():
        keep = [p for p in plist if p in expr.index]
        if keep:
            gene_med[g] = pd.Series(np.median(expr.loc[keep].to_numpy(dtype=float), axis=0), index=expr.columns)

    traj_rows: list[dict[str, Any]] = []
    for pid, tp_map in sorted(by_pt.items()):
        if "0h" not in tp_map:
            continue
        g0 = tp_map["0h"]
        for tp in ("6h", "24h"):
            if tp not in tp_map:
                continue
            gt = tp_map[tp]
            for gene, ser in gene_med.items():
                if g0 in ser.index and gt in ser.index:
                    v0, vt = float(ser[g0]), float(ser[gt])
                    traj_rows.append({
                        "dataset_id": "GSE73578",
                        "patient_id": pid,
                        "time_point": tp,
                        "target_gene": gene,
                        "baseline_0h_log2": round(v0, 4),
                        "treated_log2": round(vt, 4),
                        "delta_log2_vs_0h": round(vt - v0, 4),
                        "treatment_class": "GLUCOCORTICOID_MONOTHERAPY_NOT_HDACI",
                        "surface_protein_status": "NOT_EXPERIMENTALLY_MEASURED",
                    })

    tdf = pd.DataFrame(traj_rows)
    resp_summary: dict[str, Any] = {}
    if not tdf.empty:
        for tp in ("6h", "24h"):
            sub = tdf[(tdf["time_point"] == tp) & (tdf["target_gene"] == "MS4A1")]
            if not sub.empty:
                d = sub["delta_log2_vs_0h"].to_numpy(dtype=float)
                resp_summary[f"MS4A1_{tp}"] = {
                    "n_patients": int(len(d)),
                    "median_delta_log2": round(float(np.median(d)), 4),
                    "mean_delta_log2": round(float(np.mean(d)), 4),
                    "pct_patients_up_ge_0_585": round(100.0 * float(np.mean(d >= 0.585)), 1),
                    "pct_patients_down_le_neg_0_585": round(100.0 * float(np.mean(d <= -0.585)), 1),
                }
    return tdf, {"status": "OK", "n_patients_paired_any": int(tdf["patient_id"].nunique()) if not tdf.empty else 0, "ms4a1_patient_heterogeneity": resp_summary}


def analyze_gse302493_cd44_bulk(repo_root: Path) -> pd.DataFrame:
    """Analyze GSE302493 adult B-ALL PDLTC CD44-neg vs CD44-pos bulk RNA (n=3 vs 3, progenitor hierarchy!)."""
    fp = repo_root / "data" / "raw" / "geo" / "phase49" / "GSE302493_Matrix_all_samples.csv.gz"
    if not fp.exists():
        return pd.DataFrame()
    usecols = ["Ensembl gene", "G1-neg_1", "G1-neg_2", "G1-neg_3", "G1-pos_1", "G1-pos_2", "G1-pos_3"]
    df = pd.read_csv(fp, sep=";", usecols=usecols)
    df["sym"] = df["Ensembl gene"].astype(str).str.strip().str.upper()
    s_cols = ["G1-neg_1", "G1-neg_2", "G1-neg_3", "G1-pos_1", "G1-pos_2", "G1-pos_3"]
    agg = df.groupby("sym", as_index=True)[s_cols].sum()
    cpm = agg.div(agg.sum(axis=0), axis=1) * 1e6
    lmat = np.log2(cpm + 1.0)
    ccols = ["G1-neg_1", "G1-neg_2", "G1-neg_3"]
    tcols = ["G1-pos_1", "G1-pos_2", "G1-pos_3"]

    rows: list[dict[str, Any]] = []
    for g in ("CD19", "CD22", "MS4A1", "CD33", "CD276", "CD38", "CD79A", "CD72", "CD81", "PAX5", "EBF1", "IKZF1", "CD44", "MKI67"):
        if g not in lmat.index:
            continue
        vc = lmat.loc[g, ccols].to_numpy(dtype=float)
        vt = lmat.loc[g, tcols].to_numpy(dtype=float)
        _, pw = stats.ttest_ind(vt, vc, equal_var=False)
        rows.append({
            "dataset_id": "GSE302493",
            "model": "Adult_B_ALL_PDLTC_CR_CD44pos_vs_CD44neg",
            "target_gene": g,
            "n_sorts_per_arm": 3,
            "mean_cd44neg_cpm": round(float(np.mean(cpm.loc[g, ccols])), 2),
            "mean_cd44pos_cpm": round(float(np.mean(cpm.loc[g, tcols])), 2),
            "delta_pos_minus_neg_log2cpm": round(float(np.mean(vt) - np.mean(vc)), 4),
            "p_welch": float(pw) if np.isfinite(pw) else np.nan,
            "surface_protein_status": "RNA_BULK_COMPONENT_ONLY",
            "note": "Progenitor/CD44 hierarchy comparison (untreated; NOT drug restoration).",
        })
    out = pd.DataFrame(rows)
    if not out.empty:
        out["q_welch"] = np.round(bh_fdr(out["p_welch"].to_numpy(dtype=float)), 5)
    return out


def build_consolidated_patient_pdx_table(repo_root: Path) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    """Aggregate patient-level & PDX-level cohorts cleanly without pseudoreplicating cells or mice."""
    p46_pat = pd.read_csv(repo_root / "reports" / "phase46_47" / "phase46_47_patient_cohorts_validation.csv")
    p46_pdx = pd.read_csv(repo_root / "reports" / "phase46_47" / "phase46_47_gse309451_pdx_validation.csv")
    p48_giv = pd.read_csv(repo_root / "reports" / "phase48" / "phase48_gse77270_givinostat_pdx.csv")
    p48_vor = pd.read_csv(repo_root / "reports" / "phase48" / "phase48_gse34880_vorinostat_patients.csv")
    traj_df, traj_meta = analyze_gse73578_patient_trajectories(repo_root)
    g302_bulk = analyze_gse302493_cd44_bulk(repo_root)

    rows: list[dict[str, Any]] = []
    # Summarize each cohort explicitly distinguishing n_independent_patients_or_pdx vs n_samples_or_cells
    core = {"CD19", "CD22", "MS4A1", "CD33", "CD276", "PAX5", "EBF1", "IKZF1"}
    for r in p46_pat[p46_pat["target_gene"].isin(core)].itertuples():
        ds = str(r.dataset_id)
        n_ind = int(r.n_group_a) if ds in ("GSE222685", "GSE73578") else (int(r.n_group_a) + int(r.n_group_b))
        rows.append({
            "dataset_id": ds, "cohort_type": str(r.cohort_type), "contrast": str(r.contrast),
            "target_gene": str(r.target_gene), "n_independent_patients_or_pdx": n_ind,
            "unit_of_inference": "PATIENT" if ds != "GSE309375" else "PATIENT_PSEUDOBULK_CONFOUNDED",
            "effect_log2": float(r.effect_size_log2), "q_value": float(r.adjusted_p_value) if pd.notna(r.adjusted_p_value) else np.nan,
            "evidence_label": str(r.evidence_label), "surface_protein_status": "NOT_EXPERIMENTALLY_MEASURED",
            "is_hdaci_drug_trial": False,
        })
    for r in p48_giv[p48_giv["target_gene"].isin(core)].itertuples():
        rows.append({
            "dataset_id": "GSE77270", "cohort_type": "CRLF2r_BCP_ALL_PDX_GIVINOSTAT_6H", "contrast": "Givinostat_0.2uM_vs_DMSO",
            "target_gene": str(r.target_gene), "n_independent_patients_or_pdx": 5,
            "unit_of_inference": "PAIRED_PDX_DONOR",
            "effect_log2": float(r.effect_size_log2), "q_value": float(r.q_paired),
            "evidence_label": str(r.evidence_label), "surface_protein_status": "NOT_EXPERIMENTALLY_MEASURED",
            "is_hdaci_drug_trial": True,
        })
    for r in p46_pdx[p46_pdx["target_gene"].isin(core)].itertuples():
        rows.append({
            "dataset_id": "GSE309451", "cohort_type": "IN_VIVO_PDX_HBALL10_CHEMO", "contrast": "CHEMO_vs_Vehicle",
            "target_gene": str(r.target_gene), "n_independent_patients_or_pdx": 1,  # 3 mice/arm = 1 PDX donor!
            "unit_of_inference": "MOUSE_REPS_OF_1_PDX_DONOR",
            "effect_log2": float(r.effect_size), "q_value": float(r.adjusted_p_value),
            "evidence_label": str(r.evidence_label), "surface_protein_status": "NOT_EXPERIMENTALLY_MEASURED",
            "is_hdaci_drug_trial": False,
        })
    for r in p48_vor[p48_vor["target_gene"].isin(core)].itertuples():
        rows.append({
            "dataset_id": "GSE34880", "cohort_type": "PRIMARY_ALL_VORINOSTAT_1uM", "contrast": "Vorinostat_1uM_vs_Ctrl",
            "target_gene": str(r.target_gene), "n_independent_patients_or_pdx": 3,
            "unit_of_inference": "PRIMARY_ALL_PAIR_EXPLORATORY",
            "effect_log2": float(r.effect_size_log2), "q_value": float(r.q_paired),
            "evidence_label": str(r.evidence_label), "surface_protein_status": "NOT_EXPERIMENTALLY_MEASURED",
            "is_hdaci_drug_trial": True,
        })
    for r in g302_bulk[g302_bulk["target_gene"].isin(core)].itertuples():
        rows.append({
            "dataset_id": "GSE302493", "cohort_type": "ADULT_BALL_PDLTC_CD44_HIERARCHY", "contrast": "CD44pos_vs_CD44neg",
            "target_gene": str(r.target_gene), "n_independent_patients_or_pdx": 1,  # sorted replicates from 1 PDLTC model
            "unit_of_inference": "SORT_REPS_OF_1_PDLTC_MODEL",
            "effect_log2": float(r.delta_pos_minus_neg_log2cpm), "q_value": float(r.q_welch),
            "evidence_label": "RNA_UP" if (r.q_welch < 0.05 and r.delta_pos_minus_neg_log2cpm > 0) else ("RNA_DOWN" if r.q_welch < 0.05 else "RNA_NO_SIGNIFICANT_CHANGE"),
            "surface_protein_status": "NOT_EXPERIMENTALLY_MEASURED",
            "is_hdaci_drug_trial": False,
        })

    return pd.DataFrame(rows), traj_df, {"gse73578_traj": traj_meta, "gse302493_bulk_rows": int(len(g302_bulk))}
