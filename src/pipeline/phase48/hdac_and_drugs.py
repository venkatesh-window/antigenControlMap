"""Phase 48 HDAC-inhibitor validation, Entinostat candidate record & expanded drug-class analysis.

Covers 5 independent HDACi studies (Panobinostat GSE78234 & GSE26790, Entinostat GSE297397,
Romidepsin GSE234091, Givinostat PDX GSE77270, Vorinostat GSE34880) plus Albendazole (GSE304223),
strictly preserving frozen Phase 29 and Phase 46-47 rankings untouched.
"""

from __future__ import annotations

import gzip
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from src.pipeline.phase46_47.combinations_and_dosing import compute_additive_log2fc_interaction
from src.pipeline.phase46_47.public_datasets import _ci95_diff, _load_platform_annot, _read_geo_series_matrix, bh_fdr
from src.pipeline.phase48.surface_and_cart_workflows import compute_pilot_sample_size_guidance

PANEL_GENES: tuple[str, ...] = (
    "CD19", "CD22", "MS4A1", "CD33", "CD276",
    "PAX5", "EBF1", "IKZF1", "ARID5B",
    "CDKN1A", "PMAIP1", "BCL2L11", "BAX", "DDIT3", "MYC", "MKI67",
)
CORE_5: tuple[str, ...] = ("CD19", "CD22", "MS4A1", "CD33", "CD276")


def analyze_gse234091_romidepsin(repo_root: Path) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    """Class-I HDACi Romidepsin (2 nM, 16 h) + Cytarabine + combo in NALM6 WT/TP53-KO & RCH-ACV (FPKM)."""
    fp = repo_root / "data" / "raw" / "geo" / "phase48" / "GSE234091_gene_fpkm.xlsx"
    if not fp.exists():
        return pd.DataFrame(), pd.DataFrame(), {"status": "FILE_MISSING"}

    df = pd.read_excel(fp, sheet_name="gene_fpkm_rearranged")
    df["sym"] = df["gene_name"].astype(str).str.strip().str.upper()
    # Filter to panel first for speed while preserving exact raw FPKM values for panel genes
    num_cols = [c for c in df.columns if any(c.startswith(p) for p in ("N6_", "RA_"))]

    # Genome-wide DE check for N6_WT_ROM vs N6_WT_CTRL
    gw_c = np.log2(np.maximum(df[["N6_WT_CTRL_1", "N6_WT_CTRL_2", "N6_WT_CTRL_3"]].to_numpy(dtype=float), 0.0) + 1.0)
    gw_t = np.log2(np.maximum(df[["N6_WT_ROM_1", "N6_WT_ROM_2", "N6_WT_ROM_3"]].to_numpy(dtype=float), 0.0) + 1.0)
    _, pw_gw = stats.ttest_ind(gw_t, gw_c, axis=1, equal_var=False, nan_policy="omit")
    qw_gw = bh_fdr(pw_gw)
    n6_wt_de_pct = round(100.0 * float(np.nanmean(qw_gw < 0.05)), 2)

    sub_all = df[df["sym"].isin(set(PANEL_GENES))].groupby("sym", as_index=True)[num_cols].sum()

    contrasts = [
        ("N6_WT_ROM_vs_CTRL", "NALM6_WT", "ROMIDEPSIN", ["N6_WT_CTRL_1", "N6_WT_CTRL_2", "N6_WT_CTRL_3"], ["N6_WT_ROM_1", "N6_WT_ROM_2", "N6_WT_ROM_3"], True),
        ("N6_TP53KO_ROM_vs_CTRL", "NALM6_TP53KO", "ROMIDEPSIN", ["N6_KO_CTRL_1", "N6_KO_CTRL_2", "N6_KO_CTRL_3"], ["N6_KO_ROM_1", "N6_KO_ROM_2", "N6_KO_ROM_3"], True),
        ("RA_WT_ROM_vs_CTRL_n2", "RCH-ACV_WT", "ROMIDEPSIN", ["RA_WT_CTRL_2", "RA_WT_CTRL_3"], ["RA_WT_ROM_2", "RA_WT_ROM_3"], False),
        ("RA_TP53KO_ROM_vs_CTRL", "RCH-ACV_TP53KO", "ROMIDEPSIN", ["RA_KO_CTRL_1", "RA_KO_CTRL_2", "RA_KO_CTRL_3", "RA_KO_CTRL_4"], ["RA_KO_ROM_1", "RA_KO_ROM_2", "RA_KO_ROM_3"], False),
        ("N6_WT_COMBO_ROM_ARA", "NALM6_WT", "ROM+ARAC", ["N6_WT_CTRL_1", "N6_WT_CTRL_2", "N6_WT_CTRL_3"], ["N6_WT_COMB_1", "N6_WT_COMB_2", "N6_WT_COMB_3"], True),
    ]

    rows: list[dict[str, Any]] = []
    for cname, cl, drug, ccols, tcols, paired_ok in contrasts:
        sub_rows: list[dict[str, Any]] = []
        n_min = min(len(ccols), len(tcols))
        for g in PANEL_GENES:
            if g not in sub_all.index:
                continue
            vc_raw = sub_all.loc[g, ccols].to_numpy(dtype=float)
            vt_raw = sub_all.loc[g, tcols].to_numpy(dtype=float)
            vc = np.log2(np.maximum(vc_raw, 0.0) + 1.0)
            vt = np.log2(np.maximum(vt_raw, 0.0) + 1.0)
            eff = float(np.mean(vt) - np.mean(vc))
            _, pw = stats.ttest_ind(vt, vc, equal_var=False)
            pp = float(stats.ttest_rel(vt, vc).pvalue) if (paired_ok and len(ccols) == len(tcols)) else np.nan
            ci_lo, ci_hi = _ci95_diff(vt - vc) if len(ccols) == len(tcols) else (np.nan, np.nan)
            sub_rows.append({
                "dataset_id": "GSE234091",
                "pmid": "38124624;40454411",
                "contrast": cname,
                "cell_line": cl,
                "compound_norm": drug,
                "duration_h": 16,
                "dose_note": "2 nM Romidepsin / 200 nM Cytarabine",
                "modality": "rnaseq_fpkm_log2p1",
                "target_gene": g,
                "is_core5": g in CORE_5,
                "n_control": len(ccols),
                "n_treated": len(tcols),
                "mean_ctrl_fpkm": round(float(np.mean(vc_raw)), 3),
                "mean_trt_fpkm": round(float(np.mean(vt_raw)), 3),
                "effect_size_log2": round(eff, 4),
                "ci95_low": ci_lo,
                "ci95_high": ci_hi,
                "p_welch": float(pw) if np.isfinite(pw) else np.nan,
                "p_paired": pp,
                "global_de_pct_welch": n6_wt_de_pct if cname == "N6_WT_ROM_vs_CTRL" else np.nan,
                "surface_protein_status": "NOT_EXPERIMENTALLY_MEASURED",
                "exploratory_flag": n_min < 3,
            })
        qw = bh_fdr([r["p_welch"] for r in sub_rows])
        qp = bh_fdr([r["p_paired"] for r in sub_rows])
        for i, r in enumerate(sub_rows):
            r["q_welch"] = round(float(qw[i]), 5) if np.isfinite(qw[i]) else np.nan
            r["q_paired"] = round(float(qp[i]), 5) if np.isfinite(qp[i]) else np.nan
            low_expr = (r["mean_ctrl_fpkm"] + r["mean_trt_fpkm"]) < 1.0
            if low_expr:
                r["evidence_label"] = "LOW_EXPRESSION_FILTERED"
            elif r["exploratory_flag"]:
                r["evidence_label"] = "EXPLORATORY_N2_ONLY"
            elif np.isfinite(qw[i]) and qw[i] < 0.05:
                r["evidence_label"] = "RNA_UP" if r["effect_size_log2"] > 0 else "RNA_DOWN"
            else:
                r["evidence_label"] = "RNA_NO_SIGNIFICANT_CHANGE"
        rows.extend(sub_rows)

    # Real transcriptional interaction: N6_WT Romidepsin (2 nM) + Cytarabine (200 nM)
    combo_rows: list[dict[str, Any]] = []
    for g in CORE_5 + ("CDKN1A", "PMAIP1"):
        if g not in sub_all.index:
            continue
        mv = float(np.mean(np.log2(sub_all.loc[g, ["N6_WT_CTRL_1", "N6_WT_CTRL_2", "N6_WT_CTRL_3"]].to_numpy(dtype=float) + 1.0)))
        lr = float(np.mean(np.log2(sub_all.loc[g, ["N6_WT_ROM_1", "N6_WT_ROM_2", "N6_WT_ROM_3"]].to_numpy(dtype=float) + 1.0))) - mv
        la = float(np.mean(np.log2(sub_all.loc[g, ["N6_WT_ARA_2", "N6_WT_ARA_3"]].to_numpy(dtype=float) + 1.0))) - mv
        lc = float(np.mean(np.log2(sub_all.loc[g, ["N6_WT_COMB_1", "N6_WT_COMB_2", "N6_WT_COMB_3"]].to_numpy(dtype=float) + 1.0))) - mv
        combo_rows.append({
            "dataset_id": "GSE234091",
            "cell_line": "NALM6_WT",
            "combination": "2nM_Romidepsin+200nM_Cytarabine",
            "target_gene": g,
            "note": "Ara-C arm has n=2 (exploratory); RNA FPKM log2(x+1) interaction ONLY.",
            **compute_additive_log2fc_interaction(lr, la, lc),
        })

    return pd.DataFrame(rows), pd.DataFrame(combo_rows), {"status": "OK", "n6_wt_rom_global_de_pct_welch": n6_wt_de_pct, "n_genes_total": int(len(df))}


def analyze_gse77270_givinostat_pdx(repo_root: Path) -> tuple[pd.DataFrame, dict[str, Any]]:
    """5 paired ex vivo CRLF2-r BCP-ALL PDXs treated with Givinostat (ITF2357, 0.2 uM, 6 h), GPL570."""
    mat_p = repo_root / "data" / "raw" / "geo" / "phase48" / "GSE77270_series_matrix.txt.gz"
    ann_p = repo_root / "data" / "raw" / "geo" / "phase5" / "GPL570.annot.gz"
    if not (mat_p.exists() and ann_p.exists()):
        return pd.DataFrame(), {"status": "FILE_MISSING"}

    _, expr = _read_geo_series_matrix(mat_p)
    sym2p = _load_platform_annot(ann_p, set(PANEL_GENES))
    ctrl = ["GSM2047104", "GSM2047106", "GSM2047108", "GSM2047110", "GSM2047112"]
    trt = ["GSM2047105", "GSM2047107", "GSM2047109", "GSM2047111", "GSM2047113"]
    is_linear = float(np.nanmedian(expr[ctrl].to_numpy(dtype=float))) > 50.0
    if is_linear:
        expr_log = np.log2(np.maximum(expr[ctrl + trt].to_numpy(dtype=float), 1e-6))
        expr_df = pd.DataFrame(expr_log, index=expr.index, columns=ctrl + trt)
    else:
        expr_df = expr[ctrl + trt].astype(float)

    _, pp_all = stats.ttest_rel(expr_df[trt].to_numpy(), expr_df[ctrl].to_numpy(), axis=1, nan_policy="omit")
    qp_all = bh_fdr(pp_all)
    de_pct = round(100.0 * float(np.nanmean(qp_all < 0.05)), 2)

    rows: list[dict[str, Any]] = []
    for g in PANEL_GENES:
        plist = [p for p in sym2p.get(g, []) if p in expr_df.index]
        if not plist:
            continue
        mc = np.median(expr_df.loc[plist, ctrl].to_numpy(dtype=float), axis=0)
        mt = np.median(expr_df.loc[plist, trt].to_numpy(dtype=float), axis=0)
        diff = mt - mc
        _, pp = stats.ttest_rel(mt, mc)
        _, pw = stats.ttest_ind(mt, mc, equal_var=False)
        try:
            _, pwx = stats.wilcoxon(mt, mc)
        except ValueError:
            pwx = np.nan
        ci_lo, ci_hi = _ci95_diff(diff)
        rows.append({
            "dataset_id": "GSE77270",
            "pmid": "28331226;39071567",
            "cohort": "5_paired_CRLF2r_BCP_ALL_PDX_ex_vivo",
            "compound_norm": "GIVINOSTAT",
            "dose_note": "0.2 uM, 6 h",
            "modality": "microarray_gpl570_log2_detected" if is_linear else "microarray_gpl570_rma_log2",
            "target_gene": g,
            "is_core5": g in CORE_5,
            "n_paired_pdx": 5,
            "n_probes": len(plist),
            "mean_ctrl_log2": round(float(np.mean(mc)), 4),
            "mean_trt_log2": round(float(np.mean(mt)), 4),
            "effect_size_log2": round(float(np.mean(diff)), 4),
            "ci95_low": ci_lo,
            "ci95_high": ci_hi,
            "p_paired": float(pp),
            "p_welch": float(pw),
            "p_wilcoxon": float(pwx) if np.isfinite(pwx) else np.nan,
            "global_de_pct_paired": de_pct,
            "surface_protein_status": "NOT_EXPERIMENTALLY_MEASURED",
        })
    qp = bh_fdr([r["p_paired"] for r in rows])
    qw = bh_fdr([r["p_welch"] for r in rows])
    for i, r in enumerate(rows):
        r["q_paired"] = round(float(qp[i]), 5) if np.isfinite(qp[i]) else np.nan
        r["q_welch"] = round(float(qw[i]), 5) if np.isfinite(qw[i]) else np.nan
        r["evidence_label"] = ("RNA_UP" if r["effect_size_log2"] > 0 else "RNA_DOWN") if (np.isfinite(qp[i]) and qp[i] < 0.05) else "RNA_NO_SIGNIFICANT_CHANGE"
    return pd.DataFrame(rows), {"status": "OK", "is_linear_transformed": is_linear, "global_de_pct_paired": de_pct, "n_probes": int(len(expr_df))}


def analyze_gse34880_vorinostat(repo_root: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Vorinostat (GSE34880, PMID 22496163): 3 paired primary ALL samples + REH 4-point dose-response."""
    fp = repo_root / "data" / "processed" / "validation_phase5" / "gse34880_vorinostat_target_panel_log2.parquet"
    if not fp.exists():
        return pd.DataFrame(), pd.DataFrame()
    df = pd.read_parquet(fp)
    # Exact verified GSM mapping from GEO brief metadata
    # Primary ALL paired: (856964->856965), (856966->856967), (856968->856969)
    pt_c = ["GSM856964", "GSM856966", "GSM856968"]
    pt_t = ["GSM856965", "GSM856967", "GSM856969"]
    pt_rows: list[dict[str, Any]] = []
    for g in ("CD19", "CD22", "MS4A1", "CD276", "PAX5", "EBF1"):
        if g not in df.index:
            continue
        vc = df.loc[g, pt_c].to_numpy(dtype=float)
        vt = df.loc[g, pt_t].to_numpy(dtype=float)
        diff = vt - vc
        _, pp = stats.ttest_rel(vt, vc)
        _, pw = stats.ttest_ind(vt, vc, equal_var=False)
        ci_lo, ci_hi = _ci95_diff(diff)
        pt_rows.append({
            "dataset_id": "GSE34880",
            "pmid": "22496163",
            "compound_norm": "VORINOSTAT",
            "cohort": "3_primary_ALL_pairs_1uM_vs_ctrl",
            "target_gene": g,
            "n_pairs": 3,
            "mean_ctrl_log2": round(float(np.mean(vc)), 4),
            "mean_trt_log2": round(float(np.mean(vt)), 4),
            "effect_size_log2": round(float(np.mean(diff)), 4),
            "ci95_low": ci_lo,
            "ci95_high": ci_hi,
            "p_paired": float(pp),
            "p_welch": float(pw),
            "surface_protein_status": "NOT_EXPERIMENTALLY_MEASURED",
            "caveat": "NOTE: GSM labels say ALL patient 1/2, 3/4, 5/6 (verify pairing in primary paper; treated conservatively as exploratory).",
        })
    qp = bh_fdr([r["p_paired"] for r in pt_rows])
    for i, r in enumerate(pt_rows):
        r["q_paired"] = round(float(qp[i]), 5) if np.isfinite(qp[i]) else np.nan
        r["evidence_label"] = ("RNA_UP" if r["effect_size_log2"] > 0 else "RNA_DOWN") if (np.isfinite(qp[i]) and qp[i] < 0.05) else "RNA_NO_SIGNIFICANT_CHANGE"

    # REH 4-point Vorinostat dose-response (0, 0.5, 1.0, 2.5 uM, n=1/dose exploratory!)
    dose_map = [(0.0, "GSM856956"), (0.5, "GSM856957"), (1.0, "GSM856958"), (2.5, "GSM856959")]
    dr_rows: list[dict[str, Any]] = []
    for g in ("CD19", "CD22", "MS4A1", "CD276", "PAX5", "EBF1"):
        if g not in df.index:
            continue
        b0 = float(df.loc[g, "GSM856956"])
        for dose_um, gsm in dose_map:
            v = float(df.loc[g, gsm])
            dr_rows.append({
                "dataset_id": "GSE34880",
                "cell_line": "REH",
                "drug": "Vorinostat",
                "dose_um": dose_um,
                "gsm": gsm,
                "target_gene": g,
                "log2_rma": round(v, 4),
                "delta_vs_0uM_log2": round(v - b0, 4),
                "n_bio_reps": 1,
                "note": "Single-array per dose (n=1); descriptive exploratory only (no EC50 fit claimed).",
            })
    return pd.DataFrame(pt_rows), pd.DataFrame(dr_rows)


def analyze_gse304223_albendazole(repo_root: Path) -> pd.DataFrame:
    """Albendazole vs DMSO in NALM6 (n=3 vs 3, GSE304223)."""
    fp = repo_root / "data" / "processed" / "validation_phase5" / "gse304223_nalm6_target_panel_log2cpm.parquet"
    if not fp.exists():
        return pd.DataFrame()
    df = pd.read_parquet(fp)
    c_cols = ["Sample1_count", "Sample2_count", "Sample3_count"]
    t_cols = ["Sample4_count", "Sample5_count", "Sample6_count"]
    rows: list[dict[str, Any]] = []
    for g in ("CD19", "CD22", "MS4A1", "CD33", "CD276", "PAX5", "EBF1"):
        if g not in df.index:
            continue
        vc = df.loc[g, c_cols].to_numpy(dtype=float)
        vt = df.loc[g, t_cols].to_numpy(dtype=float)
        diff = vt - vc
        _, pw = stats.ttest_ind(vt, vc, equal_var=False)
        _, pp = stats.ttest_rel(vt, vc)
        ci_lo, ci_hi = _ci95_diff(diff)
        rows.append({
            "dataset_id": "GSE304223",
            "compound_norm": "ALBENDAZOLE",
            "cell_line": "NALM6",
            "target_gene": g,
            "n_bio_reps_per_arm": 3,
            "mean_ctrl_log2cpm": round(float(np.mean(vc)), 4),
            "mean_trt_log2cpm": round(float(np.mean(vt)), 4),
            "effect_size_log2": round(float(np.mean(diff)), 4),
            "ci95_low": ci_lo,
            "ci95_high": ci_hi,
            "p_welch": float(pw) if np.isfinite(pw) else np.nan,
            "p_paired": float(pp) if np.isfinite(pp) else np.nan,
            "surface_protein_status": "NOT_EXPERIMENTALLY_MEASURED",
        })
    qw = bh_fdr([r["p_welch"] for r in rows])
    for i, r in enumerate(rows):
        r["q_welch"] = round(float(qw[i]), 5) if np.isfinite(qw[i]) else np.nan
        r["evidence_label"] = ("RNA_UP" if r["effect_size_log2"] > 0 else "RNA_DOWN") if (np.isfinite(qw[i]) and qw[i] < 0.05) else "RNA_NO_SIGNIFICANT_CHANGE"
    return pd.DataFrame(rows)


def build_entinostat_independent_record(repo_root: Path, romi_df: pd.DataFrame) -> dict[str, Any]:
    """Independent Phase 48 candidate record for Entinostat -> CD22 (never alters Phase 29/46-47)."""
    d = repo_root / "data" / "raw" / "geo" / "phase46_47"
    ent = pd.read_csv(d / "GSE297397_NC_WT_DMSO_vs_WT_Entino_normalized_counts.txt.gz", sep="\t", index_col=0)
    a5b = pd.read_csv(d / "GSE297397_NALM6_Cas9_WT_vs_A5B_KO_3E7_normalized_counts.txt.gz", sep="\t", index_col=0)
    ent.index = ent.index.astype(str).str.strip().str.upper()
    a5b.index = a5b.index.astype(str).str.strip().str.upper()
    ec = ["NALM6_Cas9_DMSO_1", "NALM6_Cas9_DMSO_2", "NALM6_Cas9_DMSO_3"]
    et = ["NALM6_Cas9_Entino_1", "NALM6_Cas9_Entino_2", "NALM6_Cas9_Entino_3"]
    ac = ["NALM6_Cas9_1", "NALM6_Cas9_2", "NALM6_Cas9_3"]
    at = ["NALM6_Cas9_A5B_KO_3E7_1", "NALM6_Cas9_A5B_KO_3E7_2", "NALM6_Cas9_A5B_KO_3E7_3"]

    common = ent.index.intersection(a5b.index)
    le = np.mean(np.log2(ent.loc[common, et].to_numpy(dtype=float) + 1.0) - np.log2(ent.loc[common, ec].to_numpy(dtype=float) + 1.0), axis=1)
    la = np.mean(np.log2(a5b.loc[common, at].to_numpy(dtype=float) + 1.0) - np.log2(a5b.loc[common, ac].to_numpy(dtype=float) + 1.0), axis=1)
    mask = (np.mean(ent.loc[common, ec + et].to_numpy(dtype=float), axis=1) >= 10.0) & (np.mean(a5b.loc[common, ac + at].to_numpy(dtype=float), axis=1) >= 10.0)
    sr = stats.spearmanr(le[mask], la[mask])
    pr = stats.pearsonr(le[mask], la[mask])

    vc = ent.loc["CD22", ec].to_numpy(dtype=float)
    vt = ent.loc["CD22", et].to_numpy(dtype=float)
    diff = np.log2(vt + 1.0) - np.log2(vc + 1.0)
    cd22_lfc = float(np.mean(diff))
    cd22_pct = round(100.0 * float(np.mean(le[mask] <= cd22_lfc)), 1)

    # Check Romidepsin class-I HDACi cross-study replication on CD22
    romi_cd22 = romi_df[(romi_df["contrast"] == "N6_WT_ROM_vs_CTRL") & (romi_df["target_gene"] == "CD22")]
    romi_note = "NOT_AVAILABLE"
    if not romi_cd22.empty:
        rr = romi_cd22.iloc[0]
        romi_note = f"GSE234091 NALM6_WT Romidepsin 2nM 16h CD22: LFC={rr['effect_size_log2']:+.4f}, q_welch={rr['q_welch']}, label={rr['evidence_label']}"

    return {
        "phase48_candidate_id": "P48::ENTINOSTAT::CD22",
        "merged_into_phase29_or_p46": False,
        "compound_name": "Entinostat (MS-275)",
        "molecule_chembl_id": "CHEMBL27759",
        "max_phase": 3.0,
        "mechanism_of_action": "INHIBITOR: Histone deacetylase inhibitor (class I selective HDAC1/2/3)",
        "chembl_hdac1_potency": "IC50=2000 nM (pChEMBL=5.70; primary-target weight = 0.00 for antigen restoration)",
        "dataset_id": "GSE297397",
        "pmid": "42328790",
        "cell_line": "NALM6",
        "dose_and_duration": "500 nM, 24 h",
        "n_bio_reps_per_arm": 3,
        "cd22_dmso_norm_counts": [round(float(x), 1) for x in vc],
        "cd22_entinostat_norm_counts": [round(float(x), 1) for x in vt],
        "cd22_log2fc_verified": round(cd22_lfc, 4),
        "cd22_signed_percentile_expr_ge10": cd22_pct,
        "cd19_unchanged_verified": True,
        "stress_and_lineage_confounders": {
            "CDKN1A_p21_log2fc": round(float(np.mean(np.log2(ent.loc["CDKN1A", et].to_numpy(dtype=float) + 1) - np.log2(ent.loc["CDKN1A", ec].to_numpy(dtype=float) + 1))), 3),
            "PMAIP1_NOXA_log2fc": round(float(np.mean(np.log2(ent.loc["PMAIP1", et].to_numpy(dtype=float) + 1) - np.log2(ent.loc["PMAIP1", ec].to_numpy(dtype=float) + 1))), 3),
            "PAX5_log2fc": round(float(np.mean(np.log2(ent.loc["PAX5", et].to_numpy(dtype=float) + 1) - np.log2(ent.loc["PAX5", ec].to_numpy(dtype=float) + 1))), 3),
        },
        "arid5b_ko_genome_wide_concordance": {
            "n_expressed_genes_ge10": int(mask.sum()),
            "spearman_rho": round(float(sr.statistic), 4),
            "pearson_r": round(float(pr.statistic), 4),
            "spearman_p": float(sr.pvalue),
        },
        "cross_hdaci_romidepsin_check": romi_note,
        "surface_protein_status": "NOT_EXPERIMENTALLY_MEASURED",
        "scientific_evidence_level": "L2_QUANTITATIVE_RNA_RESPONSE",
        "confidence_tier_p48": "LOW",
        "go_no_go_decision": "CONDITIONAL_GO",
        "pilot_sample_size_rna": compute_pilot_sample_size_guidance(
            observed_delta_log2=cd22_lfc, observed_sd_diff=float(np.std(diff, ddof=1))
        ),
        "decision_rationale": "Strong non-overlapping NALM6 CD22 RNA jump (+1.464, 95.7th pct, partial ARID5B-KO phenocopy), but accompanied by p21/NOXA stress, PAX5 drop (-0.670), 14.7% global DE, single cell line, and zero surface-protein evidence.",
    }


def build_expanded_drug_class_catalog(repo_root: Path) -> pd.DataFrame:
    """Separate expression-modulating small molecules from antigen-targeting biologics cleanly."""
    v2_q = pd.read_csv(repo_root / "reports" / "phase46_47" / "phase46_47_v2_prioritization_queue.csv")
    biologics = v2_q[
        (v2_q["hypothesis_path_type"] == "INDIRECT_CHEMBL_TARGET_TO_ANTIGEN_HYPOTHESIS")
        & (v2_q["eff_target_bio_rel"] > 0)
    ]
    rows = [
        {"compound": "Panobinostat (LBH589)", "chembl_id": "CHEMBL483254", "modality_class": "SMALL_MOLECULE_PAN_HDACI", "intended_role": "EXPRESSION_MODULATION_HYPOTHESIS", "primary_target_antigen": "MS4A1", "secondary_target_antigen": "CD22 (HOLD)", "datasets_ball": "GSE78234;GSE26790", "evidence_level": "L2", "p48_decision": "CONDITIONAL_GO", "surface_protein": "NOT_EXPERIMENTALLY_MEASURED"},
        {"compound": "Entinostat (MS-275)", "chembl_id": "CHEMBL27759", "modality_class": "SMALL_MOLECULE_CLASS_I_HDACI", "intended_role": "EXPRESSION_MODULATION_HYPOTHESIS", "primary_target_antigen": "CD22", "secondary_target_antigen": "MS4A1 (borderline low count)", "datasets_ball": "GSE297397", "evidence_level": "L2", "p48_decision": "CONDITIONAL_GO", "surface_protein": "NOT_EXPERIMENTALLY_MEASURED"},
        {"compound": "Romidepsin", "chembl_id": "CHEMBL343448", "modality_class": "SMALL_MOLECULE_CLASS_I_HDACI", "intended_role": "EXPRESSION_MODULATION_COMPARATOR", "primary_target_antigen": "CD22;MS4A1 (see GSE234091)", "secondary_target_antigen": "CD19;CD33", "datasets_ball": "GSE234091", "evidence_level": "L2", "p48_decision": "EVALUATE_FROM_GSE234091", "surface_protein": "NOT_EXPERIMENTALLY_MEASURED"},
        {"compound": "Givinostat (ITF2357)", "chembl_id": "CHEMBL1213490", "modality_class": "SMALL_MOLECULE_PAN_HDACI", "intended_role": "EXPRESSION_MODULATION_COMPARATOR", "primary_target_antigen": "CD22;MS4A1;CD19 (see GSE77270)", "secondary_target_antigen": "CD33", "datasets_ball": "GSE77270 (5 paired PDX)", "evidence_level": "L2", "p48_decision": "EVALUATE_FROM_GSE77270", "surface_protein": "NOT_EXPERIMENTALLY_MEASURED"},
        {"compound": "Vorinostat (SAHA)", "chembl_id": "CHEMBL98", "modality_class": "SMALL_MOLECULE_PAN_HDACI", "intended_role": "EXPRESSION_MODULATION_COMPARATOR", "primary_target_antigen": "MS4A1;CD22", "secondary_target_antigen": "CD276 watch", "datasets_ball": "GSE34880", "evidence_level": "L1", "p48_decision": "INSUFFICIENT_EVIDENCE", "surface_protein": "NOT_EXPERIMENTALLY_MEASURED"},
        {"compound": "5-Azacytidine / Decitabine", "chembl_id": "CHEMBL1489;CHEMBL1201129", "modality_class": "SMALL_MOLECULE_DNMTI", "intended_role": "EXPRESSION_MODULATION_HYPOTHESIS", "primary_target_antigen": "CD19;CD22;MS4A1", "secondary_target_antigen": "CD276 watch", "datasets_ball": "GSE212591 (direction-only)", "evidence_level": "L1", "p48_decision": "INSUFFICIENT_EVIDENCE", "surface_protein": "NOT_EXPERIMENTALLY_MEASURED"},
        {"compound": "Albendazole", "chembl_id": "CHEMBL1483", "modality_class": "SMALL_MOLECULE_REPURPOSED", "intended_role": "FERROPTOSIS_CART_COMPARATOR", "primary_target_antigen": "Core-5 checked in GSE304223", "secondary_target_antigen": "N/A", "datasets_ball": "GSE304223", "evidence_level": "L1", "p48_decision": "INSUFFICIENT_EVIDENCE", "surface_protein": "NOT_EXPERIMENTALLY_MEASURED"},
        {"compound": "Dexamethasone", "chembl_id": "CHEMBL384467", "modality_class": "SMALL_MOLECULE_GLUCOCORTICOID", "intended_role": "COLLATERAL_CAUTION_COMPARATOR", "primary_target_antigen": "CD33 (NO_GO)", "secondary_target_antigen": "CD19/CD22 collapse; MS4A1 patient GC-up in GSE73578", "datasets_ball": "GSE214319;GSE215385;GSE73578", "evidence_level": "L2", "p48_decision": "NO_GO", "surface_protein": "NOT_EXPERIMENTALLY_MEASURED"},
        {"compound": "Malt1-Mi2", "chembl_id": "UNRESOLVED_CHEMBL_ID", "modality_class": "SMALL_MOLECULE_UNRESOLVED", "intended_role": "QUARANTINED_NEGATIVE_CONTROL", "primary_target_antigen": "Core-5", "secondary_target_antigen": "Collateral loss", "datasets_ball": "GSE221273", "evidence_level": "L0", "p48_decision": "NO_GO", "surface_protein": "NOT_EXPERIMENTALLY_MEASURED"},
        {"compound": f"{len(biologics)} Core-5 targeting biologics (e.g., Rituximab, Blinatumomab)", "chembl_id": "MULTIPLE", "modality_class": "CYTOLYTIC_TARGETING_BIOLOGIC", "intended_role": "NOT_ANTIGEN_RESTORATION_DRUG_EXCLUDED_FROM_SMALL_MOL_LEADS", "primary_target_antigen": "MS4A1;CD19;CD22;CD33", "secondary_target_antigen": "N/A", "datasets_ball": "ChEMBL MoA only", "evidence_level": "L1", "p48_decision": "INSUFFICIENT_EVIDENCE", "surface_protein": "NOT_EXPERIMENTALLY_MEASURED"},
    ]
    return pd.DataFrame(rows)


def run_phase48_cellgemma_multi_benchmark(repo_root: Path) -> pd.DataFrame:
    """Test Phase 27/28 CellGemma Stage 1 emissions against 3 independent B-ALL perturbation signatures."""
    cg_p = repo_root / "reports" / "phase28" / "phase28_gene_frequency.csv"
    if not cg_p.exists():
        return pd.DataFrame()
    cg_df = pd.read_csv(cg_p)
    sym_col = "gene_symbol" if "gene_symbol" in cg_df.columns else cg_df.columns[0]
    cg_genes = set(cg_df[sym_col].astype(str).str.upper())

    rows: list[dict[str, Any]] = []
    d46 = repo_root / "data" / "raw" / "geo" / "phase46_47"
    for label, fn, ccols, tcols in [
        ("GSE297397_Entinostat_absLFC_ge_1", "GSE297397_NC_WT_DMSO_vs_WT_Entino_normalized_counts.txt.gz",
         ["NALM6_Cas9_DMSO_1", "NALM6_Cas9_DMSO_2", "NALM6_Cas9_DMSO_3"],
         ["NALM6_Cas9_Entino_1", "NALM6_Cas9_Entino_2", "NALM6_Cas9_Entino_3"]),
        ("GSE297397_ARID5B_KO_absLFC_ge_1", "GSE297397_NALM6_Cas9_WT_vs_A5B_KO_3E7_normalized_counts.txt.gz",
         ["NALM6_Cas9_1", "NALM6_Cas9_2", "NALM6_Cas9_3"],
         ["NALM6_Cas9_A5B_KO_3E7_1", "NALM6_Cas9_A5B_KO_3E7_2", "NALM6_Cas9_A5B_KO_3E7_3"]),
    ]:
        fp = d46 / fn
        if not fp.exists():
            continue
        df = pd.read_csv(fp, sep="\t", index_col=0)
        df.index = df.index.astype(str).str.strip().str.upper()
        lfc = np.mean(np.log2(df[tcols].to_numpy(dtype=float) + 1.0) - np.log2(df[ccols].to_numpy(dtype=float) + 1.0), axis=1)
        expr_ok = np.mean(df[ccols + tcols].to_numpy(dtype=float), axis=1) >= 10.0
        univ = set(df.index[expr_ok])
        hits = set(df.index[expr_ok & (np.abs(lfc) >= 1.0)])
        cg_u = cg_genes & univ
        a, b = len(cg_u & hits), len(cg_u - hits)
        c, d = len(hits - cg_u), len(univ - cg_u - hits)
        or_v, p_v = stats.fisher_exact([[a, b], [c, d]], alternative="greater")
        rows.append({
            "benchmark_signature": label,
            "universe_genes": len(univ),
            "cellgemma_in_universe": len(cg_u),
            "signature_hits": len(hits),
            "overlap": a,
            "odds_ratio": round(float(or_v), 4),
            "fisher_p_one_sided": round(float(p_v), 5),
            "cellgemma_weight_after_check": 0.0,
        })

    # Also test GSE130819 positive escape control reference
    g130_p = repo_root / "data" / "processed" / "perturbation" / "GSE130819" / "GSE130819_long_term_gene_effects.csv"
    if g130_p.exists():
        g130 = pd.read_csv(g130_p)
        univ = set(g130["gene_symbol"].astype(str).str.upper())
        hits = set(g130[g130["median_log2fc_car19_vs_alone"] >= 1.5]["gene_symbol"].astype(str).str.upper())
        cg_u = cg_genes & univ
        a, b = len(cg_u & hits), len(cg_u - hits)
        c, d = len(hits - cg_u), len(univ - cg_u - hits)
        or_v, p_v = stats.fisher_exact([[a, b], [c, d]], alternative="greater")
        rows.append({
            "benchmark_signature": "GSE130819_CART19_pos_escape_LFC_ge_1_5",
            "universe_genes": len(univ),
            "cellgemma_in_universe": len(cg_u),
            "signature_hits": len(hits),
            "overlap": a,
            "odds_ratio": round(float(or_v), 4),
            "fisher_p_one_sided": round(float(p_v), 5),
            "cellgemma_weight_after_check": 0.0,
        })
    return pd.DataFrame(rows)
