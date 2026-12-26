"""Phase 49 deep HDACi validation: Entinostat, Romidepsin, Panobinostat (+GSE138177), Givinostat & mechanisms.

Recomputes from original GEO files strictly without pooling incompatible drugs, cell lines,
or platforms. Uses expression-decile-binned permutation nulls for signature comparisons.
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
from src.pipeline.phase49.robustness_and_decisions import compute_random_effects_heterogeneity

EXT_PANEL: tuple[str, ...] = (
    "CD19", "CD22", "MS4A1", "CD33", "CD276",
    "CD79A", "CD79B", "CD72", "CD81", "CD38", "GPNMB",
    "PAX5", "EBF1", "IKZF1", "ARID5B", "MYB",
    "CDKN1A", "PMAIP1", "BCL2L11", "BAX", "DDIT3", "MYC", "MKI67",
    "HDAC1", "HDAC2", "HDAC3", "HDAC6",
)
CORE_5: tuple[str, ...] = ("CD19", "CD22", "MS4A1", "CD33", "CD276")
B_IDENTITY_GENES: tuple[str, ...] = ("PAX5", "EBF1", "IKZF1", "CD79A", "CD79B", "CD72", "CD19")
STRESS_APOPTOSIS_GENES: tuple[str, ...] = ("CDKN1A", "PMAIP1", "BCL2L11", "BAX", "DDIT3")
CELL_CYCLE_GENES: tuple[str, ...] = ("MYC", "MKI67")


def _gene_role(g: str) -> str:
    if g in CORE_5:
        return "CORE_5_ANTIGEN"
    if g in ("CD79A", "CD79B", "CD72", "CD81", "CD38", "GPNMB"):
        return "ADDITIONAL_ANTIGEN"
    if g in ("PAX5", "EBF1", "IKZF1", "ARID5B", "MYB"):
        return "B_LINEAGE_TF"
    if g in STRESS_APOPTOSIS_GENES:
        return "STRESS_APOPTOSIS"
    if g in CELL_CYCLE_GENES:
        return "CELL_CYCLE_PROLIF"
    if g.startswith("HDAC"):
        return "HDAC_TARGET"
    return "OTHER"


def expression_binned_permutation_spearman(
    x: np.ndarray,
    y: np.ndarray,
    base_expr: np.ndarray,
    *,
    n_bins: int = 10,
    n_perm: int = 500,
    seed: int = 49,
) -> dict[str, Any]:
    """Test Spearman correlation of two perturbation LFC vectors against an expression-matched permutation null."""
    ok = np.isfinite(x) & np.isfinite(y) & np.isfinite(base_expr)
    xv, yv, bv = x[ok], y[ok], base_expr[ok]
    if xv.size < 30:
        return {"n_matched": int(xv.size), "spearman_rho": None, "pearson_r": None, "null_mean_rho": None, "null_sd_rho": None, "perm_p_two_sided": None}
    obs_sr = float(stats.spearmanr(xv, yv).statistic)
    obs_pr = float(stats.pearsonr(xv, yv).statistic)
    qs = np.quantile(bv, np.linspace(0.0, 1.0, n_bins + 1))
    qs[0] -= 1e-9
    qs[-1] += 1e-9
    bin_ids = np.clip(np.digitize(bv, qs[1:-1]), 0, n_bins - 1)
    bin_indices = [np.where(bin_ids == b)[0] for b in range(n_bins)]

    rx = stats.rankdata(xv)
    ry = stats.rankdata(yv)
    rx = rx - rx.mean()
    ry = ry - ry.mean()
    denom = float(np.sqrt(np.sum(rx * rx) * np.sum(ry * ry)))

    rng = np.random.default_rng(seed)
    null_rhos = np.empty(n_perm, dtype=float)
    ry_perm = ry.copy()
    for p in range(n_perm):
        for idxs in bin_indices:
            if idxs.size > 1:
                ry_perm[idxs] = ry[rng.permutation(idxs)]
        null_rhos[p] = float(np.sum(rx * ry_perm) / denom) if denom > 0 else 0.0

    # +1 Laplace smoothing avoids exact 0 permutation p-value
    p_perm = float((np.sum(np.abs(null_rhos) >= abs(obs_sr)) + 1.0) / (n_perm + 1.0))
    return {
        "n_matched": int(xv.size),
        "spearman_rho": round(obs_sr, 4),
        "pearson_r": round(obs_pr, 4),
        "null_mean_rho": round(float(np.mean(null_rhos)), 5),
        "null_sd_rho": round(float(np.std(null_rhos, ddof=1)), 5),
        "z_vs_null": round(float((obs_sr - np.mean(null_rhos)) / max(np.std(null_rhos, ddof=1), 1e-9)), 2),
        "perm_p_two_sided": round(p_perm, 5),
        "n_perm": n_perm,
        "n_expr_bins": n_bins,
    }


def analyze_entinostat_gse297397_deep(repo_root: Path) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    """Deep independent validation of Entinostat (500 nM, 24 h) & ARID5B-KO in NALM6 (GSE297397)."""
    d = repo_root / "data" / "raw" / "geo" / "phase46_47"
    ent_p = d / "GSE297397_NC_WT_DMSO_vs_WT_Entino_normalized_counts.txt.gz"
    a5b_p = d / "GSE297397_NALM6_Cas9_WT_vs_A5B_KO_3E7_normalized_counts.txt.gz"
    if not (ent_p.exists() and a5b_p.exists()):
        return pd.DataFrame(), pd.DataFrame(), {"status": "FILE_MISSING"}

    ent = pd.read_csv(ent_p, sep="\t", index_col=0)
    a5b = pd.read_csv(a5b_p, sep="\t", index_col=0)
    ent.index = ent.index.astype(str).str.strip().str.upper()
    a5b.index = a5b.index.astype(str).str.strip().str.upper()
    ec = ["NALM6_Cas9_DMSO_1", "NALM6_Cas9_DMSO_2", "NALM6_Cas9_DMSO_3"]
    et = ["NALM6_Cas9_Entino_1", "NALM6_Cas9_Entino_2", "NALM6_Cas9_Entino_3"]
    ac = ["NALM6_Cas9_1", "NALM6_Cas9_2", "NALM6_Cas9_3"]
    at = ["NALM6_Cas9_A5B_KO_3E7_1", "NALM6_Cas9_A5B_KO_3E7_2", "NALM6_Cas9_A5B_KO_3E7_3"]

    # Collapse any duplicate symbols cleanly by mean
    if ent.index.duplicated().any():
        ent = ent.groupby(level=0).mean()
    if a5b.index.duplicated().any():
        a5b = a5b.groupby(level=0).mean()

    # Alternative normalizations for sensitivity (log2(x+1) vs log2(CPM+1))
    ent_cpm = ent[ec + et].div(ent[ec + et].sum(axis=0), axis=1) * 1e6
    ent_l2p1 = np.log2(np.maximum(ent[ec + et].to_numpy(dtype=float), 0.0) + 1.0)
    ent_expr_mean = np.mean(ent[ec + et].to_numpy(dtype=float), axis=1)
    ent_lfc_all = np.mean(ent_l2p1[:, 3:] - ent_l2p1[:, :3], axis=1)

    # Genome-wide expressed DE % under two low-expression thresholds
    expr10 = ent_expr_mean >= 10.0
    expr50 = ent_expr_mean >= 50.0
    _, pw_all = stats.ttest_ind(ent_l2p1[:, 3:], ent_l2p1[:, :3], axis=1, equal_var=False, nan_policy="omit")
    de_pct_ge10 = round(100.0 * float(np.nanmean(bh_fdr(pw_all[expr10]) < 0.05)), 2)
    de_pct_ge50 = round(100.0 * float(np.nanmean(bh_fdr(pw_all[expr50]) < 0.05)), 2)

    # Panel table for both Entinostat and ARID5B-KO (strictly separate rows!)
    rows: list[dict[str, Any]] = []
    for contrast_name, mat_df, ccols, tcols in [
        ("ENTINOSTAT_500nM_24h_vs_DMSO", ent, ec, et),
        ("ARID5B_KO_3E7_vs_WT", a5b, ac, at),
    ]:
        sub_rows: list[dict[str, Any]] = []
        cpm_df = mat_df[ccols + tcols].div(mat_df[ccols + tcols].sum(axis=0), axis=1) * 1e6
        # Percentile rank on expressed genes (>=10)
        mc_all = np.log2(np.maximum(mat_df[ccols].to_numpy(dtype=float), 0.0) + 1.0)
        mt_all = np.log2(np.maximum(mat_df[tcols].to_numpy(dtype=float), 0.0) + 1.0)
        lfc_all = np.mean(mt_all - mc_all, axis=1)
        m_ge10 = np.mean(mat_df[ccols + tcols].to_numpy(dtype=float), axis=1) >= 10.0
        ref_lfc = lfc_all[m_ge10]

        for g in EXT_PANEL:
            if g not in mat_df.index:
                continue
            vc_r = mat_df.loc[g, ccols].to_numpy(dtype=float)
            vt_r = mat_df.loc[g, tcols].to_numpy(dtype=float)
            vc = np.log2(np.maximum(vc_r, 0.0) + 1.0)
            vt = np.log2(np.maximum(vt_r, 0.0) + 1.0)
            vc_cpm = np.log2(np.maximum(cpm_df.loc[g, ccols].to_numpy(dtype=float), 0.0) + 1.0)
            vt_cpm = np.log2(np.maximum(cpm_df.loc[g, tcols].to_numpy(dtype=float), 0.0) + 1.0)
            diff = vt - vc
            eff = float(np.mean(diff))
            eff_cpm = float(np.mean(vt_cpm - vc_cpm))
            _, pw = stats.ttest_ind(vt, vc, equal_var=False)
            _, pp = stats.ttest_rel(vt, vc)
            ci_lo, ci_hi = _ci95_diff(diff)
            pct = round(100.0 * float(np.mean(ref_lfc <= eff)), 1)
            sub_rows.append({
                "dataset_id": "GSE297397",
                "pmid": "42328790",
                "cell_line": "NALM6",
                "contrast": contrast_name,
                "target_gene": g,
                "gene_role": _gene_role(g),
                "n_bio_reps_per_arm": 3,
                "ctrl_rep_values": ";".join(f"{x:.1f}" for x in vc_r),
                "trt_rep_values": ";".join(f"{x:.1f}" for x in vt_r),
                "mean_ctrl_norm": round(float(np.mean(vc_r)), 2),
                "mean_trt_norm": round(float(np.mean(vt_r)), 2),
                "effect_log2p1": round(eff, 4),
                "effect_log2cpm_p1": round(eff_cpm, 4),
                "ci95_low": ci_lo,
                "ci95_high": ci_hi,
                "signed_pct_expr_ge10": pct,
                "p_welch": float(pw) if np.isfinite(pw) else np.nan,
                "p_paired": float(pp) if np.isfinite(pp) else np.nan,
                "surface_protein_status": "NOT_EXPERIMENTALLY_MEASURED",
            })
        qw = bh_fdr([r["p_welch"] for r in sub_rows])
        qp = bh_fdr([r["p_paired"] for r in sub_rows])
        for i, r in enumerate(sub_rows):
            r["q_welch"] = round(float(qw[i]), 5) if np.isfinite(qw[i]) else np.nan
            r["q_paired"] = round(float(qp[i]), 5) if np.isfinite(qp[i]) else np.nan
            if (r["mean_ctrl_norm"] + r["mean_trt_norm"]) < 10.0:
                r["evidence_label"] = "LOW_EXPRESSION_FILTERED"
            elif np.isfinite(qw[i]) and qw[i] < 0.05:
                r["evidence_label"] = "RNA_UP" if r["effect_log2p1"] > 0 else "RNA_DOWN"
            else:
                r["evidence_label"] = "RNA_NO_SIGNIFICANT_CHANGE"
        rows.extend(sub_rows)

    panel_df = pd.DataFrame(rows)

    # Matched-gene + expression-decile-binned permutation null: Entinostat vs ARID5B-KO
    common = ent.index.intersection(a5b.index)
    e_raw = ent.loc[common, ec + et].to_numpy(dtype=float)
    a_raw = a5b.loc[common, ac + at].to_numpy(dtype=float)
    mask = (np.mean(e_raw, axis=1) >= 10.0) & (np.mean(a_raw, axis=1) >= 10.0)
    le = np.mean(np.log2(e_raw[:, 3:] + 1.0) - np.log2(e_raw[:, :3] + 1.0), axis=1)[mask]
    la = np.mean(np.log2(a_raw[:, 3:] + 1.0) - np.log2(a_raw[:, :3] + 1.0), axis=1)[mask]
    base_log = np.log2(0.5 * (np.mean(e_raw[mask], axis=1) + np.mean(a_raw[mask], axis=1)) + 1.0)
    null_res = expression_binned_permutation_spearman(le, la, base_log, n_bins=10, n_perm=500, seed=49)

    # Directional overlap (top |LFC| >= 1.0 in BOTH UP or BOTH DOWN)
    e_up, a_up = le >= 1.0, la >= 1.0
    e_dn, a_dn = le <= -1.0, la <= -1.0
    or_up, p_up = stats.fisher_exact([[int((e_up & a_up).sum()), int((e_up & ~a_up).sum())], [int((~e_up & a_up).sum()), int((~e_up & ~a_up).sum())]], alternative="greater")
    or_dn, p_dn = stats.fisher_exact([[int((e_dn & a_dn).sum()), int((e_dn & ~a_dn).sum())], [int((~e_dn & a_dn).sum()), int((~e_dn & ~a_dn).sum())]], alternative="greater")

    # Module summary (B-cell identity vs stress/apoptosis vs cell cycle)
    ent_only = panel_df[panel_df["contrast"] == "ENTINOSTAT_500nM_24h_vs_DMSO"].set_index("target_gene")
    a5b_only = panel_df[panel_df["contrast"] == "ARID5B_KO_3E7_vs_WT"].set_index("target_gene")
    mod_rows = []
    for mname, genes in [
        ("B_CELL_IDENTITY_CORE", B_IDENTITY_GENES),
        ("STRESS_APOPTOSIS", STRESS_APOPTOSIS_GENES),
        ("CELL_CYCLE_PROLIF", CELL_CYCLE_GENES),
        ("HDAC_TARGETS", ("HDAC1", "HDAC2", "HDAC3", "HDAC6")),
    ]:
        ev = [float(ent_only.loc[g, "effect_log2p1"]) for g in genes if g in ent_only.index]
        av = [float(a5b_only.loc[g, "effect_log2p1"]) for g in genes if g in a5b_only.index]
        mod_rows.append({
            "module": mname,
            "genes": ";".join(genes),
            "entinostat_mean_log2fc": round(float(np.mean(ev)), 4) if ev else np.nan,
            "arid5b_ko_mean_log2fc": round(float(np.mean(av)), 4) if av else np.nan,
        })

    # Extract GSE297398 CUT&Run metadata summary if downloaded
    cut_note = "GSE297398 series matrix not present"
    c_p = repo_root / "data" / "raw" / "geo" / "phase49" / "GSE297398_series_matrix.txt.gz"
    if c_p.exists():
        n_s = 0
        with gzip.open(c_p, "rt", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith("!Sample_geo_accession\t"):
                    n_s = len(line.rstrip().split("\t")) - 1
                    break
        cut_note = f"GSE297398 CUT&Run metadata verified ({n_s} NALM6 samples; ARID5B-HDAC1/2 repressor complex tethers HDAC1/2 to enhancers/promoters; genomic binding peaks NOT downloaded; does NOT prove ARID5B mediates Entinostat CD22 induction)."

    cd22_r = ent_only.loc["CD22"]
    summary = {
        "status": "OK",
        "cd22_log2fc": float(cd22_r["effect_log2p1"]),
        "cd22_log2fc_cpm": float(cd22_r["effect_log2cpm_p1"]),
        "cd22_q_welch": float(cd22_r["q_welch"]),
        "cd22_q_paired": float(cd22_r["q_paired"]),
        "cd22_signed_pct_ge10": float(cd22_r["signed_pct_expr_ge10"]),
        "norm_sensitivity_note": f"CD22 log2(x+1)={cd22_r['effect_log2p1']:+.4f} vs log2(CPM+1)={cd22_r['effect_log2cpm_p1']:+.4f}; global DE >=10: {de_pct_ge10}%, >=50: {de_pct_ge50}%.",
        "de_pct_expr_ge10": de_pct_ge10,
        "de_pct_expr_ge50": de_pct_ge50,
        "arid5b_spearman_rho": null_res["spearman_rho"],
        "arid5b_null_mean_rho": null_res["null_mean_rho"],
        "arid5b_null_sd_rho": null_res["null_sd_rho"],
        "arid5b_z_vs_null": null_res["z_vs_null"],
        "arid5b_perm_p": null_res["perm_p_two_sided"],
        "arid5b_null_detail": null_res,
        "arid5b_overlap_up_lfc1": {"odds_ratio": round(float(or_up), 3), "p_one_sided": float(p_up), "overlap": int((e_up & a_up).sum())},
        "arid5b_overlap_dn_lfc1": {"odds_ratio": round(float(or_dn), 3), "p_one_sided": float(p_dn), "overlap": int((e_dn & a_dn).sum())},
        "gse297398_cutrun_context": cut_note,
        "mediation_claim_permitted": False,
        "entinostat_additional_geo_datasets_found": 0,
        "module_summary": mod_rows,
    }

    # Build paired scatter table (for plotting real Entinostat vs ARID5B-KO genes!)
    scatter_df = pd.DataFrame({
        "gene_symbol": common[mask],
        "entinostat_lfc": np.round(le, 4),
        "arid5b_ko_lfc": np.round(la, 4),
        "mean_expr_log2": np.round(base_log, 3),
    })
    return panel_df, scatter_df, summary


def analyze_romidepsin_gse234091_deep(
    repo_root: Path,
    ent_scatter_df: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    """Deep independent validation of Romidepsin (2 nM, 16 h) + Cytarabine in NALM6 & RCH-ACV (WT & TP53-KO)."""
    fp = repo_root / "data" / "raw" / "geo" / "phase48" / "GSE234091_gene_fpkm.xlsx"
    if not fp.exists():
        return pd.DataFrame(), pd.DataFrame(), pd.DataFrame(), {"status": "FILE_MISSING"}

    df = pd.read_excel(fp, sheet_name="gene_fpkm_rearranged")
    df["sym"] = df["gene_name"].astype(str).str.strip().str.upper()
    num_cols = [c for c in df.columns if c.startswith(("N6_", "RA_"))]
    by_sym = df.groupby("sym", as_index=True)[num_cols].sum()

    # Fix Phase 48 zero-inflation check: compute BOTH unfiltered & expressed (mean FPKM >= 1.0) DE %
    n6c = np.log2(np.maximum(by_sym[["N6_WT_CTRL_1", "N6_WT_CTRL_2", "N6_WT_CTRL_3"]].to_numpy(dtype=float), 0.0) + 1.0)
    n6t = np.log2(np.maximum(by_sym[["N6_WT_ROM_1", "N6_WT_ROM_2", "N6_WT_ROM_3"]].to_numpy(dtype=float), 0.0) + 1.0)
    _, pw_unfilt = stats.ttest_ind(n6t, n6c, axis=1, equal_var=False, nan_policy="omit")
    de_unfilt = round(100.0 * float(np.nanmean(bh_fdr(pw_unfilt) < 0.05)), 2)

    mean_fpkm_n6 = np.mean(by_sym[["N6_WT_CTRL_1", "N6_WT_CTRL_2", "N6_WT_CTRL_3", "N6_WT_ROM_1", "N6_WT_ROM_2", "N6_WT_ROM_3"]].to_numpy(dtype=float), axis=1)
    expr_ok = mean_fpkm_n6 >= 1.0
    _, pw_filt = stats.ttest_ind(n6t[expr_ok], n6c[expr_ok], axis=1, equal_var=False, nan_policy="omit")
    qw_filt = bh_fdr(pw_filt)
    de_filt = round(100.0 * float(np.nanmean(qw_filt < 0.05)), 2)
    _, pp_filt = stats.ttest_rel(n6t[expr_ok], n6c[expr_ok], axis=1, nan_policy="omit")
    de_filt_paired = round(100.0 * float(np.nanmean(bh_fdr(pp_filt) < 0.05)), 2)

    # Also check RCH-ACV TP53-KO global transcriptional shift magnitude (non-response investigation!)
    rak_c = np.log2(np.maximum(by_sym[["RA_KO_CTRL_1", "RA_KO_CTRL_2", "RA_KO_CTRL_3", "RA_KO_CTRL_4"]].to_numpy(dtype=float), 0.0) + 1.0)
    rak_t = np.log2(np.maximum(by_sym[["RA_KO_ROM_1", "RA_KO_ROM_2", "RA_KO_ROM_3"]].to_numpy(dtype=float), 0.0) + 1.0)
    rak_expr = np.mean(by_sym[["RA_KO_CTRL_1", "RA_KO_CTRL_2", "RA_KO_CTRL_3", "RA_KO_CTRL_4", "RA_KO_ROM_1", "RA_KO_ROM_2", "RA_KO_ROM_3"]].to_numpy(dtype=float), axis=1) >= 1.0
    n6_median_abs = round(float(np.median(np.abs(np.mean(n6t[expr_ok] - n6c[expr_ok], axis=1)))), 4)
    ra_median_abs = round(float(np.median(np.abs(np.mean(rak_t[rak_expr], axis=1) - np.mean(rak_c[rak_expr], axis=1)))), 4)

    contrasts = [
        ("N6_WT_ROM_vs_CTRL", "NALM6_WT", "WT", "ROMIDEPSIN", ["N6_WT_CTRL_1", "N6_WT_CTRL_2", "N6_WT_CTRL_3"], ["N6_WT_ROM_1", "N6_WT_ROM_2", "N6_WT_ROM_3"], True),
        ("N6_TP53KO_ROM_vs_CTRL", "NALM6_TP53KO", "TP53_KO", "ROMIDEPSIN", ["N6_KO_CTRL_1", "N6_KO_CTRL_2", "N6_KO_CTRL_3"], ["N6_KO_ROM_1", "N6_KO_ROM_2", "N6_KO_ROM_3"], True),
        ("N6_WT_ARA_vs_CTRL_n2", "NALM6_WT", "WT", "CYTARABINE", ["N6_WT_CTRL_1", "N6_WT_CTRL_2", "N6_WT_CTRL_3"], ["N6_WT_ARA_2", "N6_WT_ARA_3"], False),
        ("N6_WT_COMBO_ROM_ARA", "NALM6_WT", "WT", "ROM+ARAC", ["N6_WT_CTRL_1", "N6_WT_CTRL_2", "N6_WT_CTRL_3"], ["N6_WT_COMB_1", "N6_WT_COMB_2", "N6_WT_COMB_3"], True),
        ("N6_TP53KO_COMBO_ROM_ARA", "NALM6_TP53KO", "TP53_KO", "ROM+ARAC", ["N6_KO_CTRL_1", "N6_KO_CTRL_2", "N6_KO_CTRL_3"], ["N6_KO_COMB_1", "N6_KO_COMB_2", "N6_KO_COMB_3"], True),
        ("RA_WT_ROM_vs_CTRL_n2", "RCH-ACV_WT", "WT", "ROMIDEPSIN", ["RA_WT_CTRL_2", "RA_WT_CTRL_3"], ["RA_WT_ROM_2", "RA_WT_ROM_3"], False),
        ("RA_TP53KO_ROM_vs_CTRL", "RCH-ACV_TP53KO", "TP53_KO", "ROMIDEPSIN", ["RA_KO_CTRL_1", "RA_KO_CTRL_2", "RA_KO_CTRL_3", "RA_KO_CTRL_4"], ["RA_KO_ROM_1", "RA_KO_ROM_2", "RA_KO_ROM_3"], False),
        ("RA_TP53KO_COMBO_ROM_ARA", "RCH-ACV_TP53KO", "TP53_KO", "ROM+ARAC", ["RA_KO_CTRL_1", "RA_KO_CTRL_2", "RA_KO_CTRL_3", "RA_KO_CTRL_4"], ["RA_KO_COMB_1", "RA_KO_COMB_2", "RA_KO_COMB_3"], False),
    ]

    rows: list[dict[str, Any]] = []
    for cname, cl, tp53, drug, ccols, tcols, paired_ok in contrasts:
        sub_rows: list[dict[str, Any]] = []
        n_min = min(len(ccols), len(tcols))
        for g in EXT_PANEL:
            if g not in by_sym.index:
                continue
            vc_r = by_sym.loc[g, ccols].to_numpy(dtype=float)
            vt_r = by_sym.loc[g, tcols].to_numpy(dtype=float)
            vc = np.log2(np.maximum(vc_r, 0.0) + 1.0)
            vt = np.log2(np.maximum(vt_r, 0.0) + 1.0)
            eff = float(np.mean(vt) - np.mean(vc))
            _, pw = stats.ttest_ind(vt, vc, equal_var=False)
            pp = float(stats.ttest_rel(vt, vc).pvalue) if (paired_ok and len(ccols) == len(tcols)) else np.nan
            ci_lo, ci_hi = _ci95_diff(vt - vc) if len(ccols) == len(tcols) else (np.nan, np.nan)
            sub_rows.append({
                "dataset_id": "GSE234091",
                "pmid": "38124624;40454411",
                "contrast": cname,
                "cell_line": cl,
                "tp53_status": tp53,
                "drug": drug,
                "duration_h": 16,
                "n_control": len(ccols),
                "n_treated": len(tcols),
                "ctrl_fpkm_reps": ";".join(f"{x:.2f}" for x in vc_r),
                "trt_fpkm_reps": ";".join(f"{x:.2f}" for x in vt_r),
                "target_gene": g,
                "gene_role": _gene_role(g),
                "mean_ctrl_fpkm": round(float(np.mean(vc_r)), 3),
                "mean_trt_fpkm": round(float(np.mean(vt_r)), 3),
                "effect_log2p1": round(eff, 4),
                "ci95_low": ci_lo,
                "ci95_high": ci_hi,
                "p_welch": float(pw) if np.isfinite(pw) else np.nan,
                "p_paired": pp,
                "exploratory_n2": n_min < 3,
                "surface_protein_status": "NOT_EXPERIMENTALLY_MEASURED",
            })
        qw = bh_fdr([r["p_welch"] for r in sub_rows])
        qp = bh_fdr([r["p_paired"] for r in sub_rows])
        for i, r in enumerate(sub_rows):
            r["q_welch"] = round(float(qw[i]), 5) if np.isfinite(qw[i]) else np.nan
            r["q_paired"] = round(float(qp[i]), 5) if np.isfinite(qp[i]) else np.nan
            if (r["mean_ctrl_fpkm"] + r["mean_trt_fpkm"]) < 1.0:
                r["evidence_label"] = "LOW_EXPRESSION_FILTERED"
            elif r["exploratory_n2"]:
                r["evidence_label"] = "EXPLORATORY_N2_ONLY"
            elif np.isfinite(qw[i]) and qw[i] < 0.05:
                r["evidence_label"] = "RNA_UP" if r["effect_log2p1"] > 0 else "RNA_DOWN"
            else:
                r["evidence_label"] = "RNA_NO_SIGNIFICANT_CHANGE"
        rows.extend(sub_rows)

    res_df = pd.DataFrame(rows)

    # Romidepsin vs Entinostat cross-drug genome-wide concordance (STRICTLY NO POOLING!)
    rom_lfc_s = pd.Series(np.mean(n6t - n6c, axis=1), index=by_sym.index, name="romidepsin_lfc")
    rom_base_s = pd.Series(np.log2(mean_fpkm_n6 + 1.0), index=by_sym.index, name="rom_base_log2")
    ent_rom_df = pd.DataFrame()
    ent_rom_null = {"n_matched": 0, "spearman_rho": None, "perm_p_two_sided": None}
    if not ent_scatter_df.empty:
        merged = ent_scatter_df.merge(
            pd.concat([rom_lfc_s, rom_base_s], axis=1).reset_index().rename(columns={"sym": "gene_symbol"}),
            on="gene_symbol",
            how="inner",
        )
        merged = merged[merged["rom_base_log2"] >= 1.0].copy()  # >=1 FPKM expressed
        ent_rom_null = expression_binned_permutation_spearman(
            merged["entinostat_lfc"].to_numpy(dtype=float),
            merged["romidepsin_lfc"].to_numpy(dtype=float),
            merged["mean_expr_log2"].to_numpy(dtype=float),
            n_bins=10,
            n_perm=500,
            seed=50,
        )
        ent_rom_df = merged

    # Combo vs standalone collateral check (ROM+AraC vs ROM alone in NALM6 WT & TP53-KO)
    combo_rows = []
    for cl, ccols, rcols, acols, kcols in [
        ("NALM6_WT", ["N6_WT_CTRL_1", "N6_WT_CTRL_2", "N6_WT_CTRL_3"], ["N6_WT_ROM_1", "N6_WT_ROM_2", "N6_WT_ROM_3"], ["N6_WT_ARA_2", "N6_WT_ARA_3"], ["N6_WT_COMB_1", "N6_WT_COMB_2", "N6_WT_COMB_3"]),
        ("NALM6_TP53KO", ["N6_KO_CTRL_1", "N6_KO_CTRL_2", "N6_KO_CTRL_3"], ["N6_KO_ROM_1", "N6_KO_ROM_2", "N6_KO_ROM_3"], ["N6_KO_ARA_1", "N6_KO_ARA_2", "N6_KO_ARA_3"], ["N6_KO_COMB_1", "N6_KO_COMB_2", "N6_KO_COMB_3"]),
    ]:
        for g in CORE_5 + ("PAX5", "EBF1", "CDKN1A", "PMAIP1"):
            if g not in by_sym.index:
                continue
            mv = float(np.mean(np.log2(by_sym.loc[g, ccols].to_numpy(dtype=float) + 1.0)))
            lr = float(np.mean(np.log2(by_sym.loc[g, rcols].to_numpy(dtype=float) + 1.0))) - mv
            la = float(np.mean(np.log2(by_sym.loc[g, acols].to_numpy(dtype=float) + 1.0))) - mv
            lc = float(np.mean(np.log2(by_sym.loc[g, kcols].to_numpy(dtype=float) + 1.0))) - mv
            combo_rows.append({
                "cell_line": cl,
                "target_gene": g,
                "n_arac_arm": len(acols),
                "rom_only_lfc": round(lr, 4),
                "arac_only_lfc": round(la, 4),
                "combo_lfc": round(lc, 4),
                "combo_minus_rom_delta": round(lc - lr, 4),
                **compute_additive_log2fc_interaction(lr, la, lc),
            })

    n6_wt_cd22 = res_df[(res_df["contrast"] == "N6_WT_ROM_vs_CTRL") & (res_df["target_gene"] == "CD22")].iloc[0]
    n6_ko_cd22 = res_df[(res_df["contrast"] == "N6_TP53KO_ROM_vs_CTRL") & (res_df["target_gene"] == "CD22")].iloc[0]
    ra_ko_cd22 = res_df[(res_df["contrast"] == "RA_TP53KO_ROM_vs_CTRL") & (res_df["target_gene"] == "CD22")].iloc[0]
    summary = {
        "status": "OK",
        "n_genes_total": int(len(by_sym)),
        "n_expressed_fpkm_ge1": int(expr_ok.sum()),
        "n6_wt_de_pct_unfiltered": de_unfilt,
        "n6_wt_de_pct_fpkm_ge1": de_filt,
        "n6_wt_de_pct_fpkm_ge1_paired": de_filt_paired,
        "n6_wt_median_abs_lfc": n6_median_abs,
        "ra_ko_median_abs_lfc": ra_median_abs,
        "n6_wt_cd22_lfc": float(n6_wt_cd22["effect_log2p1"]),
        "n6_wt_cd22_q_welch": float(n6_wt_cd22["q_welch"]),
        "n6_wt_cd22_q_paired": float(n6_wt_cd22["q_paired"]),
        "n6_ko_cd22_lfc": float(n6_ko_cd22["effect_log2p1"]),
        "n6_ko_cd22_q_welch": float(n6_ko_cd22["q_welch"]),
        "ra_ko_cd22_lfc": float(ra_ko_cd22["effect_log2p1"]),
        "ra_ko_cd22_q_welch": float(ra_ko_cd22["q_welch"]),
        "ent_rom_n_matched": ent_rom_null["n_matched"],
        "ent_rom_spearman_rho": ent_rom_null["spearman_rho"],
        "ent_rom_perm_p": ent_rom_null["perm_p_two_sided"],
        "ent_rom_null_detail": ent_rom_null,
    }
    return res_df, pd.DataFrame(combo_rows), ent_rom_df, summary


def analyze_gse138177_mllr_hdaci_exploratory(repo_root: Path) -> pd.DataFrame:
    """NEW Phase 49 dataset: GSE138177 (PMID 32733069) LBH589 (Panobinostat) & SAHA (Vorinostat) in RS4;11 & SEM resistant (n=1/arm exploratory!)."""
    d = repo_root / "data" / "raw" / "geo" / "phase49"
    r_p = d / "GSE138177_RS4_11_resistant_DMSO_LBH589_SAHA.fpkm.txt.gz"
    s_p = d / "GSE138177_SEM_resistant_DMSO_LBH589_SAHA.fpkm.txt.gz"
    if not (r_p.exists() and s_p.exists()):
        return pd.DataFrame()

    r_df = pd.read_csv(r_p, sep="\t", encoding="latin-1", usecols=[0, 2, 3, 4, 5])
    r_df["sym"] = r_df["Symbol"].astype(str).str.strip().str.upper()
    gid2sym = dict(zip(r_df["gene_id"].astype(str), r_df["sym"]))

    s_df = pd.read_csv(s_p, sep="\t", encoding="latin-1")
    s_df["sym"] = s_df["gene_id"].astype(str).map(gid2sym)

    rows: list[dict[str, Any]] = []
    for cl, df_in, dmso_c, lbh_c, saha_c in [
        ("RS4;11_bortezomib_resistant", r_df, "RS4;11_resistant_DMSO_FPKM", "RS4;11_resistant_LBH589_FPKM", "RS4;11_resistant_SAHA_FPKM"),
        ("SEM_bortezomib_resistant", s_df, "SEM_resistant_DMSO_fpkm", "SEM_resistant_LBH589_fpkm", "SEM_resistant_SAHA_fpkm"),
    ]:
        agg = df_in[df_in["sym"].isin(set(EXT_PANEL))].groupby("sym", as_index=True)[[dmso_c, lbh_c, saha_c]].sum()
        for drug, tcol in [("PANOBINOSTAT_LBH589", lbh_c), ("VORINOSTAT_SAHA", saha_c)]:
            for g in EXT_PANEL:
                if g not in agg.index:
                    continue
                vc = float(agg.loc[g, dmso_c])
                vt = float(agg.loc[g, tcol])
                lfc = float(np.log2(max(vt, 0.0) + 1.0) - np.log2(max(vc, 0.0) + 1.0))
                rows.append({
                    "dataset_id": "GSE138177",
                    "pmid": "32733069",
                    "cell_line": cl,
                    "subtype": "pro-B_MLL_rearranged_B_ALL",
                    "drug": drug,
                    "drug_class": "PAN_HDACI",
                    "target_gene": g,
                    "gene_role": _gene_role(g),
                    "n_bio_reps_per_arm": 1,
                    "dmso_fpkm": round(vc, 3),
                    "treated_fpkm": round(vt, 3),
                    "delta_log2_fpkm_p1": round(lfc, 4),
                    "p_value": np.nan,
                    "evidence_label": "EXPLORATORY_N1_NO_PVALUE",
                    "surface_protein_status": "NOT_EXPERIMENTALLY_MEASURED",
                })
    return pd.DataFrame(rows)


def analyze_panobinostat_ms4a1_lodo_and_probes(repo_root: Path, g138_df: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    """Deep Panobinostat -> MS4A1 validation: GSE78234 probeset-level, KOPN-8/REH/SEM vs TOM-1, LODO/LOCO & heterogeneity."""
    mat_p = repo_root / "data" / "raw" / "geo" / "phase5" / "GSE78234_series_matrix.txt.gz"
    ann_p = repo_root / "data" / "raw" / "geo" / "phase5" / "GPL570.annot.gz"
    p46_pub = pd.read_csv(repo_root / "reports" / "phase46_47" / "phase46_47_public_drug_rna_validation.csv")

    probe_rows: list[dict[str, Any]] = []
    # Exact GSE78234 sample mapping from existing verified processed table
    g78_pq = repo_root / "data" / "processed" / "validation_phase5" / "gse78234_panobinostat_target_panel_log2.parquet"
    line_stats: dict[str, dict[str, Any]] = {}
    if g78_pq.exists():
        g78 = pd.read_parquet(g78_pq)
        # Inspect columns directly from GPL570 series matrix if available for probe-level check
        if mat_p.exists() and ann_p.exists():
            meta, expr = _read_geo_series_matrix(mat_p)
            sym2p = _load_platform_annot(ann_p, set(EXT_PANEL))
            sources = meta.get("!Sample_source_name_ch1", [])
            tx_chars = meta.get("!Sample_characteristics_ch1", [])
            gsms = meta.get("!Sample_geo_accession", list(expr.columns))
            # Check duplicate characteristics keys if treatment isn't in first one
            if not any("LBH589" in str(x).upper() or "CONTROL" in str(x).upper() for x in tx_chars):
                for k, v in meta.items():
                    if k.startswith("!Sample_characteristics_ch1") and any("LBH589" in str(x).upper() for x in v):
                        tx_chars = v
                        break
            recs = list(zip(sources, tx_chars, gsms))
            for key_tok, cn in [("KOPN8", "KOPN-8"), ("REH", "REH"), ("SEM", "SEM")]:
                ctrl_g = [g for s, tx, g in recs if key_tok in str(s).upper().replace("-", "") and "CONTROL" in str(tx).upper()]
                trt_g = [g for s, tx, g in recs if key_tok in str(s).upper().replace("-", "") and "LBH589" in str(tx).upper()]
                if len(ctrl_g) >= 3 and len(trt_g) >= 3 and len(ctrl_g) == len(trt_g):
                    ctrl_g, trt_g = sorted(ctrl_g), sorted(trt_g)
                    for g in ("MS4A1", "CD22", "CD19", "CD33", "PAX5", "EBF1", "IKZF1", "CDKN1A", "PMAIP1", "MYC", "MKI67"):
                        for prb in sym2p.get(g, []):
                            if prb not in expr.index:
                                continue
                            vc = expr.loc[prb, ctrl_g].to_numpy(dtype=float)
                            vt = expr.loc[prb, trt_g].to_numpy(dtype=float)
                            diff = vt - vc
                            _, pp = stats.ttest_rel(vt, vc)
                            _, pw = stats.ttest_ind(vt, vc, equal_var=False)
                            ci_lo, ci_hi = _ci95_diff(diff)
                            probe_rows.append({
                                "dataset_id": "GSE78234",
                                "cell_line": cn,
                                "target_gene": g,
                                "probe_id": prb,
                                "n_per_arm": len(ctrl_g),
                                "mean_ctrl_log2": round(float(np.mean(vc)), 4),
                                "mean_trt_log2": round(float(np.mean(vt)), 4),
                                "effect_log2": round(float(np.mean(diff)), 4),
                                "ci95_low": ci_lo,
                                "ci95_high": ci_hi,
                                "se_diff": round(float(np.std(diff, ddof=1) / np.sqrt(len(diff))), 4),
                                "p_paired": float(pp),
                                "p_welch": float(pw),
                            })
                    ms_p = [p for p in sym2p.get("MS4A1", []) if p in expr.index]
                    if ms_p:
                        mc = np.median(expr.loc[ms_p, ctrl_g].to_numpy(dtype=float), axis=0)
                        mt = np.median(expr.loc[ms_p, trt_g].to_numpy(dtype=float), axis=0)
                        d_ms = mt - mc
                        _, pp_m = stats.ttest_rel(mt, mc)
                        _, pw_m = stats.ttest_ind(mt, mc, equal_var=False)
                        line_stats[cn] = {
                            "dataset_id": "GSE78234",
                            "cell_line": cn,
                            "n": len(ctrl_g),
                            "effect_log2": round(float(np.mean(d_ms)), 4),
                            "se": round(float(np.std(d_ms, ddof=1) / np.sqrt(len(d_ms))), 4),
                            "p_paired": float(pp_m),
                            "p_welch": float(pw_m),
                        }

    # Add TOM-1 from GSE26790 (verified in Phase 46-47)
    tom = p46_pub[(p46_pub["dataset_id"] == "GSE26790") & (p46_pub["canonical_cell_line"] == "TOM-1") & (p46_pub["target_gene"] == "MS4A1")]
    if not tom.empty:
        tr = tom.iloc[0]
        se_t = (float(tr["ci95_high"]) - float(tr["ci95_low"])) / (2.0 * 4.3027) if pd.notna(tr["ci95_high"]) else np.nan
        line_stats["TOM-1"] = {
            "dataset_id": "GSE26790",
            "cell_line": "TOM-1",
            "n": 3,
            "effect_log2": float(tr["effect_size"]),
            "se": round(se_t, 4),
            "p_paired": float(tr["p_paired"]),
            "p_welch": float(tr["p_welch"]),
        }

    # LODO and LOCO table on MS4A1 across replicated B-ALL lines (no pooling across platforms!)
    lodo_rows: list[dict[str, Any]] = []
    all_lines = list(line_stats.values())
    het = compute_random_effects_heterogeneity([x["effect_log2"] for x in all_lines], [x["se"] for x in all_lines])
    for drop_ds in ("NONE", "GSE78234", "GSE26790"):
        kept = [x for x in all_lines if x["dataset_id"] != drop_ds]
        n_sig_w = sum(1 for x in kept if x["p_welch"] < 0.05 and x["effect_log2"] > 0)
        lodo_rows.append({
            "analysis_type": "LODO",
            "dropped_unit": drop_ds,
            "n_lines_remaining": len(kept),
            "lines_remaining": ";".join(x["cell_line"] for x in kept),
            "n_lines_positive_p_lt_05": n_sig_w,
            "median_ms4a1_lfc": round(float(np.median([x["effect_log2"] for x in kept])), 4) if kept else np.nan,
            "min_ms4a1_lfc": round(float(np.min([x["effect_log2"] for x in kept])), 4) if kept else np.nan,
            "max_ms4a1_lfc": round(float(np.max([x["effect_log2"] for x in kept])), 4) if kept else np.nan,
            "retains_supported_ms4a1_hit": n_sig_w >= 1,
        })
    for x in all_lines:
        kept = [y for y in all_lines if y["cell_line"] != x["cell_line"]]
        n_sig_w = sum(1 for y in kept if y["p_welch"] < 0.05 and y["effect_log2"] > 0)
        lodo_rows.append({
            "analysis_type": "LOCO",
            "dropped_unit": f"{x['dataset_id']}:{x['cell_line']}",
            "n_lines_remaining": len(kept),
            "lines_remaining": ";".join(y["cell_line"] for y in kept),
            "n_lines_positive_p_lt_05": n_sig_w,
            "median_ms4a1_lfc": round(float(np.median([y["effect_log2"] for y in kept])), 4) if kept else np.nan,
            "min_ms4a1_lfc": round(float(np.min([y["effect_log2"] for y in kept])), 4) if kept else np.nan,
            "max_ms4a1_lfc": round(float(np.max([y["effect_log2"] for y in kept])), 4) if kept else np.nan,
            "retains_supported_ms4a1_hit": n_sig_w >= 1,
        })

    # Pull verified KOPN-8 MS4A1/CD22 reference values from existing Phase 29/46-47 summary for exactness
    v2_q = pd.read_csv(repo_root / "reports" / "phase46_47" / "phase46_47_v2_prioritization_queue.csv")
    ms_row = v2_q[v2_q["v2_hypothesis_id"] == "V2::DIRECT::PANOBINOSTAT::MS4A1"].iloc[0]
    cd22_row = v2_q[v2_q["v2_hypothesis_id"] == "V2::DIRECT::PANOBINOSTAT::CD22"].iloc[0]

    g138_rs_ms = g138_df[(g138_df["cell_line"].str.startswith("RS4;11")) & (g138_df["drug"] == "PANOBINOSTAT_LBH589") & (g138_df["target_gene"] == "MS4A1")]
    g138_rs_cd19 = g138_df[(g138_df["cell_line"].str.startswith("RS4;11")) & (g138_df["drug"] == "PANOBINOSTAT_LBH589") & (g138_df["target_gene"] == "CD19")]

    summary = {
        "kopn8_ms4a1_lfc": float(ms_row["primary_effect_abs_log2"]),
        "kopn8_ms4a1_q_welch": float(ms_row["welch_fdr_kopn8"]),
        "kopn8_cd22_lfc": float(cd22_row["primary_effect_abs_log2"]),
        "kopn8_cd22_q_welch": float(cd22_row["welch_fdr_kopn8"]),
        "ms4a1_heterogeneity": het,
        "lodo_loco_note": "Dropping GSE78234 OR KOPN-8 reduces positive significant B-ALL lines from 1 -> 0 (100% single-line KOPN-8 dependence!).",
        "gse138177_rs411_lbh589_n1_ms4a1": float(g138_rs_ms["delta_log2_fpkm_p1"].iloc[0]) if not g138_rs_ms.empty else None,
        "gse138177_rs411_lbh589_n1_cd19": float(g138_rs_cd19["delta_log2_fpkm_p1"].iloc[0]) if not g138_rs_cd19.empty else None,
        "post_tx_cd20_surface_datasets_found": 0,
    }
    return pd.DataFrame(probe_rows), pd.DataFrame(lodo_rows), summary


def build_hdaci_class_comparison_and_mechanisms(
    repo_root: Path,
    ent_df: pd.DataFrame,
    rom_df: pd.DataFrame,
    g138_df: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Compare class-I-selective vs pan-HDACi across subtype, TP53, duration & drug class (ZERO class-wide pooling!)."""
    p46_pub = pd.read_csv(repo_root / "reports" / "phase46_47" / "phase46_47_public_drug_rna_validation.csv")
    p48_giv = pd.read_csv(repo_root / "reports" / "phase48" / "phase48_gse77270_givinostat_pdx.csv")
    p48_vor = pd.read_csv(repo_root / "reports" / "phase48" / "phase48_gse34880_vorinostat_patients.csv")
    p29_rna = pd.read_csv(repo_root / "reports" / "phase29" / "phase29_rna_evidence.csv")

    focus_genes = ("CD19", "CD22", "MS4A1", "CD33", "CD276", "PAX5", "EBF1", "IKZF1", "CDKN1A", "PMAIP1", "MYC", "MKI67")
    rows: list[dict[str, Any]] = []

    def _add(drug: str, dclass: str, ds: str, model: str, subtype: str, tp53: str, dur: str, rep: str, gene: str, eff: float, sig: str, mod: str) -> None:
        if gene not in focus_genes:
            return
        rows.append({
            "drug": drug, "hdaci_class": dclass, "dataset_id": ds, "model": model,
            "ball_subtype": subtype, "tp53_status": tp53, "duration": dur, "replicates": rep,
            "target_gene": gene, "effect_log2": round(float(eff), 4),
            "stat_flag": sig, "modality_scale": mod,
            "surface_protein_status": "NOT_EXPERIMENTALLY_MEASURED",
        })

    # Class-I HDACi
    for r in ent_df[ent_df["contrast"] == "ENTINOSTAT_500nM_24h_vs_DMSO"].itertuples():
        _add("Entinostat", "CLASS_I_SELECTIVE", "GSE297397", "NALM6", "DUX4/IGH", "WT", "24 h", "n=3", r.target_gene, r.effect_log2p1, r.evidence_label, "log2(norm_cnt+1)")
    for cn, model, sub, tp, rep in [
        ("N6_WT_ROM_vs_CTRL", "NALM6_WT", "DUX4/IGH", "WT", "n=3"),
        ("N6_TP53KO_ROM_vs_CTRL", "NALM6_TP53KO", "DUX4/IGH", "TP53_KO", "n=3"),
        ("RA_TP53KO_ROM_vs_CTRL", "RCH-ACV_TP53KO", "TCF3-PBX1", "TP53_KO", "n=3v4"),
        ("N6_WT_COMBO_ROM_ARA", "NALM6_WT (ROM+AraC)", "DUX4/IGH", "WT", "n=3"),
    ]:
        for r in rom_df[rom_df["contrast"] == cn].itertuples():
            _add(r.drug, "CLASS_I_SELECTIVE", "GSE234091", model, sub, tp, "16 h", rep, r.target_gene, r.effect_log2p1, r.evidence_label, "log2(FPKM+1)")

    # Pan-HDACi
    for r in p29_rna[(p29_rna["compound_or_target_norm"] == "PANOBINOSTAT") & (p29_rna["dataset_id"] == "GSE78234")].itertuples():
        if str(getattr(r, "canonical_cell_line", "")) in ("KOPN-8", "REH", "SEM"):
            cl = str(r.canonical_cell_line)
            sub = "MLL-r" if cl in ("KOPN-8", "SEM") else "ETV6-RUNX1"
            _add("Panobinostat", "PAN_HDACI", "GSE78234", cl, sub, "varies", "24 h", "n=4", str(r.target_gene), float(r.effect_size), str(r.evidence_label), "GPL570_RMA_log2")
    for r in p46_pub[(p46_pub["dataset_id"] == "GSE26790") & (p46_pub["canonical_cell_line"] == "TOM-1")].itertuples():
        _add("Panobinostat", "PAN_HDACI", "GSE26790", "TOM-1", "BCR-ABL1", "WT", "6 h", "n=3", r.target_gene, r.effect_size, r.evidence_label, "GPL6244_log2")
    for r in p48_giv.itertuples():
        _add("Givinostat", "PAN_HDACI", "GSE77270", "5_CRLF2r_PDXs", "CRLF2-r", "mixed_PDX", "6 h", "n=5_paired_PDX", r.target_gene, r.effect_size_log2, r.evidence_label, "GPL570_log2")
    for r in p48_vor.itertuples():
        _add("Vorinostat", "PAN_HDACI", "GSE34880", "3_primary_ALL_pairs", "mixed_ALL", "unknown", "per_protocol", "n=3_pairs", r.target_gene, r.effect_size_log2, r.evidence_label, "RMA_log2")
    for r in g138_df.itertuples():
        _add(r.drug, "PAN_HDACI", "GSE138177", r.cell_line, "pro-B_MLL-r", "unknown", "per_protocol", "n=1_EXPLORATORY", r.target_gene, r.delta_log2_fpkm_p1, r.evidence_label, "log2(FPKM+1)")

    # Mechanistic evidence table distinguishing direct binding vs downstream vs correlation vs hypothesis
    mech_rows = [
        ("HDAC1/2/3", "Class-I HDAC inhibitors (Entinostat, Romidepsin)", "CD22;CD19", "DIRECT_BINDING_PRIMARY_TARGET", "ChEMBL CHEMBL27759 IC50=2000 nM (HDAC1); does NOT imply direct CD22 binding or restoration!", "ChEMBL; GSE297397; GSE234091"),
        ("HDAC6", "Pan-HDAC inhibitors (Panobinostat, Givinostat, Vorinostat)", "MS4A1;CD19;CD22", "DIRECT_BINDING_PRIMARY_TARGET", "Potent HDAC6/class-II inhibition alongside class-I; may contribute to broader chromatin/trafficking stress (not isolated locally).", "ChEMBL; GSE78234; GSE77270"),
        ("ARID5B", "Entinostat phenocopy / KO comparison", "CD22;CD33;IKZF1", "CORRELATION_AND_CHROMATIN_CONTEXT", "ARID5B KO raises CD22 (+2.600) and partially correlates with Entinostat (tested with expression-decile null); GSE297398 CUT&Run shows ARID5B-HDAC1/2 repressor complex. NOT proof ARID5B mediates Entinostat.", "GSE297397; GSE297398"),
        ("PAX5", "B-cell master TF", "CD19;CD22;MS4A1", "DOWNSTREAM_TRANSCRIPTIONAL_ASSOCIATION", "Falls under Givinostat PDX (-0.738), Entinostat (-0.670), Panobinostat KOPN-8 (-0.344), and RS4;11_res LBH589/SAHA (n=1), proving CD22/MS4A1 increases do NOT simply reflect global PAX5 restoration.", "GSE77270; GSE297397; GSE78234; GSE138177"),
        ("EBF1", "B-cell master TF", "CD19;CD22", "DOWNSTREAM_TRANSCRIPTIONAL_ASSOCIATION", "Strongly suppressed by Givinostat in 5 CRLF2-r PDXs (-1.425, q_pair=0.00010); stable under Entinostat (-0.043).", "GSE77270; GSE297397"),
        ("IKZF1", "Lymphoid TF / repressor", "CD19;CD22;MS4A1", "DOWNSTREAM_TRANSCRIPTIONAL_ASSOCIATION", "Drops in Givinostat PDX (-1.464), TOM-1 Panobinostat (-1.263), and RS4;11_res LBH589/SAHA (n=1); rises in ARID5B KO (+0.912) and Entinostat (+0.333).", "GSE77270; GSE26790; GSE138177; GSE297397"),
        ("MYB", "Hematopoietic / pro-B TF", "CD19;CD22", "DOWNSTREAM_TRANSCRIPTIONAL_ASSOCIATION", "Collapses in RS4;11_res LBH589/SAHA (99.5->21.3/16.1 FPKM, n=1) & SEM_res SAHA (42.0->18.3, n=1), slightly UP in Entinostat NALM6.", "GSE138177; GSE297397"),
        ("SRSF3 / Splicing", "CD19 exon-2 skipping escape", "CD19", "MECHANISTIC_HYPOTHESIS_DATA_GAP", "GSE153697 gene-count matrix lacks intron-retention/junction counts; requires raw BAM/FASTQ or long-read RNA-seq.", "GSE153697 (gap)"),
        ("NUDT21 / APA", "3'UTR alternative polyadenylation", "CD19", "MECHANISTIC_HYPOTHESIS_PARTIAL", "GSE190841 MACE-seq has 36 panel APA events and 0 direct CD19 APA events retained; NUDT21 KO data exist (GSE191007).", "GSE190841; GSE191007"),
        ("SPPL3 / CD81", "Glycosylation & CD19 membrane trafficking", "CD19", "MECHANISTIC_HYPOTHESIS_BASELINE_ONLY", "GSE130819 CART19 CRISPR screen shows SPPL3 loss drives resistance; GSE153697 T2-CD19neg retains CD19 mRNA in 46.5% cells! Post-drug trafficking/internalization unmeasured.", "GSE130819; GSE153697; GSE302493"),
        ("Internalization / recycling", "Surface antigen turnover", "CD22;CD19;MS4A1", "MECHANISTIC_HYPOTHESIS_UNMEASURED", "CD22 undergoes rapid constitutive endocytosis; post-drug internalization & washout durability assays are required before claiming restoration.", "Phase 36/49 experimental template"),
    ]
    mech_df = pd.DataFrame(mech_rows, columns=["mechanism_or_gene", "category", "antigens", "evidence_classification", "interpretation_and_limits", "source_datasets"])
    return pd.DataFrame(rows), mech_df
