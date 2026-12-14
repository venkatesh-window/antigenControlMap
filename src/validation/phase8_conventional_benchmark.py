"""Phase 8 Conventional Non-CellGemma B-ALL Benchmark: Co-Expression Network, Matched RNA/Protein Concordance & Antigen Trade-Offs."""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from config.settings import AppSettings, get_settings
from src.baseline.statistical_utils import benjamini_hochberg_fdr
from src.validation.b_all_validation import ANTIGEN_PANEL, TARGET_PANEL_20

PRIORITY_REGULATORS_14 = [g for g in TARGET_PANEL_20 if g not in ANTIGEN_PANEL]
CANONICAL_SURFACE_RECEPTORS = {"CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276", "CD81"}


def _apply_bh_fdr(df: pd.DataFrame, p_col: str, out_col: str) -> pd.DataFrame:
    if df.empty or p_col not in df.columns:
        return df
    out = df.copy()
    pvals = pd.to_numeric(out[p_col], errors="coerce").to_numpy(dtype=float)
    valid_idx = [i for i, p in enumerate(pvals) if np.isfinite(p)]
    fdrs = np.full(len(out), np.nan, dtype=float)
    if valid_idx:
        bh = benjamini_hochberg_fdr([float(pvals[i]) for i in valid_idx])
        for pos, val in zip(valid_idx, bh):
            fdrs[pos] = float(val) if np.isfinite(val) else np.nan
    out[out_col] = fdrs
    return out


def compute_ball_regulator_antigen_network(settings: AppSettings) -> pd.DataFrame:
    """Compute Spearman regulator-to-antigen associations across primary B-ALL, 12-line B-ALL, and DepMap B-ALL strictly + Chronos."""
    p8_dir = settings.reports_dir / "phase8"
    p8_dir.mkdir(parents=True, exist_ok=True)

    # 1. GSE153670 primary pre-CART19 B-ALL marrow (n=27)
    cohorts: list[tuple[str, pd.DataFrame]] = []
    e153_p = settings.processed_data_dir / "expression" / "GSE153670" / "normalized_expression.parquet"
    if e153_p.exists():
        e153 = pd.read_parquet(e153_p)
        e153.index = [str(i).upper() for i in e153.index]
        cohorts.append(("GSE153670_PreCART19_BM_n27", e153.loc[e153.index.intersection(TARGET_PANEL_20)]))

    # 2. GSE221273 matched 12 B-ALL DMSO lines
    p221 = settings.raw_data_dir / "geo" / "phase6" / "GSE221273_ControlvsMi2.geneExpressionCounts.tsv.gz"
    if p221.exists():
        raw221 = pd.read_csv(p221, sep="\t")
        gcol = raw221.columns[0]
        raw221[gcol] = raw221[gcol].astype(str).str.upper()
        c_cols = [c for c in raw221.columns[1:] if "mi2_" not in str(c).lower()]
        sub221 = raw221[raw221[gcol].isin(TARGET_PANEL_20)].groupby(gcol)[c_cols].mean(numeric_only=True)
        lib = sub221.sum(axis=0).replace(0, np.nan)
        # Normalize against full library totals if available
        full_lib = raw221[c_cols].apply(pd.to_numeric, errors="coerce").sum(axis=0).replace(0, np.nan)
        cpm = sub221.div(full_lib, axis=1) * 1e6
        l2_221 = np.log2(np.maximum(cpm, 0.0) + 1.0)
        cohorts.append(("GSE221273_BALL_DMSO_n12", l2_221))

    # 3. DepMap strictly filtered B-ALL only vs broader B-cell neoplasm comparator
    dep_e_p = settings.processed_data_dir / "expression" / "DEPMAP_24Q4_PUBLIC" / "normalized_expression.parquet"
    dep_m_p = settings.processed_data_dir / "expression" / "DEPMAP_24Q4_PUBLIC" / "sample_metadata.csv"
    if dep_e_p.exists() and dep_m_p.exists():
        de = pd.read_parquet(dep_e_p)
        de.index = [str(i).upper() for i in de.index]
        de_sub = de.loc[de.index.intersection(TARGET_PANEL_20)]
        dm = pd.read_csv(dep_m_p)
        ball_ids = [
            s
            for s in dm[dm["primary_disease"].astype(str) == "B-Lymphoblastic Leukemia/Lymphoma"]["sample_id"].astype(str)
            if s in de_sub.columns
        ]
        bcell_ids = [
            s for s in dm[dm["is_b_all_or_b_lymphoma"] == True]["sample_id"].astype(str) if s in de_sub.columns  # noqa: E712
        ]
        if ball_ids:
            cohorts.append((f"DEPMAP_24Q4_BALL_Only_n{len(ball_ids)}", de_sub[ball_ids]))
        if bcell_ids:
            cohorts.append((f"DEPMAP_24Q4_BCell_Lineage_n{len(bcell_ids)}", de_sub[bcell_ids]))

    # Strictly B-ALL Chronos CRISPR dependency
    cr_p = settings.processed_data_dir / "perturbation" / "DEPMAP_24Q4_CRISPR" / "depmap_crispr_gene_effect.parquet"
    cr_m = settings.processed_data_dir / "perturbation" / "DEPMAP_24Q4_CRISPR" / "depmap_crispr_model_metadata.csv"
    chronos_ball: dict[str, tuple[float, int]] = {}
    if cr_p.exists() and cr_m.exists():
        cm = pd.read_csv(cr_m)
        ball_cr_ids = set(
            cm[cm["primary_disease"].astype(str) == "B-Lymphoblastic Leukemia/Lymphoma"]["sample_id"].astype(str)
        )
        cr = pd.read_parquet(cr_p)
        cr.index = [str(i).upper() for i in cr.index]
        cols_cr = [c for c in cr.columns if c in ball_cr_ids]
        for g in TARGET_PANEL_20:
            if g in cr.index and cols_cr:
                vals = pd.to_numeric(cr.loc[g, cols_cr], errors="coerce").dropna()
                if not vals.empty:
                    chronos_ball[g] = (float(vals.median()), int(len(vals)))

    rows: list[dict[str, Any]] = []
    for cname, mat in cohorts:
        c_rows: list[dict[str, Any]] = []
        for reg in PRIORITY_REGULATORS_14:
            if reg not in mat.index:
                continue
            rx = pd.to_numeric(mat.loc[reg], errors="coerce").to_numpy(dtype=float)
            med_ch, n_ch = chronos_ball.get(reg, (float("nan"), 0))
            for ag in ANTIGEN_PANEL:
                if ag not in mat.index:
                    continue
                ry = pd.to_numeric(mat.loc[ag], errors="coerce").to_numpy(dtype=float)
                mask = np.isfinite(rx) & np.isfinite(ry)
                n_obs = int(mask.sum())
                if n_obs >= 6 and np.std(rx[mask]) > 0 and np.std(ry[mask]) > 0:
                    rho, pval = spearmanr(rx[mask], ry[mask])
                    rho_f, p_f = float(rho), float(pval)
                else:
                    rho_f, p_f = float("nan"), float("nan")
                c_rows.append(
                    {
                        "benchmark_method": "conventional_spearman_coexpression_non_cellgemma",
                        "cohort_id": cname,
                        "regulator_gene": reg,
                        "target_antigen": ag,
                        "n_biological_units": n_obs,
                        "spearman_r": round(rho_f, 4) if np.isfinite(rho_f) else float("nan"),
                        "p_value": p_f,
                        "b_all_median_chronos": round(med_ch, 4) if np.isfinite(med_ch) else float("nan"),
                        "b_all_chronos_n_lines": n_ch,
                        "pan_essential_risk": bool(np.isfinite(med_ch) and med_ch <= -0.5),
                    }
                )
        c_df = _apply_bh_fdr(pd.DataFrame(c_rows), "p_value", "bh_fdr")
        rows.extend(c_df.to_dict(orient="records"))

    out = pd.DataFrame(rows)
    if not out.empty:
        # Cross-cohort sign concordance across the 3 strictly B-ALL cohorts (GSE153670, GSE221273, DEPMAP_BALL_Only)
        ball_only = out[out["cohort_id"].str.contains("GSE153670|GSE221273|BALL_Only", regex=True)]
        rep_map: dict[tuple[str, str], tuple[int, int]] = {}
        for (reg, ag), grp in ball_only.groupby(["regulator_gene", "target_antigen"]):
            n_pos = int((grp["spearman_r"].fillna(0.0) > 0.25).sum())
            n_neg = int((grp["spearman_r"].fillna(0.0) < -0.25).sum())
            rep_map[(reg, ag)] = (n_pos, n_neg)
        out["ball_cohorts_pos_r_gt_0_25"] = [rep_map.get((r, a), (0, 0))[0] for r, a in zip(out["regulator_gene"], out["target_antigen"])]
        out["ball_cohorts_neg_r_lt_neg0_25"] = [rep_map.get((r, a), (0, 0))[1] for r, a in zip(out["regulator_gene"], out["target_antigen"])]

    out_csv = p8_dir / "phase8_regulator_antigen_network.csv"
    out.to_csv(out_csv, index=False)
    return out


def compute_matched_rna_protein_surface_concordance(settings: AppSettings) -> pd.DataFrame:
    """Compute matched cell-line RNA vs CCLE total-lysate concordance + PXD016800 & AbSeq surface layer."""
    p8_dir = settings.reports_dir / "phase8"
    p8_dir.mkdir(parents=True, exist_ok=True)

    dep_e_p = settings.processed_data_dir / "expression" / "DEPMAP_24Q4_PUBLIC" / "normalized_expression.parquet"
    dep_m_p = settings.processed_data_dir / "expression" / "DEPMAP_24Q4_PUBLIC" / "sample_metadata.csv"
    ccle_e_p = settings.processed_data_dir / "protein" / "CCLE_PROTEOMICS_2020" / "ccle_total_protein_normalized.parquet"
    ccle_m_p = settings.processed_data_dir / "protein" / "CCLE_PROTEOMICS_2020" / "ccle_protein_sample_metadata.csv"
    pxd_e_p = settings.processed_data_dir / "protein" / "PXD016800" / "pxd016800_surfaceome_log2.parquet"
    ab_p = settings.reports_dir / "phase6" / "phase6_abseq_surface_concordance.csv"

    de = pd.read_parquet(dep_e_p) if dep_e_p.exists() else pd.DataFrame()
    if not de.empty:
        de.index = [str(i).upper() for i in de.index]
    dm = pd.read_csv(dep_m_p) if dep_m_p.exists() else pd.DataFrame()
    ccle = pd.read_parquet(ccle_e_p) if ccle_e_p.exists() else pd.DataFrame()
    if not ccle.empty:
        ccle.index = [str(i).upper() for i in ccle.index]
    cm = pd.read_csv(ccle_m_p) if ccle_m_p.exists() else pd.DataFrame()
    pxd = pd.read_parquet(pxd_e_p) if pxd_e_p.exists() else pd.DataFrame()
    if not pxd.empty:
        pxd.index = [str(i).upper() for i in pxd.index]
    ab_df = pd.read_csv(ab_p) if ab_p.exists() else pd.DataFrame()

    # Build clean cell-line map between DepMap sample_id and CCLE column sample_id
    all_pairs: list[tuple[str, str, bool]] = []
    if not dm.empty and not cm.empty:
        dm["clean_line"] = dm["cell_line_name"].astype(str).str.upper().map(lambda s: re.sub(r"[^A-Z0-9]", "", s))
        cm["clean_line"] = cm["stripped_cell_line"].astype(str).str.upper().map(lambda s: re.sub(r"[^A-Z0-9]", "", s))
        ccle_by_clean = cm[cm["sample_id"].isin(ccle.columns)].drop_duplicates("clean_line").set_index("clean_line")["sample_id"].to_dict()
        for _, r in dm.iterrows():
            sid = str(r["sample_id"])
            cln = str(r["clean_line"])
            if sid in de.columns and cln in ccle_by_clean:
                all_pairs.append((sid, str(ccle_by_clean[cln]), bool(r.get("is_lymphoid_lineage", False))))

    rows: list[dict[str, Any]] = []
    for g in TARGET_PANEL_20:
        n_g, r_g, p_g = 0, float("nan"), float("nan")
        n_l, r_l, p_l = 0, float("nan"), float("nan")
        if g in de.index and g in ccle.index and all_pairs:
            x_g, y_g = [], []
            x_l, y_l = [], []
            for d_id, c_id, is_lym in all_pairs:
                xv = float(de.loc[g, d_id])
                yv = float(ccle.loc[g, c_id])
                if np.isfinite(xv) and np.isfinite(yv):
                    x_g.append(xv)
                    y_g.append(yv)
                    if is_lym:
                        x_l.append(xv)
                        y_l.append(yv)
            n_g = len(x_g)
            if n_g >= 8 and np.std(x_g) > 0 and np.std(y_g) > 0:
                rg, pg = spearmanr(x_g, y_g)
                r_g, p_g = float(rg), float(pg)
            n_l = len(x_l)
            if n_l >= 6 and np.std(x_l) > 0 and np.std(y_l) > 0:
                rl, pl = spearmanr(x_l, y_l)
                r_l, p_l = float(rl), float(pl)

        pxd_n, pxd_mean = 0, float("nan")
        if g in pxd.index:
            pv = pd.to_numeric(pxd.loc[g], errors="coerce").dropna()
            pxd_n = int(len(pv))
            if pxd_n > 0:
                pxd_mean = float(pv.mean())

        ab_rho = float("nan")
        if not ab_df.empty and g in ANTIGEN_PANEL:
            sub_a = ab_df[ab_df["rna_gene"] == g]
            if not sub_a.empty:
                ab_rho = float(sub_a["spearman_r"].mean())

        is_surface_receptor = g in CANONICAL_SURFACE_RECEPTORS
        if is_surface_receptor and np.isfinite(ab_rho) and ab_rho < 0.25:
            concordance_cls = "SURFACE_RECEPTOR_WEAK_SC_RNA_TO_EPITOPE_DECOUPLED"
        elif is_surface_receptor and pxd_n > 0 and np.isfinite(r_l) and r_l >= 0.4:
            concordance_cls = "SURFACE_RECEPTOR_RNA_TO_TOTAL_LINKED_EPITOPE_UNPROVEN"
        elif is_surface_receptor and pxd_n > 0:
            concordance_cls = "SURFACE_RECEPTOR_DETECTED_RNA_WEAK_LINK"
        elif pxd_n > 0:
            concordance_cls = "INTRACELLULAR_PROTEIN_BIOTIN_COCAPTURE_NOT_CAR_TARGET"
        elif n_g > 0:
            concordance_cls = "INTRACELLULAR_NON_SURFACEOME_PROTEIN"
        else:
            concordance_cls = "MISSING_PROTEOMICS_COVERAGE"

        rows.append(
            {
                "gene_symbol": g,
                "is_target_antigen": g in ANTIGEN_PANEL,
                "is_canonical_plasma_membrane_receptor": is_surface_receptor,
                "matched_all_lines_n": n_g,
                "rna_vs_ccle_total_all_spearman_r": round(r_g, 4) if np.isfinite(r_g) else float("nan"),
                "rna_vs_ccle_total_all_p": p_g,
                "matched_lymphoid_lines_n": n_l,
                "rna_vs_ccle_total_lymphoid_spearman_r": round(r_l, 4) if np.isfinite(r_l) else float("nan"),
                "rna_vs_ccle_total_lymphoid_p": p_l,
                "pxd016800_surface_n": pxd_n,
                "pxd016800_surface_mean_log2": round(pxd_mean, 4) if np.isfinite(pxd_mean) else float("nan"),
                "gse302493_sc_rna_vs_abseq_surface_rho": round(ab_rho, 4) if np.isfinite(ab_rho) else float("nan"),
                "multi_omic_concordance_class": concordance_cls,
            }
        )

    out = _apply_bh_fdr(pd.DataFrame(rows), "rna_vs_ccle_total_all_p", "rna_vs_ccle_total_all_fdr")
    out = _apply_bh_fdr(out, "rna_vs_ccle_total_lymphoid_p", "rna_vs_ccle_total_lymphoid_fdr")
    out_csv = p8_dir / "phase8_rna_protein_surface_concordance.csv"
    out.to_csv(out_csv, index=False)
    return out


def compute_phase8_conventional_benchmark_and_tradeoffs(settings: AppSettings) -> dict[str, Any]:
    """Build conventional (non-CellGemma) B-ALL perturbation heterogeneity and 6-antigen trade-off closure."""
    p8_dir = settings.reports_dir / "phase8"
    p8_dir.mkdir(parents=True, exist_ok=True)

    # A. Line-resolved heterogeneity in GSE191007 + sample-level contrasts from Phase 7
    e191_p = settings.processed_data_dir / "expression" / "GSE191007" / "normalized_expression.parquet"
    m191_p = settings.processed_data_dir / "expression" / "GSE191007" / "sample_metadata.csv"
    bench_rows: list[dict[str, Any]] = []
    if e191_p.exists() and m191_p.exists():
        e191 = pd.read_parquet(e191_p)
        e191.index = [str(i).upper() for i in e191.index]
        m191 = pd.read_csv(m191_p)
        for ln in ("697", "NALM6", "Reh"):
            for target, is_b1 in (("ZNF143", True), ("NUDT21", False)):
                ca = m191[(m191["cell_type_or_line"] == ln) & (m191["perturbation_target"] == target)]["sample_id"].tolist()
                if is_b1:
                    cb = m191[(m191["cell_type_or_line"] == ln) & (m191["perturbation_target"] == "ROSA26 (control)") & (m191["sample_id"].str.contains("batch1"))]["sample_id"].tolist()
                else:
                    cb = m191[(m191["cell_type_or_line"] == ln) & (m191["perturbation_target"] == "ROSA26 (control)") & (~m191["sample_id"].str.contains("batch1"))]["sample_id"].tolist()
                if not (ca and cb):
                    continue
                for ag in ANTIGEN_PANEL:
                    if ag not in e191.index:
                        continue
                    va = pd.to_numeric(e191.loc[ag, ca], errors="coerce").dropna()
                    vb = pd.to_numeric(e191.loc[ag, cb], errors="coerce").dropna()
                    lfc = float(va.mean() - vb.mean())
                    bench_rows.append(
                        {
                            "benchmark_label": "conventional_computational_benchmark_non_cellgemma",
                            "dataset_accession": "GSE191007",
                            "cell_line_or_cohort": f"BCP-ALL line {ln}",
                            "intervention": f"CRISPR sg{target} vs sgROSA",
                            "target_antigen": ag,
                            "n_treated_replicates": int(len(va)),
                            "n_control_replicates": int(len(vb)),
                            "log2_fc_rna": round(lfc, 4),
                            "direction": "UP" if lfc > 0.1 else ("DOWN" if lfc < -0.1 else "FLAT"),
                            "surface_protein_measured": False,
                        }
                    )

    bench_df = pd.DataFrame(bench_rows)
    bench_csv = p8_dir / "phase8_conventional_ball_benchmark.csv"
    bench_df.to_csv(bench_csv, index=False)

    # B. Complete 6-Antigen Secondary Trade-Off Matrix from non-pseudoreplicated Phase 7 contrasts
    p7_s_p = settings.reports_dir / "phase7" / "phase7_sample_level_ball_validation.csv"
    trade_rows: list[dict[str, Any]] = []
    if p7_s_p.exists():
        p7_df = pd.read_csv(p7_s_p)
        p7_df = p7_df[
            (p7_df["excluded_from_validation_score"] == False)  # noqa: E712
            & (p7_df["is_b_all_context"] == True)  # noqa: E712
            & (p7_df["is_target_antigen"] == True)  # noqa: E712
        ].copy()
        for (acc, contrast), grp in p7_df.groupby(["dataset_accession", "contrast"]):
            cd19_r = grp[grp["gene_symbol"] == "CD19"]
            if cd19_r.empty:
                continue
            c19_lfc = float(cd19_r["log2_fc_a_vs_b"].iloc[0])
            c19_fdr = float(cd19_r["sample_level_adj_p_value"].iloc[0]) if pd.notna(cd19_r["sample_level_adj_p_value"].iloc[0]) else float("nan")
            n_units = int(cd19_r["n_biological_units"].iloc[0])
            for sec in [a for a in ANTIGEN_PANEL if a != "CD19"]:
                sr = grp[grp["gene_symbol"] == sec]
                if sr.empty:
                    continue
                s_lfc = float(sr["log2_fc_a_vs_b"].iloc[0])
                s_p = float(sr["sample_level_p_value"].iloc[0]) if pd.notna(sr["sample_level_p_value"].iloc[0]) else float("nan")
                s_fdr = float(sr["sample_level_adj_p_value"].iloc[0]) if pd.notna(sr["sample_level_adj_p_value"].iloc[0]) else float("nan")

                sec_sig = np.isfinite(s_fdr) and s_fdr < 0.05
                c19_sig_up = np.isfinite(c19_fdr) and c19_fdr < 0.05 and c19_lfc > 0.2
                if sec == "CD276" and s_lfc > 0.5:
                    pat = "CHECKPOINT_CD276_INDUCTION_RISK"
                elif s_lfc < -0.15 and sec_sig and not c19_sig_up:
                    pat = "COLLATERAL_ESCAPE_RISK"
                elif (c19_lfc > 0.2 and s_lfc < -0.2) or (c19_lfc < -0.2 and s_lfc > 0.2):
                    pat = "DIVERGENT_TRADEOFF"
                elif c19_lfc > 0.2 and s_lfc > 0.2 and (c19_sig_up or sec_sig):
                    pat = "CONCORDANT_GAIN_RNA_ONLY"
                elif s_lfc > 0.5 and not c19_sig_up:
                    pat = "SECONDARY_GAIN_WITHOUT_CD19_RESCUE"
                else:
                    pat = "NON_SIGNIFICANT_NO_RESTORATION"

                trade_rows.append(
                    {
                        "dataset_accession": acc,
                        "contrast": contrast,
                        "n_biological_units": n_units,
                        "cd19_rna_lfc": round(c19_lfc, 4),
                        "cd19_fdr": round(c19_fdr, 4) if np.isfinite(c19_fdr) else float("nan"),
                        "secondary_antigen": sec,
                        "secondary_rna_lfc": round(s_lfc, 4),
                        "secondary_paired_p": round(s_p, 5) if np.isfinite(s_p) else float("nan"),
                        "secondary_fdr": round(s_fdr, 4) if np.isfinite(s_fdr) else float("nan"),
                        "tradeoff_classification": pat,
                        "surface_protein_verified": False,
                        "clinical_or_killing_claim_allowed": False,
                    }
                )

    trade_df = pd.DataFrame(trade_rows)
    trade_csv = p8_dir / "phase8_secondary_antigen_tradeoffs.csv"
    trade_df.to_csv(trade_csv, index=False)

    net_df = compute_ball_regulator_antigen_network(settings)
    conc_df = compute_matched_rna_protein_surface_concordance(settings)

    return {
        "benchmark_df": bench_df,
        "benchmark_csv": str(bench_csv),
        "tradeoffs_df": trade_df,
        "tradeoffs_csv": str(trade_csv),
        "network_df": net_df,
        "network_csv": str(p8_dir / "phase8_regulator_antigen_network.csv"),
        "concordance_df": conc_df,
        "concordance_csv": str(p8_dir / "phase8_rna_protein_surface_concordance.csv"),
    }
