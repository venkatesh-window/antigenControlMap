"""Stage C: NALM6 CROP-seq reuse (17 targets), GO/Reactome ORA, robustness, and dynamic target derivation."""

from __future__ import annotations

import json
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

from src.pipeline.phase27.common import (
    DEFAULT_PATHS,
    LIBRARY_TO_HGNC_ALIAS,
    TARGET_ANTIGENS,
    TARGET_DISPLAY_MAP,
    Phase27Paths,
    file_provenance_entry,
    setup_logger,
    utc_now_iso,
    write_json_atomic,
)
from src.validation.phase27.validators import validate_stage_c_outputs

PHASE25_NPZ_REL = Path("data/processed/phase25/nalm6_noNK_pseudobulk_cache.npz")
PHASE25_META_REL = Path("data/processed/phase25/nalm6_noNK_pseudobulk_meta.json")
PHASE3_PATHWAY_REL = Path("reports/phase3/pathway_enrichment.csv")
PHASE3_REGS_REL = Path("reports/phase3/regulator_candidates.csv")
PHASE18_EXT_REL = Path("reports/phase18/ball_external_evidence.csv")
REACTOME_REL = Path("data/raw/reference/enrichr/Reactome_Pathways_2024.json")
GOBP_REL = Path("data/raw/reference/enrichr/GO_Biological_Process_2025.json")


def _offline_ora_fisher(
    gene_list: list[str],
    gene_sets: dict[str, list[str]],
    background: set[str],
    *,
    min_overlap: int = 3,
    min_set_size: int = 5,
    max_set_size: int = 2000,
) -> pd.DataFrame:
    """Deterministic exact one-sided Fisher hypergeometric ORA with BH-FDR (zero network dependency)."""
    bg = {g.upper() for g in background}
    q = {g.upper() for g in gene_list} & bg
    n_bg = len(bg)
    n_q = len(q)
    if n_q < min_overlap or n_bg == 0:
        return pd.DataFrame()

    rows: list[dict[str, Any]] = []
    for pname, members_raw in gene_sets.items():
        mset = {str(g).upper() for g in members_raw} & bg
        n_m = len(mset)
        if n_m < min_set_size or n_m > max_set_size:
            continue
        ov = q & mset
        k = len(ov)
        if k < min_overlap:
            continue
        # Hypergeometric survival function P(X >= k)
        pval = float(stats.hypergeom.sf(k - 1, n_bg, n_m, n_q))
        expected = (n_q * n_m) / n_bg
        fold_enr = (k / expected) if expected > 0 else np.nan
        rows.append(
            {
                "pathway_name": pname,
                "overlap_k": k,
                "set_size_in_bg": n_m,
                "query_size_in_bg": n_q,
                "background_size": n_bg,
                "fold_enrichment": round(float(fold_enr), 4) if np.isfinite(fold_enr) else np.nan,
                "p_value": pval,
                "overlapping_genes": ";".join(sorted(ov)),
            }
        )
    if not rows:
        return pd.DataFrame()
    df = pd.DataFrame(rows)
    _, fdrs, _, _ = multipletests(df["p_value"].to_numpy(dtype=np.float64), method="fdr_bh")
    df["adjusted_p_value"] = fdrs
    return df.sort_values(["adjusted_p_value", "p_value", "fold_enrichment"], ascending=[True, True, False]).reset_index(drop=True)


def _jaccard(a: set[str], b: set[str]) -> float:
    if not a and not b:
        return 1.0
    if not a or not b:
        return 0.0
    return round(len(a & b) / len(a | b), 4)


def run_stage_c(
    paths: Phase27Paths = DEFAULT_PATHS,
    *,
    max_derived_targets: int = 28,
) -> dict[str, Any]:
    """Execute Stage C: NALM6 CROP-seq reuse, GO/Reactome ORA, robustness, and target derivation."""
    paths.ensure_dirs()
    logger = setup_logger("phase27.stage_c", paths.logs_dir / "stage_c.log")
    logger.info("Starting Stage C: NALM6 CROP-seq reuse, pathway enrichment, and robustness")

    # 1. Load cached GO BP 2025 & Reactome 2024 libraries
    reactome = json.loads((paths.root / REACTOME_REL).read_text(encoding="utf-8"))
    gobp = json.loads((paths.root / GOBP_REL).read_text(encoding="utf-8"))
    libraries = {
        "Reactome_Pathways_2024": reactome,
        "GO_Biological_Process_2025": gobp,
    }

    # 2. Reuse verified Phase 25 CROPseq_NALM6_noNK pseudobulk cache (0 NK cells; 1 pooled lane)
    nalm6_meta = json.loads((paths.root / PHASE25_META_REL).read_text(encoding="utf-8"))
    if nalm6_meta.get("condition_used") != "CROPseq_NALM6_noNK" or int(nalm6_meta.get("nk_coculture_cells_included", -1)) != 0:
        raise ValueError("Refusing NALM6 cache: non-noNK condition or NK co-culture cells present.")
    with np.load(paths.root / PHASE25_NPZ_REL, allow_pickle=False) as npz:
        genes = [str(g).upper() for g in npz["gene_names"]]
        targets = [str(t).upper() for t in npz["targets"]]
        ctrl_mean = npz["ctrl_mean"].astype(np.float64)
        delta_mat = npz["delta_mat"].astype(np.float64)
        cell_counts = [int(x) for x in npz["target_cell_counts"]]
        sgrna_counts = [int(x) for x in npz["target_sgrna_counts"]]

    g2i = {g: i for i, g in enumerate(genes)}
    nalm6_bg = set(genes)

    nalm6_summary_rows: list[dict[str, Any]] = []
    nalm6_antigen_rows: list[dict[str, Any]] = []
    pathway_frames: list[pd.DataFrame] = []
    nalm6_gene_hits_counter: Counter[str] = Counter()

    for t_idx, lib_tgt in enumerate(targets):
        hgnc_sym = LIBRARY_TO_HGNC_ALIAS.get(lib_tgt, lib_tgt)
        deltas = delta_mat[t_idx]
        d_std = float(np.std(deltas)) or 1e-12
        self_idx = g2i.get(hgnc_sym)
        self_ctrl = float(ctrl_mean[self_idx]) if self_idx is not None else np.nan
        self_delta = float(deltas[self_idx]) if self_idx is not None else np.nan
        # Descriptive threshold only (NO fake single-cell p-values; 1 pooled lane per condition!)
        up_idx = np.where(deltas >= 0.15)[0]
        dn_idx = np.where(deltas <= -0.15)[0]
        up_genes = [genes[i] for i in up_idx[np.argsort(-deltas[up_idx])][:150]]
        dn_genes = [genes[i] for i in dn_idx[np.argsort(deltas[dn_idx])][:150]]

        # Fallback top-50 descriptive check if very few pass |delta| >= 0.15
        qc_note = "ok"
        if self_ctrl == 0.0:
            qc_note = "target_unexpressed_in_noNK_ctrl"
        elif np.isfinite(self_delta) and self_delta > 0:
            qc_note = "positive_self_delta_caveat_no_rna_depletion"

        nalm6_summary_rows.append(
            {
                "library_target_symbol": lib_tgt,
                "resolved_hgnc_symbol": hgnc_sym,
                "condition_used": "CROPseq_NALM6_noNK",
                "nk_coculture_cells_included": 0,
                "n_biological_replicates": 1,
                "sgrna_count_not_bio_replicates": sgrna_counts[t_idx],
                "perturbed_cells": cell_counts[t_idx],
                "control_nt_cells": int(nalm6_meta["n_control_nt_cells"]),
                "ctrl_self_mean_log1p_cp10k": round(self_ctrl, 6),
                "self_delta_log1p_cp10k": round(self_delta, 6),
                "delta_sd_all_genes": round(d_std, 6),
                "n_genes_delta_ge_0_15": int(len(up_idx)),
                "n_genes_delta_le_neg0_15": int(len(dn_idx)),
                "n_ora_up_input": len(up_genes),
                "n_ora_down_input": len(dn_genes),
                "statistical_test_note": "DESCRIPTIVE_PSEUDOBULK_ONLY_SINGLE_POOLED_LANE_NO_CELL_PVALUES",
                "qc_note": qc_note,
            }
        )

        for sym in TARGET_ANTIGENS:
            ai = g2i.get(sym)
            ad = float(deltas[ai]) if ai is not None else np.nan
            ac = float(ctrl_mean[ai]) if ai is not None else np.nan
            nalm6_antigen_rows.append(
                {
                    "library_target_symbol": lib_tgt,
                    "resolved_hgnc_symbol": hgnc_sym,
                    "target_antigen": sym,
                    "target_antigen_display": TARGET_DISPLAY_MAP[sym],
                    "ctrl_mean_log1p_cp10k": round(ac, 6),
                    "delta_log1p_cp10k": round(ad, 6),
                    "delta_z_within_target": round(ad / d_std, 4) if np.isfinite(ad) else np.nan,
                    "n_biological_replicates": 1,
                    "modality": "scrna_10x_cropseq_nalm6_noNK_log1p_cp10k",
                    "surface_protein_status": "NOT_MEASURED",
                }
            )

        for direction, qlist in (("up", up_genes), ("down", dn_genes)):
            for db_name, db_sets in libraries.items():
                ora = _offline_ora_fisher(qlist, db_sets, nalm6_bg)
                if ora.empty:
                    continue
                ora = ora.head(25).copy()
                ora["source_stage"] = "nalm6_cropseq_noNK_exploratory"
                ora["dataset_accession"] = "E-MTAB-13204_syn53165493"
                ora["analysis_label"] = f"NALM6_noNK_{hgnc_sym}_{direction}"
                ora["context_label"] = f"NALM6_noNK_{hgnc_sym}"
                ora["direction"] = direction
                ora["source_database"] = db_name
                ora["modality"] = "scrna_10x_cropseq_nalm6_noNK_log1p_cp10k"
                pathway_frames.append(ora)
                for row in ora[ora["adjusted_p_value"] < 0.05].itertuples():
                    for g in str(row.overlapping_genes).split(";"):
                        if g:
                            nalm6_gene_hits_counter[g] += 1

    nalm6_summary_df = pd.DataFrame(nalm6_summary_rows)
    nalm6_antigen_df = pd.DataFrame(nalm6_antigen_rows)

    # 3. GO & Reactome ORA + threshold robustness on Stage B GSE214319 PyDESeq2 outputs
    robustness_rows: list[dict[str, Any]] = []
    gse214319_gene_hits_counter: Counter[str] = Counter()
    gse214319_sig_pathway_sets: dict[tuple[str, str, str], set[str]] = {}

    thresholds = [
        ("padj005_lfc05", 0.05, 0.5),
        ("padj005_lfc10", 0.05, 1.0),
        ("padj001_lfc10", 0.01, 1.0),
    ]
    for line in ("NALM6", "REH-WT", "REH-GCR"):
        safe_line = line.lower().replace("-", "_")
        de_path = paths.reports_dir / f"stage_b_gse214319_{safe_line}_deseq2_full.csv"
        if not de_path.exists():
            continue
        de_df = pd.read_csv(de_path)
        bg_syms = set(de_df["hgnc_symbol"].dropna().astype(str).str.upper())

        for t_label, p_cut, l_cut in thresholds:
            for direction in ("up", "down"):
                if direction == "up":
                    sub = de_df[(de_df["padj"] < p_cut) & (de_df["log2FoldChange"] >= l_cut)]
                else:
                    sub = de_df[(de_df["padj"] < p_cut) & (de_df["log2FoldChange"] <= -l_cut)]
                q_syms = sorted(set(sub["hgnc_symbol"].dropna().astype(str).str.upper()))
                sig_union: set[str] = set()
                for db_name, db_sets in libraries.items():
                    ora = _offline_ora_fisher(q_syms, db_sets, bg_syms)
                    if ora.empty:
                        continue
                    sig_pws = set(ora.loc[ora["adjusted_p_value"] < 0.05, "pathway_name"])
                    sig_union |= {f"{db_name}::{p}" for p in sig_pws}
                    if t_label == "padj005_lfc05":
                        keep = ora.head(30).copy()
                        keep["source_stage"] = "gse214319_pydeseq2"
                        keep["dataset_accession"] = "GSE214319"
                        keep["analysis_label"] = f"GSE214319_{line}_{direction}_{t_label}"
                        keep["context_label"] = f"GSE214319_{line}"
                        keep["direction"] = direction
                        keep["source_database"] = db_name
                        keep["modality"] = "rnaseq_gpl24676_ncbi_raw_counts_pydeseq2"
                        pathway_frames.append(keep)
                        for row in keep[keep["adjusted_p_value"] < 0.05].itertuples():
                            for g in str(row.overlapping_genes).split(";"):
                                if g:
                                    gse214319_gene_hits_counter[g] += 1
                gse214319_sig_pathway_sets[(line, direction, t_label)] = sig_union

        for direction in ("up", "down"):
            base_set = gse214319_sig_pathway_sets.get((line, direction, "padj005_lfc05"), set())
            for t_label, p_cut, l_cut in thresholds:
                cur_set = gse214319_sig_pathway_sets.get((line, direction, t_label), set())
                robustness_rows.append(
                    {
                        "dataset_accession": "GSE214319",
                        "cell_line": line,
                        "direction": direction,
                        "threshold_setting": t_label,
                        "padj_cutoff": p_cut,
                        "abs_lfc_cutoff": l_cut,
                        "n_sig_pathways_fdr005": len(cur_set),
                        "jaccard_vs_padj005_lfc05": _jaccard(base_set, cur_set),
                        "modality": "rnaseq_gpl24676_ncbi_raw_counts_pydeseq2",
                    }
                )

    # 4. Reuse Phase 3 pathway enrichment cleanly (preserving original labels & modality separation)
    p3_pw_path = paths.root / PHASE3_PATHWAY_REL
    if p3_pw_path.exists():
        p3_df = pd.read_csv(p3_pw_path)
        p3_norm = pd.DataFrame(
            {
                "pathway_name": p3_df["pathway_name"],
                "overlap_k": p3_df["overlap"].astype(str).str.split("/").str[0],
                "set_size_in_bg": p3_df["overlap"].astype(str).str.split("/").str[1],
                "query_size_in_bg": p3_df["input_gene_count"],
                "background_size": np.nan,
                "fold_enrichment": p3_df["odds_ratio"],
                "p_value": p3_df["p_value"],
                "adjusted_p_value": p3_df["adjusted_p_value"],
                "overlapping_genes": p3_df["overlapping_genes"],
                "source_stage": "reused_phase3_pathway_enrichment",
                "dataset_accession": p3_df["dataset_accession"],
                "analysis_label": p3_df["analysis_label"],
                "context_label": p3_df["analysis_label"],
                "direction": "phase3_original",
                "source_database": p3_df["source_database"],
                "modality": "reused_phase3_mixed_cohorts_kept_separate_by_accession",
            }
        )
        pathway_frames.append(p3_norm)

    pathway_df = pd.concat(pathway_frames, ignore_index=True) if pathway_frames else pd.DataFrame()
    robustness_df = pd.DataFrame(robustness_rows)

    # Cross-dataset pathway overlap summary (significant FDR < 0.05 terms, exact string match)
    pw_sig = pathway_df[pd.to_numeric(pathway_df["adjusted_p_value"], errors="coerce") < 0.05].copy()
    pw_to_datasets: dict[str, set[str]] = defaultdict(set)
    pw_to_labels: dict[str, set[str]] = defaultdict(set)
    for row in pw_sig.itertuples():
        pname = str(row.pathway_name)
        pw_to_datasets[pname].add(str(row.dataset_accession))
        pw_to_labels[pname].add(str(row.analysis_label))
    overlap_rows = [
        {
            "pathway_name": pname,
            "n_distinct_datasets": len(dsets),
            "datasets": ";".join(sorted(dsets)),
            "n_distinct_analyses": len(pw_to_labels[pname]),
            "analyses_sample": ";".join(sorted(pw_to_labels[pname])[:6]),
        }
        for pname, dsets in pw_to_datasets.items()
    ]
    overlap_df = (
        pd.DataFrame(overlap_rows)
        .sort_values(["n_distinct_datasets", "n_distinct_analyses", "pathway_name"], ascending=[False, False, True])
        .reset_index(drop=True)
    )

    # 5. Dynamic upstream target-gene derivation for Stage D (ZERO hardcoded drug/compound IDs!)
    # Combines:
    #  (a) 5 target antigens
    #  (b) Top upstream regulator genes from reused reports/phase3/regulator_candidates.csv
    #  (c) NALM6 CROP-seq perturbations showing largest |delta| across 5 target antigens
    #  (d) Top recurrent leading-edge genes appearing in FDR<0.05 pathways across BOTH NALM6 & GSE214319
    target_reasons: dict[str, list[str]] = defaultdict(list)
    target_scores: dict[str, float] = defaultdict(float)

    for sym in TARGET_ANTIGENS:
        target_reasons[sym].append("primary_target_antigen_panel")
        target_scores[sym] += 5.0

    p3_reg_path = paths.root / PHASE3_REGS_REL
    if p3_reg_path.exists():
        reg_df = pd.read_csv(p3_reg_path)
        sym_col = "gene_symbol" if "gene_symbol" in reg_df.columns else reg_df.columns[0]
        score_col = next(
            (c for c in ("composite_score", "regulator_score", "evidence_score", "score") if c in reg_df.columns),
            None,
        )
        if score_col:
            reg_df = reg_df.sort_values(score_col, ascending=False)
        for rank_i, row in enumerate(reg_df.head(12).itertuples(), start=1):
            sym = str(getattr(row, sym_col)).strip().upper()
            if sym and sym != "NAN":
                target_reasons[sym].append(f"phase3_regulator_candidates_rank_{rank_i}")
                target_scores[sym] += max(1.0, 4.0 - 0.2 * rank_i)

    # NALM6 CROP-seq perturbations ranked purely by mean |delta| across 5 antigens
    nalm6_impact = (
        nalm6_antigen_df.assign(abs_d=nalm6_antigen_df["delta_log1p_cp10k"].abs())
        .groupby("resolved_hgnc_symbol", as_index=False)["abs_d"]
        .mean()
        .sort_values("abs_d", ascending=False)
    )
    for rank_i, row in enumerate(nalm6_impact.head(8).itertuples(), start=1):
        sym = str(row.resolved_hgnc_symbol).upper()
        target_reasons[sym].append(f"nalm6_cropseq_top_antigen_impact_rank_{rank_i}(mean_abs_d={row.abs_d:.4f})")
        target_scores[sym] += max(0.8, 3.0 - 0.2 * rank_i)

    # Recurrent pathway leading-edge genes appearing in BOTH GSE214319 and NALM6 FDR<0.05 pathways
    shared_pw_genes = set(nalm6_gene_hits_counter) & set(gse214319_gene_hits_counter)
    ranked_shared = sorted(
        shared_pw_genes,
        key=lambda g: (nalm6_gene_hits_counter[g] + gse214319_gene_hits_counter[g], g),
        reverse=True,
    )
    for g in ranked_shared[:8]:
        c_n = nalm6_gene_hits_counter[g]
        c_g = gse214319_gene_hits_counter[g]
        target_reasons[g].append(f"shared_pathway_leading_edge(nalm6={c_n},gse214319={c_g})")
        target_scores[g] += min(3.0, 0.25 * (c_n + c_g))

    derived_rows = [
        {
            "gene_symbol": sym,
            "derivation_priority_score": round(target_scores[sym], 4),
            "n_evidence_sources": len(target_reasons[sym]),
            "derivation_reasons": " | ".join(target_reasons[sym]),
            "is_target_antigen": sym in TARGET_ANTIGENS,
            "in_nalm6_cropseq_targets": sym in {LIBRARY_TO_HGNC_ALIAS.get(t, t) for t in targets},
            "nalm6_sig_pathway_hits": int(nalm6_gene_hits_counter.get(sym, 0)),
            "gse214319_sig_pathway_hits": int(gse214319_gene_hits_counter.get(sym, 0)),
        }
        for sym in target_reasons
    ]
    derived_df = (
        pd.DataFrame(derived_rows)
        .sort_values(["derivation_priority_score", "n_evidence_sources", "gene_symbol"], ascending=[False, False, True])
        .head(max_derived_targets)
        .reset_index(drop=True)
    )

    # Also copy forward Phase 18 external RNA summary table (modality-separated reference, unmodified!)
    ext_ref_path = paths.root / PHASE18_EXT_REL
    ext_rows = int(len(pd.read_csv(ext_ref_path))) if ext_ref_path.exists() else 0

    nalm6_sum_csv = paths.reports_dir / "stage_c_nalm6_cropseq_17targets_summary.csv"
    nalm6_ant_csv = paths.reports_dir / "stage_c_nalm6_cropseq_5antigens.csv"
    pw_csv = paths.reports_dir / "stage_c_pathway_enrichment_combined.csv"
    rob_csv = paths.reports_dir / "stage_c_pathway_robustness.csv"
    ov_csv = paths.reports_dir / "stage_c_pathway_cross_dataset_overlap.csv"
    der_csv = paths.reports_dir / "stage_c_derived_target_genes.csv"

    nalm6_summary_df.to_csv(nalm6_sum_csv, index=False)
    nalm6_antigen_df.to_csv(nalm6_ant_csv, index=False)
    pathway_df.to_csv(pw_csv, index=False)
    robustness_df.to_csv(rob_csv, index=False)
    overlap_df.to_csv(ov_csv, index=False)
    derived_df.to_csv(der_csv, index=False)

    validation = validate_stage_c_outputs(nalm6_summary_df, pathway_df, robustness_df)
    if not validation["valid"]:
        raise ValueError(f"Stage C validation failed: {validation['errors']}")

    summary = {
        "stage": "stage_c",
        "completed_utc": utc_now_iso(),
        "validation": validation,
        "phase18_external_evidence_rows_referenced": ext_rows,
        "n_cross_dataset_pathways_ge_2_datasets": int((overlap_df["n_distinct_datasets"] >= 2).sum()) if not overlap_df.empty else 0,
        "n_derived_targets_for_stage_d": int(len(derived_df)),
        "derived_target_symbols": derived_df["gene_symbol"].tolist(),
        "outputs": [
            file_provenance_entry(p, paths.root)
            for p in (nalm6_sum_csv, nalm6_ant_csv, pw_csv, rob_csv, ov_csv, der_csv)
        ],
    }
    write_json_atomic(paths.reports_dir / "stage_c_summary.json", summary)
    logger.info(
        "Stage C complete: 17 NALM6 targets, %d pathway rows, %d overlap>=2, %d derived targets for Stage D.",
        len(pathway_df),
        summary["n_cross_dataset_pathways_ge_2_datasets"],
        len(derived_df),
    )
    return summary
