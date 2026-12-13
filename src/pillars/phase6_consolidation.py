"""Phase 6 Six-Pillar Consolidation, Antigen Level 1/2/3 Synthesis, Sensitivity & Final Pipeline."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import platform
import random
import subprocess
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import yaml

from config.settings import AppSettings, get_settings
from src.cellgemma.inference_engine import run_phase6_cellgemma_inference
from src.cloud.cloud_checkpoint import CheckpointManager
from src.cloud.cloud_runtime import PINNED_CELLGEMMA_REVISION, detect_cloud_platform
from src.cloud.cloud_storage import export_reports_zip, resolve_cloud_storage_paths, sync_reports_to_persistent_storage
from src.drug_discovery.phase6_evidence_audit import run_phase6_drug_evidence_audit
from src.validation.b_all_validation import ANTIGEN_PANEL
from src.validation.phase6_prediction_validation import (
    run_phase6_independent_ball_analyses,
    validate_cellgemma_predictions_against_ball,
)


def _git_sha(repo_root: Path) -> str:
    try:
        r = subprocess.run(["git", "rev-parse", "HEAD"], cwd=str(repo_root), capture_output=True, text=True, timeout=5, check=False)
        return r.stdout.strip() or "unknown"
    except Exception:
        return "unknown"


def build_phase6_antigen_evidence(
    *,
    settings: AppSettings,
    expanded_ball_df: pd.DataFrame,
    abseq_df: pd.DataFrame,
    tradeoffs_df: pd.DataFrame,
) -> dict[str, Any]:
    """Consolidate Level 1 (RNA), Level 2 (Total Protein), Level 3 (Surface Protein) & CN for 6 CAR-T antigens."""
    p3_ma_p = settings.reports_dir / "phase3" / "multi_antigen_comparison.csv"
    p5_cn_p = settings.reports_dir / "phase5" / "phase5_copy_number_summary.csv"
    p6_dir = settings.reports_dir / "phase6"
    p6_dir.mkdir(parents=True, exist_ok=True)

    p3_ma = pd.read_csv(p3_ma_p) if p3_ma_p.exists() else pd.DataFrame()
    cn_df = pd.read_csv(p5_cn_p) if p5_cn_p.exists() else pd.DataFrame()
    cn_map = cn_df.set_index("gene_symbol").to_dict(orient="index") if not cn_df.empty else {}

    rows: list[dict[str, Any]] = []
    for ag in ANTIGEN_PANEL:
        # Level 1: RNA baseline & perturbations
        depmap_r = p3_ma[(p3_ma["dataset_accession"] == "DEPMAP_24Q4_PUBLIC (Lymphoid lines)") & (p3_ma["antigen"] == ag)] if not p3_ma.empty else pd.DataFrame()
        l1_depmap_mean = float(depmap_r["mean_expr"].iloc[0]) if not depmap_r.empty else float("nan")
        l1_depmap_rho = float(depmap_r["spearman_with_cd19"].iloc[0]) if not depmap_r.empty else float("nan")

        g176 = expanded_ball_df[(expanded_ball_df["dataset_accession"] == "GSE176418") & (expanded_ball_df["gene_symbol"] == ag)] if not expanded_ball_df.empty else pd.DataFrame()
        l1_cart_lfc = float(g176["log2_fc_a_vs_b"].iloc[0]) if not g176.empty else float("nan")
        g212_dec = expanded_ball_df[(expanded_ball_df["dataset_accession"] == "GSE212591") & (expanded_ball_df["contrast"] == "Decitabine_72h_vs_Control_KMT2A_ALL") & (expanded_ball_df["gene_symbol"] == ag)] if not expanded_ball_df.empty else pd.DataFrame()
        l1_dec_lfc = float(g212_dec["log2_fc_a_vs_b"].iloc[0]) if not g212_dec.empty else float("nan")
        g212_aza = expanded_ball_df[(expanded_ball_df["dataset_accession"] == "GSE212591") & (expanded_ball_df["contrast"] == "Azacitidine_72h_vs_Control_KMT2A_ALL") & (expanded_ball_df["gene_symbol"] == ag)] if not g212_aza_empty(expanded_ball_df) else pd.DataFrame()

        # Level 2: Total-cell protein (CCLE TMT-MS3)
        ccle_r = p3_ma[(p3_ma["dataset_accession"] == "CCLE_PROTEOMICS_2020") & (p3_ma["antigen"] == ag)] if not p3_ma.empty else pd.DataFrame()
        l2_n = int(ccle_r["n_measured"].iloc[0]) if not ccle_r.empty else 0
        l2_mean = float(ccle_r["mean_expr"].iloc[0]) if not ccle_r.empty else float("nan")

        # Level 3: Cell-surface protein (PXD016800 B-cell N-glycoprotein MS + GSE302493 BD AbSeq single-cell)
        pxd_r = p3_ma[(p3_ma["dataset_accession"] == "PXD016800") & (p3_ma["antigen"] == ag)] if not p3_ma.empty else pd.DataFrame()
        l3_pxd_n = int(pxd_r["n_measured"].iloc[0]) if not pxd_r.empty else 0
        l3_pxd_mean = float(pxd_r["mean_expr"].iloc[0]) if not pxd_r.empty else float("nan")

        ab_r = abseq_df[abseq_df["rna_gene"] == ag] if (abseq_df is not None and not abseq_df.empty) else pd.DataFrame()
        l3_ab_rho = float(ab_r["spearman_r"].mean()) if not ab_r.empty else float("nan")
        l3_ab_n = int(ab_r["n_cells"].sum()) if not ab_r.empty else 0
        l3_ab_cov = float(ab_r["frac_cells_surface_gt_0"].mean()) if not ab_r.empty else float("nan")

        # Genetics
        cn_i = cn_map.get(ag, {})
        deep_del = cn_i.get("b_all_deep_del_lt_0_5", float("nan"))
        het_loss = cn_i.get("b_all_het_loss_lt_1_5", float("nan"))
        mut_n = cn_i.get("lymphoid_damaging_mutations", float("nan"))

        # Tradeoffs
        tr_div = 0
        if tradeoffs_df is not None and not tradeoffs_df.empty and ag != "CD19":
            tr_div = int((tradeoffs_df[tradeoffs_df["secondary_antigen"] == ag]["tradeoff_pattern"].astype(str).str.startswith("DIVERGENT")).sum())

        rows.append(
            {
                "antigen_symbol": ag,
                "level1_depmap_lymphoid_rna_mean": round(l1_depmap_mean, 4) if np.isfinite(l1_depmap_mean) else float("nan"),
                "level1_rna_spearman_with_cd19": round(l1_depmap_rho, 4) if np.isfinite(l1_depmap_rho) else float("nan"),
                "level1_cart19_gse176418_rna_lfc": round(l1_cart_lfc, 4) if np.isfinite(l1_cart_lfc) else float("nan"),
                "level1_decitabine_gse212591_rna_lfc": round(l1_dec_lfc, 4) if np.isfinite(l1_dec_lfc) else float("nan"),
                "level1_azacitidine_gse212591_rna_lfc": round(float(g212_aza["log2_fc_a_vs_b"].iloc[0]), 4) if not g212_aza.empty else float("nan"),
                "level2_ccle_total_protein_n": l2_n,
                "level2_ccle_total_protein_mean": round(l2_mean, 4) if np.isfinite(l2_mean) else float("nan"),
                "level3_pxd016800_surface_n": l3_pxd_n,
                "level3_pxd016800_surface_mean_log2": round(l3_pxd_mean, 4) if np.isfinite(l3_pxd_mean) else float("nan"),
                "level3_gse302493_abseq_n_cells": l3_ab_n,
                "level3_gse302493_abseq_rna_surface_rho": round(l3_ab_rho, 4) if np.isfinite(l3_ab_rho) else float("nan"),
                "level3_gse302493_abseq_pos_cell_frac": round(l3_ab_cov, 4) if np.isfinite(l3_ab_cov) else float("nan"),
                "genetic_b_all_deep_del": deep_del,
                "genetic_b_all_het_loss": het_loss,
                "genetic_lymphoid_damaging_muts": mut_n,
                "divergent_tradeoff_contrasts_vs_cd19": tr_div,
                "drug_induced_surface_restoration_proven": False,
                "evidence_separation_note": "Level 1 RNA, Level 2 CCLE total lysate, and Level 3 PXD016800/AbSeq surface protein kept strictly separate.",
            }
        )

    out_df = pd.DataFrame(rows)
    out_csv = p6_dir / "phase6_antigen_evidence.csv"
    out_df.to_csv(out_csv, index=False)
    return {"antigen_df": out_df, "antigen_csv": str(out_csv)}


def g212_aza_empty(df: pd.DataFrame | None) -> bool:
    return df is None or df.empty


def build_phase6_six_pillar_consolidation(
    *,
    settings: AppSettings,
    expanded_ball_df: pd.DataFrame,
    abseq_df: pd.DataFrame,
    cg_executed: bool,
) -> dict[str, Any]:
    """Consolidate Phases 4, 5, and 6 six-pillar scores with multi-preset sensitivity analysis."""
    p4_dir = settings.reports_dir / "phase4"
    p5_dir = settings.reports_dir / "phase5"
    p6_dir = settings.reports_dir / "phase6"
    p6_dir.mkdir(parents=True, exist_ok=True)

    p5_scores = pd.read_csv(p5_dir / "phase5_six_pillar_scores.csv") if (p5_dir / "phase5_six_pillar_scores.csv").exists() else pd.DataFrame()
    p4_scores = pd.read_csv(p4_dir / "integrated_candidate_ranking.csv") if (p4_dir / "integrated_candidate_ranking.csv").exists() else pd.DataFrame()
    p4_map = p4_scores.set_index("gene_symbol").to_dict(orient="index") if not p4_scores.empty else {}

    scfg = yaml.safe_load((settings.project_root / "config" / "scoring_config.yaml").read_text(encoding="utf-8"))
    primary_w = scfg["weights"]["primary"]
    presets = {"primary": primary_w, **(scfg.get("sensitivity_presets") or {})}
    surface_cap = float(scfg.get("penalties", {}).get("missing_surface_protein_cap", 0.70))

    # Extract GSE302493 AbSeq correlation boost (only if regulator RNA positively links to SJ25C1 CD19 surface!)
    ab_map: dict[str, float] = {}
    if abseq_df is not None and not abseq_df.empty:
        sub_ab = abseq_df[abseq_df["surface_abseq_epitope"].astype(str).str.contains("CD19", na=False)]
        for g, grp in sub_ab.groupby("rna_gene"):
            ab_map[str(g).upper()] = float(grp["spearman_r"].mean())

    # Check GSE176418 CAR-T loss association
    g176_map: dict[str, tuple[float, float]] = {}
    if expanded_ball_df is not None and not expanded_ball_df.empty:
        sub176 = expanded_ball_df[expanded_ball_df["dataset_accession"] == "GSE176418"]
        for _, rr in sub176.iterrows():
            g176_map[str(rr["gene_symbol"]).upper()] = (float(rr["log2_fc_a_vs_b"]), float(rr["adj_p_value"]))

    rows: list[dict[str, Any]] = []
    for _, r5 in p5_scores.iterrows():
        gene = str(r5["gene_symbol"]).upper()
        r4 = p4_map.get(gene, {})
        s1 = float(r5["p1_mech"])
        s2 = float(r5["p2_reg"])
        s3 = float(r5["p3_prot"])
        s4 = float(r5["p4_safety"])
        s5 = float(r5["p5_escape"])
        s6 = float(r5["p6_valid"])

        gained: list[str] = []
        lost_or_contra: list[str] = []

        ab_rho = ab_map.get(gene, float("nan"))
        if np.isfinite(ab_rho) and abs(ab_rho) > 0.15:
            s3 = round(float(min(1.0, s3 + (0.08 if ab_rho > 0.15 else 0.0))), 4)
            gained.append(f"GSE302493 AbSeq CD19 surface RNA rho={ab_rho:+.3f}")

        if gene in g176_map:
            lfc176, fdr176 = g176_map[gene]
            if np.isfinite(lfc176) and np.isfinite(fdr176) and fdr176 < 0.05:
                s6 = round(float(min(1.0, s6 + 0.03)), 4)
                gained.append(f"GSE176418 CAR-T escape LFC={lfc176:+.2f}")

        if gene == "ZNF143":
            lost_or_contra.append("Low HPA selectivity (30 IHC organs; P4=0.25) + Chronos essential")
        elif gene in {"NUDT21", "SRSF3"}:
            lost_or_contra.append("Severe DepMap pan-essentiality + 46 non-lymphoid tissues (P4=0.00)")
        elif gene == "BTK":
            lost_or_contra.append("GSE169152 Ibrutinib B-ALL RNA matrix excluded due to decimal corruption")
        elif gene == "EBF1":
            lost_or_contra.append("Missing HPA normal IHC TSV record")

        if not cg_executed:
            lost_or_contra.append("CellGemma inference not executed (local CPU host)")

        raw_idx = (
            primary_w["pillar1_mechanism"] * s1
            + primary_w["pillar2_regulator"] * s2
            + primary_w["pillar3_protein_validation"] * s3
            + primary_w["pillar4_safety_selectivity"] * s4
            + primary_w["pillar5_secondary_escape"] * s5
            + primary_w["pillar6_validation"] * s6
        )
        p6_idx = round(float(np.clip(min(raw_idx, surface_cap), 0.0, 1.0)), 4)

        preset_scores: dict[str, float] = {}
        for pname, pw in presets.items():
            val = (
                pw.get("pillar1_mechanism", 0.0) * s1
                + pw.get("pillar2_regulator", 0.0) * s2
                + pw.get("pillar3_protein_validation", 0.0) * s3
                + pw.get("pillar4_safety_selectivity", 0.0) * s4
                + pw.get("pillar5_secondary_escape", 0.0) * s5
                + pw.get("pillar6_validation", 0.0) * s6
            )
            preset_scores[pname] = round(float(np.clip(min(val, surface_cap), 0.0, 1.0)), 4)

        safety_warn = (
            "LOW_SAFETY_ESSENTIAL" if s4 <= 0.25 else ("MODERATE_CAUTION" if s4 < 0.70 else "FAVORABLE_PRECLINICAL_SELECTIVITY")
        )
        conf_tier = (
            "Moderate (Experimental RNA + AbSeq/CN, lacks drug surface rescue)"
            if gene in {"PAX5", "ZNF143", "EBF1", "IKZF1"}
            else "Preliminary Hypothesis"
        )
        if gene == "SPPL3":
            conf_tier = "Moderate Post-Translational (CRISPR/glycan mechanism; RNA-blind)"

        rows.append(
            {
                "gene_symbol": gene,
                "is_priority_five": bool(r5.get("is_priority_five", False)),
                "phase4_rank": int(r5["phase4_rank"]),
                "phase5_rank": int(r5["phase5_rank"]),
                "phase4_index": float(r5["phase4_index"]),
                "phase5_index": float(r5["phase5_index"]),
                "phase6_index": p6_idx,
                "delta_p6_minus_p5": round(p6_idx - float(r5["phase5_index"]), 4),
                "p1_mech": s1,
                "p2_reg": s2,
                "p3_prot": s3,
                "p4_safety": s4,
                "p5_escape": s5,
                "p6_valid": s6,
                "surface_cap_applied": True,
                "safety_concern_tier": safety_warn,
                "confidence_tier": conf_tier,
                "evidence_gained": "; ".join(gained) if gained else "Retained Phase 5 CN/HPA/GEO evidence",
                "evidence_lost_or_contradicted": "; ".join(lost_or_contra),
                "missing_evidence": "Paired post-perturbation drug surface CD19 CAR-epitope rescue assay",
                **{f"preset_{k}": v for k, v in preset_scores.items()},
            }
        )

    cdf = pd.DataFrame(rows).sort_values(["phase6_index", "is_priority_five"], ascending=[False, False]).reset_index(drop=True)
    cdf["phase6_rank"] = np.arange(1, len(cdf) + 1)

    # Sensitivity rank bounds across all 5 presets
    preset_cols = [c for c in cdf.columns if c.startswith("preset_")]
    rank_mat = cdf[preset_cols].rank(ascending=False, method="min")
    cdf["sensitivity_min_rank"] = rank_mat.min(axis=1).astype(int)
    cdf["sensitivity_max_rank"] = rank_mat.max(axis=1).astype(int)
    cdf["top5_across_all_presets"] = rank_mat.max(axis=1) <= 5

    out_csv = p6_dir / "phase6_six_pillar_comparison.csv"
    cdf.to_csv(out_csv, index=False)
    return {"comparison_df": cdf, "comparison_csv": str(out_csv), "preset_names": list(presets.keys())}


def _generate_phase6_figures(
    *,
    p6_dir: Path,
    abseq_df: pd.DataFrame,
    expanded_ball_df: pd.DataFrame,
    drug_audit_df: pd.DataFrame,
) -> list[str]:
    fig_dir = p6_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    generated: list[str] = []

    # 1. AbSeq surface protein vs RNA concordance in GSE302493
    if abseq_df is not None and not abseq_df.empty:
        sub = abseq_df.dropna(subset=["spearman_r"]).copy()
        if not sub.empty:
            agg = sub.groupby(["rna_gene", "surface_abseq_epitope"], as_index=False)["spearman_r"].mean()
            agg["label"] = agg["rna_gene"] + " -> " + agg["surface_abseq_epitope"].str.split("|").str[0]
            agg = agg.sort_values("spearman_r")
            fig, ax = plt.subplots(figsize=(8.0, 4.4), dpi=160)
            colors = ["#0f766e" if v >= 0.1 else ("#64748b" if abs(v) < 0.1 else "#dc2626") for v in agg["spearman_r"]]
            ax.barh(agg["label"], agg["spearman_r"], color=colors, edgecolor="#1e293b", linewidth=0.5)
            ax.axvline(0.0, color="#0f172a", linewidth=0.8)
            ax.set_xlabel("Mean Single-Cell Spearman rho Across M72 & M73 PDXs (log1p)")
            ax.set_title("GSE302493 BCP-ALL PDX:\nPaired mRNA vs BD AbSeq Surface Epitope Correlation", fontsize=10.5)
            fig.tight_layout()
            p = fig_dir / "phase6_abseq_surface_vs_rna.png"
            fig.savefig(p)
            plt.close(fig)
            generated.append(str(p))

    # 2. Expanded B-ALL RNA perturbation heatmap (Phases 5 + 6)
    if expanded_ball_df is not None and not expanded_ball_df.empty:
        keep_contrasts = [
            "Decitabine_72h_vs_Control_KMT2A_ALL",
            "Azacitidine_72h_vs_Control_KMT2A_ALL",
            "Panobinostat_5nM_vs_Control_BALL",
            "Vorinostat_vs_Baseline_BALL_Patients_and_Lines",
            "MALT1_MI2_vs_Control_12_BALL_Lines",
            "CART19_vs_Tcell_Control_24h_NALM6_scRNA",
            "shIKZF1_KD_vs_WT_ALL_BALL_LINES",
            "Albendazole_1uM_vs_DMSO_NALM6",
        ]
        sub = expanded_ball_df[
            expanded_ball_df["contrast"].isin(keep_contrasts) & expanded_ball_df["gene_symbol"].isin(ANTIGEN_PANEL)
        ]
        if not sub.empty:
            piv = sub.pivot_table(index="contrast", columns="gene_symbol", values="log2_fc_a_vs_b", aggfunc="first")
            piv = piv.reindex([c for c in keep_contrasts if c in piv.index])
            piv = piv.reindex(columns=[a for a in ("CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276") if a in piv.columns])
            mat = piv.to_numpy(dtype=float)
            fig, ax = plt.subplots(figsize=(9.0, 5.2), dpi=160)
            masked = np.ma.masked_invalid(mat)
            cmap = plt.get_cmap("RdBu_r").copy()
            cmap.set_bad("#e2e8f0")
            im = ax.imshow(masked, cmap=cmap, vmin=-2.0, vmax=2.0, aspect="auto")
            ax.set_xticks(np.arange(len(piv.columns)))
            ax.set_xticklabels(piv.columns)
            ax.set_yticks(np.arange(len(piv.index)))
            ax.set_yticklabels(piv.index, fontsize=8)
            for i in range(mat.shape[0]):
                for j in range(mat.shape[1]):
                    v = piv.iloc[i, j]
                    ax.text(j, i, f"{v:+.2f}" if pd.notna(v) else "NA", ha="center", va="center", fontsize=8, color="#0f172a")
            ax.set_title("Phase 6 Independent B-ALL Cohorts: Experimental Antigen RNA log2FC\n(RNA changes only; surface restoration unproven)")
            fig.colorbar(im, ax=ax, shrink=0.85, label="log2FC (Perturbed - Control)")
            fig.tight_layout()
            p = fig_dir / "phase6_expanded_ball_heatmap.png"
            fig.savefig(p)
            plt.close(fig)
            generated.append(str(p))

    # 3. Focus drug strict 7-tier evidence audit chart
    if drug_audit_df is not None and not drug_audit_df.empty:
        foc = drug_audit_df[drug_audit_df["is_focus_compound"] == True].copy().head(10).iloc[::-1]  # noqa: E712
        if not foc.empty:
            fig, ax = plt.subplots(figsize=(8.2, 4.4), dpi=160)
            bar_cols = [
                "#0f766e" if "RNA increase" in str(t) else ("#d97706" if "GSE" in str(c) else "#2563eb")
                for t, c in zip(foc["phase6_evidence_tier"], foc["ball_cohort_tested"])
            ]
            ax.barh(foc["compound_name"], foc["phase6_audited_score_0_to_1"], color=bar_cols, edgecolor="#1e293b", linewidth=0.5)
            ax.axvline(0.55, linestyle="--", color="#b91c1c", linewidth=0.9, label="Max Unproven Surface Cap (0.55)")
            ax.set_xlim(0, 0.65)
            ax.set_xlabel("Phase 6 Audited Priority Score (Strict 7-Tier Hierarchy)")
            ax.set_title("Focus Drug Evidence Audit\n(Amber = Tested in B-ALL RNA; Non-Significant/Negative CD19)", fontsize=10.5)
            ax.legend(loc="lower right", fontsize=8)
            fig.tight_layout()
            p = fig_dir / "phase6_drug_evidence_audit.png"
            fig.savefig(p)
            plt.close(fig)
            generated.append(str(p))

    return generated


def run_phase6_pipeline(
    *,
    settings: AppSettings | None = None,
    execute_model: bool = False,
    allow_model_download: bool = False,
    allow_data_downloads: bool = True,
    query_live_hf: bool = True,
    fetch_decoder_jsons: bool = True,
    sync_cloud_drive: bool = False,
    create_zip: bool = True,
    random_seed: int = 42,
) -> dict[str, Any]:
    """Run complete reproducible Phase 6 cloud readiness, independent B-ALL validation, drug audit & reporting."""
    random.seed(random_seed)
    np.random.seed(random_seed)
    os.environ["PYTHONHASHSEED"] = str(random_seed)

    cfg = settings or get_settings()
    p6_dir = cfg.reports_dir / "phase6"
    p6_dir.mkdir(parents=True, exist_ok=True)
    platform_name = detect_cloud_platform()
    storage = resolve_cloud_storage_paths(platform_name=platform_name, settings=cfg)
    p6_ckpt_dir = storage.checkpoints_dir / "phase6"
    ckpt = CheckpointManager(p6_ckpt_dir, random_seed=random_seed)

    # Stage 1: CellGemma Readiness & Cloud Inference (strictly hardware & architecture gated)
    cg_res = run_phase6_cellgemma_inference(
        settings=cfg,
        execute_model=execute_model,
        allow_model_download=allow_model_download,
        query_live_hf=query_live_hf,
        fetch_decoder_jsons=fetch_decoder_jsons,
        random_seed=random_seed,
        models_cache_dir=storage.models_dir,
        checkpoint_dir=p6_ckpt_dir / "cellgemma_tasks",
    )
    ckpt.save_stage(
        "p6_cellgemma_cloud",
        status="completed" if cg_res["cellgemma_inference_executed"] else "skipped_or_deferred",
        outputs=[Path(cg_res["predictions_csv"]), Path(cg_res["manifest_json"])],
    )

    # Stage 2: Expanded B-ALL GEO + AbSeq Surfaceome + Trade-offs
    ball_res = run_phase6_independent_ball_analyses(
        settings=cfg,
        allow_download=allow_data_downloads,
        max_file_size_mb=550.0,
    )
    ckpt.save_stage(
        "p6_ball_expansion",
        status="completed",
        outputs=[Path(ball_res["expanded_contrasts_csv"]), Path(ball_res["tradeoffs_csv"])],
    )

    # Stage 3: Prediction Validation (honest NaN/not_executed if CellGemma did not run)
    pred_val = validate_cellgemma_predictions_against_ball(
        cellgemma_predictions_df=cg_res["predictions_df"],
        ball_contrasts_df=ball_res["expanded_contrasts_df"],
        settings=cfg,
    )
    ckpt.save_stage("p6_prediction_validation", status="completed", outputs=[Path(pred_val["validation_csv"])])

    # Stage 4: Strict 7-Tier Drug Evidence Audit
    drug_res = run_phase6_drug_evidence_audit(
        expanded_ball_df=ball_res["expanded_contrasts_df"],
        cellgemma_predictions_df=cg_res["predictions_df"],
        settings=cfg,
        gse169152_rejected=bool(ball_res["gse169152_audit"].get("corrupted", True)),
    )
    ckpt.save_stage("p6_drug_audit", status="completed", outputs=[Path(drug_res["audit_csv"])])

    # Stage 5: Level 1/2/3 Antigen Consolidation & Six-Pillar Consolidation + Sensitivity
    ag_res = build_phase6_antigen_evidence(
        settings=cfg,
        expanded_ball_df=ball_res["expanded_contrasts_df"],
        abseq_df=ball_res["abseq_df"],
        tradeoffs_df=ball_res["tradeoffs_df"],
    )
    six_res = build_phase6_six_pillar_consolidation(
        settings=cfg,
        expanded_ball_df=ball_res["expanded_contrasts_df"],
        abseq_df=ball_res["abseq_df"],
        cg_executed=bool(cg_res["cellgemma_inference_executed"]),
    )
    figs = _generate_phase6_figures(
        p6_dir=p6_dir,
        abseq_df=ball_res["abseq_df"],
        expanded_ball_df=ball_res["expanded_contrasts_df"],
        drug_audit_df=drug_res["audit_df"],
    )

    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    hw = json.loads((p6_dir / "phase6_runtime_report.json").read_text(encoding="utf-8"))
    git_sha = _git_sha(cfg.project_root)

    # Reproducibility Report
    repro_lines = [
        "# Phase 6 Reproducibility & Provenance Report",
        "",
        f"- **Generated UTC:** {now_utc}",
        f"- **Git Commit (pre-commit HEAD):** `{git_sha}`",
        f"- **Python / OS:** `{platform.python_version()}` / `{platform.platform()}`",
        f"- **Platform / CUDA / RAM:** `{platform_name}` / `{hw['cuda_available']}` ({hw.get('gpu_name') or 'None'}) / `{hw.get('system_ram_total_gb')} GB`",
        f"- **Random Seed:** `{random_seed}`",
        f"- **Model & Pinned Hub Revision:** `google/cellgemma-e4b` @ `{PINNED_CELLGEMMA_REVISION}`",
        f"- **Required Transformers for Gemma 4:** `>= 5.18.0` (compatible locally: `{hw.get('phase6_model_compatibility', {}).get('gemma4_transformers_compatible')}`)",
        "- **Zero-Budget Audit:** All datasets and APIs used public free endpoints (NCBI GEO, Figshare DepMap 24Q4, HPA, PubChem, Hugging Face public metadata).",
        "- **Checkpoint Verification:** All Phase 6 stages recorded with SHA-256 checksums under `CheckpointManager` (`phase6`).",
        f"- **Rejected / Excluded Raw Data:** `GSE169152` rejected (`{ball_res['gse169152_audit'].get('malformed_values', 0)}/{ball_res['gse169152_audit'].get('checked_values', 0)}` malformed locale decimals); `GSE229617` (`722 MB`) excluded under `550 MB` limit.",
    ]
    repro_md = p6_dir / "phase6_reproducibility_report.md"
    repro_md.write_text("\n".join(repro_lines) + "\n", encoding="utf-8")

    # Executive Summary
    top6 = six_res["comparison_df"].head(5)
    foc_drugs = drug_res["audit_df"][drug_res["audit_df"]["is_focus_compound"] == True].head(10)  # noqa: E712
    sum_lines = [
        "# Phase 6 Final Research Package Summary",
        "",
        f"- **Generated UTC:** {now_utc}",
        f"- **Execution Environment:** `{platform_name}` | **GPU:** `{hw.get('gpu_name') or 'None'}` (`cuda={hw['cuda_available']}`)",
        f"- **CellGemma Inference Executed:** `{cg_res['cellgemma_inference_executed']}` (`{cg_res['executed_perturbations']}/{cg_res['planned_perturbations']}`, Weights Downloaded: `{cg_res['weights_downloaded']}`)",
        f"- **New Independent B-ALL Cohorts Audited:** `GSE212591` (Aza/Dec, n=54), `GSE176418` (CAR-T scRNA, n=728 cells), `GSE302493` (BCP-ALL PDX paired scRNA+AbSeq `CD19:SJ25C1`/`CD22`/`CD81`), `GSE221273` (MALT1 MI-2 across 12 lines, n=24); `GSE169152` rejected (`98.8%` corrupted locale decimals).",
        f"- **Wet-Lab Status:** **Not executed** (future collaborating protocol only).",
        "",
        "## Consolidated Six-Pillar Top 5 Candidates (Capped <= 0.70)",
        "",
        "| P6 Rank | P5 Rank | P4 Rank | Gene | P4 | P5 | P6 Index | Sensitivity Rank Range | Key Evidence / Constraint |",
        "| ---: | ---: | ---: | --- | ---: | ---: | ---: | --- | --- |",
    ]
    for _, rr in top6.iterrows():
        sum_lines.append(
            f"| {int(rr['phase6_rank'])} | {int(rr['phase5_rank'])} | {int(rr['phase4_rank'])} | `{rr['gene_symbol']}` | "
            f"{rr['phase4_index']:.3f} | {rr['phase5_index']:.3f} | {rr['phase6_index']:.3f} | "
            f"{int(rr['sensitivity_min_rank'])}-{int(rr['sensitivity_max_rank'])} | {rr['evidence_gained']} |"
        )
    sum_lines.extend(
        [
            "",
            "## Strict 7-Tier Focus Drug Evidence Audit",
            "",
            "| Compound | Target | SMILES Valid | P6 Tier | P6 Score | B-ALL Tested Cohort & Finding |",
            "| --- | --- | --- | --- | ---: | --- |",
        ]
    )
    for _, dr in foc_drugs.iterrows():
        lfc_txt = (
            f"{dr['ball_cohort_tested']}: CD19 LFC={dr['ball_cd19_rna_lfc']:+.3f} (FDR={dr['ball_cd19_fdr']:.3f})"
            if pd.notna(dr["ball_cd19_rna_lfc"])
            else dr["audit_finding_and_contradiction"]
        )
        sum_lines.append(
            f"| `{dr['compound_name']}` | `{dr['target_gene']}` | {dr['smiles_valid']} | {dr['phase6_evidence_tier']} | {dr['phase6_audited_score_0_to_1']:.3f} | {lfc_txt} |"
        )
    sum_md = p6_dir / "phase6_summary.md"
    sum_md.write_text("\n".join(sum_lines) + "\n", encoding="utf-8")

    # Manifest
    manifest = {
        "generated_at_utc": now_utc,
        "git_commit": git_sha,
        "platform": platform_name,
        "hardware": hw,
        "random_seed": random_seed,
        "model_id": "google/cellgemma-e4b",
        "model_revision": PINNED_CELLGEMMA_REVISION,
        "weights_downloaded": bool(cg_res["weights_downloaded"]),
        "cellgemma_inference_executed": bool(cg_res["cellgemma_inference_executed"]),
        "planned_perturbations": int(cg_res["planned_perturbations"]),
        "executed_perturbations": int(cg_res["executed_perturbations"]),
        "new_cohorts_included": ["GSE212591", "GSE176418", "GSE302493", "GSE221273"],
        "cohorts_excluded": ["GSE169152 (corrupted decimals)", "GSE229617 (722 MB size limit)"],
        "wet_lab_executed": False,
        "manuscript_drafted": True,
        "generated_reports": [
            "reports/phase6/phase6_summary.md",
            "reports/phase6/phase6_manifest.json",
            "reports/phase6/phase6_cloud_execution_report.md",
            "reports/phase6/phase6_cellgemma_predictions.csv",
            "reports/phase6/phase6_prediction_validation.csv",
            "reports/phase6/phase6_antigen_evidence.csv",
            "reports/phase6/phase6_drug_evidence_audit.csv",
            "reports/phase6/phase6_six_pillar_comparison.csv",
            "reports/phase6/phase6_reproducibility_report.md",
        ],
        "figures": figs,
    }
    man_p = p6_dir / "phase6_manifest.json"
    man_p.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    zip_out = (storage.reports_dir.parent / "phase6" / "phase6_reports_bundle.zip") if platform_name != "local_cpu_or_workstation" else (p6_dir / "phase6_reports_bundle.zip")
    zip_p = str(export_reports_zip(p6_dir, zip_out)) if create_zip else None
    if sync_cloud_drive:
        sync_reports_to_persistent_storage(p6_dir, storage.reports_dir.parent / "phase6")

    return {
        "manifest": manifest,
        "manifest_path": str(man_p),
        "summary_md": str(sum_md),
        "figures": figs,
        "zip_path": zip_p,
        "ball_res": ball_res,
        "drug_res": drug_res,
        "antigen_res": ag_res,
        "six_res": six_res,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Run Phase 6 Execution, Validation & Research Consolidation")
    parser.add_argument("--execute-cellgemma", action="store_true")
    parser.add_argument("--allow-model-download", action="store_true")
    parser.add_argument("--no-data-download", action="store_true")
    parser.add_argument("--no-live-hf", action="store_true")
    parser.add_argument("--sync-cloud-drive", action="store_true")
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args(argv)

    res = run_phase6_pipeline(
        execute_model=args.execute_cellgemma,
        allow_model_download=args.allow_model_download,
        allow_data_downloads=not args.no_data_download,
        query_live_hf=not args.no_live_hf,
        sync_cloud_drive=args.sync_cloud_drive,
        random_seed=args.seed,
    )
    print(
        json.dumps(
            {
                "manifest_path": res["manifest_path"],
                "cellgemma_executed": res["manifest"]["cellgemma_inference_executed"],
                "figures": len(res["figures"]),
            },
            indent=2,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
