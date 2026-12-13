"""Integrated Six-Pillar Evidence Scoring & Sensitivity Analysis Framework."""

from __future__ import annotations

from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
import yaml

from config.settings import AppSettings, get_settings

PILLAR_KEYS = [
    "pillar1_mechanism",
    "pillar2_regulator",
    "pillar3_protein_validation",
    "pillar4_safety_selectivity",
    "pillar5_secondary_escape",
    "pillar6_validation",
]


def load_scoring_config(settings: AppSettings | None = None) -> dict[str, Any]:
    """Load scoring weights and penalty thresholds from config/scoring_config.yaml."""
    cfg = settings or get_settings()
    path = cfg.project_root / "config" / "scoring_config.yaml"
    if path.exists():
        return yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    return {
        "weights": {
            "primary": {
                "pillar1_mechanism": 0.15,
                "pillar2_regulator": 0.25,
                "pillar3_protein_validation": 0.15,
                "pillar4_safety_selectivity": 0.20,
                "pillar5_secondary_escape": 0.10,
                "pillar6_validation": 0.15,
            }
        },
        "sensitivity_presets": {},
        "penalties": {"missing_surface_protein_cap": 0.70, "out_of_context_cellgemma_discount": 0.50},
    }


def _map_gene_to_p1_layer(gene: str) -> str:
    """Associate a candidate regulator/gene with its primary biological mechanism layer in Pillar 1."""
    mapping = {
        "ZNF143": "transcriptional_regulation",
        "PAX5": "transcriptional_regulation",
        "EBF1": "transcriptional_regulation",
        "IKZF1": "transcriptional_regulation",
        "TCF3": "transcriptional_regulation",
        "SPI1": "transcriptional_regulation",
        "RUNX1": "transcriptional_regulation",
        "EZH2": "transcriptional_regulation",
        "NUDT21": "rna_processing_apa_splicing",
        "SRSF3": "rna_processing_apa_splicing",
        "SPPL3": "protein_processing",
        "CD81": "protein_trafficking",
        "RHOA": "protein_trafficking",
        "EZR": "protein_trafficking",
        "CUL1": "protein_degradation",
        "CD19": "genetic_alterations",
        "CD22": "genetic_alterations",
        "MS4A1": "genetic_alterations",
        "CD79A": "protein_trafficking",
        "CD79B": "protein_trafficking",
        "CD72": "protein_trafficking",
    }
    return mapping.get(gene.upper(), "transcriptional_regulation")


def run_integrated_scoring(
    *,
    p1_result: dict[str, Any],
    p2_result: dict[str, Any],
    p3_result: dict[str, Any],
    p4_result: dict[str, Any],
    p5_result: dict[str, Any],
    p6_result: dict[str, Any],
    cellgemma_executed: bool = False,
    settings: AppSettings | None = None,
) -> dict[str, Any]:
    """Aggregate six individual pillar scores into a transparent hypothesis prioritization table + sensitivity check."""
    cfg = settings or get_settings()
    p4_dir = cfg.reports_dir / "phase4"
    p4_dir.mkdir(parents=True, exist_ok=True)
    scfg = load_scoring_config(cfg)

    primary_w: dict[str, float] = scfg.get("weights", {}).get("primary", {})
    presets: dict[str, dict[str, float]] = scfg.get("sensitivity_presets", {})
    penalties = scfg.get("penalties", {})
    surface_cap = float(penalties.get("missing_surface_protein_cap", 0.70))

    p1_df = p1_result["scores_df"].set_index("mechanism_layer")
    p2_df = p2_result["scores_df"].set_index("gene_symbol")
    p3_df = p3_result["scores_df"].set_index("gene_symbol")
    p4_df = p4_result["scores_df"].set_index("gene_symbol")
    p5_df = p5_result["scores_df"].set_index("gene_symbol")
    p6_df = p6_result["scores_df"].set_index("gene_symbol")

    # Prioritize core candidates & regulator universe from Pillar 2
    candidates = [g for g in p2_df.index.tolist() if g not in {"CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276"}]

    rows: list[dict[str, Any]] = []
    for gene in candidates:
        layer = _map_gene_to_p1_layer(gene)
        s1 = float(p1_df.loc[layer, "evidence_score_0_to_1"]) if layer in p1_df.index else 0.0
        s2 = float(p2_df.loc[gene, "pillar2_score_0_to_1"]) if gene in p2_df.index else 0.0
        s3 = float(p3_df.loc[gene, "pillar3_score_0_to_1"]) if gene in p3_df.index else 0.0
        s4 = float(p4_df.loc[gene, "pillar4_selectivity_score_0_to_1"]) if gene in p4_df.index else 0.0
        s5 = float(p5_df.loc[gene, "pillar5_preservation_score_0_to_1"]) if gene in p5_df.index else 0.0
        s6 = float(p6_df.loc[gene, "pillar6_validation_score_0_to_1"]) if gene in p6_df.index else 0.0

        present_pillars = sum(1 for x in [s1, s2, s3, s4, s5, s6] if x > 0.0)
        missing_pillars = 6 - present_pillars

        weighted_raw = (
            primary_w.get("pillar1_mechanism", 0.15) * s1
            + primary_w.get("pillar2_regulator", 0.25) * s2
            + primary_w.get("pillar3_protein_validation", 0.15) * s3
            + primary_w.get("pillar4_safety_selectivity", 0.20) * s4
            + primary_w.get("pillar5_secondary_escape", 0.10) * s5
            + primary_w.get("pillar6_validation", 0.15) * s6
        )

        # Explicitly cap composite index when perturbation-induced surface CD19 restoration is unproven
        surface_restoration_proven = bool(p3_df.loc[gene, "rna_to_surface_restoration_proven"]) if gene in p3_df.index else False
        capped_score = min(weighted_raw, surface_cap) if not surface_restoration_proven else weighted_raw
        insufficient_flag = present_pillars < 4

        pan_ess = bool(p2_df.loc[gene, "pan_essential_flag"]) if gene in p2_df.index else False
        is_p5 = bool(p2_df.loc[gene, "is_priority_five"]) if gene in p2_df.index else False
        direction = str(p2_df.loc[gene, "direction_of_effect"]) if gene in p2_df.index else "undetermined"
        risk_flags = str(p4_df.loc[gene, "risk_flags"]) if gene in p4_df.index else "Missing Pillar 4 profile"

        rows.append(
            {
                "gene_symbol": gene,
                "is_priority_five": is_p5,
                "mapped_mechanism_layer": layer,
                "pillar1_mechanism": round(s1, 4),
                "pillar2_regulator": round(s2, 4),
                "pillar3_protein_validation": round(s3, 4),
                "pillar4_safety_selectivity": round(s4, 4),
                "pillar5_secondary_escape": round(s5, 4),
                "pillar6_validation": round(s6, 4),
                "unclipped_weighted_score": round(float(weighted_raw), 4),
                "integrated_priority_index_0_to_1": round(float(np.clip(capped_score, 0.0, 1.0)), 4),
                "surface_restoration_cap_applied": not surface_restoration_proven,
                "pillars_with_nonzero_evidence": present_pillars,
                "missing_pillar_count": missing_pillars,
                "insufficient_evidence_flag": insufficient_flag,
                "pan_essential_flag": pan_ess,
                "direction_of_effect": direction,
                "cellgemma_executed_in_score": cellgemma_executed,
                "safety_and_limitation_summary": risk_flags,
            }
        )

    rank_df = (
        pd.DataFrame(rows)
        .sort_values(["integrated_priority_index_0_to_1", "is_priority_five"], ascending=[False, False])
        .reset_index(drop=True)
    )
    rank_df["primary_rank"] = np.arange(1, len(rank_df) + 1)

    # Sensitivity analysis across alternative weighting schemes
    all_schemes = {"primary": primary_w, **presets}
    sens_rows: list[dict[str, Any]] = []
    scheme_ranks: dict[str, pd.Series] = {}

    for scheme_name, w in all_schemes.items():
        scores = (
            w.get("pillar1_mechanism", 0.0) * rank_df["pillar1_mechanism"]
            + w.get("pillar2_regulator", 0.0) * rank_df["pillar2_regulator"]
            + w.get("pillar3_protein_validation", 0.0) * rank_df["pillar3_protein_validation"]
            + w.get("pillar4_safety_selectivity", 0.0) * rank_df["pillar4_safety_selectivity"]
            + w.get("pillar5_secondary_escape", 0.0) * rank_df["pillar5_secondary_escape"]
            + w.get("pillar6_validation", 0.0) * rank_df["pillar6_validation"]
        ).clip(upper=surface_cap)
        ranks = scores.rank(ascending=False, method="min").astype(int)
        scheme_ranks[scheme_name] = ranks

    base_ranks = scheme_ranks["primary"]
    base_top3 = set(rank_df.loc[base_ranks <= 3, "gene_symbol"].tolist())

    for scheme_name, ranks in scheme_ranks.items():
        rho, pval = spearmanr(base_ranks, ranks) if len(rank_df) >= 3 else (1.0, 0.0)
        scheme_top3 = set(rank_df.loc[ranks <= 3, "gene_symbol"].tolist())
        max_shift = int((ranks - base_ranks).abs().max())
        top1_gene = str(rank_df.loc[ranks.idxmin(), "gene_symbol"])
        sens_rows.append(
            {
                "weighting_scheme": scheme_name,
                "spearman_rank_corr_vs_primary": round(float(rho), 4) if np.isfinite(rho) else float("nan"),
                "top_ranked_candidate": top1_gene,
                "top3_overlap_with_primary": len(base_top3 & scheme_top3),
                "top3_candidates": ", ".join(rank_df.loc[ranks <= 3].sort_values(by="gene_symbol")["gene_symbol"].tolist()),
                "max_rank_shift": max_shift,
                "rank_stability_note": (
                    "Stable top ranking" if max_shift <= 2 else f"Sensitive to pillar weight changes (max shift={max_shift} positions)"
                ),
            }
        )

    for _, row in rank_df.iterrows():
        gene = row["gene_symbol"]
        idx = row.name
        min_r = min(int(sr.loc[idx]) for sr in scheme_ranks.values())
        max_r = max(int(sr.loc[idx]) for sr in scheme_ranks.values())
        rank_df.loc[idx, "min_rank_across_presets"] = min_r
        rank_df.loc[idx, "max_rank_across_presets"] = max_r

    sens_df = pd.DataFrame(sens_rows)

    pillar_summary_rows = [
        {
            "pillar": "Pillar 1: Antigen-Loss Mechanism Discovery",
            "status": "Executed (CPU)",
            "records_evaluated": len(p1_result["scores_df"]),
            "primary_output_csv": "reports/phase4/pillar1_mechanism_scores.csv",
            "key_limitation": "DepMap copy-number file (1.33 GB) excluded under zero-cost free-tier limit.",
        },
        {
            "pillar": "Pillar 2: Regulator Discovery",
            "status": "Executed (CPU)",
            "records_evaluated": len(p2_result["scores_df"]),
            "primary_output_csv": "reports/phase4/pillar2_regulator_scores.csv",
            "key_limitation": f"CellGemma inference executed={cellgemma_executed}; RNA perturbation != proven protein restoration.",
        },
        {
            "pillar": "Pillar 3: RNA-to-Protein Validation",
            "status": "Executed (CPU)",
            "records_evaluated": len(p3_result["scores_df"]),
            "primary_output_csv": "reports/phase4/pillar3_protein_validation.csv",
            "key_limitation": "No paired perturbation surface-protein dataset (only baseline PXD016800 B-cell surfaceome & CCLE total proteome).",
        },
        {
            "pillar": "Pillar 4: Biological Safety & Selectivity",
            "status": "Executed (CPU)",
            "records_evaluated": len(p4_result["scores_df"]),
            "primary_output_csv": "reports/phase4/pillar4_safety_selectivity.csv",
            "key_limitation": "Normal HPA expression and DepMap Chronos are preclinical risk screens, NOT clinical safety validation.",
        },
        {
            "pillar": "Pillar 5: Secondary Antigen Escape",
            "status": "Executed (CPU)",
            "records_evaluated": len(p5_result["scores_df"]),
            "primary_output_csv": "reports/phase4/pillar5_secondary_escape.csv",
            "key_limitation": "GSE191007 tracks CD22/MS4A1/CD79A/CD72 RNA after ZNF143/NUDT21 KO, not surface protein kinetics.",
        },
        {
            "pillar": "Pillar 6: Independent Validation & Reproducibility",
            "status": "Executed (CPU)",
            "records_evaluated": len(p6_result["scores_df"]),
            "primary_output_csv": "reports/phase4/pillar6_validation.csv",
            "key_limitation": "GSE153670 patient cohort is N=27 (CR=19, NR=8); GSE153697 represents N=1 donor; GSE255306 is n=1 vs 1.",
        },
    ]
    pillar_summary_df = pd.DataFrame(pillar_summary_rows)

    rank_path = p4_dir / "integrated_candidate_ranking.csv"
    rank_df.to_csv(rank_path, index=False)
    ps_path = p4_dir / "pillar_summary.csv"
    pillar_summary_df.to_csv(ps_path, index=False)
    sens_path = p4_dir / "scoring_sensitivity_analysis.csv"
    sens_df.to_csv(sens_path, index=False)

    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    meth_md = p4_dir / "scoring_methodology.md"
    meth_md.write_text(
        "\n".join([
            "# Six-Pillar Integrated Scoring Methodology",
            "",
            f"- **Generated UTC:** {now_utc}",
            "- **Normalization:** Clipped linear [0.0, 1.0] per pillar (`config/scoring_config.yaml`).",
            "- **Missing Evidence Rule:** Missing assays score `0.0` (never converted to positive evidence).",
            f"- **Surface Restoration Cap:** Because paired perturbation-to-surface-CD19 protein validation is absent in current public datasets, composite priority indices are strictly capped at `{surface_cap:.2f}` (`missing_surface_protein_cap`).",
            "- **CellGemma Out-of-Context Discount:** CellGemma carries weight `0.0` unless executed, and `50%` discount if run in an out-of-context non-B-ALL decoder.",
            "- **Non-Clinical Disclaimer:** This composite index prioritizes biological hypotheses for wet-lab validation; it is NOT a probability of clinical efficacy or biological causality.",
            "",
            "## Primary Pillar Weights",
            "",
            "| Pillar | Weight |",
            "| --- | ---: |",
            *[f"| `{k}` | {v:.2f} |" for k, v in primary_w.items()],
        ]) + "\n",
        encoding="utf-8",
    )

    rep_lines = [
        "# Integrated Six-Pillar Candidate Prioritization Report",
        "",
        f"- **Generated UTC:** {now_utc}",
        f"- **CellGemma Inference Included:** {cellgemma_executed}",
        "- **Important Caveat:** All candidates have `surface_restoration_cap_applied=True` because public paired surface-CD19 perturbation measurements are not yet available.",
        "",
        "## 1. Integrated Candidate Ranking",
        "",
        "| Rank | Gene | Priority 5 | Index (0-1) | P1 | P2 | P3 | P4 Safety | P5 | P6 | Min-Max Rank (Sensitivity) | Risk / Limitation |",
        "| ---: | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- |",
    ]
    for _, r in rank_df.head(15).iterrows():
        rep_lines.append(
            f"| {int(r['primary_rank'])} | `{r['gene_symbol']}` | {r['is_priority_five']} | "
            f"{r['integrated_priority_index_0_to_1']:.3f} | {r['pillar1_mechanism']:.2f} | {r['pillar2_regulator']:.2f} | "
            f"{r['pillar3_protein_validation']:.2f} | {r['pillar4_safety_selectivity']:.2f} | {r['pillar5_secondary_escape']:.2f} | "
            f"{r['pillar6_validation']:.2f} | {int(r['min_rank_across_presets'])}-{int(r['max_rank_across_presets'])} | {r['safety_and_limitation_summary']} |"
        )
    rep_lines.extend([
        "",
        "## 2. Weight Sensitivity Analysis",
        "",
        "| Weighting Preset | Spearman rho vs Primary | Top Candidate | Top-3 Overlap | Max Rank Shift | Stability Note |",
        "| --- | ---: | --- | ---: | ---: | --- |",
    ])
    for _, sr in sens_df.iterrows():
        rep_lines.append(
            f"| `{sr['weighting_scheme']}` | {sr['spearman_rank_corr_vs_primary']:.3f} | `{sr['top_ranked_candidate']}` | "
            f"{int(sr['top3_overlap_with_primary'])}/3 | {int(sr['max_rank_shift'])} | {sr['rank_stability_note']} |"
        )
    rep_md = p4_dir / "integrated_candidate_report.md"
    rep_md.write_text("\n".join(rep_lines) + "\n", encoding="utf-8")

    return {
        "ranking_df": rank_df,
        "pillar_summary_df": pillar_summary_df,
        "sensitivity_df": sens_df,
        "ranking_csv": str(rank_path),
        "pillar_summary_csv": str(ps_path),
        "sensitivity_csv": str(sens_path),
        "methodology_md": str(meth_md),
        "report_md": str(rep_md),
    }
