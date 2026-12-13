"""Pillar 2: Candidate Regulator Discovery incorporating context conflicts and essentiality."""

from __future__ import annotations

from datetime import datetime, timezone
from typing import Any

import numpy as np
import pandas as pd

from config.settings import AppSettings, get_settings

CORE_FIVE_REGULATORS = ["ZNF143", "NUDT21", "PAX5", "SRSF3", "SPPL3"]


def run_pillar2_regulator_discovery(
    *,
    settings: AppSettings | None = None,
    cellgemma_comparison_df: pd.DataFrame | None = None,
    candidate_genes: list[str] | None = None,
) -> dict[str, Any]:
    """Score candidate CD19 regulators from experimental KO, correlations, CRISPR screen, and CellGemma."""
    cfg = settings or get_settings()
    p3_dir = cfg.reports_dir / "phase3"
    p4_dir = cfg.reports_dir / "phase4"
    p4_dir.mkdir(parents=True, exist_ok=True)

    reg_df = pd.read_csv(p3_dir / "regulator_candidates.csv") if (p3_dir / "regulator_candidates.csv").exists() else pd.DataFrame()
    pert_df = pd.read_csv(p3_dir / "gse191007_perturbation_effects.csv") if (p3_dir / "gse191007_perturbation_effects.csv").exists() else pd.DataFrame()
    ess_df = pd.read_csv(p3_dir / "depmap_crispr_essentiality.csv") if (p3_dir / "depmap_crispr_essentiality.csv").exists() else pd.DataFrame()
    crispr_df = pd.read_csv(p3_dir / "gse130819_crispr_priority_genes.csv") if (p3_dir / "gse130819_crispr_priority_genes.csv").exists() else pd.DataFrame()

    if candidate_genes is None:
        base_list = list(dict.fromkeys(CORE_FIVE_REGULATORS + (reg_df["gene_symbol"].tolist() if not reg_df.empty else [])))
        genes = [g for g in base_list if g not in {"CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276"}]
    else:
        genes = candidate_genes

    rows: list[dict[str, Any]] = []
    for gene in genes:
        r_row = reg_df[reg_df["gene_symbol"] == gene].iloc[0] if (not reg_df.empty and (reg_df["gene_symbol"] == gene).any()) else None
        e_row = ess_df[ess_df["gene_symbol"] == gene].iloc[0] if (not ess_df.empty and (ess_df["gene_symbol"] == gene).any()) else None

        r_dm = float(r_row["depmap_lymphoid_cd19_spearman_r"]) if r_row is not None else float("nan")
        fdr_dm = float(r_row["depmap_lymphoid_cd19_fdr"]) if r_row is not None else float("nan")
        r_153 = float(r_row["gse153670_cd19_spearman_r"]) if r_row is not None else float("nan")
        fdr_153 = float(r_row["gse153670_cd19_fdr"]) if r_row is not None else float("nan")

        # Direct GSE191007 KO context & directional consistency check
        ko_context_note = "No direct GSE191007 KO perturbation tested."
        ko_pts = 0.0
        context_conflict = False
        if not pert_df.empty:
            sub_p = pert_df[(pert_df["perturbation_target"] == gene) & (pert_df["target_antigen"] == "CD19") & (pert_df["cell_context"] != "ALL_CELL_LINES")]
            if not sub_p.empty:
                ball_sub = sub_p[sub_p["cell_context"].isin(["697", "NALM6", "Reh"])]
                non_ball = sub_p[~sub_p["cell_context"].isin(["697", "NALM6", "Reh"])]
                signs_ball = [np.sign(x) for x in ball_sub["log2_fc_a_vs_b"] if abs(float(x)) > 0.1]
                signs_non = [np.sign(x) for x in non_ball["log2_fc_a_vs_b"] if abs(float(x)) > 0.1]
                if signs_ball and signs_non and (set(signs_ball) != set(signs_non)):
                    context_conflict = True
                sig_lines = int((sub_p["adj_p_value"] < 0.05).sum())
                mean_ball_lfc = float(ball_sub["log2_fc_a_vs_b"].mean()) if not ball_sub.empty else float("nan")
                ko_pts = 0.35 + (0.10 if sig_lines >= 1 else 0.0) - (0.10 if context_conflict else 0.0)
                ko_context_note = (
                    f"GSE191007 BCP-ALL mean CD19 LFC={mean_ball_lfc:+.3f} ({sig_lines} FDR<0.05 line(s)); "
                    + ("CONTEXT_CONFLICT_WITH_HG3_TMD8" if context_conflict else "directionally consistent across tested lines")
                )

        # GSE130819 CART19 screen
        scr_rank = float("nan")
        scr_lfc = float("nan")
        scr_pts = 0.0
        if not crispr_df.empty:
            c_sub = crispr_df[(crispr_df["gene_symbol"] == gene) & (crispr_df["screen_arm"] == "Nalm6_short_term_d1_CAR19_vs_NTD")]
            if not c_sub.empty:
                scr_rank = float(c_sub["rank_resistance"].iloc[0])
                scr_lfc = float(c_sub["primary_log2fc"].iloc[0])
                if scr_rank <= 100:
                    scr_pts = 0.25
                elif scr_rank <= 1000:
                    scr_pts = 0.15

        # Observational correlation score (capped carefully: correlation is non-causal!)
        corr_pts = 0.0
        if np.isfinite(r_dm) and np.isfinite(fdr_dm) and fdr_dm < 0.05:
            corr_pts += min(0.25, 0.25 * abs(r_dm))
        if np.isfinite(r_153) and np.isfinite(fdr_153) and fdr_153 < 0.05:
            corr_pts += 0.10

        # Chronos essentiality confounding penalty
        chronos_all = float(e_row["median_chronos_all"]) if e_row is not None else float("nan")
        chronos_b = float(e_row["median_chronos_b_cell"]) if e_row is not None else float("nan")
        pan_ess = bool(e_row["pan_essential_flag"]) if e_row is not None else False
        ess_penalty = 0.0
        if np.isfinite(chronos_all) and chronos_all < -1.5:
            ess_penalty = 0.20
        elif pan_ess:
            ess_penalty = 0.12

        # Optional CellGemma out-of-context support (0.0 if not executed)
        cg_note = "CellGemma not executed (0 score contribution)"
        cg_bonus = 0.0
        if cellgemma_comparison_df is not None and not cellgemma_comparison_df.empty:
            m = cellgemma_comparison_df[
                (cellgemma_comparison_df["perturbation_target"].astype(str).str.upper() == gene)
                & (cellgemma_comparison_df["target_antigen"] == "CD19")
                & (cellgemma_comparison_df["execution_status"] == "executed")
            ]
            if not m.empty:
                cg_lfc = float(m["cellgemma_predicted_lfc"].iloc[0])
                cg_conc = str(m["baseline_concordance_status"].iloc[0])
                cg_bonus = 0.05 if "agreement" in cg_conc else 0.0
                cg_note = f"CellGemma out-of-context LFC={cg_lfc:+.3f} ({cg_conc})"

        raw_score = ko_pts + scr_pts + corr_pts + cg_bonus - ess_penalty
        final_score = round(float(np.clip(raw_score, 0.0, 1.0)), 4)

        rows.append(
            {
                "gene_symbol": gene,
                "is_priority_five": gene in CORE_FIVE_REGULATORS,
                "pillar2_score_0_to_1": final_score,
                "evidence_type": str(r_row["evidence_type"]) if r_row is not None else "Phase 3 contextual candidate",
                "direction_of_effect": str(r_row["direction_of_effect"]) if r_row is not None else "undetermined",
                "depmap_lymphoid_r": r_dm,
                "depmap_lymphoid_fdr": fdr_dm,
                "gse153670_r": r_153,
                "gse153670_fdr": fdr_153,
                "gse130819_d1_rank": scr_rank,
                "gse130819_d1_lfc": scr_lfc,
                "chronos_median_all": chronos_all,
                "chronos_median_b_cell": chronos_b,
                "pan_essential_flag": pan_ess,
                "essentiality_penalty": ess_penalty,
                "context_conflict_flag": context_conflict,
                "perturbation_context_note": ko_context_note,
                "cellgemma_note": cg_note,
            }
        )

    out_df = pd.DataFrame(rows).sort_values(["pillar2_score_0_to_1", "is_priority_five"], ascending=[False, False]).reset_index(drop=True)
    csv_path = p4_dir / "pillar2_regulator_scores.csv"
    out_df.to_csv(csv_path, index=False)

    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    md_lines = [
        "# Pillar 2: Candidate Regulator Discovery Report",
        "",
        f"- **Generated UTC:** {now_utc}",
        "- **Rule:** Combines experimental KO, CART19 CRISPR screen, observational correlations (capped), essentiality viability penalties, and optional CellGemma out-of-context runs.",
        "",
        "| Gene | Priority 5 | Score (0-1) | Evidence Type | Direction | DepMap r | Chronos All | Pan-Essential Penalty | Perturbation Context |",
        "| --- | --- | ---: | --- | --- | ---: | ---: | ---: | --- |",
    ]
    for _, r in out_df.head(20).iterrows():
        dm_r_s = f"{r['depmap_lymphoid_r']:.3f}" if np.isfinite(r["depmap_lymphoid_r"]) else "NA"
        ch_s = f"{r['chronos_median_all']:.3f}" if np.isfinite(r["chronos_median_all"]) else "NA"
        md_lines.append(
            f"| `{r['gene_symbol']}` | {r['is_priority_five']} | {r['pillar2_score_0_to_1']:.3f} | {r['evidence_type']} | "
            f"{r['direction_of_effect']} | {dm_r_s} | {ch_s} | {r['essentiality_penalty']:.2f} | {r['perturbation_context_note']} |"
        )
    md_path = p4_dir / "pillar2_regulator_report.md"
    md_path.write_text("\n".join(md_lines) + "\n", encoding="utf-8")

    return {"scores_df": out_df, "csv_path": str(csv_path), "report_md": str(md_path)}
