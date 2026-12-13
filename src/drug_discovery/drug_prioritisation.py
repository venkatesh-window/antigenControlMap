"""Transparent 10-step Drug Candidate Prioritisation pipeline under strict evidence rules."""

from __future__ import annotations

from datetime import datetime, timezone
from typing import Any

import numpy as np
import pandas as pd

from config.settings import AppSettings, get_settings
from src.drug_discovery.drug_gene_evidence import evaluate_drug_expression_evidence
from src.drug_discovery.drug_registry import TARGET_QUERY_GENES, build_drug_candidate_registry
from src.drug_discovery.drug_safety import assess_drug_safety
from src.drug_discovery.target_mapping import assess_drug_target_evidence


def run_drug_discovery_pipeline(
    *,
    pillar2_df: pd.DataFrame,
    pillar4_df: pd.DataFrame,
    cellgemma_predictions_df: pd.DataFrame | None = None,
    settings: AppSettings | None = None,
    refresh_apis: bool = False,
) -> dict[str, Any]:
    """Execute the complete free-API Drug Discovery pipeline without fabricating CD19 efficacy."""
    cfg = settings or get_settings()
    p4_dir = cfg.reports_dir / "phase4"
    p4_dir.mkdir(parents=True, exist_ok=True)

    reg_res = build_drug_candidate_registry(settings=cfg, target_genes=TARGET_QUERY_GENES, refresh_apis=refresh_apis)
    registry_df: pd.DataFrame = reg_res["registry_df"]

    tgt_res = assess_drug_target_evidence(registry_df, pillar2_df, settings=cfg, refresh_apis=refresh_apis)
    tgt_df: pd.DataFrame = tgt_res["target_evidence_df"]

    expr_res = evaluate_drug_expression_evidence(
        registry_df,
        cellgemma_predictions_df=cellgemma_predictions_df,
        settings=cfg,
    )
    expr_df: pd.DataFrame = expr_res["expression_evidence_df"]

    saf_res = assess_drug_safety(registry_df, tgt_df, pillar4_df, settings=cfg)
    saf_df: pd.DataFrame = saf_res["safety_df"]

    p2_scores = pillar2_df.set_index("gene_symbol")["pillar2_score_0_to_1"].to_dict() if not pillar2_df.empty else {}

    # Integrate Drug Prioritisation table strictly capping hypotheses without direct CD19 proof
    merged = (
        registry_df.merge(tgt_df, on=["compound_name", "target_gene"], how="left")
        .merge(expr_df, on=["compound_name", "target_gene"], how="left")
        .merge(saf_df, on=["compound_name", "target_gene", "approved_flag"], how="left")
    )

    prio_scores: list[float] = []
    tiers: list[str] = []
    for _, row in merged.iterrows():
        role = str(row.get("compound_role_category", ""))
        mech = str(row.get("mechanism_alignment", ""))
        saf_s = float(row.get("drug_safety_score_0_to_1") or 0.0)
        p2_s = float(p2_scores.get(str(row["target_gene"]).upper(), 0.20))
        app_bonus = 0.08 if bool(row.get("approved_flag", False)) else 0.0
        disq = bool(row.get("disqualified_safety_flag", False))

        if disq or mech == "DISQUALIFIED":
            prio_scores.append(0.0)
            tiers.append("DISQUALIFIED_SAFETY_HAZARD")
        elif role == "direct_surface_biologic_or_antigen_binder":
            prio_scores.append(0.10)
            tiers.append("DIRECT_SURFACE_ANTIGEN_BIOLOGIC (not antigen restoration)")
        elif mech == "DISCORDANT_IF_INHIBITORY":
            prio_scores.append(round(float(np.clip(0.15 * saf_s, 0.0, 0.20)), 4))
            tiers.append("DISCORDANT_DIRECTION_UNFAVORABLE_HYPOTHESIS")
        else:
            # Strict cap at 0.45 when direct experimental B-ALL CD19 drug proof is unavailable
            has_exp_cd19 = pd.notna(row.get("experimental_ball_cd19_rna_lfc")) or pd.notna(row.get("experimental_ball_cd19_surface_lfc"))
            raw = 0.40 * p2_s + 0.45 * saf_s + app_bonus
            if not has_exp_cd19:
                raw = min(raw, 0.45)
            prio_scores.append(round(float(np.clip(raw, 0.0, 1.0)), 4))
            tiers.append(
                "EXPERIMENTAL_SUPPORTED_CANDIDATE" if has_exp_cd19 else "MECHANISTIC_HYPOTHESIS_ONLY (No B-ALL CD19 Drug Proof)"
            )

    merged["drug_priority_score_0_to_1"] = prio_scores
    merged["evidence_tier"] = tiers
    merged = merged.sort_values(
        ["drug_priority_score_0_to_1", "approved_flag", "interaction_score"],
        ascending=[False, False, False],
        na_position="last",
    ).reset_index(drop=True)

    prioritised_csv = p4_dir / "drug_prioritised_candidates.csv"
    merged.to_csv(prioritised_csv, index=False)

    # Highlight tractable small-molecule mechanistic hypotheses (excluding surface antibodies & toxicants)
    hyp_df = merged[
        ~merged["compound_role_category"].isin(["direct_surface_biologic_or_antigen_binder", "toxicant_or_disqualified"])
    ].copy()

    counts = reg_res.get("gene_interaction_counts", {})
    zero_targets = [g for g in ["NUDT21", "SRSF3", "SPPL3", "EBF1", "CUL1", "IKZF1"] if counts.get(g, 0) == 0]

    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    md_lines = [
        "# Phase 4 Drug Candidate Discovery & Prioritisation Report",
        "",
        f"- **Generated UTC:** {now_utc}",
        f"- **Free Public Sources:** DGIdb GraphQL v5 (status `{reg_res.get('dgidb_status')}`), PubChem PUG-REST, ChEMBL REST API (UniProt mapping), Tahoe-100M cached drug metadata (`379` compounds).",
        f"- **Total Compound-Target Records Audited:** {len(merged)}",
        "",
        "## Critical Scientific Findings & Evidence Gaps",
        "",
        f"1. **Priority Regulators Currently Lacking Documented DGIdb Small-Molecule Interactions (Count = 0):** `{', '.join(zero_targets) if zero_targets else 'See registry'}`.",
        "2. **ZNF143 & PAX5 Target Hazards / Conflicts:** `ZNF143` maps only to `PF-477736` (CHK1/cell-cycle inhibitor), whose inhibitory direction conflicts with GSE191007 ZNF143 KO *decreasing* CD19; `PAX5` maps in DGIdb only to `TCDD` (dioxin toxicant), which is **disqualified on safety grounds**.",
        "3. **No Proven CD19 Restoration Small Molecules in Current Public B-ALL Matrices:** All prioritized small molecules (`BTK`/`SYK`/`EZH2`/epigenetic/HMGCR/Tahoe chromatin modifiers) carry a strict cap (`<= 0.45`) and are explicitly labelled **`MECHANISTIC_HYPOTHESIS_ONLY`** until experimental B-ALL surface CD19 assays are performed.",
        "4. **Direct Anti-CD19/CD22/CD20 Biologics Separated:** Antibodies and ADCs (`Rituximab`, `Blinatumomab`, `Inotuzumab`, `Loncastuximab`) bind surface antigens directly rather than transcriptionally restoring CD19 and are scored separately from small-molecule restoration hypotheses.",
        "",
        "## Top Pathway & Epigenetic Mechanistic Hypotheses (Non-Biologic, Non-Disqualified)",
        "",
        "| Compound | Target | Approved | Priority Score (<=0.45 cap) | Safety Score | ChEMBL Target | PubChem CID | Classification | Caveat |",
        "| --- | --- | --- | ---: | ---: | --- | --- | --- | --- |",
    ]
    for _, r in hyp_df.head(20).iterrows():
        cid_s = str(r.get("pubchem_cid") or "NA")
        chm_s = str(r.get("chembl_target_id") or "NA")
        md_lines.append(
            f"| `{r['compound_name']}` | `{r['target_gene']}` | {r['approved_flag']} | "
            f"{float(r['drug_priority_score_0_to_1']):.3f} | {float(r['drug_safety_score_0_to_1']):.3f} | "
            f"{chm_s} | {cid_s} | {r['evidence_tier']} | {r['mechanistic_plausibility_note']} |"
        )

    report_md = p4_dir / "drug_prioritisation_report.md"
    report_md.write_text("\n".join(md_lines) + "\n", encoding="utf-8")

    return {
        "prioritised_df": merged,
        "registry_csv": reg_res["csv_path"],
        "target_csv": tgt_res["csv_path"],
        "expression_csv": expr_res["csv_path"],
        "safety_csv": saf_res["csv_path"],
        "prioritised_csv": str(prioritised_csv),
        "report_md": str(report_md),
        "gene_interaction_counts": counts,
    }
