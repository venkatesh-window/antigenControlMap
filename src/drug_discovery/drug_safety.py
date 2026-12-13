"""Target-gene normal-tissue selectivity, DepMap essentiality, and compound hazard assessment."""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd

from config.settings import AppSettings, get_settings

HAZARD_TOKENS = ("TCDD", "DIOXIN", "BENZO", "ARSENIC", "THALIDOMIDE", "CISPLATIN", "DOXORUBICIN")


def assess_drug_safety(
    registry_df: pd.DataFrame,
    target_evidence_df: pd.DataFrame,
    pillar4_df: pd.DataFrame,
    *,
    settings: AppSettings | None = None,
) -> dict[str, Any]:
    """Combine Pillar 4 target safety/essentiality metrics with compound-level hazard flags."""
    cfg = settings or get_settings()
    p4_dir = cfg.reports_dir / "phase4"
    p4_dir.mkdir(parents=True, exist_ok=True)

    p4_map = pillar4_df.set_index("gene_symbol").to_dict(orient="index") if not pillar4_df.empty else {}
    tgt_map = target_evidence_df.set_index(["compound_name", "target_gene"]).to_dict(orient="index") if not target_evidence_df.empty else {}

    rows: list[dict[str, Any]] = []
    for _, r in registry_df.iterrows():
        cname = str(r["compound_name"])
        tgt = str(r["target_gene"]).upper()
        p4_info = p4_map.get(tgt, {})
        t_info = tgt_map.get((cname, tgt), {})

        base_p4_score = float(p4_info.get("pillar4_selectivity_score_0_to_1", 0.45))
        pan_ess = bool(p4_info.get("pan_essential_flag", False))
        chronos_all = float(p4_info.get("chronos_median_all", float("nan")))
        non_lymph_tissues = p4_info.get("hpa_non_lymphoid_tissues_ge_10ntpm", None)

        risk_notes: list[str] = []
        safety_adj = base_p4_score
        disqualified = False

        if t_info.get("compound_role_category") == "toxicant_or_disqualified" or any(h in cname.upper() for h in HAZARD_TOKENS):
            disqualified = True
            safety_adj = 0.0
            risk_notes.append("TOXICANT_OR_GENOTOXIC_HAZARD_FLAG (disqualified from prioritization)")
        elif not bool(r.get("approved_flag", False)):
            safety_adj -= 0.10
            risk_notes.append("Unapproved investigational/tool compound (higher ADME/tox uncertainty)")

        if pan_ess:
            risk_notes.append(f"Target `{tgt}` is DepMap pan-essential (Chronos={chronos_all:.2f})")
        if non_lymph_tissues is not None and pd.notna(non_lymph_tissues) and int(non_lymph_tissues) >= 25:
            risk_notes.append(f"Target `{tgt}` broadly expressed in {int(non_lymph_tissues)} non-lymphoid tissues (>=10 nTPM)")
        if t_info.get("mechanism_alignment") == "DISCORDANT_IF_INHIBITORY":
            safety_adj -= 0.15
            risk_notes.append("Predicted inhibitory direction opposes CD19 maintenance")
        if bool(r.get("immunotherapy_flag", False)):
            risk_notes.append("Clinical immunotherapy / biologic targeting antigen directly")

        if not risk_notes:
            risk_notes.append("Preclinical HPA/DepMap target screen only; NOT a clinical toxicology validation")

        rows.append(
            {
                "compound_name": cname,
                "target_gene": tgt,
                "approved_flag": bool(r.get("approved_flag", False)),
                "disqualified_safety_flag": disqualified,
                "target_pillar4_selectivity_score": round(base_p4_score, 4),
                "drug_safety_score_0_to_1": round(float(np.clip(safety_adj, 0.0, 1.0)), 4),
                "target_pan_essential": pan_ess,
                "target_chronos_median_all": chronos_all,
                "target_non_lymphoid_tissues_ge_10ntpm": non_lymph_tissues,
                "safety_and_clinical_caveat": "; ".join(risk_notes),
            }
        )

    out_df = pd.DataFrame(rows)
    csv_path = p4_dir / "drug_safety_assessment.csv"
    out_df.to_csv(csv_path, index=False)
    return {"safety_df": out_df, "csv_path": str(csv_path)}
