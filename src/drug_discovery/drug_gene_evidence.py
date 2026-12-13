"""Drug-induced gene expression evidence check (strictly distinguishing experimental B-ALL proof vs hypotheses)."""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd

from config.settings import AppSettings, get_settings


def evaluate_drug_expression_evidence(
    registry_df: pd.DataFrame,
    *,
    cellgemma_predictions_df: pd.DataFrame | None = None,
    settings: AppSettings | None = None,
) -> dict[str, Any]:
    """Audit whether experimental B-ALL CD19/secondary-antigen drug expression data exists for candidates."""
    cfg = settings or get_settings()
    p4_dir = cfg.reports_dir / "phase4"
    p4_dir.mkdir(parents=True, exist_ok=True)

    # Check if CellGemma actually produced any drug predictions (Tahoe decoder etc.)
    cg_lookup: dict[str, dict[str, Any]] = {}
    if cellgemma_predictions_df is not None and not cellgemma_predictions_df.empty:
        sub = cellgemma_predictions_df[
            (cellgemma_predictions_df["execution_status"] == "executed")
            & (cellgemma_predictions_df["target_antigen"] == "CD19")
        ]
        for _, r in sub.iterrows():
            cg_lookup[str(r["perturbation_target"]).upper()] = dict(r)

    rows: list[dict[str, Any]] = []
    for _, r in registry_df.iterrows():
        cname = str(r["compound_name"])
        tgt = str(r["target_gene"]).upper()
        tahoe_present = bool(r.get("tahoe_100m_present", False))
        cg_row = cg_lookup.get(cname.upper())

        if cg_row is not None:
            cg_status = f"Executed out-of-context ({cg_row.get('decoder_used')}); LFC={float(cg_row.get('predicted_lfc', float('nan'))):+.3f}"
            cg_lfc = float(cg_row.get("predicted_lfc", float("nan")))
        else:
            cg_status = "Not executed locally (GPU-bound; Tahoe/L1000 decoders are non-B-ALL)"
            cg_lfc = float("nan")

        rows.append(
            {
                "compound_name": cname,
                "target_gene": tgt,
                "experimental_ball_cd19_rna_lfc": float("nan"),
                "experimental_ball_cd19_surface_lfc": float("nan"),
                "experimental_secondary_antigen_response": "NOT_MEASURED_IN_PROCESSED_BALL_DATASETS",
                "tahoe_100m_catalog_match": tahoe_present,
                "tahoe_context_note": (
                    "Present in Tahoe-100M 379-drug plate metadata (50 solid-tumor cell lines; NO B-ALL cell lines)"
                    if tahoe_present
                    else "Not in Tahoe-100M 379-drug plate"
                ),
                "cellgemma_drug_prediction_status": cg_status,
                "cellgemma_predicted_cd19_lfc": cg_lfc,
                "evidence_classification": "Mechanistic Hypothesis (No Direct Experimental B-ALL CD19 Drug Proof)",
            }
        )

    out_df = pd.DataFrame(rows)
    csv_path = p4_dir / "drug_expression_evidence.csv"
    out_df.to_csv(csv_path, index=False)
    return {"expression_evidence_df": out_df, "csv_path": str(csv_path)}
