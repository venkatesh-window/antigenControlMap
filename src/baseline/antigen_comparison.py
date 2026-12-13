"""Multi-antigen comparison across CD19, CD22, MS4A1/CD20, CD79A, CD72, and CD276."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from config.settings import AppSettings, get_settings
from src.baseline.statistical_utils import benjamini_hochberg_fdr, correlation_with_ci

TARGET_ANTIGENS = ["CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276"]


def run_multi_antigen_comparison(settings: AppSettings | None = None) -> pd.DataFrame:
    """Compare co-expression and co-loss patterns of CAR-T antigens across verified datasets.

    Displays missing antigens explicitly rather than assuming every assay detects every antigen.
    """
    cfg = settings or get_settings()
    ag_dir = cfg.processed_data_dir / "antigen_states"
    rows: list[dict[str, Any]] = []

    dataset_files = [
        ("GSE255306", ag_dir / "GSE255306_antigen_states.csv"),
        ("GSE309375", ag_dir / "GSE309375_antigen_states.csv"),
        ("GSE153670", ag_dir / "GSE153670_antigen_states.csv"),
        ("GSE153697", ag_dir / "GSE153697_antigen_states.csv"),
        ("GSE191007", ag_dir / "GSE191007_antigen_states.csv"),
        ("GSE283984", ag_dir / "GSE283984_antigen_states.csv"),
        ("DEPMAP_24Q4_PUBLIC", ag_dir / "DEPMAP_24Q4_PUBLIC_antigen_states.csv"),
    ]

    for acc, csv_p in dataset_files:
        if not csv_p.exists():
            continue
        df = pd.read_csv(csv_p, low_memory=False)
        if acc == "DEPMAP_24Q4_PUBLIC" and "is_lymphoid_lineage" in df.columns:
            df = df[df["is_lymphoid_lineage"] == True].copy()  # noqa: E712
            context_label = "DEPMAP_24Q4_PUBLIC (Lymphoid lines)"
        else:
            context_label = acc

        unit = str(df["measurement_unit"].iloc[0]) if len(df) and "measurement_unit" in df.columns else ""
        cd19 = df["CD19_expr"] if "CD19_expr" in df.columns else pd.Series(dtype="float64")

        for ag in TARGET_ANTIGENS:
            col = f"{ag}_expr"
            if col not in df.columns or df[col].notna().sum() == 0:
                rows.append(
                    {
                        "dataset_accession": context_label,
                        "antigen": ag,
                        "measurement_modality": f"RNA ({unit})",
                        "n_measured": 0,
                        "n_missing": int(len(df)),
                        "mean_expr": float("nan"),
                        "median_expr": float("nan"),
                        "spearman_with_cd19": float("nan"),
                        "p_value_with_cd19": float("nan"),
                        "group_delta_note": "Antigen not detected or missing in dataset.",
                    }
                )
                continue

            vals = df[col].dropna().astype("float64")
            corr = correlation_with_ci(cd19.to_numpy(), df[col].to_numpy(), method="spearman") if ag != "CD19" else {"n": len(vals), "r": 1.0, "p_value": 0.0}

            delta_note = ""
            if acc == "GSE255306" and "response_group" in df.columns:
                res_v = df[df["response_group"] == "resistant_CD19low_CD22low"][col].mean()
                par_v = df[df["response_group"] == "parental_CD19high"][col].mean()
                if pd.notna(res_v) and pd.notna(par_v):
                    delta_note = f"Resistant - Parental log2FC = {res_v - par_v:+.3f}"
            elif acc == "GSE153697" and "sorted_cd19_status" in df.columns:
                neg_v = df[df["sorted_cd19_status"] == "CD19neg"][col].mean()
                pos_v = df[df["sorted_cd19_status"] == "CD19pos"][col].mean()
                if pd.notna(neg_v) and pd.notna(pos_v):
                    delta_note = f"CD19neg - CD19pos pseudobulk log2FC = {neg_v - pos_v:+.3f}"
            elif acc == "GSE153670" and "response_group" in df.columns:
                nr_v = df[df["response_group"] == "NR"][col].mean()
                cr_v = df[df["response_group"] == "CR"][col].mean()
                if pd.notna(nr_v) and pd.notna(cr_v):
                    delta_note = f"NR - CR mean log2FC = {nr_v - cr_v:+.3f}"

            rows.append(
                {
                    "dataset_accession": context_label,
                    "antigen": ag,
                    "measurement_modality": f"RNA ({unit})",
                    "n_measured": int(len(vals)),
                    "n_missing": int(df[col].isna().sum()),
                    "mean_expr": float(vals.mean()),
                    "median_expr": float(vals.median()),
                    "spearman_with_cd19": corr["r"],
                    "p_value_with_cd19": corr["p_value"],
                    "group_delta_note": delta_note or "Baseline distribution computed.",
                }
            )

    # Also summarize protein evidence availability per antigen (Total CCLE & Surface PXD016800 & HPA)
    ccle_p = cfg.processed_data_dir / "protein" / "CCLE_PROTEOMICS_2020" / "ccle_total_protein_normalized.parquet"
    if ccle_p.exists():
        ccle = pd.read_parquet(ccle_p)
        for ag in TARGET_ANTIGENS:
            if ag in ccle.index:
                v = ccle.loc[ag].dropna().astype("float64")
                rows.append(
                    {
                        "dataset_accession": "CCLE_PROTEOMICS_2020",
                        "antigen": ag,
                        "measurement_modality": "Total whole-cell lysate protein (TMT-MS3 log2 ratio)",
                        "n_measured": int(len(v)),
                        "n_missing": int(ccle.shape[1] - len(v)),
                        "mean_expr": float(v.mean()) if len(v) else float("nan"),
                        "median_expr": float(v.median()) if len(v) else float("nan"),
                        "spearman_with_cd19": float("nan"),
                        "p_value_with_cd19": float("nan"),
                        "group_delta_note": "Total lysate protein only (not cell-surface).",
                    }
                )
            else:
                rows.append(
                    {
                        "dataset_accession": "CCLE_PROTEOMICS_2020",
                        "antigen": ag,
                        "measurement_modality": "Total whole-cell lysate protein (TMT-MS3 log2 ratio)",
                        "n_measured": 0,
                        "n_missing": int(ccle.shape[1]),
                        "mean_expr": float("nan"),
                        "median_expr": float("nan"),
                        "spearman_with_cd19": float("nan"),
                        "p_value_with_cd19": float("nan"),
                        "group_delta_note": "Not detected in CCLE TMT-MS3 matrix.",
                    }
                )

    pxd_p = cfg.processed_data_dir / "protein" / "PXD016800" / "pxd016800_surfaceome_log2.parquet"
    if pxd_p.exists():
        pxd = pd.read_parquet(pxd_p)
        for ag in TARGET_ANTIGENS:
            if ag in pxd.index:
                v = pxd.loc[ag].dropna().astype("float64")
                rows.append(
                    {
                        "dataset_accession": "PXD016800",
                        "antigen": ag,
                        "measurement_modality": "Cell-surface N-glycoprotein MS (log2 intensity)",
                        "n_measured": int(len(v)),
                        "n_missing": int(pxd.shape[1] - len(v)),
                        "mean_expr": float(v.mean()) if len(v) else float("nan"),
                        "median_expr": float(v.median()) if len(v) else float("nan"),
                        "spearman_with_cd19": float("nan"),
                        "p_value_with_cd19": float("nan"),
                        "group_delta_note": "Cell-surface biotinylation MS detection.",
                    }
                )
            else:
                rows.append(
                    {
                        "dataset_accession": "PXD016800",
                        "antigen": ag,
                        "measurement_modality": "Cell-surface N-glycoprotein MS (log2 intensity)",
                        "n_measured": 0,
                        "n_missing": int(pxd.shape[1]),
                        "mean_expr": float("nan"),
                        "median_expr": float("nan"),
                        "spearman_with_cd19": float("nan"),
                        "p_value_with_cd19": float("nan"),
                        "group_delta_note": "Not detected in PXD016800 surfaceome table.",
                    }
                )

    out = pd.DataFrame(rows)
    if not out.empty:
        out["adj_p_value_with_cd19"] = benjamini_hochberg_fdr(out["p_value_with_cd19"].to_numpy())
        out_csv = cfg.reports_dir / "phase3" / "multi_antigen_comparison.csv"
        out_csv.parent.mkdir(parents=True, exist_ok=True)
        out.to_csv(out_csv, index=False)
    return out
