"""Reusable CD19 and secondary antigen-state builder with explicit justification."""

from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from config.settings import AppSettings, get_settings

SECONDARY_ANTIGENS = ["CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276"]


def classify_antigen_states_from_series(
    values: pd.Series,
    *,
    low_quantile: float = 0.25,
    high_quantile: float = 0.75,
    zero_means_negative: bool = False,
) -> tuple[pd.Series, dict[str, Any]]:
    """Assign antigen_high / antigen_low / antigen_intermediate / antigen_negative transparently.

    Missing (NaN) values stay 'missing_measurement' and are never treated as zero.
    """
    valid = values.dropna().astype("float64")
    if len(valid) < 2:
        labels = pd.Series("insufficient_samples", index=values.index, dtype="object")
        return labels, {"method": "insufficient_samples", "n_valid": int(len(valid))}

    q_low = float(valid.quantile(low_quantile))
    q_high = float(valid.quantile(high_quantile))
    median_val = float(valid.median())

    # When only 2 distinct levels or small n (< 8), split around median; otherwise quartile extremes
    use_median_split = len(valid) < 8 or q_low == q_high
    labels = pd.Series("missing_measurement", index=values.index, dtype="object")

    for idx, raw_v in values.items():
        if pd.isna(raw_v):
            labels.at[idx] = "missing_measurement"
            continue
        v = float(raw_v)
        if zero_means_negative and v <= 0.0:
            labels.at[idx] = "antigen_negative"
        elif use_median_split:
            labels.at[idx] = "antigen_high" if v >= median_val else "antigen_low"
        else:
            if v <= q_low:
                labels.at[idx] = "antigen_low"
            elif v >= q_high:
                labels.at[idx] = "antigen_high"
            else:
                labels.at[idx] = "antigen_intermediate"

    meta = {
        "method": "median_split" if use_median_split else f"quantile_{low_quantile}_{high_quantile}",
        "n_valid": int(len(valid)),
        "q_low": q_low,
        "median": median_val,
        "q_high": q_high,
        "zero_means_negative": zero_means_negative,
    }
    return labels, meta


def _extract_antigen_columns(expr_df: pd.DataFrame, antigens: list[str]) -> pd.DataFrame:
    out = pd.DataFrame(index=expr_df.columns)
    for ag in antigens:
        if ag in expr_df.index:
            out[f"{ag}_expr"] = expr_df.loc[ag].astype("float64")
        else:
            out[f"{ag}_expr"] = np.nan
    return out


def build_antigen_states_for_bulk_dataset(
    *,
    accession: str,
    expr_parquet: Path,
    metadata_csv: Path,
    measurement_unit: str,
    experimental_state_col: str | None = None,
    antigens: list[str] | None = None,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Construct standardized sample-level antigen states for a processed bulk/pseudobulk matrix."""
    ag_list = antigens or SECONDARY_ANTIGENS
    expr_df = pd.read_parquet(expr_parquet)
    meta_df = pd.read_csv(metadata_csv)
    id_col = "pseudobulk_id" if "pseudobulk_id" in meta_df.columns else "sample_id"
    meta_df[id_col] = meta_df[id_col].astype(str)
    meta_indexed = meta_df.set_index(id_col)

    ag_df = _extract_antigen_columns(expr_df, ag_list)
    ag_df.index = ag_df.index.astype(str)
    merged = meta_indexed.reindex(ag_df.index).join(ag_df, how="left").reset_index(names="sample_id")
    merged["dataset_accession"] = accession
    merged["measurement_unit"] = measurement_unit

    if "CD19_expr" not in merged.columns or merged["CD19_expr"].notna().sum() == 0:
        merged["cd19_state"] = "cd19_not_measured"
        cd19_meta = {"method": "cd19_not_measured", "n_valid": 0}
    elif experimental_state_col and experimental_state_col in merged.columns and merged[experimental_state_col].notna().any():
        # Preserve experimentally defined groups AND attach quantitative threshold state
        quant_labels, cd19_meta = classify_antigen_states_from_series(merged["CD19_expr"])
        merged["cd19_quantitative_state"] = quant_labels.values
        merged["cd19_state"] = merged[experimental_state_col].astype(str)
        cd19_meta["experimental_group_col"] = experimental_state_col
    else:
        quant_labels, cd19_meta = classify_antigen_states_from_series(merged["CD19_expr"])
        merged["cd19_quantitative_state"] = quant_labels.values
        merged["cd19_state"] = quant_labels.values

    return merged, cd19_meta


def build_all_phase2_antigen_states(settings: AppSettings | None = None) -> dict[str, Any]:
    """Generate standardized CD19 and multi-antigen state tables across all processed Phase 2 datasets."""
    cfg = settings or get_settings()
    out_dir = cfg.processed_data_dir / "antigen_states"
    out_dir.mkdir(parents=True, exist_ok=True)

    specs = [
        {
            "accession": "GSE191007",
            "expr": cfg.processed_data_dir / "expression" / "GSE191007" / "normalized_expression.parquet",
            "meta": cfg.processed_data_dir / "expression" / "GSE191007" / "sample_metadata.csv",
            "unit": "log2(CPM+1) bulk RNA-seq",
            "exp_col": "perturbation_target",
        },
        {
            "accession": "GSE153670",
            "expr": cfg.processed_data_dir / "expression" / "GSE153670" / "normalized_expression.parquet",
            "meta": cfg.processed_data_dir / "expression" / "GSE153670" / "sample_metadata.csv",
            "unit": "log2(CPM+1) bulk RNA-seq",
            "exp_col": "response_group",
        },
        {
            "accession": "GSE255306",
            "expr": cfg.processed_data_dir / "expression" / "GSE255306" / "normalized_expression.parquet",
            "meta": cfg.processed_data_dir / "expression" / "GSE255306" / "sample_metadata.csv",
            "unit": "log2(CPM+1) bulk RNA-seq",
            "exp_col": "response_group",
        },
        {
            "accession": "GSE153697",
            "expr": cfg.processed_data_dir / "single_cell" / "GSE153697" / "GSE153697_pseudobulk_log2cpm.parquet",
            "meta": cfg.processed_data_dir / "single_cell" / "GSE153697" / "GSE153697_pseudobulk_metadata.csv",
            "unit": "log2(CPM+1) scRNA pseudobulk",
            "exp_col": "sorted_cd19_status",
        },
        {
            "accession": "GSE309375",
            "expr": cfg.processed_data_dir / "single_cell" / "GSE309375" / "GSE309375_pseudobulk_log2cpm.parquet",
            "meta": cfg.processed_data_dir / "single_cell" / "GSE309375" / "GSE309375_pseudobulk_metadata.csv",
            "unit": "log2(CPM+1) scRNA pseudobulk",
            "exp_col": None,
        },
        {
            "accession": "GSE283984",
            "expr": cfg.processed_data_dir / "single_cell" / "GSE283984" / "GSE283984_pseudobulk_log2cpm.parquet",
            "meta": cfg.processed_data_dir / "single_cell" / "GSE283984" / "GSE283984_pseudobulk_metadata.csv",
            "unit": "log2(CPM+1) CITE-seq RNA pseudobulk",
            "exp_col": None,
        },
        {
            "accession": "DEPMAP_24Q4_PUBLIC",
            "expr": cfg.processed_data_dir / "expression" / "DEPMAP_24Q4_PUBLIC" / "normalized_expression.parquet",
            "meta": cfg.processed_data_dir / "expression" / "DEPMAP_24Q4_PUBLIC" / "sample_metadata.csv",
            "unit": "log2(TPM+1) CCLE/DepMap bulk RNA-seq",
            "exp_col": None,
        },
    ]

    summary: dict[str, Any] = {}
    for spec in specs:
        acc = spec["accession"]
        if not spec["expr"].exists() or not spec["meta"].exists():
            summary[acc] = {"status": "skipped_not_processed"}
            continue
        df_states, cd19_meta = build_antigen_states_for_bulk_dataset(
            accession=acc,
            expr_parquet=spec["expr"],
            metadata_csv=spec["meta"],
            measurement_unit=spec["unit"],
            experimental_state_col=spec["exp_col"],
        )
        out_csv = out_dir / f"{acc}_antigen_states.csv"
        df_states.to_csv(out_csv, index=False)
        summary[acc] = {
            "status": "built",
            "rows": int(len(df_states)),
            "cd19_classification": cd19_meta,
            "state_counts": df_states["cd19_state"].value_counts(dropna=False).to_dict(),
            "output_csv": str(out_csv),
        }

    prov = {
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "datasets": summary,
    }
    (out_dir / "provenance.json").write_text(json.dumps(prov, indent=2) + "\n", encoding="utf-8")
    return prov
