"""Phase 0-1 visualization and summary table formatting helpers (metadata only, no predictions)."""

from __future__ import annotations

from typing import Any

import pandas as pd

from src.data.dataset_registry import PILLAR_DISPLAY_NAMES, DatasetRegistry
from src.data.metadata_validator import DatasetRecord, SuitabilityLevel


def build_registry_overview_table(records: list[DatasetRecord]) -> pd.DataFrame:
    """Build a concise summary DataFrame for display in the Streamlit registry explorer."""
    rows: list[dict[str, Any]] = []
    for rec in records:
        rows.append(
            {
                "Accession": rec.accession,
                "Dataset Name": rec.dataset_name,
                "Source": rec.source,
                "Suitability": rec.overall_suitability.value,
                "Verification": rec.verification_status.value,
                "Cancer Type": rec.cancer_type,
                "Antigens": ", ".join(rec.antigens_covered) if rec.antigens_covered else rec.antigen_info,
                "Measurement Categories": ", ".join(c.value for c in rec.measurement_categories),
                "Samples": f"{rec.sample_count:,}" if rec.sample_count is not None else "Multi-cohort / See notes",
                "Perturbation": "Yes" if rec.has_perturbation_info else "No",
                "Controls/Treated": (
                    "Yes"
                    if rec.has_control_and_treated is True
                    else ("No" if rec.has_control_and_treated is False else "N/A")
                ),
                "Source URL": rec.source_url,
            }
        )
    return pd.DataFrame(rows)


def build_pillar_matrix_table(registry: DatasetRegistry) -> pd.DataFrame:
    """Return a dataset-by-pillar suitability matrix DataFrame."""
    rows: list[dict[str, str]] = []
    for rec in registry.records:
        row: dict[str, str] = {
            "Accession": rec.accession,
            "Source": rec.source,
            "Overall": rec.overall_suitability.value,
        }
        for p_field, label in PILLAR_DISPLAY_NAMES.items():
            short_col = label.split(":")[0]
            row[short_col] = getattr(rec.pillar_suitability, p_field).value
        rows.append(row)
    return pd.DataFrame(rows)


def build_measurement_distinction_table(registry: DatasetRegistry) -> pd.DataFrame:
    """Summarize dataset counts across explicit biological measurement categories."""
    stats = registry.compute_summary_stats()
    counts = stats["measurement_category_counts"]
    rows = [
        {"Measurement Category": category, "Verified Dataset Count": count}
        for category, count in sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))
    ]
    return pd.DataFrame(rows)


def get_best_datasets_per_pillar(registry: DatasetRegistry) -> dict[str, list[DatasetRecord]]:
    """Return HIGH (or MEDIUM fallback) datasets for each of the six pillars."""
    result: dict[str, list[DatasetRecord]] = {}
    for p_field, label in PILLAR_DISPLAY_NAMES.items():
        high = [
            rec
            for rec in registry.records
            if getattr(rec.pillar_suitability, p_field) == SuitabilityLevel.HIGH
        ]
        if high:
            result[label] = high
        else:
            result[label] = [
                rec
                for rec in registry.records
                if getattr(rec.pillar_suitability, p_field) == SuitabilityLevel.MEDIUM
            ]
    return result
