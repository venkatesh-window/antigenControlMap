"""Dataset registry storage, deduplication, CSV/JSON export, and summary generation."""

from __future__ import annotations

import json
from collections import Counter
from collections.abc import Iterable
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import pandas as pd

from src.data.metadata_validator import (
    DatasetRecord,
    MeasurementCategory,
    SuitabilityLevel,
    VerificationStatus,
    normalize_accession,
    validate_record,
    validate_registry_records,
)

PILLAR_COLUMN_MAP = {
    "pillar_1_context": "pillar_1_suitability",
    "pillar_2_regulators": "pillar_2_suitability",
    "pillar_3_protein": "pillar_3_suitability",
    "pillar_4_drug_risk": "pillar_4_suitability",
    "pillar_5_escape": "pillar_5_suitability",
    "pillar_6_validation": "pillar_6_suitability",
}

PILLAR_DISPLAY_NAMES = {
    "pillar_1_context": "Pillar 1: Mechanism Classification",
    "pillar_2_regulators": "Pillar 2: Regulator Discovery",
    "pillar_3_protein": "Pillar 3: Protein Evidence",
    "pillar_4_drug_risk": "Pillar 4: Drug Risk Assessment",
    "pillar_5_escape": "Pillar 5: Secondary Antigen Escape",
    "pillar_6_validation": "Pillar 6: Independent Validation",
}


class DatasetRegistry:
    """In-memory and on-disk manager for verified public dataset records."""

    def __init__(self, allow_synthetic: bool = False) -> None:
        self.allow_synthetic = allow_synthetic
        self._records_by_key: dict[str, DatasetRecord] = {}

    @property
    def records(self) -> list[DatasetRecord]:
        """Return all stored DatasetRecord entries sorted deterministically by suitability then accession."""
        order = {
            SuitabilityLevel.HIGH: 0,
            SuitabilityLevel.MEDIUM: 1,
            SuitabilityLevel.LOW: 2,
            SuitabilityLevel.UNSUITABLE: 3,
        }
        return sorted(
            self._records_by_key.values(),
            key=lambda r: (order[r.overall_suitability], r.source.lower(), r.accession.lower()),
        )

    def __len__(self) -> int:
        return len(self._records_by_key)

    def has_accession(self, accession: str) -> bool:
        """Check whether an accession already exists in the registry (case-insensitive)."""
        return normalize_accession(accession) in self._records_by_key

    def add_or_update(
        self,
        record_data: dict[str, Any] | DatasetRecord,
        *,
        overwrite_existing: bool = True,
    ) -> str:
        """Validate and insert or update a single record without creating duplicates.

        Returns one of: 'added', 'updated', or 'skipped'.
        """
        record = validate_record(record_data, allow_synthetic=self.allow_synthetic)
        key = normalize_accession(record.accession)
        if key in self._records_by_key:
            if not overwrite_existing:
                return "skipped"
            self._records_by_key[key] = record
            return "updated"
        self._records_by_key[key] = record
        return "added"

    def upsert_many(
        self,
        records: Iterable[dict[str, Any] | DatasetRecord],
        *,
        overwrite_existing: bool = True,
    ) -> dict[str, Any]:
        """Validate and upsert multiple records idempotently."""
        counts = {"added": 0, "updated": 0, "skipped": 0, "errors": []}
        for idx, item in enumerate(records):
            try:
                action = self.add_or_update(item, overwrite_existing=overwrite_existing)
                counts[action] += 1
            except Exception as exc:
                acc = item.accession if isinstance(item, DatasetRecord) else item.get("accession", f"row_{idx}")
                counts["errors"].append(f"[{acc}] {exc}")
        return counts

    def to_dataframe(self) -> pd.DataFrame:
        """Convert stored records into a flat tabular DataFrame with explicit pillar columns."""
        rows: list[dict[str, Any]] = []
        for rec in self.records:
            d = rec.model_dump(mode="json")
            pillars = d.pop("pillar_suitability")
            for p_field, csv_col in PILLAR_COLUMN_MAP.items():
                d[csv_col] = pillars[p_field]
            d["antigens_covered"] = "; ".join(d["antigens_covered"])
            d["measurement_categories"] = "; ".join(d["measurement_categories"])
            d["inspected_metadata_fields"] = "; ".join(d["inspected_metadata_fields"])
            rows.append(d)
        return pd.DataFrame(rows)

    def export_json(self, json_path: Path) -> Path:
        """Write canonical validated records to JSON."""
        json_path.parent.mkdir(parents=True, exist_ok=True)
        payload = {
            "schema_version": "1.0.0",
            "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "record_count": len(self._records_by_key),
            "contains_synthetic_fixtures": any(
                r.is_synthetic_test_fixture for r in self._records_by_key.values()
            ),
            "records": [rec.model_dump(mode="json") for rec in self.records],
        }
        json_path.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        return json_path

    def export_csv(self, csv_path: Path) -> Path:
        """Write flattened tabular registry records to CSV."""
        csv_path.parent.mkdir(parents=True, exist_ok=True)
        df = self.to_dataframe()
        df.to_csv(csv_path, index=False, encoding="utf-8")
        return csv_path

    @classmethod
    def load_from_json(cls, json_path: Path, *, allow_synthetic: bool = False) -> DatasetRegistry:
        """Load and validate a registry JSON file."""
        if not json_path.exists():
            raise FileNotFoundError(f"Registry JSON file not found: {json_path}")
        raw = json.loads(json_path.read_text(encoding="utf-8"))
        records_raw = raw.get("records", raw) if isinstance(raw, dict) else raw
        if not isinstance(records_raw, list):
            raise ValueError(f"Expected list of records in {json_path}")
        valid_records, errors = validate_registry_records(records_raw, allow_synthetic=allow_synthetic)
        if errors:
            raise ValueError("Registry validation failed:\n" + "\n".join(errors))
        registry = cls(allow_synthetic=allow_synthetic)
        for rec in valid_records:
            registry._records_by_key[normalize_accession(rec.accession)] = rec
        return registry

    def compute_summary_stats(self) -> dict[str, Any]:
        """Compute exact summary statistics from stored records without hardcoded totals."""
        recs = self.records
        suitability_counts = {lvl.value: 0 for lvl in SuitabilityLevel}
        verification_counts = {st.value: 0 for st in VerificationStatus}
        source_counts: Counter[str] = Counter()
        measurement_counts: Counter[str] = Counter()
        pillar_high_counts: dict[str, int] = {k: 0 for k in PILLAR_DISPLAY_NAMES}
        pillar_medium_counts: dict[str, int] = {k: 0 for k in PILLAR_DISPLAY_NAMES}
        total_verified_samples = 0
        records_with_numeric_sample_count = 0

        for rec in recs:
            suitability_counts[rec.overall_suitability.value] += 1
            verification_counts[rec.verification_status.value] += 1
            source_counts[rec.source] += 1
            for cat in rec.measurement_categories:
                measurement_counts[cat.value] += 1
            if rec.sample_count is not None:
                total_verified_samples += rec.sample_count
                records_with_numeric_sample_count += 1
            for p_field in PILLAR_DISPLAY_NAMES:
                lvl = getattr(rec.pillar_suitability, p_field)
                if lvl == SuitabilityLevel.HIGH:
                    pillar_high_counts[p_field] += 1
                elif lvl == SuitabilityLevel.MEDIUM:
                    pillar_medium_counts[p_field] += 1

        return {
            "total_records": len(recs),
            "suitability_counts": suitability_counts,
            "verification_counts": verification_counts,
            "source_counts": dict(sorted(source_counts.items())),
            "measurement_category_counts": dict(sorted(measurement_counts.items())),
            "pillar_high_counts": pillar_high_counts,
            "pillar_medium_counts": pillar_medium_counts,
            "records_with_numeric_sample_count": records_with_numeric_sample_count,
            "sum_of_reported_sample_counts": total_verified_samples,
        }

    def generate_summary_markdown(self, summary_path: Path | None = None) -> str:
        """Render a structured Markdown summary directly from the verified registry."""
        stats = self.compute_summary_stats()
        recs = self.records

        lines: list[str] = [
            "# Verified Dataset Registry Summary",
            "",
            f"- **Total Verified/Cataloged Datasets:** {stats['total_records']}",
            f"- **Verification Status Breakdown:** "
            f"VERIFIED={stats['verification_counts']['VERIFIED']}, "
            f"PARTIALLY_VERIFIED={stats['verification_counts']['PARTIALLY_VERIFIED']}, "
            f"UNVERIFIED={stats['verification_counts']['UNVERIFIED']}",
            f"- **Overall Suitability Breakdown:** "
            f"HIGH={stats['suitability_counts']['HIGH']}, "
            f"MEDIUM={stats['suitability_counts']['MEDIUM']}, "
            f"LOW={stats['suitability_counts']['LOW']}, "
            f"UNSUITABLE={stats['suitability_counts']['UNSUITABLE']}",
            "",
            "## Datasets by Original Source",
            "",
            "| Source | Count |",
            "| --- | ---: |",
        ]
        for src_name, cnt in stats["source_counts"].items():
            lines.append(f"| {src_name} | {cnt} |")

        lines.extend(
            [
                "",
                "## Explicit Measurement Distinction Breakdown",
                "",
                "> RNA expression, total protein, surface protein, genetic alterations, drug-induced expression, and CRISPR perturbations are tracked separately and are not interchangeable.",
                "",
                "| Measurement Category | Dataset Count |",
                "| --- | ---: |",
            ]
        )
        for cat in MeasurementCategory:
            cnt = stats["measurement_category_counts"].get(cat.value, 0)
            if cnt > 0:
                lines.append(f"| {cat.value} | {cnt} |")

        lines.extend(
            [
                "",
                "## Pillar Suitability Overview",
                "",
                "| Research Pillar | HIGH Count | MEDIUM Count | Best Candidates |",
                "| --- | ---: | ---: | --- |",
            ]
        )
        for p_field, label in PILLAR_DISPLAY_NAMES.items():
            high_recs = [
                r.accession for r in recs if getattr(r.pillar_suitability, p_field) == SuitabilityLevel.HIGH
            ]
            med_recs = [
                r.accession for r in recs if getattr(r.pillar_suitability, p_field) == SuitabilityLevel.MEDIUM
            ]
            top_list = high_recs[:5] if high_recs else med_recs[:5]
            lines.append(
                f"| {label} | {len(high_recs)} | {len(med_recs)} | {', '.join(top_list) if top_list else 'None'} |"
            )

        lines.extend(
            [
                "",
                "## Dataset Catalog Overview",
                "",
                "| Accession | Source | Overall | Verification | Measurement Types | Cancer / Model Context |",
                "| --- | --- | --- | --- | --- | --- |",
            ]
        )
        for r in recs:
            cats_short = ", ".join(c.value for c in r.measurement_categories[:2])
            if len(r.measurement_categories) > 2:
                cats_short += f" (+{len(r.measurement_categories) - 2} more)"
            lines.append(
                f"| [{r.accession}]({r.source_url}) | {r.source} | {r.overall_suitability.value} | "
                f"{r.verification_status.value} | {cats_short} | {r.cancer_type} |"
            )

        md_text = "\n".join(lines) + "\n"
        if summary_path is not None:
            summary_path.parent.mkdir(parents=True, exist_ok=True)
            summary_path.write_text(md_text, encoding="utf-8")
        return md_text


def save_registry_artifacts(
    registry: DatasetRegistry,
    csv_path: Path,
    json_path: Path,
    summary_path: Path,
) -> dict[str, Path]:
    """Export JSON, CSV, and summary Markdown atomically together."""
    return {
        "json": registry.export_json(json_path),
        "csv": registry.export_csv(csv_path),
        "summary": Path(summary_path)
        if registry.generate_summary_markdown(summary_path)
        else summary_path,
    }
