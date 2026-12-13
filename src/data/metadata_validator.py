"""Metadata schema validation and scientific classification invariants for Phase 1 datasets."""

from __future__ import annotations

import re
from collections.abc import Iterable
from enum import Enum
from typing import Any
from urllib.parse import urlparse

from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator


class SuitabilityLevel(str, Enum):
    """Dataset suitability classification defined by Phase 1 verification rules."""

    HIGH = "HIGH"
    MEDIUM = "MEDIUM"
    LOW = "LOW"
    UNSUITABLE = "UNSUITABLE"


class VerificationStatus(str, Enum):
    """Metadata inspection status preventing unverified HIGH suitability claims."""

    VERIFIED = "VERIFIED"
    PARTIALLY_VERIFIED = "PARTIALLY_VERIFIED"
    UNVERIFIED = "UNVERIFIED"


class MeasurementCategory(str, Enum):
    """Controlled measurement distinctions (never treated as interchangeable)."""

    CD19_RNA_SINGLE_CELL = "CD19 RNA expression (single-cell)"
    CD19_RNA_BULK = "CD19 RNA expression (bulk)"
    CD19_TOTAL_PROTEIN = "Total CD19 protein"
    CD19_SURFACE_PROTEIN = "Surface CD19 protein"
    CD19_GENETIC_ALTERATIONS = "CD19 genetic alterations"
    DRUG_INDUCED_EXPRESSION = "Drug-induced gene-expression changes"
    CRISPR_PERTURBATION = "CRISPR perturbation evidence"
    OTHER_ANTIGEN_RNA = "Other antigen RNA expression"
    OTHER_TOTAL_PROTEIN = "Total non-CD19 protein"
    OTHER_SURFACE_PROTEIN = "Surface non-CD19 protein"
    HEALTHY_TISSUE_EXPRESSION = "Healthy tissue RNA and protein expression"
    CYTOKINE_OR_CLINICAL_CONTEXT = "Cytokine / clinical tumor context"
    LITERATURE_CURATED_EVIDENCE = "Curated regulator-to-drug literature evidence"


ACCESSION_PATTERN = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._:/-]{1,120}$")
TITLE_ONLY_MARKERS = {"title_only", "title_snippet_only", "snippet_only", "uninspected"}


def normalize_accession(accession: str) -> str:
    """Return a canonical uppercase trimmed identifier for duplicate checking."""
    return accession.strip().upper()


def validate_http_url(url: str) -> str:
    """Validate that a source URL uses http/https and includes a valid network host."""
    cleaned = url.strip()
    if not cleaned:
        raise ValueError("source_url must not be empty.")
    if any(ch.isspace() for ch in cleaned):
        raise ValueError(f"source_url must not contain whitespace: {cleaned!r}")
    parsed = urlparse(cleaned)
    if parsed.scheme not in {"http", "https"} or not parsed.netloc:
        raise ValueError(f"source_url must be a valid http(s) URL: {cleaned!r}")
    return cleaned


class PillarSuitability(BaseModel):
    """Per-pillar suitability assignment for a single verified dataset."""

    model_config = ConfigDict(extra="forbid")

    pillar_1_context: SuitabilityLevel
    pillar_2_regulators: SuitabilityLevel
    pillar_3_protein: SuitabilityLevel
    pillar_4_drug_risk: SuitabilityLevel
    pillar_5_escape: SuitabilityLevel
    pillar_6_validation: SuitabilityLevel


class DatasetRecord(BaseModel):
    """Structured metadata record implementing all 19 verification criteria."""

    model_config = ConfigDict(extra="forbid", str_strip_whitespace=True)

    # 1-5: Core identification and provenance
    dataset_name: str = Field(..., min_length=3)
    accession: str = Field(..., min_length=2)
    source: str = Field(..., min_length=2)
    source_url: str
    publication_reference: str = Field(..., min_length=2)

    # 6-11: Biological context and explicit measurement distinction
    cancer_type: str = Field(..., min_length=2)
    cell_type_or_line: str = Field(..., min_length=2)
    antigen_info: str = Field(..., min_length=2)
    antigens_covered: list[str] = Field(default_factory=list)
    experimental_design: str = Field(..., min_length=5)
    measurement_type: str = Field(..., min_length=3)
    data_modality: str = Field(..., min_length=2)
    measurement_categories: list[MeasurementCategory] = Field(..., min_length=1)

    # 12-15: Cohort structure and experimental controls
    sample_count: int | None = Field(default=None, ge=0)
    sample_count_notes: str = Field(..., min_length=2)
    has_control_and_treated: bool | None = None
    control_treated_notes: str = Field(..., min_length=2)
    has_perturbation_info: bool
    perturbation_details: str = Field(..., min_length=2)
    independent_validation_possible: bool
    validation_notes: str = Field(..., min_length=2)

    # 16-19: Access, download, suitability, and limitations
    access_conditions_and_license: str = Field(..., min_length=2)
    download_method: str = Field(..., min_length=2)
    overall_suitability: SuitabilityLevel
    suitability_rationale: str = Field(..., min_length=10)
    pillar_suitability: PillarSuitability
    limitations_and_missing_info: str = Field(..., min_length=10)

    # Verification provenance and CellGemma context
    verification_status: VerificationStatus
    verification_source: str = Field(..., min_length=3)
    inspected_metadata_fields: list[str] = Field(default_factory=list)
    cellgemma_compatibility: str = Field(..., min_length=3)
    verified_at: str = Field(..., pattern=r"^\d{4}-\d{2}-\d{2}$")
    is_synthetic_test_fixture: bool = False

    @field_validator("accession")
    @classmethod
    def _validate_accession(cls, value: str) -> str:
        if not ACCESSION_PATTERN.match(value):
            raise ValueError(
                f"Invalid accession format {value!r}; expected alphanumeric identifier."
            )
        return value

    @field_validator("source_url")
    @classmethod
    def _validate_source_url(cls, value: str) -> str:
        return validate_http_url(value)

    @field_validator("antigens_covered", "inspected_metadata_fields")
    @classmethod
    def _clean_string_list(cls, items: list[str]) -> list[str]:
        return [item.strip() for item in items if item and item.strip()]

    @model_validator(mode="after")
    def _enforce_scientific_invariants(self) -> DatasetRecord:
        if self.overall_suitability == SuitabilityLevel.HIGH:
            if self.verification_status != VerificationStatus.VERIFIED:
                raise ValueError(
                    f"Dataset {self.accession}: overall_suitability=HIGH requires "
                    "verification_status=VERIFIED after inspecting actual metadata."
                )
            if self.verification_source.lower() in TITLE_ONLY_MARKERS:
                raise ValueError(
                    f"Dataset {self.accession}: cannot assign HIGH suitability from "
                    "a title or search-snippet alone."
                )
            if not self.inspected_metadata_fields:
                raise ValueError(
                    f"Dataset {self.accession}: HIGH suitability requires recording "
                    "inspected_metadata_fields."
                )

        # Ensure protein vs RNA distinction is explicit if CD19 protein is claimed
        cats = set(self.measurement_categories)
        if (
            MeasurementCategory.CD19_SURFACE_PROTEIN in cats
            and "surface" not in self.measurement_type.lower()
            and "flow" not in self.measurement_type.lower()
            and "cite-seq" not in self.measurement_type.lower()
            and "adt" not in self.measurement_type.lower()
        ):
            raise ValueError(
                f"Dataset {self.accession}: Surface CD19 protein category must be "
                "supported by surface/flow/ADT measurement_type description."
            )
        return self


def validate_record(
    record_data: dict[str, Any] | DatasetRecord,
    *,
    allow_synthetic: bool = False,
) -> DatasetRecord:
    """Validate a single dataset record and optionally block synthetic test fixtures."""
    record = (
        record_data
        if isinstance(record_data, DatasetRecord)
        else DatasetRecord.model_validate(record_data)
    )
    if record.is_synthetic_test_fixture and not allow_synthetic:
        raise ValueError(
            f"Synthetic test fixture {record.accession!r} is forbidden in the real research registry."
        )
    return record


def detect_duplicate_accessions(
    records: Iterable[dict[str, Any] | DatasetRecord],
) -> list[str]:
    """Return a sorted list of duplicated canonical accessions across records."""
    seen: set[str] = set()
    duplicates: set[str] = set()
    for item in records:
        raw_acc = item.accession if isinstance(item, DatasetRecord) else str(item.get("accession", ""))
        canonical = normalize_accession(raw_acc)
        if not canonical:
            continue
        if canonical in seen:
            duplicates.add(canonical)
        seen.add(canonical)
    return sorted(duplicates)


def validate_registry_records(
    records: Iterable[dict[str, Any] | DatasetRecord],
    *,
    allow_synthetic: bool = False,
) -> tuple[list[DatasetRecord], list[str]]:
    """Validate all records and detect duplicate accessions without crashing on the first error."""
    valid_records: list[DatasetRecord] = []
    errors: list[str] = []
    seen_accessions: dict[str, int] = {}

    for idx, raw in enumerate(records):
        try:
            record = validate_record(raw, allow_synthetic=allow_synthetic)
        except Exception as exc:
            acc = raw.accession if isinstance(raw, DatasetRecord) else raw.get("accession", f"index_{idx}")
            errors.append(f"[{acc}] {exc}")
            continue

        canonical = normalize_accession(record.accession)
        if canonical in seen_accessions:
            errors.append(
                f"[{record.accession}] Duplicate accession detected (already seen at row {seen_accessions[canonical]})."
            )
            continue
        seen_accessions[canonical] = idx
        valid_records.append(record)

    return valid_records, errors
