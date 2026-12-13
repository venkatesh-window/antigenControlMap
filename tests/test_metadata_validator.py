"""Tests for dataset metadata validation, invariants, and duplicate detection.

NOTE: Synthetic records defined in this test module are explicitly flagged with
`is_synthetic_test_fixture=True` and are strictly isolated to test execution.
"""

from __future__ import annotations

import copy

import pytest
from pydantic import ValidationError

from src.data.metadata_validator import (
    DatasetRecord,
    MeasurementCategory,
    SuitabilityLevel,
    VerificationStatus,
    detect_duplicate_accessions,
    validate_record,
    validate_registry_records,
)


def make_synthetic_record(accession: str = "SYNTH_TEST_001") -> dict:
    """Return a minimal valid synthetic fixture for unit tests only."""
    return {
        "dataset_name": "Synthetic Test Fixture Dataset (Unit Test Only)",
        "accession": accession,
        "source": "Synthetic Test Source",
        "source_url": "https://example.org/synthetic-dataset",
        "publication_reference": "Synthetic fixture (not a real study)",
        "cancer_type": "B-ALL (synthetic test fixture)",
        "cell_type_or_line": "Synthetic B-ALL cell fixture",
        "antigen_info": "CD19 RNA test fixture",
        "antigens_covered": ["CD19"],
        "experimental_design": "Synthetic two-group control vs treated fixture for schema testing.",
        "measurement_type": "Single-cell RNA-seq (synthetic test fixture)",
        "data_modality": "RNA",
        "measurement_categories": [MeasurementCategory.CD19_RNA_SINGLE_CELL.value],
        "sample_count": 4,
        "sample_count_notes": "Synthetic fixture sample count = 4.",
        "has_control_and_treated": True,
        "control_treated_notes": "Synthetic control and treated arms.",
        "has_perturbation_info": True,
        "perturbation_details": "Synthetic drug perturbation fixture.",
        "independent_validation_possible": False,
        "validation_notes": "Synthetic fixture cannot validate biological hypotheses.",
        "access_conditions_and_license": "Test fixture only (MIT)",
        "download_method": "Not downloadable (synthetic unit test fixture)",
        "overall_suitability": SuitabilityLevel.MEDIUM.value,
        "suitability_rationale": "Synthetic test fixture created strictly for schema validation tests.",
        "pillar_suitability": {
            "pillar_1_context": "MEDIUM",
            "pillar_2_regulators": "LOW",
            "pillar_3_protein": "UNSUITABLE",
            "pillar_4_drug_risk": "UNSUITABLE",
            "pillar_5_escape": "LOW",
            "pillar_6_validation": "UNSUITABLE",
        },
        "limitations_and_missing_info": "Synthetic test fixture only; must never be included in real registry.",
        "verification_status": VerificationStatus.VERIFIED.value,
        "verification_source": "Unit test fixture generator",
        "inspected_metadata_fields": ["title", "summary", "overall_design"],
        "cellgemma_compatibility": "Not applicable (synthetic test fixture).",
        "verified_at": "2026-12-13",
        "is_synthetic_test_fixture": True,
    }


def test_synthetic_fixture_blocked_from_real_registry():
    raw = make_synthetic_record()
    rec = validate_record(raw, allow_synthetic=True)
    assert isinstance(rec, DatasetRecord)
    assert rec.is_synthetic_test_fixture is True

    with pytest.raises(ValueError, match="forbidden in the real research registry"):
        validate_record(raw, allow_synthetic=False)


def test_missing_required_fields_rejected():
    raw = make_synthetic_record()
    del raw["limitations_and_missing_info"]
    with pytest.raises(ValidationError):
        validate_record(raw, allow_synthetic=True)


def test_missing_or_invalid_source_url_rejected():
    for bad_url in ["", "not-a-url", "ftp://example.org/file", "https://bad host.org/x"]:
        raw = make_synthetic_record()
        raw["source_url"] = bad_url
        with pytest.raises(ValidationError):
            validate_record(raw, allow_synthetic=True)


def test_invalid_suitability_classification_rejected():
    raw = make_synthetic_record()
    raw["overall_suitability"] = "EXCELLENT"
    with pytest.raises(ValidationError):
        validate_record(raw, allow_synthetic=True)

    raw2 = make_synthetic_record()
    raw2["pillar_suitability"]["pillar_3_protein"] = "MAYBE"
    with pytest.raises(ValidationError):
        validate_record(raw2, allow_synthetic=True)


def test_high_suitability_requires_verified_metadata_inspection():
    # Title/snippet-only source must be blocked from assigning HIGH
    raw = make_synthetic_record()
    raw["overall_suitability"] = "HIGH"
    raw["verification_source"] = "title_snippet_only"
    with pytest.raises(ValueError, match="title or search-snippet alone"):
        validate_record(raw, allow_synthetic=True)

    # Unverified or partially verified status cannot be HIGH
    raw2 = make_synthetic_record()
    raw2["overall_suitability"] = "HIGH"
    raw2["verification_status"] = "PARTIALLY_VERIFIED"
    with pytest.raises(ValueError, match="verification_status=VERIFIED"):
        validate_record(raw2, allow_synthetic=True)

    # Empty inspected_metadata_fields cannot be HIGH
    raw3 = make_synthetic_record()
    raw3["overall_suitability"] = "HIGH"
    raw3["inspected_metadata_fields"] = []
    with pytest.raises(ValueError, match="inspected_metadata_fields"):
        validate_record(raw3, allow_synthetic=True)


def test_surface_protein_distinction_enforced():
    raw = make_synthetic_record()
    raw["measurement_categories"] = [MeasurementCategory.CD19_SURFACE_PROTEIN.value]
    raw["measurement_type"] = "Bulk RNA-seq only"
    with pytest.raises(ValueError, match="Surface CD19 protein"):
        validate_record(raw, allow_synthetic=True)

    raw_ok = copy.deepcopy(raw)
    raw_ok["measurement_type"] = "10x Genomics scRNA-seq + CITE-seq (ADT surface protein)"
    rec = validate_record(raw_ok, allow_synthetic=True)
    assert MeasurementCategory.CD19_SURFACE_PROTEIN in rec.measurement_categories


def test_duplicate_accession_detection():
    r1 = make_synthetic_record("SYNTH_001")
    r2 = make_synthetic_record("synth_001")
    r3 = make_synthetic_record("SYNTH_002")

    dups = detect_duplicate_accessions([r1, r2, r3])
    assert dups == ["SYNTH_001"]

    valid, errors = validate_registry_records([r1, r2, r3], allow_synthetic=True)
    assert len(valid) == 2
    assert len(errors) == 1
    assert "Duplicate accession" in errors[0]
