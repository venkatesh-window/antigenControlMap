"""Tests for DatasetRegistry exports, summary stats, discovery parsers, and deduplication."""

from __future__ import annotations

from pathlib import Path
from unittest.mock import MagicMock

import pandas as pd
import pytest

from config.settings import PROJECT_ROOT, get_settings
from src.data.dataset_discovery import (
    DiscoveryError,
    fetch_depmap_file_catalog,
    fetch_figshare_article,
    fetch_geo_series_metadata,
    fetch_hpa_gene_metadata,
    fetch_pride_project,
    parse_geo_soft_header,
    parse_ncbi_gds_esummary_xml,
)
from src.data.dataset_registry import DatasetRegistry, save_registry_artifacts
from src.visualization.registry_views import (
    build_measurement_distinction_table,
    build_pillar_matrix_table,
    build_registry_overview_table,
    get_best_datasets_per_pillar,
)
from tests.test_metadata_validator import make_synthetic_record


def test_registry_deduplication_and_idempotent_upsert():
    registry = DatasetRegistry(allow_synthetic=True)
    r1 = make_synthetic_record("SYNTH_A")
    r2 = make_synthetic_record("synth_a")
    r3 = make_synthetic_record("SYNTH_B")

    res1 = registry.upsert_many([r1, r3], overwrite_existing=True)
    assert res1 == {"added": 2, "updated": 0, "skipped": 0, "errors": []}
    assert len(registry) == 2

    res2 = registry.upsert_many([r2], overwrite_existing=False)
    assert res2 == {"added": 0, "updated": 0, "skipped": 1, "errors": []}
    assert len(registry) == 2

    res3 = registry.upsert_many([r2], overwrite_existing=True)
    assert res3 == {"added": 0, "updated": 1, "skipped": 0, "errors": []}
    assert len(registry) == 2


def test_registry_csv_json_and_summary_export(tmp_path: Path):
    registry = DatasetRegistry(allow_synthetic=True)
    r1 = make_synthetic_record("SYNTH_01")
    r2 = make_synthetic_record("SYNTH_02")
    r2["overall_suitability"] = "HIGH"
    r2["sample_count"] = 12
    registry.upsert_many([r1, r2])

    csv_path = tmp_path / "dataset_registry.csv"
    json_path = tmp_path / "dataset_registry.json"
    summary_path = tmp_path / "dataset_summary.md"

    save_registry_artifacts(registry, csv_path, json_path, summary_path)

    assert csv_path.exists()
    assert json_path.exists()
    assert summary_path.exists()

    df = pd.read_csv(csv_path)
    assert len(df) == 2
    assert "pillar_1_suitability" in df.columns
    assert "pillar_6_suitability" in df.columns
    assert set(df["accession"]) == {"SYNTH_01", "SYNTH_02"}

    reloaded = DatasetRegistry.load_from_json(json_path, allow_synthetic=True)
    assert len(reloaded) == 2

    stats = reloaded.compute_summary_stats()
    assert stats["total_records"] == 2
    assert stats["suitability_counts"]["HIGH"] == 1
    assert stats["suitability_counts"]["MEDIUM"] == 1
    assert stats["sum_of_reported_sample_counts"] == 16

    md_text = summary_path.read_text(encoding="utf-8")
    assert "Total Verified/Cataloged Datasets:** 2" in md_text
    assert "SYNTH_01" in md_text
    assert "SYNTH_02" in md_text


def test_real_mode_registry_rejects_synthetic_fixtures(tmp_path: Path):
    reg = DatasetRegistry(allow_synthetic=False)
    with pytest.raises(ValueError, match="forbidden"):
        reg.add_or_update(make_synthetic_record("SYNTH_BAD"))


def test_parse_geo_soft_header_and_esummary_xml():
    soft_sample = """^SERIES = GSE999999
!Series_title = Synthetic GEO header parse test
!Series_summary = Testing SOFT metadata extraction.
!Series_overall_design = Control vs treated synthetic design.
!Series_type = Expression profiling by high throughput sequencing
!Series_pubmed_id = 12345678
!Series_platform_id = GPL24676
!Series_sample_id = GSM1
!Series_sample_id = GSM2
!Series_sample_id = GSM3
"""
    parsed = parse_geo_soft_header(soft_sample)
    assert parsed["accession"] == "GSE999999"
    assert parsed["sample_count"] == 3
    assert parsed["pubmed_ids"] == ["12345678"]
    assert parsed["platform_ids"] == ["GPL24676"]

    xml_sample = """<?xml version="1.0" encoding="UTF-8" ?>
<eSummaryResult>
  <DocSum>
    <Id>200999999</Id>
    <Item Name="Accession" Type="String">GSE999999</Item>
    <Item Name="title" Type="String">Synthetic XML Test</Item>
    <Item Name="taxon" Type="String">Homo sapiens</Item>
    <Item Name="n_samples" Type="Integer">14</Item>
    <Item Name="PubMedIds" Type="List">
      <Item Name="PubMedId" Type="String">33333333</Item>
    </Item>
  </DocSum>
</eSummaryResult>"""
    xml_rows = parse_ncbi_gds_esummary_xml(xml_sample)
    assert len(xml_rows) == 1
    assert xml_rows[0]["Accession"] == "GSE999999"
    assert xml_rows[0]["n_samples"] == 14
    assert xml_rows[0]["pubmed_ids"] == ["33333333"]


def test_discovery_input_validation_and_mocked_http():
    with pytest.raises(ValueError, match="Invalid GEO Series accession"):
        fetch_geo_series_metadata("NOT_A_GEO_ID")

    with pytest.raises(ValueError, match="Invalid Ensembl gene ID"):
        fetch_hpa_gene_metadata("CD19")

    mock_session = MagicMock()
    mock_resp = MagicMock()
    mock_resp.status_code = 200
    mock_resp.json.return_value = {
        "Gene": "CD19",
        "Subcellular location": ["Plasma membrane"],
        "Reliability (IH)": "Enhanced",
        "RNA tissue specificity": "Tissue enriched (lymphoid tissue)",
        "Antibody": ["CAB000037"],
    }
    mock_session.request.return_value = mock_resp
    hpa = fetch_hpa_gene_metadata("ENSG00000177455", session=mock_session)
    assert hpa["gene"] == "CD19"
    assert hpa["reliability_ih"] == "Enhanced"

    with pytest.raises(ValueError, match="Invalid PRIDE accession"):
        fetch_pride_project("BAD_PXD")
    with pytest.raises(ValueError, match="Invalid Figshare article ID"):
        fetch_figshare_article("abc")

    gate_session = MagicMock()
    gate_resp = MagicMock()
    gate_resp.status_code = 200
    gate_resp.text = "<!DOCTYPE html><html><head><title>DepMap - Verification</title></head></html>"
    gate_session.request.return_value = gate_resp
    with pytest.raises(DiscoveryError, match="HTML verification page"):
        fetch_depmap_file_catalog(session=gate_session)


def test_production_registry_files_integrity():
    settings = get_settings()
    assert settings.registry_json_path.exists()
    assert settings.registry_csv_path.exists()
    assert settings.registry_summary_path.exists()

    reg = DatasetRegistry.load_from_json(settings.registry_json_path, allow_synthetic=False)
    assert len(reg) >= 25
    assert all(not r.is_synthetic_test_fixture for r in reg.records)

    stats = reg.compute_summary_stats()
    assert stats["suitability_counts"]["HIGH"] >= 1
    assert stats["suitability_counts"]["MEDIUM"] >= 1
    assert stats["suitability_counts"]["LOW"] >= 1
    assert stats["suitability_counts"]["UNSUITABLE"] >= 1

    csv_df = pd.read_csv(settings.registry_csv_path)
    assert len(csv_df) == len(reg)
    assert csv_df["accession"].str.upper().is_unique

    overview_df = build_registry_overview_table(reg.records)
    matrix_df = build_pillar_matrix_table(reg)
    meas_df = build_measurement_distinction_table(reg)
    best_map = get_best_datasets_per_pillar(reg)

    assert len(overview_df) == len(reg)
    assert all(isinstance(val, str) for val in overview_df["Samples"])
    assert len(matrix_df) == len(reg)
    assert not meas_df.empty
    assert len(best_map) == 6


def test_streamlit_pages_render_without_exceptions():
    from streamlit.testing.v1 import AppTest

    pages = [
        "app.py",
        "dashboard/home.py",
        "dashboard/pages/dataset_discovery_page.py",
        "dashboard/pages/pillar_coverage_page.py",
        "dashboard/pages/cellgemma_compatibility_page.py",
        "dashboard/pages/limitations_and_sources_page.py",
    ]
    for page_path in pages:
        at = AppTest.from_file(str(PROJECT_ROOT / page_path), default_timeout=15)
        at.run()
        assert not at.exception, f"Unhandled Streamlit exception in {page_path}: {at.exception}"


