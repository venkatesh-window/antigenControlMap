"""Automated tests for Phase 2 acquisition, preprocessing, QC, and antigen-state construction.

All biological values and sample tables below are strictly isolated synthetic fixtures
confined to pytest tmp_path directories and labeled synthetic.
"""

from __future__ import annotations

import hashlib
from pathlib import Path
from unittest.mock import MagicMock

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from config.settings import AppSettings
from src.data.download_manager import DownloadManager
from src.preprocessing.antigen_state_builder import (
    build_antigen_states_for_bulk_dataset,
    classify_antigen_states_from_series,
)
from src.preprocessing.expression_loader import (
    load_dense_counts_to_anndata,
    load_tabular_matrix,
)
from src.preprocessing.expression_normalizer import (
    compute_pseudobulk_from_anndata,
    normalize_adt_clr,
    normalize_bulk_counts,
    normalize_single_cell_anndata,
)
from src.preprocessing.gene_identifier_mapper import (
    aggregate_duplicate_genes,
    clean_gene_identifier,
    map_gene_index,
)
from src.preprocessing.metadata_processor import (
    build_depmap_hematologic_metadata,
    parse_gse191007_sample_labels,
)
from src.preprocessing.quality_control import (
    qc_bulk_expression,
    qc_proteomics_matrix,
    qc_single_cell_anndata,
)


def _make_test_settings(tmp_path: Path) -> AppSettings:
    root = tmp_path / "synthetic_test_repo"
    for sub in ("data/raw", "data/processed", "data/registry", "reports", "docs"):
        (root / sub).mkdir(parents=True, exist_ok=True)
    return AppSettings(
        project_root=root,
        config_path=root / "config" / "project_config.yaml",
        raw_data_dir=root / "data" / "raw",
        processed_data_dir=root / "data" / "processed",
        registry_dir=root / "data" / "registry",
        reports_dir=root / "reports",
        docs_dir=root / "docs",
        ncbi_email="test@example.org",
        ncbi_tool="synthetic_test_suite",
        ncbi_api_key=None,
        request_timeout_seconds=10,
        ncbi_rate_limit_seconds=0.4,
        registry_csv_path=root / "data" / "registry" / "dataset_registry.csv",
        registry_json_path=root / "data" / "registry" / "dataset_registry.json",
        registry_summary_path=root / "data" / "registry" / "dataset_summary.md",
    )


def test_download_manager_caching_checksum_and_html_gate(tmp_path: Path):
    settings = _make_test_settings(tmp_path)
    payload = b"gene,sample1\nCD19,100\n"
    expected_sha256 = hashlib.sha256(payload).hexdigest()
    expected_md5 = hashlib.md5(payload).hexdigest()

    fake_session = MagicMock()
    head_resp = MagicMock()
    head_resp.ok = True
    head_resp.headers = {"Content-Length": str(len(payload))}
    fake_session.head.return_value = head_resp

    get_resp = MagicMock()
    get_resp.status_code = 200
    get_resp.headers = {"Content-Length": str(len(payload)), "Content-Type": "text/csv"}
    get_resp.iter_content.return_value = [payload]
    get_resp.__enter__.return_value = get_resp
    get_resp.__exit__.return_value = False
    fake_session.get.return_value = get_resp

    dm = DownloadManager(settings=settings, max_file_size_mb=5.0, max_retries=2, session=fake_session)
    dest = settings.raw_data_dir / "synthetic_matrix.csv"

    rec1 = dm.download_file(
        dataset_accession="SYNTH_TEST_01",
        url="https://example.org/synthetic.csv",
        destination=dest,
        expected_sha256=expected_sha256,
        expected_md5=expected_md5,
        notes="synthetic test payload",
    )
    assert rec1.status == "downloaded"
    assert rec1.sha256 == expected_sha256
    assert dest.read_bytes() == payload

    # Second call returns cached without hitting HTTP GET again
    fake_session.get.reset_mock()
    rec2 = dm.download_file(
        dataset_accession="SYNTH_TEST_01",
        url="https://example.org/synthetic.csv",
        destination=dest,
        expected_sha256=expected_sha256,
    )
    assert rec2.status == "cached"
    fake_session.get.assert_not_called()

    # HTML human-verification gate masquerading as CSV must fail cleanly
    html_resp = MagicMock()
    html_resp.status_code = 200
    html_resp.headers = {"Content-Type": "text/html; charset=utf-8"}
    html_resp.iter_content.return_value = [b"<!DOCTYPE html><html>Verify human</html>"]
    html_resp.__enter__.return_value = html_resp
    html_resp.__exit__.return_value = False
    fake_session.get.return_value = html_resp

    blocked_dest = settings.raw_data_dir / "blocked.csv"
    rec_html = dm.download_file(
        dataset_accession="SYNTH_TEST_HTML",
        url="https://example.org/gated.csv",
        destination=blocked_dest,
    )
    assert rec_html.status == "failed"
    assert not blocked_dest.exists()


def test_gene_identifier_mapping_and_duplicate_aggregation():
    assert clean_gene_identifier("CD19 (930)") == "CD19"
    assert clean_gene_identifier("cfim25") == "NUDT21"
    assert clean_gene_identifier("ENSG00000177455.14") == "ENSG00000177455"

    mapped, stats = map_gene_index(
        ["CD20", "CD19 (930)", "ENSG00000177455.12"],
        ensembl_to_symbol={"ENSG00000177455": "CD19"},
    )
    assert mapped == ["MS4A1", "CD19", "CD19"]
    assert stats["duplicate_symbol_count"] == 1
    assert stats["ensembl_mapped_count"] == 1

    # Duplicate aggregation must preserve NaN when values are missing rather than imputing zero
    df = pd.DataFrame(
        {"s1": [10.0, np.nan], "s2": [2.0, 6.0]},
        index=["CD19", "CD19"],
    )
    agg = aggregate_duplicate_genes(df, axis=0, policy="mean")
    assert agg.loc["CD19", "s1"] == pytest.approx(10.0)
    assert agg.loc["CD19", "s2"] == pytest.approx(4.0)


def test_file_loading_and_nan_preservation(tmp_path: Path):
    csv_path = tmp_path / "synthetic_counts.csv"
    csv_path.write_text("gene,s1,s2\nCD19,100,\nPAX5,50,80\n", encoding="utf-8")
    loaded = load_tabular_matrix(csv_path, index_col=0)
    assert pd.isna(loaded.loc["CD19", "s2"])

    # Dense single-cell count loader must refuse silent NaN -> 0 coercion
    with pytest.raises(ValueError, match="missing"):
        load_dense_counts_to_anndata(csv_path, genes_as_rows=True, sep=",")


def test_bulk_sc_and_adt_normalization_preserves_assays_and_nans():
    # Bulk RNA-seq preserves raw counts + NaN
    raw = pd.DataFrame(
        {"s1": [100.0, 300.0, np.nan], "s2": [200.0, 200.0, 400.0]},
        index=["CD19", "PAX5", "CD22"],
    )
    norm, prov = normalize_bulk_counts(raw)
    assert pd.isna(norm.loc["CD22", "s1"])
    assert norm.loc["CD19", "s1"] == pytest.approx(np.log2(250_000.0 + 1.0))
    assert prov["raw_counts_preserved"] is True

    # Single-cell AnnData + pseudobulk preserves donor groups and raw_counts layer
    rng = np.random.default_rng(7)
    X = rng.integers(1, 20, size=(30, 120)).astype("float32")
    var_names = ["CD19", "PAX5", "MT-CO1"] + [f"SYNTH_GENE_{i}" for i in range(117)]
    adata = ad.AnnData(X=X)
    adata.var_names = var_names
    adata.obs["donor_id"] = ["Donor_A"] * 15 + ["Donor_B"] * 15
    adata.layers["raw_counts"] = adata.X.copy()

    adata_qc, qc = qc_single_cell_anndata(adata, dataset_accession="SYNTH_SC", min_genes_per_cell=10, min_cells_per_gene=1)
    assert qc["qc_passed"] is True
    adata_norm, _ = normalize_single_cell_anndata(adata_qc)
    assert "raw_counts" in adata_norm.layers

    raw_pb, norm_pb, pb_meta, _ = compute_pseudobulk_from_anndata(adata_norm, group_col="donor_id", min_cells_per_group=10)
    assert list(raw_pb.columns) == ["Donor_A", "Donor_B"]
    assert list(pb_meta["n_cells"]) == [15, 15]
    assert "CD19" in norm_pb.index

    # ADT CLR normalization stays separate
    adt = pd.DataFrame({"CD19|pAbO": [10.0, 50.0], "CD22|pAbO": [10.0, 10.0]}, index=["c1", "c2"])
    adt_clr, _ = normalize_adt_clr(adt)
    assert adt_clr.loc["c1", "CD19|pAbO"] == pytest.approx(0.0)


def test_metadata_qc_and_antigen_state_construction(tmp_path: Path):
    meta_191 = parse_gse191007_sample_labels(["NALM6_ROSA_rep1", "NALM6_NUDT21_rep1", "Reh_ZNF143_rep2"])
    assert list(meta_191["perturbation_target"]) == ["ROSA26 (control)", "NUDT21", "ZNF143"]
    assert list(meta_191["cancer_type"]) == ["BCP-ALL", "BCP-ALL", "BCP-ALL"]

    model_df = pd.DataFrame(
        {
            "ModelID": ["ACH-0001", "ACH-0002"],
            "CellLineName": ["NALM6", "A549"],
            "OncotreeLineage": ["Lymphoid", "Lung"],
            "OncotreePrimaryDisease": ["B-Lymphoblastic Leukemia/Lymphoma", "Non-Small Cell Lung Cancer"],
        }
    )
    dm_meta = build_depmap_hematologic_metadata(model_df)
    assert bool(dm_meta.loc[0, "is_b_all_or_b_lymphoma"]) is True
    assert bool(dm_meta.loc[1, "is_lymphoid_lineage"]) is False

    # Antigen state labeling preserves missing_measurement and separates total/surface QC
    s = pd.Series([1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, np.nan])
    labels, info = classify_antigen_states_from_series(s)
    assert labels.iloc[0] == "antigen_low"
    assert labels.iloc[7] == "antigen_high"
    assert labels.iloc[8] == "missing_measurement"
    assert info["n_valid"] == 8

    # Proteomics QC & Bulk QC
    prot_qc = qc_proteomics_matrix(
        pd.DataFrame({"S1": [1.2, np.nan], "S2": [0.9, 1.5]}, index=["CD19", "CD22"]),
        dataset_accession="SYNTH_PROT",
        protein_modality="cell_surface",
    )
    assert prot_qc["cd19_present"] is True
    assert prot_qc["missing_fraction"] == pytest.approx(0.25)

    bulk_df = pd.DataFrame(
        {f"s{i}": [float(i)] * 120 for i in range(1, 5)},
        index=["CD19"] + [f"SYNTH_G_{k}" for k in range(119)],
    )
    bulk_qc = qc_bulk_expression(bulk_df, dataset_accession="SYNTH_BULK", min_detected_genes_per_sample=50)
    assert bulk_qc["qc_passed"] is True

    pq = tmp_path / "expr.parquet"
    mc = tmp_path / "meta.csv"
    bulk_df.to_parquet(pq)
    pd.DataFrame({"sample_id": list(bulk_df.columns), "cancer_type": ["B-ALL"] * 4}).to_csv(mc, index=False)
    states_df, _ = build_antigen_states_for_bulk_dataset(
        accession="SYNTH_BULK",
        expr_parquet=pq,
        metadata_csv=mc,
        measurement_unit="synthetic_log2cpm",
    )
    assert "CD19_expr" in states_df.columns
    assert set(states_df["cd19_state"]) == {"antigen_low", "antigen_high"}
