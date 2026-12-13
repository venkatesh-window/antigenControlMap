"""Isolated synthetic tests for Phase 5 B-ALL validation, 20-gene HPA safety, Wet-Lab protocol, & UI."""

from __future__ import annotations

import gzip
import tarfile
from pathlib import Path
import zipfile

import numpy as np
import pandas as pd
import pytest

from config.settings import PROJECT_ROOT, AppSettings
from src.safety.hpa_expansion import HPA_20_GENES, build_expanded_hpa_safety_evidence
from src.validation.b_all_validation import run_b_all_independent_validation
from src.validation.wetlab_protocol import generate_wetlab_validation_protocol


def _make_val_settings(tmp_path: Path) -> AppSettings:
    for d in (
        "config",
        "docs",
        "data/raw/hpa",
        "data/raw/geo/phase5",
        "data/processed/protein/HPA_ANTIGEN_PANEL_P5",
        "data/processed/validation_phase5",
        "data/registry",
        "reports/phase5/figures",
    ):
        (tmp_path / d).mkdir(parents=True, exist_ok=True)
    return AppSettings(
        project_root=tmp_path,
        config_path=tmp_path / "config" / "project_config.yaml",
        raw_data_dir=tmp_path / "data" / "raw",
        processed_data_dir=tmp_path / "data" / "processed",
        registry_dir=tmp_path / "data" / "registry",
        reports_dir=tmp_path / "reports",
        docs_dir=tmp_path / "docs",
        ncbi_email="synthetic@example.org",
        ncbi_tool="synthetic_val",
        ncbi_api_key=None,
        request_timeout_seconds=10,
        ncbi_rate_limit_seconds=0.4,
        registry_csv_path=tmp_path / "data" / "registry" / "dataset_registry.csv",
        registry_json_path=tmp_path / "data" / "registry" / "dataset_registry.json",
        registry_summary_path=tmp_path / "data" / "registry" / "dataset_summary.md",
    )


def test_hpa_20gene_expansion_missing_ihc_preserved(tmp_path: Path):
    cfg = _make_val_settings(tmp_path)
    hpa_raw = cfg.raw_data_dir / "hpa"

    tis_df = pd.DataFrame(
        [
            {"Gene": HPA_20_GENES["PAX5"], "Gene name": "PAX5", "Tissue": "liver", "nTPM": 0.1},
            {"Gene": HPA_20_GENES["PAX5"], "Gene name": "PAX5", "Tissue": "lymph node", "nTPM": 65.0},
            {"Gene": HPA_20_GENES["BTK"], "Gene name": "BTK", "Tissue": "lung", "nTPM": 18.0},
            {"Gene": HPA_20_GENES["RHOA"], "Gene name": "RHOA", "Tissue": "heart", "nTPM": 90.0},
        ]
    )
    imm_df = pd.DataFrame(
        [
            {"Gene": HPA_20_GENES["PAX5"], "Gene name": "PAX5", "Immune cell": "memory B-cell", "nTPM": 120.0},
            {"Gene": HPA_20_GENES["PAX5"], "Gene name": "PAX5", "Immune cell": "naive CD4 T-cell", "nTPM": 0.2},
            {"Gene": HPA_20_GENES["IKZF1"], "Gene name": "IKZF1", "Immune cell": "NK-cell", "nTPM": 85.0},
        ]
    )
    # Intentionally omit IKZF1 from IHC table -> verifies missing IHC is never converted into negative staining or 0!
    ihc_df = pd.DataFrame(
        [
            {"Gene": HPA_20_GENES["BTK"], "Gene name": "BTK", "Tissue": "spleen", "Level": "High"},
        ]
    )
    for name, df in (("rna_tissue_consensus.tsv", tis_df), ("rna_immune_cell.tsv", imm_df), ("normal_ihc_data.tsv", ihc_df)):
        with zipfile.ZipFile(hpa_raw / f"{name}.zip", "w") as zf:
            zf.writestr(name, df.to_csv(sep="\t", index=False))

    res = build_expanded_hpa_safety_evidence(settings=cfg, allow_download=False)
    edf = res["expanded_df"].set_index("gene_symbol")
    assert len(edf) == 20
    assert int(edf.loc["IKZF1", "hpa_ihc_records_count"]) == 0
    assert "MISSING_IHC_DATA" in str(edf.loc["IKZF1", "computational_safety_warnings"])
    assert pd.isna(edf.loc["IKZF1", "hpa_ihc_non_lymphoid_high_med"])
    assert "EXPRESSED_IN_T_NK_CELLS" in str(edf.loc["IKZF1", "computational_safety_warnings"])


def test_b_all_validation_separates_non_ball_comparators_and_generates_wetlab_doc(tmp_path: Path):
    cfg = _make_val_settings(tmp_path)
    raw = cfg.raw_data_dir / "geo" / "phase5"

    # Synthetic GPL570.annot.gz mapping probe P_CD19 -> CD19
    with gzip.open(raw / "GPL570.annot.gz", "wt", encoding="utf-8") as fh:
        fh.write("!platform_table_begin\nID\tGene title\tGene symbol\nP_CD19\tCD19 molecule\tCD19\nP_CD22\tCD22\tCD22\n!platform_table_end\n")

    # Synthetic GSE78234 matrix with 2 B-ALL Control + 2 B-ALL Panobinostat + 2 Jurkat T-ALL
    with gzip.open(raw / "GSE78234_series_matrix.txt.gz", "wt", encoding="utf-8") as fh:
        fh.write('!Sample_geo_accession\t"GSM1"\t"GSM2"\t"GSM3"\t"GSM4"\t"GSM5"\t"GSM6"\n')
        fh.write('!Sample_source_name_ch1\t"SEM cell line"\t"SEM cell line"\t"KOPN8 cell line"\t"KOPN8 cell line"\t"Jurkat cell line"\t"Jurkat cell line"\n')
        fh.write('!Sample_characteristics_ch1\t"treatment: Control"\t"treatment: LBH589"\t"treatment: Control"\t"treatment: LBH589"\t"treatment: Control"\t"treatment: LBH589"\n')
        fh.write("!series_matrix_table_begin\n")
        fh.write('"ID_REF"\t"GSM1"\t"GSM2"\t"GSM3"\t"GSM4"\t"GSM5"\t"GSM6"\n')
        fh.write('"P_CD19"\t8.0\t6.0\t8.2\t6.2\t1.0\t1.1\n')
        fh.write('"P_CD22"\t7.5\t7.6\t7.4\t7.5\t1.0\t1.0\n')
        fh.write("!series_matrix_table_end\n")

    res = run_b_all_independent_validation(settings=cfg, allow_download=False)
    vdf = res["validation_df"]
    ball_cd19 = vdf[(vdf["contrast"] == "Panobinostat_5nM_vs_Control_BALL") & (vdf["gene_symbol"] == "CD19")].iloc[0]
    assert bool(ball_cd19["is_b_all_context"]) is True
    # Mean treated (6.1) - Mean ctrl (8.1) = -2.0 (excludes Jurkat 1.0!)
    assert ball_cd19["log2_fc_a_vs_b"] == pytest.approx(-2.0)

    wet = generate_wetlab_validation_protocol(settings=cfg)
    assert Path(wet["report_md"]).exists()


def test_phase5_streamlit_pages_and_zero_emoji_rule():
    from streamlit.testing.v1 import AppTest

    pages = [
        "app.py",
        "dashboard/pages/phase5_overview_page.py",
        "dashboard/pages/phase5_runtime_page.py",
        "dashboard/pages/phase5_cellgemma_results_page.py",
        "dashboard/pages/phase5_decoder_compat_page.py",
        "dashboard/pages/phase5_b_all_validation_page.py",
        "dashboard/pages/phase5_hpa_safety_page.py",
        "dashboard/pages/phase5_copy_number_page.py",
        "dashboard/pages/phase5_drug_refinement_page.py",
        "dashboard/pages/phase5_six_pillar_page.py",
        "dashboard/pages/phase5_wetlab_protocol_page.py",
        "dashboard/pages/phase5_reproducibility_page.py",
    ]
    for p in pages:
        at = AppTest.from_file(str(PROJECT_ROOT / p), default_timeout=20)
        at.run()
        assert not at.exception, f"Unhandled Streamlit error in {p}: {at.exception}"

    targets = (
        list((PROJECT_ROOT / "src" / "genetics").rglob("*.py"))
        + list((PROJECT_ROOT / "src" / "safety").rglob("*.py"))
        + list((PROJECT_ROOT / "src" / "validation").rglob("*.py"))
        + list((PROJECT_ROOT / "dashboard" / "pages").rglob("phase5*.py"))
        + [
            PROJECT_ROOT / "docs" / "phase5_methodology.md",
            PROJECT_ROOT / "docs" / "phase5_execution_guide.md",
            PROJECT_ROOT / "docs" / "phase5_validation_protocol.md",
        ]
    )
    for f in targets:
        txt = f.read_text(encoding="utf-8")
        bad = [ch for ch in txt if 0x1F300 <= ord(ch) <= 0x1FAFF]
        assert not bad, f"Unexpected emoji {bad!r} in {f}"
