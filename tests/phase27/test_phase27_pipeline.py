"""Automated unit, safeguard, and provenance tests for Phase 27 pipeline."""

from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

from src.pipeline.phase27.common import DEFAULT_PATHS, TARGET_ANTIGENS
from src.pipeline.phase27.stage_c_pathways import _offline_ora_fisher
from src.pipeline.phase27.stage_d_chembl_discovery import _classify_assay_quality
from src.validation.phase27.validators import (
    validate_and_ingest_cellgemma_bundle,
    validate_stage_a_outputs,
    validate_stage_b_outputs,
    validate_stage_c_outputs,
    validate_stage_d_outputs,
)

ROOT = Path(__file__).resolve().parents[2]
EMOJI_RE = re.compile("[\U0001F300-\U0001FAFF\U00002600-\U000027BF]+")


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def test_phase27_stage_a_real_outputs_and_validator() -> None:
    paths = DEFAULT_PATHS
    counts = pd.read_parquet(paths.processed_dir / "gse214319_raw_counts.parquet")
    counts.index = counts.index.astype(str)
    meta = pd.read_csv(paths.processed_dir / "gse214319_sample_metadata.csv")
    gmap = pd.read_csv(paths.processed_dir / "gse214319_gene_mapping.csv", dtype={"entrez_id": str})

    v = validate_stage_a_outputs(counts, meta, gmap)
    assert v["valid"] is True
    assert v["n_b_all_cell_lines_matched"] == 12
    assert v["n_samples_in_geo_soft"] == 21
    assert v["n_samples_matched"] == 18
    assert sorted(v["missing_from_ncbi_counts"]) == ["GSM6604084", "GSM6604087", "GSM6604090"]
    assert set(TARGET_ANTIGENS) == set(v["target_antigens_present"])

    sa = json.loads((paths.reports_dir / "stage_a_summary.json").read_text(encoding="utf-8"))
    assert sa["vst_min_spearman_rho"] > 0.85


def test_phase27_stage_b_real_outputs_separate_lines_and_uncertainty() -> None:
    paths = DEFAULT_PATHS
    de_by_line = {}
    for line in ("NALM6", "REH-WT", "REH-GCR"):
        p = paths.reports_dir / f"stage_b_gse214319_{line.lower().replace('-', '_')}_deseq2_full.csv"
        df = pd.read_csv(p)
        assert set(df["cell_line"]) == {line}
        assert set(df["surface_protein_status"]) == {"NOT_MEASURED"}
        de_by_line[line] = df
    ant = pd.read_csv(paths.reports_dir / "stage_b_gse214319_target_antigens_deseq2.csv")
    v = validate_stage_b_outputs(de_by_line, ant)
    assert v["valid"] is True
    assert len(ant) == 15
    assert "ci95_low_t_df2" in ant.columns and "ci95_high_t_df2" in ant.columns
    sens = pd.read_csv(paths.reports_dir / "stage_b_gse214319_sensitivity.csv")
    assert len(sens) == 9


def test_phase27_stage_c_non_pseudoreplication_and_ora_unit() -> None:
    paths = DEFAULT_PATHS
    n_sum = pd.read_csv(paths.reports_dir / "stage_c_nalm6_cropseq_17targets_summary.csv")
    pw = pd.read_csv(paths.reports_dir / "stage_c_pathway_enrichment_combined.csv")
    rob = pd.read_csv(paths.reports_dir / "stage_c_pathway_robustness.csv")
    v = validate_stage_c_outputs(n_sum, pw, rob)
    assert v["valid"] is True
    assert (n_sum["n_biological_replicates"] == 1).all()
    assert (n_sum["nk_coculture_cells_included"] == 0).all()

    # Deterministic unit check for Fisher ORA
    bg = {f"G{i}" for i in range(100)}
    gs = {"TestPath": ["G0", "G1", "G2", "G3", "G4", "G5"]}
    ora = _offline_ora_fisher(["G0", "G1", "G2", "G3", "G90"], gs, bg, min_overlap=3, min_set_size=5)
    assert not ora.empty
    assert ora.iloc[0]["pathway_name"] == "TestPath"
    assert ora.iloc[0]["p_value"] < 0.001


def test_phase27_stage_d_dynamic_no_hardcoded_compounds() -> None:
    src_txt = (ROOT / "src/pipeline/phase27/stage_d_chembl_discovery.py").read_text(encoding="utf-8")
    assert re.search(r"CHEMBL\d+", src_txt) is None, "Hardcoded ChEMBL compound ID found in Stage D!"
    assert _classify_assay_quality("SINGLE PROTEIN", "Homo sapiens", "=", 7.5, "B") == "HIGH_CONFIDENCE_SINGLE_PROTEIN_EXACT"
    assert _classify_assay_quality("PROTEIN COMPLEX", "Homo sapiens", ">", float("nan"), "F") == "LOW_CONFIDENCE_OR_NON_EXACT"

    paths = DEFAULT_PATHS
    tgt = pd.read_csv(paths.reports_dir / "stage_d_chembl_targets.csv")
    act = pd.read_csv(paths.reports_dir / "stage_d_chembl_bioactivities.csv") if (paths.reports_dir / "stage_d_chembl_bioactivities.csv").stat().st_size > 2 else pd.DataFrame()
    v = validate_stage_d_outputs(tgt, act)
    assert v["valid"] is True
    sd = json.loads((paths.reports_dir / "stage_d_summary.json").read_text(encoding="utf-8"))
    assert sd["hardcoded_compound_ids_used"] is False


def test_phase27_stage_e_cellgemma_fail_closed_and_ceiling(tmp_path: Path) -> None:
    # None -> NOT_EXECUTED
    cg_none = validate_and_ingest_cellgemma_bundle(None)
    assert cg_none["status"] == "NOT_EXECUTED"
    assert cg_none["predictions_loaded"] == 0
    assert cg_none["b_all_decoder_matched"] is False

    # Bad revision / NaN logits -> rejected
    bad_file = tmp_path / "bad_cg.jsonl"
    bad_file.write_text(json.dumps({"model_revision": "WRONG", "logits_nan_count": 0, "logits_inf_count": 0, "parsed_up_count": 1, "parsed_down_count": 1}) + "\n", encoding="utf-8")
    cg_bad = validate_and_ingest_cellgemma_bundle(bad_file)
    assert cg_bad["status"] == "REJECTED_INVALID_OUTPUT"
    assert cg_bad["predictions_loaded"] == 0

    # Real Stage E ranking invariants
    paths = DEFAULT_PATHS
    rank = pd.read_csv(paths.reports_dir / "stage_e_compound_antigen_rankings.csv")
    assert not rank.empty
    assert (rank["priority_score_0_to_0_70"] <= 0.70).all()
    assert (rank["priority_score_0_to_0_70"] >= 0.0).all()
    assert (rank["confidence_category"] != "HIGH").all()
    assert (rank["cellgemma_score"] == 0.0).all()
    assert (rank["cellgemma_status"] == "NOT_EXECUTED").all()
    assert (rank["surface_protein_status"] == "NOT_MEASURED_POST_TREATMENT").all()

    se_src = (ROOT / "src/pipeline/phase27/stage_e_integration.py").read_text(encoding="utf-8")
    assert re.search(r"CHEMBL\d+", se_src) is None, "Hardcoded ChEMBL ID found in Stage E!"


def test_phase27_manifest_hashes_figures_and_no_emojis() -> None:
    paths = DEFAULT_PATHS
    manifest = json.loads((paths.reports_dir / "phase27_provenance_manifest.json").read_text(encoding="utf-8"))
    assert manifest["phases_0_to_26_modified"] is False
    assert manifest["hardcoded_compound_ids_or_rankings"] is False
    assert manifest["budget_inr"] == 0
    assert manifest["cellgemma_status"] == "NOT_EXECUTED"

    for item in manifest["outputs"]:
        fp = ROOT / item["path"]
        assert fp.exists(), f"Missing output {item['path']}"
        assert fp.stat().st_size == item["bytes"], f"Size mismatch {item['path']}"
        assert _sha256(fp) == item["sha256"], f"SHA-256 mismatch {item['path']}"

    figs = list(paths.figures_dir.glob("*.png"))
    assert len(figs) == 6
    report_txt = (paths.reports_dir / "PHASE27_SCIENTIFIC_REPORT.md").read_text(encoding="utf-8")
    assert EMOJI_RE.search(report_txt) is None
    assert "NOT_EXECUTED" in report_txt
