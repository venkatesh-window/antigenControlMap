"""Targeted tests for Phase 24 NALM6 CROP-seq RDS integrity deliverables."""

from __future__ import annotations

import hashlib
import json
import re

import pandas as pd

from config.settings import get_settings

EMOJI_RE = re.compile(r"[\U0001F300-\U0001FAFF\u2600-\u27BF]")


def test_phase24_deliverables_exist_and_checksums_match() -> None:
    rep = get_settings().reports_dir / "phase24"
    for fn in (
        "nalm6_rds_integrity_report.md",
        "nalm6_cell_qc_summary.csv",
        "nalm6_sgrna_qc_summary.csv",
        "phase24_provenance.json",
    ):
        p = rep / fn
        assert p.exists() and p.stat().st_size > 0, f"Missing Phase 24 file: {p}"
        assert not EMOJI_RE.findall(p.read_text(encoding="utf-8")), f"Emoji found in {fn}"

    prov = json.loads((rep / "phase24_provenance.json").read_text(encoding="utf-8"))
    for fn, exp_sha in prov["outputs_sha256"].items():
        got = hashlib.sha256((rep / fn).read_bytes()).hexdigest()
        assert got == exp_sha, f"SHA-256 mismatch for {fn}"


def test_phase24_counts_alignment_raw_integers_and_nonk_integrity() -> None:
    rep = get_settings().reports_dir / "phase24"
    prov = json.loads((rep / "phase24_provenance.json").read_text(encoding="utf-8"))
    cell_df = pd.read_csv(rep / "nalm6_cell_qc_summary.csv")
    sg_df = pd.read_csv(rep / "nalm6_sgrna_qc_summary.csv")

    assert prov["final_verdict"] == "USABLE_FOR_LIMITED_STAGE2_POC"
    assert prov["source_rds"]["exact_bytes"] == 909186356
    assert prov["matrix_summary"]["n_cells"] == 29307
    assert prov["matrix_summary"]["n_genes"] == 21501
    assert prov["matrix_summary"]["is_raw_integer_counts"] is True
    assert prov["matrix_summary"]["counts_n_nan"] == 0
    assert prov["matrix_summary"]["counts_n_inf"] == 0
    assert prov["matrix_summary"]["counts_n_non_integer"] == 0

    al = prov["alignment_and_integrity"]
    assert al["exact_mat_vs_meta_row_names"] is True
    assert al["exact_mat_vs_meta_barcode_col"] is True
    assert al["prefix_matches_orig_ident"] is True
    assert al["nonk_has_underscore_prefix"] is True
    assert al["dup_mat_barcodes"] == 0
    assert al["dup_meta_row_names"] == 0
    assert al["nonk_intact"] is True
    assert al["kiaa0922_hgnc_alias_tmem131l_present"] is True
    assert al["distinct_sgrnas_count"] == 57

    assert int(cell_df["n_cells"].sum()) == 29307
    assert int(cell_df["n_missing_sgrna_label"].sum()) == 0
    nonk = cell_df[cell_df["condition"] == "CROPseq_NALM6_noNK"].iloc[0]
    assert int(nonk["n_cells"]) == 13881
    assert int(nonk["prefix_underscore_valid"]) == 13881
    assert int(nonk["n_unique_target_genes_excl_ctrl"]) == 17
    assert int(nonk["n_control_nt_cells"]) == 1706

    assert sg_df[sg_df["level"] == "sgrna"]["sgrna_name"].nunique() == 57
    assert sg_df[(sg_df["level"] == "sgrna") & (sg_df["is_non_targeting_control"] == True)]["sgrna_name"].nunique() == 6  # noqa: E712


def test_phase24_lineage_and_scientific_boundaries() -> None:
    rep = get_settings().reports_dir / "phase24"
    prov = json.loads((rep / "phase24_provenance.json").read_text(encoding="utf-8"))
    mk = {(r["gene_symbol"], r["condition"]): r for r in prov["lineage_and_contamination_markers"]}

    # B-ALL identity high vs canonical myeloma SDC1/PRDM1 low in noNK
    assert mk[("CD19", "CROPseq_NALM6_noNK")]["pct_cells_nonzero"] > 70.0
    assert mk[("PAX5", "CROPseq_NALM6_noNK")]["pct_cells_nonzero"] > 80.0
    assert mk[("VPREB1", "CROPseq_NALM6_noNK")]["pct_cells_nonzero"] > 99.0
    assert mk[("DNTT", "CROPseq_NALM6_noNK")]["pct_cells_nonzero"] > 80.0
    assert mk[("SDC1", "CROPseq_NALM6_noNK")]["pct_cells_nonzero"] < 5.0
    assert mk[("PRDM1", "CROPseq_NALM6_noNK")]["pct_cells_nonzero"] < 2.0

    # Strict scientific boundaries preserved
    sb = prov["scientific_boundaries"]
    assert sb["cellgemma_trained"] is False
    assert sb["gpu_inference_run"] is False
    assert sb["decoder_registry_modified"] is False
    assert sb["inference_engine_modified"] is False
    assert sb["eligibility_gates_modified"] is False
    assert sb["source_rds_modified"] is False
    assert sb["nk_and_monoculture_mixed"] is False
    assert sb["biological_replication_claimed_from_sgrnas"] is False
