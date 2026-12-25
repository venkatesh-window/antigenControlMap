"""Automated tests for isolated Phase 28 read-only QC pipeline and deliverables."""

from __future__ import annotations

import hashlib
import json
import re
import zipfile
from pathlib import Path

import pandas as pd

from src.pipeline.phase28.qc_analysis import (
    DEFAULT_INPUT_ZIP,
    DEFAULT_REPORTS_DIR,
    EXPECTED_MODEL_ID,
    EXPECTED_REVISION,
    run_phase28_qc,
)

ROOT = Path(__file__).resolve().parents[2]
EMOJI_RE = re.compile("[\U0001F300-\U0001FAFF\U00002600-\U000027BF]+")


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _make_synthetic_zip(
    zip_path: Path,
    rows: list[dict],
    *,
    tamper_manifest: bool = False,
) -> Path:
    jsonl = ("\n".join(json.dumps(r) for r in rows) + "\n").encode("utf-8")
    status = json.dumps(
        {
            "status": "EXECUTED_STAGE1_ALL_17_OUT_OF_CONTEXT_DECODER",
            "load_info": {"device_placement": {"cuda_devices_used": [1], "multi_gpu_sharding_active": False}},
        }
    ).encode("utf-8")
    manifest_files = [
        {"path": "phase27_stage1_outputs.jsonl", "bytes": len(jsonl), "sha256": "0" * 64 if tamper_manifest else hashlib.sha256(jsonl).hexdigest()},
        {"path": "phase27_kaggle_run_status.json", "bytes": len(status), "sha256": hashlib.sha256(status).hexdigest()},
    ]
    manifest = json.dumps({"status": "OK", "file_count": 2, "files": manifest_files}).encode("utf-8")
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("phase27_stage1_outputs.jsonl", jsonl)
        zf.writestr("phase27_kaggle_run_status.json", status)
        zf.writestr("phase27_outputs_manifest.json", manifest)
    return zip_path


def test_phase28_synthetic_qc_edge_cases(tmp_path: Path) -> None:
    import numpy as np

    npz_p = tmp_path / "nalm6.npz"
    np.savez(npz_p, gene_names=np.array(["CD19", "PAX5", "MT-CYB", "TCL1A"]))
    tok_p = tmp_path / "tokenizer.json"
    tok_p.write_text(
        json.dumps({"added_tokens": [{"id": 1, "content": "CD19"}, {"id": 2, "content": "PAX5"}, {"id": 3, "content": "SOX9"}]}),
        encoding="utf-8",
    )
    kg_p = tmp_path / "kg.json"
    kg_p.write_text(json.dumps({"PAX5": "desc", "SOX9": "desc"}), encoding="utf-8")
    prompts_p = tmp_path / "prompts.jsonl"
    p_rows = [
        {
            "fold_index": 0,
            "library_target_symbol": "T1",
            "resolved_hgnc_symbol": "T1",
            "wrapped_prompt_sha256": "aaa",
            "source_top_k_sha256": "bbb",
            "mean_global_top_k_sha256": "ccc",
            "kg_sentence_sha256": "ddd",
        },
        {
            "fold_index": 1,
            "library_target_symbol": "T2",
            "resolved_hgnc_symbol": "T2",
            "wrapped_prompt_sha256": "eee",
            "source_top_k_sha256": "fff",
            "mean_global_top_k_sha256": "ggg",
            "kg_sentence_sha256": "hhh",
        },
    ]
    prompts_p.write_text("\n".join(json.dumps(x) for x in p_rows) + "\n", encoding="utf-8")

    # T1: truncated (512/512), dup PAX5, self-overlap TCL1A, dropped SOX9 (in tokenizer) and FAKE99 (in none), non-sign token JUNK
    # T2: clean early stop (20/512), 0 DOWN tokens
    rows = [
        {
            "fold_index": 0,
            "library_target_symbol": "T1",
            "resolved_hgnc_symbol": "T1",
            "alias_applied": False,
            "condition_used": "CROPseq_NALM6_noNK",
            "nk_coculture_cells_included": 0,
            "wrapped_prompt_sha256": "aaa",
            "source_top_k_sha256": "bbb",
            "mean_global_top_k_sha256": "ccc",
            "kg_sentence_sha256": "ddd",
            "max_new_tokens": 512,
            "generated_token_count": 512,
            "logits_checked": True,
            "logits_nan_count": 0,
            "logits_inf_count": 0,
            "parsed_up_count": 3,
            "parsed_down_count": 2,
            "parsed_up_genes": ["PAX5", "PAX5", "TCL1A"],
            "parsed_down_genes": ["MT-CYB", "TCL1A"],
            "cd19_emitted": False,
            "raw_generated_text": "+PAX5 +PAX5 +TCL1A +SOX9 +FAKE99 JUNK -MT-CYB -TCL1A",
            "elapsed_seconds": 10.0,
            "model_id": EXPECTED_MODEL_ID,
            "model_revision": EXPECTED_REVISION,
            "b_all_decoder_matched": False,
        },
        {
            "fold_index": 1,
            "library_target_symbol": "T2",
            "resolved_hgnc_symbol": "T2",
            "alias_applied": False,
            "condition_used": "CROPseq_NALM6_noNK",
            "nk_coculture_cells_included": 0,
            "wrapped_prompt_sha256": "eee",
            "source_top_k_sha256": "fff",
            "mean_global_top_k_sha256": "ggg",
            "kg_sentence_sha256": "hhh",
            "max_new_tokens": 512,
            "generated_token_count": 20,
            "logits_checked": True,
            "logits_nan_count": 0,
            "logits_inf_count": 0,
            "parsed_up_count": 1,
            "parsed_down_count": 0,
            "parsed_up_genes": ["PAX5"],
            "parsed_down_genes": [],
            "cd19_emitted": False,
            "raw_generated_text": "+PAX5",
            "elapsed_seconds": 4.0,
            "model_id": EXPECTED_MODEL_ID,
            "model_revision": EXPECTED_REVISION,
            "b_all_decoder_matched": False,
        },
    ]
    z = _make_synthetic_zip(tmp_path / "syn.zip", rows)
    out = tmp_path / "rep28"
    res = run_phase28_qc(
        input_zip=z,
        reports_dir=out,
        prompts_jsonl=prompts_p,
        nalm6_npz=npz_p,
        tokenizer_json=tok_p,
        kg_json=kg_p,
        expected_count=2,
    )
    s = res["summary"]
    assert s["potentially_truncated_count"] == 1
    assert s["zero_down_early_stop_count"] == 1
    assert s["total_duplicate_excess_up"] == 1
    assert s["within_target_overlaps"] == ["T1:TCL1A"]
    assert s["dropped_in_tokenizer_count"] == 1
    assert s["dropped_not_in_any_vocab_count"] == 1
    assert s["total_non_sign_tokens"] == 1
    assert s["reparse_mismatch_count"] == 0
    assert s["qc_tier_counts"]["PASS_WITH_QC_FLAGS"] == 2
    assert "FAIL_INTEGRITY" not in s["qc_tier_counts"]
    assert res["provenance"]["input_artifact"]["unchanged_after_analysis"] is True

    # Missing reference vocabularies must be explicitly reported, never fabricated
    out_novoc = tmp_path / "rep28_novoc"
    res_novoc = run_phase28_qc(
        input_zip=z,
        reports_dir=out_novoc,
        prompts_jsonl=prompts_p,
        nalm6_npz=None,
        tokenizer_json=None,
        kg_json=None,
        expected_count=2,
    )
    assert len(res_novoc["summary"]["vocabulary_limitations"]) == 3

    # Tampered manifest must be detected honestly (manifest_ok=False)
    z_bad = _make_synthetic_zip(tmp_path / "bad.zip", rows, tamper_manifest=True)
    res_bad = run_phase28_qc(
        input_zip=z_bad,
        reports_dir=tmp_path / "rep28_bad",
        prompts_jsonl=prompts_p,
        nalm6_npz=npz_p,
        tokenizer_json=tok_p,
        kg_json=kg_p,
        expected_count=2,
    )
    assert res_bad["summary"]["manifest_ok"] is False

    # NK leak or wrong revision must trigger FAIL_INTEGRITY and Phase 27 validator rejection
    bad_rows = [dict(rows[0], nk_coculture_cells_included=1), dict(rows[1], model_revision="deadbeef")]
    z_nk = _make_synthetic_zip(tmp_path / "nk.zip", bad_rows)
    res_nk = run_phase28_qc(
        input_zip=z_nk,
        reports_dir=tmp_path / "rep28_nk",
        prompts_jsonl=prompts_p,
        nalm6_npz=npz_p,
        tokenizer_json=tok_p,
        kg_json=kg_p,
        expected_count=2,
    )
    assert res_nk["summary"]["phase27_validator_status"] == "REJECTED_INVALID_OUTPUT"
    assert res_nk["summary"]["qc_tier_counts"]["FAIL_INTEGRITY"] == 2


def test_phase28_real_deliverables_hashes_and_boundaries() -> None:
    expected_files = (
        "phase28_qc_summary.json",
        "phase28_target_qc.csv",
        "phase28_duplicate_symbols.csv",
        "phase28_truncation_audit.csv",
        "phase28_gene_frequency.csv",
        "phase28_parsing_audit.csv",
        "phase28_provenance_report.json",
        "phase28_qc_report.md",
    )
    for fname in expected_files:
        assert (DEFAULT_REPORTS_DIR / fname).exists(), f"Missing {fname}"

    expected_figs = (
        "fig1_target_up_down_counts.png",
        "fig2_generation_limit_truncation.png",
        "fig3_duplicate_symbol_frequency.png",
        "fig4_top_recurring_up_genes.png",
        "fig5_top_recurring_down_genes.png",
        "fig6_cross_target_signature_heatmap.png",
    )
    for fg in expected_figs:
        fp = DEFAULT_REPORTS_DIR / "figures" / fg
        assert fp.exists() and fp.stat().st_size > 10_000, f"Missing/tiny figure {fg}"

    summary = json.loads((DEFAULT_REPORTS_DIR / "phase28_qc_summary.json").read_text(encoding="utf-8"))
    assert summary["n_records"] == 17
    assert summary["manifest_ok"] is True
    assert summary["zip_crc_ok"] is True
    assert summary["prompt_hashes_matched_count"] == 17
    assert summary["zero_nk_count"] == 17
    assert summary["decoder_mismatch_enforced_count"] == 17
    assert summary["finite_logits_count"] == 17
    assert summary["potentially_truncated_count"] == 11
    assert summary["reparse_mismatch_count"] == 0
    assert summary["phase27_validator_status"] == "EXECUTED_STAGE1_VERIFIED_OUT_OF_CONTEXT_DECODER"
    assert "FAIL_INTEGRITY" not in summary["qc_tier_counts"]
    assert summary["within_target_overlaps"] == ["KLF16:TCL1A", "ZC3H11A:HLA-DRA"]

    tdf = pd.read_csv(DEFAULT_REPORTS_DIR / "phase28_target_qc.csv")
    assert len(tdf) == 17
    assert (tdf["b_all_decoder_matched"] == False).all()  # noqa: E712
    assert (tdf["nk_coculture_cells_included"] == 0).all()
    assert (tdf["raw_parsed_up_count"] >= tdf["unique_up_count"]).all()
    assert (tdf["raw_parsed_down_count"] >= tdf["unique_down_count"]).all()

    prov = json.loads((DEFAULT_REPORTS_DIR / "phase28_provenance_report.json").read_text(encoding="utf-8"))
    assert prov["cellgemma_inference_rerun"] is False
    assert prov["weights_downloaded"] is False
    assert prov["phases_0_to_27_modified"] is False
    assert prov["input_artifact"]["unchanged_after_analysis"] is True
    if DEFAULT_INPUT_ZIP.exists():
        assert _sha256(DEFAULT_INPUT_ZIP) == prov["input_artifact"]["sha256_pre"]

    for item in prov["generated_artifacts"]:
        fp = ROOT / item["path"]
        assert fp.exists(), f"Missing tracked artifact: {item['path']}"
        assert fp.stat().st_size == item["bytes"], f"Size mismatch: {item['path']}"
        assert _sha256(fp) == item["sha256"], f"SHA-256 mismatch: {item['path']}"

    for fname in ("phase28_qc_report.md", "phase28_qc_summary.json", "phase28_provenance_report.json"):
        txt = (DEFAULT_REPORTS_DIR / fname).read_text(encoding="utf-8")
        assert EMOJI_RE.search(txt) is None, f"Emoji detected in {fname}"
