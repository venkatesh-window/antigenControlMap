"""Targeted tests for Phase 26 CellGemma Stage 1 prompt preparation, safeguards, and deliverables."""

from __future__ import annotations

import csv
import hashlib
import json
import re
from pathlib import Path

from src.cellgemma.input_formatter import OFFICIAL_CELLGEMMA_PREAMBLE
from src.validation.phase26_stage1_prep import (
    DEFAULT_PROMPTS_OUT,
    DEFAULT_REPORTS_DIR,
    LIBRARY_TO_HGNC_ALIAS,
    inspect_runtime_preflight,
    parse_official_residual_tokens,
    resolve_hgnc_symbol,
    run_stage1_gpu_test,
)

ROOT = Path(__file__).resolve().parents[1]
EMOJI_RE = re.compile(
    "["
    "\U0001F300-\U0001FAFF"
    "\U00002600-\U000027BF"
    "]+",
    flags=re.UNICODE,
)


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def test_phase26_prompts_nonk_only_and_official_format() -> None:
    lines = [
        json.loads(line)
        for line in DEFAULT_PROMPTS_OUT.read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]
    assert len(lines) == 17

    seen_targets: set[str] = set()
    for rec in lines:
        lib_sym = rec["library_target_symbol"]
        seen_targets.add(lib_sym)
        assert rec["condition_used"] == "CROPseq_NALM6_noNK"
        assert rec["nk_coculture_cells_included"] == 0
        assert rec["control_nt_cells"] == 1706
        assert rec["held_out_target_excluded_from_mean_global"] is True
        assert lib_sym not in rec["train_targets_used_for_mean_global"]
        assert len(rec["train_targets_used_for_mean_global"]) == 16
        assert rec["n_source_genes"] == 1000
        assert rec["n_mean_global_genes"] == 1000
        assert rec["cd19_in_source_top_k"] is False

        wp = rec["wrapped_prompt"]
        assert wp.startswith("<bos><|turn>user\n")
        assert wp.endswith("<turn|>\n<|turn>model\n")
        assert "<|think|>" not in wp
        assert OFFICIAL_CELLGEMMA_PREAMBLE in wp
        assert "\n\nGene knockdown: " in wp
        assert "\n\nSource: " in wp
        assert "\n\nMean Global prediction: " in wp
        assert "\nTarget: <turn|>" in wp
        assert hashlib.sha256(wp.encode("utf-8")).hexdigest() == rec["wrapped_prompt_sha256"]

    assert len(seen_targets) == 17
    assert resolve_hgnc_symbol("KIAA0922") == "TMEM131L"
    kiaa = next(r for r in lines if r["library_target_symbol"] == "KIAA0922")
    assert kiaa["resolved_hgnc_symbol"] == "TMEM131L"
    assert kiaa["alias_applied"] is True
    assert kiaa["kg_sentence_char_len"] == 1887
    assert LIBRARY_TO_HGNC_ALIAS == {"KIAA0922": "TMEM131L"}


def test_phase26_residual_parser_and_visibility_tables() -> None:
    raw = " -MT-CYB +CD19 -UNKNOWN_FAKE +PAX5 +CD19 -1"
    up, down = parse_official_residual_tokens(raw, {"MT-CYB", "CD19", "PAX5"})
    assert up == ["CD19", "PAX5", "CD19"]
    assert down == ["MT-CYB"]

    with (DEFAULT_REPORTS_DIR / "phase26_target_visibility.csv").open(encoding="utf-8") as fh:
        vis_rows = list(csv.DictReader(fh))
    assert len(vis_rows) == 17
    by_gene = {r["gene"]: r for r in vis_rows}
    assert by_gene["CD19"]["rank_all_21501_source"] == "1833"
    assert by_gene["CD19"]["rank_tok_matched_source"] == "1767"
    assert by_gene["CD19"]["visible_top1000_tok_source"] == "False"
    assert by_gene["CD19"]["jurkat_context_label"] == "OUT_OF_CONTEXT_T_ALL"
    visible_tok = sorted(r["gene"] for r in vis_rows if r["visible_top1000_tok_source"] == "True")
    assert visible_tok == ["CD81", "EBF1", "SRSF3"]

    with (DEFAULT_REPORTS_DIR / "phase26_nalm6_target_audit.csv").open(encoding="utf-8") as fh:
        tgt_rows = list(csv.DictReader(fh))
    assert len(tgt_rows) == 17
    assert sum(r["kg_present_verbatim"] == "True" for r in tgt_rows) == 16
    assert sum(r["kg_present_resolved"] == "True" for r in tgt_rows) == 17
    assert sum(r["tokenizer_added_resolved"] == "True" for r in tgt_rows) == 17


def test_phase26_local_cpu_refusal_guard_and_kaggle_working_check(tmp_path: Path) -> None:
    status = run_stage1_gpu_test(
        reports_dir=tmp_path,
        models_cache_dir=tmp_path / "hf_cache",
        allow_download=True,
    )
    assert status["stage1_gpu_executed"] is False
    assert status["weights_downloaded"] is False
    assert status["predictions_generated"] == 0
    assert status["fake_or_fallback_outputs_emitted"] is False
    assert status["status"] == "NOT_EXECUTED_LOCAL_NO_GPU"
    assert "NO_CUDA_GPU_AVAILABLE" in status["preflight"]["blockers"]
    assert not (tmp_path / "phase26_stage1_raw_outputs.jsonl").exists()

    pf_kw = inspect_runtime_preflight(models_cache_dir=Path("/kaggle/working/hf_models_cache"))
    assert "CACHE_DIR_INSIDE_KAGGLE_WORKING_USE_KAGGLE_TMP" in pf_kw["blockers"]


def test_phase26_provenance_hashes_boundaries_and_no_emojis() -> None:
    prov_path = DEFAULT_REPORTS_DIR / "phase26_provenance.json"
    prov = json.loads(prov_path.read_text(encoding="utf-8"))
    assert prov["execution_status"]["stage1_gpu_executed"] is False
    assert prov["execution_status"]["weights_downloaded"] is False
    assert prov["execution_status"]["predictions_generated"] == 0
    assert prov["execution_status"]["fake_or_fallback_outputs_emitted"] is False
    assert prov["committed_or_pushed"] is False
    for flag in (
        "decoder_registry_modified",
        "inference_engine_modified",
        "eligibility_gates_modified",
        "phase24_overwritten",
        "phase25_overwritten",
        "cellgemma_finetuned",
        "surface_restoration_claimed",
        "paid_resources_used",
    ):
        assert prov["boundary_flags"][flag] is False
    assert prov["boundary_flags"]["budget_inr"] == 0

    for item in prov["inputs"] + prov["outputs"]:
        p = ROOT / item["path"]
        assert p.exists(), f"Missing tracked path: {item['path']}"
        assert p.stat().st_size == item["bytes"], f"Size mismatch: {item['path']}"
        assert _sha256(p) == item["sha256"], f"SHA-256 mismatch: {item['path']}"

    for name in (
        "phase26_model_verification.md",
        "phase26_gpu_feasibility.md",
        "phase26_integration_design.md",
        "phase26_provenance.json",
    ):
        text = (DEFAULT_REPORTS_DIR / name).read_text(encoding="utf-8")
        assert EMOJI_RE.search(text) is None, f"Emoji detected in {name}"
