"""Tests for Phase 27 additive deliverables, audit bug-fixes, and consolidated Kaggle notebook."""

from __future__ import annotations

import hashlib
import json
import py_compile
import re
import zipfile
from pathlib import Path

import pandas as pd

from src.pipeline.phase27.common import DEFAULT_PATHS

ROOT = Path(__file__).resolve().parents[2]
EMOJI_RE = re.compile("[\U0001F300-\U0001FAFF\U00002600-\U000027BF]+")


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def test_original_36_manifest_outputs_preserved_untouched() -> None:
    manifest = json.loads((DEFAULT_PATHS.reports_dir / "phase27_provenance_manifest.json").read_text(encoding="utf-8"))
    assert len(manifest["outputs"]) == 36
    for item in manifest["outputs"]:
        fp = ROOT / item["path"]
        assert fp.exists(), f"Missing original output: {item['path']}"
        assert fp.stat().st_size == item["bytes"], f"Modified size: {item['path']}"
        assert _sha256(fp) == item["sha256"], f"Modified hash: {item['path']}"


def test_addendum_bugfixes_and_dynamic_chembl_cohort_resolution() -> None:
    src_txt = (ROOT / "src/pipeline/phase27/stage_f_deliverables.py").read_text(encoding="utf-8")
    assert re.search(r"CHEMBL\d+", src_txt) is None, "Hardcoded ChEMBL ID found in addendum!"

    cohort = pd.read_csv(DEFAULT_PATHS.reports_dir / "phase27_cohort_chembl_evidence.csv")
    assert len(cohort) == 6
    # Never silently bind an unverified fuzzy ChEMBL hit to a compound ID!
    assert not cohort["chembl_match_type"].astype(str).str.startswith("top_fuzzy_match").any()
    assert (cohort.loc[cohort["molecule_chembl_id"].notna(), "chembl_match_type"].astype(str).str.startswith("exact_name_or_synonym")).all()

    ev = pd.read_csv(DEFAULT_PATHS.reports_dir / "phase27_antigen_restoration_evidence_table.csv")
    assert not ev.empty
    # Check CD33 NOT_MEASURED preserved faithfully for reused Phase 19 cohorts
    p19_cd33 = ev[(ev["dataset_id"].isin(["GSE212591", "GSE221273", "GSE34880"])) & (ev["target_antigen"] == "CD33")]
    assert not p19_cd33.empty
    assert (p19_cd33["evidence_label"] == "NOT_MEASURED").all()
    # Check baseline AbSeq strictly labeled distinct from drug perturbation
    abseq = ev[ev["dataset_id"] == "MENDELEY_X6KKJP7XYV"]
    assert not abseq.empty
    assert (abseq["surface_protein_status"] == "MEASURED_BASELINE_ONLY_NO_DRUG_PERTURBATION").all()

    corr = pd.read_csv(DEFAULT_PATHS.reports_dir / "phase27_final_shortlist_corrected.csv")
    assert (corr["confidence_category"] != "HIGH").all()
    assert (corr["priority_score_0_to_0_70"] <= 0.70).all()
    dec_276 = corr[(corr["candidate_name"].str.upper() == "DECITABINE") & (corr["target_antigen"] == "CD276")]
    assert len(dec_276) == 1
    assert dec_276.iloc[0]["confidence_category"] == "LOW"
    assert dec_276.iloc[0]["role_classification"] == "CHECKPOINT_UP_CAUTION_UNVERIFIED_FDR"

    for md_name in ("PHASE27_CROPSEQ_PATHWAY_REPORT.md", "PHASE27_EXECUTION_STATUS_REPORT.md"):
        txt = (DEFAULT_PATHS.reports_dir / md_name).read_text(encoding="utf-8")
        assert EMOJI_RE.search(txt) is None


def test_consolidated_kaggle_notebook_valid_and_bundle_consistent(tmp_path: Path) -> None:
    import ast
    from src.validation.phase27.validators import validate_and_ingest_cellgemma_bundle

    nb_path = ROOT / "notebooks/phase27_kaggle_cellgemma_end_to_end.ipynb"
    assert nb_path.exists()
    raw = nb_path.read_text(encoding="utf-8")
    assert EMOJI_RE.search(raw) is None
    nb = json.loads(raw)
    assert nb["nbformat"] == 4
    code_cells = [c for c in nb["cells"] if c["cell_type"] == "code"]
    assert len(code_cells) == 1
    code = "".join(code_cells[0]["source"])
    py_file = tmp_path / "kaggle_cell.py"
    py_file.write_text(code, encoding="utf-8")
    py_compile.compile(str(py_file), doraise=True)

    with zipfile.ZipFile(ROOT / "kaggle_stage1_bundle.zip", "r") as zf:
        znames = set(zf.namelist())
    for mod in re.findall(r"from\s+(src\.[A-Za-z0-9_\.]+)\s+import", code):
        assert (mod.replace(".", "/") + ".py") in znames, f"Missing from bundle: {mod}"
    assert "b_all_decoder_matched" in code
    assert "/kaggle/tmp/hf_models_cache" in code
    assert "src.validation.phase27" not in code

    # Seam test: notebook's validate_output_rows() and local validator agree on valid/invalid records
    tree = ast.parse(code)
    ns: dict = {}
    for node in tree.body:
        if isinstance(node, ast.Assign) and any(
            isinstance(t, ast.Name) and t.id in {"MODEL_ID", "PINNED_REVISION"} for t in node.targets
        ):
            exec(compile(ast.Module(body=[node], type_ignores=[]), "<nb>", "exec"), ns)
        elif isinstance(node, ast.FunctionDef) and node.name == "validate_output_rows":
            exec(compile(ast.Module(body=[node], type_ignores=[]), "<nb>", "exec"), ns)

    sample_ok = {
        "fold_index": 6,
        "library_target_symbol": "JAK1",
        "resolved_hgnc_symbol": "JAK1",
        "model_id": ns["MODEL_ID"],
        "model_revision": ns["PINNED_REVISION"],
        "condition_used": "CROPseq_NALM6_noNK",
        "nk_coculture_cells_included": 0,
        "b_all_decoder_matched": False,
        "logits_nan_count": 0,
        "logits_inf_count": 0,
        "generated_token_count": 5,
        "raw_generated_text": " -MT-CYB",
        "wrapped_prompt_sha256": "deadbeef",
        "parsed_up_count": 0,
        "parsed_down_count": 1,
    }
    assert ns["validate_output_rows"]([sample_ok], 1) == []
    good_p = tmp_path / "ok.jsonl"
    good_p.write_text(json.dumps(sample_ok) + "\n", encoding="utf-8")
    res_ok = validate_and_ingest_cellgemma_bundle(good_p)
    assert res_ok["status"] == "EXECUTED_STAGE1_VERIFIED_OUT_OF_CONTEXT_DECODER"
    assert res_ok["predictions_loaded"] == 1
    assert res_ok["b_all_decoder_matched"] is False

    assert validate_and_ingest_cellgemma_bundle(good_p)["status"] == "EXECUTED_STAGE1_VERIFIED_OUT_OF_CONTEXT_DECODER"
    assert (
        validate_and_ingest_cellgemma_bundle(good_p, expected_count=17, allow_partial=True)["status"]
        == "EXECUTED_STAGE1_PARTIAL_VERIFIED_OUT_OF_CONTEXT_DECODER"
    )
    assert (
        validate_and_ingest_cellgemma_bundle(good_p, expected_count=17, allow_partial=False)["status"]
        == "REJECTED_INVALID_OUTPUT"
    )

    # Exact prompt-hash cross-checking against real nalm6_noNK_stage1_prompts.jsonl
    prompts_path = ROOT / "data/processed/phase26/nalm6_noNK_stage1_prompts.jsonl"
    jak1_rec = next(
        json.loads(ln)
        for ln in prompts_path.read_text(encoding="utf-8").splitlines()
        if ln.strip() and json.loads(ln)["library_target_symbol"] == "JAK1"
    )
    exact_ok = {
        **sample_ok,
        "wrapped_prompt_sha256": jak1_rec["wrapped_prompt_sha256"],
        "source_top_k_sha256": jak1_rec["source_top_k_sha256"],
        "mean_global_top_k_sha256": jak1_rec["mean_global_top_k_sha256"],
        "kg_sentence_sha256": jak1_rec["kg_sentence_sha256"],
    }
    ep = tmp_path / "exact_ok.jsonl"
    ep.write_text(json.dumps(exact_ok) + "\n", encoding="utf-8")
    assert validate_and_ingest_cellgemma_bundle(ep, expected_prompts_path=prompts_path)["status"] == "EXECUTED_STAGE1_VERIFIED_OUT_OF_CONTEXT_DECODER"
    ep_bad = tmp_path / "exact_bad.jsonl"
    ep_bad.write_text(json.dumps({**exact_ok, "wrapped_prompt_sha256": "f" * 64}) + "\n", encoding="utf-8")
    assert validate_and_ingest_cellgemma_bundle(ep_bad, expected_prompts_path=prompts_path)["status"] == "REJECTED_INVALID_OUTPUT"

    # Reject duplicates, NK leak, empty generation, b_all_decoder_matched=True, bool-as-int
    for bad_rows in (
        [sample_ok, sample_ok],
        [{**sample_ok, "nk_coculture_cells_included": 1}],
        [{**sample_ok, "nk_coculture_cells_included": False}],
        [{**sample_ok, "logits_nan_count": False}],
        [{**sample_ok, "raw_generated_text": "  "}],
        [{**sample_ok, "b_all_decoder_matched": True}],
        [{**sample_ok, "parsed_up_count": -1}],
    ):
        bp = tmp_path / "bad.jsonl"
        bp.write_text("\n".join(json.dumps(r) for r in bad_rows) + "\n", encoding="utf-8")
        assert validate_and_ingest_cellgemma_bundle(bp)["status"] == "REJECTED_INVALID_OUTPUT"


def test_addendum_manifest_hashes_and_no_duplicate_keys() -> None:
    am = json.loads((DEFAULT_PATHS.reports_dir / "phase27_addendum_manifest.json").read_text(encoding="utf-8"))
    for item in am["outputs"]:
        fp = ROOT / item["path"]
        assert fp.exists(), f"Missing addendum output: {item['path']}"
        assert fp.stat().st_size == item["bytes"], f"Size drift: {item['path']}"
        assert _sha256(fp) == item["sha256"], f"SHA-256 drift: {item['path']}"

    ev = pd.read_csv(DEFAULT_PATHS.reports_dir / "phase27_antigen_restoration_evidence_table.csv")
    assert int(ev.duplicated(subset=["dataset_id", "perturbation", "cell_context", "target_antigen", "modality_platform"]).sum()) == 0
    corr = pd.read_csv(DEFAULT_PATHS.reports_dir / "phase27_final_shortlist_corrected.csv")
    assert int(corr.duplicated(subset=["candidate_name", "target_antigen"]).sum()) == 0
    assert int(corr["candidate_name"].isna().sum()) == 0
