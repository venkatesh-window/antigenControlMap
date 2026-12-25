"""Phase 28: Read-only quality control and technical analysis of CellGemma Stage 1 outputs.

Does NOT run CellGemma inference, does NOT download weights, and NEVER modifies the original
Phase 27 Kaggle output ZIP or any Phase 0-27 files.

Usage:
    python -m src.pipeline.phase28.qc_analysis
    python -m src.pipeline.phase28.qc_analysis --input-zip path/to/phase27_kaggle_cellgemma_outputs.zip
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
import tempfile
import zipfile
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from src.pipeline.phase28.plots import generate_phase28_figures
from src.validation.phase27.validators import validate_and_ingest_cellgemma_bundle

ROOT = Path(__file__).resolve().parents[3]
DEFAULT_INPUT_ZIP = Path(r"C:\Users\gsven\Downloads\phase27_kaggle_cellgemma_outputs.zip")
DEFAULT_REPORTS_DIR = ROOT / "reports" / "phase28"
DEFAULT_PROMPTS_JSONL = ROOT / "data" / "processed" / "phase26" / "nalm6_noNK_stage1_prompts.jsonl"
DEFAULT_NALM6_NPZ = ROOT / "data" / "processed" / "phase25" / "nalm6_noNK_pseudobulk_cache.npz"
DEFAULT_TOKENIZER_JSON = ROOT / "data" / "raw" / "reference" / "cellgemma" / "tokenizer.json"
DEFAULT_KG_JSON = ROOT / "data" / "raw" / "reference" / "cellgemma" / "kg_sentences.json"

EXPECTED_MODEL_ID = "google/cellgemma-e4b"
EXPECTED_REVISION = "6212145e0131d3744171739ea5232afc6aaa7c76"
PRIORITY_PANEL: tuple[str, ...] = (
    "CD19",
    "CD22",
    "MS4A1",
    "CD33",
    "CD276",
    "CD79A",
    "CD72",
    "CD81",
    "PAX5",
    "EBF1",
)
SCIENTIFIC_DISCLAIMER = (
    "All UP/DOWN symbols analyzed in Phase 28 are technical Stage 1 decoder-token emissions "
    "from google/cellgemma-e4b with zero B-ALL-matched official ExpressionDecoders (0/13). "
    "They are NOT experimentally measured expression changes, NOT validated biological predictions, "
    "and NOT evidence of CD19/CD22 surface-antigen restoration."
)


def utc_now_iso() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _load_reference_vocabs(
    *,
    nalm6_npz_path: Path | None,
    tokenizer_json_path: Path | None,
    kg_json_path: Path | None,
) -> dict[str, Any]:
    """Load available local reference vocabularies transparently; report missing ones explicitly."""
    vocabs: dict[str, Any] = {
        "nalm6_21501": {"available": False, "path": str(nalm6_npz_path) if nalm6_npz_path else None, "genes": set(), "count": 0, "sha256": None},
        "tokenizer_added": {"available": False, "path": str(tokenizer_json_path) if tokenizer_json_path else None, "genes": set(), "count": 0, "sha256": None},
        "kg_sentences": {"available": False, "path": str(kg_json_path) if kg_json_path else None, "genes": set(), "count": 0, "sha256": None},
        "limitations": [],
    }
    if nalm6_npz_path is not None and nalm6_npz_path.exists():
        with np.load(nalm6_npz_path, allow_pickle=False) as npz:
            gset = {str(g).upper() for g in npz["gene_names"]}
        vocabs["nalm6_21501"].update(available=True, genes=gset, count=len(gset), sha256=sha256_file(nalm6_npz_path))
    else:
        vocabs["limitations"].append("NALM6 pseudobulk gene vocabulary unavailable locally.")

    if tokenizer_json_path is not None and tokenizer_json_path.exists():
        tok_raw = json.loads(tokenizer_json_path.read_text(encoding="utf-8"))
        tset = {
            str(a["content"]).upper()
            for a in tok_raw.get("added_tokens", [])
            if not str(a["content"]).startswith("<")
        }
        vocabs["tokenizer_added"].update(available=True, genes=tset, count=len(tset), sha256=sha256_file(tokenizer_json_path))
    else:
        vocabs["limitations"].append("CellGemma tokenizer.json added_tokens vocabulary unavailable locally.")

    if kg_json_path is not None and kg_json_path.exists():
        kg_raw = json.loads(kg_json_path.read_text(encoding="utf-8"))
        kset = {str(k).upper() for k in kg_raw}
        vocabs["kg_sentences"].update(available=True, genes=kset, count=len(kset), sha256=sha256_file(kg_json_path))
    else:
        vocabs["limitations"].append("CellGemma kg_sentences.json vocabulary unavailable locally.")
    return vocabs


def _verify_zip_and_load_bundle(input_zip: Path) -> dict[str, Any]:
    """Read and SHA-256-verify the original Kaggle output ZIP strictly read-only."""
    if not input_zip.exists():
        raise FileNotFoundError(f"Phase 27 output ZIP not found: {input_zip}")
    pre_sha = sha256_file(input_zip)
    pre_bytes = int(input_zip.stat().st_size)

    with zipfile.ZipFile(input_zip, "r") as zf:
        bad_member = zf.testzip()
        if bad_member is not None:
            raise RuntimeError(f"Corrupt ZIP member detected: {bad_member!r}")
        names = zf.namelist()
        required = {
            "phase27_stage1_outputs.jsonl",
            "phase27_kaggle_run_status.json",
            "phase27_outputs_manifest.json",
        }
        missing = sorted(required - set(names))
        if missing:
            raise ValueError(f"Missing required member(s) in ZIP: {missing}")

        manifest = json.loads(zf.read("phase27_outputs_manifest.json").decode("utf-8"))
        manifest_checks: list[dict[str, Any]] = []
        manifest_ok = True
        for item in manifest.get("files", []):
            fpath = str(item["path"])
            if fpath not in names:
                manifest_checks.append({"path": fpath, "ok": False, "error": "missing_in_zip"})
                manifest_ok = False
                continue
            raw_b = zf.read(fpath)
            act_sha = sha256_bytes(raw_b)
            ok = len(raw_b) == int(item["bytes"]) and act_sha == str(item["sha256"])
            manifest_checks.append(
                {
                    "path": fpath,
                    "expected_bytes": int(item["bytes"]),
                    "actual_bytes": len(raw_b),
                    "expected_sha256": str(item["sha256"]),
                    "actual_sha256": act_sha,
                    "ok": ok,
                }
            )
            if not ok:
                manifest_ok = False

        jsonl_bytes = zf.read("phase27_stage1_outputs.jsonl")
        status_json = json.loads(zf.read("phase27_kaggle_run_status.json").decode("utf-8"))
        input_prov = (
            json.loads(zf.read("phase27_input_prompts_sha256.json").decode("utf-8"))
            if "phase27_input_prompts_sha256.json" in names
            else {}
        )
        exec_log_text = (
            zf.read("phase27_kaggle_execution.log").decode("utf-8", errors="replace")
            if "phase27_kaggle_execution.log" in names
            else ""
        )

    rows = [
        json.loads(line)
        for line in jsonl_bytes.decode("utf-8").splitlines()
        if line.strip()
    ]
    return {
        "input_zip_path": str(input_zip),
        "input_zip_bytes": pre_bytes,
        "input_zip_sha256_pre": pre_sha,
        "zip_entries": sorted(names),
        "zip_crc_ok": True,
        "manifest": manifest,
        "manifest_ok": manifest_ok,
        "manifest_checks": manifest_checks,
        "status_json": status_json,
        "input_prov": input_prov,
        "exec_log_text": exec_log_text,
        "jsonl_bytes": jsonl_bytes,
        "jsonl_sha256": sha256_bytes(jsonl_bytes),
        "rows": rows,
    }


def _reparse_raw_tokens(text: str) -> tuple[list[tuple[int, str, str]], list[tuple[int, str]]]:
    """Extract ordered (position, sign, symbol) for +/- tokens and (position, token) for non-sign tokens."""
    signed: list[tuple[int, str, str]] = []
    non_sign: list[tuple[int, str]] = []
    for pos, tok in enumerate(str(text).split()):
        if tok.startswith(("+", "-")) and len(tok) > 1:
            signed.append((pos, tok[0], tok[1:].upper()))
        else:
            non_sign.append((pos, tok))
    return signed, non_sign


def _write_csv(path: Path, rows: list[dict[str, Any]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def _write_markdown_report(
    *,
    out_path: Path,
    summary: dict[str, Any],
    target_qc_df: pd.DataFrame,
    dup_df: pd.DataFrame,
    trunc_df: pd.DataFrame,
    parsing_df: pd.DataFrame,
    gene_freq_df: pd.DataFrame,
    prov: dict[str, Any],
) -> None:
    lines: list[str] = [
        "# Phase 28 — CellGemma Stage 1 Output Quality Control and Analysis Report",
        "",
        f"**Generated UTC:** `{summary['generated_utc']}`",
        f"**Original Input Artifact (Immutable):** `{prov['input_artifact']['path']}` (`{prov['input_artifact']['bytes']:,}` B, SHA-256 `{prov['input_artifact']['sha256_pre']}`)",
        f"**Input Immutable Post-Run:** `{prov['input_artifact']['unchanged_after_analysis']}`",
        f"**Model / Revision:** `{summary['model_id']}` @ `{summary['model_revision']}`",
        f"**Phase 27 Validator Status:** `{summary['phase27_validator_status']}` (`{summary['n_records']}/17` records)",
        "",
        "> **Scientific Boundary:** " + SCIENTIFIC_DISCLAIMER,
        "",
        "## 1. Executive QC Summary",
        "",
        f"- **Manifest & ZIP integrity:** ZIP CRC OK = `{summary['zip_crc_ok']}`; internal manifest = `{summary['manifest_verified_count']}/{summary['manifest_total_count']}` OK.",
        f"- **Prompt-hash verification:** `{summary['prompt_hashes_matched_count']}/{summary['n_records']}` targets match local `nalm6_noNK_stage1_prompts.jsonl` on all four hashes (`wrapped_prompt_sha256`, `source_top_k_sha256`, `mean_global_top_k_sha256`, `kg_sentence_sha256`).",
        f"- **Metadata safeguards:** `nk_coculture_cells_included == 0` for `{summary['zero_nk_count']}/{summary['n_records']}`; `condition_used == 'CROPseq_NALM6_noNK'` for `{summary['valid_condition_count']}/{summary['n_records']}`; `b_all_decoder_matched == False` for `{summary['decoder_mismatch_enforced_count']}/{summary['n_records']}`; `0` NaN/Inf logits for `{summary['finite_logits_count']}/{summary['n_records']}`.",
        f"- **Overall QC tiers:** `{summary['qc_tier_counts']}` (generation-limit hits are flagged as `POTENTIALLY_TRUNCATED`, **not** automatically invalid).",
        f"- **Potential truncations (`generated_token_count == max_new_tokens`):** **`{summary['potentially_truncated_count']}/{summary['n_records']}`** (`1` Gate 1 at `256/256`; `{summary['gate2_truncated_count']}` Gate 2 at `512/512`). All `{summary['zero_down_early_stop_count']}` early-stopping targets emitted `0` DOWN tokens.",
        f"- **Duplicate symbols within UP/DOWN lists:** `{summary['total_duplicate_excess_up']}` excess UP occurrences and `{summary['total_duplicate_excess_down']}` excess DOWN occurrences across `{summary['targets_with_duplicates_count']}/{summary['n_records']}` targets (preserved unedited; raw and unique counts reported separately).",
        f"- **Raw-vs-parsed vocabulary discrepancies:** `{summary['total_dropped_signed_tokens']}` dropped `+`/`-` tokens across `{summary['targets_with_vocab_drops_count']}/{summary['n_records']}` targets (`{summary['dropped_in_tokenizer_count']}` valid in `tokenizer.json` `added_tokens` but absent from the `21,501`-gene NALM6 matrix; `{summary['dropped_not_in_any_vocab_count']}` absent from all checked local vocabularies; `{summary['total_non_sign_tokens']}` non-`+`/`-` tokens).",
        f"- **Within-target UP/DOWN self-overlap:** `{summary['within_target_overlap_events']}` gene-target pair(s): `{summary['within_target_overlaps']}`.",
        f"- **Execution provenance note:** `{summary['execution_provenance_note']}`",
        "",
        "## 2. Reference Vocabulary Coverage & Limitations",
        "",
    ]
    for vname, vinfo in summary["reference_vocabularies"].items():
        lines.append(f"- `{vname}`: available=`{vinfo['available']}`, count=`{vinfo['count']}`, sha256=`{vinfo['sha256']}`")
    if summary["vocabulary_limitations"]:
        for lim in summary["vocabulary_limitations"]:
            lines.append(f"- Limitation: {lim}")
    else:
        lines.append("- Note: All three local reference vocabularies were loaded; `parse_official_residual_tokens()` during Kaggle execution filtered strictly against the `21,501`-gene NALM6 expression matrix, so valid CellGemma gene tokens outside that matrix were omitted from `parsed_up_genes`/`parsed_down_genes` (preserved in `raw_generated_text` and itemized in `phase28_parsing_audit.csv`).")

    lines.extend([
        "",
        "## 3. Target-Wise QC Table (All 17 Targets)",
        "",
        "| Fold | Target | HGNC | Gen/Max | Trunc | Raw UP | Uniq UP | Raw DN | Uniq DN | Dup Ex | Drops | U/D Ov | CD19 | QC Tier | Flags |",
        "|---:|---|---|---:|:---:|---:|---:|---:|---:|---:|---:|---:|:---:|---|---|",
    ])
    for r in target_qc_df.sort_values("fold_index").itertuples():
        lines.append(
            f"| {int(r.fold_index)} | {r.library_target_symbol} | {r.resolved_hgnc_symbol} "
            f"| {int(r.generated_token_count)}/{int(r.max_new_tokens)} | {'YES' if r.potentially_truncated else 'NO'} "
            f"| {int(r.raw_parsed_up_count)} | {int(r.unique_up_count)} "
            f"| {int(r.raw_parsed_down_count)} | {int(r.unique_down_count)} "
            f"| {int(r.duplicate_excess_total)} | {int(r.parsing_dropped_token_count)} "
            f"| {int(r.within_target_overlap_count)} | {'YES' if r.cd19_emitted else 'NO'} "
            f"| `{r.qc_tier}` | `{r.qc_flags}` |"
        )

    lines.extend([
        "",
        "## 4. Truncation / Generation-Limit Audit",
        "",
        "Generation-limit hits are treated as **`POTENTIALLY_TRUNCATED`**, not invalid. Original outputs remain intact.",
        "",
        "| Target | Gen/Max | Status | Trailing Raw Text (Last 40 Chars) | Elapsed (s) | Tokens/s |",
        "|---|---:|---|---|---:|---:|",
    ])
    for r in trunc_df.sort_values("fold_index").itertuples():
        tail = str(r.trailing_raw_text).replace("|", "\\|")
        lines.append(
            f"| {r.library_target_symbol} | {int(r.generated_token_count)}/{int(r.max_new_tokens)} "
            f"| `{r.truncation_status}` | `{tail}` | {r.elapsed_seconds:.2f} | {r.tokens_per_second:.2f} |"
        )

    lines.extend([
        "",
        "## 5. Parsing Discrepancies & Duplicate Symbols",
        "",
        f"- Total discrepancy rows in `phase28_parsing_audit.csv`: **`{len(parsing_df)}`**. Exact re-parse mismatch targets: `{summary['reparse_mismatch_count']}`.",
        f"- Total duplicate-symbol rows in `phase28_duplicate_symbols.csv`: **`{len(dup_df)}`**.",
    ])
    not_in_any = parsing_df[parsing_df["classification"] == "DROPPED_NOT_IN_ANY_LOCAL_VOCAB"] if not parsing_df.empty else pd.DataFrame()
    if not not_in_any.empty:
        lines.append("- Tokens absent from all checked local vocabularies:")
        for r in not_in_any.itertuples():
            lines.append(f"  - `{r.library_target_symbol}` pos `{int(r.token_position)}` (`is_last={r.is_last_token_in_output}`): `{r.raw_token}`")

    lines.extend([
        "",
        "## 6. Priority Antigen / Regulator Technical Mentions (NOT Biological Evidence)",
        "",
        "Counts below reflect only parsed decoder-token emissions in an out-of-context Stage 1 run (`0/13` B-ALL decoders matched):",
        "",
        "| Gene | Targets UP | Targets DOWN | Targets Any | Within-Target U/D Overlap | Cross-Target Pattern |",
        "|---|---:|---:|---:|---:|---|",
    ])
    pf = gene_freq_df[gene_freq_df["gene"].isin(PRIORITY_PANEL)].set_index("gene")
    for g in PRIORITY_PANEL:
        if g in pf.index:
            r = pf.loc[g]
            lines.append(
                f"| {g} | {int(r['n_targets_up'])} | {int(r['n_targets_down'])} "
                f"| {int(r['n_targets_any'])} | {int(r['n_targets_within_overlap'])} "
                f"| `{r['cross_target_pattern']}` |"
            )
        else:
            lines.append(f"| {g} | 0 | 0 | 0 | 0 | `NOT_EMITTED` |")

    lines.extend([
        "",
        "## 7. Generated Figures (300 DPI, Technical QC Only)",
        "",
        "- `figures/fig1_target_up_down_counts.png`",
        "- `figures/fig2_generation_limit_truncation.png`",
        "- `figures/fig3_duplicate_symbol_frequency.png`",
        "- `figures/fig4_top_recurring_up_genes.png`",
        "- `figures/fig5_top_recurring_down_genes.png`",
        "- `figures/fig6_cross_target_signature_heatmap.png`",
        "",
        "## 8. Key Limitations",
        "",
        "1. `0/13` official CellGemma `ExpressionDecoder` checkpoints match B-ALL; Stage 1 residual tokens cannot be converted into validated B-ALL expression predictions.",
        f"2. `{summary['potentially_truncated_count']}/{summary['n_records']}` outputs reached `max_new_tokens` (`{summary['potentially_truncated_count'] - summary['gate2_truncated_count']}` Gate 1 at `256`, `{summary['gate2_truncated_count']}` Gate 2 at `512`), so downstream genes and trailing tokens may be truncated.",
        f"3. `{summary['zero_down_early_stop_count']}/{summary['n_records']}` early-stopping targets (`CASP8`, `CHD7`, `CMIP`, `HMG20A`, `RAPGEF6`, `STAT1`) stopped after UP-only emissions (`0` DOWN tokens); this warrants cautious interpretation rather than assuming absence of DOWN effects.",
        "4. `CD19` ranks outside the official `top_k=1000` `Source:` prompt window (`#1767` `tok_matched`, `#1833` `all_21501`), consistent with `0/17` `CD19` token emissions.",
        f"5. Within-target UP/DOWN self-contradictions (`{summary['within_target_overlaps']}`) and duplicate symbols confirm stochastic sampling artifacts exist in raw Stage 1 emissions.",
        f"6. Filtering against the `21,501`-gene NALM6 matrix discarded `{summary['dropped_in_tokenizer_count']}` valid `tokenizer.json` gene tokens (plus `{summary['dropped_not_in_any_vocab_count']}` token(s) absent from all checked local vocabularies).",
    ])
    out_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def run_phase28_qc(
    *,
    input_zip: Path = DEFAULT_INPUT_ZIP,
    reports_dir: Path = DEFAULT_REPORTS_DIR,
    prompts_jsonl: Path = DEFAULT_PROMPTS_JSONL,
    nalm6_npz: Path | None = DEFAULT_NALM6_NPZ,
    tokenizer_json: Path | None = DEFAULT_TOKENIZER_JSON,
    kg_json: Path | None = DEFAULT_KG_JSON,
    expected_count: int = 17,
) -> dict[str, Any]:
    """Execute the full isolated read-only Phase 28 QC and analysis pipeline."""
    reports_dir.mkdir(parents=True, exist_ok=True)
    figures_dir = reports_dir / "figures"
    figures_dir.mkdir(parents=True, exist_ok=True)

    bundle = _verify_zip_and_load_bundle(input_zip)
    vocabs = _load_reference_vocabs(
        nalm6_npz_path=nalm6_npz,
        tokenizer_json_path=tokenizer_json,
        kg_json_path=kg_json,
    )

    # Validate JSONL using existing Phase 27 fail-closed validator against a temp copy (original ZIP untouched)
    prompts_by_target: dict[str, dict[str, Any]] = {}
    if prompts_jsonl.exists():
        for pline in prompts_jsonl.read_text(encoding="utf-8").splitlines():
            if pline.strip():
                prec = json.loads(pline)
                prompts_by_target[str(prec["library_target_symbol"]).strip().upper()] = prec

    with tempfile.TemporaryDirectory() as td:
        tmp_jsonl = Path(td) / "phase27_stage1_outputs.jsonl"
        tmp_jsonl.write_bytes(bundle["jsonl_bytes"])
        p27_val = validate_and_ingest_cellgemma_bundle(
            tmp_jsonl,
            expected_prompts_path=prompts_jsonl if prompts_jsonl.exists() else None,
            expected_count=expected_count,
            allow_partial=False,
        )

    rows = sorted(bundle["rows"], key=lambda r: int(r.get("fold_index", -1)))
    nalm6_set: set[str] = vocabs["nalm6_21501"]["genes"]
    tok_set: set[str] = vocabs["tokenizer_added"]["genes"]
    kg_set: set[str] = vocabs["kg_sentences"]["genes"]
    has_nalm6 = bool(vocabs["nalm6_21501"]["available"])
    has_tok = bool(vocabs["tokenizer_added"]["available"])
    has_kg = bool(vocabs["kg_sentences"]["available"])

    target_qc_rows: list[dict[str, Any]] = []
    dup_rows: list[dict[str, Any]] = []
    trunc_rows: list[dict[str, Any]] = []
    parsing_rows: list[dict[str, Any]] = []

    gene_up_targets: dict[str, set[str]] = defaultdict(set)
    gene_dn_targets: dict[str, set[str]] = defaultdict(set)
    gene_both_same_targets: dict[str, set[str]] = defaultdict(set)
    gene_raw_up_total: Counter[str] = Counter()
    gene_raw_dn_total: Counter[str] = Counter()

    seen_targets: set[str] = set()
    prompt_hashes_matched = 0
    zero_nk_count = 0
    valid_cond_count = 0
    decoder_mismatch_count = 0
    finite_logits_count = 0
    reparse_mismatch_count = 0
    within_overlap_events: list[str] = []

    for r in rows:
        sym = str(r.get("library_target_symbol") or "").strip().upper()
        fold = int(r.get("fold_index", -1))
        hgnc = str(r.get("resolved_hgnc_symbol") or "")
        duplicate_target = sym in seen_targets
        seen_targets.add(sym)

        prec = prompts_by_target.get(sym)
        p_hash_ok = False
        if prec is not None:
            p_hash_ok = (
                int(r.get("fold_index", -1)) == int(prec["fold_index"])
                and hgnc == str(prec["resolved_hgnc_symbol"])
                and all(
                    r.get(k) == prec.get(k)
                    for k in ("wrapped_prompt_sha256", "source_top_k_sha256", "mean_global_top_k_sha256", "kg_sentence_sha256")
                )
            )
        if p_hash_ok:
            prompt_hashes_matched += 1

        nk_ok = isinstance(r.get("nk_coculture_cells_included"), int) and not isinstance(r.get("nk_coculture_cells_included"), bool) and int(r["nk_coculture_cells_included"]) == 0
        cond_ok = r.get("condition_used") == "CROPseq_NALM6_noNK"
        model_ok = r.get("model_id") == EXPECTED_MODEL_ID and r.get("model_revision") == EXPECTED_REVISION
        dec_ok = r.get("b_all_decoder_matched") is False
        logits_ok = (
            r.get("logits_checked") is True
            and isinstance(r.get("logits_nan_count"), int) and not isinstance(r.get("logits_nan_count"), bool) and int(r["logits_nan_count"]) == 0
            and isinstance(r.get("logits_inf_count"), int) and not isinstance(r.get("logits_inf_count"), bool) and int(r["logits_inf_count"]) == 0
        )
        if nk_ok:
            zero_nk_count += 1
        if cond_ok:
            valid_cond_count += 1
        if dec_ok:
            decoder_mismatch_count += 1
        if logits_ok:
            finite_logits_count += 1

        raw_text = str(r.get("raw_generated_text") or "")
        signed_toks, non_sign_toks = _reparse_raw_tokens(raw_text)
        total_raw_tok_count = len(raw_text.split())
        raw_plus = [s for _, sg, s in signed_toks if sg == "+"]
        raw_minus = [s for _, sg, s in signed_toks if sg == "-"]

        parsed_up = [str(g).upper() for g in r.get("parsed_up_genes", [])]
        parsed_dn = [str(g).upper() for g in r.get("parsed_down_genes", [])]

        # Re-parse using NALM6 vocab when available to detect exact parsing discrepancies
        if has_nalm6:
            exp_up = [s for s in raw_plus if s in nalm6_set]
            exp_dn = [s for s in raw_minus if s in nalm6_set]
        else:
            exp_up = raw_plus
            exp_dn = raw_minus
        reparse_exact_match = (
            exp_up == parsed_up
            and exp_dn == parsed_dn
            and len(parsed_up) == int(r.get("parsed_up_count", -1))
            and len(parsed_dn) == int(r.get("parsed_down_count", -1))
        )
        if not reparse_exact_match:
            reparse_mismatch_count += 1

        # Itemize every dropped signed token and non-sign token
        dropped_count = 0
        for pos, sg, gsym in signed_toks:
            in_n = gsym in nalm6_set if has_nalm6 else None
            in_t = gsym in tok_set if has_tok else None
            in_k = gsym in kg_set if has_kg else None
            if has_nalm6 and not in_n:
                dropped_count += 1
                if has_tok and in_t:
                    cls = "DROPPED_NOT_IN_NALM6_MATRIX_BUT_IN_TOKENIZER"
                elif has_kg and in_k:
                    cls = "DROPPED_NOT_IN_NALM6_MATRIX_BUT_IN_KG"
                elif has_tok or has_kg:
                    cls = "DROPPED_NOT_IN_ANY_LOCAL_VOCAB"
                else:
                    cls = "DROPPED_REF_VOCAB_UNAVAILABLE"
                parsing_rows.append(
                    {
                        "fold_index": fold,
                        "library_target_symbol": sym,
                        "direction": "UP" if sg == "+" else "DOWN",
                        "token_position": pos,
                        "is_last_token_in_output": pos == (total_raw_tok_count - 1),
                        "raw_token": f"{sg}{gsym}",
                        "symbol": gsym,
                        "in_nalm6_21501": in_n,
                        "in_tokenizer_added": in_t,
                        "in_kg_sentences": in_k,
                        "classification": cls,
                    }
                )
        for pos, ntok in non_sign_toks:
            parsing_rows.append(
                {
                    "fold_index": fold,
                    "library_target_symbol": sym,
                    "direction": "NON_SIGN",
                    "token_position": pos,
                    "is_last_token_in_output": pos == (total_raw_tok_count - 1),
                    "raw_token": ntok,
                    "symbol": ntok.upper(),
                    "in_nalm6_21501": ntok.upper() in nalm6_set if has_nalm6 else None,
                    "in_tokenizer_added": ntok.upper() in tok_set if has_tok else None,
                    "in_kg_sentences": ntok.upper() in kg_set if has_kg else None,
                    "classification": "NON_SIGN_TOKEN",
                }
            )
        if not reparse_exact_match:
            parsing_rows.append(
                {
                    "fold_index": fold,
                    "library_target_symbol": sym,
                    "direction": "LIST_CHECK",
                    "token_position": -1,
                    "is_last_token_in_output": False,
                    "raw_token": f"exp={len(exp_up)}/{len(exp_dn)}",
                    "symbol": f"obs={len(parsed_up)}/{len(parsed_dn)}",
                    "in_nalm6_21501": has_nalm6,
                    "in_tokenizer_added": has_tok,
                    "in_kg_sentences": has_kg,
                    "classification": "EXACT_REPARSE_DIFF",
                }
            )

        # Duplicate symbol audit (never silently deduplicated)
        up_counter = Counter(parsed_up)
        dn_counter = Counter(parsed_dn)
        up_pos: dict[str, list[int]] = defaultdict(list)
        dn_pos: dict[str, list[int]] = defaultdict(list)
        for i, g in enumerate(parsed_up):
            up_pos[g].append(i)
        for i, g in enumerate(parsed_dn):
            dn_pos[g].append(i)
        for g, cnt in sorted(up_counter.items()):
            if cnt > 1:
                dup_rows.append(
                    {
                        "fold_index": fold,
                        "library_target_symbol": sym,
                        "direction": "UP",
                        "gene": g,
                        "occurrences": cnt,
                        "excess_duplicates": cnt - 1,
                        "parsed_list_positions": ";".join(str(p) for p in up_pos[g]),
                    }
                )
        for g, cnt in sorted(dn_counter.items()):
            if cnt > 1:
                dup_rows.append(
                    {
                        "fold_index": fold,
                        "library_target_symbol": sym,
                        "direction": "DOWN",
                        "gene": g,
                        "occurrences": cnt,
                        "excess_duplicates": cnt - 1,
                        "parsed_list_positions": ";".join(str(p) for p in dn_pos[g]),
                    }
                )

        uniq_up = sorted(up_counter.keys())
        uniq_dn = sorted(dn_counter.keys())
        up_set, dn_set = set(uniq_up), set(uniq_dn)
        within_ov = sorted(up_set & dn_set)
        for g in within_ov:
            within_overlap_events.append(f"{sym}:{g}")
            gene_both_same_targets[g].add(sym)

        for g in uniq_up:
            gene_up_targets[g].add(sym)
        for g in uniq_dn:
            gene_dn_targets[g].add(sym)
        gene_raw_up_total.update(up_counter)
        gene_raw_dn_total.update(dn_counter)

        gen_tok = int(r.get("generated_token_count", 0))
        max_new = int(r.get("max_new_tokens", 0))
        pot_trunc = gen_tok == max_new and max_new > 0
        elapsed = float(r.get("elapsed_seconds", 0.0))
        tok_per_s = round(gen_tok / elapsed, 2) if elapsed > 0 else 0.0
        trunc_status = (
            "POTENTIALLY_TRUNCATED_GATE1_256" if (pot_trunc and max_new == 256)
            else ("POTENTIALLY_TRUNCATED_GATE2_512" if (pot_trunc and max_new == 512)
            else ("POTENTIALLY_TRUNCATED" if pot_trunc else "STOPPED_BEFORE_LIMIT"))
        )
        trunc_rows.append(
            {
                "fold_index": fold,
                "library_target_symbol": sym,
                "generated_token_count": gen_tok,
                "max_new_tokens": max_new,
                "utilization_ratio": round(gen_tok / max_new, 4) if max_new > 0 else 0.0,
                "potentially_truncated": pot_trunc,
                "truncation_status": trunc_status,
                "zero_down_early_stop": (not pot_trunc and len(parsed_dn) == 0),
                "raw_plus_tokens": len(raw_plus),
                "raw_minus_tokens": len(raw_minus),
                "trailing_raw_text": raw_text[-40:],
                "elapsed_seconds": elapsed,
                "tokens_per_second": tok_per_s,
            }
        )

        # Transparent rule-based QC flags (truncation is a QC flag, NOT automatically invalid!)
        integrity_ok = (
            not duplicate_target
            and model_ok
            and cond_ok
            and nk_ok
            and dec_ok
            and logits_ok
            and (p_hash_ok if prec is not None else bool(r.get("wrapped_prompt_sha256")))
            and gen_tok > 0
            and bool(raw_text.strip())
            and reparse_exact_match
        )
        flags: list[str] = []
        if pot_trunc:
            flags.append("FLAG_POTENTIALLY_TRUNCATED")
        if len(parsed_up) != len(uniq_up) or len(parsed_dn) != len(uniq_dn):
            flags.append("FLAG_HAS_DUPLICATES")
        if within_ov:
            flags.append("FLAG_WITHIN_TARGET_UP_DOWN_OVERLAP")
        if not pot_trunc and len(parsed_dn) == 0:
            flags.append("FLAG_ZERO_DOWN_EARLY_STOP")
        if dropped_count > 0 or non_sign_toks:
            flags.append("FLAG_PARSING_VOCAB_DROPS")
        if not integrity_ok:
            qc_tier = "FAIL_INTEGRITY"
        elif flags:
            qc_tier = "PASS_WITH_QC_FLAGS"
        else:
            qc_tier = "PASS_NO_FLAGS"

        target_qc_rows.append(
            {
                "fold_index": fold,
                "library_target_symbol": sym,
                "resolved_hgnc_symbol": hgnc,
                "alias_applied": bool(r.get("alias_applied", False)),
                "prompt_hashes_verified": p_hash_ok,
                "model_and_revision_ok": model_ok,
                "condition_ok": cond_ok,
                "nk_coculture_cells_included": int(r.get("nk_coculture_cells_included", -1)),
                "b_all_decoder_matched": r.get("b_all_decoder_matched"),
                "logits_checked": bool(r.get("logits_checked")),
                "logits_nan_count": int(r.get("logits_nan_count", -1)),
                "logits_inf_count": int(r.get("logits_inf_count", -1)),
                "generated_token_count": gen_tok,
                "max_new_tokens": max_new,
                "potentially_truncated": pot_trunc,
                "raw_signed_plus_count": len(raw_plus),
                "raw_signed_minus_count": len(raw_minus),
                "raw_non_sign_token_count": len(non_sign_toks),
                "raw_parsed_up_count": len(parsed_up),
                "unique_up_count": len(uniq_up),
                "duplicate_excess_up": len(parsed_up) - len(uniq_up),
                "raw_parsed_down_count": len(parsed_dn),
                "unique_down_count": len(uniq_dn),
                "duplicate_excess_down": len(parsed_dn) - len(uniq_dn),
                "duplicate_excess_total": (len(parsed_up) - len(uniq_up)) + (len(parsed_dn) - len(uniq_dn)),
                "parsing_dropped_token_count": dropped_count,
                "reparse_exact_match": reparse_exact_match,
                "within_target_overlap_count": len(within_ov),
                "within_target_overlap_genes": ";".join(within_ov),
                "cd19_emitted": bool(r.get("cd19_emitted", False)),
                "peak_allocated_vram_gib_sum": r.get("peak_allocated_vram_gib_sum"),
                "elapsed_seconds": elapsed,
                "qc_tier": qc_tier,
                "qc_flags": ";".join(flags) if flags else "NONE",
                "unique_up_genes_semicolon": ";".join(uniq_up),
                "unique_down_genes_semicolon": ";".join(uniq_dn),
                "interpretation_scope": "technical_stage1_decoder_emission_not_biological_evidence",
            }
        )

    # Cross-target gene frequency table
    all_genes = sorted(set(gene_up_targets.keys()) | set(gene_dn_targets.keys()))
    gene_freq_rows: list[dict[str, Any]] = []
    for g in all_genes:
        ut = sorted(gene_up_targets.get(g, set()))
        dt = sorted(gene_dn_targets.get(g, set()))
        at = sorted(set(ut) | set(dt))
        bt = sorted(gene_both_same_targets.get(g, set()))
        if ut and dt:
            pattern = "BOTH_UP_AND_DOWN_CROSS_TARGET"
        elif ut:
            pattern = "UP_ONLY"
        else:
            pattern = "DOWN_ONLY"
        raw_u = int(gene_raw_up_total[g])
        raw_d = int(gene_raw_dn_total[g])
        gene_freq_rows.append(
            {
                "gene": g,
                "n_targets_up": len(ut),
                "n_targets_down": len(dt),
                "n_targets_any": len(at),
                "n_targets_within_overlap": len(bt),
                "has_within_target_overlap": len(bt) > 0,
                "total_raw_up_occurrences": raw_u,
                "total_raw_down_occurrences": raw_d,
                "total_raw_occurrences": raw_u + raw_d,
                "cross_target_pattern": pattern,
                "in_priority_panel": g in PRIORITY_PANEL,
                "in_tokenizer_added": (g in tok_set) if has_tok else None,
                "in_kg_sentences": (g in kg_set) if has_kg else None,
                "targets_up": ";".join(ut),
                "targets_down": ";".join(dt),
                "targets_within_overlap": ";".join(bt),
                "evidence_type": "technical_decoder_token_emission_only",
            }
        )

    gene_freq_df = pd.DataFrame(gene_freq_rows).sort_values(
        ["n_targets_any", "total_raw_occurrences", "gene"],
        ascending=[False, False, True],
    ) if gene_freq_rows else pd.DataFrame(
        columns=[
            "gene", "n_targets_up", "n_targets_down", "n_targets_any", "n_targets_within_overlap",
            "has_within_target_overlap", "total_raw_up_occurrences", "total_raw_down_occurrences",
            "total_raw_occurrences", "cross_target_pattern", "in_priority_panel",
            "in_tokenizer_added", "in_kg_sentences", "targets_up", "targets_down",
            "targets_within_overlap", "evidence_type",
        ]
    )
    target_qc_df = pd.DataFrame(target_qc_rows)
    dup_df = pd.DataFrame(dup_rows) if dup_rows else pd.DataFrame(
        columns=["fold_index", "library_target_symbol", "direction", "gene", "occurrences", "excess_duplicates", "parsed_list_positions"]
    )
    trunc_df = pd.DataFrame(trunc_rows)
    parsing_df = pd.DataFrame(parsing_rows) if parsing_rows else pd.DataFrame(
        columns=[
            "fold_index", "library_target_symbol", "direction", "token_position",
            "is_last_token_in_output", "raw_token", "symbol", "in_nalm6_21501",
            "in_tokenizer_added", "in_kg_sentences", "classification",
        ]
    )

    # Write CSV tables
    _write_csv(reports_dir / "phase28_target_qc.csv", target_qc_rows, list(target_qc_df.columns))
    _write_csv(reports_dir / "phase28_duplicate_symbols.csv", dup_rows, list(dup_df.columns))
    _write_csv(reports_dir / "phase28_truncation_audit.csv", trunc_rows, list(trunc_df.columns))
    _write_csv(reports_dir / "phase28_parsing_audit.csv", parsing_rows, list(parsing_df.columns))
    gene_freq_df.to_csv(reports_dir / "phase28_gene_frequency.csv", index=False)

    # Generate all 6 required 300-DPI figures
    fig_paths = generate_phase28_figures(
        target_qc_df=target_qc_df,
        truncation_df=trunc_df,
        gene_freq_df=gene_freq_df,
        figures_dir=figures_dir,
    )

    # Re-hash original input ZIP to prove immutability
    post_sha = sha256_file(input_zip)
    post_bytes = int(input_zip.stat().st_size)
    input_unchanged = (post_sha == bundle["input_zip_sha256_pre"]) and (post_bytes == bundle["input_zip_bytes"])
    if not input_unchanged:
        raise RuntimeError("Input Phase 27 ZIP changed during read-only Phase 28 analysis!")

    dropped_in_tok = int((parsing_df["classification"] == "DROPPED_NOT_IN_NALM6_MATRIX_BUT_IN_TOKENIZER").sum()) if not parsing_df.empty else 0
    dropped_none = int((parsing_df["classification"] == "DROPPED_NOT_IN_ANY_LOCAL_VOCAB").sum()) if not parsing_df.empty else 0
    non_sign_total = int((parsing_df["classification"] == "NON_SIGN_TOKEN").sum()) if not parsing_df.empty else 0
    dropped_signed_total = int((parsing_df["classification"].str.startswith("DROPPED_")).sum()) if not parsing_df.empty else 0

    st_load = bundle["status_json"].get("load_info") or {}
    st_dp = st_load.get("device_placement") or {}
    has_targets_dir = any(n.startswith("targets/") for n in bundle["zip_entries"])
    exec_note = (
        f"Ran with single_best_gpu / cuda_devices_used={st_dp.get('cuda_devices_used')} / "
        f"multi_gpu_sharding_active={st_dp.get('multi_gpu_sharding_active')}; "
        f"per-target checkpoint subdir present in ZIP={has_targets_dir} "
        "(pre-76eabf0 notebook wrapper paired with single_best_gpu bundle)."
        if not has_targets_dir
        else f"Ran with single_best_gpu / cuda_devices_used={st_dp.get('cuda_devices_used')} and per-target checkpoints present."
    )

    summary: dict[str, Any] = {
        "phase": "phase28",
        "generated_utc": utc_now_iso(),
        "model_id": EXPECTED_MODEL_ID,
        "model_revision": EXPECTED_REVISION,
        "scientific_disclaimer": SCIENTIFIC_DISCLAIMER,
        "phase27_validator_status": p27_val["status"],
        "phase27_validator_errors": p27_val.get("errors", []),
        "zip_crc_ok": bundle["zip_crc_ok"],
        "manifest_ok": bundle["manifest_ok"],
        "manifest_verified_count": sum(1 for c in bundle["manifest_checks"] if c["ok"]),
        "manifest_total_count": len(bundle["manifest_checks"]),
        "n_records": len(rows),
        "n_unique_targets": len(seen_targets),
        "prompt_hashes_matched_count": prompt_hashes_matched,
        "zero_nk_count": zero_nk_count,
        "valid_condition_count": valid_cond_count,
        "decoder_mismatch_enforced_count": decoder_mismatch_count,
        "finite_logits_count": finite_logits_count,
        "potentially_truncated_count": int(trunc_df["potentially_truncated"].sum()),
        "gate2_truncated_count": int((trunc_df["potentially_truncated"] & (trunc_df["max_new_tokens"] == 512)).sum()),
        "zero_down_early_stop_count": int(trunc_df["zero_down_early_stop"].sum()),
        "targets_with_duplicates_count": int((target_qc_df["duplicate_excess_total"] > 0).sum()),
        "total_duplicate_excess_up": int(target_qc_df["duplicate_excess_up"].sum()),
        "total_duplicate_excess_down": int(target_qc_df["duplicate_excess_down"].sum()),
        "targets_with_vocab_drops_count": int((target_qc_df["parsing_dropped_token_count"] > 0).sum()),
        "total_dropped_signed_tokens": dropped_signed_total,
        "dropped_in_tokenizer_count": dropped_in_tok,
        "dropped_not_in_any_vocab_count": dropped_none,
        "total_non_sign_tokens": non_sign_total,
        "reparse_mismatch_count": reparse_mismatch_count,
        "n_unique_emitted_genes_any": len(all_genes),
        "n_unique_emitted_genes_up": len(gene_up_targets),
        "n_unique_emitted_genes_down": len(gene_dn_targets),
        "within_target_overlap_events": len(within_overlap_events),
        "within_target_overlaps": within_overlap_events,
        "qc_tier_counts": {k: int(v) for k, v in target_qc_df["qc_tier"].value_counts().items()},
        "reference_vocabularies": {
            k: {fk: fv for fk, fv in v.items() if fk != "genes"}
            for k, v in vocabs.items()
            if isinstance(v, dict)
        },
        "vocabulary_limitations": vocabs["limitations"],
        "execution_provenance_note": exec_note,
        "figures": [fp.name for fp in fig_paths],
    }
    (reports_dir / "phase28_qc_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=True) + "\n", encoding="utf-8"
    )

    # Placeholder provenance object (filled with exact output hashes after report is written)
    prov_stub: dict[str, Any] = {
        "phase": "phase28",
        "generated_utc": summary["generated_utc"],
        "budget_inr": 0,
        "cellgemma_inference_rerun": False,
        "weights_downloaded": False,
        "phases_0_to_27_modified": False,
        "input_artifact": {
            "path": str(input_zip),
            "bytes": bundle["input_zip_bytes"],
            "sha256_pre": bundle["input_zip_sha256_pre"],
            "sha256_post": post_sha,
            "unchanged_after_analysis": input_unchanged,
            "outputs_jsonl_sha256": bundle["jsonl_sha256"],
            "bundle_manifest_sha256_in_status": bundle["status_json"].get("bundle_manifest_sha256"),
            "manifest_checks": bundle["manifest_checks"],
            "zip_entries": bundle["zip_entries"],
        },
        "prompts_reference": {
            "path": str(prompts_jsonl),
            "exists": prompts_jsonl.exists(),
            "sha256": sha256_file(prompts_jsonl) if prompts_jsonl.exists() else None,
        },
        "reference_vocabularies": summary["reference_vocabularies"],
        "scientific_disclaimer": SCIENTIFIC_DISCLAIMER,
    }

    _write_markdown_report(
        out_path=reports_dir / "phase28_qc_report.md",
        summary=summary,
        target_qc_df=target_qc_df,
        dup_df=dup_df,
        trunc_df=trunc_df,
        parsing_df=parsing_df,
        gene_freq_df=gene_freq_df,
        prov=prov_stub,
    )

    # Hash every generated Phase 28 artifact (excluding provenance report itself)
    prov_path = reports_dir / "phase28_provenance_report.json"
    outputs_hashes: list[dict[str, Any]] = []
    for fp in sorted(reports_dir.rglob("*")):
        if fp.is_file() and fp != prov_path:
            try:
                rel = fp.resolve().relative_to(ROOT.resolve()).as_posix()
            except ValueError:
                rel = fp.relative_to(reports_dir).as_posix()
            outputs_hashes.append(
                {
                    "path": rel,
                    "bytes": int(fp.stat().st_size),
                    "sha256": sha256_file(fp),
                }
            )
    prov_stub["generated_artifacts_count"] = len(outputs_hashes)
    prov_stub["generated_artifacts"] = outputs_hashes
    prov_path.write_text(json.dumps(prov_stub, indent=2, ensure_ascii=True) + "\n", encoding="utf-8")

    return {"summary": summary, "provenance": prov_stub, "figures": fig_paths}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Run isolated read-only Phase 28 QC on Phase 27 CellGemma outputs.")
    parser.add_argument("--input-zip", type=Path, default=DEFAULT_INPUT_ZIP)
    parser.add_argument("--reports-dir", type=Path, default=DEFAULT_REPORTS_DIR)
    args = parser.parse_args(argv)
    res = run_phase28_qc(input_zip=args.input_zip, reports_dir=args.reports_dir)
    s = res["summary"]
    print(
        f"Phase 28 QC complete: {s['n_records']} targets | tiers={s['qc_tier_counts']} | "
        f"potentially_truncated={s['potentially_truncated_count']} | dropped_tokens={s['total_dropped_signed_tokens']} | "
        f"within_overlaps={s['within_target_overlaps']} | figures={len(s['figures'])}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
