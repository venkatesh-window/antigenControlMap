"""Phase 26: Official CellGemma Stage 1 prompt preparation, visibility audit, and guarded GPU runner.

Strictly isolated from src/cellgemma/decoder_registry.py, src/cellgemma/inference_engine.py,
and all B-ALL eligibility gates. Uses ONLY verified CROPseq_NALM6_noNK monoculture outputs
from Phase 25 (zero NK co-culture cells). Never fabricates Stage 1 outputs, perturbation tokens,
or random embeddings.
"""

from __future__ import annotations

import argparse
import csv
import ctypes
import hashlib
import json
import math
import platform
import shutil
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np

from src.cellgemma.decoder_registry import DEFAULT_MODEL_REVISION, MODEL_ID
from src.cellgemma.input_formatter import (
    OFFICIAL_CELLGEMMA_PREAMBLE,
    build_cellgemma_prompt,
    wrap_gemma4_non_conversational_turn,
)
from src.cellgemma.perturbation_adapter import format_genetic_knockdown

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_CACHE_NPZ = ROOT / "data/processed/phase25/nalm6_noNK_pseudobulk_cache.npz"
DEFAULT_CACHE_META = ROOT / "data/processed/phase25/nalm6_noNK_pseudobulk_meta.json"
DEFAULT_KG_JSON = ROOT / "data/raw/reference/cellgemma/kg_sentences.json"
DEFAULT_TOKENIZER_JSON = ROOT / "data/raw/reference/cellgemma/tokenizer.json"
DEFAULT_JURKAT_MD_JSON = ROOT / "data/raw/reference/cellgemma/decoders/jurkat/mean_delta_global.json"
DEFAULT_PROMPTS_OUT = ROOT / "data/processed/phase26/nalm6_noNK_stage1_prompts.jsonl"
DEFAULT_REPORTS_DIR = ROOT / "reports/phase26"

# Documented HGNC symbol mapping: library sgRNA target label -> current symbol in
# NALM6 expression matrix, CellGemma kg_sentences.json, and tokenizer.json.
LIBRARY_TO_HGNC_ALIAS: dict[str, str] = {
    "KIAA0922": "TMEM131L",
}

PRIORITY_PANEL_17: tuple[str, ...] = (
    "CD19",
    "CD22",
    "MS4A1",
    "CD79A",
    "CD72",
    "CD276",
    "CD33",
    "CD81",
    "PAX5",
    "EBF1",
    "ZNF143",
    "NUDT21",
    "SRSF3",
    "SPPL3",
    "BTK",
    "IKZF1",
    "ZNF217",
)

OFFICIAL_TOP_K = 1000
MIN_FREE_VRAM_GIB = 13.5
MIN_FREE_DISK_GIB = 18.0
DEFAULT_SMOKE_TARGET = "JAK1"


def sha256_file(path: Path) -> str:
    """Compute hex SHA-256 checksum for a file without loading it all into RAM."""
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_text(text: str) -> str:
    """Compute hex SHA-256 checksum of UTF-8 text."""
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def resolve_hgnc_symbol(library_symbol: str) -> str:
    """Resolve documented legacy library target symbol to canonical HGNC symbol."""
    sym = str(library_symbol).strip().upper()
    return LIBRARY_TO_HGNC_ALIAS.get(sym, sym)


def _rank_desc(values: np.ndarray, genes: list[str], mask: np.ndarray | None = None) -> dict[str, int]:
    """Return 1-based descending expression rank map with deterministic mergesort tie-breaking."""
    if mask is None:
        idxs = np.arange(len(genes))
    else:
        idxs = np.where(mask)[0]
    order = idxs[np.argsort(-values[idxs], kind="mergesort")]
    return {genes[int(i)].upper(): rank + 1 for rank, i in enumerate(order)}


def _load_tokenizer_gene_index(tokenizer_path: Path) -> tuple[dict[str, int], dict[str, int]]:
    """Load plain added_tokens and key SentencePiece sign tokens from cached tokenizer.json."""
    tok = json.loads(tokenizer_path.read_text(encoding="utf-8"))
    vocab = tok["model"]["vocab"]
    added_map = {str(a["content"]): int(a["id"]) for a in tok.get("added_tokens", [])}
    sign_tokens = {
        s: int(vocab[s])
        for s in ("\u2581+", "\u2581-", "+", "-")
        if s in vocab
    }
    return added_map, sign_tokens


def _load_kg_sentences(kg_path: Path) -> dict[str, str]:
    """Load official CellGemma kg_sentences.json without downloading."""
    raw = json.loads(kg_path.read_text(encoding="utf-8"))
    return {str(k).upper(): str(v).strip() for k, v in raw.items()}


def parse_official_residual_tokens(text: str, valid_genes: set[str]) -> tuple[list[str], list[str]]:
    """Parse Stage 1 '+GENE' / '-GENE' tokens following official google/cellgemma-e4b README.md.

    Preserves rank ordering and discards tokens absent from valid_genes. Does NOT deduplicate
    silently beyond caller inspection, matching README.md's parse_genes() verbatim semantics.
    """
    valid_upper = {g.upper() for g in valid_genes}
    tokens = str(text).split()
    up = [t[1:].upper() for t in tokens if t.startswith("+") and t[1:].upper() in valid_upper]
    down = [t[1:].upper() for t in tokens if t.startswith("-") and t[1:].upper() in valid_upper]
    return up, down


def load_nonk_cache(
    npz_path: Path = DEFAULT_CACHE_NPZ,
    meta_path: Path = DEFAULT_CACHE_META,
) -> tuple[dict[str, Any], dict[str, np.ndarray]]:
    """Load Phase 25 CROPseq_NALM6_noNK pseudobulk cache with strict no-NK safeguards."""
    meta = json.loads(meta_path.read_text(encoding="utf-8"))
    if meta.get("condition_used") != "CROPseq_NALM6_noNK":
        raise ValueError(f"Refusing non-noNK condition: {meta.get('condition_used')!r}")
    if int(meta.get("nk_coculture_cells_included", -1)) != 0:
        raise ValueError(f"NK co-culture cells must be 0, got {meta.get('nk_coculture_cells_included')!r}")
    with np.load(npz_path, allow_pickle=False) as npz:
        arrays = {k: np.array(npz[k]) for k in npz.files}
    if arrays["delta_mat"].shape[0] != 17:
        raise ValueError(f"Expected 17 perturbation targets, got {arrays['delta_mat'].shape[0]}")
    if not np.isfinite(arrays["ctrl_mean"]).all() or not np.isfinite(arrays["delta_mat"]).all():
        raise ValueError("Non-finite values detected in NALM6 noNK pseudobulk cache.")
    return meta, arrays


def build_phase26_stage1_package(
    *,
    npz_path: Path = DEFAULT_CACHE_NPZ,
    meta_path: Path = DEFAULT_CACHE_META,
    kg_path: Path = DEFAULT_KG_JSON,
    tokenizer_path: Path = DEFAULT_TOKENIZER_JSON,
    jurkat_md_path: Path = DEFAULT_JURKAT_MD_JSON,
    prompts_out: Path = DEFAULT_PROMPTS_OUT,
    reports_dir: Path = DEFAULT_REPORTS_DIR,
    top_k: int = OFFICIAL_TOP_K,
) -> dict[str, Any]:
    """Generate leakage-free Stage 1 prompt JSONL and visibility/target audit tables."""
    meta, arrays = load_nonk_cache(npz_path, meta_path)
    kg_map = _load_kg_sentences(kg_path)
    added_map, sign_tokens = _load_tokenizer_gene_index(tokenizer_path)

    genes = [str(g).upper() for g in arrays["gene_names"]]
    gene_to_idx = {g: i for i, g in enumerate(genes)}
    targets = [str(t).upper() for t in arrays["targets"]]
    ctrl_mean = arrays["ctrl_mean"].astype(np.float64)
    delta_mat = arrays["delta_mat"].astype(np.float64)
    cell_counts = [int(x) for x in arrays["target_cell_counts"]]
    sgrna_counts = [int(x) for x in arrays["target_sgrna_counts"]]

    tok_mask = np.array([g in added_map for g in genes], dtype=bool)
    tok_indices = np.where(tok_mask)[0]
    tok_genes = [genes[int(i)] for i in tok_indices]
    tok_ctrl = ctrl_mean[tok_indices]
    tok_deltas = delta_mat[:, tok_indices]

    has_jurkat = jurkat_md_path.exists()
    if has_jurkat:
        jmd_raw = json.loads(jurkat_md_path.read_text(encoding="utf-8"))
        jmd = {str(k).upper(): float(v) for k, v in jmd_raw.items()}
        j_mask = np.array([g in jmd for g in genes], dtype=bool)
        j_delta_vec = np.array([jmd.get(g, 0.0) for g in genes], dtype=np.float64)
        j_mg = np.maximum(0.0, ctrl_mean + j_delta_vec)
        rank_j_src = _rank_desc(ctrl_mean, genes, j_mask)
        rank_j_mg = _rank_desc(j_mg, genes, j_mask)
        n_jurkat_shared = int(j_mask.sum())
    else:
        j_mask = np.zeros(len(genes), dtype=bool)
        rank_j_src = {}
        rank_j_mg = {}
        n_jurkat_shared = 0

    rank_all_src = _rank_desc(ctrl_mean, genes)
    rank_tok_src = _rank_desc(ctrl_mean, genes, tok_mask)

    # Leakage-free LOTO mean_global baseline per held-out target (never includes held-out row).
    n_targets = len(targets)
    loto_mg_ranks_all: dict[str, list[int]] = {g: [] for g in PRIORITY_PANEL_17}
    loto_mg_ranks_tok: dict[str, list[int]] = {g: [] for g in PRIORITY_PANEL_17}

    prompts_out.parent.mkdir(parents=True, exist_ok=True)
    reports_dir.mkdir(parents=True, exist_ok=True)

    prompt_records: list[dict[str, Any]] = []
    target_audit_rows: list[dict[str, Any]] = []

    for fold_idx, lib_target in enumerate(targets):
        hgnc_sym = resolve_hgnc_symbol(lib_target)
        if hgnc_sym not in gene_to_idx:
            raise KeyError(f"Resolved target {hgnc_sym!r} (from {lib_target!r}) absent from NALM6 gene matrix.")
        pert_fragment, err = format_genetic_knockdown(hgnc_sym, kg_map)
        if pert_fragment is None:
            raise ValueError(f"Missing official KG sentence for {lib_target!r} (resolved {hgnc_sym!r}): {err}")

        keep = np.ones(n_targets, dtype=bool)
        keep[fold_idx] = False
        assert not bool(keep[fold_idx]), "Held-out target must never enter LOTO mean_delta."
        train_targets_used = [targets[j] for j in range(n_targets) if keep[j]]

        # Full-matrix LOTO baseline (for visibility audit across all 21,501 genes)
        loto_mean_delta_all = delta_mat[keep].mean(axis=0)
        loto_baseline_all = np.maximum(0.0, ctrl_mean + loto_mean_delta_all)
        r_mg_all = _rank_desc(loto_baseline_all, genes)

        # Tokenizer-matched LOTO baseline (used in official Stage 1 prompt construction)
        loto_mean_delta_tok = tok_deltas[keep].mean(axis=0)
        loto_baseline_tok = np.maximum(0.0, tok_ctrl + loto_mean_delta_tok)
        r_mg_tok = _rank_desc(loto_baseline_tok, tok_genes)

        for g in PRIORITY_PANEL_17:
            loto_mg_ranks_all[g].append(r_mg_all[g])
            loto_mg_ranks_tok[g].append(r_mg_tok[g])

        prompt_body = build_cellgemma_prompt(
            perturbation_text=pert_fragment,
            genes=tok_genes,
            ctrl_expr=tok_ctrl,
            baseline_expr=loto_baseline_tok,
            top_k=top_k,
        )
        wrapped_prompt = wrap_gemma4_non_conversational_turn(prompt_body)

        # Parse back exact top-k gene lists embedded in prompt for auditable visibility flags
        src_line = prompt_body.split("Source: ", 1)[1].split("\n\nMean Global prediction:", 1)[0]
        mg_line = prompt_body.split("Mean Global prediction: ", 1)[1].split("\nTarget:", 1)[0]
        src_genes = src_line.split()
        mg_genes = mg_line.split()
        src_set = set(src_genes)
        mg_set = set(mg_genes)

        t_gidx = gene_to_idx[hgnc_sym]
        self_delta = float(delta_mat[fold_idx, t_gidx])
        kg_text = kg_map[hgnc_sym]

        prompt_records.append(
            {
                "fold_index": fold_idx,
                "library_target_symbol": lib_target,
                "resolved_hgnc_symbol": hgnc_sym,
                "alias_applied": lib_target != hgnc_sym,
                "condition_used": "CROPseq_NALM6_noNK",
                "nk_coculture_cells_included": 0,
                "control_nt_cells": int(meta["n_control_nt_cells"]),
                "target_perturbed_cells": cell_counts[fold_idx],
                "target_sgrna_count": sgrna_counts[fold_idx],
                "model_id": MODEL_ID,
                "model_revision": DEFAULT_MODEL_REVISION,
                "baseline_mode": "nalm6_noNK_loto_mean_global_tok_matched",
                "b_all_context_note": "Expression baseline is genuine CROPseq_NALM6_noNK; official CellGemma Stage 1 has zero B-ALL-matched Stage 2 ExpressionDecoders.",
                "held_out_target_excluded_from_mean_global": lib_target not in train_targets_used,
                "train_targets_used_for_mean_global": train_targets_used,
                "n_gene_universe": len(tok_genes),
                "top_k": top_k,
                "n_source_genes": len(src_genes),
                "n_mean_global_genes": len(mg_genes),
                "source_top_k_sha256": sha256_text(src_line),
                "mean_global_top_k_sha256": sha256_text(mg_line),
                "cd19_in_source_top_k": "CD19" in src_set,
                "cd19_in_mean_global_top_k": "CD19" in mg_set,
                "target_self_in_source_top_k": hgnc_sym in src_set,
                "priority_genes_in_source_top_k": [g for g in PRIORITY_PANEL_17 if g in src_set],
                "kg_sentence_char_len": len(kg_text),
                "kg_sentence_sha256": sha256_text(kg_text),
                "tokenizer_added_token_id": added_map[hgnc_sym],
                "wrapped_prompt_char_len": len(wrapped_prompt),
                "wrapped_prompt_sha256": sha256_text(wrapped_prompt),
                "wrapped_prompt": wrapped_prompt,
            }
        )

        target_audit_rows.append(
            {
                "fold_index": fold_idx,
                "library_target_symbol": lib_target,
                "resolved_hgnc_symbol": hgnc_sym,
                "alias_applied": lib_target != hgnc_sym,
                "perturbed_cells": cell_counts[fold_idx],
                "sgrna_count": sgrna_counts[fold_idx],
                "ctrl_mean_log1p_cp10k": round(float(ctrl_mean[t_gidx]), 6),
                "self_delta_log1p_cp10k": round(self_delta, 6),
                "kg_sentence_chars": len(kg_text),
                "kg_present_verbatim": lib_target in kg_map,
                "kg_present_resolved": hgnc_sym in kg_map,
                "tokenizer_added_verbatim": lib_target in added_map,
                "tokenizer_added_resolved": hgnc_sym in added_map,
                "tokenizer_token_id": added_map[hgnc_sym],
                "rank_all_21501": rank_all_src[hgnc_sym],
                "rank_tok_matched": rank_tok_src[hgnc_sym],
                "rank_jurkat_shared_ooc": rank_j_src.get(hgnc_sym, ""),
                "visible_top1000_tok_source": rank_tok_src[hgnc_sym] <= top_k,
                "visible_top1000_all_source": rank_all_src[hgnc_sym] <= top_k,
            }
        )

    # Write prompts JSONL
    with prompts_out.open("w", encoding="utf-8", newline="\n") as fh:
        for rec in prompt_records:
            fh.write(json.dumps(rec, ensure_ascii=True) + "\n")

    # Write target audit CSV
    target_csv = reports_dir / "phase26_nalm6_target_audit.csv"
    with target_csv.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(target_audit_rows[0].keys()))
        writer.writeheader()
        writer.writerows(target_audit_rows)

    # Write priority-17 visibility CSV
    vis_rows: list[dict[str, Any]] = []
    for g in PRIORITY_PANEL_17:
        gidx = gene_to_idx[g]
        mg_all_vals = loto_mg_ranks_all[g]
        mg_tok_vals = loto_mg_ranks_tok[g]
        vis_rows.append(
            {
                "gene": g,
                "ctrl_mean_log1p_cp10k": round(float(ctrl_mean[gidx]), 6),
                "in_tokenizer_added_tokens": g in added_map,
                "tokenizer_token_id": added_map.get(g, ""),
                "in_kg_sentences": g in kg_map,
                "rank_all_21501_source": rank_all_src[g],
                "visible_top1000_all_source": rank_all_src[g] <= top_k,
                "rank_tok_matched_source": rank_tok_src.get(g, ""),
                "visible_top1000_tok_source": (g in rank_tok_src and rank_tok_src[g] <= top_k),
                "noNK_loto_mg_all_min_rank": min(mg_all_vals),
                "noNK_loto_mg_all_max_rank": max(mg_all_vals),
                "noNK_loto_mg_tok_min_rank": min(mg_tok_vals),
                "noNK_loto_mg_tok_max_rank": max(mg_tok_vals),
                "visible_top1000_any_loto_mg_tok": min(mg_tok_vals) <= top_k,
                "rank_jurkat_shared_ooc_source": rank_j_src.get(g, ""),
                "visible_top1000_jurkat_shared_ooc": (g in rank_j_src and rank_j_src[g] <= top_k),
                "rank_jurkat_ooc_mean_global": rank_j_mg.get(g, ""),
                "jurkat_context_label": "OUT_OF_CONTEXT_T_ALL" if has_jurkat else "NOT_CACHED",
            }
        )

    vis_csv = reports_dir / "phase26_target_visibility.csv"
    with vis_csv.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(vis_rows[0].keys()))
        writer.writeheader()
        writer.writerows(vis_rows)

    return {
        "n_prompts": len(prompt_records),
        "n_genes_all": len(genes),
        "n_genes_tok_matched": int(tok_mask.sum()),
        "n_genes_jurkat_shared": n_jurkat_shared,
        "n_positive_ctrl_all": int((ctrl_mean > 0).sum()),
        "n_positive_ctrl_tok": int((tok_ctrl > 0).sum()),
        "sign_tokens_vocab_ids": sign_tokens,
        "prompts_path": str(prompts_out),
        "target_audit_csv": str(target_csv),
        "visibility_csv": str(vis_csv),
        "priority_visible_tok_source": [r["gene"] for r in vis_rows if r["visible_top1000_tok_source"]],
        "priority_visible_all_source": [r["gene"] for r in vis_rows if r["visible_top1000_all_source"]],
        "priority_visible_jurkat_ooc_source": [
            r["gene"] for r in vis_rows if r["visible_top1000_jurkat_shared_ooc"]
        ],
        "cd19_ranks": next(r for r in vis_rows if r["gene"] == "CD19"),
        "alias_map": LIBRARY_TO_HGNC_ALIAS,
        "official_preamble_sha256": sha256_text(OFFICIAL_CELLGEMMA_PREAMBLE),
    }


def _windows_ram_gib() -> tuple[float | None, float | None]:
    """Query free/total physical RAM in GiB on Windows or POSIX."""
    if sys.platform == "win32":
        try:
            class MEMORYSTATUSEX(ctypes.Structure):
                _fields_ = [
                    ("dwLength", ctypes.c_ulong),
                    ("dwMemoryLoad", ctypes.c_ulong),
                    ("ullTotalPhys", ctypes.c_ulonglong),
                    ("ullAvailPhys", ctypes.c_ulonglong),
                    ("ullTotalPageFile", ctypes.c_ulonglong),
                    ("ullAvailPageFile", ctypes.c_ulonglong),
                    ("ullTotalVirtual", ctypes.c_ulonglong),
                    ("ullAvailVirtual", ctypes.c_ulonglong),
                    ("sullAvailExtendedVirtual", ctypes.c_ulonglong),
                ]

            ms = MEMORYSTATUSEX()
            ms.dwLength = ctypes.sizeof(MEMORYSTATUSEX)
            ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(ms))
            return round(ms.ullAvailPhys / 1024**3, 2), round(ms.ullTotalPhys / 1024**3, 2)
        except Exception:
            return None, None
    try:
        meminfo = {}
        for line in Path("/proc/meminfo").read_text(encoding="utf-8").splitlines():
            parts = line.split()
            if len(parts) >= 2:
                meminfo[parts[0].rstrip(":")] = int(parts[1])
        avail = meminfo.get("MemAvailable")
        total = meminfo.get("MemTotal")
        return (
            round(avail / 1024**2, 2) if avail is not None else None,
            round(total / 1024**2, 2) if total is not None else None,
        )
    except Exception:
        return None, None


def inspect_runtime_preflight(
    models_cache_dir: Path | None = None,
    *,
    min_free_vram_gib: float = MIN_FREE_VRAM_GIB,
    min_free_disk_gib: float = MIN_FREE_DISK_GIB,
    allow_working_dir_cache: bool = False,
) -> dict[str, Any]:
    """Check hardware and packages strictly before any model download."""
    blockers: list[str] = []
    pkg_versions: dict[str, str | None] = {}
    for pkg in ("torch", "transformers", "bitsandbytes", "accelerate", "safetensors", "huggingface_hub"):
        try:
            mod = __import__(pkg)
            pkg_versions[pkg] = str(getattr(mod, "__version__", "installed"))
        except Exception:
            pkg_versions[pkg] = None

    cuda_available = False
    gpu_name = None
    gpu_count = 0
    free_vram_gib = None
    total_vram_gib = None
    compute_capability = None

    try:
        import torch

        cuda_available = bool(torch.cuda.is_available())
        if cuda_available:
            gpu_count = int(torch.cuda.device_count())
            gpu_name = str(torch.cuda.get_device_name(0))
            cap = torch.cuda.get_device_capability(0)
            compute_capability = f"{cap[0]}.{cap[1]}"
            free_b, total_b = torch.cuda.mem_get_info(0)
            free_vram_gib = round(free_b / 1024**3, 2)
            total_vram_gib = round(total_b / 1024**3, 2)
            if free_vram_gib < min_free_vram_gib:
                blockers.append(
                    f"INSUFFICIENT_VRAM ({free_vram_gib} GiB free < {min_free_vram_gib} GiB required)"
                )
        else:
            blockers.append("NO_CUDA_GPU_AVAILABLE")
    except Exception as exc:
        blockers.append(f"TORCH_CHECK_FAILED ({type(exc).__name__}: {exc})")

    if pkg_versions.get("transformers") is None:
        blockers.append("MISSING_TRANSFORMERS")
    else:
        try:
            from transformers import Gemma4ForCausalLM  # noqa: F401
        except Exception as exc:
            blockers.append(f"MISSING_GEMMA4_ARCHITECTURE ({type(exc).__name__}: {exc})")

    if pkg_versions.get("bitsandbytes") is None:
        blockers.append("MISSING_BITS_AND_BYTES")
    if pkg_versions.get("accelerate") is None:
        blockers.append("MISSING_ACCELERATE")
    if pkg_versions.get("safetensors") is None:
        blockers.append("MISSING_SAFETENSORS")

    ram_free_gib, ram_total_gib = _windows_ram_gib()
    disk_target = models_cache_dir if models_cache_dir is not None else ROOT
    check_path = disk_target if disk_target.exists() else disk_target.parent
    disk = shutil.disk_usage(check_path if check_path.exists() else ROOT)
    disk_free_gib = round(disk.free / 1024**3, 2)
    disk_total_gib = round(disk.total / 1024**3, 2)
    if disk_free_gib < min_free_disk_gib:
        blockers.append(f"INSUFFICIENT_DISK ({disk_free_gib} GiB free < {min_free_disk_gib} GiB required)")

    if models_cache_dir is not None and not allow_working_dir_cache:
        resolved = str(models_cache_dir.resolve()).replace("\\", "/")
        if "/kaggle/working" in resolved:
            blockers.append("CACHE_DIR_INSIDE_KAGGLE_WORKING_USE_KAGGLE_TMP")

    return {
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "model_id": MODEL_ID,
        "model_revision": DEFAULT_MODEL_REVISION,
        "python_version": sys.version.split()[0],
        "platform": platform.platform(),
        "packages": pkg_versions,
        "cuda_available": cuda_available,
        "gpu_count": gpu_count,
        "gpu_name": gpu_name,
        "compute_capability": compute_capability,
        "free_vram_gib": free_vram_gib,
        "total_vram_gib": total_vram_gib,
        "ram_free_gib": ram_free_gib,
        "ram_total_gib": ram_total_gib,
        "disk_check_path": str(check_path),
        "disk_free_gib": disk_free_gib,
        "disk_total_gib": disk_total_gib,
        "eligible_for_stage1_4bit": len(blockers) == 0,
        "blockers": blockers,
    }


def _apply_t4_sm75_fp32_compat_patch(model: Any) -> dict[str, Any]:
    """Documented hardware-specific workaround for Turing SM 7.5 FP16 NaN overflow in 4-bit NF4.

    Reproduces verified Colab commit 0a82c40 telemetry: unpatched 4bit_nf4_fp16 produced
    1,975,680 NaN logits on Tesla T4; casting Gemma4TextMLP + per_layer_projection to FP32
    and lm_head input to weight.dtype produced 0 NaN / 0 Inf.
    """
    import types
    import torch
    import torch.nn.functional as F

    def fp32_safe_forward(self: Any, x: Any) -> Any:
        gate = self.act_fn(self.gate_proj(x)).float()
        up = self.up_proj(x).float()
        product = gate * up
        old_dtype = self.down_proj.compute_dtype
        try:
            self.down_proj.compute_dtype = torch.float32
            output = self.down_proj(product)
        finally:
            self.down_proj.compute_dtype = old_dtype
        return output

    mlp_count = 0
    ple_count = 0
    for layer in model.model.layers:
        layer.mlp.forward = types.MethodType(fp32_safe_forward, layer.mlp)
        mlp_count += 1
        if hasattr(layer, "per_layer_projection"):
            layer.per_layer_projection.compute_dtype = torch.float32
            ple_count += 1

    def safe_lm_head_forward(self: Any, hidden_states: Any) -> Any:
        hidden_states = hidden_states.to(self.weight.dtype)
        return F.linear(hidden_states, self.weight, self.bias)

    model.lm_head.forward = types.MethodType(safe_lm_head_forward, model.lm_head)
    return {
        "patch_applied": True,
        "patch_reason": "Turing SM 7.5 FP16 overflow workaround (hardware-specific, not general model correction)",
        "fp32_mlp_layers_patched": mlp_count,
        "fp32_per_layer_projections_patched": ple_count,
        "lm_head_dtype_cast_patched": True,
    }


def run_stage1_gpu_test(
    *,
    prompts_path: Path = DEFAULT_PROMPTS_OUT,
    reports_dir: Path = DEFAULT_REPORTS_DIR,
    models_cache_dir: Path = Path("/kaggle/tmp/hf_models_cache"),
    allow_download: bool = False,
    allow_working_dir_cache: bool = False,
    smoke_target: str = DEFAULT_SMOKE_TARGET,
    smoke_max_new_tokens: int = 256,
    full_max_new_tokens: int = 1024,
    temperature: float = 0.7,
    seed: int = 42,
    run_all_17: bool = False,
) -> dict[str, Any]:
    """Run guarded official Stage 1 inference test (refuses cleanly on local CPU or missing deps)."""
    reports_dir.mkdir(parents=True, exist_ok=True)
    status_path = reports_dir / "phase26_stage1_run_status.json"

    preflight = inspect_runtime_preflight(
        models_cache_dir=models_cache_dir,
        allow_working_dir_cache=allow_working_dir_cache,
    )
    if not preflight["eligible_for_stage1_4bit"]:
        status = {
            "status": "NOT_EXECUTED_LOCAL_NO_GPU"
            if not preflight["cuda_available"]
            else "NOT_EXECUTED_PREFLIGHT_BLOCKED",
            "stage1_gpu_executed": False,
            "weights_downloaded": False,
            "predictions_generated": 0,
            "fake_or_fallback_outputs_emitted": False,
            "preflight": preflight,
        }
        status_path.write_text(json.dumps(status, indent=2), encoding="utf-8")
        return status

    if not allow_download:
        status = {
            "status": "NOT_EXECUTED_DOWNLOAD_NOT_AUTHORIZED",
            "stage1_gpu_executed": False,
            "weights_downloaded": False,
            "predictions_generated": 0,
            "fake_or_fallback_outputs_emitted": False,
            "preflight": preflight,
            "note": "Pass --allow-download on Kaggle GPU T4 x2 to fetch pinned 14.40 GiB shards to ephemeral cache.",
        }
        status_path.write_text(json.dumps(status, indent=2), encoding="utf-8")
        return status

    # Genuine GPU execution path (only reachable on CUDA >= 13.5 GiB free with explicit --allow-download).
    import torch
    from transformers import AutoTokenizer, BitsAndBytesConfig, Gemma4ForCausalLM

    records = [
        json.loads(line)
        for line in prompts_path.read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]
    by_target = {r["library_target_symbol"]: r for r in records}
    if smoke_target.upper() not in by_target:
        raise ValueError(f"Smoke target {smoke_target!r} not found in {prompts_path}.")

    models_cache_dir.mkdir(parents=True, exist_ok=True)
    raw_out_path = reports_dir / "phase26_stage1_raw_outputs.jsonl"
    if DEFAULT_CACHE_NPZ.exists():
        with np.load(DEFAULT_CACHE_NPZ, allow_pickle=False) as npz:
            nalm6_gene_vocab = {str(g).upper() for g in npz["gene_names"]}
    else:
        nalm6_gene_vocab = set()

    t0 = time.time()
    pre_free, _ = torch.cuda.mem_get_info(0)
    bnb_cfg = BitsAndBytesConfig(
        load_in_4bit=True,
        bnb_4bit_quant_type="nf4",
        bnb_4bit_compute_dtype=torch.float16,
        bnb_4bit_use_double_quant=True,
    )
    tokenizer = AutoTokenizer.from_pretrained(
        MODEL_ID,
        revision=DEFAULT_MODEL_REVISION,
        cache_dir=str(models_cache_dir),
    )
    if not nalm6_gene_vocab:
        # Fallback if pseudobulk cache is absent: restrict to non-bracket added gene tokens.
        nalm6_gene_vocab = {
            str(tok_obj.content).upper()
            for tok_obj in tokenizer.added_tokens_decoder.values()
            if not str(tok_obj.content).startswith("<")
        }
    gene_vocab = nalm6_gene_vocab
    model = Gemma4ForCausalLM.from_pretrained(
        MODEL_ID,
        revision=DEFAULT_MODEL_REVISION,
        cache_dir=str(models_cache_dir),
        quantization_config=bnb_cfg,
        device_map={"": 0},
    ).eval()
    load_sec = round(time.time() - t0, 2)
    post_free, _ = torch.cuda.mem_get_info(0)

    patch_info: dict[str, Any] = {"patch_applied": False}
    if preflight.get("compute_capability") == "7.5":
        patch_info = _apply_t4_sm75_fp32_compat_patch(model)

    torch.manual_seed(seed)
    torch.cuda.manual_seed_all(seed)
    eot_id = tokenizer.convert_tokens_to_ids("<turn|>")
    eos_ids = [tid for tid in (tokenizer.eos_token_id, eot_id) if tid is not None and tid >= 0]

    def _run_one(rec: dict[str, Any], max_new_tokens: int, check_logits: bool) -> dict[str, Any]:
        ts = time.time()
        inputs = tokenizer(
            rec["wrapped_prompt"],
            return_tensors="pt",
            add_special_tokens=False,
        ).to(model.device)
        nan_count = 0
        inf_count = 0
        if check_logits:
            with torch.inference_mode():
                fwd = model(**inputs, use_cache=False)
                logits = fwd.logits
                nan_count = int(torch.isnan(logits).sum().item())
                inf_count = int(torch.isinf(logits).sum().item())
                if nan_count > 0 or inf_count > 0:
                    raise RuntimeError(
                        f"Non-finite logits detected on {rec['library_target_symbol']}: nan={nan_count}, inf={inf_count}"
                    )
        with torch.inference_mode():
            out_ids = model.generate(
                **inputs,
                max_new_tokens=max_new_tokens,
                do_sample=True,
                temperature=temperature,
                pad_token_id=tokenizer.pad_token_id,
                eos_token_id=eos_ids,
            )
        gen_only = out_ids[0, inputs["input_ids"].shape[1]:]
        gen_text = tokenizer.decode(gen_only, skip_special_tokens=True).strip()
        up, down = parse_official_residual_tokens(gen_text, gene_vocab)
        peak_alloc_gib = round(torch.cuda.max_memory_allocated(0) / 1024**3, 2)
        return {
            "library_target_symbol": rec["library_target_symbol"],
            "resolved_hgnc_symbol": rec["resolved_hgnc_symbol"],
            "seed": seed,
            "temperature": temperature,
            "max_new_tokens": max_new_tokens,
            "input_token_count": int(inputs["input_ids"].shape[1]),
            "generated_token_count": int(gen_only.shape[0]),
            "logits_nan_count": nan_count,
            "logits_inf_count": inf_count,
            "parsed_up_count": len(up),
            "parsed_down_count": len(down),
            "parsed_up_genes": up,
            "parsed_down_genes": down,
            "cd19_emitted": ("CD19" in up) or ("CD19" in down),
            "raw_generated_text": gen_text,
            "peak_allocated_vram_gib": peak_alloc_gib,
            "elapsed_seconds": round(time.time() - ts, 2),
            "timestamp_utc": datetime.now(timezone.utc).isoformat(),
            "model_id": MODEL_ID,
            "model_revision": DEFAULT_MODEL_REVISION,
            "b_all_decoder_matched": False,
        }

    # Gate 1: single-target finite-logits + smoke generation before looping.
    executed: list[dict[str, Any]] = []
    try:
        gate1 = _run_one(by_target[smoke_target.upper()], smoke_max_new_tokens, check_logits=True)
        executed.append(gate1)
        if run_all_17:
            for rec in records:
                if rec["library_target_symbol"] == smoke_target.upper():
                    continue
                executed.append(_run_one(rec, full_max_new_tokens, check_logits=False))
    except Exception as exc:
        status = {
            "status": "FAILED_AT_RUNTIME",
            "stage1_gpu_executed": False,
            "weights_downloaded": True,
            "load_duration_seconds": load_sec,
            "patch_info": patch_info,
            "error": f"{type(exc).__name__}: {exc}",
            "completed_before_error": len(executed),
            "preflight": preflight,
        }
        status_path.write_text(json.dumps(status, indent=2), encoding="utf-8")
        return status

    with raw_out_path.open("w", encoding="utf-8", newline="\n") as fh:
        for row in executed:
            fh.write(json.dumps(row, ensure_ascii=True) + "\n")

    status = {
        "status": "EXECUTED_STAGE1_ALL_17" if run_all_17 else "EXECUTED_STAGE1_SMOKE_ONLY",
        "stage1_gpu_executed": True,
        "weights_downloaded": True,
        "load_duration_seconds": load_sec,
        "pre_load_free_vram_gib": round(pre_free / 1024**3, 2),
        "post_load_free_vram_gib": round(post_free / 1024**3, 2),
        "patch_info": patch_info,
        "predictions_generated": len(executed),
        "raw_outputs_path": str(raw_out_path),
        "raw_outputs_sha256": sha256_file(raw_out_path),
        "preflight": preflight,
        "note": "Stage 1 execution tests prompt conditioning only; zero B-ALL-matched official ExpressionDecoders exist.",
    }
    status_path.write_text(json.dumps(status, indent=2), encoding="utf-8")
    return status


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Phase 26 CellGemma Stage 1 prep and guarded GPU runner.")
    parser.add_argument("--execute-gpu", action="store_true", help="Run guarded GPU preflight/inference.")
    parser.add_argument("--allow-download", action="store_true", help="Explicitly allow 14.40 GiB shard download.")
    parser.add_argument("--run-all-17", action="store_true", help="After Gate 1 smoke test, run all 17 prompts.")
    parser.add_argument("--models-cache-dir", type=Path, default=Path("/kaggle/tmp/hf_models_cache"))
    parser.add_argument("--allow-working-dir-cache", action="store_true")
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args(argv)

    summary = build_phase26_stage1_package()
    print(f"Prepared {summary['n_prompts']} NALM6 noNK Stage 1 prompts -> {summary['prompts_path']}")
    print(f"Visible top-1000 (tok_matched Source): {summary['priority_visible_tok_source']}")
    print(f"Visible top-1000 (jurkat_shared OOC Source): {summary['priority_visible_jurkat_ooc_source']}")
    cd19 = summary["cd19_ranks"]
    print(
        f"CD19 ranks -> all_21501={cd19['rank_all_21501_source']}, "
        f"tok_matched={cd19['rank_tok_matched_source']}, "
        f"jurkat_ooc={cd19['rank_jurkat_shared_ooc_source']}, "
        f"noNK_loto_mg_tok={cd19['noNK_loto_mg_tok_min_rank']}-{cd19['noNK_loto_mg_tok_max_rank']}"
    )

    if args.execute_gpu:
        status = run_stage1_gpu_test(
            models_cache_dir=args.models_cache_dir,
            allow_download=args.allow_download,
            allow_working_dir_cache=args.allow_working_dir_cache,
            seed=args.seed,
            run_all_17=args.run_all_17,
        )
        print(f"Stage 1 GPU status: {status['status']} (blockers={status.get('preflight', {}).get('blockers', [])})")
    else:
        preflight = inspect_runtime_preflight(models_cache_dir=None)
        status_path = DEFAULT_REPORTS_DIR / "phase26_stage1_run_status.json"
        status = {
            "status": "NOT_EXECUTED_LOCAL_NO_GPU"
            if not preflight["cuda_available"]
            else "PREP_ONLY_NOT_EXECUTED",
            "stage1_gpu_executed": False,
            "weights_downloaded": False,
            "predictions_generated": 0,
            "fake_or_fallback_outputs_emitted": False,
            "preflight": preflight,
        }
        status_path.write_text(json.dumps(status, indent=2), encoding="utf-8")
        print(f"Preflight status written -> {status_path} ({status['status']})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
