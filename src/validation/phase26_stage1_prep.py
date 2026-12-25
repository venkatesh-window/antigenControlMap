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
import gc
import hashlib
import json
import math
import os
import platform
import shutil
import sys
import time
import zipfile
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
GPU_ACTIVATION_HEADROOM_GIB = 2.0
CPU_RAM_HEADROOM_GIB = 4.0
MIN_USABLE_GPU_VRAM_GIB = 1.0
# Grounded in verified google/cellgemma-e4b 4-bit NF4 footprint (phase7_quantization_audit / phase26_provenance.json):
# total static weights = 9.071 GiB (6.999 GiB unquantized embed_tokens + PLE + 2.072 GiB 4-bit linear weights);
# largest single indivisible unquantized module (embed_tokens_per_layer) = 5.652 GiB.
ESTIMATED_4BIT_STATIC_WEIGHTS_GIB = 9.1
ESTIMATED_LARGEST_SINGLE_MODULE_GIB = 5.7
DIAGNOSTIC_LOGITS_TO_KEEP = 8
MIN_FREE_DISK_GIB = 18.0
MIN_FREE_VRAM_PER_STEP_GIB = 2.0
VALID_EXECUTION_STRATEGIES: tuple[str, ...] = ("single_best_gpu", "auto_sharded")
DEFAULT_EXECUTION_STRATEGY = "single_best_gpu"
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


def _format_mib(gib: float) -> str:
    """Format a non-negative GiB budget as an unambiguous Accelerate MiB string."""
    mib = max(0, int(math.floor(float(gib) * 1024.0)))
    return f"{mib}MiB"


def _normalize_device_label(raw_dev: Any) -> str:
    """Normalize Accelerate hf_device_map values to canonical labels ('cuda:N', 'cpu', 'disk')."""
    if isinstance(raw_dev, int):
        return f"cuda:{raw_dev}"
    text = str(raw_dev).strip().lower()
    if text.isdigit():
        return f"cuda:{int(text)}"
    return text


def query_cuda_devices(torch_mod: Any | None = None) -> list[dict[str, Any]]:
    """Query free/total VRAM, name, and compute capability for every visible CUDA GPU."""
    if torch_mod is None:
        import torch as torch_mod  # type: ignore[no-redef]
    if not bool(torch_mod.cuda.is_available()):
        return []
    count = int(torch_mod.cuda.device_count())
    devices: list[dict[str, Any]] = []
    for idx in range(count):
        name = str(torch_mod.cuda.get_device_name(idx))
        cap = torch_mod.cuda.get_device_capability(idx)
        cc_str = f"{cap[0]}.{cap[1]}"
        free_b, total_b = torch_mod.cuda.mem_get_info(idx)
        devices.append(
            {
                "index": idx,
                "name": name,
                "compute_capability": cc_str,
                "free_vram_gib": round(float(free_b) / 1024**3, 2),
                "total_vram_gib": round(float(total_b) / 1024**3, 2),
            }
        )
    return devices


def _is_int_not_bool(val: Any) -> bool:
    return isinstance(val, int) and not isinstance(val, bool)


def build_multi_gpu_memory_plan(
    gpu_devices: list[dict[str, Any]],
    *,
    execution_strategy: str = DEFAULT_EXECUTION_STRATEGY,
    ram_free_gib: float | None = None,
    min_free_vram_gib: float = MIN_FREE_VRAM_GIB,
    gpu_activation_headroom_gib: float = GPU_ACTIVATION_HEADROOM_GIB,
    cpu_ram_headroom_gib: float = CPU_RAM_HEADROOM_GIB,
    min_usable_gpu_gib: float = MIN_USABLE_GPU_VRAM_GIB,
    estimated_static_weights_gib: float = ESTIMATED_4BIT_STATIC_WEIGHTS_GIB,
    estimated_largest_module_gib: float = ESTIMATED_LARGEST_SINGLE_MODULE_GIB,
    balance_multi_gpu: bool = True,
) -> dict[str, Any]:
    """Compute safe aggregate/per-device eligibility and Accelerate max_memory budgets.

    Supported strategies:
      - ``single_best_gpu`` (default): select the single CUDA GPU with the highest free VRAM,
        assign ``"0MiB"`` to every other GPU, and verify the single GPU meets all safety floors.
      - ``auto_sharded`` (optional fallback): allow balanced multi-GPU sharding across all
        healthy GPUs that retain usable capacity above ``min_usable_gpu_gib`` after headroom.

    Preserves the 13.5 GiB free VRAM threshold while enforcing:
      1. Per-GPU activation headroom reservation (never allocates all free VRAM to weights).
      2. Aggregate usable weight budget >= estimated static model footprint.
      3. Max single-GPU usable capacity >= largest indivisible unquantized module (PLE table).
      4. CPU RAM headroom reservation (never allows unbounded CPU offload).
    """
    if execution_strategy not in VALID_EXECUTION_STRATEGIES:
        raise ValueError(
            f"Unsupported execution_strategy={execution_strategy!r}; expected one of {VALID_EXECUTION_STRATEGIES}."
        )
    blockers: list[str] = []
    warnings: list[str] = []

    if not gpu_devices:
        return {
            "eligible": False,
            "execution_strategy": execution_strategy,
            "device_map": None,
            "max_memory": {},
            "gpu_count": 0,
            "gpu_names": [],
            "per_gpu_devices": [],
            "participating_gpu_ids": [],
            "excluded_gpu_ids": [],
            "anchor_gpu_id": None,
            "aggregate_free_vram_gib": None,
            "aggregate_total_vram_gib": None,
            "raw_usable_aggregate_after_headroom_gib": None,
            "usable_aggregate_vram_gib": None,
            "max_single_gpu_usable_gib": None,
            "gpu_activation_headroom_gib": float(gpu_activation_headroom_gib),
            "cpu_ram_headroom_gib": float(cpu_ram_headroom_gib),
            "cpu_budget_gib": (
                round(max(0.0, float(ram_free_gib) - float(cpu_ram_headroom_gib)), 2)
                if ram_free_gib is not None
                else None
            ),
            "min_free_vram_gib_threshold": float(min_free_vram_gib),
            "estimated_static_weights_gib": float(estimated_static_weights_gib),
            "estimated_largest_module_gib": float(estimated_largest_module_gib),
            "blockers": ["NO_CUDA_GPU_AVAILABLE"],
            "warnings": [],
        }

    aggregate_free = round(sum(float(d["free_vram_gib"]) for d in gpu_devices), 2)
    aggregate_total = round(sum(float(d["total_vram_gib"]) for d in gpu_devices), 2)

    free_by_id: dict[int, float] = {}
    usable_by_id: dict[int, float] = {}
    for d in gpu_devices:
        idx = int(d["index"])
        free_g = float(d["free_vram_gib"])
        free_by_id[idx] = free_g
        usable_by_id[idx] = round(max(0.0, free_g - float(gpu_activation_headroom_gib)), 2)

    raw_usable_all = round(sum(usable_by_id.values()), 2)

    participating_ids: list[int] = []
    excluded_ids: list[int] = []
    if execution_strategy == "single_best_gpu":
        # Choose the single GPU with maximum free VRAM (tie-break highest index so clean T4 x2 picks GPU 1).
        best_id = max(free_by_id.keys(), key=lambda idx: (free_by_id[idx], idx))
        for d in gpu_devices:
            idx = int(d["index"])
            if idx == best_id and usable_by_id[idx] >= float(min_usable_gpu_gib):
                participating_ids.append(idx)
            else:
                excluded_ids.append(idx)
        if aggregate_free < float(min_free_vram_gib):
            blockers.append(
                f"INSUFFICIENT_VRAM ({aggregate_free} GiB aggregate free across {len(gpu_devices)} GPU(s) "
                f"< {min_free_vram_gib} GiB required)"
            )
        if free_by_id[best_id] < float(min_free_vram_gib):
            blockers.append(
                f"INSUFFICIENT_SINGLE_GPU_VRAM (best GPU {best_id} has {free_by_id[best_id]} GiB free "
                f"< {min_free_vram_gib} GiB required for single_best_gpu; "
                "consider execution_strategy='auto_sharded' if aggregate VRAM suffices)"
            )
    else:
        for d in gpu_devices:
            idx = int(d["index"])
            if usable_by_id[idx] >= float(min_usable_gpu_gib):
                participating_ids.append(idx)
            else:
                excluded_ids.append(idx)
        if aggregate_free < float(min_free_vram_gib):
            blockers.append(
                f"INSUFFICIENT_VRAM ({aggregate_free} GiB aggregate free across {len(gpu_devices)} GPU(s) "
                f"< {min_free_vram_gib} GiB required)"
            )

    usable_participating = round(sum(usable_by_id[i] for i in participating_ids), 2)
    max_single_usable = round(max((usable_by_id[i] for i in participating_ids), default=0.0), 2)

    if usable_participating < float(estimated_static_weights_gib):
        blockers.append(
            f"INSUFFICIENT_USABLE_VRAM_AFTER_HEADROOM ({usable_participating} GiB usable across "
            f"GPU(s) {participating_ids} after {gpu_activation_headroom_gib} GiB/GPU headroom "
            f"< {estimated_static_weights_gib} GiB static weights)"
        )
    if max_single_usable < float(estimated_largest_module_gib):
        blockers.append(
            f"INSUFFICIENT_PER_GPU_PLACEMENT_CAPACITY (max single GPU usable {max_single_usable} GiB "
            f"< {estimated_largest_module_gib} GiB largest unquantized module)"
        )

    # Check compute capability across participating GPUs (modern 4-bit BnB requires SM >= 7.0).
    if participating_ids:
        bad_cc = []
        for d in gpu_devices:
            if int(d["index"]) in participating_ids:
                try:
                    cc_val = float(d["compute_capability"])
                except (TypeError, ValueError):
                    cc_val = 0.0
                if 0.0 < cc_val < 7.0:
                    bad_cc.append(f"GPU {d['index']} SM {d['compute_capability']}")
        if bad_cc:
            blockers.append(
                f"UNSUPPORTED_GPU_COMPUTE_CAPABILITY ({', '.join(bad_cc)}; 4-bit BitsAndBytes requires SM >= 7.0)"
            )

    if excluded_ids:
        if execution_strategy == "single_best_gpu":
            warnings.append(
                f"single_best_gpu excluded GPU(s) {excluded_ids} from placement (assigned 0MiB) "
                f"to isolate execution on GPU(s) {participating_ids}."
            )
        else:
            warnings.append(
                f"Excluded congested GPU(s) {excluded_ids} from max_memory (< {min_usable_gpu_gib} GiB usable "
                f"after {gpu_activation_headroom_gib} GiB activation headroom); assigned 0MiB."
            )

    cpu_budget_gib: float | None = None
    if ram_free_gib is not None:
        cpu_budget_gib = round(max(0.0, float(ram_free_gib) - float(cpu_ram_headroom_gib)), 2)
        if cpu_budget_gib < 2.0:
            warnings.append(
                f"LOW_CPU_RAM_HEADROOM ({ram_free_gib} GiB free RAM; {cpu_ram_headroom_gib} GiB reserved "
                f"leaves {cpu_budget_gib} GiB CPU budget; 4-bit CPU offload is disallowed)."
            )

    # Pick anchor GPU with largest usable headroom (tie-break highest index so clean T4 x2 picks GPU 1).
    anchor_gpu_id: int | None = None
    max_memory: dict[int | str, str] = {}
    planned_gib_by_id: dict[int, float] = {}
    for d in gpu_devices:
        idx = int(d["index"])
        if idx not in participating_ids:
            planned_gib_by_id[idx] = 0.0
            max_memory[idx] = "0MiB"

    if participating_ids:
        anchor_gpu_id = max(participating_ids, key=lambda idx: (usable_by_id[idx], idx))
        if execution_strategy == "auto_sharded" and len(participating_ids) >= 2 and balance_multi_gpu:
            # Cap non-anchor participating GPUs so Accelerate shards across GPUs instead of greedily
            # filling GPU 0 with 100% of the 9.07 GiB model when two healthy GPUs are present.
            fair_cap = round(
                max(
                    float(min_usable_gpu_gib),
                    float(estimated_static_weights_gib) / float(len(participating_ids)) + 1.5,
                ),
                2,
            )
            for idx in participating_ids:
                if idx == anchor_gpu_id:
                    alloc_g = usable_by_id[idx]
                else:
                    alloc_g = round(min(usable_by_id[idx], fair_cap), 2)
                planned_gib_by_id[idx] = alloc_g
                max_memory[idx] = _format_mib(alloc_g)
        else:
            for idx in participating_ids:
                alloc_g = usable_by_id[idx]
                planned_gib_by_id[idx] = alloc_g
                max_memory[idx] = _format_mib(alloc_g)

    if cpu_budget_gib is not None:
        max_memory["cpu"] = _format_mib(cpu_budget_gib)

    enriched_devices = []
    for d in gpu_devices:
        idx = int(d["index"])
        enriched_devices.append(
            {
                **d,
                "usable_after_headroom_gib": usable_by_id[idx],
                "max_memory_budget_gib": planned_gib_by_id[idx],
                "max_memory_str": max_memory[idx],
                "participates_in_sharding": idx in participating_ids,
            }
        )

    return {
        "eligible": len(blockers) == 0,
        "execution_strategy": execution_strategy,
        "device_map": "auto",
        "max_memory": max_memory,
        "gpu_count": len(gpu_devices),
        "gpu_names": [str(d["name"]) for d in gpu_devices],
        "per_gpu_devices": enriched_devices,
        "participating_gpu_ids": participating_ids,
        "excluded_gpu_ids": excluded_ids,
        "anchor_gpu_id": anchor_gpu_id,
        "aggregate_free_vram_gib": aggregate_free,
        "aggregate_total_vram_gib": aggregate_total,
        "raw_usable_aggregate_after_headroom_gib": raw_usable_all,
        "usable_aggregate_vram_gib": usable_participating,
        "max_single_gpu_usable_gib": max_single_usable,
        "gpu_activation_headroom_gib": float(gpu_activation_headroom_gib),
        "cpu_ram_headroom_gib": float(cpu_ram_headroom_gib),
        "cpu_budget_gib": cpu_budget_gib,
        "min_free_vram_gib_threshold": float(min_free_vram_gib),
        "estimated_static_weights_gib": float(estimated_static_weights_gib),
        "estimated_largest_module_gib": float(estimated_largest_module_gib),
        "blockers": blockers,
        "warnings": warnings,
    }


def resolve_sharded_input_device(model: Any) -> Any:
    """Resolve input embedding device safely for single-GPU and device_map='auto' sharded models."""
    import torch

    get_emb = getattr(model, "get_input_embeddings", None)
    if callable(get_emb):
        try:
            emb = get_emb()
            weight = getattr(emb, "weight", None)
            if weight is not None and getattr(weight, "device", None) is not None:
                if weight.device.type != "meta":
                    return weight.device
        except Exception:
            pass

    hf_map = getattr(model, "hf_device_map", None)
    if isinstance(hf_map, dict):
        for key in ("model.embed_tokens", "embed_tokens", "model.language_model.embed_tokens"):
            if key in hf_map:
                lbl = _normalize_device_label(hf_map[key])
                if lbl not in {"meta", "disk"}:
                    return torch.device(lbl)

    params_fn = getattr(model, "parameters", None)
    if callable(params_fn):
        try:
            for p in params_fn():
                if getattr(p, "device", None) is not None and p.device.type != "meta":
                    return p.device
        except Exception:
            pass

    dev = getattr(model, "device", None)
    if isinstance(dev, torch.device) and dev.type != "meta":
        return dev
    return torch.device("cpu")


def inspect_model_device_placement(
    model: Any,
    *,
    participating_gpu_ids: list[int] | None = None,
    torch_mod: Any | None = None,
) -> dict[str, Any]:
    """Inspect model.hf_device_map and live per-GPU VRAM allocation after loading."""
    if torch_mod is None:
        import torch as torch_mod  # type: ignore[no-redef]

    hf_map = getattr(model, "hf_device_map", None)
    module_counts: dict[str, int] = {}
    offloaded: list[str] = []
    unsupported: list[str] = []
    cuda_ids_from_map: set[int] = set()
    hf_map_present = isinstance(hf_map, dict) and len(hf_map) > 0

    def _classify_label(name: str, lbl: str) -> None:
        module_counts[lbl] = module_counts.get(lbl, 0) + 1
        if lbl.startswith("cuda:"):
            suffix = lbl.split(":", 1)[1]
            if suffix.isdigit():
                cuda_ids_from_map.add(int(suffix))
            else:
                unsupported.append(f"{name}:{lbl}")
                offloaded.append(str(name))
        else:
            unsupported.append(f"{name}:{lbl}")
            offloaded.append(str(name))

    if hf_map_present:
        for mod_name, raw_dev in hf_map.items():
            lbl = _normalize_device_label(raw_dev)
            _classify_label(str(mod_name), lbl)
    else:
        params_fn = getattr(model, "parameters", None)
        if callable(params_fn):
            try:
                for p_idx, p in enumerate(params_fn()):
                    dev = getattr(p, "device", None)
                    if dev is None:
                        continue
                    lbl = str(dev).strip().lower()
                    _classify_label(f"param[{p_idx}]", lbl)
            except Exception:
                pass

    per_gpu_mem: list[dict[str, Any]] = []
    agg_alloc = 0.0
    agg_reserved = 0.0
    agg_free = 0.0
    cuda_ok = bool(torch_mod.cuda.is_available())
    n_gpus = int(torch_mod.cuda.device_count()) if cuda_ok else 0
    for idx in range(n_gpus):
        alloc_g = round(float(torch_mod.cuda.memory_allocated(idx)) / 1024**3, 2)
        resv_fn = getattr(torch_mod.cuda, "memory_reserved", None)
        resv_g = round(float(resv_fn(idx)) / 1024**3, 2) if callable(resv_fn) else None
        peak_fn = getattr(torch_mod.cuda, "max_memory_allocated", None)
        peak_g = round(float(peak_fn(idx)) / 1024**3, 2) if callable(peak_fn) else None
        free_g: float | None = None
        total_g: float | None = None
        try:
            fb, tb = torch_mod.cuda.mem_get_info(idx)
            free_g = round(float(fb) / 1024**3, 2)
            total_g = round(float(tb) / 1024**3, 2)
            agg_free += free_g
        except Exception:
            pass
        agg_alloc += alloc_g
        if resv_g is not None:
            agg_reserved += resv_g
        per_gpu_mem.append(
            {
                "index": idx,
                "allocated_vram_gib": alloc_g,
                "reserved_vram_gib": resv_g,
                "peak_allocated_vram_gib": peak_g,
                "free_vram_gib": free_g,
                "total_vram_gib": total_g,
            }
        )

    cuda_devices_used = sorted(cuda_ids_from_map)
    multi_gpu_active = len(cuda_devices_used) >= 2
    used_all_part = (
        set(participating_gpu_ids).issubset(set(cuda_devices_used))
        if participating_gpu_ids
        else None
    )
    warnings: list[str] = []
    unexpected_cuda_devices: list[int] = []
    if participating_gpu_ids:
        unexpected_cuda_devices = sorted(set(cuda_devices_used) - set(participating_gpu_ids))
        if unexpected_cuda_devices:
            warnings.append(
                f"Model placed module(s) on unexpected excluded CUDA device(s) {unexpected_cuda_devices} "
                f"(expected only {participating_gpu_ids})."
            )
    if participating_gpu_ids and len(participating_gpu_ids) >= 2 and not multi_gpu_active:
        warnings.append(
            f"Expected multi-GPU sharding across {participating_gpu_ids}, but hf_device_map placed modules "
            f"only on CUDA device(s) {cuda_devices_used}."
        )
    if offloaded:
        warnings.append(
            f"{len(offloaded)} module(s) placed on unsupported non-CUDA device(s) (cpu/disk/meta/other): {unsupported[:5]}"
        )

    return {
        "hf_device_map_present": hf_map_present,
        "module_count_by_device": module_counts,
        "cuda_devices_used": cuda_devices_used,
        "unexpected_cuda_devices": unexpected_cuda_devices,
        "multi_gpu_sharding_active": multi_gpu_active,
        "participating_gpu_ids_expected": list(participating_gpu_ids) if participating_gpu_ids else [],
        "used_all_participating_gpus": used_all_part,
        "offloaded_to_cpu_or_disk": offloaded,
        "unsupported_device_placements": unsupported,
        "per_gpu_memory_gib": per_gpu_mem,
        "aggregate_allocated_vram_gib": round(agg_alloc, 2) if n_gpus > 0 else None,
        "aggregate_reserved_vram_gib": round(agg_reserved, 2) if n_gpus > 0 else None,
        "aggregate_free_vram_gib": round(agg_free, 2) if n_gpus > 0 else None,
        "warnings": warnings,
    }


def validate_finite_logits_bounded(
    model: Any,
    inputs: dict[str, Any],
    *,
    logits_to_keep: int = DIAGNOSTIC_LOGITS_TO_KEEP,
    target_label: str = "",
) -> dict[str, Any]:
    """Check trailing prompt logits for NaN/Inf without allocating full-sequence vocab logits.

    Uses Gemma4ForCausalLM's native `logits_to_keep` when supported so hidden states are sliced
    prior to `lm_head`. Falls back to slicing the final `logits_to_keep` positions and dropping
    the full tensor immediately if a wrapped/mocked model does not accept `logits_to_keep`.
    """
    import torch

    k = max(1, int(logits_to_keep))
    fwd = None
    logits = None
    tail = None
    nan_mask = None
    inf_mask = None
    check_mode = "logits_to_keep"
    try:
        with torch.inference_mode():
            try:
                fwd = model(**inputs, use_cache=False, logits_to_keep=k)
                logits = fwd.logits if hasattr(fwd, "logits") else fwd[0]
            except TypeError as exc:
                if "logits_to_keep" not in str(exc):
                    raise
                check_mode = "last_k_slice_fallback"
                fwd = model(**inputs, use_cache=False)
                logits = fwd.logits if hasattr(fwd, "logits") else fwd[0]
            if getattr(logits, "ndim", 0) == 3 and logits.shape[1] > k:
                tail = logits[:, -k:, :]
            else:
                tail = logits
            nan_mask = torch.isnan(tail)
            inf_mask = torch.isinf(tail)
            nan_count = int(nan_mask.sum().item())
            inf_count = int(inf_mask.sum().item())
            shape_list = [int(d) for d in tail.shape]
            dtype_str = str(tail.dtype)
            numel = int(tail.numel())
        if nan_count > 0 or inf_count > 0:
            ctx = f" on {target_label}" if target_label else ""
            raise RuntimeError(
                f"Non-finite logits detected{ctx}: nan={nan_count}, inf={inf_count}, "
                f"mode={check_mode}, shape={shape_list}, dtype={dtype_str}"
            )
        return {
            "checked": True,
            "logits_check_mode": check_mode,
            "logits_to_keep": k,
            "output_shape": shape_list,
            "output_dtype": dtype_str,
            "elements_checked": numel,
            "nan_count": nan_count,
            "inf_count": inf_count,
            "all_finite": True,
        }
    finally:
        del nan_mask, inf_mask, tail, logits, fwd


def release_gpu_temporaries(*objs: Any, torch_mod: Any | None = None) -> None:
    """Release temporary diagnostic references and trigger Python/CUDA cache reclamation."""
    for _ in objs:
        pass
    del objs
    gc.collect()
    if torch_mod is None:
        try:
            import torch as torch_mod  # type: ignore[no-redef]
        except Exception:
            return
    try:
        if bool(torch_mod.cuda.is_available()):
            torch_mod.cuda.empty_cache()
    except Exception:
        pass


def inspect_runtime_preflight(
    models_cache_dir: Path | None = None,
    *,
    execution_strategy: str = DEFAULT_EXECUTION_STRATEGY,
    min_free_vram_gib: float = MIN_FREE_VRAM_GIB,
    gpu_activation_headroom_gib: float = GPU_ACTIVATION_HEADROOM_GIB,
    cpu_ram_headroom_gib: float = CPU_RAM_HEADROOM_GIB,
    min_free_disk_gib: float = MIN_FREE_DISK_GIB,
    allow_working_dir_cache: bool = False,
) -> dict[str, Any]:
    """Check every CUDA GPU, RAM, disk, and packages strictly before any model download."""
    blockers: list[str] = []
    warnings: list[str] = []
    pkg_versions: dict[str, str | None] = {}
    for pkg in ("torch", "transformers", "bitsandbytes", "accelerate", "safetensors", "huggingface_hub"):
        try:
            mod = __import__(pkg)
            pkg_versions[pkg] = str(getattr(mod, "__version__", "installed"))
        except Exception:
            pkg_versions[pkg] = None

    ram_free_gib, ram_total_gib = _windows_ram_gib()
    cuda_available = False
    gpu_devices: list[dict[str, Any]] = []
    gpu_name: str | None = None
    gpu_names: list[str] = []
    gpu_count = 0
    free_vram_gib: float | None = None
    total_vram_gib: float | None = None
    gpu0_free_vram_gib: float | None = None
    gpu0_total_vram_gib: float | None = None
    compute_capability: str | None = None
    memory_plan: dict[str, Any] | None = None

    try:
        import torch

        cuda_available = bool(torch.cuda.is_available())
        if cuda_available:
            gpu_devices = query_cuda_devices(torch)
            gpu_count = len(gpu_devices)
            gpu_names = [d["name"] for d in gpu_devices]
            if gpu_devices:
                gpu_name = gpu_names[0] if gpu_count == 1 else f"{gpu_names[0]} x{gpu_count}"
                compute_capability = gpu_devices[0]["compute_capability"]
                gpu0_free_vram_gib = gpu_devices[0]["free_vram_gib"]
                gpu0_total_vram_gib = gpu_devices[0]["total_vram_gib"]
            memory_plan = build_multi_gpu_memory_plan(
                gpu_devices,
                execution_strategy=execution_strategy,
                ram_free_gib=ram_free_gib,
                min_free_vram_gib=min_free_vram_gib,
                gpu_activation_headroom_gib=gpu_activation_headroom_gib,
                cpu_ram_headroom_gib=cpu_ram_headroom_gib,
            )
            free_vram_gib = memory_plan["aggregate_free_vram_gib"]
            total_vram_gib = memory_plan["aggregate_total_vram_gib"]
            blockers.extend(memory_plan["blockers"])
            warnings.extend(memory_plan["warnings"])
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
        "gpu_names": gpu_names,
        "compute_capability": compute_capability,
        "per_gpu_devices": memory_plan["per_gpu_devices"] if memory_plan is not None else [],
        "gpu0_free_vram_gib": gpu0_free_vram_gib,
        "gpu0_total_vram_gib": gpu0_total_vram_gib,
        "aggregate_free_vram_gib": free_vram_gib,
        "aggregate_total_vram_gib": total_vram_gib,
        "free_vram_gib": free_vram_gib,
        "total_vram_gib": total_vram_gib,
        "raw_usable_aggregate_after_headroom_gib": (
            memory_plan["raw_usable_aggregate_after_headroom_gib"] if memory_plan is not None else None
        ),
        "usable_aggregate_vram_gib": (
            memory_plan["usable_aggregate_vram_gib"] if memory_plan is not None else None
        ),
        "max_single_gpu_usable_gib": (
            memory_plan["max_single_gpu_usable_gib"] if memory_plan is not None else None
        ),
        "gpu_activation_headroom_gib": float(gpu_activation_headroom_gib),
        "cpu_ram_headroom_gib": float(cpu_ram_headroom_gib),
        "min_free_vram_gib_threshold": float(min_free_vram_gib),
        "estimated_4bit_static_weights_gib": ESTIMATED_4BIT_STATIC_WEIGHTS_GIB,
        "min_single_gpu_placement_gib": ESTIMATED_LARGEST_SINGLE_MODULE_GIB,
        "ram_free_gib": ram_free_gib,
        "ram_total_gib": ram_total_gib,
        "disk_check_path": str(check_path),
        "disk_free_gib": disk_free_gib,
        "disk_total_gib": disk_total_gib,
        "execution_strategy": execution_strategy,
        "memory_plan": memory_plan,
        "eligible_for_stage1_4bit": len(blockers) == 0,
        "blockers": blockers,
        "warnings": warnings,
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
        if hasattr(self.down_proj, "compute_dtype"):
            old_dtype = self.down_proj.compute_dtype
            try:
                self.down_proj.compute_dtype = torch.float32
                output = self.down_proj(product)
            finally:
                self.down_proj.compute_dtype = old_dtype
            return output
        w = getattr(self.down_proj, "weight", None)
        if w is not None:
            product = product.to(device=w.device, dtype=w.dtype)
        return self.down_proj(product)

    mlp_count = 0
    ple_count = 0
    for layer in model.model.layers:
        layer.mlp.forward = types.MethodType(fp32_safe_forward, layer.mlp)
        mlp_count += 1
        if hasattr(layer, "per_layer_projection"):
            layer.per_layer_projection.compute_dtype = torch.float32
            ple_count += 1

    def safe_lm_head_forward(self: Any, hidden_states: Any) -> Any:
        hidden_states = hidden_states.to(device=self.weight.device, dtype=self.weight.dtype)
        return F.linear(hidden_states, self.weight, getattr(self, "bias", None))

    model.lm_head.forward = types.MethodType(safe_lm_head_forward, model.lm_head)
    return {
        "patch_applied": True,
        "patch_reason": "Turing SM 7.5 FP16 overflow workaround (hardware-specific, not general model correction)",
        "fp32_mlp_layers_patched": mlp_count,
        "fp32_per_layer_projections_patched": ple_count,
        "lm_head_dtype_cast_patched": True,
        "lm_head_cross_device_cast_patched": True,
    }


def atomic_write_text(path: Path, text: str) -> None:
    """Atomically write UTF-8 text via temp file + flush + fsync + os.replace."""
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = path.with_name(f".{path.name}.tmp.{os.getpid()}")
    try:
        with tmp_path.open("w", encoding="utf-8", newline="\n") as fh:
            fh.write(text)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp_path, path)
    finally:
        if tmp_path.exists():
            try:
                tmp_path.unlink()
            except OSError:
                pass


def atomic_write_json(path: Path, payload: dict[str, Any]) -> None:
    """Atomically serialize a JSON dict with deterministic formatting."""
    atomic_write_text(path, json.dumps(payload, indent=2, ensure_ascii=True) + "\n")


def append_fsync_line(path: Path, line: str) -> None:
    """Append one UTF-8 line with immediate flush and fsync for crash durability."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a", encoding="utf-8", newline="\n") as fh:
        fh.write(line.rstrip("\n") + "\n")
        fh.flush()
        os.fsync(fh.fileno())


def ensure_outputs_under_working_dir(out_dir: Path, working_dir: Path) -> Path:
    """Ensure persistent outputs reside strictly inside ``working_dir`` (never exclusively /tmp)."""
    out_resolved = out_dir.resolve()
    work_resolved = working_dir.resolve()
    if not out_resolved.is_relative_to(work_resolved):
        raise ValueError(
            f"Output directory {out_resolved} must reside under working directory {work_resolved}."
        )
    work_norm = str(work_resolved).replace("\\", "/")
    if work_norm == "/kaggle/working":
        out_norm = str(out_resolved).replace("\\", "/")
        if out_norm.startswith("/kaggle/tmp") or out_norm.startswith("/tmp/"):
            raise ValueError(f"Refusing ephemeral output path {out_norm}; save under /kaggle/working.")
    out_dir.mkdir(parents=True, exist_ok=True)
    return out_dir


def target_checkpoint_filename(fold_index: int, library_target_symbol: str) -> str:
    """Return canonical per-target checkpoint filename (e.g., ``06_JAK1.json``)."""
    sym = str(library_target_symbol).strip().upper()
    return f"{int(fold_index):02d}_{sym}.json"


def should_stop_for_session_budget(
    session_start_monotonic: float,
    max_session_seconds: float | None,
    *,
    safety_margin_seconds: float = 300.0,
    now_monotonic: float | None = None,
) -> bool:
    """Return True when remaining session wall-clock budget drops below ``safety_margin_seconds``."""
    if max_session_seconds is None or max_session_seconds <= 0:
        return False
    now_val = time.monotonic() if now_monotonic is None else float(now_monotonic)
    elapsed = max(0.0, now_val - float(session_start_monotonic))
    return elapsed >= max(0.0, float(max_session_seconds) - float(safety_margin_seconds))


def validate_stage1_output_row(
    row: Any,
    *,
    expected_prompt_rec: dict[str, Any] | None = None,
    expected_model_id: str = MODEL_ID,
    expected_revision: str = DEFAULT_MODEL_REVISION,
    expected_base_seed: int | None = None,
    expected_temperature: float | None = None,
    expected_max_new_tokens: int | None = None,
    smoke_target: str = DEFAULT_SMOKE_TARGET,
    smoke_max_new_tokens: int = 256,
    allow_gate1_smoke_256: bool = True,
) -> list[str]:
    """Strictly validate one Stage 1 output record (fail-closed on missing or mismatched metadata)."""
    errs: list[str] = []
    if not isinstance(row, dict):
        return ["Record is not a JSON object."]

    sym = str(row.get("library_target_symbol") or "").strip().upper()
    if not sym:
        errs.append("Missing library_target_symbol.")

    if row.get("model_id") != expected_model_id:
        errs.append(f"Unexpected model_id={row.get('model_id')!r} (expected {expected_model_id!r}).")
    if row.get("model_revision") != expected_revision:
        errs.append(f"Unexpected model_revision={row.get('model_revision')!r} (expected {expected_revision!r}).")

    if row.get("condition_used") != "CROPseq_NALM6_noNK":
        errs.append(f"Invalid condition_used={row.get('condition_used')!r}.")
    nk_val = row.get("nk_coculture_cells_included")
    if not _is_int_not_bool(nk_val) or int(nk_val) != 0:
        errs.append(f"NK contamination or missing field: nk_coculture_cells_included={nk_val!r}.")

    if row.get("b_all_decoder_matched") is not False:
        errs.append(f"b_all_decoder_matched must be False, got {row.get('b_all_decoder_matched')!r}.")

    if row.get("logits_checked") is not True:
        errs.append(f"logits_checked must be True, got {row.get('logits_checked')!r}.")
    nan_c = row.get("logits_nan_count")
    inf_c = row.get("logits_inf_count")
    if not _is_int_not_bool(nan_c) or nan_c != 0 or not _is_int_not_bool(inf_c) or inf_c != 0:
        errs.append(f"Non-finite or invalid logits counters: nan={nan_c!r}, inf={inf_c!r}.")

    gen_c = row.get("generated_token_count")
    if not _is_int_not_bool(gen_c) or gen_c <= 0:
        errs.append(f"Invalid generated_token_count={gen_c!r}.")
    raw_txt = row.get("raw_generated_text")
    if not isinstance(raw_txt, str) or not raw_txt.strip():
        errs.append("Empty or non-string raw_generated_text.")

    for ck, gk in (("parsed_up_count", "parsed_up_genes"), ("parsed_down_count", "parsed_down_genes")):
        cv = row.get(ck)
        if not _is_int_not_bool(cv) or cv < 0:
            errs.append(f"Invalid {ck}={cv!r}.")
        elif gk in row:
            gv = row.get(gk)
            if not isinstance(gv, list) or len(gv) != cv:
                errs.append(f"{gk} length mismatch against {ck}={cv}.")

    if not row.get("wrapped_prompt_sha256"):
        errs.append("Missing wrapped_prompt_sha256 provenance.")

    if expected_prompt_rec is not None:
        exp_sym = str(expected_prompt_rec["library_target_symbol"]).strip().upper()
        if sym != exp_sym:
            errs.append(f"library_target_symbol mismatch: got {sym!r}, expected {exp_sym!r}.")
        exp_fold = int(expected_prompt_rec["fold_index"])
        got_fold = row.get("fold_index")
        if not _is_int_not_bool(got_fold) or got_fold != exp_fold:
            errs.append(f"fold_index mismatch: got {got_fold!r}, expected {exp_fold}.")
        if row.get("resolved_hgnc_symbol") != expected_prompt_rec["resolved_hgnc_symbol"]:
            errs.append(
                f"resolved_hgnc_symbol mismatch: got {row.get('resolved_hgnc_symbol')!r}, "
                f"expected {expected_prompt_rec['resolved_hgnc_symbol']!r}."
            )
        for hkey in (
            "wrapped_prompt_sha256",
            "source_top_k_sha256",
            "mean_global_top_k_sha256",
            "kg_sentence_sha256",
        ):
            exp_h = expected_prompt_rec.get(hkey)
            if exp_h is not None and row.get(hkey) != exp_h:
                errs.append(f"Prompt hash mismatch on {hkey}.")
        if expected_base_seed is not None:
            bs = row.get("base_seed")
            ps = row.get("prompt_seed")
            if not _is_int_not_bool(bs) or bs != int(expected_base_seed):
                errs.append(f"base_seed mismatch: got {bs!r}, expected {expected_base_seed}.")
            if not _is_int_not_bool(ps) or ps != int(expected_base_seed) + exp_fold:
                errs.append(f"prompt_seed mismatch: got {ps!r}, expected {int(expected_base_seed) + exp_fold}.")

    if expected_temperature is not None:
        got_t = row.get("temperature")
        if not isinstance(got_t, (int, float)) or isinstance(got_t, bool) or not math.isclose(
            float(got_t), float(expected_temperature), rel_tol=0.0, abs_tol=1e-9
        ):
            errs.append(f"temperature mismatch: got {got_t!r}, expected {expected_temperature}.")

    if expected_max_new_tokens is not None:
        got_mt = row.get("max_new_tokens")
        is_allowed_g1 = (
            allow_gate1_smoke_256
            and sym == smoke_target.strip().upper()
            and row.get("run_origin") == "phase27_gate1_smoke"
            and row.get("is_gate1_smoke") is True
            and _is_int_not_bool(got_mt)
            and got_mt == int(smoke_max_new_tokens)
        )
        if not is_allowed_g1 and (not _is_int_not_bool(got_mt) or got_mt != int(expected_max_new_tokens)):
            errs.append(
                f"max_new_tokens mismatch: got {got_mt!r}, expected {expected_max_new_tokens} "
                f"(origin={row.get('run_origin')!r})."
            )

    return errs


def save_target_checkpoint(out_dir: Path, row: dict[str, Any]) -> dict[str, Any]:
    """Atomically persist one target result JSON and its SHA-256 sidecar under ``out_dir/targets/``."""
    targets_dir = out_dir / "targets"
    fname = target_checkpoint_filename(int(row["fold_index"]), str(row["library_target_symbol"]))
    tpath = targets_dir / fname
    payload = json.dumps(row, indent=2, ensure_ascii=True) + "\n"
    atomic_write_text(tpath, payload)
    digest = sha256_file(tpath)
    sidecar = targets_dir / f"{fname}.sha256"
    atomic_write_text(sidecar, f"{digest}  {fname}\n")
    return {
        "path": tpath.relative_to(out_dir).as_posix(),
        "bytes": tpath.stat().st_size,
        "sha256": digest,
        "sidecar_path": sidecar.relative_to(out_dir).as_posix(),
    }


def quarantine_invalid_target_file(out_dir: Path, target_file: Path, reasons: list[str]) -> Path:
    """Move an invalid, corrupt, or mismatched checkpoint into ``out_dir/quarantine/`` with reason JSON."""
    qdir = out_dir / "quarantine"
    qdir.mkdir(parents=True, exist_ok=True)
    ts = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    dest = qdir / f"{target_file.name}.invalid.{ts}"
    counter = 1
    while dest.exists():
        dest = qdir / f"{target_file.name}.invalid.{ts}_{counter}"
        counter += 1
    shutil.move(str(target_file), str(dest))
    sidecar = target_file.with_name(f"{target_file.name}.sha256")
    if sidecar.exists():
        shutil.move(str(sidecar), str(qdir / f"{dest.name}.sha256"))
    atomic_write_json(
        qdir / f"{dest.name}.reason.json",
        {
            "quarantined_utc": datetime.now(timezone.utc).isoformat(),
            "original_name": target_file.name,
            "quarantined_file": dest.name,
            "reasons": reasons,
        },
    )
    return dest


def _stage_resume_source(out_dir: Path, resume_from_path: Path) -> dict[str, dict[str, Any]]:
    """Copy verified checkpoint files from a prior dir or ZIP into ``out_dir`` without overwriting live files."""
    manifest_hashes: dict[str, dict[str, Any]] = {}
    targets_dir = out_dir / "targets"
    targets_dir.mkdir(parents=True, exist_ok=True)
    src = resume_from_path.resolve()
    if not src.exists():
        raise FileNotFoundError(f"Resume source not found: {src}")

    if src.is_file() and src.suffix.lower() == ".zip":
        with zipfile.ZipFile(src, "r") as zf:
            bad = zf.testzip()
            if bad is not None:
                raise RuntimeError(f"Corrupt resume ZIP member: {bad}")
            names = zf.namelist()
            if "phase27_outputs_manifest.json" in names:
                mobj = json.loads(zf.read("phase27_outputs_manifest.json").decode("utf-8"))
                for item in mobj.get("files", []):
                    if isinstance(item, dict) and item.get("path") and item.get("sha256"):
                        manifest_hashes[str(item["path"])] = item
            for name in names:
                if ".." in Path(name).parts or name.startswith(("/", "\\")):
                    raise ValueError(f"Unsafe path in resume ZIP: {name!r}")
                if name.startswith("targets/") and (name.endswith(".json") or name.endswith(".sha256")):
                    dest = out_dir / name
                    if not dest.exists():
                        dest.parent.mkdir(parents=True, exist_ok=True)
                        raw = zf.read(name)
                        tmp = dest.with_name(f".{dest.name}.tmp.{os.getpid()}")
                        with tmp.open("wb") as fh:
                            fh.write(raw)
                            fh.flush()
                            os.fsync(fh.fileno())
                        os.replace(tmp, dest)
    elif src.is_dir():
        if src == out_dir.resolve():
            mpath = out_dir / "phase27_outputs_manifest.json"
            if mpath.exists():
                mobj = json.loads(mpath.read_text(encoding="utf-8"))
                for item in mobj.get("files", []):
                    if isinstance(item, dict) and item.get("path") and item.get("sha256"):
                        manifest_hashes[str(item["path"])] = item
            return manifest_hashes
        mpath = src / "phase27_outputs_manifest.json"
        if mpath.exists():
            mobj = json.loads(mpath.read_text(encoding="utf-8"))
            for item in mobj.get("files", []):
                if isinstance(item, dict) and item.get("path") and item.get("sha256"):
                    manifest_hashes[str(item["path"])] = item
        src_targets = src / "targets"
        if src_targets.exists():
            for fp in sorted(src_targets.iterdir()):
                if fp.is_file() and (fp.suffix in {".json", ".sha256"}):
                    dest = targets_dir / fp.name
                    if not dest.exists():
                        shutil.copy2(str(fp), str(dest))
    else:
        raise ValueError(f"Unsupported resume source (expected dir or .zip): {src}")
    return manifest_hashes


def load_and_verify_resume_checkpoints(
    out_dir: Path,
    prompt_records_by_target: dict[str, dict[str, Any]],
    *,
    resume_from_path: Path | None = None,
    expected_model_id: str = MODEL_ID,
    expected_revision: str = DEFAULT_MODEL_REVISION,
    expected_base_seed: int = 42,
    expected_temperature: float = 0.7,
    expected_full_max_new_tokens: int = 512,
    smoke_target: str = DEFAULT_SMOKE_TARGET,
    smoke_max_new_tokens: int = 256,
    allow_gate1_smoke_256: bool = True,
) -> dict[str, Any]:
    """Load, hash-verify, and validate cached target checkpoints; quarantine invalid files.

    Explicitly ignores and flags any standalone legacy ``phase26_stage1_jak1_raw_output.jsonl``
    smoke output so it is never silently mixed into Phase 27 17-target execution records.
    """
    targets_dir = out_dir / "targets"
    targets_dir.mkdir(parents=True, exist_ok=True)
    manifest_hashes: dict[str, dict[str, Any]] = {}
    if resume_from_path is not None:
        manifest_hashes = _stage_resume_source(out_dir, resume_from_path)
    else:
        local_manifest = out_dir / "phase27_outputs_manifest.json"
        if local_manifest.exists():
            try:
                mobj = json.loads(local_manifest.read_text(encoding="utf-8"))
                for item in mobj.get("files", []):
                    if isinstance(item, dict) and item.get("path") and item.get("sha256"):
                        manifest_hashes[str(item["path"])] = item
            except Exception as exc:
                manifest_hashes = {}
                _ = exc

    legacy_smoke_warnings: list[str] = []
    for search_root in (out_dir, resume_from_path if (resume_from_path and resume_from_path.is_dir()) else None):
        if search_root is None:
            continue
        for leg in sorted(search_root.rglob("phase26_stage1_jak1_raw_output.jsonl")):
            legacy_smoke_warnings.append(
                f"Detected legacy standalone JAK1 smoke file ({leg}); preserved as separate smoke "
                "artifact and NOT imported as a Phase 27 17-target resume checkpoint."
            )

    verified_by_target: dict[str, dict[str, Any]] = {}
    quarantined: list[dict[str, Any]] = []

    for tfile in sorted(targets_dir.glob("*.json")):
        reasons: list[str] = []
        rel_key = tfile.relative_to(out_dir).as_posix()
        actual_sha = sha256_file(tfile)
        sidecar = tfile.with_name(f"{tfile.name}.sha256")
        if sidecar.exists():
            sc_tok = sidecar.read_text(encoding="utf-8").strip().split()
            exp_sc_sha = sc_tok[0] if sc_tok else ""
            if actual_sha != exp_sc_sha:
                reasons.append(f"Sidecar SHA-256 mismatch (expected {exp_sc_sha[:16]}, got {actual_sha[:16]}).")
        else:
            reasons.append("Missing SHA-256 sidecar file.")

        if rel_key in manifest_hashes:
            exp_m_sha = str(manifest_hashes[rel_key].get("sha256") or "")
            if actual_sha != exp_m_sha:
                reasons.append(f"Manifest SHA-256 mismatch (expected {exp_m_sha[:16]}, got {actual_sha[:16]}).")

        row: dict[str, Any] | None = None
        if not reasons:
            try:
                loaded = json.loads(tfile.read_text(encoding="utf-8"))
                if not isinstance(loaded, dict):
                    reasons.append("Checkpoint JSON is not an object.")
                else:
                    row = loaded
            except json.JSONDecodeError as exc:
                reasons.append(f"Corrupt checkpoint JSON: {exc}")

        sym = ""
        if row is not None:
            sym = str(row.get("library_target_symbol") or "").strip().upper()
            prec = prompt_records_by_target.get(sym)
            if prec is None:
                reasons.append(f"Unknown target symbol {sym!r} not present in current prompts.")
            else:
                expected_fname = target_checkpoint_filename(int(prec["fold_index"]), sym)
                if tfile.name != expected_fname:
                    reasons.append(f"Filename mismatch: got {tfile.name!r}, expected {expected_fname!r}.")
                reasons.extend(
                    validate_stage1_output_row(
                        row,
                        expected_prompt_rec=prec,
                        expected_model_id=expected_model_id,
                        expected_revision=expected_revision,
                        expected_base_seed=expected_base_seed,
                        expected_temperature=expected_temperature,
                        expected_max_new_tokens=expected_full_max_new_tokens,
                        smoke_target=smoke_target,
                        smoke_max_new_tokens=smoke_max_new_tokens,
                        allow_gate1_smoke_256=allow_gate1_smoke_256,
                    )
                )
            if sym in verified_by_target:
                reasons.append(f"Duplicate verified checkpoint for target {sym!r}.")

        if reasons:
            qdest = quarantine_invalid_target_file(out_dir, tfile, reasons)
            quarantined.append({"original": rel_key, "quarantined_to": qdest.relative_to(out_dir).as_posix(), "reasons": reasons})
        else:
            assert row is not None
            verified_by_target[sym] = row

    skipped_targets = sorted(
        verified_by_target.keys(),
        key=lambda s: int(prompt_records_by_target[s]["fold_index"]),
    )
    return {
        "verified_by_target": verified_by_target,
        "skipped_targets": skipped_targets,
        "quarantined_files": quarantined,
        "legacy_smoke_warnings": legacy_smoke_warnings,
    }


def rebuild_outputs_jsonl_atomic(
    out_dir: Path,
    verified_by_target: dict[str, dict[str, Any]],
    ordered_targets: list[str],
    filename: str = "phase27_stage1_outputs.jsonl",
) -> Path:
    """Atomically rebuild the consolidated JSONL in canonical fold order with zero duplicates."""
    out_path = out_dir / filename
    lines = [
        json.dumps(verified_by_target[sym], ensure_ascii=True)
        for sym in ordered_targets
        if sym in verified_by_target
    ]
    atomic_write_text(out_path, ("\n".join(lines) + "\n") if lines else "")
    return out_path


def write_outputs_manifest_atomic(
    out_dir: Path,
    *,
    status: str,
    model_id: str = MODEL_ID,
    model_revision: str = DEFAULT_MODEL_REVISION,
    manifest_name: str = "phase27_outputs_manifest.json",
) -> Path:
    """Atomically write SHA-256 manifest covering every file under ``out_dir`` except the manifest itself."""
    manifest_path = out_dir / manifest_name
    manifest_files: list[dict[str, Any]] = []
    for fp in sorted(out_dir.rglob("*")):
        if fp.is_file() and fp != manifest_path and ".tmp." not in fp.name:
            manifest_files.append(
                {
                    "path": fp.relative_to(out_dir).as_posix(),
                    "bytes": fp.stat().st_size,
                    "sha256": sha256_file(fp),
                }
            )
    atomic_write_json(
        manifest_path,
        {
            "created_utc": datetime.now(timezone.utc).isoformat(),
            "status": status,
            "model_id": model_id,
            "model_revision": model_revision,
            "file_count": len(manifest_files),
            "files": manifest_files,
        },
    )
    return manifest_path


def package_outputs_zip_atomic(out_dir: Path, zip_out: Path) -> Path:
    """Build and integrity-verify a downloadable ZIP checkpoint atomically via temp file + fsync + replace."""
    zip_out.parent.mkdir(parents=True, exist_ok=True)
    tmp_zip = zip_out.with_name(f".{zip_out.name}.tmp.{os.getpid()}")
    try:
        with tmp_zip.open("wb") as raw_fh:
            with zipfile.ZipFile(raw_fh, "w", compression=zipfile.ZIP_DEFLATED) as zf:
                for fp in sorted(out_dir.rglob("*")):
                    if fp.is_file() and ".tmp." not in fp.name:
                        zf.write(fp, fp.relative_to(out_dir).as_posix())
            raw_fh.flush()
            os.fsync(raw_fh.fileno())
        with zipfile.ZipFile(tmp_zip, "r") as zchk:
            bad = zchk.testzip()
            if bad is not None:
                raise RuntimeError(f"ZIP integrity verification failed for member {bad!r}.")
        os.replace(tmp_zip, zip_out)
        return zip_out
    finally:
        if tmp_zip.exists():
            try:
                tmp_zip.unlink()
            except OSError:
                pass


def run_stage1_gpu_test(
    *,
    prompts_path: Path = DEFAULT_PROMPTS_OUT,
    reports_dir: Path = DEFAULT_REPORTS_DIR,
    models_cache_dir: Path = Path("/kaggle/tmp/hf_models_cache"),
    allow_download: bool = False,
    allow_working_dir_cache: bool = False,
    execution_strategy: str = DEFAULT_EXECUTION_STRATEGY,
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
        execution_strategy=execution_strategy,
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
    memory_plan = preflight.get("memory_plan") or {}
    participating_gpu_ids = list(memory_plan.get("participating_gpu_ids") or [])
    max_memory = dict(memory_plan.get("max_memory") or {})
    pre_load_devices = query_cuda_devices(torch)
    pre_free_agg = round(sum(float(d["free_vram_gib"]) for d in pre_load_devices), 2)

    # Select FP16 on Turing SM 7.5 (preserving hardware-specific T4 workaround) and BF16 on Ampere+.
    part_ccs: list[float] = []
    for d in pre_load_devices:
        if not participating_gpu_ids or int(d["index"]) in participating_gpu_ids:
            try:
                part_ccs.append(float(d["compute_capability"]))
            except (TypeError, ValueError):
                pass
    needs_turing_fp16_workaround = any(0.0 < cc < 8.0 for cc in part_ccs)
    compute_dtype = torch.float16 if needs_turing_fp16_workaround or not part_ccs else torch.bfloat16

    bnb_cfg = BitsAndBytesConfig(
        load_in_4bit=True,
        bnb_4bit_quant_type="nf4",
        bnb_4bit_compute_dtype=compute_dtype,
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
    load_kwargs: dict[str, Any] = {
        "revision": DEFAULT_MODEL_REVISION,
        "cache_dir": str(models_cache_dir),
        "quantization_config": bnb_cfg,
        "dtype": compute_dtype,
        "low_cpu_mem_usage": True,
        "device_map": "auto",
    }
    if max_memory:
        load_kwargs["max_memory"] = max_memory

    model = Gemma4ForCausalLM.from_pretrained(MODEL_ID, **load_kwargs).eval()
    load_sec = round(time.time() - t0, 2)
    device_placement = inspect_model_device_placement(
        model,
        participating_gpu_ids=participating_gpu_ids,
        torch_mod=torch,
    )
    if device_placement["offloaded_to_cpu_or_disk"]:
        off_list = device_placement["offloaded_to_cpu_or_disk"][:10]
        del model
        release_gpu_temporaries(torch_mod=torch)
        raise RuntimeError(
            f"4-bit NF4 model offloaded module(s) to CPU/disk ({off_list}); aborting rather than running invalid offload."
        )
    post_free_agg = device_placement["aggregate_free_vram_gib"]

    patch_info: dict[str, Any] = {"patch_applied": False}
    if needs_turing_fp16_workaround:
        patch_info = _apply_t4_sm75_fp32_compat_patch(model)

    input_device = resolve_sharded_input_device(model)
    torch.manual_seed(seed)
    torch.cuda.manual_seed_all(seed)
    eot_id = tokenizer.convert_tokens_to_ids("<turn|>")
    eos_ids = [tid for tid in (tokenizer.eos_token_id, eot_id) if tid is not None and tid >= 0]

    def _run_one(
        active_model: Any,
        rec: dict[str, Any],
        max_new_tokens: int,
        check_logits: bool,
    ) -> dict[str, Any]:
        ts = time.time()
        inputs = None
        out_ids = None
        gen_only = None
        logits_info: dict[str, Any] = {
            "checked": False,
            "logits_check_mode": None,
            "logits_to_keep": None,
            "nan_count": 0,
            "inf_count": 0,
        }
        try:
            raw_inputs = tokenizer(
                rec["wrapped_prompt"],
                return_tensors="pt",
                add_special_tokens=False,
            )
            inputs = {k: (v.to(input_device) if hasattr(v, "to") else v) for k, v in raw_inputs.items()}
            input_tok_count = int(inputs["input_ids"].shape[1])
            if check_logits:
                logits_info = validate_finite_logits_bounded(
                    active_model,
                    inputs,
                    logits_to_keep=DIAGNOSTIC_LOGITS_TO_KEEP,
                    target_label=str(rec["library_target_symbol"]),
                )
            with torch.inference_mode():
                out_ids = active_model.generate(
                    **inputs,
                    max_new_tokens=max_new_tokens,
                    do_sample=True,
                    temperature=temperature,
                    pad_token_id=tokenizer.pad_token_id,
                    eos_token_id=eos_ids,
                )
            gen_only = out_ids[0, input_tok_count:]
            gen_tok_count = int(gen_only.shape[0])
            gen_text = tokenizer.decode(gen_only, skip_special_tokens=True).strip()
            up, down = parse_official_residual_tokens(gen_text, gene_vocab)
            n_gpus = int(torch.cuda.device_count())
            per_gpu_peak_gib = {}
            per_gpu_free_gib = {}
            peak_fn = getattr(torch.cuda, "max_memory_allocated", None)
            for idx in range(n_gpus):
                if callable(peak_fn):
                    per_gpu_peak_gib[str(idx)] = round(float(peak_fn(idx)) / 1024**3, 2)
                fb, _ = torch.cuda.mem_get_info(idx)
                per_gpu_free_gib[str(idx)] = round(float(fb) / 1024**3, 2)
            peak_alloc_gib = (
                round(sum(per_gpu_peak_gib.values()), 2) if per_gpu_peak_gib else None
            )
            return {
                "library_target_symbol": rec["library_target_symbol"],
                "resolved_hgnc_symbol": rec["resolved_hgnc_symbol"],
                "seed": seed,
                "temperature": temperature,
                "max_new_tokens": max_new_tokens,
                "input_device": str(input_device),
                "input_token_count": input_tok_count,
                "generated_token_count": gen_tok_count,
                "logits_checked": bool(logits_info["checked"]),
                "logits_check_mode": logits_info.get("logits_check_mode"),
                "logits_to_keep": logits_info.get("logits_to_keep"),
                "logits_nan_count": int(logits_info["nan_count"]),
                "logits_inf_count": int(logits_info["inf_count"]),
                "parsed_up_count": len(up),
                "parsed_down_count": len(down),
                "parsed_up_genes": up,
                "parsed_down_genes": down,
                "cd19_emitted": ("CD19" in up) or ("CD19" in down),
                "raw_generated_text": gen_text,
                "peak_allocated_vram_gib": peak_alloc_gib,
                "per_gpu_peak_allocated_vram_gib": per_gpu_peak_gib,
                "per_gpu_free_vram_gib": per_gpu_free_gib,
                "elapsed_seconds": round(time.time() - ts, 2),
                "timestamp_utc": datetime.now(timezone.utc).isoformat(),
                "model_id": MODEL_ID,
                "model_revision": DEFAULT_MODEL_REVISION,
                "b_all_decoder_matched": False,
                "interpretation_scope": "technical_stage1_residual_token_emission_not_biological_restoration",
            }
        finally:
            del gen_only, out_ids, inputs
            release_gpu_temporaries(torch_mod=torch)

    # Gate 1: single-target finite-logits + smoke generation before looping.
    executed: list[dict[str, Any]] = []
    try:
        gate1 = _run_one(model, by_target[smoke_target.upper()], smoke_max_new_tokens, check_logits=True)
        executed.append(gate1)
        if run_all_17:
            for rec in records:
                if rec["library_target_symbol"] == smoke_target.upper():
                    continue
                executed.append(_run_one(model, rec, full_max_new_tokens, check_logits=False))
    except Exception as exc:
        status = {
            "status": "FAILED_AT_RUNTIME",
            "stage1_gpu_executed": False,
            "weights_downloaded": True,
            "load_duration_seconds": load_sec,
            "execution_strategy": execution_strategy,
            "device_map_requested": "auto",
            "max_memory_requested": max_memory,
            "device_placement": device_placement,
            "input_device": str(input_device),
            "patch_info": patch_info,
            "error": f"{type(exc).__name__}: {exc}",
            "completed_before_error": len(executed),
            "preflight": preflight,
        }
        atomic_write_json(status_path, status)
        return status
    finally:
        del model
        release_gpu_temporaries(torch_mod=torch)

    atomic_write_text(
        raw_out_path,
        "\n".join(json.dumps(row, ensure_ascii=True) for row in executed) + "\n",
    )

    status = {
        "status": "EXECUTED_STAGE1_ALL_17" if run_all_17 else "EXECUTED_STAGE1_SMOKE_ONLY",
        "stage1_gpu_executed": True,
        "weights_downloaded": True,
        "load_duration_seconds": load_sec,
        "compute_dtype": str(compute_dtype),
        "execution_strategy": execution_strategy,
        "device_map_requested": "auto",
        "max_memory_requested": max_memory,
        "input_device": str(input_device),
        "pre_load_devices": pre_load_devices,
        "pre_load_free_vram_gib": pre_free_agg,
        "post_load_free_vram_gib": post_free_agg,
        "device_placement": device_placement,
        "patch_info": patch_info,
        "predictions_generated": len(executed),
        "raw_outputs_path": str(raw_out_path),
        "raw_outputs_sha256": sha256_file(raw_out_path),
        "preflight": preflight,
        "note": (
            "Stage 1 execution tests prompt conditioning only; residual-token emissions are technical "
            "model outputs, not proof of biological antigen restoration. Zero B-ALL-matched official "
            "ExpressionDecoders exist."
        ),
    }
    atomic_write_json(status_path, status)
    return status


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Phase 26 CellGemma Stage 1 prep and guarded GPU runner.")
    parser.add_argument("--execute-gpu", action="store_true", help="Run guarded GPU preflight/inference.")
    parser.add_argument("--allow-download", action="store_true", help="Explicitly allow 14.40 GiB shard download.")
    parser.add_argument("--run-all-17", action="store_true", help="After Gate 1 smoke test, run all 17 prompts.")
    parser.add_argument("--models-cache-dir", type=Path, default=Path("/kaggle/tmp/hf_models_cache"))
    parser.add_argument("--allow-working-dir-cache", action="store_true")
    parser.add_argument(
        "--execution-strategy",
        choices=VALID_EXECUTION_STRATEGIES,
        default=DEFAULT_EXECUTION_STRATEGY,
    )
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
            execution_strategy=args.execution_strategy,
            seed=args.seed,
            run_all_17=args.run_all_17,
        )
        print(f"Stage 1 GPU status: {status['status']} (blockers={status.get('preflight', {}).get('blockers', [])})")
    else:
        preflight = inspect_runtime_preflight(
            models_cache_dir=None,
            execution_strategy=args.execution_strategy,
        )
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
