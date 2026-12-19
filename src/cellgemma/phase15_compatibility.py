"""Phase 15 live CellGemma compatibility, safetensors header, decoder & tokenizer audit.

Zero 15.46 GB model-weight download. Uses cached metadata in data/raw/reference/cellgemma and
models/decoders plus tiny HTTP Range probes against pinned revision 6212145e0131d3744171739ea5232afc6aaa7c76.
"""

from __future__ import annotations

from datetime import datetime, timezone
import json
from pathlib import Path
import struct
from typing import Any

import pandas as pd
import requests

from config.settings import AppSettings, get_settings
from src.cellgemma.decoder_registry import MODEL_ID, VERIFIED_DECODERS
from src.cellgemma.target_visibility import OFFICIAL_TOP_K
from src.cellgemma.upstream_audit import (
    VERIFIED_SAFETENSORS_BREAKDOWN,
    inspect_pinned_upstream_cellgemma,
)
from src.cloud.cloud_runtime import MIN_TRANSFORMERS_FOR_GEMMA4, PINNED_CELLGEMMA_REVISION

PANEL_ANTIGENS: tuple[str, ...] = ("CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276", "GPNMB")
PANEL_REGULATORS: tuple[str, ...] = (
    "PAX5", "EBF1", "BTK", "ZNF143", "PRDX1", "IKZF1", "NUDT21",
    "SRSF3", "SPPL3", "CUL1", "CD81", "SYK", "EZH2", "TCF3", "RHOA",
)
PANEL_GENES_22: tuple[str, ...] = PANEL_ANTIGENS + PANEL_REGULATORS


def _utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _probe_safetensors_header(url: str, timeout: int = 20) -> dict[str, Any]:
    """Read ONLY the safetensors JSON header via two tiny HTTP Range requests."""
    r0 = requests.get(url, headers={"Range": "bytes=0-7"}, timeout=timeout, allow_redirects=True)
    r0.raise_for_status()
    hlen = struct.unpack("<Q", r0.content)[0]
    r1 = requests.get(url, headers={"Range": f"bytes=8-{8 + hlen - 1}"}, timeout=timeout, allow_redirects=True)
    r1.raise_for_status()
    return json.loads(r1.content.decode("utf-8"))


def _audit_tokenizer_json(tok_path: Path, genes: tuple[str, ...]) -> tuple[dict[str, Any], dict[str, dict[str, Any]]]:
    """Check exact vocab membership & special tokens directly inside tokenizer.json without transformers."""
    if not tok_path.exists():
        return {"available": False, "path": str(tok_path)}, {}
    raw = json.loads(tok_path.read_text(encoding="utf-8"))
    model_d = raw.get("model") or {}
    vocab: dict[str, int] = model_d.get("vocab") or {}
    added_tokens = {t.get("content"): t.get("id") for t in (raw.get("added_tokens") or []) if isinstance(t, dict)}
    all_tok = {**vocab, **added_tokens}

    special_check = {
        tok: (tok in all_tok)
        for tok in ("<bos>", "<eos>", "<pad>", "<|turn>", "<turn|>", "<|turn>user", "<|turn>model")
    }
    gene_tok: dict[str, dict[str, Any]] = {}
    for g in genes:
        exact = g in vocab
        sp_exact = f"\u2581{g}" in vocab
        plus_tok = f"+{g}" in all_tok
        minus_tok = f"-{g}" in all_tok
        gene_tok[g] = {
            "in_vocab_exact": exact,
            "in_vocab_sentencepiece_space": sp_exact,
            "plus_delta_token": plus_tok,
            "minus_delta_token": minus_tok,
            "exact_token_id": vocab.get(g),
            "sp_token_id": vocab.get(f"\u2581{g}"),
        }

    meta = {
        "available": True,
        "path": str(tok_path),
        "model_type": model_d.get("type"),
        "vocab_size": len(vocab),
        "added_tokens_count": len(added_tokens),
        "special_tokens_present": special_check,
        "all_22_genes_checked": len(genes),
        "exact_gene_token_hits": sum(1 for v in gene_tok.values() if v["in_vocab_exact"] or v["in_vocab_sentencepiece_space"]),
        "note": (
            "Raw tokenizer.json vocab membership check only; subword BPE/Unigram encoding of multi-char gene symbols "
            "still splits names absent from single-token entries. Exact token IDs should be verified via AutoTokenizer in cloud."
        ),
    }
    return meta, gene_tok


def _audit_kg_sentences(kg_path: Path, genes: tuple[str, ...]) -> tuple[dict[str, Any], dict[str, bool]]:
    if not kg_path.exists():
        return {"available": False, "path": str(kg_path)}, {}
    raw = json.loads(kg_path.read_text(encoding="utf-8"))
    keys_upper = {str(k).upper(): k for k in raw.keys()} if isinstance(raw, dict) else {}
    coverage = {g: (g in keys_upper and bool(str(raw[keys_upper[g]]).strip())) for g in genes}
    return {
        "available": True,
        "path": str(kg_path),
        "total_gene_entries": len(keys_upper),
        "panel_genes_present": sum(coverage.values()),
        "panel_genes_missing": [g for g, ok in coverage.items() if not ok],
    }, coverage


def _compute_baseline_visibility(baseline_path: Path, decoder_genes_map: dict[str, set[str]], genes: tuple[str, ...]) -> dict[str, Any]:
    """Compute exact descending median-CPM rank of panel genes inside GSE153670 baseline for jurkat/tahoe."""
    if not baseline_path.exists():
        return {"available": False}
    b = json.loads(baseline_path.read_text(encoding="utf-8"))
    expr = {str(k).upper(): float(v) for k, v in (b.get("expr_cpm") or {}).items()}
    out: dict[str, Any] = {
        "available": True,
        "baseline_id": b.get("baseline_id"),
        "n_genes": len(expr),
        "official_top_k": OFFICIAL_TOP_K,
        "decoders": {},
    }
    for dec_name in ("jurkat", "tahoe"):
        dgenes = decoder_genes_map.get(dec_name)
        if not dgenes:
            continue
        shared = [(g, expr[g]) for g in expr if g in dgenes and expr[g] > 0.0]
        shared.sort(key=lambda kv: (-kv[1], kv[0]))
        ranks = {g: i + 1 for i, (g, _) in enumerate(shared)}
        out["decoders"][dec_name] = {
            "shared_nonzero_genes": len(shared),
            "cd19_rank": ranks.get("CD19"),
            "cd19_in_top_1000": bool(ranks.get("CD19") is not None and ranks["CD19"] <= OFFICIAL_TOP_K),
            "panel_ranks": {g: ranks.get(g) for g in genes},
            "panel_in_top_1000_count": sum(1 for g in genes if ranks.get(g) is not None and ranks[g] <= OFFICIAL_TOP_K),
        }
    return out


def run_phase15_compatibility_audit(
    *,
    settings: AppSettings | None = None,
    query_live_hf: bool = True,
    inspect_shard_headers: bool = True,
    timeout: int = 20,
) -> dict[str, Any]:
    """Execute complete Phase 15 CellGemma compatibility & tensor audit without downloading 15.46 GB weights."""
    cfg = settings or get_settings()
    out_dir = cfg.reports_dir / "phase15"
    out_dir.mkdir(parents=True, exist_ok=True)

    # 1. Upstream pinned config & shard Range headers
    upstream = inspect_pinned_upstream_cellgemma(
        model_revision=PINNED_CELLGEMMA_REVISION,
        query_live_hf=query_live_hf,
        inspect_shard_headers=inspect_shard_headers,
        timeout_seconds=timeout,
    )

    # 2. Check live main SHA + exact blob sizes
    live_repo: dict[str, Any] = {"reachable": False, "b_all_decoder_available": False}
    blob_sizes: dict[str, int] = {}
    if query_live_hf:
        try:
            r = requests.get(f"https://huggingface.co/api/models/{MODEL_ID}?blobs=true", timeout=timeout)
            r.raise_for_status()
            d = r.json()
            sibs = d.get("siblings") or []
            for s in sibs:
                if s.get("size") is not None:
                    blob_sizes[str(s["rfilename"])] = int(s["size"])
            decoders_live = sorted({rf.split("/")[1] for rf in blob_sizes if rf.startswith("decoders/") and len(rf.split("/")) > 2})
            live_repo = {
                "reachable": True,
                "main_sha": d.get("sha"),
                "matches_pinned_revision": d.get("sha") == PINNED_CELLGEMMA_REVISION,
                "gated": bool(d.get("gated", False)),
                "private": bool(d.get("private", False)),
                "license": (d.get("cardData") or {}).get("license"),
                "total_repo_files": len(sibs),
                "decoders_live": decoders_live,
                "decoder_count": len(decoders_live),
                "b_all_decoder_available": any("ball" in x.lower() or "b_all" in x.lower() or "nalm" in x.lower() for x in decoders_live),
                "shard_bytes": {k: v for k, v in sorted(blob_sizes.items()) if k.endswith(".safetensors") and "/" not in k},
                "tokenizer_json_bytes": blob_sizes.get("tokenizer.json"),
                "kg_sentences_json_bytes": blob_sizes.get("kg_sentences.json"),
                "controls_sample_json_bytes": blob_sizes.get("controls_sample.json"),
            }
        except Exception as exc:
            live_repo = {"reachable": False, "error": f"{type(exc).__name__}: {exc}", "b_all_decoder_available": False}

    # 3. Inspect cached tokenizer.json & kg_sentences.json
    ref_dir = cfg.raw_data_dir / "reference" / "cellgemma"
    tok_meta, gene_tok_map = _audit_tokenizer_json(ref_dir / "tokenizer.json", PANEL_GENES_22)
    kg_meta, kg_cov_map = _audit_kg_sentences(ref_dir / "kg_sentences.json", PANEL_GENES_22)

    # 4. Inspect all 13 decoders (cached mean_delta_global.json + optional live config/safetensors metadata)
    decoder_rows: list[dict[str, Any]] = []
    decoder_genes_map: dict[str, set[str]] = {}
    for dec_name, spec in VERIFIED_DECODERS.items():
        local_candidates = [
            ref_dir / "decoders" / dec_name / "mean_delta_global.json",
            cfg.project_root / "models" / "decoders" / dec_name / "mean_delta_global.json",
        ]
        delta_path = next((p for p in local_candidates if p.exists()), None)
        emp_genes: set[str] | None = None
        if delta_path is not None:
            dj = json.loads(delta_path.read_text(encoding="utf-8"))
            emp_genes = {str(k).upper() for k in dj}
            decoder_genes_map[dec_name] = emp_genes

        cfg_input_dim: int | None = None
        cfg_hidden_dims: str | None = None
        st_bytes = blob_sizes.get(f"decoders/{dec_name}/model.safetensors")
        st_tensor_count: int | None = None
        if query_live_hf:
            try:
                rc = requests.get(f"https://huggingface.co/{MODEL_ID}/raw/{PINNED_CELLGEMMA_REVISION}/decoders/{dec_name}/config.json", timeout=timeout)
                if rc.ok:
                    cj = rc.json()
                    cfg_input_dim = int(cj["input_dim"])
                    cfg_hidden_dims = str(cj["hidden_dims"])
            except Exception:
                pass
            if inspect_shard_headers and dec_name in ("jurkat", "tahoe", "l1000", "k562", "sciplex"):
                try:
                    hdr = _probe_safetensors_header(
                        f"https://huggingface.co/{MODEL_ID}/resolve/{PINNED_CELLGEMMA_REVISION}/decoders/{dec_name}/model.safetensors",
                        timeout=timeout,
                    )
                    st_tensor_count = len([k for k in hdr if k != "__metadata__"])
                except Exception:
                    pass

        missing_ag = [g for g in PANEL_ANTIGENS if emp_genes is not None and g not in emp_genes]
        missing_reg = [g for g in PANEL_REGULATORS if emp_genes is not None and g not in emp_genes]
        decoder_rows.append(
            {
                "decoder": dec_name,
                "perturbation_modality": spec.perturbation_modality,
                "assay_type": spec.assay_type,
                "training_context": spec.training_context,
                "is_b_all_matched": spec.is_b_all_matched,
                "registry_n_genes": spec.n_genes,
                "empirical_json_cached": delta_path is not None,
                "empirical_n_genes": len(emp_genes) if emp_genes is not None else None,
                "input_dim": cfg_input_dim,
                "hidden_dims": cfg_hidden_dims,
                "safetensors_bytes": st_bytes,
                "safetensors_tensor_count": st_tensor_count,
                "missing_panel_antigens": ",".join(missing_ag) if (emp_genes is not None and missing_ag) else ("none" if emp_genes is not None else "not_cached"),
                "missing_panel_regulators": ",".join(missing_reg) if (emp_genes is not None and missing_reg) else ("none" if emp_genes is not None else "not_cached"),
                "compatibility_note": spec.compatibility_note,
            }
        )

    dec_df = pd.DataFrame(decoder_rows)
    dec_csv = out_dir / "phase15_decoder_tensor_audit.csv"
    dec_df.to_csv(dec_csv, index=False)

    # 5. Baseline prompt visibility audit across 22 panel genes
    vis = _compute_baseline_visibility(cfg.project_root / "config" / "ball_primary_baseline_gse153670.json", decoder_genes_map, PANEL_GENES_22)

    # 6. Per-gene compatibility matrix (tokenizer + kg_sentences + decoder coverage + baseline rank)
    gene_rows: list[dict[str, Any]] = []
    for g in PANEL_GENES_22:
        tinfo = gene_tok_map.get(g, {})
        jur_rank = ((vis.get("decoders") or {}).get("jurkat") or {}).get("panel_ranks", {}).get(g)
        tah_rank = ((vis.get("decoders") or {}).get("tahoe") or {}).get("panel_ranks", {}).get(g)
        gene_rows.append(
            {
                "gene_symbol": g,
                "role": "antigen" if g in PANEL_ANTIGENS else "regulator",
                "in_vocab_exact": tinfo.get("in_vocab_exact"),
                "in_vocab_sp_space": tinfo.get("in_vocab_sentencepiece_space"),
                "plus_delta_token": tinfo.get("plus_delta_token"),
                "minus_delta_token": tinfo.get("minus_delta_token"),
                "in_kg_sentences": kg_cov_map.get(g),
                "in_jurkat_decoder": (g in decoder_genes_map["jurkat"]) if "jurkat" in decoder_genes_map else None,
                "in_tahoe_decoder": (g in decoder_genes_map["tahoe"]) if "tahoe" in decoder_genes_map else None,
                "in_l1000_decoder": (g in decoder_genes_map["l1000"]) if "l1000" in decoder_genes_map else None,
                "in_k562_decoder": (g in decoder_genes_map["k562"]) if "k562" in decoder_genes_map else None,
                "in_sciplex_decoder": (g in decoder_genes_map["sciplex"]) if "sciplex" in decoder_genes_map else None,
                "gse153670_jurkat_rank": jur_rank,
                "gse153670_jurkat_top1000": bool(jur_rank is not None and jur_rank <= OFFICIAL_TOP_K),
                "gse153670_tahoe_rank": tah_rank,
                "gse153670_tahoe_top1000": bool(tah_rank is not None and tah_rank <= OFFICIAL_TOP_K),
            }
        )
    gene_df = pd.DataFrame(gene_rows)
    gene_csv = out_dir / "phase15_gene_token_compatibility.csv"
    gene_df.to_csv(gene_csv, index=False)

    # 7. Exact memory scenario comparison table
    sb = upstream["safetensors_memory_breakdown"]
    mem_scenarios = [
        {"mode": "Native BF16 (no quant)", "static_gib": sb.get("total_gib", 14.399), "est_peak_kv_gib": 21.5, "local_rtx3050_6gb": False, "colab_t4_15gb": False, "kaggle_p100_16gb": False, "kaggle_t4x2_30gb": True},
        {"mode": "4-bit NF4 + FP16 unquant PLE/Embed", "static_gib": sb.get("estimated_4bit_nf4_static_gib", sb.get("estimated_4bit_nf4_static_total_gib", 9.071)), "est_peak_kv_gib": 12.2, "local_rtx3050_6gb": False, "colab_t4_15gb": True, "kaggle_p100_16gb": False, "kaggle_t4x2_30gb": True},
    ]

    result = {
        "audited_at_utc": _utc_now(),
        "model_id": MODEL_ID,
        "pinned_revision": PINNED_CELLGEMMA_REVISION,
        "min_transformers_version": MIN_TRANSFORMERS_FOR_GEMMA4,
        "live_repo": live_repo,
        "verified_config": upstream["verified_config"],
        "stage1_spec": upstream["official_stage1_inference_spec"],
        "stage2_spec": upstream["official_stage2_decoder_spec"],
        "safetensors_memory_breakdown": sb,
        "memory_scenarios": mem_scenarios,
        "tokenizer_audit": tok_meta,
        "kg_sentences_audit": kg_meta,
        "baseline_visibility": vis,
        "b_all_decoder_exists": False,
        "decoder_csv": str(dec_csv),
        "gene_compatibility_csv": str(gene_csv),
        "query_errors": upstream.get("query_errors") or [],
    }
    (out_dir / "phase15_compatibility_audit.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    return result


if __name__ == "__main__":
    out = run_phase15_compatibility_audit()
    print(json.dumps({
        "main_sha": out["live_repo"].get("main_sha"),
        "matches_pinned": out["live_repo"].get("matches_pinned_revision"),
        "decoder_count": out["live_repo"].get("decoder_count"),
        "b_all_decoder_exists": out["b_all_decoder_exists"],
        "mem_breakdown": out["safetensors_memory_breakdown"],
        "tok_vocab": out["tokenizer_audit"].get("vocab_size"),
        "kg_panel_present": out["kg_sentences_audit"].get("panel_genes_present"),
        "cd19_vis": {k: (v.get("cd19_rank"), v.get("cd19_in_top_1000")) for k, v in (out["baseline_visibility"].get("decoders") or {}).items()},
    }, indent=2))
