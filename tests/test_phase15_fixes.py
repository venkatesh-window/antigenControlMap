"""Targeted unit tests for Stage 2 CellGemma/cloud bug fixes (all isolated in tmp_path)."""

from __future__ import annotations

from dataclasses import replace
import json
from pathlib import Path
import shutil
import sys
from types import SimpleNamespace
import zipfile

import numpy as np
import pandas as pd
import pytest
import torch
from torch import nn

from config.settings import get_settings
import src.cellgemma.decoder_registry as dr_mod
import src.cellgemma.inference_engine as ie_mod
import src.cellgemma.model_loader as ml_mod
import src.cellgemma.perturbation_adapter as pa_mod
from src.cellgemma.phase15_preflight import ingest_phase15_cloud_bundle, normalize_phase15_prediction_schema
from src.cloud.cloud_runtime import PINNED_CELLGEMMA_REVISION
from src.cloud.cloud_storage import resolve_cloud_storage_paths
from src.cloud.kaggle_adapter import setup_kaggle_workspace


def _isolated_settings(tmp_path: Path):
    cfg = get_settings()
    rep = tmp_path / "reports"
    rep.mkdir(parents=True, exist_ok=True)
    return replace(cfg, reports_dir=rep)


class _MockLinear4bit(nn.Module):
    """Minimal mock behaving like BitsAndBytes Linear4bit where compute_dtype controls matmul dtype."""

    def __init__(self, dim: int = 4) -> None:
        super().__init__()
        self.compute_dtype = torch.float16
        self.weight_f32 = nn.Parameter(torch.randn(dim, dim) * 0.05)

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        w = self.weight_f32.to(device=x.device, dtype=self.compute_dtype)
        return torch.nn.functional.linear(x.to(dtype=self.compute_dtype), w)


class _DummyMLP(nn.Module):
    def __init__(self, dim: int = 4) -> None:
        super().__init__()
        self.act_fn = nn.GELU()
        self.gate_proj = nn.Linear(dim, dim, bias=False).half()
        self.up_proj = nn.Linear(dim, dim, bias=False).half()
        self.down_proj = _MockLinear4bit(dim)


class _DummyLayer(nn.Module):
    def __init__(self, dim: int = 4) -> None:
        super().__init__()
        self.mlp = _DummyMLP(dim)
        self.per_layer_projection = _MockLinear4bit(dim)


class _DummyGemma4Model(nn.Module):
    def __init__(self, vocab: int = 16, dim: int = 4, n_layers: int = 2, inject_nan: bool = False) -> None:
        super().__init__()
        self.inject_nan = inject_nan
        self.embed = nn.Embedding(vocab, dim)
        self.model = SimpleNamespace(layers=nn.ModuleList([_DummyLayer(dim) for _ in range(n_layers)]))
        self.lm_head = nn.Linear(dim, vocab, bias=False).half()

    def get_input_embeddings(self) -> nn.Embedding:
        return self.embed

    def forward(self, input_ids: torch.Tensor, use_cache: bool = False, **_: object) -> SimpleNamespace:
        x = self.embed(input_ids).half()
        for layer in self.model.layers:
            x = layer.mlp(x.half())
        # Simulate FP32 output leaving MLP before lm_head cast (reproduces Cell 144 dtype crash without patch)
        x = x.float()
        logits = self.lm_head(x)
        if self.inject_nan:
            logits = logits.clone()
            logits[0, 0, 0] = float("nan")
        return SimpleNamespace(logits=logits)


class _DummyTokenizer:
    eos_token_id = 1
    pad_token_id = 0
    unk_token_id = 2

    def convert_tokens_to_ids(self, tok: str) -> int:
        return 2 if tok == "<turn|>" else 3  # Returns unk_token_id for <turn|> to test filtering

    def __call__(self, text: str, return_tensors: str = "pt", add_special_tokens: bool = False):
        return _DummyBatch({"input_ids": torch.tensor([[4, 5, 6]], dtype=torch.long)})

    def decode(self, token_ids, skip_special_tokens: bool = True) -> str:
        return "+CD19 -CD22"


class _DummyBatch(dict):
    def to(self, device):
        return _DummyBatch({k: v.to(device) for k, v in self.items()})


def test_load_expression_decoder_avoids_double_nesting(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    calls: list[tuple[str, str]] = []
    fake_state = ml_mod.ExpressionDecoder(2, [4]).state_dict()

    def _fake_hf_hub_download(repo_id: str, filename: str, revision: str, local_dir: str | None = None) -> str:
        assert local_dir is not None
        calls.append((filename, str(Path(local_dir))))
        dest = Path(local_dir) / filename
        dest.parent.mkdir(parents=True, exist_ok=True)
        if filename.endswith("config.json"):
            dest.write_text(json.dumps({"input_dim": 2, "hidden_dims": [4]}), encoding="utf-8")
        elif filename.endswith("mean_delta_global.json"):
            dest.write_text(json.dumps({"CD19": 0.1, "CD22": -0.1}), encoding="utf-8")
        elif filename.endswith("model.safetensors"):
            dest.write_bytes(b"mock-safetensors")
        return str(dest)

    fake_hub = SimpleNamespace(hf_hub_download=_fake_hf_hub_download)
    fake_st_torch = SimpleNamespace(load_file=lambda p: fake_state)
    fake_st = SimpleNamespace(torch=fake_st_torch)
    monkeypatch.setitem(sys.modules, "huggingface_hub", fake_hub)
    monkeypatch.setitem(sys.modules, "safetensors", fake_st)
    monkeypatch.setitem(sys.modules, "safetensors.torch", fake_st_torch)

    dec_cache = tmp_path / "models" / "decoders"
    bundle = ml_mod.load_expression_decoder(
        "jurkat",
        cache_dir=dec_cache,
        allow_download=True,
        model_revision=PINNED_CELLGEMMA_REVISION,
    )
    assert bundle.decoder_name == "jurkat"
    assert (dec_cache / "jurkat" / "config.json").exists()
    assert not (dec_cache / "decoders").exists()
    assert all(Path(ld) == tmp_path / "models" for _, ld in calls)

    # Subsequent offline reload must hit cache directly without re-downloading
    calls.clear()
    bundle2 = ml_mod.load_expression_decoder("jurkat", cache_dir=dec_cache, allow_download=False)
    assert bundle2.genes == ["CD19", "CD22"]
    assert calls == []


def test_kaggle_storage_keeps_models_outside_working_even_with_persistent_root(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    cfg = get_settings()
    orig_exists = Path.exists

    def _mock_exists(self: Path) -> bool:
        s = str(self).replace("\\", "/")
        if s in {"/kaggle/working", "/kaggle/tmp", "/tmp"}:
            return True
        return orig_exists(self)

    created: list[str] = []
    monkeypatch.setattr(Path, "exists", _mock_exists)
    monkeypatch.setattr(Path, "mkdir", lambda self, parents=False, exist_ok=False: created.append(str(self).replace("\\", "/")))

    paths = resolve_cloud_storage_paths(
        platform_name="kaggle_notebook",
        persistent_root=Path("/kaggle/working/antigenControlMap/phase4"),
        settings=cfg,
    )
    assert str(paths.models_dir).replace("\\", "/") == "/kaggle/tmp/hf_models_cache"
    assert "/kaggle/working" not in str(paths.models_dir).replace("\\", "/")

    info = setup_kaggle_workspace(kaggle_input_dir=tmp_path / "empty", settings=cfg)
    assert info["ephemeral_models_outside_working"] is True
    assert str(info["models_dir"]).replace("\\", "/") == "/kaggle/tmp/hf_models_cache"


def test_turing_fp32_workaround_and_finite_logits_gate() -> None:
    tok = _DummyTokenizer()

    # Without patch, float -> half mismatch raises RuntimeError (same class as Colab Cell 144)
    unpatched = _DummyGemma4Model(inject_nan=False)
    with pytest.raises(RuntimeError):
        ml_mod.verify_model_logits_finite(unpatched, tok, prompt="hi")

    # Apply hardware-specific workaround -> forward succeeds, all logits finite, explicit non-general flag
    patched = _DummyGemma4Model(inject_nan=False)
    wa = ml_mod.apply_turing_fp32_overflow_workaround(patched)
    assert wa["applied"] is True
    assert wa["workaround_type"] == "hardware_specific_turing_fp16_overflow_workaround"
    assert wa["is_general_model_correction"] is False
    assert wa["mlp_layers_patched"] == 2
    assert wa["per_layer_projections_patched"] == 2
    assert wa["lm_head_cast_applied"] is True
    for layer in patched.model.layers:
        assert layer.per_layer_projection.compute_dtype == torch.float32
        # down_proj.compute_dtype must be restored to float16 after forward
        _ = layer.mlp(torch.randn(1, 2, 4, dtype=torch.float16))
        assert layer.mlp.down_proj.compute_dtype == torch.float16

    finfo = ml_mod.verify_model_logits_finite(patched, tok, prompt="hi")
    assert finfo["all_finite"] is True
    assert finfo["nan_count"] == 0
    assert finfo["inf_count"] == 0

    # Injected NaN must fail loudly
    nan_model = _DummyGemma4Model(inject_nan=True)
    ml_mod.apply_turing_fp32_overflow_workaround(nan_model)
    with pytest.raises(RuntimeError, match="failed finiteness check"):
        ml_mod.verify_model_logits_finite(nan_model, tok, prompt="hi")


def test_pinned_revision_urls_in_decoder_registry_and_perturbation_adapter(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    assert PINNED_CELLGEMMA_REVISION in dr_mod.HF_BASE_URL
    assert "/resolve/main" not in dr_mod.HF_BASE_URL

    requested_urls: list[str] = []

    class _FakeResp:
        def __init__(self, text: str) -> None:
            self.text = text

        def raise_for_status(self) -> None:
            return None

        def iter_content(self, chunk_size: int = 1024):
            yield self.text.encode("utf-8")

        def __enter__(self):
            return self

        def __exit__(self, *args):
            return False

    def _fake_get(url: str, **kwargs):
        requested_urls.append(url)
        if url.endswith("config.json"):
            return _FakeResp(json.dumps({"input_dim": 2, "hidden_dims": [4]}))
        if url.endswith("mean_delta_global.json"):
            return _FakeResp(json.dumps({"CD19": 0.1}))
        return _FakeResp(json.dumps({"ZNF143": "ZNF143 transcription factor"}))

    monkeypatch.setattr(dr_mod.requests, "get", _fake_get)
    monkeypatch.setattr(pa_mod.requests, "get", _fake_get)

    dr_mod.fetch_lightweight_decoder_metadata("jurkat", cache_dir=tmp_path / "dec")
    kg = pa_mod.load_or_fetch_kg_sentences(tmp_path / "kg_sentences.json", allow_download=True)
    assert kg["ZNF143"] == "ZNF143 transcription factor"
    assert len(requested_urls) == 3
    for u in requested_urls:
        assert PINNED_CELLGEMMA_REVISION in u
        assert "/resolve/main/" not in u


def test_inference_engine_repeats_raw_jsonl_eos_errors_and_sanity_isolation(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    tok = _DummyTokenizer()
    # unk_token_id == 2 must be filtered out when <turn|> maps to unk_token_id
    assert ie_mod._build_safe_eos_token_ids(tok, "<turn|>") == 1

    # Mocked single-task multi-repeat run verifying max_new_tokens, per-repeat seeds, JSONL raw output
    genes = ["CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276"]
    dec = ml_mod.ExpressionDecoder(2 * len(genes), [4]).eval()
    fake_bundle = ml_mod.LoadedDecoderBundle(
        decoder_name="jurkat",
        decoder=dec,
        mean_deltas={g: 0.05 for g in genes},
        genes=genes,
    )
    monkeypatch.setattr(ie_mod, "load_expression_decoder", lambda *a, **kw: fake_bundle)

    gen_calls: list[dict[str, object]] = []

    class _FakeGenModel(nn.Module):
        def __init__(self, should_fail: bool = False) -> None:
            super().__init__()
            self.embed = nn.Embedding(16, 4)
            self.should_fail = should_fail

        def get_input_embeddings(self) -> nn.Embedding:
            return self.embed

        def generate(self, **kwargs):
            gen_calls.append(dict(kwargs))
            if self.should_fail:
                raise RuntimeError("Simulated GPU OOM during generation")
            inp = kwargs["input_ids"]
            return torch.cat([inp, torch.tensor([[7, 8]], dtype=torch.long)], dim=1)

    task = {
        "perturbation_id": "CRISPR_KD_ZNF143_jurkat",
        "perturbation_type": "crispr_genetic",
        "perturbation_target": "ZNF143",
        "drug_name": "",
        "decoder": "jurkat",
    }
    ckpt = ie_mod.CheckpointManager(tmp_path / "ckpt", random_seed=42)
    raw_jsonl = tmp_path / "raw_stage1.jsonl"
    per_rep: list[dict[str, object]] = []
    rows, ok, _ = ie_mod._execute_phase8_single_task(
        t=task,
        model=_FakeGenModel(should_fail=False),
        tokenizer=tok,
        kg_map={"ZNF143": "ZNF143 regulates transcription."},
        dec_cache={},
        dec_cache_dir=tmp_path / "decoders",
        raw_baseline_dict={g: 50.0 for g in genes},
        baseline_source="TEST_BASELINE",
        input_is_log2=False,
        top_k=1000,
        ckpt=ckpt,
        n_repeats=3,
        model_revision=PINNED_CELLGEMMA_REVISION,
        now_utc="2026-12-19T00:00:00Z",
        resume_from_checkpoint=False,
        max_new_tokens=256,
        repeat_seeds=[42, 123, 2026],
        raw_outputs_path=raw_jsonl,
        per_repeat_rows_out=per_rep,
    )
    assert ok is True
    assert len(gen_calls) == 3
    assert all(c["max_new_tokens"] == 256 for c in gen_calls)
    assert all(c["eos_token_id"] == 1 for c in gen_calls)
    assert rows[0]["repeat_seeds_used"] == "42;123;2026"
    assert len(per_rep) == 3 * len(genes)
    jsonl_lines = [json.loads(line) for line in raw_jsonl.read_text(encoding="utf-8").splitlines() if line.strip()]
    assert [r["random_seed"] for r in jsonl_lines] == [42, 123, 2026]
    assert all(r["raw_generated_text"] == "+CD19 -CD22" for r in jsonl_lines)

    # Verify runtime error persists traceback JSON cleanly (never silently hidden)
    err_ckpt = ie_mod.CheckpointManager(tmp_path / "err_ckpt", random_seed=42)
    err_rows, err_ok, err_meta = ie_mod._execute_phase8_single_task(
        t=task,
        model=_FakeGenModel(should_fail=True),
        tokenizer=tok,
        kg_map={"ZNF143": "ZNF143 regulates transcription."},
        dec_cache={},
        dec_cache_dir=tmp_path / "decoders",
        raw_baseline_dict={g: 50.0 for g in genes},
        baseline_source="TEST_BASELINE",
        input_is_log2=False,
        top_k=1000,
        ckpt=err_ckpt,
        n_repeats=1,
        model_revision=PINNED_CELLGEMMA_REVISION,
        now_utc="2026-12-19T00:00:00Z",
        resume_from_checkpoint=False,
        max_new_tokens=256,
    )
    assert err_ok is False
    assert err_rows[0]["execution_status"] == "failed_runtime"
    err_log = Path(err_meta["error_log_path"])
    assert err_log.exists()
    assert "Simulated GPU OOM" in err_log.read_text(encoding="utf-8")

    # Verify matched-context sanity check writes ONLY to separate sanity files and tags scope strictly
    ctrl_p = tmp_path / "controls_sample.json"
    ctrl_p.write_text(
        json.dumps({
            "jurkat": {
                "cell_line": "Jurkat",
                "cell_line_id": "CVCL_0065",
                "genes": genes,
                "cells": [{"cell_id": "C1", "prompt_sentence": "CD19 CD22", "expression": [1.0] * len(genes)}],
            }
        }),
        encoding="utf-8",
    )
    sanity_dir = tmp_path / "sanity_only"
    sc = ie_mod.run_matched_context_sanity_check(
        controls_sample_path=ctrl_p,
        decoder_name="jurkat",
        perturbation_type="crispr_genetic",
        target_or_name="ZNF143",
        model=_FakeGenModel(should_fail=False),
        tokenizer=tok,
        dec_cache_dir=tmp_path / "decoders",
        output_dir=sanity_dir,
        kg_map={"ZNF143": "ZNF143 regulates transcription."},
        max_new_tokens=256,
        random_seed=42,
    )
    assert sc["experiment_scope"] == "NATIVE_CONTEXT_TECHNICAL_SANITY_ONLY"
    assert sc["is_b_all_validation"] is False
    assert sc["b_all_context_match"] is False
    assert (sanity_dir / "matched_context_sanity_check.json").exists()
    assert (sanity_dir / "matched_context_sanity_check.csv").exists()
    assert not (sanity_dir / "phase9_cellgemma_predictions.csv").exists()
    assert not (sanity_dir / "phase15_pilot_predictions.csv").exists()


def test_phase15_schema_normalizer_accepts_inference_engine_rows_and_keeps_guards(tmp_path: Path) -> None:
    engine_df = pd.DataFrame([
        {
            "perturbation_id": "CRISPR_KD_ZNF143_jurkat",
            "target_antigen": "CD19",
            "decoder": "jurkat",
            "decoder_context": "Jurkat (T-ALL)",
            "b_all_context_match": True,  # Intentionally wrong; ingestion must force False
            "stage1_emitted_in_target": True,
            "execution_status": "executed",
            "prediction_category": "genuine_stage1_residual_prediction",
            "predicted_expression": 2.3,
            "predicted_log2_fc": -0.2,
            "gpu_vram_peak_gb": 10.5,
            "executed_at_utc": "2026-12-19T00:00:00Z",
            "model_revision": PINNED_CELLGEMMA_REVISION,
        },
        {
            "perturbation_id": "DRUG_Panobinostat_tahoe",
            "target_antigen": "CD19",
            "decoder": "tahoe",
            "decoder_context": "Tahoe-100M",
            "b_all_context_match": False,
            "stage1_emitted_in_target": False,
            "execution_status": "executed",
            "prediction_category": "mean_global_fallback_only",
            "predicted_expression": 2.1,
            "predicted_log2_fc": 0.0,
            "gpu_vram_peak_gb": 10.5,
            "executed_at_utc": "2026-12-19T00:00:00Z",
            "model_revision": PINNED_CELLGEMMA_REVISION,
        },
        {
            "perturbation_id": "CRISPR_KD_PAX5_jurkat",
            "target_antigen": "CD19",
            "decoder": "jurkat",
            "decoder_context": "Jurkat (T-ALL)",
            "b_all_context_match": False,
            "stage1_emitted_in_target": False,
            "execution_status": "not_executed",
            "prediction_category": "not_executed",
            "predicted_expression": np.nan,
            "predicted_log2_fc": np.nan,
            "gpu_vram_peak_gb": np.nan,
            "executed_at_utc": "2026-12-19T00:00:00Z",
            "model_revision": PINNED_CELLGEMMA_REVISION,
        },
        {
            "perturbation_id": "DRUG_Decitabine_tahoe",
            "target_antigen": "CD19",
            "decoder": "tahoe",
            "decoder_context": "Tahoe-100M",
            "b_all_context_match": False,
            "stage1_emitted_in_target": False,
            "execution_status": "failed_runtime",
            "prediction_category": "failed_inference",
            "predicted_expression": np.nan,
            "predicted_log2_fc": np.nan,
            "gpu_vram_peak_gb": np.nan,
            "executed_at_utc": "2026-12-19T00:00:00Z",
            "model_revision": PINNED_CELLGEMMA_REVISION,
        },
        {
            "perturbation_id": "DRUG_Missing_tahoe",
            "target_antigen": "CD19",
            "decoder": "tahoe",
            "decoder_context": "Tahoe-100M",
            "b_all_context_match": False,
            "stage1_emitted_in_target": False,
            "execution_status": "skipped_missing_input",
            "prediction_category": "skipped_missing_input",
            "predicted_expression": np.nan,
            "predicted_log2_fc": np.nan,
            "gpu_vram_peak_gb": np.nan,
            "executed_at_utc": "2026-12-19T00:00:00Z",
            "model_revision": PINNED_CELLGEMMA_REVISION,
        },
    ])
    csv_p = tmp_path / "phase15_pilot_predictions.csv"
    engine_df.to_csv(csv_p, index=False)
    z_p = tmp_path / "bundle.zip"
    with zipfile.ZipFile(z_p, "w") as zf:
        zf.write(csv_p, arcname="phase15_pilot_predictions.csv")

    res = ingest_phase15_cloud_bundle(z_p, write_outputs=False)
    cdf = res["cleaned_df"]
    assert res["summary"]["executed_rows"] == 2
    assert res["summary"]["genuine_residual_rows"] == 1
    assert res["summary"]["mean_global_fallback_rows"] == 1
    assert (~cdf["b_all_decoder_match"]).all()
    assert bool(cdf.loc[cdf["perturbation_id"] == "DRUG_Panobinostat_tahoe", "mean_global_fallback_used"].iloc[0]) is True
    assert bool(cdf.loc[cdf["perturbation_id"] == "CRISPR_KD_ZNF143_jurkat", "mean_global_fallback_used"].iloc[0]) is False
    assert cdf["random_seed"].isna().all()
    assert cdf.loc[cdf["perturbation_id"] == "CRISPR_KD_ZNF143_jurkat", "gpu_vram_peak_gib"].iloc[0] == pytest.approx(10.5)

    # Guard: NaN in executed row must still be rejected
    bad_nan = engine_df.iloc[[0]].copy()
    bad_nan["predicted_expression"] = np.nan
    bad_nan_p = tmp_path / "bad_nan.csv"
    bad_nan.to_csv(bad_nan_p, index=False)
    with pytest.raises(ValueError, match="non-finite predicted_expression"):
        ingest_phase15_cloud_bundle(bad_nan_p, write_outputs=False)
