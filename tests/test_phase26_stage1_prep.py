"""Targeted tests for Phase 26 CellGemma Stage 1 prompt preparation, safeguards, and deliverables."""

from __future__ import annotations

import csv
import hashlib
import json
import re
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest
import torch
from torch import nn

from src.cellgemma.input_formatter import OFFICIAL_CELLGEMMA_PREAMBLE
from src.validation.phase26_stage1_prep import (
    DEFAULT_PROMPTS_OUT,
    DEFAULT_REPORTS_DIR,
    DIAGNOSTIC_LOGITS_TO_KEEP,
    ESTIMATED_4BIT_STATIC_WEIGHTS_GIB,
    ESTIMATED_LARGEST_SINGLE_MODULE_GIB,
    GPU_ACTIVATION_HEADROOM_GIB,
    LIBRARY_TO_HGNC_ALIAS,
    MIN_FREE_VRAM_GIB,
    _apply_t4_sm75_fp32_compat_patch,
    build_multi_gpu_memory_plan,
    inspect_model_device_placement,
    inspect_runtime_preflight,
    parse_official_residual_tokens,
    resolve_hgnc_symbol,
    resolve_sharded_input_device,
    run_stage1_gpu_test,
    validate_finite_logits_bounded,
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


def _make_fake_cuda(
    gpu_specs: list[tuple[str, tuple[int, int], float, float]],
    *,
    allocated_gib: list[float] | None = None,
    reserved_gib: list[float] | None = None,
    peak_gib: list[float] | None = None,
) -> tuple[SimpleNamespace, list[str]]:
    """Build a mock torch.cuda module with per-GPU specs: (name, cc, free_gib, total_gib)."""
    events: list[str] = []
    allocs = allocated_gib if allocated_gib is not None else [0.0] * len(gpu_specs)
    resvs = reserved_gib if reserved_gib is not None else [0.0] * len(gpu_specs)
    peaks = peak_gib if peak_gib is not None else list(allocs)

    fake_cuda = SimpleNamespace(
        is_available=lambda: len(gpu_specs) > 0,
        device_count=lambda: len(gpu_specs),
        get_device_name=lambda idx: gpu_specs[idx][0],
        get_device_capability=lambda idx: gpu_specs[idx][1],
        mem_get_info=lambda idx: (
            int(gpu_specs[idx][2] * 1024**3),
            int(gpu_specs[idx][3] * 1024**3),
        ),
        memory_allocated=lambda idx: int(allocs[idx] * 1024**3),
        memory_reserved=lambda idx: int(resvs[idx] * 1024**3),
        max_memory_allocated=lambda idx: int(peaks[idx] * 1024**3),
        manual_seed_all=lambda seed: events.append(f"seed:{seed}"),
        empty_cache=lambda: events.append("empty_cache"),
        _is_in_bad_fork=lambda: False,
    )
    return fake_cuda, events


def _install_fake_ml_pkgs(monkeypatch: pytest.MonkeyPatch, fake_cuda: SimpleNamespace, *, from_pretrained_fn=None) -> None:
    monkeypatch.setattr(torch, "cuda", fake_cuda)
    fake_tf = SimpleNamespace(
        __version__="5.24.1",
        Gemma4ForCausalLM=SimpleNamespace(from_pretrained=from_pretrained_fn or (lambda *a, **kw: None)),
        AutoTokenizer=SimpleNamespace(from_pretrained=lambda *a, **kw: None),
        BitsAndBytesConfig=lambda **kw: kw,
    )
    monkeypatch.setitem(sys.modules, "transformers", fake_tf)
    monkeypatch.setitem(sys.modules, "bitsandbytes", SimpleNamespace(__version__="0.51.0"))
    monkeypatch.setitem(sys.modules, "accelerate", SimpleNamespace(__version__="1.12.0"))
    monkeypatch.setitem(sys.modules, "safetensors", SimpleNamespace(__version__="0.8.0"))
    monkeypatch.setitem(sys.modules, "huggingface_hub", SimpleNamespace(__version__="2.7.0"))


def test_multi_gpu_memory_plan_scenarios() -> None:
    assert MIN_FREE_VRAM_GIB == 13.5
    assert GPU_ACTIVATION_HEADROOM_GIB == 2.0
    assert ESTIMATED_4BIT_STATIC_WEIGHTS_GIB == 9.1
    assert ESTIMATED_LARGEST_SINGLE_MODULE_GIB == 5.7

    # 1. Single healthy GPU (14.56 GiB free)
    single = build_multi_gpu_memory_plan(
        [{"index": 0, "name": "Tesla T4", "compute_capability": "7.5", "free_vram_gib": 14.56, "total_vram_gib": 14.56}],
        ram_free_gib=26.0,
    )
    assert single["eligible"] is True
    assert single["device_map"] == "auto"
    assert single["participating_gpu_ids"] == [0]
    assert single["aggregate_free_vram_gib"] == pytest.approx(14.56)
    assert single["usable_aggregate_vram_gib"] == pytest.approx(12.56)
    assert single["max_memory"][0] == f"{int(12.56 * 1024)}MiB"
    assert single["max_memory"]["cpu"] == f"{int(22.0 * 1024)}MiB"

    # 2. Clean dual T4 (14.46 + 14.46 GiB free) -> balanced sharding across both GPUs
    dual_clean = build_multi_gpu_memory_plan(
        [
            {"index": 0, "name": "Tesla T4", "compute_capability": "7.5", "free_vram_gib": 14.46, "total_vram_gib": 14.56},
            {"index": 1, "name": "Tesla T4", "compute_capability": "7.5", "free_vram_gib": 14.46, "total_vram_gib": 14.56},
        ],
        ram_free_gib=28.0,
    )
    assert dual_clean["eligible"] is True
    assert dual_clean["participating_gpu_ids"] == [0, 1]
    assert dual_clean["anchor_gpu_id"] == 1
    assert dual_clean["aggregate_free_vram_gib"] == pytest.approx(28.92)
    assert dual_clean["max_memory"][0] == "6195MiB"  # 6.05 GiB cap forces Accelerate to shard onto GPU 1
    assert dual_clean["max_memory"][1] == f"{int(12.46 * 1024)}MiB"

    # 3. Exact Kaggle imbalanced dual T4 scenario (2.97 GiB GPU 0 + 14.46 GiB GPU 1)
    imbalanced = build_multi_gpu_memory_plan(
        [
            {"index": 0, "name": "Tesla T4", "compute_capability": "7.5", "free_vram_gib": 2.97, "total_vram_gib": 14.56},
            {"index": 1, "name": "Tesla T4", "compute_capability": "7.5", "free_vram_gib": 14.46, "total_vram_gib": 14.56},
        ],
        ram_free_gib=28.0,
    )
    assert imbalanced["eligible"] is True
    assert imbalanced["aggregate_free_vram_gib"] == pytest.approx(17.43)
    assert imbalanced["participating_gpu_ids"] == [1]
    assert imbalanced["excluded_gpu_ids"] == [0]
    assert imbalanced["max_memory"][0] == "0MiB"
    assert imbalanced["max_memory"][1] == f"{int(12.46 * 1024)}MiB"
    assert any("Excluded congested GPU(s) [0]" in w for w in imbalanced["warnings"])

    # 4. Insufficient aggregate memory (6.0 + 6.0 = 12.0 < 13.5 GiB)
    low_agg = build_multi_gpu_memory_plan(
        [
            {"index": 0, "name": "Tesla T4", "compute_capability": "7.5", "free_vram_gib": 6.0, "total_vram_gib": 14.56},
            {"index": 1, "name": "Tesla T4", "compute_capability": "7.5", "free_vram_gib": 6.0, "total_vram_gib": 14.56},
        ],
        ram_free_gib=28.0,
    )
    assert low_agg["eligible"] is False
    assert any(b.startswith("INSUFFICIENT_VRAM") for b in low_agg["blockers"])

    # 5. Aggregate >= 13.5 GiB (14.0 GiB), usable >= 9.1 (10.0 GiB), BUT insufficient per-GPU placement (< 5.7 GiB PLE module)
    bad_per_gpu = build_multi_gpu_memory_plan(
        [
            {"index": 0, "name": "Tesla T4", "compute_capability": "7.5", "free_vram_gib": 7.0, "total_vram_gib": 14.56},
            {"index": 1, "name": "Tesla T4", "compute_capability": "7.5", "free_vram_gib": 7.0, "total_vram_gib": 14.56},
        ],
        ram_free_gib=28.0,
    )
    assert bad_per_gpu["eligible"] is False
    assert bad_per_gpu["aggregate_free_vram_gib"] == pytest.approx(14.0)
    assert bad_per_gpu["usable_aggregate_vram_gib"] == pytest.approx(10.0)
    assert bad_per_gpu["max_single_gpu_usable_gib"] == pytest.approx(5.0)
    assert any(b.startswith("INSUFFICIENT_PER_GPU_PLACEMENT_CAPACITY") for b in bad_per_gpu["blockers"])

    # 6. Pascal SM 6.0 rejected cleanly
    pascal = build_multi_gpu_memory_plan(
        [{"index": 0, "name": "Tesla P100", "compute_capability": "6.0", "free_vram_gib": 15.5, "total_vram_gib": 16.0}],
        ram_free_gib=28.0,
    )
    assert pascal["eligible"] is False
    assert any(b.startswith("UNSUPPORTED_GPU_COMPUTE_CAPABILITY") for b in pascal["blockers"])

    # 7. Low CPU RAM headroom emits explicit warning and caps cpu budget at 0MiB
    low_ram = build_multi_gpu_memory_plan(
        [{"index": 0, "name": "Tesla T4", "compute_capability": "7.5", "free_vram_gib": 14.5, "total_vram_gib": 14.56}],
        ram_free_gib=3.5,
    )
    assert low_ram["eligible"] is True
    assert low_ram["max_memory"]["cpu"] == "0MiB"
    assert any("LOW_CPU_RAM_HEADROOM" in w for w in low_ram["warnings"])


def test_preflight_reports_all_gpus_and_sharded_input_device(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    fake_cuda, _ = _make_fake_cuda(
        [
            ("Tesla T4", (7, 5), 2.97, 14.56),
            ("Tesla T4", (7, 5), 14.46, 14.56),
        ]
    )
    _install_fake_ml_pkgs(monkeypatch, fake_cuda)

    pf = inspect_runtime_preflight(models_cache_dir=tmp_path / "hf_cache", min_free_disk_gib=0.1)
    assert pf["eligible_for_stage1_4bit"] is True
    assert pf["gpu_count"] == 2
    assert pf["gpu_names"] == ["Tesla T4", "Tesla T4"]
    assert pf["gpu0_free_vram_gib"] == pytest.approx(2.97)
    assert pf["aggregate_free_vram_gib"] == pytest.approx(17.43)
    assert pf["aggregate_total_vram_gib"] == pytest.approx(29.12)
    assert pf["free_vram_gib"] == pytest.approx(17.43)
    assert len(pf["per_gpu_devices"]) == 2
    assert pf["memory_plan"]["max_memory"][0] == "0MiB"

    # Sharded input device resolution must ignore stale model.device / meta device
    class _MetaEmb:
        weight = SimpleNamespace(device=torch.device("meta"))

    sharded_via_map = SimpleNamespace(
        device=torch.device("meta"),
        get_input_embeddings=lambda: _MetaEmb(),
        hf_device_map={"model.embed_tokens": 1, "model.layers.0": 0},
        parameters=lambda: iter([]),
    )
    # Without CUDA present locally torch.device("cuda:1") still constructs cleanly
    assert str(resolve_sharded_input_device(sharded_via_map)) == "cuda:1"

    class _CpuEmb:
        weight = SimpleNamespace(device=torch.device("cpu"))

    emb_wins = SimpleNamespace(
        device=torch.device("meta"),
        get_input_embeddings=lambda: _CpuEmb(),
        hf_device_map={"model.embed_tokens": 1},
    )
    assert str(resolve_sharded_input_device(emb_wins)) == "cpu"


def test_bounded_finite_logits_validation_and_fallback() -> None:
    seen_kwargs: list[dict[str, object]] = []

    class _BoundedModel:
        def __call__(self, input_ids, use_cache=False, logits_to_keep=None):
            seen_kwargs.append({"use_cache": use_cache, "logits_to_keep": logits_to_keep})
            seq = int(logits_to_keep) if logits_to_keep is not None else int(input_ids.shape[1])
            return SimpleNamespace(logits=torch.zeros(1, seq, 32, dtype=torch.float16))

    inputs = {"input_ids": torch.ones(1, 128, dtype=torch.long)}
    res = validate_finite_logits_bounded(_BoundedModel(), inputs, logits_to_keep=DIAGNOSTIC_LOGITS_TO_KEEP, target_label="JAK1")
    assert res["checked"] is True
    assert res["logits_check_mode"] == "logits_to_keep"
    assert res["output_shape"] == [1, 8, 32]
    assert res["elements_checked"] == 256
    assert res["nan_count"] == 0 and res["inf_count"] == 0
    assert seen_kwargs == [{"use_cache": False, "logits_to_keep": 8}]

    # Model without logits_to_keep falls back cleanly to slicing trailing k positions
    class _LegacyModel:
        def __call__(self, input_ids, use_cache=False):
            return SimpleNamespace(logits=torch.zeros(1, int(input_ids.shape[1]), 16, dtype=torch.float16))

    fb = validate_finite_logits_bounded(_LegacyModel(), inputs, logits_to_keep=4, target_label="JAK1")
    assert fb["logits_check_mode"] == "last_k_slice_fallback"
    assert fb["output_shape"] == [1, 4, 16]

    # Non-finite logit in trailing window must fail loudly
    class _NanModel:
        def __call__(self, input_ids, use_cache=False, logits_to_keep=None):
            lg = torch.zeros(1, int(logits_to_keep or 4), 16, dtype=torch.float16)
            lg[0, -1, 3] = float("nan")
            return SimpleNamespace(logits=lg)

    with pytest.raises(RuntimeError, match="Non-finite logits detected on JAK1"):
        validate_finite_logits_bounded(_NanModel(), inputs, logits_to_keep=4, target_label="JAK1")


def test_run_stage1_gpu_test_mocked_dual_gpu_sharding_and_offload_guard(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    captured_load_kwargs: dict[str, object] = {}
    captured_forward_kwargs: list[dict[str, object]] = []

    class _FakeBatch(dict):
        def to(self, dev):
            return _FakeBatch({k: v for k, v in self.items()})

    class _FakeTok:
        eos_token_id = 1
        pad_token_id = 0

        def __init__(self) -> None:
            self.added_tokens_decoder: dict[int, object] = {}

        def convert_tokens_to_ids(self, tok: str) -> int:
            return 2

        def __call__(self, text: str, return_tensors: str = "pt", add_special_tokens: bool = False):
            return _FakeBatch({"input_ids": torch.tensor([[10, 11, 12, 13]], dtype=torch.long)})

        def decode(self, ids, skip_special_tokens: bool = True) -> str:
            return " -CD19 +PAX5"

    class _MockProj(nn.Module):
        def __init__(self) -> None:
            super().__init__()
            self.compute_dtype = torch.float16

        def forward(self, x):
            return x

    class _MockMLP(nn.Module):
        def __init__(self) -> None:
            super().__init__()
            self.act_fn = nn.GELU()
            self.gate_proj = nn.Linear(2, 2, bias=False).half()
            self.up_proj = nn.Linear(2, 2, bias=False).half()
            self.down_proj = _MockProj()

    class _FakeShardedModel:
        def __init__(self, hf_map: dict[str, object]) -> None:
            self.hf_device_map = hf_map
            self.device = torch.device("meta")
            self.model = SimpleNamespace(layers=[SimpleNamespace(mlp=_MockMLP(), per_layer_projection=_MockProj())])
            self.lm_head = nn.Linear(2, 8, bias=False).half()

        def eval(self):
            return self

        def get_input_embeddings(self):
            return SimpleNamespace(weight=SimpleNamespace(device=torch.device("cpu")))

        def __call__(self, input_ids, use_cache=False, logits_to_keep=None):
            captured_forward_kwargs.append({"use_cache": use_cache, "logits_to_keep": logits_to_keep})
            return SimpleNamespace(logits=torch.zeros(1, int(logits_to_keep or 2), 8, dtype=torch.float16))

        def generate(self, input_ids, **kwargs):
            return torch.cat([input_ids, torch.tensor([[5, 6]], dtype=torch.long)], dim=1)

    def _make_loader(fake_model: _FakeShardedModel):
        def _loader(model_id: str, **kw):
            captured_load_kwargs.clear()
            captured_load_kwargs.update(kw)
            return fake_model
        return _loader

    # Pre-construct PyTorch nn.Module fakes before replacing sys.modules["torch"] with mock CUDA namespace.
    dual_model = _FakeShardedModel(
        {"model.embed_tokens": 0, "model.layers.0": 0, "model.embed_tokens_per_layer": 1, "lm_head": 1}
    )
    offload_model = _FakeShardedModel({"model.embed_tokens": 0, "model.layers.0": "cpu"})
    m_patch = SimpleNamespace(
        model=SimpleNamespace(layers=[SimpleNamespace(mlp=_MockMLP(), per_layer_projection=_MockProj())]),
        lm_head=nn.Linear(2, 4, bias=False).half(),
    )

    # Dual clean T4 mock verifying device_map="auto", max_memory, hf_device_map, bounded logits, T4 patch, cleanup
    fake_cuda, events = _make_fake_cuda(
        [("Tesla T4", (7, 5), 14.46, 14.56), ("Tesla T4", (7, 5), 14.46, 14.56)],
        allocated_gib=[3.4, 5.7],
        reserved_gib=[3.9, 6.2],
        peak_gib=[4.1, 6.5],
    )
    _install_fake_ml_pkgs(
        monkeypatch,
        fake_cuda,
        from_pretrained_fn=_make_loader(dual_model),
    )
    monkeypatch.setitem(
        sys.modules,
        "transformers",
        SimpleNamespace(
            __version__="5.24.1",
            Gemma4ForCausalLM=SimpleNamespace(from_pretrained=_make_loader(dual_model)),
            AutoTokenizer=SimpleNamespace(from_pretrained=lambda *a, **kw: _FakeTok()),
            BitsAndBytesConfig=lambda **kw: kw,
        ),
    )

    monkeypatch.setattr("src.validation.phase26_stage1_prep.MIN_FREE_DISK_GIB", 0.01)
    status = run_stage1_gpu_test(
        reports_dir=tmp_path / "ok",
        models_cache_dir=tmp_path / "hf_cache",
        allow_download=True,
        smoke_target="JAK1",
        smoke_max_new_tokens=32,
        run_all_17=False,
    )
    assert status["status"] == "EXECUTED_STAGE1_SMOKE_ONLY"
    assert captured_load_kwargs["device_map"] == "auto"
    assert captured_load_kwargs["max_memory"][0] == "6195MiB"
    assert captured_load_kwargs["max_memory"][1] == f"{int(12.46 * 1024)}MiB"
    assert status["device_placement"]["cuda_devices_used"] == [0, 1]
    assert status["device_placement"]["multi_gpu_sharding_active"] is True
    assert status["device_placement"]["per_gpu_memory_gib"][0]["allocated_vram_gib"] == pytest.approx(3.4)
    assert status["device_placement"]["per_gpu_memory_gib"][1]["allocated_vram_gib"] == pytest.approx(5.7)
    assert status["patch_info"]["patch_applied"] is True
    assert status["patch_info"]["lm_head_cross_device_cast_patched"] is True
    assert captured_forward_kwargs == [{"use_cache": False, "logits_to_keep": 8}]
    assert "empty_cache" in events
    row = json.loads((tmp_path / "ok" / "phase26_stage1_raw_outputs.jsonl").read_text(encoding="utf-8").strip())
    assert row["b_all_decoder_matched"] is False
    assert row["logits_check_mode"] == "logits_to_keep"
    assert row["per_gpu_peak_allocated_vram_gib"] == {"0": 4.1, "1": 6.5}
    assert row["interpretation_scope"] == "technical_stage1_residual_token_emission_not_biological_restoration"

    # CPU offload of 4-bit model must abort loudly instead of proceeding
    monkeypatch.setitem(
        sys.modules,
        "transformers",
        SimpleNamespace(
            __version__="5.24.1",
            Gemma4ForCausalLM=SimpleNamespace(from_pretrained=_make_loader(offload_model)),
            AutoTokenizer=SimpleNamespace(from_pretrained=lambda *a, **kw: _FakeTok()),
            BitsAndBytesConfig=lambda **kw: kw,
        ),
    )
    with pytest.raises(RuntimeError, match="offloaded module"):
        run_stage1_gpu_test(
            reports_dir=tmp_path / "offload",
            models_cache_dir=tmp_path / "hf_cache",
            allow_download=True,
            smoke_target="JAK1",
            run_all_17=False,
        )

    # Verify inspect_model_device_placement warns honestly if dual participating GPUs collapse to 1 GPU
    one_gpu_model = SimpleNamespace(hf_device_map={"model.embed_tokens": 0, "model.layers.0": 0})
    dp_warn = inspect_model_device_placement(one_gpu_model, participating_gpu_ids=[0, 1], torch_mod=sys.modules["torch"])
    assert dp_warn["multi_gpu_sharding_active"] is False
    assert dp_warn["used_all_participating_gpus"] is False
    assert len(dp_warn["warnings"]) == 1

    # Verify cross-device lm_head cast in Turing patch does not drop device attribute
    pinfo = _apply_t4_sm75_fp32_compat_patch(m_patch)
    assert pinfo["lm_head_cross_device_cast_patched"] is True
    out = m_patch.lm_head(torch.randn(1, 2, dtype=torch.float32))
    assert out.shape == (1, 4)
    assert out.dtype == torch.float16


def test_model_loader_dual_gpu_max_memory_and_placement_telemetry(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from dataclasses import replace

    from config.settings import get_settings
    import src.cellgemma.model_loader as ml_mod
    import src.cloud.cloud_runtime as cr_mod

    captured_kw: dict[str, object] = {}
    fake_cuda, _ = _make_fake_cuda(
        [("Tesla T4", (7, 5), 14.46, 14.56), ("Tesla T4", (7, 5), 14.46, 14.56)],
        allocated_gib=[3.2, 5.9],
        reserved_gib=[3.8, 6.4],
        peak_gib=[4.0, 6.6],
    )
    fake_cuda.get_device_properties = lambda idx: SimpleNamespace(name="Tesla T4", total_memory=int(14.56 * 1024**3))
    fake_cuda.is_bf16_supported = lambda including_emulation=True: bool(including_emulation)
    fake_torch = SimpleNamespace(
        __version__="2.6.0+cu121",
        cuda=fake_cuda,
        float16=torch.float16,
        float32=torch.float32,
        bfloat16=torch.bfloat16,
        device=torch.device,
        isnan=torch.isnan,
        isinf=torch.isinf,
        inference_mode=torch.inference_mode,
    )
    pkgs = {
        "torch": "2.6.0",
        "transformers": "5.24.1",
        "bitsandbytes": "0.51.0",
        "accelerate": "1.12.0",
        "safetensors": "0.8.0",
        "huggingface_hub": "2.7.0",
        "pandas": "3.0.5",
        "scipy": "1.18.1",
    }
    monkeypatch.setattr(cr_mod, "_get_package_version", lambda k: pkgs.get(k))
    monkeypatch.setitem(sys.modules, "torch", fake_torch)
    monkeypatch.setattr(ml_mod, "torch", fake_torch, raising=False)

    class _FakeShardedAutoModel:
        def __init__(self) -> None:
            self.hf_device_map = {"model.embed_tokens": 0, "model.embed_tokens_per_layer": 1, "lm_head": 1}

        def eval(self):
            return self

    def _fake_from_pretrained(*a, **kw):
        captured_kw.clear()
        captured_kw.update(kw)
        return _FakeShardedAutoModel()

    monkeypatch.setitem(
        sys.modules,
        "transformers",
        SimpleNamespace(
            __version__="5.24.1",
            Gemma4ForCausalLM=object,
            AutoTokenizer=SimpleNamespace(from_pretrained=lambda *a, **kw: object()),
            AutoModelForCausalLM=SimpleNamespace(from_pretrained=_fake_from_pretrained),
            BitsAndBytesConfig=lambda **kw: kw,
        ),
    )
    monkeypatch.setitem(sys.modules, "bitsandbytes", SimpleNamespace(__version__="0.51.0"))

    cfg = replace(get_settings(), reports_dir=tmp_path / "reports")
    _, _, info = ml_mod.load_cellgemma_stage1_model(
        settings=cfg,
        allow_download=True,
        prefer_4bit=True,
        models_cache_dir=tmp_path / "models",
        apply_t4_fp32_workaround=False,
        verify_finite_logits=False,
    )
    assert captured_kw["device_map"] == "auto"
    assert captured_kw["max_memory"][0] == "6195MiB"
    assert captured_kw["max_memory"][1] == f"{int(12.46 * 1024)}MiB"
    assert info["multi_gpu_sharding_active"] is True
    assert info["device_placement"]["cuda_devices_used"] == [0, 1]
    assert info["device_placement"]["per_gpu_memory_gib"][0]["allocated_vram_gib"] == pytest.approx(3.2)
    assert info["device_placement"]["per_gpu_memory_gib"][1]["allocated_vram_gib"] == pytest.approx(5.9)
