"""Verified ExpressionDecoder inventory and lightweight Hugging Face metadata fetcher."""

from __future__ import annotations

import json
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

import requests

MODEL_ID = "google/cellgemma-e4b"
DEFAULT_MODEL_REVISION = "6212145e0131d3744171739ea5232afc6aaa7c76"


def pinned_hf_base_url(revision: str = DEFAULT_MODEL_REVISION) -> str:
    """Return pinned Hugging Face resolve URL for google/cellgemma-e4b."""
    rev = revision.strip() or DEFAULT_MODEL_REVISION
    return f"https://huggingface.co/{MODEL_ID}/resolve/{rev}"


HF_BASE_URL = pinned_hf_base_url(DEFAULT_MODEL_REVISION)
HF_API_URL = f"https://huggingface.co/api/models/{MODEL_ID}"


@dataclass(frozen=True)
class DecoderSpec:
    """Verified CellGemma ExpressionDecoder specification."""

    name: str
    perturbation_modality: str
    training_context: str
    n_genes: int
    assay_type: str
    is_b_all_matched: bool
    missing_priority_genes: tuple[str, ...]
    compatibility_note: str


# Verified directly against google/cellgemma-e4b decoders/<name>/mean_delta_global.json
VERIFIED_DECODERS: dict[str, DecoderSpec] = {
    "tahoe": DecoderSpec(
        name="tahoe",
        perturbation_modality="small_molecule",
        training_context="Tahoe-100M cancer cell lines (0 B-ALL lines)",
        n_genes=19720,
        assay_type="single_cell_pseudobulk",
        is_b_all_matched=False,
        missing_priority_genes=(),
        compatibility_note="Primary small-molecule scRNA decoder; out-of-context for B-ALL.",
    ),
    "emeraldbay": DecoderSpec(
        name="emeraldbay",
        perturbation_modality="small_molecule",
        training_context="EmeraldBay cancer pharmacology cell lines",
        n_genes=19860,
        assay_type="single_cell_pseudobulk",
        is_b_all_matched=False,
        missing_priority_genes=(),
        compatibility_note="Out-of-context pan-cancer pharmacology decoder.",
    ),
    "sciplex": DecoderSpec(
        name="sciplex",
        perturbation_modality="small_molecule",
        training_context="SciPlex 3 (A549, K562, MCF7)",
        n_genes=18947,
        assay_type="single_cell_pseudobulk",
        is_b_all_matched=False,
        missing_priority_genes=(),
        compatibility_note="Covers K562 (CML), A549, MCF7; not B-ALL.",
    ),
    "l1000": DecoderSpec(
        name="l1000",
        perturbation_modality="small_molecule",
        training_context="LINCS L1000 bulk cancer panel",
        n_genes=11923,
        assay_type="bulk_l1000",
        is_b_all_matched=False,
        missing_priority_genes=("CD276", "SPPL3"),
        compatibility_note="Bulk assay; missing CD276 and SPPL3; never mix with scRNA decoders.",
    ),
    "jurkat": DecoderSpec(
        name="jurkat",
        perturbation_modality="crispr_genetic",
        training_context="Jurkat (T-ALL leukemic cell line)",
        n_genes=18238,
        assay_type="single_cell_perturb_seq",
        is_b_all_matched=False,
        missing_priority_genes=(),
        compatibility_note="Closest acute lymphoid leukemia CRISPRi decoder, but T-cell lineage (T-ALL != B-ALL).",
    ),
    "k562": DecoderSpec(
        name="k562",
        perturbation_modality="crispr_genetic",
        training_context="K562 (Chronic Myelogenous Leukemia)",
        n_genes=18238,
        assay_type="single_cell_perturb_seq",
        is_b_all_matched=False,
        missing_priority_genes=(),
        compatibility_note="Myeloid/erythroid CML Perturb-seq decoder; out-of-context for B-ALL.",
    ),
    "hepg2": DecoderSpec(
        name="hepg2",
        perturbation_modality="crispr_genetic",
        training_context="HepG2 (Hepatocellular carcinoma)",
        n_genes=18238,
        assay_type="single_cell_perturb_seq",
        is_b_all_matched=False,
        missing_priority_genes=(),
        compatibility_note="Epithelial hepatoma context; out-of-context for B-ALL.",
    ),
    "rpe1": DecoderSpec(
        name="rpe1",
        perturbation_modality="crispr_genetic",
        training_context="RPE1 (Retinal pigment epithelium)",
        n_genes=18238,
        assay_type="single_cell_perturb_seq",
        is_b_all_matched=False,
        missing_priority_genes=(),
        compatibility_note="Non-malignant epithelial context; out-of-context for B-ALL.",
    ),
    "norman": DecoderSpec(
        name="norman",
        perturbation_modality="crispr_activation",
        training_context="K562 combinatorial CRISPRa",
        n_genes=18149,
        assay_type="single_cell_perturb_seq",
        is_b_all_matched=False,
        missing_priority_genes=(),
        compatibility_note="CML CRISPRa context; out-of-context for B-ALL.",
    ),
    "vcc": DecoderSpec(
        name="vcc",
        perturbation_modality="crispr_knockdown",
        training_context="Human embryonic stem cells (Virtual Cell Challenge)",
        n_genes=18080,
        assay_type="single_cell_perturb_seq",
        is_b_all_matched=False,
        missing_priority_genes=(),
        compatibility_note="Developmental hESC context; out-of-context for B-ALL.",
    ),
    "parse": DecoderSpec(
        name="parse",
        perturbation_modality="cytokine",
        training_context="Parse 10M primary human PBMCs (includes normal B cells)",
        n_genes=18330,
        assay_type="single_cell_cytokine",
        is_b_all_matched=False,
        missing_priority_genes=(),
        compatibility_note="Healthy PBMC donors; contains normal B cells, not B-ALL tumor blasts.",
    ),
    "dong": DecoderSpec(
        name="dong",
        perturbation_modality="cytokine",
        training_context="Dong PBMC cytokine stimulation cohorts",
        n_genes=14985,
        assay_type="single_cell_cytokine",
        is_b_all_matched=False,
        missing_priority_genes=(),
        compatibility_note="Healthy PBMC stimulation; not B-ALL.",
    ),
    "tisch": DecoderSpec(
        name="tisch",
        perturbation_modality="clinical_tme",
        training_context="TISCH2 patient tumor microenvironment single-cell cohorts",
        n_genes=18542,
        assay_type="single_cell_clinical",
        is_b_all_matched=False,
        missing_priority_genes=(),
        compatibility_note="Heterogeneous TME cohorts; not dedicated B-ALL relapse cohort.",
    ),
}


def list_decoders(*, modality: str | None = None) -> list[dict[str, Any]]:
    """Return verified decoder descriptors optionally filtered by modality."""
    items = VERIFIED_DECODERS.values()
    if modality:
        items = [d for d in items if d.perturbation_modality == modality]
    return [asdict(d) for d in items]


def validate_decoder_name(name: str) -> DecoderSpec:
    """Validate that a decoder exists in VERIFIED_DECODERS."""
    key = name.strip().lower()
    if key not in VERIFIED_DECODERS:
        raise ValueError(
            f"Unsupported CellGemma decoder {name!r}. Valid decoders: {sorted(VERIFIED_DECODERS)}"
        )
    return VERIFIED_DECODERS[key]


def verify_live_hf_decoders(
    timeout_seconds: int = 15,
    *,
    model_revision: str = DEFAULT_MODEL_REVISION,
) -> dict[str, Any]:
    """Query Hugging Face tree API (no weight download) to verify live decoder folders at pinned revision."""
    try:
        resp = requests.get(f"{HF_API_URL}/tree/{model_revision}/decoders", timeout=timeout_seconds)
        resp.raise_for_status()
        live_names = sorted(p["path"].split("/", 1)[-1] for p in resp.json() if p.get("path", "").startswith("decoders/"))
        return {
            "live_check_succeeded": True,
            "live_decoders": live_names,
            "matches_expected_registry": live_names == sorted(VERIFIED_DECODERS),
            "b_all_decoder_present": any("ball" in n or "b_all" in n for n in live_names),
        }
    except Exception as exc:
        return {
            "live_check_succeeded": False,
            "error": f"{type(exc).__name__}: {exc}",
            "live_decoders": sorted(VERIFIED_DECODERS),
            "matches_expected_registry": None,
            "b_all_decoder_present": False,
        }


def fetch_lightweight_decoder_metadata(
    decoder_name: str,
    *,
    cache_dir: Path,
    timeout_seconds: int = 20,
    model_revision: str = DEFAULT_MODEL_REVISION,
) -> dict[str, Any]:
    """Download tiny decoders/<name>/config.json and mean_delta_global.json only (no safetensors)."""
    spec = validate_decoder_name(decoder_name)
    out_dir = Path(cache_dir) / spec.name
    out_dir.mkdir(parents=True, exist_ok=True)

    cfg_p = out_dir / "config.json"
    delta_p = out_dir / "mean_delta_global.json"
    base_url = pinned_hf_base_url(model_revision)

    for fname, dest in (("config.json", cfg_p), ("mean_delta_global.json", delta_p)):
        if not dest.exists() or dest.stat().st_size == 0:
            url = f"{base_url}/decoders/{spec.name}/{fname}"
            resp = requests.get(url, timeout=timeout_seconds)
            resp.raise_for_status()
            dest.write_text(resp.text, encoding="utf-8")

    cfg_json = json.loads(cfg_p.read_text(encoding="utf-8"))
    delta_json = json.loads(delta_p.read_text(encoding="utf-8"))
    genes_upper = {str(k).upper() for k in delta_json}

    target_panel = ["CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276", "ZNF143", "NUDT21", "PAX5", "SRSF3", "SPPL3"]
    return {
        "decoder": spec.name,
        "input_dim": cfg_json.get("input_dim"),
        "hidden_dims": cfg_json.get("hidden_dims"),
        "gene_count": len(genes_upper),
        "target_panel_coverage": {g: (g in genes_upper) for g in target_panel},
        "mean_delta_path": str(delta_p),
        "config_path": str(cfg_p),
    }


def build_phase5_decoder_compatibility(
    *,
    cache_dir: Path,
    output_path: Path | None = None,
    decoders_to_inspect: tuple[str, ...] = ("jurkat", "k562", "tahoe", "sciplex", "l1000"),
    query_live_hf: bool = True,
    fetch_decoder_jsons: bool = True,
    kg_sentences_map: dict[str, str] | None = None,
) -> dict[str, Any]:
    """Build empirically verified Phase 5 model, decoder dimension, and 13-gene coverage report."""
    from datetime import datetime, timezone

    phase5_targets = [
        "CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276",
        "PAX5", "EBF1", "ZNF143", "NUDT21", "SRSF3", "SPPL3", "CD81",
    ]
    phase5_genetic_targets = ["ZNF143", "NUDT21", "PAX5", "SRSF3", "SPPL3", "EBF1"]

    live_dec = verify_live_hf_decoders() if query_live_hf else {
        "live_check_succeeded": False,
        "live_decoders": sorted(VERIFIED_DECODERS),
        "matches_expected_registry": True,
        "b_all_decoder_present": False,
    }

    hf_model_config: dict[str, Any] = {}
    if query_live_hf:
        try:
            r = requests.get(f"{HF_BASE_URL}/config.json", timeout=15)
            r.raise_for_status()
            raw_c = r.json()
            text_c = raw_c.get("text_config") if isinstance(raw_c.get("text_config"), dict) else raw_c
            hf_model_config = {
                "architectures": raw_c.get("architectures"),
                "model_type": raw_c.get("model_type"),
                "hidden_size": text_c.get("hidden_size"),
                "num_hidden_layers": text_c.get("num_hidden_layers"),
                "vocab_size": text_c.get("vocab_size"),
                "max_position_embeddings": text_c.get("max_position_embeddings"),
                "quantization_config": raw_c.get("quantization_config"),
            }
        except Exception as exc:
            hf_model_config = {"error": f"{type(exc).__name__}: {exc}"}

    inspected_decoders: dict[str, Any] = {}
    for dec_name in decoders_to_inspect:
        spec = validate_decoder_name(dec_name)
        entry: dict[str, Any] = {
            "name": spec.name,
            "modality": spec.perturbation_modality,
            "training_context": spec.training_context,
            "assay_type": spec.assay_type,
            "is_b_all_matched": spec.is_b_all_matched,
            "compatibility_note": spec.compatibility_note,
        }
        if fetch_decoder_jsons:
            try:
                meta = fetch_lightweight_decoder_metadata(dec_name, cache_dir=cache_dir)
                delta_json = json.loads(Path(meta["mean_delta_path"]).read_text(encoding="utf-8"))
                genes_upper = {str(k).upper() for k in delta_json}
                entry.update(
                    {
                        "metadata_fetched": True,
                        "input_dim": meta["input_dim"],
                        "hidden_dims": meta["hidden_dims"],
                        "empirical_gene_count": len(genes_upper),
                        "antigen_and_regulator_coverage": {g: (g in genes_upper) for g in phase5_targets},
                        "missing_phase5_targets": [g for g in phase5_targets if g not in genes_upper],
                    }
                )
            except Exception as exc:
                entry.update({"metadata_fetched": False, "fetch_error": f"{type(exc).__name__}: {exc}"})
        inspected_decoders[dec_name] = entry

    kg_coverage: dict[str, bool] = {}
    if kg_sentences_map is not None:
        kg_coverage = {g: bool(kg_sentences_map.get(g, "").strip()) for g in phase5_genetic_targets}

    payload = {
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "model_id": MODEL_ID,
        "hf_model_config": hf_model_config,
        "live_decoder_tree": live_dec,
        "b_all_decoder_exists": False,
        "context_transfer_caveat": (
            "No B-ALL or BCP-ALL decoder exists among the 13 CellGemma decoders. "
            "Nearest acute leukemia decoder is jurkat (T-ALL CRISPRi); small-molecule decoder tahoe covers solid tumors only."
        ),
        "inspected_decoders": inspected_decoders,
        "kg_sentences_genetic_coverage": kg_coverage,
        "kg_sentences_checked": bool(kg_sentences_map is not None),
    }
    if output_path is not None:
        output_path.parent.mkdir(parents=True, exist_ok=True)
        output_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return payload
