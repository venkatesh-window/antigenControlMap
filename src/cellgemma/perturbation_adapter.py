"""Validated perturbation description formatting (small molecules, CRISPR KD, cytokines)."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import requests

from src.cellgemma.decoder_registry import DEFAULT_MODEL_REVISION, pinned_hf_base_url


def load_or_fetch_kg_sentences(
    cache_path: Path,
    *,
    allow_download: bool = False,
    timeout_seconds: int = 30,
    model_revision: str = DEFAULT_MODEL_REVISION,
) -> dict[str, str]:
    """Load google/cellgemma-e4b kg_sentences.json (~30.8 MB) only when explicitly permitted."""
    if cache_path.exists() and cache_path.stat().st_size > 0:
        raw = json.loads(cache_path.read_text(encoding="utf-8"))
        return {str(k).upper(): str(v).strip() for k, v in raw.items()}

    if not allow_download:
        return {}

    cache_path.parent.mkdir(parents=True, exist_ok=True)
    part = cache_path.with_suffix(".json.part")
    url = f"{pinned_hf_base_url(model_revision)}/kg_sentences.json"
    with requests.get(url, stream=True, timeout=timeout_seconds) as resp:
        resp.raise_for_status()
        with part.open("wb") as out:
            for chunk in resp.iter_content(chunk_size=1024 * 512):
                if chunk:
                    out.write(chunk)
    part.replace(cache_path)
    raw = json.loads(cache_path.read_text(encoding="utf-8"))
    return {str(k).upper(): str(v).strip() for k, v in raw.items()}


def format_drug_perturbation(
    *,
    drug_name: str,
    smiles: str,
    concentration: str = "0.5 uM",
) -> tuple[str | None, str | None]:
    """Format small-molecule perturbation block or return explicit unsupported reason if SMILES missing."""
    name = drug_name.strip()
    sm = smiles.strip()
    conc = concentration.strip()
    if not name or not sm:
        return None, f"Missing verified SMILES or drug name for {name or 'unknown'}."
    return f"Drug name: {name}\nDrug SMILES: {sm}\nConcentration: {conc}", None


def format_genetic_knockdown(
    gene_symbol: str,
    kg_sentences: dict[str, str],
) -> tuple[str | None, str | None]:
    """Format CRISPRi/KD perturbation using official kg_sentences.json text (refuses bare gene fallback)."""
    sym = gene_symbol.strip().upper()
    kg = kg_sentences.get(sym, "").strip()
    if not kg:
        return (
            None,
            f"Unsupported without kg_sentences.json entry for {sym!r}; CellGemma requires official KG sentence rather than bare symbol.",
        )
    return f"Gene knockdown: {kg}", None


def build_perturbation_spec(
    *,
    perturbation_type: str,
    target_or_name: str,
    smiles: str | None = None,
    concentration: str = "0.5 uM",
    kg_sentences: dict[str, str] | None = None,
) -> dict[str, Any]:
    """Validate and format a candidate perturbation specification."""
    ptype = perturbation_type.strip().lower()
    if ptype == "small_molecule":
        text, err = format_drug_perturbation(
            drug_name=target_or_name,
            smiles=smiles or "",
            concentration=concentration,
        )
        return {
            "perturbation_type": ptype,
            "target_or_name": target_or_name,
            "supported": text is not None,
            "prompt_fragment": text,
            "unsupported_reason": err,
        }
    if ptype in {"crispr_kd", "genetic_knockdown", "crispr_genetic", "crispr_knockdown"}:
        text, err = format_genetic_knockdown(target_or_name, kg_sentences or {})
        return {
            "perturbation_type": ptype,
            "target_or_name": target_or_name.upper(),
            "supported": text is not None,
            "prompt_fragment": text,
            "unsupported_reason": err,
        }
    return {
        "perturbation_type": ptype,
        "target_or_name": target_or_name,
        "supported": False,
        "prompt_fragment": None,
        "unsupported_reason": f"Perturbation type {perturbation_type!r} not configured for automated Phase 4 execution.",
    }
