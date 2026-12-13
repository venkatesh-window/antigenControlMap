"""Deterministic HGNC gene symbol normalization and identifier parsing (no silent mutations)."""

from __future__ import annotations

import re
from typing import Any

import pandas as pd


DEPMAP_COL_RE = re.compile(r"^(.+?)\s*\((\d+)\)$")
ENSEMBL_VERSION_RE = re.compile(r"^(ENSG\d{11})\.\d+$", re.IGNORECASE)

# Explicit curated aliases relevant to CAR-T targets and known CD19 regulators
CANONICAL_GENE_ALIASES: dict[str, str] = {
    "CD20": "MS4A1",
    "B7-H3": "CD276",
    "B7H3": "CD276",
    "BLIMP1": "PRDM1",
    "CFIM25": "NUDT21",
    "CPSF5": "NUDT21",
    "STAF": "ZNF143",
    "SBF": "ZNF143",
    "TAPA1": "CD81",
    "PD-L1": "CD274",
    "PDL1": "CD274",
    "PD-L2": "PDCD1LG2",
    "PDL2": "PDCD1LG2",
    "EBF": "EBF1",
    "BSAP": "PAX5",
}


def clean_gene_identifier(raw_id: str) -> str:
    """Normalize whitespace, DepMap 'SYMBOL (ENTREZ)', and Ensembl version suffixes."""
    text = str(raw_id).strip()
    if not text:
        return ""
    depmap_m = DEPMAP_COL_RE.match(text)
    if depmap_m:
        text = depmap_m.group(1).strip()
    ensg_m = ENSEMBL_VERSION_RE.match(text)
    if ensg_m:
        text = ensg_m.group(1).upper()
    else:
        text = text.upper()
    return CANONICAL_GENE_ALIASES.get(text, text)


def map_gene_index(
    raw_genes: list[str],
    *,
    ensembl_to_symbol: dict[str, str] | None = None,
    duplicate_policy: str = "mean",
) -> tuple[list[str], dict[str, Any]]:
    """Map raw gene identifiers to clean uppercase HGNC symbols and record mapping provenance."""
    ensg_map = {k.upper(): v.upper() for k, v in (ensembl_to_symbol or {}).items()}
    mapped: list[str] = []
    alias_hits = 0
    ensembl_mapped = 0
    ensembl_unmapped = 0

    for raw in raw_genes:
        cleaned = clean_gene_identifier(raw)
        if cleaned != str(raw).strip().upper() and cleaned in CANONICAL_GENE_ALIASES.values():
            alias_hits += 1
        if cleaned.startswith("ENSG"):
            if cleaned in ensg_map:
                cleaned = CANONICAL_GENE_ALIASES.get(ensg_map[cleaned], ensg_map[cleaned])
                ensembl_mapped += 1
            else:
                ensembl_unmapped += 1
        mapped.append(cleaned)

    unique_count = len(set(mapped))
    duplicate_count = len(mapped) - unique_count
    stats = {
        "input_gene_count": len(raw_genes),
        "unique_mapped_count": unique_count,
        "duplicate_symbol_count": duplicate_count,
        "duplicate_aggregation_policy": duplicate_policy,
        "alias_normalized_count": alias_hits,
        "ensembl_mapped_count": ensembl_mapped,
        "ensembl_unmapped_count": ensembl_unmapped,
    }
    return mapped, stats


def aggregate_duplicate_genes(
    df: pd.DataFrame,
    *,
    axis: int = 0,
    policy: str = "mean",
) -> pd.DataFrame:
    """Aggregate duplicate mapped gene symbols deterministically while preserving NaNs."""
    if policy not in {"mean", "sum", "max", "first"}:
        raise ValueError(f"Unsupported duplicate aggregation policy: {policy!r}")

    if axis == 0:
        if df.index.is_unique:
            return df
        grouped = df.groupby(level=0, sort=False)
    elif axis == 1:
        if df.columns.is_unique:
            return df
        grouped = df.T.groupby(level=0, sort=False)
    else:
        raise ValueError("axis must be 0 (rows=genes) or 1 (cols=genes)")

    if policy == "mean":
        res = grouped.mean()
    elif policy == "sum":
        res = grouped.sum(min_count=1)
    elif policy == "max":
        res = grouped.max()
    else:
        res = grouped.first()

    return res if axis == 0 else res.T
