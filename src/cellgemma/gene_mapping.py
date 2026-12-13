"""Gene symbol alignment and top-k expression vector formatting for CellGemma."""

from __future__ import annotations

from typing import Any

import numpy as np

from src.preprocessing.gene_identifier_mapper import clean_gene_identifier


def align_expression_to_decoder_genes(
    expr_by_symbol: dict[str, float],
    decoder_genes: list[str],
) -> tuple[np.ndarray, dict[str, Any]]:
    """Map an input gene-expression dict into the ordered vector required by a CellGemma decoder."""
    cleaned_input = {clean_gene_identifier(k): float(v) for k, v in expr_by_symbol.items() if np.isfinite(v)}
    ordered_genes = [str(g).upper() for g in decoder_genes]
    vec = np.zeros(len(ordered_genes), dtype=np.float32)

    matched = 0
    for idx, g in enumerate(ordered_genes):
        if g in cleaned_input:
            vec[idx] = max(0.0, float(cleaned_input[g]))
            matched += 1

    stats = {
        "decoder_gene_count": len(ordered_genes),
        "input_gene_count": len(cleaned_input),
        "matched_gene_count": matched,
        "coverage_fraction": round(matched / len(ordered_genes), 4) if ordered_genes else 0.0,
    }
    return vec, stats


def rank_top_expressed_genes(expr_vec: np.ndarray, genes: list[str], *, top_k: int = 1000) -> str:
    """Format the top-k positive expressed genes descending as a space-delimited CellGemma sentence."""
    if len(expr_vec) != len(genes):
        raise ValueError(f"Length mismatch: expr_vec ({len(expr_vec)}) vs genes ({len(genes)})")
    order = np.argsort(expr_vec)[::-1]
    selected = [str(genes[i]).upper() for i in order if float(expr_vec[i]) > 0.0]
    return " ".join(selected[:top_k])
