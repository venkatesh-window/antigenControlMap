"""Official CellGemma prompt construction matching google/cellgemma-e4b exact model card spec."""

from __future__ import annotations

import numpy as np

from src.cellgemma.gene_mapping import rank_top_expressed_genes

# Exact word-for-word official preamble from google/cellgemma-e4b README.md
OFFICIAL_CELLGEMMA_PREAMBLE = (
    "Examine how the single-cell sample, captured in 'Source:', responds "
    "transcriptionally to the perturbation under the stated experimental "
    "conditions. You are given the dataset-wide average prediction in 'Mean "
    "Global prediction:' and you need to predict the residual from that mean "
    "to the true final expression."
)


def compute_mean_global_baseline(
    ctrl_expr: np.ndarray,
    genes: list[str],
    mean_deltas: dict[str, float],
) -> np.ndarray:
    """Compute max(0, control + mean_delta_global) using decoder-specific mean_delta_global.json."""
    upper_deltas = {str(k).upper(): float(v) for k, v in mean_deltas.items()}
    mean_vec = np.array([upper_deltas.get(str(g).upper(), 0.0) for g in genes], dtype=np.float32)
    return np.maximum(0.0, ctrl_expr.astype(np.float32) + mean_vec)


def build_cellgemma_prompt(
    *,
    perturbation_text: str,
    genes: list[str],
    ctrl_expr: np.ndarray,
    baseline_expr: np.ndarray,
    top_k: int = 1000,
) -> str:
    """Build the un-wrapped prompt body with strict CellGemma section ordering."""
    if not perturbation_text.strip():
        raise ValueError("perturbation_text cannot be empty.")
    source_str = rank_top_expressed_genes(ctrl_expr, genes, top_k=top_k)
    mean_str = rank_top_expressed_genes(baseline_expr, genes, top_k=top_k)
    if not source_str:
        raise ValueError("Baseline expression vector has zero positive genes; cannot construct Source: list.")

    return (
        f"{OFFICIAL_CELLGEMMA_PREAMBLE}\n\n"
        f"{perturbation_text.strip()}\n\n"
        f"Source: {source_str}\n\n"
        f"Mean Global prediction: {mean_str}\n"
        "Target: "
    )


def wrap_gemma4_non_conversational_turn(prompt: str) -> str:
    """Wrap prompt in exact Gemma 4 non-thinking turn syntax (tokenize with add_special_tokens=False)."""
    return f"<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n"
