"""Parse CellGemma +GENE / -GENE residual tokens and reconstruct expression vectors."""

from __future__ import annotations

import numpy as np
import torch


def parse_residual_deg_tokens(
    generated_text: str,
    gene_to_idx: dict[str, int],
) -> tuple[list[str], list[str]]:
    """Split generated residual output into valid ordered upregulated and downregulated symbols."""
    up: list[str] = []
    down: list[str] = []
    seen_up: set[str] = set()
    seen_down: set[str] = set()

    for tok in generated_text.split():
        if len(tok) < 2:
            continue
        prefix, sym = tok[0], tok[1:].strip().upper()
        if sym not in gene_to_idx:
            continue
        if prefix == "+" and sym not in seen_up:
            up.append(sym)
            seen_up.add(sym)
        elif prefix == "-" and sym not in seen_down:
            down.append(sym)
            seen_down.add(sym)

    return up, down


def reconstruct_continuous_expression(
    *,
    generated_text: str,
    genes: list[str],
    ctrl_expr: np.ndarray,
    baseline_expr: np.ndarray,
    decoder: torch.nn.Module,
) -> tuple[np.ndarray, np.ndarray, dict[str, int]]:
    """Apply Stage 2 ExpressionDecoder to ranked residual DEG tokens."""
    gene_to_idx = {str(g).upper(): i for i, g in enumerate(genes)}
    up, down = parse_residual_deg_tokens(generated_text, gene_to_idx)
    residual = np.zeros_like(baseline_expr, dtype=np.float32)

    if up or down:
        task_oh = [0.0] * 7 + [1.0]
        feats: list[list[float]] = []
        ctrl_vals: list[float] = []
        idxs: list[int] = []
        for is_up, g_list in ((1.0, up), (0.0, down)):
            for rank, g in enumerate(g_list):
                idx = gene_to_idx[g]
                feats.append([is_up, float(rank), float(len(up)), float(len(down))] + task_oh)
                ctrl_vals.append(float(baseline_expr[idx]))
                idxs.append(idx)

        with torch.no_grad():
            deltas = decoder(
                torch.tensor(feats, dtype=torch.float32),
                torch.tensor(ctrl_vals, dtype=torch.float32),
            )
        residual[idxs] = deltas.detach().cpu().numpy().astype(np.float32).flatten()

    predicted_expr = np.maximum(0.0, baseline_expr.astype(np.float32) + residual)
    predicted_lfc = predicted_expr - ctrl_expr.astype(np.float32)
    return predicted_expr, predicted_lfc, {"n_up": len(up), "n_down": len(down)}
