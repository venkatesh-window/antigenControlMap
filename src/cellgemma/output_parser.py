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


def validate_stage1_stage2_outputs(
    *,
    predicted_expr: np.ndarray,
    predicted_lfc: np.ndarray,
    genes: list[str],
    decoder_input_dim: int,
    expected_decoder_dim: int = 12,
    required_targets: list[str] | None = None,
) -> dict[str, object]:
    """Validate finite numeric reconstruction, decoder dimensions, and missing-gene separation."""
    if decoder_input_dim != expected_decoder_dim:
        raise ValueError(
            f"Decoder input_dim mismatch: got {decoder_input_dim}, expected {expected_decoder_dim}"
        )
    if predicted_expr.shape != (len(genes),) or predicted_lfc.shape != (len(genes),):
        raise ValueError(
            f"Output shape mismatch vs gene list ({len(genes)}): expr={predicted_expr.shape}, lfc={predicted_lfc.shape}"
        )
    if not (np.all(np.isfinite(predicted_expr)) and np.all(np.isfinite(predicted_lfc))):
        raise ValueError("Non-finite NaN/Inf encountered inside reconstructed expression vector.")

    genes_upper = {str(g).upper() for g in genes}
    targets = required_targets or ["CD19", "CD22", "CD79A", "CD72", "MS4A1", "CD276"]
    missing = [g for g in targets if g.upper() not in genes_upper]
    return {
        "valid": True,
        "n_genes": len(genes),
        "decoder_input_dim": decoder_input_dim,
        "all_finite": True,
        "missing_target_antigens": missing,
    }


def inspect_stage1_target_emissions(
    *,
    generated_text: str,
    genes: list[str],
    target_genes: list[str] | tuple[str, ...],
) -> dict[str, dict[str, Any]]:
    """Inspect whether each target gene was actively emitted by Stage 1 (+GENE/-GENE) or fell back to baseline."""
    gene_to_idx = {str(g).upper(): i for i, g in enumerate(genes)}
    up, down = parse_residual_deg_tokens(generated_text, gene_to_idx)
    up_rank = {g: idx + 1 for idx, g in enumerate(up)}
    down_rank = {g: idx + 1 for idx, g in enumerate(down)}

    out: dict[str, dict[str, Any]] = {}
    for tg in target_genes:
        sym = str(tg).upper()
        if sym in up_rank:
            out[sym] = {
                "stage1_emitted": True,
                "direction": "up",
                "rank_in_deg_list": up_rank[sym],
                "prediction_mode": "stage1_residual_deg",
            }
        elif sym in down_rank:
            out[sym] = {
                "stage1_emitted": True,
                "direction": "down",
                "rank_in_deg_list": down_rank[sym],
                "prediction_mode": "stage1_residual_deg",
            }
        else:
            out[sym] = {
                "stage1_emitted": False,
                "direction": "none",
                "rank_in_deg_list": None,
                "prediction_mode": "mean_global_fallback_no_residual",
            }
    return out
