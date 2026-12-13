"""Multi-sample stochastic uncertainty quantification for CellGemma (temperature > 0)."""

from __future__ import annotations

from typing import Any

import numpy as np


def summarize_repeated_predictions(
    lfc_samples: list[np.ndarray],
    genes: list[str],
    target_genes: list[str],
) -> dict[str, dict[str, Any]]:
    """Aggregate K CellGemma generations into mean, std, range, and sign consistency."""
    if not lfc_samples:
        return {}
    mat = np.vstack([np.asarray(v, dtype=np.float64) for v in lfc_samples])  # K x G
    gene_to_idx = {str(g).upper(): i for i, g in enumerate(genes)}

    summary: dict[str, dict[str, Any]] = {}
    for tg in target_genes:
        sym = tg.upper()
        if sym not in gene_to_idx:
            summary[sym] = {
                "n_repeats": int(mat.shape[0]),
                "mean_lfc": float("nan"),
                "std_lfc": float("nan"),
                "min_lfc": float("nan"),
                "max_lfc": float("nan"),
                "sign_agreement_fraction": float("nan"),
                "in_decoder_vocab": False,
            }
            continue
        col = mat[:, gene_to_idx[sym]]
        mean_v = float(np.mean(col))
        nonzero = col[np.abs(col) > 1e-6]
        if len(nonzero) == 0:
            sign_agree = 1.0
        else:
            dom_sign = np.sign(mean_v) if abs(mean_v) > 1e-6 else np.sign(nonzero[0])
            sign_agree = float(np.mean(np.sign(col) == dom_sign))

        summary[sym] = {
            "n_repeats": int(mat.shape[0]),
            "mean_lfc": mean_v,
            "std_lfc": float(np.std(col, ddof=1)) if mat.shape[0] > 1 else 0.0,
            "min_lfc": float(np.min(col)),
            "max_lfc": float(np.max(col)),
            "sign_agreement_fraction": sign_agree,
            "in_decoder_vocab": True,
        }
    return summary
