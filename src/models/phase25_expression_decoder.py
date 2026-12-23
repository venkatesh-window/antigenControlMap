"""Isolated Phase 25 PyTorch ExpressionDecoder mirroring CellGemma Stage 2 schema.

Matches the audited google/cellgemma-e4b ExpressionDecoder tensor layout:
  - input_dim=12 gene-level features + 1 baseline control expression scalar = 13 inputs
  - bn0: BatchNorm1d(13)
  - mlp: BatchNorm1d(13) -> Linear(13, 32) -> ReLU -> Linear(32, 32) -> ReLU
         -> Linear(32, 32) -> ReLU -> Linear(32, 1)
  - Total parameters + buffers: 2,699

Predicts the residual expression shift relative to a fold-computed mean_delta_global
baseline (delta_pred = mean_delta_global + residual_pred). This module is strictly
isolated from src/cellgemma/decoder_registry.py and inference_engine.py.
"""

from __future__ import annotations

from typing import Sequence

import torch
from torch import nn

PHASE25_FEATURE_NAMES: tuple[str, ...] = (
    "ctrl_std_10k_log1p",
    "ctrl_det_rate",
    "ctrl_cv",
    "ctrl_log1p_raw_umi_mean",
    "ctrl_rank_pct",
    "ctrl_is_zero_var",
    "ctrl_sg_between_guide_sd",
    "train_mean_delta_g",
    "train_sd_delta_g",
    "train_mean_abs_delta_g",
    "train_frac_pos_g",
    "is_self_target_gene",
)


class Phase25ExpressionDecoder(nn.Module):
    """Compact Stage 2 MLP predicting residual post-perturbation expression deltas."""

    def __init__(
        self,
        input_dim: int = 12,
        hidden_dims: Sequence[int] = (32, 32, 32),
    ) -> None:
        super().__init__()
        self.input_dim = int(input_dim)
        self.hidden_dims = tuple(int(h) for h in hidden_dims)
        total_in = self.input_dim + 1  # +1 for baseline control expression scalar

        self.bn0 = nn.BatchNorm1d(total_in)
        layers: list[nn.Module] = [nn.BatchNorm1d(total_in)]
        cur = total_in
        for h in self.hidden_dims:
            layers.append(nn.Linear(cur, h))
            layers.append(nn.ReLU())
            cur = h
        layers.append(nn.Linear(cur, 1))
        self.mlp = nn.Sequential(*layers)

    def forward(self, features: torch.Tensor, ctrl: torch.Tensor) -> torch.Tensor:
        """Predict per-gene residual expression delta (shape: [batch, 1] or [batch])."""
        if features.ndim != 2 or features.shape[1] != self.input_dim:
            raise ValueError(f"Expected features shape [N, {self.input_dim}], got {tuple(features.shape)}")
        if ctrl.ndim == 1:
            ctrl_col = ctrl.unsqueeze(1)
        elif ctrl.ndim == 2 and ctrl.shape[1] == 1:
            ctrl_col = ctrl
        else:
            raise ValueError(f"Expected ctrl shape [N] or [N, 1], got {tuple(ctrl.shape)}")
        x = torch.cat([features, ctrl_col], dim=1)
        x = self.bn0(x)
        return self.mlp(x).squeeze(1)

    def state_element_count(self) -> int:
        """Return total scalar count across parameters and buffers (matches safetensors header)."""
        p_sum = sum(p.numel() for p in self.parameters())
        b_sum = sum(b.numel() for b in self.buffers())
        return int(p_sum + b_sum)
