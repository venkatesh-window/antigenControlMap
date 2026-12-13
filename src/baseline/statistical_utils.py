"""Statistical utilities with BH-FDR correction, effect sizes, and strict missing-value guards."""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests


def benjamini_hochberg_fdr(p_values: pd.Series | np.ndarray | list[float]) -> np.ndarray:
    """Apply Benjamini-Hochberg FDR adjustment while preserving NaN entries."""
    arr = np.asarray(p_values, dtype="float64")
    out = np.full_like(arr, np.nan, dtype="float64")
    valid_mask = np.isfinite(arr) & (arr >= 0.0) & (arr <= 1.0)
    if valid_mask.sum() > 0:
        _, adj, _, _ = multipletests(arr[valid_mask], method="fdr_bh")
        out[valid_mask] = adj
    return out


def hedges_g(group_a: np.ndarray, group_b: np.ndarray) -> float:
    """Compute bias-corrected Hedges' g effect size (group_a minus group_b)."""
    a = group_a[np.isfinite(group_a)]
    b = group_b[np.isfinite(group_b)]
    n1, n2 = len(a), len(b)
    if n1 < 2 or n2 < 2:
        return float("nan")
    s1 = float(np.var(a, ddof=1))
    s2 = float(np.var(b, ddof=1))
    pooled_var = ((n1 - 1) * s1 + (n2 - 1) * s2) / (n1 + n2 - 2)
    if pooled_var <= 0.0:
        return float("nan")
    d = (float(np.mean(a)) - float(np.mean(b))) / float(np.sqrt(pooled_var))
    df = n1 + n2 - 2
    correction = 1.0 - (3.0 / (4.0 * df - 1.0)) if df > 1 else 1.0
    return float(d * correction)


def mean_diff_ci_welch(
    group_a: np.ndarray,
    group_b: np.ndarray,
    *,
    confidence: float = 0.95,
) -> tuple[float, float]:
    """Compute Welch t-interval (ci_low, ci_high) for mean(group_a) - mean(group_b)."""
    a = group_a[np.isfinite(group_a)]
    b = group_b[np.isfinite(group_b)]
    n1, n2 = len(a), len(b)
    if n1 < 2 or n2 < 2:
        return float("nan"), float("nan")
    v1 = float(np.var(a, ddof=1)) / n1
    v2 = float(np.var(b, ddof=1)) / n2
    se = float(np.sqrt(v1 + v2))
    diff = float(np.mean(a)) - float(np.mean(b))
    if se == 0.0:
        return diff, diff
    denom = (v1**2) / (n1 - 1) + (v2**2) / (n2 - 1)
    df = ((v1 + v2) ** 2) / denom if denom > 0 else (n1 + n2 - 2)
    alpha = 1.0 - confidence
    t_crit = float(stats.t.ppf(1.0 - alpha / 2.0, df))
    return diff - t_crit * se, diff + t_crit * se


def two_group_comparison(
    group_a: np.ndarray,
    group_b: np.ndarray,
) -> dict[str, Any]:
    """Run Welch t-test, Mann-Whitney U, Hedges' g, and 95% CI on two numeric groups."""
    a = np.asarray(group_a, dtype="float64")
    b = np.asarray(group_b, dtype="float64")
    a = a[np.isfinite(a)]
    b = b[np.isfinite(b)]
    n1, n2 = len(a), len(b)
    mean_a = float(np.mean(a)) if n1 else float("nan")
    mean_b = float(np.mean(b)) if n2 else float("nan")
    diff = mean_a - mean_b if (n1 and n2) else float("nan")

    if n1 < 2 or n2 < 2:
        return {
            "n_group_a": n1,
            "n_group_b": n2,
            "mean_group_a": mean_a,
            "mean_group_b": mean_b,
            "log2_fc_a_vs_b": diff,
            "hedges_g": float("nan"),
            "ci95_low": float("nan"),
            "ci95_high": float("nan"),
            "welch_p_value": float("nan"),
            "mannwhitney_p_value": float("nan"),
            "statistical_note": "Insufficient biological replicates (n<2 in at least one group); descriptive difference only.",
        }

    t_res = stats.ttest_ind(a, b, equal_var=False, nan_policy="omit")
    try:
        mw_res = stats.mannwhitneyu(a, b, alternative="two-sided")
        mw_p = float(mw_res.pvalue)
    except ValueError:
        mw_p = float("nan")

    ci_low, ci_high = mean_diff_ci_welch(a, b)
    return {
        "n_group_a": n1,
        "n_group_b": n2,
        "mean_group_a": mean_a,
        "mean_group_b": mean_b,
        "log2_fc_a_vs_b": diff,
        "hedges_g": hedges_g(a, b),
        "ci95_low": ci_low,
        "ci95_high": ci_high,
        "welch_p_value": float(t_res.pvalue) if np.isfinite(t_res.pvalue) else float("nan"),
        "mannwhitney_p_value": mw_p,
        "statistical_note": "Replicate-aware Welch t-test and Mann-Whitney U.",
    }


def correlation_with_ci(
    x: np.ndarray,
    y: np.ndarray,
    *,
    method: str = "spearman",
) -> dict[str, Any]:
    """Compute Spearman or Pearson correlation with Fisher-z 95% confidence interval."""
    x_arr = np.asarray(x, dtype="float64")
    y_arr = np.asarray(y, dtype="float64")
    mask = np.isfinite(x_arr) & np.isfinite(y_arr)
    n = int(mask.sum())
    if n < 4:
        return {"n": n, "r": float("nan"), "p_value": float("nan"), "ci95_low": float("nan"), "ci95_high": float("nan")}

    xv, yv = x_arr[mask], y_arr[mask]
    if np.std(xv) == 0.0 or np.std(yv) == 0.0:
        return {"n": n, "r": float("nan"), "p_value": float("nan"), "ci95_low": float("nan"), "ci95_high": float("nan")}

    if method == "spearman":
        res = stats.spearmanr(xv, yv)
        r_val, p_val = float(res.statistic), float(res.pvalue)
    elif method == "pearson":
        res = stats.pearsonr(xv, yv)
        r_val, p_val = float(res.statistic), float(res.pvalue)
    else:
        raise ValueError(f"Unsupported correlation method: {method!r}")

    # Fisher z-transform CI (approximate for Spearman when n >= 10)
    if abs(r_val) < 0.9999 and n > 3:
        z = float(np.arctanh(r_val))
        se = 1.0 / float(np.sqrt(n - 3))
        ci_low = float(np.tanh(z - 1.96 * se))
        ci_high = float(np.tanh(z + 1.96 * se))
    else:
        ci_low, ci_high = float("nan"), float("nan")

    return {"n": n, "r": r_val, "p_value": p_val, "ci95_low": ci_low, "ci95_high": ci_high}
