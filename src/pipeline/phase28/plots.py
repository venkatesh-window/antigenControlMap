"""Publication-grade figures for Phase 28 CellGemma Stage 1 technical QC.

Every figure explicitly labels outputs as computational Stage 1 decoder-emission analyses,
NOT biological expression measurements or experimental validation of antigen restoration.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd

DISCLAIMER_SUBTITLE = (
    "Computational Stage 1 decoder-emission QC only (google/cellgemma-e4b, out-of-context decoder; "
    "NOT biological validation or antigen restoration)"
)

COLOR_UP_RAW = "#1d4e89"
COLOR_UP_UNIQ = "#4f86c6"
COLOR_DN_RAW = "#b23a48"
COLOR_DN_UNIQ = "#e07a8a"
COLOR_TRUNC_G1 = "#d97706"
COLOR_TRUNC_G2 = "#c2410c"
COLOR_STOP = "#2b9348"
COLOR_LIMIT = "#334155"


def _save_fig(fig: plt.Figure, out_path: Path) -> Path:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return out_path


def _style_axes(ax: plt.Axes) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color("#94a3b8")
    ax.spines["bottom"].set_color("#94a3b8")
    ax.tick_params(colors="#1e293b", labelsize=8.5)
    ax.grid(axis="y", color="#e2e8f0", linewidth=0.7, linestyle="--", alpha=0.8)
    ax.set_axisbelow(True)


def generate_phase28_figures(
    *,
    target_qc_df: pd.DataFrame,
    truncation_df: pd.DataFrame,
    gene_freq_df: pd.DataFrame,
    figures_dir: Path,
    top_n_recurring: int = 20,
    heatmap_top_n: int = 25,
) -> list[Path]:
    """Generate all six required 300-DPI Phase 28 QC figures."""
    figures_dir.mkdir(parents=True, exist_ok=True)
    written: list[Path] = []
    tdf = target_qc_df.sort_values("fold_index").reset_index(drop=True)
    labels = [
        f"{r.library_target_symbol}*" if bool(r.potentially_truncated) else str(r.library_target_symbol)
        for r in tdf.itertuples()
    ]
    x = np.arange(len(tdf))

    # Fig 1: Target-wise raw vs deduplicated UP/DOWN gene counts
    fig, axes = plt.subplots(2, 1, figsize=(13.5, 8.2), sharex=True)
    w = 0.38
    axes[0].bar(x - w / 2, tdf["raw_parsed_up_count"], width=w, color=COLOR_UP_RAW, label="Raw parsed UP (+)")
    axes[0].bar(x + w / 2, tdf["unique_up_count"], width=w, color=COLOR_UP_UNIQ, label="Unique UP (+)")
    axes[0].set_ylabel("UP token count", fontsize=9.5, color="#0f172a")
    axes[0].set_ylim(0, max(float(tdf["raw_parsed_up_count"].max()) * 1.18, 10.0))
    axes[0].legend(frameon=False, loc="lower right", bbox_to_anchor=(1.0, 1.01), ncol=2, fontsize=8.5)
    _style_axes(axes[0])
    for i, r in enumerate(tdf.itertuples()):
        if r.raw_parsed_up_count > 0:
            axes[0].text(i - w / 2, r.raw_parsed_up_count + 2, str(int(r.raw_parsed_up_count)), ha="center", va="bottom", fontsize=6.5, color="#0f172a")
        if r.unique_up_count != r.raw_parsed_up_count:
            axes[0].text(i + w / 2, r.unique_up_count + 2, str(int(r.unique_up_count)), ha="center", va="bottom", fontsize=6.5, color="#1e3a8a")

    axes[1].bar(x - w / 2, tdf["raw_parsed_down_count"], width=w, color=COLOR_DN_RAW, label="Raw parsed DOWN (-)")
    axes[1].bar(x + w / 2, tdf["unique_down_count"], width=w, color=COLOR_DN_UNIQ, label="Unique DOWN (-)")
    axes[1].set_ylabel("DOWN token count", fontsize=9.5, color="#0f172a")
    axes[1].set_ylim(0, max(float(tdf["raw_parsed_down_count"].max()) * 1.22, 10.0))
    axes[1].set_xticks(x)
    axes[1].set_xticklabels(labels, rotation=40, ha="right", fontsize=8.5)
    axes[1].legend(frameon=False, loc="lower right", bbox_to_anchor=(1.0, 1.01), ncol=2, fontsize=8.5)
    _style_axes(axes[1])
    for i, r in enumerate(tdf.itertuples()):
        if r.raw_parsed_down_count > 0:
            axes[1].text(i - w / 2, r.raw_parsed_down_count + 2, str(int(r.raw_parsed_down_count)), ha="center", va="bottom", fontsize=6.5, color="#0f172a")
        if r.unique_down_count != r.raw_parsed_down_count:
            axes[1].text(i + w / 2, r.unique_down_count + 2, str(int(r.unique_down_count)), ha="center", va="bottom", fontsize=6.5, color="#7f1d1d")

    fig.suptitle("Phase 28 QC: Target-Wise Raw vs Deduplicated UP/DOWN Token Counts (17 Targets)", fontsize=12.5, fontweight="bold", y=0.985)
    fig.text(0.5, 0.942, f"{DISCLAIMER_SUBTITLE}\n* indicates generated_token_count == max_new_tokens (potentially truncated)", ha="center", va="top", fontsize=8.4, color="#475569")
    fig.subplots_adjust(top=0.84, hspace=0.22, bottom=0.14)
    written.append(_save_fig(fig, figures_dir / "fig1_target_up_down_counts.png"))

    # Fig 2: Generation-limit / truncation overview
    trdf = truncation_df.sort_values("fold_index").reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(13.2, 5.8))
    bar_colors = [
        COLOR_TRUNC_G1 if (r.potentially_truncated and int(r.max_new_tokens) == 256)
        else (COLOR_TRUNC_G2 if r.potentially_truncated else COLOR_STOP)
        for r in trdf.itertuples()
    ]
    bars = ax.bar(x, trdf["generated_token_count"], color=bar_colors, width=0.68, edgecolor="#1e293b", linewidth=0.4)
    ax.step(
        np.arange(-0.5, len(trdf) + 0.5, 1.0),
        list(trdf["max_new_tokens"]) + [int(trdf["max_new_tokens"].iloc[-1])],
        where="post",
        color=COLOR_LIMIT,
        linestyle="--",
        linewidth=1.5,
        label="max_new_tokens limit",
    )
    for rect, r in zip(bars, trdf.itertuples(), strict=True):
        ax.text(
            rect.get_x() + rect.get_width() / 2,
            rect.get_height() + 9,
            f"{int(r.generated_token_count)}/{int(r.max_new_tokens)}",
            ha="center",
            va="bottom",
            fontsize=7.0,
            rotation=0,
            color="#0f172a",
        )
    ax.set_xticks(x)
    ax.set_xticklabels(trdf["library_target_symbol"].tolist(), rotation=40, ha="right", fontsize=8.5)
    ax.set_ylabel("Generated tokens", fontsize=9.5, color="#0f172a")
    ax.set_ylim(0, 610)
    _style_axes(ax)
    handles = [
        mpatches.Patch(color=COLOR_TRUNC_G1, label="Gate 1 limit hit (256/256; potentially truncated)"),
        mpatches.Patch(color=COLOR_TRUNC_G2, label="Gate 2 limit hit (512/512; potentially truncated)"),
        mpatches.Patch(color=COLOR_STOP, label="Early stop (< max_new_tokens; all emitted 0 DOWN tokens)"),
        plt.Line2D([0], [0], color=COLOR_LIMIT, linestyle="--", linewidth=1.5, label="max_new_tokens cap"),
    ]
    ax.legend(handles=handles, frameon=False, loc="upper center", bbox_to_anchor=(0.5, 1.02), ncol=2, fontsize=8.0)
    fig.suptitle("Phase 28 QC: Generation-Limit and Potential Truncation Overview", fontsize=12.5, fontweight="bold", y=0.98)
    fig.text(0.5, 0.922, DISCLAIMER_SUBTITLE, ha="center", va="top", fontsize=8.4, color="#475569")
    fig.subplots_adjust(top=0.83, bottom=0.17)
    written.append(_save_fig(fig, figures_dir / "fig2_generation_limit_truncation.png"))

    # Fig 3: Duplicate-symbol frequency per target (UP vs DOWN excess duplicates)
    fig, ax = plt.subplots(figsize=(12.8, 5.6))
    dup_up = tdf["duplicate_excess_up"].to_numpy(dtype=float)
    dup_dn = tdf["duplicate_excess_down"].to_numpy(dtype=float)
    ax.bar(x, dup_up, width=0.65, color=COLOR_UP_RAW, label="Excess duplicate UP occurrences")
    ax.bar(x, dup_dn, width=0.65, bottom=dup_up, color=COLOR_DN_RAW, label="Excess duplicate DOWN occurrences")
    totals = dup_up + dup_dn
    for i, tot in enumerate(totals):
        if tot > 0:
            ax.text(i, tot + 0.15, str(int(tot)), ha="center", va="bottom", fontsize=7.8, fontweight="bold", color="#0f172a")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=40, ha="right", fontsize=8.5)
    ax.set_ylabel("Excess duplicate tokens (raw - unique)", fontsize=9.5, color="#0f172a")
    ax.set_ylim(0, max(float(totals.max()) + 1.5, 3.0))
    _style_axes(ax)
    ax.legend(frameon=False, loc="upper right", fontsize=8.5)
    fig.suptitle("Phase 28 QC: Within-Target Duplicate Symbol Frequency (Raw Minus Unique)", fontsize=12.5, fontweight="bold", y=0.98)
    fig.text(0.5, 0.922, f"{DISCLAIMER_SUBTITLE}\nDuplicates preserved in original outputs; reported separately from deduplicated counts", ha="center", va="top", fontsize=8.3, color="#475569")
    fig.subplots_adjust(top=0.80, bottom=0.17)
    written.append(_save_fig(fig, figures_dir / "fig3_duplicate_symbol_frequency.png"))

    # Fig 4: Most recurring UP genes (deduplicated target prevalence across 17 targets)
    up_top = (
        gene_freq_df[gene_freq_df["n_targets_up"] > 0]
        .sort_values(["n_targets_up", "total_raw_up_occurrences", "gene"], ascending=[False, False, True])
        .head(top_n_recurring)
        .iloc[::-1]
    )
    fig, ax = plt.subplots(figsize=(10.5, 7.2))
    y_up = np.arange(len(up_top))
    ax.barh(y_up, up_top["n_targets_up"], color=COLOR_UP_UNIQ, edgecolor="#1e3a8a", linewidth=0.5, height=0.72)
    for idx_y, r in enumerate(up_top.itertuples()):
        extra = f" (raw={int(r.total_raw_up_occurrences)})" if int(r.total_raw_up_occurrences) != int(r.n_targets_up) else ""
        ax.text(r.n_targets_up + 0.18, idx_y, f"{int(r.n_targets_up)}/17{extra}", va="center", ha="left", fontsize=7.8, color="#0f172a")
    ax.set_yticks(y_up)
    ax.set_yticklabels(up_top["gene"].tolist(), fontsize=8.5)
    ax.set_xlabel("Targets emitting gene in UP (+) list (deduplicated)", fontsize=9.5, color="#0f172a")
    ax.set_xlim(0, 19.8)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="x", color="#e2e8f0", linewidth=0.7, linestyle="--")
    ax.set_axisbelow(True)
    fig.suptitle(f"Phase 28 QC: Top {len(up_top)} Most Recurring Emitted UP (+) Genes", fontsize=12.5, fontweight="bold", y=0.98)
    fig.text(0.5, 0.935, DISCLAIMER_SUBTITLE, ha="center", va="top", fontsize=8.2, color="#475569")
    fig.subplots_adjust(top=0.88, left=0.16, right=0.94)
    written.append(_save_fig(fig, figures_dir / "fig4_top_recurring_up_genes.png"))

    # Fig 5: Most recurring DOWN genes (deduplicated target prevalence across 17 targets)
    dn_top = (
        gene_freq_df[gene_freq_df["n_targets_down"] > 0]
        .sort_values(["n_targets_down", "total_raw_down_occurrences", "gene"], ascending=[False, False, True])
        .head(top_n_recurring)
        .iloc[::-1]
    )
    fig, ax = plt.subplots(figsize=(10.5, 7.2))
    y_dn = np.arange(len(dn_top))
    ax.barh(y_dn, dn_top["n_targets_down"], color=COLOR_DN_UNIQ, edgecolor="#7f1d1d", linewidth=0.5, height=0.72)
    for idx_y, r in enumerate(dn_top.itertuples()):
        extra = f" (raw={int(r.total_raw_down_occurrences)})" if int(r.total_raw_down_occurrences) != int(r.n_targets_down) else ""
        ax.text(r.n_targets_down + 0.18, idx_y, f"{int(r.n_targets_down)}/17{extra}", va="center", ha="left", fontsize=7.8, color="#0f172a")
    ax.set_yticks(y_dn)
    ax.set_yticklabels(dn_top["gene"].tolist(), fontsize=8.5)
    ax.set_xlabel("Targets emitting gene in DOWN (-) list (deduplicated)", fontsize=9.5, color="#0f172a")
    ax.set_xlim(0, 19.8)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="x", color="#e2e8f0", linewidth=0.7, linestyle="--")
    ax.set_axisbelow(True)
    fig.suptitle(f"Phase 28 QC: Top {len(dn_top)} Most Recurring Emitted DOWN (-) Genes", fontsize=12.5, fontweight="bold", y=0.98)
    fig.text(0.5, 0.935, f"{DISCLAIMER_SUBTITLE}\n6 early-stopping targets emitted 0 DOWN tokens (max possible here = 11/17 non-zero-DOWN targets)", ha="center", va="top", fontsize=8.1, color="#475569")
    fig.subplots_adjust(top=0.84, left=0.16, right=0.94)
    written.append(_save_fig(fig, figures_dir / "fig5_top_recurring_down_genes.png"))

    # Fig 6: Cross-target directional gene-signature heatmap (top recurring + any self-overlap genes)
    hm_genes_df = (
        gene_freq_df.sort_values(
            ["has_within_target_overlap", "n_targets_any", "total_raw_occurrences", "gene"],
            ascending=[False, False, False, True],
        )
        .head(heatmap_top_n)
    )
    hm_genes = hm_genes_df["gene"].tolist()
    mat = np.zeros((len(tdf), len(hm_genes)), dtype=float)
    up_sets = [set(str(s).split(";") if s else []) for s in tdf["unique_up_genes_semicolon"].fillna("")]
    dn_sets = [set(str(s).split(";") if s else []) for s in tdf["unique_down_genes_semicolon"].fillna("")]
    for ti in range(len(tdf)):
        for gi, g in enumerate(hm_genes):
            in_u = g in up_sets[ti]
            in_d = g in dn_sets[ti]
            if in_u and in_d:
                mat[ti, gi] = 2.0
            elif in_u:
                mat[ti, gi] = 1.0
            elif in_d:
                mat[ti, gi] = -1.0

    # Discrete color mapping: -1 red, 0 light gray, +1 blue, +2 amber (both UP & DOWN in same target)
    cmap = matplotlib.colors.ListedColormap(["#b23a48", "#f1f5f9", "#1d4e89", "#d97706"])
    bounds = [-1.5, -0.5, 0.5, 1.5, 2.5]
    norm = matplotlib.colors.BoundaryNorm(bounds, cmap.N)

    fig, ax = plt.subplots(figsize=(14.5, 8.2))
    ax.imshow(mat, aspect="auto", cmap=cmap, norm=norm, interpolation="nearest")
    ax.set_xticks(np.arange(len(hm_genes)))
    ax.set_xticklabels(hm_genes, rotation=48, ha="right", fontsize=8.0)
    ax.set_yticks(np.arange(len(tdf)))
    ax.set_yticklabels(labels, fontsize=8.5)
    # Subtle gridlines between cells
    ax.set_xticks(np.arange(-0.5, len(hm_genes), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(tdf), 1), minor=True)
    ax.grid(which="minor", color="white", linestyle="-", linewidth=1.0)
    ax.tick_params(which="minor", bottom=False, left=False)
    for ti in range(len(tdf)):
        for gi in range(len(hm_genes)):
            if mat[ti, gi] == 2.0:
                ax.text(gi, ti, "U/D", ha="center", va="center", fontsize=6.0, fontweight="bold", color="white")
    legend_handles = [
        mpatches.Patch(color="#1d4e89", label="UP (+) emitted"),
        mpatches.Patch(color="#b23a48", label="DOWN (-) emitted"),
        mpatches.Patch(color="#d97706", label="BOTH UP & DOWN in same target (U/D)"),
        mpatches.Patch(facecolor="#f1f5f9", edgecolor="#94a3b8", label="Not emitted (in parsed NALM6 vocab)"),
    ]
    ax.legend(handles=legend_handles, frameon=False, loc="upper center", bbox_to_anchor=(0.5, 1.07), ncol=4, fontsize=8.2)
    fig.suptitle(f"Phase 28 QC: Cross-Target Emitted Gene-Signature Heatmap (Top {len(hm_genes)} Recurring / Self-Overlap Genes)", fontsize=12.5, fontweight="bold", y=0.985)
    fig.text(0.5, 0.940, f"{DISCLAIMER_SUBTITLE}\n* indicates potentially truncated target (generated_token_count == max_new_tokens)", ha="center", va="top", fontsize=8.3, color="#475569")
    fig.subplots_adjust(top=0.82, bottom=0.16, left=0.11, right=0.98)
    written.append(_save_fig(fig, figures_dir / "fig6_cross_target_signature_heatmap.png"))

    return written
