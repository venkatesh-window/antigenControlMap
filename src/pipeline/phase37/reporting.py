"""Reproducible Phase 37 report, CSV/JSON, figure, and SHA-256 manifest generation."""

from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .ingestion import IngestedPackage, compute_file_sha256
from .qc import QCBundle
from .statistics import StatsBundle

# Colorblind-safe Okabe-Ito accents
C_BLUE = "#0072B2"
C_ORANGE = "#E69F00"
C_GREEN = "#009E73"
C_VERMILION = "#D55E00"
C_GREY = "#7F8C8D"


def _provenance_banner(data_provenance_class: str) -> str:
    if data_provenance_class == "REAL_EXPERIMENTAL_DATA":
        return "PROVENANCE: REAL_EXPERIMENTAL_DATA (in vitro — NOT clinical efficacy)"
    return "SYNTHETIC TEST FIXTURE — NOT EXPERIMENTAL DATA"


def _plot_rna(stats: pd.DataFrame, out_path: Path, prov_class: str) -> None:
    fig, ax = plt.subplots(figsize=(8, 4.5))
    if stats.empty or stats["log2fc_rna"].dropna().empty:
        ax.text(0.5, 0.5, "No QC-passed RNA contrasts available", ha="center", va="center", transform=ax.transAxes)
        ax.axis("off")
    else:
        sub = stats.dropna(subset=["log2fc_rna"]).copy()
        labels = [f"{r['cell_line']} | {r['target_gene']}" for _, r in sub.iterrows()]
        y = np.arange(len(sub))
        vals = sub["log2fc_rna"].to_numpy(dtype=float)
        ci_lo_arr = sub["ci95_low"].to_numpy(dtype=float)
        ci_hi_arr = sub["ci95_high"].to_numpy(dtype=float)
        lo = vals - np.where(np.isfinite(ci_lo_arr), ci_lo_arr, vals)
        hi = np.where(np.isfinite(ci_hi_arr), ci_hi_arr, vals) - vals
        colors = [C_BLUE if v >= 0.585 else (C_VERMILION if v <= -0.585 else C_GREY) for v in vals]
        ax.barh(y, vals, color=colors, height=0.6)
        ax.errorbar(vals, y, xerr=[np.clip(lo, 0, None), np.clip(hi, 0, None)], fmt="none", ecolor="#222222", capsize=3)
        ax.axvline(0.585, color=C_GREEN, linestyle="--", linewidth=1, label="+0.585 (1.5x)")
        ax.axvline(0.0, color="#333333", linewidth=0.8)
        ax.set_yticks(y)
        ax.set_yticklabels(labels, fontsize=8)
        ax.set_xlabel("log2 Fold Change (-ddCq, Panobinostat vs VEH-DMSO)")
        ax.legend(loc="best", fontsize=8)
    ax.set_title(f"Tier A — RNA Expression (RT-qPCR)\n{_provenance_banner(prov_class)}", fontsize=10)
    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def _plot_surface(stats: pd.DataFrame, out_path: Path, prov_class: str) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.5))
    if stats.empty:
        for ax in axes:
            ax.text(0.5, 0.5, "No QC-passed surface-flow contrasts", ha="center", va="center", transform=ax.transAxes)
            ax.axis("off")
    else:
        labels = [f"{r['cell_line']} | {r['target_antigen']}" for _, r in stats.iterrows()]
        y = np.arange(len(stats))
        m_vals = stats["mesf_log2fc"].to_numpy(dtype=float)
        p_vals = stats["pct_pos_delta_pp"].to_numpy(dtype=float)

        ax0 = axes[0]
        valid_m = np.isfinite(m_vals)
        if valid_m.any():
            ax0.barh(y[valid_m], m_vals[valid_m], color=C_ORANGE, height=0.6)
        ax0.axvline(0.585, color=C_GREEN, linestyle="--", linewidth=1, label="+0.585 (1.5x)")
        ax0.axvline(0.0, color="#333333", linewidth=0.8)
        ax0.set_yticks(y)
        ax0.set_yticklabels(labels, fontsize=8)
        ax0.set_xlabel("log2FC (background-subtracted MESF)")
        ax0.set_title("MESF (Missing calibration omitted, != 0)")
        ax0.legend(loc="best", fontsize=7)

        ax1 = axes[1]
        valid_p = np.isfinite(p_vals)
        if valid_p.any():
            ax1.barh(y[valid_p], p_vals[valid_p], color=C_BLUE, height=0.6)
        ax1.axvline(20.0, color=C_GREEN, linestyle="--", linewidth=1, label="+20 pp")
        ax1.axvline(0.0, color="#333333", linewidth=0.8)
        ax1.set_yticks(y)
        ax1.set_yticklabels(labels, fontsize=8)
        ax1.set_xlabel("Delta % Positive (pp, FMO gate)")
        ax1.set_title("Percentage Positive Shift")
        ax1.legend(loc="best", fontsize=7)
    fig.suptitle(f"Tier B — Surface Antigen Flow Cytometry\n{_provenance_banner(prov_class)}", fontsize=10)
    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def _plot_cell_health(ch_sum: pd.DataFrame, out_path: Path, prov_class: str) -> None:
    fig, ax = plt.subplots(figsize=(8, 4.5))
    if ch_sum.empty:
        ax.text(0.5, 0.5, "No cell-health summary available", ha="center", va="center", transform=ax.transAxes)
        ax.axis("off")
    else:
        labels = [f"{r['cell_line']} | {r['condition_role']}" for _, r in ch_sum.iterrows()]
        x = np.arange(len(ch_sum))
        vals = ch_sum["annv_live_mean_pct"].fillna(ch_sum["ctg_mean_pct_veh"]).to_numpy(dtype=float)
        colors = [C_GREEN if v >= 70.0 else C_VERMILION for v in vals]
        ax.bar(x, vals, color=colors, width=0.6)
        ax.axhline(70.0, color="#B22222", linestyle="--", linewidth=1.2, label="70% viability gate")
        ax.set_xticks(x)
        ax.set_xticklabels(labels, rotation=20, ha="right", fontsize=8)
        ax.set_ylabel("Mean Live / Viable (%)")
        ax.set_ylim(0, 120)
        ax.legend(loc="best", fontsize=8)
    ax.set_title(f"Tier C — Cell Health & 70% Viability Gate\n{_provenance_banner(prov_class)}", fontsize=10)
    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def _plot_cart(cart_clean: pd.DataFrame, out_path: Path, prov_class: str) -> None:
    fig, ax = plt.subplots(figsize=(8, 4.5))
    if cart_clean.empty:
        ax.text(0.5, 0.5, "Tier D CAR-T cytotoxicity not provided / not executed", ha="center", va="center", transform=ax.transAxes, fontsize=10)
        ax.axis("off")
    else:
        wt = cart_clean[~cart_clean["is_ko_neg_target_resolved"]].copy()
        if wt.empty:
            ax.text(0.5, 0.5, "No WT CAR-T target rows after QC", ha="center", va="center", transform=ax.transAxes)
            ax.axis("off")
        else:
            for (cond, eff), grp in wt.groupby(["condition_role", "effector_type_canon"]):
                agg = grp.groupby("et_ratio_num", as_index=False)["pct_specific_lysis"].mean().sort_values("et_ratio_num")
                ax.plot(agg["et_ratio_num"], agg["pct_specific_lysis"], marker="o", label=f"{cond} | {eff}")
            ax.set_xlabel("Effector : Target Ratio")
            ax.set_ylabel("Mean % Specific Lysis")
            ax.legend(loc="best", fontsize=8)
    ax.set_title(f"Tier D — Functional CAR-T Cytotoxicity (Post-Washout)\n{_provenance_banner(prov_class)}", fontsize=10)
    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def generate_phase37_outputs(
    output_dir: Path | str,
    *,
    pkg: IngestedPackage,
    qc: QCBundle,
    stats: StatsBundle,
    outcomes_df: pd.DataFrame,
) -> dict[str, Any]:
    """Write complete reproducible JSON, CSV, Markdown, figure, and SHA-256 manifest bundle."""
    out_path = Path(output_dir)
    fig_dir = out_path / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    ts = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    prov = pkg.data_provenance_class
    banner = _provenance_banner(prov)

    # CSV exports (always written with headers even if empty)
    csv_map = {
        "phase37_rna_stats.csv": stats.rna_stats,
        "phase37_surface_stats.csv": stats.surface_stats,
        "phase37_cell_health_summary.csv": stats.cell_health_summary,
        "phase37_cart_stats.csv": stats.cart_stats,
        "phase37_excluded_samples_audit.csv": qc.excluded_audit,
        "phase37_hypothesis_evidence.csv": outcomes_df,
    }
    for fname, df in csv_map.items():
        df.to_csv(out_path / fname, index=False)

    # Figures
    _plot_rna(stats.rna_stats, fig_dir / "fig1_rna_log2fc.png", prov)
    _plot_surface(stats.surface_stats, fig_dir / "fig2_surface_mesf_and_pctpos.png", prov)
    _plot_cell_health(stats.cell_health_summary, fig_dir / "fig3_cell_health_viability.png", prov)
    _plot_cart(qc.cart_clean, fig_dir / "fig4_cart_cytotoxicity_et.png", prov)

    # QC summary JSON
    qc_summary_path = out_path / "phase37_qc_summary.json"
    qc_summary_path.write_text(json.dumps(qc.qc_summary, indent=2) + "\n", encoding="utf-8")

    # Markdown reports
    outcomes_md_lines = [
        "# Phase 37 — Hypothesis Evidence & Outcome Classification Report",
        "",
        f"**{banner}**  ",
        f"**Generated UTC:** `{ts}`  ",
        f"**Ingestion Status:** `{pkg.status}` | **SHA-256 Verified:** `{pkg.sha256_verified}`",
        "",
        "> RNA evidence alone can **never** yield `SUCCESS`. `SUCCESS` requires Tier B (surface antigen), "
        "Tier C (`>= 70%` viability), and Tier D (functional CAR-T with `UTD` and `KO-NEG` controls across `>= 2` donors).",
        "",
    ]
    if outcomes_df.empty:
        outcomes_md_lines.append("_No hypotheses evaluated._")
    else:
        outcomes_md_lines.append("| Cell Line | Hypothesis | Tier A (RNA) | Tier B (Surface) | Tier C (Health) | Tier D (CAR-T) | Collateral | Final Outcome | Phase 36 Sub-Label |")
        outcomes_md_lines.append("| --- | --- | --- | --- | --- | --- | --- | --- | --- |")
        for _, r in outcomes_df.iterrows():
            outcomes_md_lines.append(
                f"| `{r['cell_line']}` | `{r['hypothesis_id']}` | `{r['tier_a_rna_status']}` | "
                f"`{r['tier_b_surface_status']}` | `{r['tier_c_health_status']}` | `{r['tier_d_cart_status']}` | "
                f"`{r['collateral_flags']}` | **`{r['final_outcome']}`** | `{r['phase36_detailed_label']}` |"
            )
    outcomes_md_lines.append("")
    (out_path / "phase37_outcomes_report.md").write_text("\n".join(outcomes_md_lines), encoding="utf-8")

    methods_lines = [
        "# Phase 37 — Statistical Methods & Assumptions Report",
        "",
        f"**{banner}**  ",
        f"**Generated UTC:** `{ts}`",
        "",
        "- **Unit of analysis:** Independent biological replicate (`bio_rep_id`). Technical wells are collapsed prior to testing.",
        "- **Paired vs unpaired:** Two-sided paired `t`-test is primary when genuine `pairing_id` matches `>= 3` complete biological-replicate pairs; Welch's `t`-test and exact Wilcoxon signed-rank test are reported as sensitivity checks. Unpaired Welch's `t`-test is used only when no genuine pairing exists.",
        "- **Multiple testing:** Benjamini-Hochberg FDR (`fdr_bh`) within each `(cell_line, tier)` family; Holm-Bonferroni (`holm`) across co-primary targets (`CD22`, `MS4A1`).",
        "- **Tier D CAR-T:** `statsmodels` linear mixed-effects model (`pct_specific_lysis ~ is_pano * is_cart + et_ratio_num`, random intercept `donor_id`); non-convergence is explicitly logged.",
        "- **Missingness:** Missing `Cq`, missing `MESF` calibration, and QC-excluded flasks remain `NaN`/excluded and are never treated as zero.",
        "",
        "## Execution Notes",
    ]
    methods_lines.extend([f"- {n}" for n in stats.assumptions_and_notes] or ["- None."])
    methods_lines.append("")
    (out_path / "phase37_statistical_methods.md").write_text("\n".join(methods_lines), encoding="utf-8")

    # Full machine-readable JSON results
    def _df_records(df: pd.DataFrame) -> list[dict[str, Any]]:
        if df.empty:
            return []
        return json.loads(df.to_json(orient="records"))

    results_payload: dict[str, Any] = {
        "pipeline": "phase37_prospective_experimental_analysis",
        "generated_utc": ts,
        "data_provenance_class": prov,
        "is_real_experimental_data": prov == "REAL_EXPERIMENTAL_DATA",
        "ingestion_status": pkg.status,
        "sha256_verified": pkg.sha256_verified,
        "input_files": pkg.file_records,
        "ingestion_warnings": pkg.warnings,
        "qc_summary": qc.qc_summary,
        "qc_warnings": qc.warnings,
        "excluded_samples_count": int(len(qc.excluded_audit)),
        "statistical_notes": stats.assumptions_and_notes,
        "outcomes": _df_records(outcomes_df),
        "rna_stats": _df_records(stats.rna_stats),
        "surface_stats": _df_records(stats.surface_stats),
        "cell_health_summary": _df_records(stats.cell_health_summary),
        "cart_stats": _df_records(stats.cart_stats),
        "phase29_scores_modified": False,
        "clinical_efficacy_claimed": False,
    }
    (out_path / "phase37_results.json").write_text(json.dumps(results_payload, indent=2) + "\n", encoding="utf-8")

    # Manifest over all generated outputs in output_dir
    generated_entries: list[dict[str, Any]] = []
    for fp in sorted(out_path.rglob("*")):
        if fp.is_file() and fp.name != "phase37_run_manifest.json":
            rel = fp.relative_to(out_path).as_posix()
            generated_entries.append({
                "path": rel,
                "bytes": int(fp.stat().st_size),
                "sha256": compute_file_sha256(fp),
            })

    manifest: dict[str, Any] = {
        "pipeline": "phase37_prospective_experimental_analysis",
        "generated_utc": ts,
        "data_provenance_class": prov,
        "is_real_experimental_data": prov == "REAL_EXPERIMENTAL_DATA",
        "immutable_input_hashes": {
            rec["filename"]: rec["sha256"] for rec in pkg.file_records if rec.get("sha256")
        },
        "generated_files_count": len(generated_entries),
        "generated_files": generated_entries,
    }
    manifest_path = out_path / "phase37_run_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return results_payload
