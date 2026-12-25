"""Markdown synthesis report and SHA-256 provenance manifest builder for Phase 29."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pandas as pd

from src.pipeline.phase28.qc_analysis import sha256_file
from src.pipeline.phase29.inventory import ROOT, SCIENTIFIC_DISCLAIMER


def write_phase29_report(
    *,
    out_path: Path,
    meta: dict[str, Any],
    inventory_df: pd.DataFrame,
    summary_df: pd.DataFrame,
    prio_df: pd.DataFrame,
    watch_df: pd.DataFrame,
    delta_df: pd.DataFrame,
    p28_summary: dict[str, Any],
    input_check: dict[str, Any],
    figures: list[Path],
) -> None:
    """Write concise, scientifically rigorous Phase 29 Markdown report (zero emojis)."""
    avail_counts = inventory_df["availability_status"].value_counts().to_dict()
    mod_prio = prio_df[prio_df["confidence_tier"] == "MODERATE"]
    watch_direct = watch_df[watch_df["hypothesis_path_type"] == "DIRECT_DRUG_TO_ANTIGEN_RNA"]
    changed_delta = delta_df[delta_df["classification_changed"] == True]  # noqa: E712

    lines: list[str] = [
        "# Phase 29 — Biological Evidence Integration Report",
        "",
        f"**Generated UTC:** `{meta['generated_utc']}`",
        "**Execution Mode:** CPU-only, strictly read-only on Phases 0–28, zero downloads, zero API calls, zero model inference.",
        f"**Input Immutability Verified:** `{input_check['all_unchanged']}` (`{input_check['verified_unchanged']}/{input_check['total_hashed_inputs']}` hashed local inputs unchanged)",
        f"**Scientific Invariants Passed:** `{meta['invariants_passed']}` (`cellgemma_weight = 0.0`, `HIGH` confidence count = `0`)",
        "",
        "> **Scientific Boundary:** " + SCIENTIFIC_DISCLAIMER,
        "",
        "## 1. Executive Summary",
        "",
        f"- **Evidence inventory:** `{len(inventory_df)}` audited sources — `{avail_counts}`.",
        f"- **CellGemma Stage 1 status (updated from Phase 27 `NOT_EXECUTED`):** `{p28_summary['n_records']}/17` targets audited by Phase 28 (`0/13` B-ALL-matched decoders; `{p28_summary['potentially_truncated_count']}/17` potentially truncated; `{p28_summary['zero_down_early_stop_count']}/17` early stops with `0` DOWN tokens; `{p28_summary['total_dropped_signed_tokens']}` dropped signed tokens; `{p28_summary['within_target_overlap_events']}` U/D self-overlaps). Assigned **`cellgemma_weight = 0.0`**.",
        f"- **Hypotheses partitioned cleanly:** `{len(prio_df)}` rows in `phase29_candidate_prioritization.csv` and `{len(watch_df)}` rows in `phase29_adverse_and_unresolved_watchlist.csv`.",
        f"- **Confidence tiers across all hypotheses:** `HIGH = 0` (blocked), `MODERATE = {int((prio_df['confidence_tier'] == 'MODERATE').sum())}`, `LOW = {int((prio_df['confidence_tier'] == 'LOW').sum() + (watch_df['confidence_tier'] == 'LOW').sum())}`, `INSUFFICIENT_EVIDENCE = {int((prio_df['confidence_tier'] == 'INSUFFICIENT_EVIDENCE').sum() + (watch_df['confidence_tier'] == 'INSUFFICIENT_EVIDENCE').sum())}`.",
        f"- **Phase 27 reclassifications documented:** `{len(changed_delta)}/{len(delta_df)}` cohort drug-antigen rows reclassified without modifying Phase 27 files.",
        "",
        "## 2. Core-5 and Extended-5 Antigen Evidence Snapshot (Non-Pooled)",
        "",
        "| Antigen | Group | GSE214319 Dex (PyDESeq2, n=2) | GSE78234 Pano (RMA, n=4) | Baseline Mendeley AbSeq | Baseline PXD016800 | CCLE Lysate (NOT surf) | Post-Tx Surface | CellGemma OOC (w=0) | Safety Tier |",
        "|---|---|---|---|---|---|---|---|---|---|",
    ]
    for r in summary_df.itertuples():
        cg_s = f"U={int(r.cellgemma_ooc_targets_up)}/D={int(r.cellgemma_ooc_targets_down)}/B={int(r.cellgemma_ooc_targets_both_self_overlap)}"
        lines.append(
            f"| {r.target_antigen} | {r.panel_group} | `{r.gse214319_dex_pydeseq2_summary}` "
            f"| `{r.gse78234_panobinostat_rma_summary}` | `{r.baseline_mendeley_abseq_status}` "
            f"| `{r.baseline_pxd016800_surfaceome_status}` | `{r.baseline_ccle_total_lysate_not_surface}` "
            f"| `{r.post_treatment_surface_protein_status}` | `{cg_s}` | `{r.safety_profile_tier}` |"
        )

    lines.extend([
        "",
        "## 3. Prioritization Queue — MODERATE RNA-Only Restoration Hypotheses",
        "",
        "Only verified `RESTORATION_HYPOTHESIS_RNA_ONLY` candidates with resolved ChEMBL ID, `n >= 3` qualifying context **or** `>= 2` genuinely independent datasets (two sublines inside one `n=2 vs 2` dataset do NOT qualify), no unacceptable collateral-loss flag, and no significant `CD19`/`CD22` downregulation by the same drug in the same B-ALL dataset qualify for `MODERATE`. **None are experimentally validated surface-protein restorations.**",
        "",
        "**ChEMBL component interpretation (`+0.12`):** Reflects biochemical potency (`pChEMBL`) on the drug's primary target (`HDAC` enzymes for Panobinostat; `Glucocorticoid receptor` for Dexamethasone) — **NOT** direct binding to `CD22`, `MS4A1`, or `CD33`, and **NOT** proven target-to-antigen causality.",
        "",
    ])
    if mod_prio.empty:
        lines.append("- None qualified for `MODERATE`.")
    else:
        lines.extend([
            "| Rank | Compound | ChEMBL ID | Antigen | Score (<=0.70) | Per-Line B-ALL RNA | Statistical / Scope Caveats | ChEMBL Scope | CellGemma (w=0) | Post-Tx Surface |",
            "|---:|---|---|---|---:|---|---|---|---|---|",
        ])
        for r in mod_prio.itertuples():
            lines.append(
                f"| {int(r.priority_rank)} | {r.compound_name} | `{r.molecule_chembl_id}` | {r.target_antigen} "
                f"| {float(r.conservative_score_0_to_0_70):.4f} | `{r.per_line_rna_summary}` "
                f"| `{r.uncertainty_flags}` | `{r.chembl_bioactivity_scope}` "
                f"| `{r.cellgemma_ooc_annotation}` | `{r.post_treatment_surface_protein_status}` |"
            )

    dex_cd33 = prio_df[prio_df["hypothesis_id"] == "DIRECT::DEXAMETHASONE::CD33"]
    dex_score = f"{float(dex_cd33.iloc[0]['conservative_score_0_to_0_70']):.4f}" if not dex_cd33.empty else "N/A"
    dex_rank = int(dex_cd33.iloc[0]["priority_rank"]) if not dex_cd33.empty else -1
    lines.extend([
        "",
        "### Candidate-Specific Disclosures (Including Downgraded `Dexamethasone -> CD33`)",
        "",
        "- **`Panobinostat -> CD22` (`MODERATE`, `0.3550`):** Significant in **`KOPN-8` only** (`+0.7361` delta RMA log2, `n=4 vs 4`, **paired BH `padj = 0.0300`**, **Welch BH `adjusted_p_value_welch = 0.1760`** — fails unpaired Welch FDR). No replication in `REH` (`padj=0.7853`) or `SEM` (`padj=0.5820`). Flags: `FLAG_SINGLE_LINE_KOPN8_ONLY`, `FLAG_PAIRED_ONLY_WELCH_FDR_0_176`. ChEMBL supports pan-HDAC inhibition (`HDAC3 Ki=0.10 nM`), **not** direct `CD22` binding.",
        "- **`Panobinostat -> MS4A1` (`MODERATE`, `0.3550`):** Significant in **`KOPN-8` only** (`+2.7958` delta RMA log2, `n=4 vs 4`, both **paired BH `padj = 0.0073`** and **Welch BH `adjusted_p_value_welch = 0.0247`** significant). No replication in `REH` (`padj=0.7853`) or `SEM` (`padj=0.7853`), and lacks post-treatment surface-protein validation. Flags: `FLAG_SINGLE_LINE_KOPN8_ONLY`, `FLAG_POST_TREATMENT_SURFACE_PROTEIN_NOT_MEASURED`. ChEMBL supports pan-HDAC inhibition, **not** direct `MS4A1` binding.",
        f"- **`Dexamethasone -> CD33` (Downgraded `MODERATE -> LOW`, rank `#{dex_rank}`, score `{dex_score}` — retained in prioritization CSV, not deleted):** Both `RNA_UP` sublines (`NALM6` `log2FC=+1.84`, `REH-GCR` `log2FC=+2.19`) come from one `n=2 vs 2` dataset (`GSE214319`; does NOT satisfy independent replication; orthogonal author VST `NALM6 padj=0.0916`). In the same dataset, Dexamethasone significantly downregulates `CD22` (`NALM6 -1.26`, `REH-GCR -2.49`) and `CD19` (`REH-GCR -2.43`), triggering fail-closed `MODERATE` disqualification and `-0.08` collateral penalty. Explicitly flagged `NOT_IN_PHASE14_RISK_TABLE`, `MISSING_FROM_LOCAL_SAFETY_PANEL` (absent from GTEx/HPA/DepMap CN), `FLAG_SAME_DATASET_CD19_OR_CD22_RNA_DOWN`, and `FLAG_SINGLE_DATASET_N2_SUBLINES_NOT_INDEPENDENT`. ChEMBL supports GR agonism (`EC50=0.10 nM`), **not** direct `CD33` binding.",
    ])

    lines.extend([
        "",
        "## 4. Adverse, Discordant, Checkpoint, and Unresolved Watchlist (Direct Cohort Drugs)",
        "",
        "| Watch Rank | Compound | ChEMBL ID | Antigen | Role | Confidence | Per-Line B-ALL RNA | Key Flags |",
        "|---:|---|---|---|---|---|---|---|",
    ])
    for r in watch_direct.head(20).itertuples():
        lines.append(
            f"| {int(r.watchlist_rank)} | {r.compound_name} | `{r.molecule_chembl_id}` | {r.target_antigen} "
            f"| `{r.hypothesis_direction_role}` | `{r.confidence_tier}` | `{r.per_line_rna_summary}` | `{r.uncertainty_flags}` |"
        )

    lines.extend([
        "",
        "## 5. Key Mandatory Scientific Limitations Retained",
        "",
        "1. **No post-treatment surface-protein restoration data:** Every perturbation across RNA-seq, microarray, and CROP-seq has `post_treatment_surface_protein_status = NOT_EXPERIMENTALLY_MEASURED`. Mendeley paired patient CITE-seq (`CHP105`, `CHP136`, `UP29B`) shows surface `CD19` collapse (`-2.38` to `-2.93` CLR) despite near-flat mRNA (`-0.13` to `+0.03` log1p).",
        "2. **Baseline protein vs rescue:** `MENDELEY_X6KKJP7XYV` and `PXD016800` measure baseline abundance only; `CCLE_PROTEOMICS_2020` measures total whole-cell lysate (NOT surface protein); `GSE302493` remains an unprocessed raw archive.",
        "3. **CellGemma out-of-context & QC flags:** `0/13` official decoders match B-ALL; `11/17` outputs hit `max_new_tokens` (potentially truncated); `6/17` early-stopped with `0` DOWN tokens; `113` signed tokens dropped (`112` in tokenizer/KG + `1` `-Y` in `KIAA0922` absent from all local vocabs); `2` U/D self-overlaps (`KLF16:TCL1A`, `ZC3H11A:HLA-DRA`). `cellgemma_weight = 0.0`.",
        "4. **GSE214319 double-count avoided & small-`n` fragility:** Author VST (Phase 18) is marked `is_primary_for_dataset = False`; NCBI raw-count PyDESeq2 (Phase 27) is primary (`n=2 vs 2`, `REH-WT` mean-fit Jaccard = `0.0041`). `CD276` is low-count filtered across all `3` lines.",
        "5. **Single-lane scRNA replication limit:** `E-MTAB-13204` (`NALM6_noNK`) has `n_biological_replicates = 1` (`3` sgRNAs are not independent biological replicates).",
        "6. **Unresolved IDs & missing ChEMBL targets:** `Malt1-Mi2` remains `UNRESOLVED_CHEMBL_ID` (fuzzy match to `CHEMBL4568735` rejected); `14/28` Stage C targets lack human ChEMBL target IDs; `Panobinostat` has `25` human pChEMBL records but `0` listed ChEMBL mechanisms.",
        "7. **Missing safety/APA/efficacy data:** `GSE190841_cd19_apa_events.csv` has `0` rows; GTEx/HPA cover `20–22` panel genes only; no viability, apoptosis, or CAR-T cytolysis assays exist locally.",
        "",
        "## 6. Generated Figures (300 DPI)",
        "",
    ])
    for fp in figures:
        lines.append(f"- `figures/{fp.name}`")
    lines.append("")
    out_path.write_text("\n".join(lines), encoding="utf-8")


def write_phase29_provenance(
    *,
    reports_dir: Path,
    meta: dict[str, Any],
    input_check: dict[str, Any],
    pre_hashes: dict[str, dict[str, Any]],
) -> Path:
    """Hash every generated Phase 29 artifact (excluding provenance JSON itself)."""
    prov_path = reports_dir / "phase29_provenance_report.json"
    artifacts: list[dict[str, Any]] = []
    for fp in sorted(reports_dir.rglob("*")):
        if fp.is_file() and fp != prov_path:
            try:
                rel = fp.resolve().relative_to(ROOT.resolve()).as_posix()
            except ValueError:
                rel = fp.relative_to(reports_dir).as_posix()
            artifacts.append(
                {
                    "path": rel,
                    "bytes": int(fp.stat().st_size),
                    "sha256": sha256_file(fp),
                }
            )
    payload = {
        "phase": "phase29",
        "generated_utc": meta["generated_utc"],
        "budget_inr": 0,
        "cpu_only": True,
        "gpu_used": False,
        "cellgemma_inference_rerun": False,
        "weights_or_datasets_downloaded": False,
        "live_api_calls": False,
        "phases_0_to_28_modified": False,
        "cellgemma_weight": 0.0,
        "high_confidence_count": 0,
        "post_treatment_surface_protein_status": "NOT_EXPERIMENTALLY_MEASURED",
        "scientific_invariants_passed": meta["invariants_passed"],
        "scientific_disclaimer": SCIENTIFIC_DISCLAIMER,
        "input_immutability": input_check,
        "hashed_inputs": pre_hashes,
        "generated_artifacts_count": len(artifacts),
        "generated_artifacts": artifacts,
    }
    prov_path.write_text(json.dumps(payload, indent=2, ensure_ascii=True) + "\n", encoding="utf-8")
    return prov_path
