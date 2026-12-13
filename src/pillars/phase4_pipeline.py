"""End-to-end Phase 4 pipeline orchestrating Cloud Runtime, CellGemma, Six Pillars, Drug Discovery, and Reporting."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import random
import subprocess
import sys
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import yaml

from config.settings import AppSettings, get_settings
from src.cellgemma.compatibility_audit import run_compatibility_audit
from src.cellgemma.inference_engine import run_cellgemma_perturbation_suite
from src.cloud.cloud_checkpoint import CheckpointManager
from src.cloud.cloud_data_manager import CloudDataManager
from src.cloud.cloud_runtime import audit_runtime_resources, detect_cloud_platform
from src.cloud.cloud_storage import CloudWorkspacePaths, export_reports_zip, resolve_cloud_storage_paths, sync_reports_to_persistent_storage
from src.drug_discovery.drug_prioritisation import run_drug_discovery_pipeline
from src.drug_discovery.drug_registry import TARGET_QUERY_GENES, build_drug_candidate_registry
from src.pillars.integrated_scoring import run_integrated_scoring
from src.pillars.pillar1_mechanism import run_pillar1_mechanism_discovery
from src.pillars.pillar2_regulator import run_pillar2_regulator_discovery
from src.pillars.pillar3_protein_validation import run_pillar3_protein_validation
from src.pillars.pillar4_safety_selectivity import run_pillar4_safety_selectivity
from src.pillars.pillar5_secondary_escape import run_pillar5_secondary_escape
from src.pillars.pillar6_validation import run_pillar6_validation


def _set_global_seed(seed: int = 42) -> None:
    random.seed(seed)
    np.random.seed(seed)
    os.environ["PYTHONHASHSEED"] = str(seed)


def _current_git_commit(project_root: Path) -> str:
    try:
        res = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=str(project_root),
            capture_output=True,
            text=True,
            timeout=5,
            check=False,
        )
        return res.stdout.strip() or "unknown"
    except Exception:
        return "unknown"


def _generate_phase4_figures(
    *,
    p4_dir: Path,
    p1_df: pd.DataFrame,
    p3_df: pd.DataFrame,
    p4_df: pd.DataFrame,
    p2_df: pd.DataFrame,
    ranking_df: pd.DataFrame,
    gene_drug_counts: dict[str, int],
) -> list[str]:
    """Render static, legible Phase 4 PNG figures under reports/phase4/figures/."""
    fig_dir = p4_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    generated: list[str] = []

    plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#475569", "axes.linewidth": 0.8})

    # 1. Pillar 1 Mechanism Layers
    if not p1_df.empty:
        fig, ax = plt.subplots(figsize=(8.2, 4.2), dpi=160)
        d = p1_df.sort_values("evidence_score_0_to_1", ascending=True)
        colors = ["#94a3b8" if "INCOMPLETE" in str(c) else "#0f766e" for c in d["classification"]]
        ax.barh(d["mechanism_layer"], d["evidence_score_0_to_1"], color=colors, edgecolor="#1e293b", linewidth=0.5)
        ax.set_xlim(0, 1.05)
        ax.set_xlabel("Computational Evidence Strength (0-1)")
        ax.set_title("Pillar 1: CD19 Antigen-Loss Mechanism Layers\n(Note: genetic_alterations lacks 1.33 GB DepMap CNV matrix)")
        for i, (_, r) in enumerate(d.iterrows()):
            ax.text(min(float(r["evidence_score_0_to_1"]) + 0.02, 0.92), i, f"{r['evidence_score_0_to_1']:.2f}", va="center", fontsize=8)
        fig.tight_layout()
        p = fig_dir / "pillar1_mechanism_layers.png"
        fig.savefig(p)
        plt.close(fig)
        generated.append(str(p))

    # 2. Integrated Six-Pillar Heatmap
    if not ranking_df.empty:
        top = ranking_df.head(14).copy()
        cols = [
            "pillar1_mechanism",
            "pillar2_regulator",
            "pillar3_protein_validation",
            "pillar4_safety_selectivity",
            "pillar5_secondary_escape",
            "pillar6_validation",
        ]
        labels = ["P1 Mech", "P2 Reg", "P3 Prot", "P4 Safe", "P5 Esc", "P6 Val"]
        mat = top[cols].to_numpy(dtype=float)
        fig, ax = plt.subplots(figsize=(8.6, 5.4), dpi=160)
        im = ax.imshow(mat, aspect="auto", cmap="YlGnBu", vmin=0.0, vmax=1.0)
        ax.set_xticks(np.arange(len(labels)))
        ax.set_xticklabels(labels)
        ylabels = [f"{r['gene_symbol']}{'*' if r['is_priority_five'] else ''} (idx={r['integrated_priority_index_0_to_1']:.2f})" for _, r in top.iterrows()]
        ax.set_yticks(np.arange(len(ylabels)))
        ax.set_yticklabels(ylabels)
        for i in range(mat.shape[0]):
            for j in range(mat.shape[1]):
                val = mat[i, j]
                txt_col = "white" if val > 0.62 else "#0f172a"
                ax.text(j, i, f"{val:.2f}", ha="center", va="center", color=txt_col, fontsize=8)
        ax.set_title("Six-Pillar Candidate Score Matrix (* Priority 5 Regulator)\nAll indices capped <= 0.70 without surface CD19 restoration proof")
        fig.colorbar(im, ax=ax, shrink=0.85, label="Pillar Score (0-1)")
        fig.tight_layout()
        p = fig_dir / "integrated_six_pillar_heatmap.png"
        fig.savefig(p)
        plt.close(fig)
        generated.append(str(p))

    # 3. Pillar 2 vs Pillar 4 Essentiality & Safety Tradeoff
    if not p2_df.empty and not p4_df.empty:
        merged_24 = p2_df.merge(
            p4_df[["gene_symbol", "pillar4_selectivity_score_0_to_1"]],
            on="gene_symbol",
            how="inner",
        )
        fig, ax = plt.subplots(figsize=(7.6, 5.2), dpi=160)
        for _, r in merged_24.iterrows():
            c = "#dc2626" if bool(r["pan_essential_flag"]) else "#0284c7"
            m = "^" if bool(r["is_priority_five"]) else "o"
            sz = 95 if bool(r["is_priority_five"]) else 55
            ax.scatter(r["pillar2_score_0_to_1"], r["pillar4_selectivity_score_0_to_1"], c=c, marker=m, s=sz, edgecolors="#0f172a", linewidth=0.6)
            ax.annotate(r["gene_symbol"], (r["pillar2_score_0_to_1"], r["pillar4_selectivity_score_0_to_1"]), xytext=(4, 4), textcoords="offset points", fontsize=8)
        ax.set_xlim(-0.05, 0.95)
        ax.set_ylim(-0.05, 1.05)
        ax.axhline(0.50, linestyle="--", color="#64748b", linewidth=0.8)
        ax.set_xlabel("Pillar 2 Regulator Evidence Score (0-1)")
        ax.set_ylabel("Pillar 4 Safety / Selectivity Score (0-1, Preclinical)")
        ax.set_title("Regulator Evidence vs Preclinical Selectivity (Red = DepMap Pan-Essential)")
        fig.tight_layout()
        p = fig_dir / "pillar4_safety_vs_efficacy_scatter.png"
        fig.savefig(p)
        plt.close(fig)
        generated.append(str(p))

    # 4. Pillar 3 Separated RNA vs Total Protein vs Surfaceome Sample Coverage
    if not p3_df.empty:
        focus = p3_df[p3_df["gene_symbol"].isin(["CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276", "ZNF143", "NUDT21", "PAX5", "SRSF3", "SPPL3"])].copy()
        fig, ax = plt.subplots(figsize=(8.6, 4.4), dpi=160)
        x = np.arange(len(focus))
        w = 0.36
        ax.bar(x - w / 2, focus["level_b_ccle_total_protein_samples"], width=w, color="#0ea5e9", label="Level B: CCLE Total Protein Samples (max 375)")
        ax.bar(x + w / 2, focus["level_c_pxd016800_surfaceome_samples"] * 10.0, width=w, color="#10b981", label="Level C: PXD016800 Surfaceome Samples (x10 scale, max 27)")
        ax.set_xticks(x)
        ax.set_xticklabels(focus["gene_symbol"], rotation=30, ha="right")
        ax.set_ylabel("Sample Detection Count")
        ax.set_title("Pillar 3: Total Lysate Proteomics vs Cell-Surface N-Glycoproteome Detection")
        ax.legend(fontsize=8)
        fig.tight_layout()
        p = fig_dir / "pillar3_rna_total_surface_audit.png"
        fig.savefig(p)
        plt.close(fig)
        generated.append(str(p))

    # 5. Drug Discovery DGIdb Target Tractability
    if gene_drug_counts:
        items = sorted(gene_drug_counts.items(), key=lambda kv: kv[1], reverse=True)
        fig, ax = plt.subplots(figsize=(8.4, 4.2), dpi=160)
        gnames = [k for k, _ in items]
        vals = [v for _, v in items]
        cols = ["#94a3b8" if g in {"CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276"} else "#2563eb" for g in gnames]
        ax.bar(gnames, vals, color=cols, edgecolor="#0f172a", linewidth=0.5)
        ax.set_ylabel("DGIdb v5 Documented Interactions")
        ax.set_title("Public Small-Molecule / Biologic Target Coverage (DGIdb v5)\nNotice 0 interactions for NUDT21, SRSF3, SPPL3, EBF1, CUL1")
        ax.tick_params(axis="x", rotation=40)
        fig.tight_layout()
        p = fig_dir / "drug_discovery_dgidb_coverage.png"
        fig.savefig(p)
        plt.close(fig)
        generated.append(str(p))

    return generated


def run_phase4_pipeline(
    *,
    settings: AppSettings | None = None,
    execute_model: bool = False,
    allow_model_download: bool = False,
    query_live_hf: bool = True,
    refresh_drug_apis: bool = False,
    quantization: str = "4bit_nf4",
    n_repeats: int = 3,
    sync_cloud_drive: bool = False,
    create_zip: bool = True,
    random_seed: int = 42,
) -> dict[str, Any]:
    """Run all Phase 4 computational modules with checkpoints and strict provenance."""
    _set_global_seed(random_seed)
    cfg = settings or get_settings()
    p4_dir = cfg.reports_dir / "phase4"
    p4_dir.mkdir(parents=True, exist_ok=True)

    storage_paths: CloudWorkspacePaths = resolve_cloud_storage_paths(
        platform_name=detect_cloud_platform(),
        settings=cfg,
    )
    ckpt = CheckpointManager(storage_paths.checkpoints_dir, random_seed=random_seed)

    # Stage 1: Cloud / Local Runtime Hardware Audit
    runtime_report = audit_runtime_resources(settings=cfg, save_report=True)
    ckpt.save_stage(
        "stage_1_runtime_audit",
        status="completed",
        outputs=[p4_dir / "runtime_resource_report.json"],
        provenance={
            "platform": runtime_report["platform_detected"],
            "cuda_available": runtime_report["cuda_available"],
        },
    )

    # Stage 2: Dataset Verification
    cdm = CloudDataManager(cfg)
    data_audit_res = cdm.verify_or_fetch_for_cloud(run_missing_phase2_if_needed=False)
    audit_csv = cdm.export_audit_csv(data_audit_res["audit"], p4_dir / "cloud_input_audit.csv")
    ckpt.save_stage(
        "stage_2_dataset_verification",
        status="completed",
        outputs=[audit_csv],
        provenance={"all_required_present": data_audit_res["audit"]["all_required_present"]},
    )

    # Stage 3: CellGemma Compatibility Audit
    cg_audit = run_compatibility_audit(
        settings=cfg,
        query_live_hf=query_live_hf,
        save_report=True,
    )
    cg_audit_json = p4_dir / "cellgemma_compatibility_audit.json"
    cg_audit_md = p4_dir / "cellgemma_compatibility_report.md"
    ckpt.save_stage(
        "stage_3_cellgemma_compatibility",
        status="completed",
        outputs=[cg_audit_json, cg_audit_md],
        provenance={
            "b_all_decoder_available": cg_audit["b_all_decoder_available"],
            "hf_live_queried": cg_audit["online_hf_facts"].get("online_verified", False),
        },
    )

    # Stage 4: Pre-query Drug Registry (for real SMILES compounds if CellGemma drug decoder runs)
    pre_reg = build_drug_candidate_registry(settings=cfg, target_genes=TARGET_QUERY_GENES, refresh_apis=refresh_drug_apis)
    reg_df = pre_reg["registry_df"]
    small_mol_df = pd.DataFrame()
    if not reg_df.empty:
        small_mol_df = reg_df[
            reg_df["canonical_smiles"].astype(str).str.strip().ne("")
            & ~reg_df["target_gene"].isin(["CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276"])
            & ~reg_df["compound_name"].astype(str).str.upper().str.contains("TCDD")
        ].drop_duplicates(subset=["compound_name"]).copy()
        if not small_mol_df.empty:
            small_mol_df["drug_name"] = small_mol_df["compound_name"]

    # Stage 5: Optional CellGemma Inference (Strictly Resource-Gated; Safe Local Fallback)
    cg_inf = run_cellgemma_perturbation_suite(
        settings=cfg,
        drug_candidates_df=small_mol_df if not small_mol_df.empty else None,
        execute_model=execute_model,
        allow_model_download=allow_model_download,
        n_repeats=n_repeats,
        random_seed=random_seed,
        models_cache_dir=storage_paths.models_dir,
        query_live_hf=False,
    )
    cg_comp_df = pd.read_csv(cg_inf["comparison_csv"]) if Path(cg_inf["comparison_csv"]).exists() else pd.DataFrame()
    cg_pred_df = pd.read_csv(cg_inf["predictions_csv"]) if Path(cg_inf["predictions_csv"]).exists() else pd.DataFrame()
    ckpt.save_stage(
        "stage_4_cellgemma_perturbation",
        status="completed" if cg_inf["cellgemma_inference_executed"] else "skipped_or_blocked_gracefully",
        outputs=[Path(cg_inf["predictions_csv"]), Path(cg_inf["comparison_csv"]), Path(cg_inf["report_md"])],
        provenance={
            "cellgemma_inference_executed": cg_inf["cellgemma_inference_executed"],
            "weights_downloaded": cg_inf["weights_downloaded"],
            "status_note": cg_inf["status_note"],
        },
    )

    # Stage 6: Six-Pillar Pipeline
    p1 = run_pillar1_mechanism_discovery(settings=cfg)
    p2 = run_pillar2_regulator_discovery(
        settings=cfg,
        cellgemma_comparison_df=cg_comp_df if cg_inf["cellgemma_inference_executed"] else None,
    )
    extended_panel_genes = list(
        dict.fromkeys(
            ["CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276"]
            + p2["scores_df"]["gene_symbol"].tolist()
        )
    )
    p3 = run_pillar3_protein_validation(settings=cfg, candidate_genes=extended_panel_genes)
    p4 = run_pillar4_safety_selectivity(settings=cfg, candidate_genes=extended_panel_genes)
    p5 = run_pillar5_secondary_escape(settings=cfg, candidate_genes=extended_panel_genes)
    p6 = run_pillar6_validation(
        settings=cfg,
        candidate_genes=p2["scores_df"]["gene_symbol"].tolist(),
        cellgemma_comparison_df=cg_comp_df if cg_inf["cellgemma_inference_executed"] else None,
    )
    ckpt.save_stage(
        "stage_5_six_pillars",
        status="completed",
        outputs=[
            Path(p1["csv_path"]),
            Path(p2["csv_path"]),
            Path(p3["csv_path"]),
            Path(p4["csv_path"]),
            Path(p5["csv_path"]),
            Path(p6["csv_path"]),
        ],
    )

    # Stage 7: Drug Discovery Prioritisation
    drug_res = run_drug_discovery_pipeline(
        pillar2_df=p2["scores_df"],
        pillar4_df=p4["scores_df"],
        cellgemma_predictions_df=cg_pred_df if cg_inf["cellgemma_inference_executed"] else None,
        settings=cfg,
        refresh_apis=refresh_drug_apis,
    )
    ckpt.save_stage(
        "stage_6_drug_discovery",
        status="completed",
        outputs=[
            Path(drug_res["registry_csv"]),
            Path(drug_res["target_csv"]),
            Path(drug_res["expression_csv"]),
            Path(drug_res["safety_csv"]),
            Path(drug_res["prioritised_csv"]),
            Path(drug_res["report_md"]),
        ],
    )

    # Stage 8: Integrated Six-Pillar Scoring + Sensitivity Analysis
    scored = run_integrated_scoring(
        p1_result=p1,
        p2_result=p2,
        p3_result=p3,
        p4_result=p4,
        p5_result=p5,
        p6_result=p6,
        cellgemma_executed=bool(cg_inf["cellgemma_inference_executed"]),
        settings=cfg,
    )
    fig_paths = _generate_phase4_figures(
        p4_dir=p4_dir,
        p1_df=p1["scores_df"],
        p3_df=p3["scores_df"],
        p4_df=p4["scores_df"],
        p2_df=p2["scores_df"],
        ranking_df=scored["ranking_df"],
        gene_drug_counts=drug_res["gene_interaction_counts"],
    )
    ckpt.save_stage(
        "stage_7_integrated_scoring",
        status="completed",
        outputs=[Path(scored["ranking_csv"]), Path(scored["pillar_summary_csv"]), Path(scored["sensitivity_csv"])],
    )

    # Build Phase 4 Manifest & Summary Report
    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    manifest = {
        "execution_timestamp_utc": now_utc,
        "git_commit": _current_git_commit(cfg.project_root),
        "cloud_platform": detect_cloud_platform(),
        "hardware": runtime_report,
        "random_seed": random_seed,
        "model_identifier": "google/cellgemma-e4b",
        "model_version_or_architecture": cg_audit.get("architecture", "Gemma4ForCausalLM"),
        "ball_decoder_exists": bool(cg_audit.get("b_all_decoder_available", False)),
        "selected_decoders": {
            "genetic_kd": "jurkat (T-ALL, OUT-OF-CONTEXT for B-ALL)",
            "small_molecule": "tahoe (Pan-cancer solid tumor, OUT-OF-CONTEXT for B-ALL)",
        },
        "cellgemma_weights_downloaded": bool(cg_inf["weights_downloaded"]),
        "cellgemma_inference_executed": bool(cg_inf["cellgemma_inference_executed"]),
        "cellgemma_status_note": cg_inf["status_note"],
        "perturbations_executed": cg_inf["executed_perturbations"],
        "perturbations_planned": cg_inf["total_planned_perturbations"],
        "dataset_input_audit": {
            "all_required_present": data_audit_res["audit"]["all_required_present"],
            "all_processed_present": data_audit_res["audit"]["all_processed_present"],
            "missing_processed_paths": data_audit_res["audit"]["missing_processed_paths"],
        },
        "pillar_completion_status": {
            "pillar1_mechanism": "completed",
            "pillar2_regulator": "completed",
            "pillar3_protein_validation": "completed",
            "pillar4_safety_selectivity": "completed",
            "pillar5_secondary_escape": "completed",
            "pillar6_validation": "completed",
        },
        "drug_evidence_availability": {
            "dgidb_status": pre_reg.get("dgidb_status"),
            "candidates_audited": len(drug_res["prioritised_df"]),
            "direct_experimental_ball_cd19_drug_proof": False,
            "zero_interaction_regulators": [g for g in ["NUDT21", "SRSF3", "SPPL3", "EBF1", "CUL1"] if drug_res["gene_interaction_counts"].get(g, 0) == 0],
        },
        "outputs": {
            "runtime_resource_report": str(p4_dir / "runtime_resource_report.json"),
            "cellgemma_compatibility_report": str(cg_audit_md),
            "cellgemma_prediction_report": cg_inf["report_md"],
            "pillar_summary": scored["pillar_summary_csv"],
            "integrated_candidate_ranking": scored["ranking_csv"],
            "scoring_sensitivity_analysis": scored["sensitivity_csv"],
            "drug_prioritisation_report": drug_res["report_md"],
            "figures": fig_paths,
        },
        "known_limitations": [
            "No B-ALL specific decoder exists in google/cellgemma-e4b (13 available decoders cover T-ALL Jurkat, K562, RPE1, HepG2, and pan-cancer solid-tumor cell lines).",
            "CellGemma inference not executed on CPU-only / <16GB local RAM systems to respect zero-cost local hardware boundaries.",
            "DepMap OmicsCNGene.csv (1.33 GB) skipped under free-tier storage limits; genetic copy-number deletion analysis incomplete.",
            "Paired perturbation-to-cell-surface CD19 proteomics is absent across available public cohorts; RNA restoration != surface protein restoration.",
            "All small-molecule drug candidates carry MECHANISTIC_HYPOTHESIS_ONLY status due to lack of experimental B-ALL drug-induced surface CD19 assays.",
        ],
    }

    manifest_path = p4_dir / "phase4_manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    top_rank = scored["ranking_df"].head(5)
    summary_lines = [
        "# Phase 4 Executive Research Summary",
        "",
        f"- **Generated UTC:** {now_utc}",
        f"- **Platform:** `{manifest['cloud_platform']}` | **GPU Available:** `{runtime_report['cuda_available']}` ({runtime_report.get('gpu_name') or 'None'}) | **RAM:** `{runtime_report.get('system_ram_total_gb')} GB`",
        f"- **CellGemma (`google/cellgemma-e4b`) Inference Executed:** `{manifest['cellgemma_inference_executed']}` (Weights Downloaded Locally: `{manifest['cellgemma_weights_downloaded']}`)",
        f"- **Rationale:** {manifest['cellgemma_status_note']}",
        "",
        "## Leading Integrated Hypotheses (Experimental & Preclinical Evidence Only, Surface-Cap Applied)",
        "",
        "| Rank | Candidate | Index (<=0.70 Cap) | P1 | P2 | P3 | P4 Safe | P5 Esc | P6 Val | Risk / Context Note |",
        "| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |",
    ]
    for _, r in top_rank.iterrows():
        summary_lines.append(
            f"| {int(r['primary_rank'])} | `{r['gene_symbol']}` | {r['integrated_priority_index_0_to_1']:.3f} | "
            f"{r['pillar1_mechanism']:.2f} | {r['pillar2_regulator']:.2f} | {r['pillar3_protein_validation']:.2f} | "
            f"{r['pillar4_safety_selectivity']:.2f} | {r['pillar5_secondary_escape']:.2f} | {r['pillar6_validation']:.2f} | {r['safety_and_limitation_summary']} |"
        )

    summary_lines.extend([
        "",
        "## Generated Figures",
        "",
        *[f"- `{Path(fp).name}`" for fp in fig_paths],
    ])
    summary_md = p4_dir / "phase4_summary.md"
    summary_md.write_text("\n".join(summary_lines) + "\n", encoding="utf-8")

    zip_path = None
    if create_zip:
        zip_out = export_reports_zip(p4_dir, storage_paths.reports_dir / "phase4_reports_bundle.zip")
        zip_path = str(zip_out)

    synced = []
    if sync_cloud_drive and storage_paths.platform_name in {"google_colab", "kaggle_notebook"}:
        synced = sync_reports_to_persistent_storage(p4_dir, storage_paths.reports_dir)

    ckpt.save_stage(
        "stage_8_export_and_sync",
        status="completed",
        outputs=[manifest_path, summary_md],
        provenance={"synced_files": len(synced), "zip_path": zip_path},
    )

    return {
        "manifest": manifest,
        "manifest_path": str(manifest_path),
        "summary_md": str(summary_md),
        "figures": fig_paths,
        "zip_path": zip_path,
        "synced_files": len(synced),
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Run Phase 4 CellGemma, Six-Pillar, and Drug Discovery Pipeline")
    parser.add_argument("--execute-cellgemma", action="store_true", help="Attempt real CellGemma GPU inference (cloud only)")
    parser.add_argument("--allow-model-download", action="store_true", help="Allow HF download of google/cellgemma-e4b (requires GPU)")
    parser.add_argument("--quantization", default="4bit_nf4", choices=["4bit_nf4", "bfloat16"])
    parser.add_argument("--n-repeats", type=int, default=3)
    parser.add_argument("--no-live-hf", action="store_true", help="Skip live HuggingFace metadata query")
    parser.add_argument("--refresh-drug-apis", action="store_true", help="Bypass cached DGIdb/PubChem/ChEMBL JSONs")
    parser.add_argument("--sync-cloud-drive", action="store_true")
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args(argv)

    res = run_phase4_pipeline(
        execute_model=args.execute_cellgemma,
        allow_model_download=args.allow_model_download,
        query_live_hf=not args.no_live_hf,
        refresh_drug_apis=args.refresh_drug_apis,
        quantization=args.quantization,
        n_repeats=args.n_repeats,
        sync_cloud_drive=args.sync_cloud_drive,
        random_seed=args.seed,
    )
    print(json.dumps({"manifest_path": res["manifest_path"], "figures": len(res["figures"]), "cellgemma_executed": res["manifest"]["cellgemma_inference_executed"]}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
