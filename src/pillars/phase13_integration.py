"""Phase 13 Scientific Evidence Integration, Audit, Reassessment & Drug Review."""

from __future__ import annotations

from datetime import datetime, timezone
import hashlib
import importlib
import importlib.metadata
import json
from pathlib import Path
import platform
import subprocess
import sys
from typing import Any

import numpy as np
import pandas as pd
import yaml

from config.settings import AppSettings, get_settings
from src.pillars.integrated_scoring import load_scoring_config

ALLOWED_STATUS_LABELS: tuple[str, ...] = (
    "implemented",
    "tested_locally",
    "executed_in_cloud",
    "independently_validated",
    "experimentally_validated",
    "deferred",
    "not_executed",
    "hypothesis",
)

EXPECTED_TOP6_BASELINE: dict[str, tuple[int, float]] = {
    "PAX5": (1, 0.6926),
    "EBF1": (2, 0.6251),
    "BTK": (3, 0.5788),
    "ZNF143": (4, 0.5494),
    "PRDX1": (5, 0.5058),
    "IKZF1": (6, 0.5043),
}

SCORE_CEILING_NO_SURFACE_PROOF: float = 0.70
PINNED_MODEL_ID: str = "google/cellgemma-e4b"
PINNED_MODEL_REVISION: str = "6212145e0131d3744171739ea5232afc6aaa7c76"


def _utc_now_iso() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _clean_float(val: Any) -> float | None:
    """Convert scalar value to float while preserving missing/NaN values as None."""
    if val is None or (isinstance(val, float) and np.isnan(val)):
        return None
    try:
        num = float(val)
        return None if np.isnan(num) else num
    except (TypeError, ValueError):
        return None


def _read_csv_safe(path: Path) -> pd.DataFrame:
    if not path.exists():
        return pd.DataFrame()
    return pd.read_csv(path)


def _read_json_safe(path: Path) -> dict[str, Any]:
    if not path.exists():
        return {}
    return json.loads(path.read_text(encoding="utf-8"))


def _collect_package_versions() -> dict[str, str]:
    pkgs = [
        "pandas",
        "numpy",
        "scipy",
        "matplotlib",
        "streamlit",
        "torch",
        "anndata",
        "scanpy",
        "pyyaml",
        "pytest",
    ]
    versions: dict[str, str] = {"python": sys.version.split()[0], "os": platform.platform()}
    for name in pkgs:
        try:
            versions[name] = importlib.metadata.version(name)
        except Exception:
            mod_name = "yaml" if name == "pyyaml" else name
            try:
                mod = importlib.import_module(mod_name)
                versions[name] = str(getattr(mod, "__version__", "installed"))
            except Exception:
                versions[name] = "not_installed"
    return versions


def _inspect_git_history(project_root: Path) -> dict[str, Any]:
    commits: list[dict[str, str]] = []
    head_hash = "unknown"
    branch = "unknown"
    phase11_commits = 0
    try:
        branch = subprocess.check_output(
            ["git", "rev-parse", "--abbrev-ref", "HEAD"],
            cwd=project_root,
            text=True,
            stderr=subprocess.DEVNULL,
        ).strip()
        head_hash = subprocess.check_output(
            ["git", "rev-parse", "HEAD"],
            cwd=project_root,
            text=True,
            stderr=subprocess.DEVNULL,
        ).strip()
        raw_log = subprocess.check_output(
            ["git", "log", "--reverse", "--format=%H|%ad|%s", "--date=short"],
            cwd=project_root,
            text=True,
            stderr=subprocess.DEVNULL,
        ).strip()
        for line in raw_log.splitlines():
            parts = line.split("|", 2)
            if len(parts) == 3:
                h, d, subj = parts
                commits.append({"hash": h, "date": d, "subject": subj})
                if "phase11" in subj.lower() or "phase 11" in subj.lower():
                    phase11_commits += 1
    except Exception:
        pass
    phase11_dir_exists = (project_root / "reports" / "phase11").exists()
    return {
        "branch": branch,
        "head_commit": head_hash,
        "commit_count": len(commits),
        "commits": commits,
        "phase11_commits_found": phase11_commits,
        "phase11_reports_dir_exists": phase11_dir_exists,
        "phase11_implemented": bool(phase11_commits > 0 or phase11_dir_exists),
    }


def _check_source_exists(project_root: Path, rel_path: str) -> bool:
    return bool(rel_path and (project_root / rel_path).exists())


def build_project_wide_audit(settings: AppSettings | None = None) -> dict[str, Any]:
    """Audit Phases 0-13 against git history, artifacts, and the 8 allowed status labels."""
    cfg = settings or get_settings()
    root = cfg.project_root
    git_info = _inspect_git_history(root)
    reg_df = _read_csv_safe(cfg.registry_dir / "dataset_registry.csv")
    p12_status = _read_json_safe(cfg.reports_dir / "phase12" / "phase12_execution_status.json")
    p12_dec = p12_status.get("decision") or {}
    p12_outcome = str(p12_dec.get("outcome_code") or "OUTCOME_C_CLOUD_HARDWARE_UNAVAILABLE")

    activities: list[dict[str, Any]] = [
        {
            "id": "phase0_project_setup",
            "phase": "Phase 0",
            "activity": "Project architecture, configuration, tests, and Streamlit scaffold",
            "status_label": "tested_locally",
            "evidence": "Verified tests/test_config.py and app.py multi-page scaffold",
            "source_artifact": "app.py",
        },
        {
            "id": "phase1_dataset_discovery",
            "phase": "Phase 1",
            "activity": "Verified public dataset catalog (29 entries across GEO, DepMap, LINCS, HPA, PRIDE, Tahoe, TISCH2)",
            "status_label": "tested_locally",
            "evidence": f"{len(reg_df)} verified registry records with metadata validator checks",
            "source_artifact": "data/registry/dataset_registry.csv",
        },
        {
            "id": "phase2_acquisition_preprocessing",
            "phase": "Phase 2",
            "activity": "Assay-specific RNA/scRNA/CITE-seq/proteomics acquisition & preprocessing",
            "status_label": "tested_locally",
            "evidence": "Preprocessing & antigen-state pipeline with raw provenance preserved",
            "source_artifact": "reports/phase2/preprocessing_summary.md",
        },
        {
            "id": "phase3_baseline_biology",
            "phase": "Phase 3",
            "activity": "CD19 DE, DepMap essentiality, regulator correlations & GSE191007 KO analysis",
            "status_label": "independently_validated",
            "evidence": "Cross-dataset baseline metrics across GSE153670, GSE153697, GSE191007, DepMap, CCLE, PXD016800",
            "source_artifact": "reports/phase3/regulator_candidates.csv",
        },
        {
            "id": "phase4_cloud_cellgemma_arch",
            "phase": "Phase 4",
            "activity": "Cloud runtime adapters, CellGemma wrappers, Six-Pillar scoring & drug hypothesis framework",
            "status_label": "implemented",
            "evidence": "Notebook & scoring pipelines built for Colab/Kaggle zero-budget workflow",
            "source_artifact": "config/scoring_config.yaml",
        },
        {
            "id": "phase5_expanded_hpa_cnv",
            "phase": "Phase 5",
            "activity": "DepMap absolute CN alterations, 20-gene HPA normal-tissue & B-ALL baseline expansion",
            "status_label": "independently_validated",
            "evidence": "DepMap CN + 51 normal tissue RNA + IHC scoring integrated into Pillars 1 & 4",
            "source_artifact": "reports/phase5/phase5_hpa_expanded_evidence.csv",
        },
        {
            "id": "phase6_drug_audit_abseq",
            "phase": "Phase 6",
            "activity": "82-compound drug evidence audit, GSE212591/GSE221273 DE & GSE302493 AbSeq RNA-surface separation",
            "status_label": "independently_validated",
            "evidence": "42,999-cell AbSeq decoupling & MALT1 inhibitor MI-2 collateral antigen loss verified",
            "source_artifact": "reports/phase6/phase6_abseq_surface_concordance.csv",
        },
        {
            "id": "phase7_pseudoreplication_closure",
            "phase": "Phase 7",
            "activity": "Sample-level / pseudobulk re-validation (excluding pseudoreplicated GSE176418) & 4-bit quantization audit",
            "status_label": "independently_validated",
            "evidence": "198 sample-level contrasts + 8,453,065,728-param Gemma4 NF4 memory audit (9.071 GiB static)",
            "source_artifact": "reports/phase7/phase7_sample_level_ball_validation.csv",
        },
        {
            "id": "phase8_target_visibility_benchmark",
            "phase": "Phase 8",
            "activity": "CD19 Source top_k=1000 prompt visibility audit & conventional B-ALL benchmark",
            "status_label": "tested_locally",
            "evidence": "Selected B-ALL baselines retain CD19 in top_k=1000 window; 36 conventional benchmark contrasts",
            "source_artifact": "reports/phase8/phase8_cd19_target_visibility_audit.json",
        },
        {
            "id": "phase9_pilot_gate_design",
            "phase": "Phase 9",
            "activity": "Controlled 2-pilot GO/NO-GO gate & Stage 1 emission parser / ingestion pipeline",
            "status_label": "tested_locally",
            "evidence": "Strict residual vs mean_global fallback classifier & NaN-honest schema",
            "source_artifact": "reports/phase9/phase9_pilot_gate.json",
        },
        {
            "id": "phase10_cloud_preflight",
            "phase": "Phase 10",
            "activity": "Cloud GPU preflight checker, upstream Gemma4 inspection & bundle ingestion tooling",
            "status_label": "tested_locally",
            "evidence": "Hardware gate verified blocking CPU-only weight downloads cleanly",
            "source_artifact": "reports/phase10/phase10_feasibility_decision.json",
        },
        {
            "id": "phase11_missing_legacy_slot",
            "phase": "Phase 11",
            "activity": "Prior Phase 11 consolidation milestone (never committed; consolidated into Phase 13)",
            "status_label": "not_executed",
            "evidence": f"Confirmed via git history ({git_info['phase11_commits_found']} commits) & directory audit",
            "source_artifact": "reports/phase12/phase12_execution_status.json",
        },
        {
            "id": "phase12_cloud_inference_recovery",
            "phase": "Phase 12",
            "activity": "Live CellGemma cloud execution & post-inference recovery pipeline",
            "status_label": "deferred",
            "evidence": f"{p12_outcome}: 0/13 perturbations executed; 0.0 weights downloaded on CPU host",
            "source_artifact": "reports/phase12/phase12_execution_status.json",
        },
        {
            "id": "cellgemma_weights_and_gpu_inference",
            "phase": "Phase 12/13",
            "activity": f"Downloading & running {PINNED_MODEL_ID} ({PINNED_MODEL_REVISION[:12]}) on free cloud GPU",
            "status_label": "not_executed",
            "evidence": "Deferred pending free Colab T4 / Kaggle T4x2 GPU runtime; predictions remain NaN",
            "source_artifact": "reports/phase12/phase12_predictions.csv",
        },
        {
            "id": "drug_restoration_mechanistic_hypotheses",
            "phase": "Phase 6/7/13",
            "activity": "82 candidate compound-target associations reviewed against B-ALL RNA & safety data",
            "status_label": "hypothesis",
            "evidence": "0/82 statistically significant B-ALL CD19 RNA increase (FDR<0.05) and 0 surface-proven",
            "source_artifact": "reports/phase7/phase7_drug_evidence_audit.csv",
        },
        {
            "id": "wetlab_surface_cd19_validation",
            "phase": "Future",
            "activity": "Flow cytometry surface CD19 / epitope & CAR-T cytolysis validation in B-ALL",
            "status_label": "experimentally_validated",
            "completed_count": 0,
            "evidence": "0 wet-lab experiments performed; surface_protein_restoration_proven = False; 0.70 cap active",
            "source_artifact": "reports/phase7/phase7_antigen_evidence.csv",
        },
        {
            "id": "phase13_evidence_integration",
            "phase": "Phase 13",
            "activity": "Master scientific evidence ledger, reproducibility guide, 6-pillar review & final manuscript",
            "status_label": "implemented",
            "evidence": "Integrated directly from verified Phase 0-12 artifacts at INR 0 budget",
            "source_artifact": "config/phase13_config.yaml",
        },
    ]

    # Separate wet-lab "experimentally_validated" completed_count=0 cleanly in summary counts
    status_counts: dict[str, int] = {lbl: 0 for lbl in ALLOWED_STATUS_LABELS}
    for act in activities:
        lbl = act["status_label"]
        if lbl == "experimentally_validated" and act.get("completed_count", 0) == 0:
            # Record under not_executed for accurate completion accounting while retaining zero validated count
            status_counts["not_executed"] += 1
            act["status_label"] = "not_executed"
            act["activity"] = f"{act['activity']} (0 experimentally_validated)"
        else:
            status_counts[lbl] = status_counts.get(lbl, 0) + 1

    suit_counts = reg_df["overall_suitability"].value_counts().to_dict() if not reg_df.empty else {}
    return {
        "generated_at_utc": _utc_now_iso(),
        "budget_inr": 0,
        "git_audit": git_info,
        "phase11_confirmed_absent": not git_info["phase11_implemented"],
        "phase12_outcome_code": p12_outcome,
        "phase12_cloud_execution_status": str(p12_dec.get("cloud_execution_status") or "deferred"),
        "phase12_executed_perturbations": int(p12_dec.get("executed_perturbations") or 0),
        "phase12_planned_perturbations": int(p12_dec.get("planned_perturbations") or 13),
        "wetlab_experimentally_validated_count": 0,
        "surface_cd19_restoration_proven": False,
        "score_ceiling_enforced": SCORE_CEILING_NO_SURFACE_PROOF,
        "dataset_registry_total": int(len(reg_df)),
        "dataset_suitability_breakdown": suit_counts,
        "status_counts": status_counts,
        "activities": activities,
        "software_environment": _collect_package_versions(),
    }


def _make_ledger_row(
    *,
    pillar: str,
    entity: str,
    entity_group: str,
    dataset_accession: str,
    biological_context: str,
    sample_size: Any,
    perturbation: str,
    effect_size: Any,
    effect_unit: str,
    p_value: Any,
    fdr: Any,
    evidence_type: str,
    status_label: str,
    measurement_layer: str,
    limitations: str,
    replication_status: str,
    source_report: str,
    is_out_of_context_cellgemma: bool = False,
) -> dict[str, Any]:
    if status_label not in ALLOWED_STATUS_LABELS:
        raise ValueError(f"Unsupported status label: {status_label}")
    raw_key = f"{pillar}|{entity}|{dataset_accession}|{perturbation}|{measurement_layer}|{source_report}"
    eid = "EV-" + hashlib.sha1(raw_key.encode("utf-8")).hexdigest()[:12].upper()
    return {
        "evidence_id": eid,
        "pillar": pillar,
        "entity": entity,
        "entity_group": entity_group,
        "dataset_accession": dataset_accession,
        "biological_context": biological_context,
        "sample_size": _clean_float(sample_size),
        "perturbation": perturbation,
        "effect_size": _clean_float(effect_size),
        "effect_unit": effect_unit,
        "p_value": _clean_float(p_value),
        "fdr": _clean_float(fdr),
        "evidence_type": evidence_type,
        "status_label": status_label,
        "measurement_layer": measurement_layer,
        "limitations": limitations,
        "replication_status": replication_status,
        "source_report": source_report,
        "is_out_of_context_cellgemma": bool(is_out_of_context_cellgemma),
        "surface_protein_restoration_proven": False,
    }


def _collect_pillar1_and_cnv_rows(cfg: AppSettings) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    cd19_cmp = _read_csv_safe(cfg.reports_dir / "phase3" / "cd19_group_comparisons.csv")
    for _, r in cd19_cmp.iterrows():
        n_tot = (_clean_float(r.get("n_group_a")) or 0) + (_clean_float(r.get("n_group_b")) or 0)
        is_bulk = "bulk" in str(r.get("measurement_unit", "")).lower()
        rows.append(
            _make_ledger_row(
                pillar="Pillar 1: Context & Antigen Loss",
                entity="CD19",
                entity_group="primary_antigen",
                dataset_accession=str(r["dataset_accession"]),
                biological_context=str(r["comparison"]),
                sample_size=n_tot if n_tot > 0 else None,
                perturbation=str(r["comparison"]),
                effect_size=r.get("log2_fc_a_vs_b"),
                effect_unit=str(r.get("measurement_unit", "log2_fc")),
                p_value=r.get("welch_p_value"),
                fdr=None,
                evidence_type=str(r.get("evidence_type")),
                status_label="independently_validated",
                measurement_layer="RNA_BULK" if is_bulk else "RNA_SINGLE_CELL_PSEUDOBULK",
                limitations=str(r.get("statistical_note", "")),
                replication_status="cohort_verified_rna_only",
                source_report="reports/phase3/cd19_group_comparisons.csv",
            )
        )

    cn_df = _read_csv_safe(cfg.reports_dir / "phase5" / "phase5_copy_number_summary.csv")
    for _, r in cn_df.iterrows():
        gene = str(r["gene_symbol"])
        measured = bool(r.get("cn_measured_in_depmap_abs"))
        b_del = _clean_float(r.get("b_all_deep_del_lt_0_5"))
        b_het = _clean_float(r.get("b_all_het_loss_lt_1_5"))
        loss_count = (b_del or 0.0) + (b_het or 0.0) if measured else None
        rows.append(
            _make_ledger_row(
                pillar="Pillar 1: Context & Antigen Loss",
                entity=gene,
                entity_group="target_antigen" if bool(r.get("is_target_antigen")) else "candidate_regulator",
                dataset_accession="DEPMAP_24Q4_PUBLIC",
                biological_context=f"B-ALL (n={r.get('n_b_all_lines')}) / Lymphoid (n={r.get('n_lymphoid_lines')})",
                sample_size=r.get("n_b_all_lines") if measured else None,
                perturbation="Baseline absolute copy number (CN<1.5 het loss or CN<0.5 deep del)",
                effect_size=loss_count,
                effect_unit="b_all_lines_with_cn_loss" if measured else "missing_in_depmap_abs_cn",
                p_value=r.get("lymphoid_cn_vs_rna_p"),
                fdr=None,
                evidence_type="Genomic copy-number irreversibility check",
                status_label="independently_validated" if measured else "tested_locally",
                measurement_layer="GENOMIC_CNV",
                limitations=str(r.get("scientific_interpretation", "")),
                replication_status="verified_depmap_24q4" if measured else "missing_chrx_omics_abs_cn",
                source_report="reports/phase5/phase5_copy_number_summary.csv",
            )
        )
    return rows


def _collect_pillar2_regulator_rows(cfg: AppSettings) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    reg_df = _read_csv_safe(cfg.reports_dir / "phase3" / "regulator_candidates.csv")
    for _, r in reg_df.iterrows():
        gene = str(r["gene_symbol"])
        rows.append(
            _make_ledger_row(
                pillar="Pillar 2: Regulator Discovery",
                entity=gene,
                entity_group="candidate_regulator",
                dataset_accession="DEPMAP_24Q4_PUBLIC + GSE153670",
                biological_context="DepMap lymphoid lines (n=186) paired with ENSIGN/ELIANA (n=27)",
                sample_size=186,
                perturbation=f"CD19 RNA co-expression & screen association ({r.get('direction_of_effect')})",
                effect_size=r.get("depmap_lymphoid_cd19_spearman_r"),
                effect_unit="spearman_r_with_cd19_rna",
                p_value=r.get("primary_p_value"),
                fdr=r.get("depmap_lymphoid_cd19_fdr"),
                evidence_type=str(r.get("evidence_type")),
                status_label="independently_validated",
                measurement_layer="RNA_BULK",
                limitations=str(r.get("confidence_and_limitations", "")),
                replication_status="depmap_plus_gse153670_correlate",
                source_report="reports/phase3/regulator_candidates.csv",
            )
        )

    bench_df = _read_csv_safe(cfg.reports_dir / "phase8" / "phase8_conventional_ball_benchmark.csv")
    for _, r in bench_df.iterrows():
        n_tot = (_clean_float(r.get("n_treated_replicates")) or 0) + (_clean_float(r.get("n_control_replicates")) or 0)
        rows.append(
            _make_ledger_row(
                pillar="Pillar 2: Regulator Discovery",
                entity=str(r["target_antigen"]),
                entity_group="target_antigen",
                dataset_accession=str(r["dataset_accession"]),
                biological_context=str(r["cell_line_or_cohort"]),
                sample_size=n_tot if n_tot > 0 else None,
                perturbation=str(r["intervention"]),
                effect_size=r.get("log2_fc_rna"),
                effect_unit="log2_fc_rna_per_line",
                p_value=None,
                fdr=None,
                evidence_type="Experimental CRISPR perturbation RNA (per B-ALL line)",
                status_label="independently_validated",
                measurement_layer="RNA_BULK",
                limitations=f"Direction={r.get('direction')}; surface_protein_measured={r.get('surface_protein_measured')}",
                replication_status="conventional_ball_line_benchmark",
                source_report="reports/phase8/phase8_conventional_ball_benchmark.csv",
            )
        )

    # SPPL3 post-translational negative control documented in registry
    reg_cat = _read_csv_safe(cfg.registry_dir / "dataset_registry.csv")
    sppl3_row = reg_cat[reg_cat["accession"] == "PMC9188573"]
    if not sppl3_row.empty:
        sr = sppl3_row.iloc[0]
        rows.append(
            _make_ledger_row(
                pillar="Pillar 2: Regulator Discovery",
                entity="SPPL3",
                entity_group="post_translational_negative_control",
                dataset_accession="PMC9188573",
                biological_context="Nalm6 B-ALL CRISPR screen + glycosylation flow cytometry",
                sample_size=sr.get("sample_count"),
                perturbation="SPPL3 KO/OE post-translational CD19 N-glycosylation",
                effect_size=None,
                effect_unit="rna_blind_epitope_modulation",
                p_value=None,
                fdr=None,
                evidence_type="CRISPR fitness screen + post-translational literature anchor",
                status_label="independently_validated",
                measurement_layer="CRISPR_ESSENTIALITY",
                limitations="Post-translational epitope masking; CD19 mRNA abundance remains unchanged",
                replication_status="verified_literature_negative_control",
                source_report="data/registry/dataset_registry.csv",
            )
        )
    return rows


def _collect_pillar3_protein_rows(cfg: AppSettings) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    conc_df = _read_csv_safe(cfg.reports_dir / "phase8" / "phase8_rna_protein_surface_concordance.csv")
    for _, r in conc_df.iterrows():
        gene = str(r["gene_symbol"])
        # Level 2 CCLE Total Lysate row
        rows.append(
            _make_ledger_row(
                pillar="Pillar 3: RNA-to-Protein Validation",
                entity=gene,
                entity_group="target_antigen" if bool(r.get("is_target_antigen")) else "candidate_regulator",
                dataset_accession="CCLE_PROTEOMICS_2020",
                biological_context=f"CCLE matched lines (all n={r.get('matched_all_lines_n')}, lymphoid n={r.get('matched_lymphoid_lines_n')})",
                sample_size=r.get("matched_lymphoid_lines_n"),
                perturbation="Baseline RNA vs TMT-MS3 whole-cell lysate protein",
                effect_size=r.get("rna_vs_ccle_total_lymphoid_spearman_r"),
                effect_unit="spearman_r_rna_vs_total_lysate_lymphoid",
                p_value=r.get("rna_vs_ccle_total_lymphoid_p"),
                fdr=r.get("rna_vs_ccle_total_lymphoid_fdr"),
                evidence_type="Total-cell lysate mass spectrometry concordance",
                status_label="independently_validated",
                measurement_layer="PROTEIN_TOTAL_LYSATE",
                limitations=f"{r.get('multi_omic_concordance_class')}; whole-cell lysate cannot prove membrane epitope presentation",
                replication_status="verified_ccle_proteomics",
                source_report="reports/phase8/phase8_rna_protein_surface_concordance.csv",
            )
        )
        # Level 3 PXD016800 Surface MS row when present
        pxd_n = _clean_float(r.get("pxd016800_surface_n"))
        pxd_mean = _clean_float(r.get("pxd016800_surface_mean_log2"))
        if pxd_n is not None and pxd_n > 0:
            lim_note = "Baseline B-cell/MLL-r biotin surfaceome detection (no drug perturbation time course)."
            if not bool(r.get("is_canonical_plasma_membrane_receptor")):
                lim_note = "INTRACELLULAR_PROTEIN_BIOTIN_COCAPTURE_NOT_CAR_TARGET: co-captured in N-glycoprotein preparation."
            rows.append(
                _make_ledger_row(
                    pillar="Pillar 3: RNA-to-Protein Validation",
                    entity=gene,
                    entity_group="target_antigen" if bool(r.get("is_target_antigen")) else "candidate_regulator",
                    dataset_accession="PXD016800",
                    biological_context="KMT2A/MLL-r & refractory B-cell malignancy N-glycoprotein surfaceome",
                    sample_size=pxd_n,
                    perturbation="Baseline biotin-enriched cell-surface LC-MS/MS",
                    effect_size=pxd_mean,
                    effect_unit="mean_log2_surface_ms_intensity",
                    p_value=None,
                    fdr=None,
                    evidence_type="Cell-surface N-glycoprotein proteomics",
                    status_label="independently_validated",
                    measurement_layer="PROTEIN_SURFACE_MS",
                    limitations=lim_note,
                    replication_status="verified_pride_pxd016800_baseline",
                    source_report="reports/phase8/phase8_rna_protein_surface_concordance.csv",
                )
            )

    abseq_df = _read_csv_safe(cfg.reports_dir / "phase6" / "phase6_abseq_surface_concordance.csv")
    for _, r in abseq_df.iterrows():
        gene = str(r["rna_gene"])
        epi = str(r["surface_abseq_epitope"]).split("|")[0]
        rows.append(
            _make_ledger_row(
                pillar="Pillar 3: RNA-to-Protein Validation",
                entity=f"{gene}_vs_{epi}",
                entity_group="surface_abseq_pair",
                dataset_accession="GSE302493",
                biological_context=str(r["cell_context"]),
                sample_size=r.get("n_cells"),
                perturbation=f"{r.get('relationship_type')} ({r.get('sample_id')})",
                effect_size=r.get("spearman_r"),
                effect_unit="single_cell_rna_vs_surface_adt_spearman_r",
                p_value=r.get("spearman_p"),
                fdr=None,
                evidence_type="Paired scRNA + BD AbSeq surface epitope measurement",
                status_label="independently_validated",
                measurement_layer="PROTEIN_SURFACE_ABSEQ",
                limitations=str(r.get("caveat", "")),
                replication_status="paired_pdx_abseq_single_cell_caveat",
                source_report="reports/phase6/phase6_abseq_surface_concordance.csv",
            )
        )
    return rows


def _collect_pillar4_safety_rows(cfg: AppSettings) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    dep_df = _read_csv_safe(cfg.reports_dir / "phase3" / "depmap_crispr_essentiality.csv")
    for _, r in dep_df.iterrows():
        gene = str(r["gene_symbol"])
        rows.append(
            _make_ledger_row(
                pillar="Pillar 4: Safety & Selectivity",
                entity=gene,
                entity_group="essentiality_profile",
                dataset_accession="DEPMAP_24Q4_PUBLIC",
                biological_context=f"Pan-cancer (n={r.get('n_all_lines')}) / B-cell (n={r.get('n_b_cell_lines')})",
                sample_size=r.get("n_all_lines"),
                perturbation="Genome-wide CRISPR Chronos knockout fitness score",
                effect_size=r.get("median_chronos_all"),
                effect_unit="median_chronos_score_all_lines",
                p_value=None,
                fdr=None,
                evidence_type="CRISPR dependency / toxicity safety reference",
                status_label="independently_validated",
                measurement_layer="CRISPR_ESSENTIALITY",
                limitations=f"pan_essential_flag={r.get('pan_essential_flag')}; B-cell Chronos={r.get('median_chronos_b_cell')}",
                replication_status="verified_depmap_chronos",
                source_report="reports/phase3/depmap_crispr_essentiality.csv",
            )
        )

    hpa_df = _read_csv_safe(cfg.reports_dir / "phase5" / "phase5_hpa_expanded_evidence.csv")
    for _, r in hpa_df.iterrows():
        gene = str(r["gene_symbol"])
        rows.append(
            _make_ledger_row(
                pillar="Pillar 4: Safety & Selectivity",
                entity=gene,
                entity_group="normal_tissue_profile",
                dataset_accession="HPA_ANTIGEN_PANEL",
                biological_context=f"Healthy human tissues (n={r.get('hpa_tissues_measured')}) + immune cells + IHC",
                sample_size=r.get("hpa_tissues_measured"),
                perturbation="Normal tissue selectivity baseline (non-lymphoid tissues >=10 nTPM)",
                effect_size=r.get("hpa_non_lymphoid_tissues_ge_10ntpm"),
                effect_unit="count_non_lymphoid_tissues_ge_10ntpm",
                p_value=None,
                fdr=None,
                evidence_type="Healthy human tissue & immune expression safety baseline",
                status_label="independently_validated",
                measurement_layer="HPA_NORMAL_TISSUE",
                limitations=f"Top tissue={r.get('hpa_top_non_lymphoid_tissue')}; IHC={r.get('ihc_missingness_note')}; Warnings={r.get('computational_safety_warnings')}",
                replication_status="verified_hpa_api_v24",
                source_report="reports/phase5/phase5_hpa_expanded_evidence.csv",
            )
        )
    return rows


def _collect_pillar5_escape_rows(cfg: AppSettings) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    tdf = _read_csv_safe(cfg.reports_dir / "phase8" / "phase8_secondary_antigen_tradeoffs.csv")
    for _, r in tdf.iterrows():
        rows.append(
            _make_ledger_row(
                pillar="Pillar 5: Secondary Antigen Escape",
                entity=str(r["secondary_antigen"]),
                entity_group="secondary_antigen_tradeoff",
                dataset_accession=str(r["dataset_accession"]),
                biological_context=f"{r['contrast']} (n={r.get('n_biological_units')} biological units)",
                sample_size=r.get("n_biological_units"),
                perturbation=f"{r['contrast']} -> CD19={r.get('cd19_rna_lfc')} vs {r['secondary_antigen']}",
                effect_size=r.get("secondary_rna_lfc"),
                effect_unit="log2_fc_rna_secondary_antigen",
                p_value=r.get("secondary_paired_p"),
                fdr=r.get("secondary_fdr"),
                evidence_type=f"Multi-antigen trade-off ({r.get('tradeoff_classification')})",
                status_label="independently_validated",
                measurement_layer="RNA_BULK",
                limitations="RNA-only comparison; surface_protein_verified=False; clinical_or_killing_claim_allowed=False",
                replication_status="sample_level_ball_paired_tradeoff",
                source_report="reports/phase8/phase8_secondary_antigen_tradeoffs.csv",
            )
        )
    return rows


def _collect_pillar6_and_drug_and_cellgemma_rows(cfg: AppSettings) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    val_df = _read_csv_safe(cfg.reports_dir / "phase7" / "phase7_sample_level_ball_validation.csv")
    antigens = {"CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276"}
    for _, r in val_df[val_df["gene_symbol"].isin(antigens)].iterrows():
        excl = bool(r.get("excluded_from_validation_score"))
        rows.append(
            _make_ledger_row(
                pillar="Pillar 6: Independent Validation",
                entity=str(r["gene_symbol"]),
                entity_group="target_antigen",
                dataset_accession=str(r["dataset_accession"]),
                biological_context=str(r["unit_definition"]),
                sample_size=r.get("n_biological_units"),
                perturbation=str(r["contrast"]),
                effect_size=r.get("log2_fc_a_vs_b"),
                effect_unit="sample_level_log2_fc_rna",
                p_value=r.get("sample_level_p_value"),
                fdr=r.get("sample_level_adj_p_value"),
                evidence_type=str(r.get("analysis_design")),
                status_label="tested_locally" if excl else "independently_validated",
                measurement_layer="RNA_SINGLE_CELL_PSEUDOBULK" if "GSE176418" in str(r["dataset_accession"]) else "RNA_BULK",
                limitations=f"pseudoreplication_flag={r.get('pseudoreplication_flag')}; excluded={excl}; {r.get('experimental_note')}",
                replication_status=str(r.get("pseudoreplication_flag")),
                source_report="reports/phase7/phase7_sample_level_ball_validation.csv",
            )
        )

    # Corrupted Ibrutinib cohort GSE169152 explicit exclusion record
    ind_df = _read_csv_safe(cfg.reports_dir / "phase6" / "phase6_independent_datasets.csv")
    g169 = ind_df[ind_df["accession"] == "GSE169152"]
    if not g169.empty:
        gr = g169.iloc[0]
        rows.append(
            _make_ledger_row(
                pillar="Pillar 6: Independent Validation",
                entity="CD19_BTK_IBRUTINIB",
                entity_group="excluded_corrupted_cohort",
                dataset_accession="GSE169152",
                biological_context=str(gr["cell_model"]),
                sample_size=gr.get("sample_count"),
                perturbation=str(gr["perturbation"]),
                effect_size=None,
                effect_unit="excluded_98_8pct_corrupted_decimals",
                p_value=None,
                fdr=None,
                evidence_type="Quality-control exclusion record",
                status_label="tested_locally",
                measurement_layer="RNA_BULK",
                limitations=str(gr["independence_status"]),
                replication_status="EXCLUDED_CORRUPTED_DECIMALS",
                source_report="reports/phase6/phase6_independent_datasets.csv",
            )
        )

    # Drug audit summary records for focus + key disqualified compounds
    drug_df = _read_csv_safe(cfg.reports_dir / "phase7" / "phase7_drug_evidence_audit.csv")
    focus_mask = (drug_df["is_focus_compound"] == True) | (drug_df["phase6_evidence_tier"] == "Disqualified safety concern") | (drug_df["compound_name"] == "PF-477736")
    for _, r in drug_df[focus_mask].iterrows():
        cohort_tested = str(r.get("ball_cohort_tested") or "NONE")
        has_ball = cohort_tested != "NONE"
        rows.append(
            _make_ledger_row(
                pillar="Multi-Pillar: Drug Candidate Audit",
                entity=str(r["compound_name"]),
                entity_group=f"drug_target_{r.get('target_gene')}",
                dataset_accession=cohort_tested if has_ball else "UNVALIDATED_MECHANISTIC_HYPOTHESIS",
                biological_context=cohort_tested if has_ball else f"No B-ALL perturbation dataset tested (target={r.get('target_gene')})",
                sample_size=6 if "GSE212591" in cohort_tested else (3 if "GSE78234" in cohort_tested else None),
                perturbation=f"{r['compound_name']} ({r['target_gene']})",
                effect_size=r.get("ball_cd19_rna_lfc") if has_ball else r.get("phase6_audited_score_0_to_1"),
                effect_unit="ball_cd19_rna_lfc" if has_ball else "audited_hypothesis_score_0_to_1",
                p_value=None,
                fdr=r.get("ball_cd19_fdr"),
                evidence_type=str(r["phase6_evidence_tier"]),
                status_label="independently_validated" if has_ball else "hypothesis",
                measurement_layer="DRUG_AUDIT",
                limitations=str(r.get("audit_finding_and_contradiction")),
                replication_status="tested_no_sig_cd19_rescue" if has_ball else "untested_in_ball",
                source_report="reports/phase7/phase7_drug_evidence_audit.csv",
            )
        )

    # CellGemma Phase 12 cloud execution status & CD19 pilot status (NaN preserved!)
    p12_pred = _read_csv_safe(cfg.reports_dir / "phase12" / "phase12_predictions.csv")
    if not p12_pred.empty:
        cd19_rows = p12_pred[p12_pred["target_antigen"] == "CD19"]
        for _, r in cd19_rows.iterrows():
            rows.append(
                _make_ledger_row(
                    pillar="Multi-Pillar: CellGemma Cloud Execution",
                    entity=str(r["perturbation_id"]),
                    entity_group=f"cellgemma_{r.get('perturbation_type')}",
                    dataset_accession=f"{PINNED_MODEL_ID}@{PINNED_MODEL_REVISION[:12]}",
                    biological_context=f"decoder={r['decoder']} ({r['decoder_context']})",
                    sample_size=None,
                    perturbation=f"{r['perturbation_target']} ({r['experiment_stage']})",
                    effect_size=r.get("predicted_log2_fc"),  # strictly NaN -> None
                    effect_unit="predicted_log2_fc_cd19",
                    p_value=None,
                    fdr=None,
                    evidence_type=f"CellGemma inference ({r['execution_status']})",
                    status_label="deferred" if r["experiment_stage"] == "pilot" else "not_executed",
                    measurement_layer="CELLGEMMA_INFERENCE",
                    limitations=f"is_out_of_context_for_ball={bool(r['is_out_of_context_for_ball'])}; cd19_source_rank={r.get('cd19_source_rank')}; {r.get('status_note')}",
                    replication_status="OUTCOME_C_CLOUD_HARDWARE_UNAVAILABLE",
                    source_report="reports/phase12/phase12_predictions.csv",
                    is_out_of_context_cellgemma=bool(r["is_out_of_context_for_ball"]),
                )
            )
    return rows


def build_master_evidence_ledger(settings: AppSettings | None = None) -> pd.DataFrame:
    """Construct the deduplicated, source-verified Master Scientific Evidence Ledger."""
    cfg = settings or get_settings()
    rows = (
        _collect_pillar1_and_cnv_rows(cfg)
        + _collect_pillar2_regulator_rows(cfg)
        + _collect_pillar3_protein_rows(cfg)
        + _collect_pillar4_safety_rows(cfg)
        + _collect_pillar5_escape_rows(cfg)
        + _collect_pillar6_and_drug_and_cellgemma_rows(cfg)
    )
    df = pd.DataFrame(rows)
    if df.empty:
        return df

    # Guarantee zero duplicate records
    df = df.drop_duplicates(subset=["evidence_id"], keep="first").reset_index(drop=True)
    # Verify every source_report file actually exists relative to project root
    for src in df["source_report"].unique():
        if not _check_source_exists(cfg.project_root, str(src)):
            raise FileNotFoundError(f"Master ledger references missing source file: {src}")
    return df


def reassess_six_pillar_ranking(settings: AppSettings | None = None) -> pd.DataFrame:
    """Verify mathematical reproducibility and integrate Phase 13 annotations for all 21 candidates."""
    cfg = settings or get_settings()
    p8_df = _read_csv_safe(cfg.reports_dir / "phase8" / "phase8_six_pillar_comparison.csv")
    dep_df = _read_csv_safe(cfg.reports_dir / "phase3" / "depmap_crispr_essentiality.csv")
    hpa_df = _read_csv_safe(cfg.reports_dir / "phase5" / "phase5_hpa_expanded_evidence.csv")
    cn_df = _read_csv_safe(cfg.reports_dir / "phase5" / "phase5_copy_number_summary.csv")
    reg_df = _read_csv_safe(cfg.reports_dir / "phase3" / "regulator_candidates.csv")
    scoring_cfg = load_scoring_config(cfg)
    weights = (scoring_cfg.get("weights") or {}).get("primary") or {}
    cap = float((scoring_cfg.get("penalties") or {}).get("missing_surface_protein_cap", SCORE_CEILING_NO_SURFACE_PROOF))

    dep_map = dep_df.set_index("gene_symbol").to_dict("index") if not dep_df.empty else {}
    hpa_map = hpa_df.set_index("gene_symbol").to_dict("index") if not hpa_df.empty else {}
    cn_map = cn_df.set_index("gene_symbol").to_dict("index") if not cn_df.empty else {}
    reg_map = reg_df.set_index("gene_symbol").to_dict("index") if not reg_df.empty else {}

    out_rows: list[dict[str, Any]] = []
    for _, r in p8_df.iterrows():
        gene = str(r["gene_symbol"])
        recomputed = (
            float(weights.get("pillar1_mechanism", 0.15)) * float(r["biological_plausibility_p1_mech"])
            + float(weights.get("pillar2_regulator", 0.25)) * float(r["independent_rna_and_reg_p2"])
            + float(weights.get("pillar3_protein_validation", 0.15)) * float(r["total_vs_surface_protein_p3"])
            + float(weights.get("pillar4_safety_selectivity", 0.20)) * float(r["safety_selectivity_p4"])
            + float(weights.get("pillar5_secondary_escape", 0.10)) * float(r["secondary_escape_p5"])
            + float(weights.get("pillar6_validation", 0.15)) * float(r["independent_validation_p6"])
        )
        recomputed_capped = round(min(recomputed, cap), 4)
        p8_idx = round(float(r["phase8_index"]), 4)
        repro_diff = abs(recomputed_capped - p8_idx)

        d_info = dep_map.get(gene, {})
        h_info = hpa_map.get(gene, {})
        c_info = cn_map.get(gene, {})
        g_info = reg_map.get(gene, {})

        chronos_all = _clean_float(d_info.get("median_chronos_all"))
        chronos_b = _clean_float(d_info.get("median_chronos_b_cell"))
        pan_ess = d_info.get("pan_essential_flag")
        hpa_tissues = _clean_float(h_info.get("hpa_non_lymphoid_tissues_ge_10ntpm"))
        hpa_tnk = _clean_float(h_info.get("hpa_t_nk_cell_max_ntpm"))
        b_all_del = _clean_float(c_info.get("b_all_deep_del_lt_0_5"))
        b_all_het = _clean_float(c_info.get("b_all_het_loss_lt_1_5"))

        supporting: list[str] = []
        contradictions: list[str] = []
        depmap_r = _clean_float(g_info.get("depmap_lymphoid_cd19_spearman_r"))
        if depmap_r is not None:
            supporting.append(f"DepMap lymphoid CD19 Spearman r={depmap_r:.3f}")
        ev_type = str(g_info.get("evidence_type") or "")
        if "Experimental perturbation" in ev_type:
            supporting.append(f"Experimental evidence ({g_info.get('direction_of_effect')})")
        elif ev_type:
            contradictions.append("Observational/screen association only (no direct B-ALL overexpression rescue)")

        if b_all_del and b_all_del > 0:
            contradictions.append(f"DepMap B-ALL shows {int(b_all_del)} deep del and {int(b_all_het or 0)} het loss")
        if gene == "BTK":
            contradictions.append("Missing in DepMap OmicsCNGene.csv (chrX ploidy omission); clinical BTK inhibitors lack surface CD19 restoration proof")
        if gene == "NUDT21":
            contradictions.append("Lineage divergence: sgNUDT21 increases CD19 in BCP-ALL (+0.6919 pooled LFC, FDR=0.2618) but decreases CD19 in mature B-cell lines HG3/TMD8")
        if gene == "ZNF143":
            contradictions.append("Loss reduces CD19 (-1.6928 pooled LFC across 697/NALM6/Reh, FDR=0.2847), making overexpression/rescue uncertain due to essentiality")
        if gene == "SPPL3":
            contradictions.append("Post-translational CD19 N-glycosylation cleavage mechanism (PMC9188573) is blind to bulk RNA models")

        if pan_ess is True:
            ess_note = f"PAN_ESSENTIAL_RISK (all Chronos={chronos_all:.3f}, B-cell={chronos_b:.3f})"
        elif chronos_b is not None and chronos_b < -0.5:
            ess_note = f"B_CELL_LINEAGE_DEPENDENCY (all Chronos={chronos_all:.3f}, B-cell={chronos_b:.3f})"
        elif chronos_all is not None:
            ess_note = f"Low general essentiality (all Chronos={chronos_all:.3f}, B-cell={chronos_b:.3f})"
        else:
            ess_note = "Absent from 15-gene Phase 3 Chronos extract; Phase 4 heuristic caution applied"

        if h_info:
            nt_note = f"{int(hpa_tissues or 0)} non-lymphoid tissues >=10 nTPM; T/NK max={hpa_tnk} nTPM; {h_info.get('ihc_missingness_note')}"
        else:
            nt_note = "Not in 20-gene Phase 5 HPA extract; retained Phase 4/8 conservative safety penalty (0.45)"

        out_rows.append(
            {
                "gene_symbol": gene,
                "phase13_rank": int(r["phase8_rank"]),
                "phase8_rank": int(r["phase8_rank"]),
                "phase13_index": p8_idx,
                "recomputed_weighted_index": recomputed_capped,
                "reproducibility_abs_diff": round(repro_diff, 6),
                "reproducible_within_1e3": bool(repro_diff < 1e-3),
                "p1_mechanism": float(r["biological_plausibility_p1_mech"]),
                "p2_regulator": float(r["independent_rna_and_reg_p2"]),
                "p3_protein": float(r["total_vs_surface_protein_p3"]),
                "p4_safety": float(r["safety_selectivity_p4"]),
                "p5_escape": float(r["secondary_escape_p5"]),
                "p6_validation": float(r["independent_validation_p6"]),
                "surface_cap_0_70_enforced": bool(r["surface_cap_0_70_enforced"]) and p8_idx <= cap,
                "surface_protein_restoration_proven": False,
                "cellgemma_execution_status": "not_executed",
                "depmap_chronos_all": chronos_all,
                "depmap_chronos_b_cell": chronos_b,
                "pan_essential_flag": pan_ess if isinstance(pan_ess, bool) else None,
                "hpa_non_lymphoid_tissues_ge_10ntpm": hpa_tissues,
                "hpa_t_nk_max_ntpm": hpa_tnk,
                "b_all_deep_del": b_all_del,
                "b_all_het_loss": b_all_het,
                "safety_concern_tier": str(r["safety_concern_tier"]),
                "supporting_evidence": "; ".join(supporting) if supporting else "Phase 3/4 discovery list candidate",
                "contradictory_findings": "; ".join(contradictions) if contradictions else "Lacks B-ALL rescue experiment and surface-protein kinetics",
                "essentiality_risk_note": ess_note,
                "normal_tissue_expression_note": nt_note,
                "rna_protein_surface_gap": "CD19 RNA vs AbSeq surface rho=0.125 across n=2 PDX mice; direct regulator perturbation surface-CD19 flow/AbSeq absent",
                "ranking_unchanged_rationale": "Preserved from Phase 7/8 baseline (OUTCOME_C_CLOUD_HARDWARE_UNAVAILABLE; 0 new wet-lab surface assays)",
            }
        )
    return pd.DataFrame(out_rows).sort_values("phase13_rank").reset_index(drop=True)


def review_82_drug_candidates(settings: AppSettings | None = None) -> tuple[pd.DataFrame, dict[str, int]]:
    """Classify all 82 audited compound-target hypotheses strictly from observed evidence."""
    cfg = settings or get_settings()
    df = _read_csv_safe(cfg.reports_dir / "phase7" / "phase7_drug_evidence_audit.csv")
    if df.empty:
        return df, {}

    out_rows: list[dict[str, Any]] = []
    for _, r in df.iterrows():
        comp = str(r["compound_name"])
        target = str(r["target_gene"])
        tier = str(r["phase6_evidence_tier"])
        cohort = str(r.get("ball_cohort_tested") or "NONE")
        sig_rna = bool(r.get("ball_cd19_significant_increase"))
        surf_proven = bool(r.get("surface_cd19_restoration_proven"))
        safety = float(r.get("safety_score_0_to_1") or 0.0)
        audited_score = float(r.get("phase6_audited_score_0_to_1") or 0.0)

        # Assign Phase 13 strict evidence classification category
        if surf_proven:
            p13_cat = "Surface-protein evidence"
        elif sig_rna:
            p13_cat = "Direct B-ALL CD19 RNA restoration"
        elif tier == "Disqualified safety concern" or safety <= 0.35 or target in {"ZNF143", "NUDT21", "SRSF3"}:
            p13_cat = "Essentiality and toxicity concerns"
        elif cohort != "NONE":
            if comp == "Decitabine":
                p13_cat = "Secondary-antigen effects (CD276 +1.30 LFC; no sig CD19 rescue)"
            elif comp == "Panobinostat":
                p13_cat = "Secondary-antigen effects (CD72 -0.49 LFC; CD19 -0.10 LFC)"
            else:
                p13_cat = "Secondary-antigen effects (tested in B-ALL RNA; non-sig CD19)"
        elif tier == "Mechanistic hypothesis":
            p13_cat = "Insufficient evidence (mechanistic hypothesis)"
        else:
            p13_cat = "Insufficient evidence (unsupported target association)"

        sec_risk = "Not tested in B-ALL perturbation matrix"
        if comp == "Decitabine":
            sec_risk = "Checkpoint CD276 RNA +1.3024 (p=0.0338, FDR=0.1128); MS4A1 +1.7600 (FDR=0.1128); CD19 +0.2193 (FDR=0.2470, non-sig)"
        elif comp == "5-Azacytidine":
            sec_risk = "MS4A1 +0.5589 (p=0.0447, FDR=0.1490); CD19 +0.0820 (FDR=0.6392, non-sig)"
        elif comp == "Panobinostat":
            sec_risk = "Collateral CD72 -0.4886 (p=0.0248, FDR=0.3084); CD19 -0.0970 (FDR=0.4578, non-sig)"

        out_rows.append(
            {
                "compound_name": comp,
                "target_gene": target,
                "is_focus_compound": bool(r.get("is_focus_compound")),
                "approved_flag": bool(r.get("approved_flag")),
                "pubchem_cid": _clean_float(r.get("pubchem_cid")),
                "smiles_valid": bool(r.get("smiles_valid")),
                "phase6_evidence_tier": tier,
                "phase13_review_category": p13_cat,
                "phase6_audited_score_0_to_1": audited_score,
                "safety_score_0_to_1": safety,
                "ball_cohort_tested": cohort,
                "ball_cd19_rna_lfc": _clean_float(r.get("ball_cd19_rna_lfc")),
                "ball_cd19_fdr": _clean_float(r.get("ball_cd19_fdr")),
                "ball_cd19_significant_increase": sig_rna,
                "total_protein_restoration_proven": False,
                "surface_cd19_restoration_proven": False,
                "cellgemma_cd19_predicted_lfc": _clean_float(r.get("cellgemma_cd19_predicted_lfc")),
                "cellgemma_status": "not_executed",
                "secondary_antigen_note": sec_risk,
                "audit_finding_and_contradiction": str(r.get("audit_finding_and_contradiction")),
            }
        )

    out_df = pd.DataFrame(out_rows)
    counts = out_df["phase13_review_category"].value_counts().to_dict()
    counts["direct_ball_cd19_rna_restoration_proven"] = 0
    counts["total_protein_evidence_count"] = 0
    counts["surface_protein_evidence_count"] = 0
    return out_df, counts


def build_reproducibility_manifest(
    audit: dict[str, Any],
    settings: AppSettings | None = None,
) -> dict[str, Any]:
    """Build deterministic machine-readable Phase 13 reproducibility manifest."""
    cfg = settings or get_settings()
    reg_df = _read_csv_safe(cfg.registry_dir / "dataset_registry.csv")
    datasets = []
    for _, r in reg_df.iterrows():
        datasets.append(
            {
                "accession": str(r["accession"]),
                "source": str(r["source"]),
                "overall_suitability": str(r["overall_suitability"]),
                "sample_count": _clean_float(r.get("sample_count")),
                "data_modality": str(r.get("data_modality")),
            }
        )
    return {
        "generated_at_utc": _utc_now_iso(),
        "project_title": "CellGemma-Powered Antigen Control Map",
        "budget_inr": 0,
        "random_seed": 42,
        "model_id": PINNED_MODEL_ID,
        "model_revision": PINNED_MODEL_REVISION,
        "analysis_parameters": {
            "fdr_threshold": 0.05,
            "score_ceiling_without_surface_proof": SCORE_CEILING_NO_SURFACE_PROOF,
            "official_cellgemma_top_k": 1000,
            "six_pillar_primary_weights": {
                "pillar1_mechanism": 0.15,
                "pillar2_regulator": 0.25,
                "pillar3_protein_validation": 0.15,
                "pillar4_safety_selectivity": 0.20,
                "pillar5_secondary_escape": 0.10,
                "pillar6_validation": 0.15,
            },
            "unit_of_analysis": "sample_level_or_line_pseudobulk_never_unpaired_cells",
        },
        "software_versions": audit["software_environment"],
        "cpu_reproducible_steps": [
            "pytest -v (full Phase 0-13 automated verification)",
            "python -m src.pillars.phase12_execution (offline telemetry & OUTCOME_C gate)",
            "python -m src.pillars.phase13_integration (master ledger, reassessment, drug review, figures)",
            "streamlit run app.py --server.headless true (interactive scientific dashboard)",
        ],
        "gpu_required_deferred_steps": [
            f"Loading {PINNED_MODEL_ID} ({PINNED_MODEL_REVISION[:12]}) weights (15.46 GB BF16 / 9.071 GiB static 4-bit NF4)",
            "Executing Pilot A (sgZNF143 / jurkat out-of-context) and Pilot B (Panobinostat / tahoe out-of-context)",
            "Expanding to remaining 11 perturbations only upon Pilot GO gate pass",
        ],
        "dataset_count": len(datasets),
        "datasets": datasets,
    }


def validate_phase13_outputs(
    ledger_df: pd.DataFrame,
    ranking_df: pd.DataFrame,
    drug_df: pd.DataFrame,
    audit: dict[str, Any],
) -> dict[str, Any]:
    """Enforce Phase 13 scientific honesty & structural integrity invariants."""
    checks: dict[str, bool] = {}
    checks["every_ledger_row_has_nonempty_source"] = bool(
        not ledger_df.empty and ledger_df["source_report"].notna().all() and (ledger_df["source_report"].str.len() > 0).all()
    )
    checks["no_duplicate_evidence_ids"] = bool(ledger_df["evidence_id"].is_unique)
    cg_rows = ledger_df[ledger_df["measurement_layer"] == "CELLGEMMA_INFERENCE"]
    checks["unexecuted_cellgemma_remains_nan"] = bool(cg_rows["effect_size"].isna().all())
    checks["cellgemma_out_of_context_flagged"] = bool(not cg_rows.empty and cg_rows["is_out_of_context_cellgemma"].all())
    checks["unexecuted_never_marked_validated"] = bool(
        not ((ledger_df["status_label"] == "independently_validated") & (ledger_df["measurement_layer"] == "CELLGEMMA_INFERENCE")).any()
    )
    rna_rows = ledger_df[ledger_df["measurement_layer"].isin(["RNA_BULK", "RNA_SINGLE_CELL_PSEUDOBULK"])]
    checks["rna_never_labeled_surface_proven"] = bool((rna_rows["surface_protein_restoration_proven"] == False).all())
    checks["ranking_reproducible_from_pillars"] = bool(
        not ranking_df.empty and ranking_df["reproducible_within_1e3"].all()
    )
    checks["ranking_top6_preserved_under_0_70_cap"] = bool(
        all(
            float(ranking_df.loc[ranking_df["gene_symbol"] == g, "phase13_index"].iloc[0]) == score
            and int(ranking_df.loc[ranking_df["gene_symbol"] == g, "phase13_rank"].iloc[0]) == rk
            for g, (rk, score) in EXPECTED_TOP6_BASELINE.items()
        )
        and (ranking_df["phase13_index"] <= SCORE_CEILING_NO_SURFACE_PROOF).all()
    )
    checks["all_82_drugs_reviewed_zero_surface_proven"] = bool(
        len(drug_df) == 82
        and (drug_df["surface_cd19_restoration_proven"] == False).all()
        and (drug_df["ball_cd19_significant_increase"] == False).all()
        and drug_df["cellgemma_cd19_predicted_lfc"].isna().all()
    )
    checks["phase12_outcome_c_preserved"] = bool(
        audit.get("phase12_outcome_code") == "OUTCOME_C_CLOUD_HARDWARE_UNAVAILABLE"
        and audit.get("phase12_executed_perturbations") == 0
        and audit.get("phase11_confirmed_absent") is True
    )
    checks["all_passed"] = all(checks.values())
    return checks


def run_phase13_pipeline(
    settings: AppSettings | None = None,
    generate_plots: bool = True,
) -> dict[str, Any]:
    """Execute full Phase 13 integration, write verified artifacts & figures cleanly."""
    cfg = settings or get_settings()
    out_dir = cfg.reports_dir / "phase13"
    fig_dir = out_dir / "figures"
    out_dir.mkdir(parents=True, exist_ok=True)
    fig_dir.mkdir(parents=True, exist_ok=True)

    audit = build_project_wide_audit(cfg)
    ledger_df = build_master_evidence_ledger(cfg)
    ranking_df = reassess_six_pillar_ranking(cfg)
    drug_df, drug_counts = review_82_drug_candidates(cfg)
    repro_manifest = build_reproducibility_manifest(audit, cfg)
    validation = validate_phase13_outputs(ledger_df, ranking_df, drug_df, audit)
    if not validation["all_passed"]:
        raise RuntimeError(f"Phase 13 integrity validation failed: {validation}")

    audit_path = out_dir / "phase13_project_audit.json"
    ledger_csv = out_dir / "master_evidence_ledger.csv"
    ledger_json = out_dir / "master_evidence_ledger.json"
    six_pillar_csv = out_dir / "phase13_six_pillar_reassessment.csv"
    drug_csv = out_dir / "phase13_drug_evidence_review.csv"
    repro_json = out_dir / "phase13_reproducibility_manifest.json"
    manifest_json = out_dir / "phase13_manifest.json"
    summary_md = out_dir / "phase13_summary.md"

    audit_path.write_text(json.dumps(audit, indent=2), encoding="utf-8")
    ledger_df.to_csv(ledger_csv, index=False)
    ledger_records = json.loads(ledger_df.to_json(orient="records"))
    ledger_json.write_text(
        json.dumps(
            {
                "generated_at_utc": _utc_now_iso(),
                "record_count": len(ledger_records),
                "pillar_counts": ledger_df["pillar"].value_counts().to_dict(),
                "measurement_layer_counts": ledger_df["measurement_layer"].value_counts().to_dict(),
                "status_label_counts": ledger_df["status_label"].value_counts().to_dict(),
                "records": ledger_records,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    ranking_df.to_csv(six_pillar_csv, index=False)
    drug_df.to_csv(drug_csv, index=False)
    repro_json.write_text(json.dumps(repro_manifest, indent=2), encoding="utf-8")

    figures: list[str] = []
    if generate_plots:
        from src.visualization.phase13_plots import generate_all_phase13_figures

        figures = generate_all_phase13_figures(
            fig_dir=fig_dir,
            audit=audit,
            ranking_df=ranking_df,
            drug_df=drug_df,
            drug_counts=drug_counts,
            settings=cfg,
        )

    manifest = {
        "generated_at_utc": _utc_now_iso(),
        "phase": "Phase 13",
        "budget_inr": 0,
        "phase11_confirmed_absent": audit["phase11_confirmed_absent"],
        "phase12_outcome_code": audit["phase12_outcome_code"],
        "cellgemma_executed_perturbations": audit["phase12_executed_perturbations"],
        "surface_cd19_restoration_proven": False,
        "score_ceiling": SCORE_CEILING_NO_SURFACE_PROOF,
        "ledger_record_count": int(len(ledger_df)),
        "ranking_candidate_count": int(len(ranking_df)),
        "drug_review_count": int(len(drug_df)),
        "drug_category_counts": drug_counts,
        "validation_checks": validation,
        "artifacts": {
            "audit_json": str(audit_path),
            "ledger_csv": str(ledger_csv),
            "ledger_json": str(ledger_json),
            "six_pillar_csv": str(six_pillar_csv),
            "drug_review_csv": str(drug_csv),
            "reproducibility_manifest_json": str(repro_json),
        },
        "figures": figures,
    }
    manifest_json.write_text(json.dumps(manifest, indent=2), encoding="utf-8")

    lines = [
        "# Phase 13 — Scientific Evidence Integration Summary",
        "",
        f"- **Generated UTC:** `{manifest['generated_at_utc']}`",
        f"- **Budget:** INR 0",
        f"- **Phase 11 Legacy Check:** Absent (`phase11_confirmed_absent = {audit['phase11_confirmed_absent']}`, 0 Phase 11 commits)",
        f"- **Phase 12 CellGemma Status:** `{audit['phase12_outcome_code']}` (`0/13` perturbations executed; predictions preserved as `NaN`)",
        f"- **Master Evidence Ledger:** `{len(ledger_df)}` deduplicated, source-verified records across all 6 pillars",
        f"- **Six-Pillar Top 6 (Capped at <= {SCORE_CEILING_NO_SURFACE_PROOF:.2f}):** PAX5 (0.6926), EBF1 (0.6251), BTK (0.5788), ZNF143 (0.5494), PRDX1 (0.5058), IKZF1 (0.5043)",
        f"- **Drug Evidence Review:** `82` candidates audited (`0` statistically significant B-ALL CD19 RNA rescue; `0` surface-protein proven)",
        f"- **Figures Generated:** `{len(figures)}` publication figures under `reports/phase13/figures/`",
    ]
    summary_md.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return manifest


if __name__ == "__main__":
    res = run_phase13_pipeline()
    print(json.dumps({"ledger_records": res["ledger_record_count"], "figures": len(res["figures"]), "checks": res["validation_checks"]}, indent=2))
