"""Cloud-aware Phase 2/3 artifact verifier and selective downloader (never redownloads valid files)."""

from __future__ import annotations

import hashlib
from pathlib import Path
from typing import Any

import pandas as pd

from config.settings import AppSettings, get_settings


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


class CloudDataManager:
    """Verifies Phase 2 & Phase 3 inputs on Colab/Kaggle/local and triggers missing steps if needed."""

    REQUIRED_PHASE3_FILES = (
        "reports/phase3/phase3_manifest.json",
        "reports/phase3/regulator_candidates.csv",
        "reports/phase3/evidence_classification.csv",
        "reports/phase3/multi_antigen_comparison.csv",
        "reports/phase3/pathway_enrichment.csv",
        "reports/phase3/cd19_expression_summary.csv",
        "reports/phase3/cd19_group_comparisons.csv",
        "reports/phase3/depmap_crispr_essentiality.csv",
        "reports/phase3/gse191007_perturbation_effects.csv",
        "reports/phase3/gse130819_crispr_priority_genes.csv",
        "reports/phase3/cross_dataset_pairwise_validation.csv",
        "reports/phase3/correlations/depmap_rna_vs_ccle_total_protein_concordance.csv",
        "reports/phase3/de_tables/de_contrasts_summary.csv",
    )

    REQUIRED_PHASE2_PROCESSED_LIGHT = (
        "reports/phase2/dataset_availability.csv",
        "reports/phase2/antigen_measurement_availability.csv",
        "reports/phase2/sample_metadata_summary.csv",
    )

    OPTIONAL_LOCAL_HEAVY_FILES = (
        "data/processed/phase2_pipeline_manifest.json",
        "data/processed/protein/HPA_ANTIGEN_PANEL/hpa_target_gene_annotations.csv",
        "data/processed/protein/HPA_ANTIGEN_PANEL/hpa_tissue_rna_consensus_targets.csv",
        "data/processed/protein/HPA_ANTIGEN_PANEL/hpa_immune_cell_rna_targets.csv",
        "data/processed/protein/HPA_ANTIGEN_PANEL/hpa_normal_ihc_protein_targets.csv",
        "data/processed/protein/PXD016800/pxd016800_surfaceome_log2.parquet",
        "data/processed/protein/CCLE_PROTEOMICS_2020/ccle_total_protein_normalized.parquet",
        "data/processed/perturbation/GSE190841/GSE190841_target_panel_apa_events.csv",
        "data/processed/expression/DEPMAP_24Q4_PUBLIC/sample_metadata.csv",
    )

    def __init__(self, settings: AppSettings | None = None) -> None:
        self.settings = settings or get_settings()

    def audit_required_inputs(self) -> dict[str, Any]:
        """Inspect existence, size, format, and checksum for Phase 2/3 artifacts."""
        records: list[dict[str, Any]] = []
        missing_required: list[str] = []
        missing_heavy: list[str] = []

        for rel in self.REQUIRED_PHASE2_PROCESSED_LIGHT + self.REQUIRED_PHASE3_FILES:
            p = self.settings.project_root / rel
            exists = p.exists() and p.stat().st_size > 0
            if not exists:
                missing_required.append(rel)
            records.append(
                {
                    "relative_path": rel,
                    "tier": "required_tracked",
                    "exists": exists,
                    "size_bytes": p.stat().st_size if exists else 0,
                    "sha256": _sha256(p) if exists else None,
                    "format": p.suffix.lstrip("."),
                }
            )

        for rel in self.OPTIONAL_LOCAL_HEAVY_FILES:
            p = self.settings.project_root / rel
            exists = p.exists() and p.stat().st_size > 0
            if not exists:
                missing_heavy.append(rel)
            records.append(
                {
                    "relative_path": rel,
                    "tier": "optional_processed_or_raw",
                    "exists": exists,
                    "size_bytes": p.stat().st_size if exists else 0,
                    "sha256": _sha256(p) if exists and p.stat().st_size < 100 * 1024 * 1024 else None,
                    "format": p.suffix.lstrip("."),
                }
            )

        return {
            "all_required_present": len(missing_required) == 0,
            "missing_required_paths": missing_required,
            "all_processed_present": len(missing_heavy) == 0,
            "missing_processed_paths": missing_heavy,
            "files": records,
        }

    def verify_or_fetch_for_cloud(
        self,
        *,
        run_missing_phase2_if_needed: bool = False,
        max_size_mb: float = 550.0,
    ) -> dict[str, Any]:
        """Verify tracked Phase 3/HPA inputs and optionally hydrate missing processed tables on fresh cloud runtimes."""
        audit = self.audit_required_inputs()
        actions: list[str] = []

        if run_missing_phase2_if_needed and not audit["all_processed_present"]:
            from src.data.data_downloader import acquire_prioritized_datasets
            from src.preprocessing.preprocessing_pipeline import run_phase2_preprocessing

            acquire_prioritized_datasets(settings=self.settings, max_file_size_mb=max_size_mb)
            run_phase2_preprocessing(settings=self.settings, skip_existing=True)
            actions.append("acquired_missing_raw_and_ran_phase2_preprocessing")
            audit = self.audit_required_inputs()

        return {"audit": audit, "actions": actions}

    def export_audit_csv(self, audit: dict[str, Any], out_csv: Path) -> Path:
        out_csv.parent.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(audit["files"]).to_csv(out_csv, index=False)
        return out_csv
