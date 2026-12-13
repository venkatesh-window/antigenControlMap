"""End-to-end Phase 2 preprocessing pipeline and Phase 2 report generation."""

from __future__ import annotations

import json
import platform
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import pandas as pd

from config.settings import AppSettings, ensure_directories, get_settings
from src.data.dataset_registry import DatasetRegistry
from src.preprocessing.antigen_state_builder import build_all_phase2_antigen_states
from src.preprocessing.bulk_expression_processor import (
    process_depmap_expression,
    process_gse153670,
    process_gse191007,
    process_gse255306,
)
from src.preprocessing.perturbation_processor import (
    process_depmap_crispr_effect,
    process_gse130819_crispr_screen,
    process_gse190841_mace_apa,
)
from src.preprocessing.protein_processor import (
    process_ccle_total_proteomics,
    process_hpa_healthy_tissue_reference,
    process_pride_pxd016800_surfaceome,
)
from src.preprocessing.single_cell_processor import (
    process_gse153697,
    process_gse283984_citeseq,
    process_gse309375,
)


def _create_phase2_subdirs(cfg: AppSettings) -> None:
    for sub in ("expression", "single_cell", "perturbation", "protein", "antigen_states"):
        (cfg.processed_data_dir / sub).mkdir(parents=True, exist_ok=True)
    (cfg.reports_dir / "phase2").mkdir(parents=True, exist_ok=True)


def _expected_provenance_path(cfg: AppSettings, key: str, category: str) -> Path:
    if category == "bulk_expression":
        return cfg.processed_data_dir / "expression" / key / "provenance.json"
    if category.startswith("single_cell"):
        return cfg.processed_data_dir / "single_cell" / key / "provenance.json"
    if category.startswith("perturbation"):
        return cfg.processed_data_dir / "perturbation" / key / "provenance.json"
    return cfg.processed_data_dir / "protein" / key / "provenance.json"


def run_phase2_preprocessing(
    settings: AppSettings | None = None,
    *,
    skip_existing: bool = False,
) -> dict[str, Any]:
    """Run all Phase 2 processors and write reports/phase2/ summaries and provenance."""
    cfg = ensure_directories(settings)
    _create_phase2_subdirs(cfg)

    processors = [
        ("GSE191007", "bulk_expression", process_gse191007),
        ("GSE153670", "bulk_expression", process_gse153670),
        ("GSE255306", "bulk_expression", process_gse255306),
        ("DEPMAP_24Q4_PUBLIC", "bulk_expression", process_depmap_expression),
        ("GSE153697", "single_cell", process_gse153697),
        ("GSE309375", "single_cell", process_gse309375),
        ("GSE283984", "single_cell_citeseq", process_gse283984_citeseq),
        ("GSE130819", "perturbation_crispr", process_gse130819_crispr_screen),
        ("GSE190841", "perturbation_apa", process_gse190841_mace_apa),
        ("DEPMAP_24Q4_CRISPR", "perturbation_crispr", process_depmap_crispr_effect),
        ("CCLE_PROTEOMICS_2020", "protein_total", process_ccle_total_proteomics),
        ("PXD016800", "protein_surface", process_pride_pxd016800_surfaceome),
        ("HPA_ANTIGEN_PANEL", "protein_and_tissue_reference", process_hpa_healthy_tissue_reference),
    ]

    results: dict[str, Any] = {}
    for key, category, fn in processors:
        prov_p = _expected_provenance_path(cfg, key, category)
        if skip_existing and prov_p.exists() and prov_p.stat().st_size > 0:
            try:
                payload = json.loads(prov_p.read_text(encoding="utf-8"))
                ref_files = [Path(v) for v in payload.get("files", {}).values()]
                if all(p.exists() for p in ref_files):
                    print(f"[Phase 2] Reusing cached {key} from {prov_p}", flush=True)
                    results[key] = {"status": "completed", "category": category, "details": payload}
                    continue
            except Exception:
                pass
        try:
            print(f"[Phase 2] Processing {key} ({category})...", flush=True)
            payload = fn(cfg)
            results[key] = {"status": "completed", "category": category, "details": payload}
        except FileNotFoundError as exc:
            results[key] = {"status": "unavailable", "category": category, "error": str(exc)}
        except Exception as exc:
            results[key] = {"status": "failed", "category": category, "error": f"{type(exc).__name__}: {exc}"}

    antigen_summary = build_all_phase2_antigen_states(cfg)

    pipeline_manifest = {
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "python_version": platform.python_version(),
        "platform": platform.platform(),
        "executable": sys.executable,
        "processors": results,
        "antigen_states": antigen_summary,
    }
    manifest_out = cfg.processed_data_dir / "phase2_pipeline_manifest.json"
    manifest_out.write_text(json.dumps(pipeline_manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    generate_phase2_reports(cfg, pipeline_manifest)
    return pipeline_manifest


def generate_phase2_reports(cfg: AppSettings, pipeline_manifest: dict[str, Any]) -> dict[str, Path]:
    """Generate all required Phase 2 markdown and CSV reports under reports/phase2/."""
    rep_dir = cfg.reports_dir / "phase2"
    rep_dir.mkdir(parents=True, exist_ok=True)

    # 1. Load raw download manifest if present
    dl_manifest_path = cfg.raw_data_dir / "download_manifest.json"
    dl_files: dict[str, Any] = {}
    if dl_manifest_path.exists():
        dl_files = json.loads(dl_manifest_path.read_text(encoding="utf-8")).get("files", {})

    # download_summary.md
    dl_lines = [
        "# Phase 2 Data Acquisition Summary",
        "",
        f"- **Generated UTC:** {pipeline_manifest['generated_at_utc']}",
        f"- **Manifest Entries:** {len(dl_files)}",
        "",
        "| Dataset | File | Status | Size (MB) | SHA256 (prefix) | Notes / Error |",
        "| --- | --- | --- | ---: | --- | --- |",
    ]
    for path_key, info in sorted(dl_files.items()):
        mb = (info.get("size_bytes") or 0) / (1024 * 1024)
        sha_short = (info.get("sha256") or "")[:12]
        note_or_err = info.get("error_message") or info.get("notes") or ""
        fname = Path(path_key).name
        dl_lines.append(
            f"| {info.get('dataset_accession')} | `{fname}` | {info.get('status')} | {mb:.2f} | `{sha_short}` | {note_or_err} |"
        )
    dl_md = rep_dir / "download_summary.md"
    dl_md.write_text("\n".join(dl_lines) + "\n", encoding="utf-8")

    # 2. dataset_availability.csv & preprocessing_summary.md & data_quality_report.md
    registry = DatasetRegistry.load_from_json(cfg.registry_json_path, allow_synthetic=False)
    reg_by_acc = {r.accession.upper(): r for r in registry.records}

    avail_rows: list[dict[str, Any]] = []
    qc_lines = [
        "# Phase 2 Data Quality Report",
        "",
        f"- **Generated UTC:** {pipeline_manifest['generated_at_utc']}",
        "",
        "| Dataset | Category | Status | QC Passed | Key Metrics / Limitations |",
        "| --- | --- | --- | --- | --- |",
    ]
    prep_lines = [
        "# Phase 2 Preprocessing Summary",
        "",
        f"- **Generated UTC:** {pipeline_manifest['generated_at_utc']}",
        f"- **Python Version:** {pipeline_manifest['python_version']}",
        "",
        "## Processed Modules Status",
        "",
        "| Dataset Key | Assay Category | Status | Outputs |",
        "| --- | --- | --- | --- |",
    ]

    for key, pinfo in pipeline_manifest["processors"].items():
        status = pinfo["status"]
        cat = pinfo["category"]
        details = pinfo.get("details", {})
        qc = details.get("qc", {})
        files = details.get("files", {})
        qc_passed = qc.get("qc_passed", status == "completed")

        summary_msg = pinfo.get("error") or ""
        if not summary_msg and qc:
            parts = []
            for k in ("n_genes", "n_samples", "n_cells_after_qc", "n_genes_after_qc", "n_proteins", "missing_fraction"):
                if k in qc:
                    parts.append(f"{k}={qc[k]}")
            summary_msg = ", ".join(parts)
        elif not summary_msg and "summary" in details:
            summary_msg = json.dumps(details["summary"])

        qc_lines.append(f"| {key} | {cat} | {status} | {qc_passed} | {summary_msg} |")
        prep_lines.append(
            f"| {key} | {cat} | {status} | {', '.join(Path(v).name for v in files.values()) if files else pinfo.get('error', '')} |"
        )

        reg_key = {"DEPMAP_24Q4_CRISPR": "DEPMAP_24Q4_PUBLIC", "GSE190841": "GSE190844"}.get(key, key)
        reg_rec = reg_by_acc.get(reg_key)
        avail_rows.append(
            {
                "dataset_key": key,
                "registry_accession": reg_rec.accession if reg_rec else key,
                "suitability": reg_rec.overall_suitability.value if reg_rec else "SUBSERIES",
                "category": cat,
                "processing_status": status,
                "qc_passed": qc_passed,
                "cd19_present": qc.get("cd19_present"),
                "notes": summary_msg,
            }
        )

    avail_csv = rep_dir / "dataset_availability.csv"
    pd.DataFrame(avail_rows).to_csv(avail_csv, index=False)

    prep_md = rep_dir / "preprocessing_summary.md"
    prep_md.write_text("\n".join(prep_lines) + "\n", encoding="utf-8")

    qc_md = rep_dir / "data_quality_report.md"
    qc_md.write_text("\n".join(qc_lines) + "\n", encoding="utf-8")

    # 3. sample_metadata_summary.csv & antigen_measurement_availability.csv
    ag_dir = cfg.processed_data_dir / "antigen_states"
    meta_sum_rows: list[dict[str, Any]] = []
    ag_avail_rows: list[dict[str, Any]] = []
    antigens = ["CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD276"]

    for csv_p in sorted(ag_dir.glob("*_antigen_states.csv")):
        acc = csv_p.name.replace("_antigen_states.csv", "")
        df_st = pd.read_csv(csv_p, low_memory=False)
        state_dist = df_st["cd19_state"].value_counts(dropna=False).to_dict() if "cd19_state" in df_st.columns else {}
        meta_sum_rows.append(
            {
                "dataset_accession": acc,
                "processed_samples": int(len(df_st)),
                "measurement_unit": df_st["measurement_unit"].iloc[0] if len(df_st) else "",
                "cd19_state_distribution": json.dumps(state_dist),
            }
        )
        row_ag: dict[str, Any] = {"dataset_accession": acc, "n_samples": int(len(df_st))}
        for ag in antigens:
            col = f"{ag}_expr"
            row_ag[f"{ag}_measured_samples"] = int(df_st[col].notna().sum()) if col in df_st.columns else 0
        ag_avail_rows.append(row_ag)

    sample_meta_csv = rep_dir / "sample_metadata_summary.csv"
    pd.DataFrame(meta_sum_rows).to_csv(sample_meta_csv, index=False)

    ag_avail_csv = rep_dir / "antigen_measurement_availability.csv"
    pd.DataFrame(ag_avail_rows).to_csv(ag_avail_csv, index=False)

    return {
        "download_summary": dl_md,
        "preprocessing_summary": prep_md,
        "data_quality_report": qc_md,
        "dataset_availability": avail_csv,
        "sample_metadata_summary": sample_meta_csv,
        "antigen_measurement_availability": ag_avail_csv,
    }


def main() -> None:
    """CLI entrypoint for Phase 2 preprocessing pipeline."""
    import argparse

    parser = argparse.ArgumentParser(description="Run Phase 2 preprocessing pipeline.")
    parser.add_argument(
        "--skip-existing",
        action="store_true",
        help="Reuse already-processed datasets with valid provenance.json.",
    )
    args = parser.parse_args()
    manifest = run_phase2_preprocessing(skip_existing=args.skip_existing)
    for key, info in manifest["processors"].items():
        print(f"{key:22s} -> {info['status']} ({info.get('error', 'OK')})")


if __name__ == "__main__":
    main()
