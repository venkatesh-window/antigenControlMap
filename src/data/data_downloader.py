"""High-level Phase 2 data acquisition orchestrator driven by the verified dataset registry."""

from __future__ import annotations

import json
import logging
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from config.settings import AppSettings, ensure_directories, get_settings
from src.data.dataset_registry import DatasetRegistry
from src.data.depmap_downloader import download_depmap_24q4, download_nadig_perturb_stats
from src.data.download_manager import DownloadManager, DownloadRecord
from src.data.geo_downloader import download_geo_dataset
from src.data.metadata_validator import SuitabilityLevel
from src.data.proteomics_downloader import (
    download_ccle_proteomics_2020,
    download_hpa_antigen_panel,
    download_pride_processed_files,
)

logger = logging.getLogger(__name__)

# Selective processed-file allowlists for prioritized datasets so multi-GB RAW tarballs
# or unrelated cohorts do not exhaust storage/CPU while preserving all usable processed matrices.
SELECTIVE_GEO_ALLOWLISTS: dict[str, list[str] | None] = {
    "GSE153697": [
        "GSE153697_filtered_metadata_matrix.tsv.gz",
        "GSE153697_filtered_raw_expression_matrix.tsv.gz",
    ],
    "GSE255306": ["GSE255306_RAW.tar"],
    "GSE309375": [
        "GSE309375_singlecellRNA_samplesmeta.xlsx",
        "GSE309375_aph7_10_samplesheet.csv.gz",
        "GSE309375_aph8_9_samplesheet.csv.gz",
        "GSE309375_bm3_4_samplesheet.csv.gz",
        "GSE309375_bm9_bm12_samplesheet.csv.gz",
        "GSE309375_barcode.sampleassignment.aph7_10.csv.gz",
        "GSE309375_barcode.sampleassignment.aph8_9.csv.gz",
        "GSE309375_barcode.sampleassignment.bm3_4.csv.gz",
        "GSE309375_barcode.sampleassignment.bm9_bm12.csv.gz",
        "GSE309375_APH7_sample_filtered_feature_bc_matrix.h5",
        "GSE309375_APH8_sample_filtered_feature_bc_matrix.h5",
        "GSE309375_APH9_sample_filtered_feature_bc_matrix.h5",
        "GSE309375_APH10_sample_filtered_feature_bc_matrix.h5",
        "GSE309375_BM4_sample_filtered_feature_bc_matrix.h5",
        "GSE309375_BM9_sample_filtered_feature_bc_matrix.h5",
        "GSE309375_BM11_sample_filtered_feature_bc_matrix.h5",
    ],
    "GSE153670": ["GSE153670_Tisagenlecleucel_patient_RNAseq_Count_matrix.xlsx"],
    "GSE191007": ["GSE191007_Bulk_RNAseq_raw_counts_matrix.csv.gz"],
    "GSE190841": ["GSE190841_pau_results.tsv.gz"],
    "GSE130819": [
        "GSE130819_short_term_mageck.count.csv.gz",
        "GSE130819_long_term_mageck.count.csv.gz",
    ],
    "GSE283984": [
        "GSE283984_Combined_IGD-Low-Abseq_DBEC_MolsPerCell.csv.gz",
        "GSE283984_IGD-Low-Abseq_Sample_Tag_Calls.csv.gz",
    ],
    "GSE133344": [
        "GSE133344_filtered_barcodes.tsv.gz",
        "GSE133344_filtered_cell_identities.csv.gz",
        "GSE133344_filtered_genes.tsv.gz",
    ],
    "GSE139944": [],  # Only 9.44 GB _RAW.tar on GEO; metadata SOFT preserved, tarball skipped by size policy
}

TAHOE_METADATA_URLS = {
    "cell_line_metadata.parquet": "https://huggingface.co/datasets/tahoebio/Tahoe-100M/resolve/main/metadata/cell_line_metadata.parquet",
    "drug_metadata.parquet": "https://huggingface.co/datasets/tahoebio/Tahoe-100M/resolve/main/metadata/drug_metadata.parquet",
    "sample_metadata.parquet": "https://huggingface.co/datasets/tahoebio/Tahoe-100M/resolve/main/metadata/sample_metadata.parquet",
}


def download_tahoe_metadata(
    *,
    download_manager: DownloadManager,
    settings: AppSettings | None = None,
) -> dict[str, Any]:
    """Download lightweight Tahoe-100M metadata parquets (excludes 85+ GB expression shards)."""
    cfg = settings or get_settings()
    out_dir = cfg.raw_data_dir / "tahoe_100m"
    out_dir.mkdir(parents=True, exist_ok=True)
    records = [
        download_manager.download_file(
            dataset_accession="TAHOE_100M",
            url=url,
            destination=out_dir / fname,
            notes="Tahoe-100M metadata parquet (0 B-ALL cell lines; expression shards skipped)",
        )
        for fname, url in TAHOE_METADATA_URLS.items()
    ]
    return {"accession": "TAHOE_100M", "download_records": records}


def acquire_prioritized_datasets(
    *,
    settings: AppSettings | None = None,
    max_file_size_mb: float = 550.0,
    include_large_perturb: bool = False,
) -> dict[str, Any]:
    """Acquire verified prioritized datasets into data/raw/ using the verified registry as truth."""
    cfg = ensure_directories(settings)
    registry = DatasetRegistry.load_from_json(cfg.registry_json_path, allow_synthetic=False)
    by_acc = {rec.accession.upper(): rec for rec in registry.records}

    dm = DownloadManager(settings=cfg, max_file_size_mb=max_file_size_mb, timeout_seconds=120)
    results: dict[str, Any] = {
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "max_file_size_mb": max_file_size_mb,
        "datasets": {},
    }

    def record_blocked(acc: str, reason: str) -> None:
        results["datasets"][acc] = {"accession": acc, "status": "not_downloaded", "reason": reason, "files": []}

    # 1. GEO datasets (prioritized list, honoring registry suitability & size bounds)
    geo_targets = [
        "GSE153697",
        "GSE255306",
        "GSE309375",
        "GSE153670",
        "GSE191007",
        "GSE190841",  # MACE-seq subseries of GSE190844
        "GSE130819",
        "GSE283984",
        "GSE133344",
        "GSE139944",
    ]
    for acc in geo_targets:
        reg_key = "GSE190844" if acc == "GSE190841" else acc
        reg_rec = by_acc.get(reg_key)
        if reg_rec is None:
            record_blocked(acc, "Accession absent from verified Phase 1 registry.")
            continue
        if reg_rec.overall_suitability == SuitabilityLevel.UNSUITABLE:
            record_blocked(acc, f"Marked UNSUITABLE in verified registry: {reg_rec.suitability_rationale}")
            continue
        try:
            res = download_geo_dataset(
                acc,
                download_manager=dm,
                file_allowlist=SELECTIVE_GEO_ALLOWLISTS.get(acc),
                settings=cfg,
            )
            results["datasets"][acc] = {
                "accession": acc,
                "suitability": reg_rec.overall_suitability.value,
                "status": "processed_files_evaluated",
                "files": [
                    {
                        "destination": r.destination,
                        "status": r.status,
                        "size_bytes": r.size_bytes,
                        "sha256": r.sha256,
                        "notes": r.notes,
                        "error_message": r.error_message,
                    }
                    for r in res["download_records"]
                ],
                "soft_path": res["series_meta"].get("soft_path"),
                "gsm_brief_path": res["series_meta"].get("gsm_brief_path"),
            }
        except Exception as exc:
            record_blocked(acc, f"GEO download failed: {exc}")

    # 2. DepMap 24Q4 Public (Figshare 27993248)
    if "DEPMAP_24Q4_PUBLIC" in by_acc:
        try:
            dm_res = download_depmap_24q4(download_manager=dm, settings=cfg)
            results["datasets"]["DEPMAP_24Q4_PUBLIC"] = {
                "accession": "DEPMAP_24Q4_PUBLIC",
                "suitability": by_acc["DEPMAP_24Q4_PUBLIC"].overall_suitability.value,
                "status": "processed_files_evaluated",
                "files": [
                    {
                        "destination": r.destination,
                        "status": r.status,
                        "size_bytes": r.size_bytes,
                        "sha256": r.sha256,
                        "md5": r.md5,
                        "notes": r.notes,
                        "error_message": r.error_message,
                    }
                    for r in dm_res["download_records"]
                ],
            }
        except Exception as exc:
            record_blocked("DEPMAP_24Q4_PUBLIC", f"DepMap Figshare failed: {exc}")

    # 3. CCLE Proteomics 2020 (Gygi Lab total protein)
    if "CCLE_PROTEOMICS_2020" in by_acc:
        try:
            ccle_res = download_ccle_proteomics_2020(download_manager=dm, settings=cfg)
            results["datasets"]["CCLE_PROTEOMICS_2020"] = {
                "accession": "CCLE_PROTEOMICS_2020",
                "suitability": by_acc["CCLE_PROTEOMICS_2020"].overall_suitability.value,
                "status": "processed_files_evaluated",
                "files": [
                    {
                        "destination": r.destination,
                        "status": r.status,
                        "size_bytes": r.size_bytes,
                        "sha256": r.sha256,
                        "notes": r.notes,
                        "error_message": r.error_message,
                    }
                    for r in ccle_res["download_records"]
                ],
            }
        except Exception as exc:
            record_blocked("CCLE_PROTEOMICS_2020", f"CCLE Proteomics download failed: {exc}")

    # 4. PRIDE PXD016800 (processed surfaceome proteinGroups + RS4;11 CD72i evidence)
    if "PXD016800" in by_acc:
        try:
            pride_res = download_pride_processed_files(
                "PXD016800",
                target_filenames=["proteinGroups-surfaceome.txt", "evidence-RS411-CD72i.txt"],
                download_manager=dm,
                settings=cfg,
            )
            results["datasets"]["PXD016800"] = {
                "accession": "PXD016800",
                "suitability": by_acc["PXD016800"].overall_suitability.value,
                "status": "processed_files_evaluated",
                "files": [
                    {
                        "destination": r.destination,
                        "status": r.status,
                        "size_bytes": r.size_bytes,
                        "sha256": r.sha256,
                        "notes": r.notes,
                        "error_message": r.error_message,
                    }
                    for r in pride_res["download_records"]
                ],
            }
        except Exception as exc:
            record_blocked("PXD016800", f"PRIDE PXD016800 failed: {exc}")

    # 5. Human Protein Atlas target panel + bulk tissue/immune TSVs
    if "HPA_ANTIGEN_PANEL" in by_acc:
        try:
            hpa_res = download_hpa_antigen_panel(download_manager=dm, settings=cfg)
            results["datasets"]["HPA_ANTIGEN_PANEL"] = {
                "accession": "HPA_ANTIGEN_PANEL",
                "suitability": by_acc["HPA_ANTIGEN_PANEL"].overall_suitability.value,
                "status": "processed_files_evaluated",
                "files": [
                    {
                        "destination": r.destination,
                        "status": r.status,
                        "size_bytes": r.size_bytes,
                        "sha256": r.sha256,
                        "notes": r.notes,
                        "error_message": r.error_message,
                    }
                    for r in hpa_res["download_records"]
                ],
            }
        except Exception as exc:
            record_blocked("HPA_ANTIGEN_PANEL", f"HPA download failed: {exc}")

    # 6. Tahoe-100M lightweight metadata parquets (0 B-ALL lines; excludes multi-GB expression)
    if "TAHOE_100M" in by_acc:
        try:
            tahoe_res = download_tahoe_metadata(download_manager=dm, settings=cfg)
            results["datasets"]["TAHOE_100M"] = {
                "accession": "TAHOE_100M",
                "suitability": by_acc["TAHOE_100M"].overall_suitability.value,
                "status": "metadata_only",
                "files": [
                    {
                        "destination": r.destination,
                        "status": r.status,
                        "size_bytes": r.size_bytes,
                        "sha256": r.sha256,
                        "notes": r.notes,
                        "error_message": r.error_message,
                    }
                    for r in tahoe_res["download_records"]
                ],
            }
        except Exception as exc:
            record_blocked("TAHOE_100M", f"Tahoe metadata failed: {exc}")

    # 7. Nadig 2025 Figshare 29498366 (optional large 140-180 MB Perturb-seq summary files)
    if "FIGSHARE_29498366" in by_acc:
        if include_large_perturb:
            nadig_res = download_nadig_perturb_stats(download_manager=dm, settings=cfg)
            results["datasets"]["FIGSHARE_29498366"] = {
                "accession": "FIGSHARE_29498366",
                "suitability": by_acc["FIGSHARE_29498366"].overall_suitability.value,
                "status": "processed_files_evaluated",
                "files": [
                    {
                        "destination": r.destination,
                        "status": r.status,
                        "size_bytes": r.size_bytes,
                        "sha256": r.sha256,
                        "notes": r.notes,
                        "error_message": r.error_message,
                    }
                    for r in nadig_res["download_records"]
                ],
            }
        else:
            record_blocked(
                "FIGSHARE_29498366",
                "Skipped multi-100MB K562/Jurkat/HepG2/RPE1 Perturb-seq DE archives (non-B-ALL cell lines; enable include_large_perturb=True to fetch).",
            )

    summary_json = cfg.raw_data_dir / "acquisition_summary.json"
    summary_json.write_text(json.dumps(results, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return results


def main() -> None:
    """CLI entrypoint for Phase 2 dataset acquisition."""
    import argparse

    parser = argparse.ArgumentParser(description="Phase 2: Acquire verified datasets into data/raw/")
    parser.add_argument("--max-size-mb", type=float, default=550.0, help="Skip files larger than this MB limit.")
    parser.add_argument("--include-large-perturb", action="store_true", help="Also fetch 140-170 MB Nadig Perturb-seq tables.")
    args = parser.parse_args()

    res = acquire_prioritized_datasets(
        max_file_size_mb=args.max_size_mb,
        include_large_perturb=args.include_large_perturb,
    )
    for acc, info in res["datasets"].items():
        dl_cnt = sum(1 for f in info.get("files", []) if f["status"] in {"downloaded", "cached"})
        fail_cnt = sum(1 for f in info.get("files", []) if f["status"] == "failed")
        skip_cnt = sum(1 for f in info.get("files", []) if f["status"] == "skipped")
        print(f"{acc:22s} | status={info['status']} | ok={dl_cnt} skipped={skip_cnt} failed={fail_cnt}")


if __name__ == "__main__":
    main()
