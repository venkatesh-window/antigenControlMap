"""Phase 38 constants and schema definitions for bulk RNA-seq and safe uploads."""

from __future__ import annotations

ALLOWED_PROVENANCE_CLASSES: frozenset[str] = frozenset({
    "REAL_EXPERIMENTAL_DATA",
    "SYNTHETIC_TEST_FIXTURE",
})

PHASE38_TARGET_ANTIGENS: tuple[str, ...] = (
    "CD19",
    "CD22",
    "MS4A1",
    "CD33",
    "CD276",
    "CD79A",
    "CD72",
)
PRIMARY_HYPOTHESIS_ANTIGENS: tuple[str, ...] = ("CD22", "MS4A1")

MANDATORY_METADATA_COLS: tuple[str, ...] = (
    "sample_id",
    "condition",
    "bio_rep_id",
)
OPTIONAL_METADATA_COLS: tuple[str, ...] = (
    "batch",
    "cell_line",
    "dose_nM",
    "time_h",
    "notes",
)

SUPPORTED_UPLOAD_FILES: dict[str, dict[str, object]] = {
    "sample_tracking_log": {"filename": "sample_tracking_log.csv", "group": "phase37", "required_for_group": True},
    "rna_rtqpcr_results": {"filename": "rna_rtqpcr_results.csv", "group": "phase37", "required_for_group": True},
    "surface_flow_results": {"filename": "surface_flow_results.csv", "group": "phase37", "required_for_group": True},
    "cell_health_results": {"filename": "cell_health_results.csv", "group": "phase37", "required_for_group": True},
    "cart_cytotoxicity_results": {"filename": "cart_cytotoxicity_results.csv", "group": "phase37", "required_for_group": False},
    "bulk_rnaseq_counts": {"filename": "bulk_rnaseq_counts.csv", "group": "phase38_bulk", "required_for_group": True},
    "bulk_rnaseq_metadata": {"filename": "bulk_rnaseq_metadata.csv", "group": "phase38_bulk", "required_for_group": True},
    "sha256sums": {"filename": "sha256sums.txt", "group": "manifest", "required_for_group": False},
}

ALLOWED_UPLOAD_EXTENSIONS: frozenset[str] = frozenset({".csv", ".tsv", ".txt"})

SUSPECTED_NORMALIZED_TOKENS: tuple[str, ...] = (
    "tpm",
    "fpkm",
    "rpkm",
    "vst",
    "rlog",
    "cpm",
    "normalized",
    "log2_norm",
)

DEFAULT_MIN_TOTAL_COUNT: int = 10
DEFAULT_ALPHA: float = 0.05
DEFAULT_MIN_BIO_REPS_PER_GROUP: int = 3
SYNTHETIC_WATERMARK: str = "SYNTHETIC TEST FIXTURE — NOT EXPERIMENTAL DATA"
