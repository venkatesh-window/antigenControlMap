"""Phase 37 prospective wet-lab experimental data-ingestion and pre-registered analysis pipeline.

Strictly CPU-only, immutable-input, and provenance-tagged. Never fabricates experimental results
and never modifies frozen Phase 29 scores or earlier phase outputs.
"""

from .ingestion import IngestedPackage, IngestionError, ingest_experimental_package, verify_sha256_manifest
from .outcomes import classify_hypotheses_and_outcomes
from .qc import QCBundle, run_full_qc
from .reporting import generate_phase37_outputs
from .runner import load_phase37_dashboard_state, run_phase37_pipeline
from .schemas import (
    ALLOWED_PROVENANCE_CLASSES,
    INPUT_FILE_SCHEMAS,
    PRIMARY_HYPOTHESES,
)
from .statistics import StatsBundle, run_preregistered_statistics

__all__ = [
    "ALLOWED_PROVENANCE_CLASSES",
    "INPUT_FILE_SCHEMAS",
    "PRIMARY_HYPOTHESES",
    "IngestedPackage",
    "IngestionError",
    "QCBundle",
    "StatsBundle",
    "classify_hypotheses_and_outcomes",
    "generate_phase37_outputs",
    "ingest_experimental_package",
    "load_phase37_dashboard_state",
    "run_full_qc",
    "run_phase37_pipeline",
    "run_preregistered_statistics",
    "verify_sha256_manifest",
]
