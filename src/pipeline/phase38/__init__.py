"""Phase 38 bulk RNA-seq PyDESeq2 adapter, safe upload workflow, and independent evidence view.

Strictly CPU-only, immutable-input, and provenance-gated. Never executes uploaded files,
never treats normalized expression as raw counts, and never modifies Phase 29 scores.
"""

from .dashboard_loader import load_phase38_dashboard_state
from .deseq2_adapter import (
    BulkRNASeqValidationError,
    run_bulk_rnaseq_deseq2,
    validate_bulk_rnaseq_inputs,
)
from .schemas import (
    ALLOWED_PROVENANCE_CLASSES,
    PHASE38_TARGET_ANTIGENS,
    SUPPORTED_UPLOAD_FILES,
)
from .upload_workflow import (
    build_independent_evidence_comparison,
    execute_confirmed_upload_analysis,
    stage_and_validate_uploads,
)

__all__ = [
    "ALLOWED_PROVENANCE_CLASSES",
    "PHASE38_TARGET_ANTIGENS",
    "SUPPORTED_UPLOAD_FILES",
    "BulkRNASeqValidationError",
    "build_independent_evidence_comparison",
    "execute_confirmed_upload_analysis",
    "load_phase38_dashboard_state",
    "run_bulk_rnaseq_deseq2",
    "stage_and_validate_uploads",
    "validate_bulk_rnaseq_inputs",
]
