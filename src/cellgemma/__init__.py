"""CellGemma model audit, prompt formatting, lazy loading, and uncertainty quantification."""

from src.cellgemma.compatibility_audit import run_compatibility_audit
from src.cellgemma.decoder_registry import (
    MODEL_ID,
    VERIFIED_DECODERS,
    build_phase5_decoder_compatibility,
    fetch_lightweight_decoder_metadata,
    list_decoders,
    validate_decoder_name,
)
from src.cellgemma.inference_engine import (
    run_cellgemma_perturbation_suite,
    run_phase5_cellgemma_inference,
    run_phase6_cellgemma_inference,
)

__all__ = [
    "MODEL_ID",
    "VERIFIED_DECODERS",
    "build_phase5_decoder_compatibility",
    "fetch_lightweight_decoder_metadata",
    "list_decoders",
    "run_cellgemma_perturbation_suite",
    "run_compatibility_audit",
    "run_phase5_cellgemma_inference",
    "run_phase6_cellgemma_inference",
    "validate_decoder_name",
]
