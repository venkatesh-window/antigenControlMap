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
    evaluate_phase9_ball_prediction_eligibility_gate,
    evaluate_phase9_pilot_go_no_go_gate,
    run_cellgemma_perturbation_suite,
    run_phase5_cellgemma_inference,
    run_phase6_cellgemma_inference,
    run_phase7_cellgemma_inference,
    run_phase8_cellgemma_inference,
    run_phase9_cellgemma_inference,
    subset_and_normalize_to_10k_log1p,
    verify_phase7_perturbation_support,
)
from src.cellgemma.target_visibility import (
    normalize_expression_to_10k_log1p,
    run_phase8_cd19_visibility_audit,
)
from src.cellgemma.upstream_audit import (
    inspect_pinned_upstream_cellgemma,
    run_phase10_preflight,
)

__all__ = [
    "MODEL_ID",
    "VERIFIED_DECODERS",
    "build_phase5_decoder_compatibility",
    "evaluate_phase9_ball_prediction_eligibility_gate",
    "evaluate_phase9_pilot_go_no_go_gate",
    "fetch_lightweight_decoder_metadata",
    "inspect_pinned_upstream_cellgemma",
    "list_decoders",
    "normalize_expression_to_10k_log1p",
    "run_cellgemma_perturbation_suite",
    "run_compatibility_audit",
    "run_phase5_cellgemma_inference",
    "run_phase6_cellgemma_inference",
    "run_phase7_cellgemma_inference",
    "run_phase8_cd19_visibility_audit",
    "run_phase8_cellgemma_inference",
    "run_phase9_cellgemma_inference",
    "run_phase10_preflight",
    "subset_and_normalize_to_10k_log1p",
    "validate_decoder_name",
    "verify_phase7_perturbation_support",
]
