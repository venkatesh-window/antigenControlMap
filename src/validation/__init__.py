"""Phase 5 B-ALL independent validation and future wet-lab readiness protocol."""

from src.validation.b_all_validation import PHASE5_BALL_COHORTS, run_b_all_independent_validation
from src.validation.phase6_prediction_validation import (
    PHASE6_EXPANDED_COHORTS,
    run_phase6_independent_ball_analyses,
    validate_cellgemma_predictions_against_ball,
)
from src.validation.phase7_statistical_validation import (
    compute_gse191007_pseudobulk_contrasts,
    compute_paired_unit_statistics,
    run_phase7_pseudoreplication_and_cohort_audit,
    validate_phase7_predictions_against_ball,
)
from src.validation.phase8_conventional_benchmark import compute_phase8_conventional_benchmark_and_tradeoffs
from src.validation.phase9_validation_and_ranking import (
    build_phase9_six_antigen_matrices,
    compute_phase9_six_pillar_ranking,
    validate_phase9_predictions_against_ball,
    write_phase9_wetlab_validation_boundary,
)
from src.validation.wetlab_protocol import generate_wetlab_validation_protocol

__all__ = [
    "PHASE5_BALL_COHORTS",
    "PHASE6_EXPANDED_COHORTS",
    "build_phase9_six_antigen_matrices",
    "compute_gse191007_pseudobulk_contrasts",
    "compute_paired_unit_statistics",
    "compute_phase8_conventional_benchmark_and_tradeoffs",
    "compute_phase9_six_pillar_ranking",
    "generate_wetlab_validation_protocol",
    "run_b_all_independent_validation",
    "run_phase6_independent_ball_analyses",
    "run_phase7_pseudoreplication_and_cohort_audit",
    "validate_cellgemma_predictions_against_ball",
    "validate_phase7_predictions_against_ball",
    "validate_phase9_predictions_against_ball",
    "write_phase9_wetlab_validation_boundary",
]
