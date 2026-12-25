"""Authoritative Phase 37 input schemas aligned with Phase 36 wet-lab handoff templates."""

from __future__ import annotations

from dataclasses import dataclass, field

PRIMARY_DRUG_NORM = "PANOBINOSTAT"
PRIMARY_TARGET_ANTIGENS: tuple[str, ...] = ("CD22", "MS4A1")
SECONDARY_ANTIGENS: tuple[str, ...] = ("CD19", "CD33", "CD276", "CD79A", "CD72")
ALL_MONITORED_ANTIGENS: tuple[str, ...] = PRIMARY_TARGET_ANTIGENS + SECONDARY_ANTIGENS

PRIMARY_HYPOTHESES: tuple[tuple[str, str], ...] = (
    ("Panobinostat", "CD22"),
    ("Panobinostat", "MS4A1"),
)

ALLOWED_PROVENANCE_CLASSES: frozenset[str] = frozenset({
    "REAL_EXPERIMENTAL_DATA",
    "SYNTHETIC_TEST_FIXTURE",
})

CANONICAL_CELL_LINE_MAP: dict[str, str] = {
    "KOPN8": "KOPN-8",
    "KOPN-8": "KOPN-8",
    "NALM6": "NALM6",
    "NALM-6": "NALM6",
    "REH": "REH",
    "SEM": "SEM",
}

OUTCOME_LABELS: tuple[str, ...] = (
    "SUCCESS",
    "PARTIAL_SUCCESS",
    "FAILURE",
    "INSUFFICIENT_DATA",
)

# Pre-registered Phase 36 numeric thresholds
VIABILITY_MIN_PCT: float = 70.0
QPCR_TECH_SD_MAX: float = 0.3
FLOW_MIN_LIVE_SINGLETS: int = 10_000
RNA_LOG2FC_MIN: float = 0.585          # >= 1.5x upregulation
SURFACE_MESF_LOG2FC_MIN: float = 0.585 # >= 1.5x background-subtracted MESF
SURFACE_PCT_POS_DELTA_MIN: float = 20.0 # >= +20 percentage points
COLLATERAL_LOSS_PCT_THRESHOLD: float = 25.0 # >= 25% drop (ratio <= 0.75)
CD276_SURGE_FOLD_THRESHOLD: float = 2.0
ALPHA_FDR: float = 0.05
MIN_BIO_REPS_FOR_TEST: int = 3
POWERED_BIO_REPS_FOR_FAILURE: int = 4
CART_MIN_DONORS: int = 2
KO_NEG_MAX_EXCESS_LYSIS_PP: float = 10.0

VEHICLE_CONDITION_ALIASES: frozenset[str] = frozenset({
    "VEH-DMSO",
    "VEH_DMSO",
    "VEHICLE",
    "DMSO",
})
TREATED_PANO_ALIASES: frozenset[str] = frozenset({
    "PANO",
    "PANOBINOSTAT",
})
UNTREATED_ALIASES: frozenset[str] = frozenset({
    "UNT",
    "UNTREATED",
})
KO_NEG_CONDITION_ALIASES: frozenset[str] = frozenset({
    "KO-NEG",
    "KO_NEG",
    "ANTIGEN_KO",
})


@dataclass(frozen=True)
class FileSchema:
    """Validation specification for a single Phase 36/37 CSV handoff file."""

    filename: str
    required: bool
    mandatory_columns: tuple[str, ...]
    optional_columns: tuple[str, ...] = ()
    numeric_columns: tuple[str, ...] = ()
    boolean_columns: tuple[str, ...] = ()
    integer_columns: tuple[str, ...] = ()
    primary_key: tuple[str, ...] = ()
    units: dict[str, str] = field(default_factory=dict)
    description: str = ""


INPUT_FILE_SCHEMAS: dict[str, FileSchema] = {
    "sample_tracking_log": FileSchema(
        filename="sample_tracking_log.csv",
        required=True,
        mandatory_columns=(
            "blind_run_id",
            "sample_id",
            "pairing_id",
            "cell_line",
            "passage",
            "batch_id",
            "bio_rep_id",
            "condition",
            "dose_nM",
            "time_h",
            "washout_h",
            "drug_lot",
            "dmso_pct",
            "plate_well",
            "operator",
            "date_utc",
            "qc_pass_flag",
            "notes",
        ),
        optional_columns=("data_origin", "is_ko_neg_target"),
        numeric_columns=("dose_nM", "time_h", "washout_h", "dmso_pct"),
        boolean_columns=("qc_pass_flag",),
        integer_columns=("passage",),
        primary_key=("sample_id",),
        units={"dose_nM": "nM", "time_h": "hours", "washout_h": "hours", "dmso_pct": "% v/v"},
        description="Master sample-tracking metadata table linking all downstream assay files.",
    ),
    "rna_rtqpcr_results": FileSchema(
        filename="rna_rtqpcr_results.csv",
        required=True,
        mandatory_columns=(
            "blind_run_id",
            "sample_id",
            "pairing_id",
            "cell_line",
            "bio_rep_id",
            "condition",
            "dose_nM",
            "time_h",
            "gene_symbol",
            "tech_rep_cq_1",
            "tech_rep_cq_2",
            "tech_rep_cq_3",
            "mean_cq",
            "sd_cq",
            "ref_geomean_cq",
            "delta_cq",
            "undetermined_flag",
            "qc_notes",
        ),
        optional_columns=("reference_genes", "primer_efficiency_pct", "is_reference_gene"),
        numeric_columns=(
            "dose_nM",
            "time_h",
            "tech_rep_cq_1",
            "tech_rep_cq_2",
            "tech_rep_cq_3",
            "mean_cq",
            "sd_cq",
            "ref_geomean_cq",
            "delta_cq",
        ),
        boolean_columns=("undetermined_flag",),
        primary_key=("sample_id", "gene_symbol"),
        units={"tech_rep_cq_1": "Cq", "mean_cq": "Cq", "sd_cq": "Cq", "ref_geomean_cq": "Cq", "delta_cq": "dCq"},
        description="Tier A RT-qPCR results (separate from surface protein and functional assays).",
    ),
    "surface_flow_results": FileSchema(
        filename="surface_flow_results.csv",
        required=True,
        mandatory_columns=(
            "blind_run_id",
            "sample_id",
            "pairing_id",
            "cell_line",
            "bio_rep_id",
            "condition",
            "dose_nM",
            "time_h",
            "washout_h",
            "target_antigen",
            "antibody_clone",
            "fluorophore",
            "live_singlet_events",
            "pct_positive_fmo",
            "gmfi_raw",
            "gmfi_isotype_or_fmo",
            "mesf_bgsub",
            "median_fsc_a",
            "fsc_normalized_density_index",
            "fcs_filename",
            "fcs_sha256",
            "qc_notes",
        ),
        optional_columns=(
            "viability_dye_gated",
            "singlet_gated",
            "fmo_control_present",
            "isotype_control_present",
            "ab_pos_control_pass",
            "ko_neg_control_pass",
            "compensation_applied",
            "mesf_calibration_performed",
        ),
        numeric_columns=(
            "dose_nM",
            "time_h",
            "washout_h",
            "pct_positive_fmo",
            "gmfi_raw",
            "gmfi_isotype_or_fmo",
            "mesf_bgsub",
            "median_fsc_a",
            "fsc_normalized_density_index",
        ),
        integer_columns=("live_singlet_events",),
        primary_key=("sample_id", "target_antigen", "antibody_clone"),
        units={
            "pct_positive_fmo": "%",
            "gmfi_raw": "MFI",
            "gmfi_isotype_or_fmo": "MFI",
            "mesf_bgsub": "MESF",
            "median_fsc_a": "FSC-A",
        },
        description="Tier B calibrated live-singlet surface-protein flow cytometry results.",
    ),
    "cell_health_results": FileSchema(
        filename="cell_health_results.csv",
        required=True,
        mandatory_columns=(
            "blind_run_id",
            "sample_id",
            "pairing_id",
            "cell_line",
            "bio_rep_id",
            "condition",
            "dose_nM",
            "time_h",
            "ctg_pct_vehicle",
            "annv_neg_7aad_neg_pct",
            "early_apop_pct",
            "late_apop_pct",
            "live_cells_per_ml",
            "proliferation_ratio_vs_veh",
            "viability_gate_ge_70_pass",
            "qc_notes",
        ),
        optional_columns=(),
        numeric_columns=(
            "dose_nM",
            "time_h",
            "ctg_pct_vehicle",
            "annv_neg_7aad_neg_pct",
            "early_apop_pct",
            "late_apop_pct",
            "live_cells_per_ml",
            "proliferation_ratio_vs_veh",
        ),
        boolean_columns=("viability_gate_ge_70_pass",),
        primary_key=("sample_id",),
        units={
            "ctg_pct_vehicle": "% of vehicle",
            "annv_neg_7aad_neg_pct": "% live",
            "early_apop_pct": "%",
            "late_apop_pct": "%",
            "live_cells_per_ml": "cells/mL",
        },
        description="Tier C cell viability, apoptosis, and proliferation quality-gate table.",
    ),
    "cart_cytotoxicity_results": FileSchema(
        filename="cart_cytotoxicity_results.csv",
        required=False,
        mandatory_columns=(
            "blind_run_id",
            "sample_id",
            "pairing_id",
            "cell_line",
            "target_antigen",
            "bio_rep_id",
            "donor_id",
            "effector_type",
            "car_transduction_pct",
            "et_ratio",
            "coculture_h",
            "pre_coculture_mesf",
            "pct_specific_lysis",
            "ifng_pg_ml",
            "il2_pg_ml",
            "qc_notes",
        ),
        optional_columns=("is_ko_neg_target", "washout_supernatant_safe"),
        numeric_columns=(
            "car_transduction_pct",
            "coculture_h",
            "pre_coculture_mesf",
            "pct_specific_lysis",
            "ifng_pg_ml",
            "il2_pg_ml",
        ),
        primary_key=("sample_id", "target_antigen", "donor_id", "effector_type", "et_ratio", "coculture_h"),
        units={
            "car_transduction_pct": "% CAR+",
            "pre_coculture_mesf": "MESF",
            "pct_specific_lysis": "%",
            "ifng_pg_ml": "pg/mL",
            "il2_pg_ml": "pg/mL",
        },
        description="Optional Tier D post-washout functional CAR-T cytotoxicity co-culture results.",
    ),
}


def canonical_cell_line(raw: object) -> str:
    """Normalize B-ALL cell-line spelling while preserving unknown strings uppercase."""
    s = str(raw or "").strip().upper()
    return CANONICAL_CELL_LINE_MAP.get(s, s)


def normalize_condition_role(raw: object) -> str:
    """Map condition strings to standardized roles without altering original values."""
    s = str(raw or "").strip().upper()
    if s in VEHICLE_CONDITION_ALIASES or s.startswith("VEH"):
        return "VEHICLE"
    if s in TREATED_PANO_ALIASES or s.startswith("PANO"):
        return "PANOBINOSTAT"
    if s in UNTREATED_ALIASES:
        return "UNTREATED"
    if s in KO_NEG_CONDITION_ALIASES or "KO-NEG" in s or "KO_NEG" in s:
        return "KO_NEG"
    return "OTHER"


def parse_et_ratio(raw: object) -> float | None:
    """Parse E:T ratio strings such as ``'2:1'`` or ``'0.25:1'`` into a numeric ratio."""
    if raw is None:
        return None
    s = str(raw).strip()
    if not s or s.lower() in {"nan", "none", "na"}:
        return None
    if ":" in s:
        parts = s.split(":", 1)
        try:
            num = float(parts[0].strip())
            den = float(parts[1].strip())
            return num / den if den > 0 else None
        except ValueError:
            return None
    try:
        return float(s)
    except ValueError:
        return None
