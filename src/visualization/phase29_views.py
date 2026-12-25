"""Read-only Phase 27-29 data loaders, filters, modality-separated details, and exports.

Uses repository-relative paths resolved from ``config.settings.get_settings()`` and never
recalculates or mutates Phase 29 scores, confidence tiers, or CellGemma weights.
"""

from __future__ import annotations

import json
import re
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import pandas as pd

from config.settings import get_settings

CORE5_ANTIGENS: tuple[str, ...] = ("CD19", "CD22", "MS4A1", "CD33", "CD276")
CONFIDENCE_TIERS: tuple[str, ...] = ("HIGH", "MODERATE", "LOW", "INSUFFICIENT_EVIDENCE")
EVIDENCE_TYPES: tuple[str, ...] = (
    "DIRECT_DRUG_TO_ANTIGEN_RNA",
    "INDIRECT_CHEMBL_TARGET_TO_ANTIGEN_HYPOTHESIS",
)

CHEMBL_ID_RE = re.compile(r"^CHEMBL\d+$")

REQUIRED_P29_FILES: dict[str, str] = {
    "prioritization": "phase29/phase29_candidate_prioritization.csv",
    "hypotheses": "phase29/phase29_drug_target_antigen_hypotheses.csv",
    "watchlist": "phase29/phase29_adverse_and_unresolved_watchlist.csv",
}

OPTIONAL_SUPPORT_FILES: dict[str, str] = {
    "rna_evidence": "phase29/phase29_rna_evidence.csv",
    "protein_evidence": "phase29/phase29_surface_and_total_protein_evidence.csv",
    "chembl_evidence": "phase29/phase29_chembl_drug_target_evidence.csv",
    "cellgemma_emissions": "phase29/phase29_cellgemma_technical_emissions.csv",
    "safety_context": "phase29/phase29_cohort_safety_context.csv",
    "phase28_target_qc": "phase28/phase28_target_qc.csv",
    "phase28_qc_summary": "phase28/phase28_qc_summary.json",
}

PHASE35_SUPPLEMENTAL_GENES: tuple[str, ...] = ("CD33", "CD38", "GPNMB")

PHASE35_SUPPLEMENTAL_LABELS: tuple[str, ...] = (
    "BASELINE ONLY",
    "NOT POST-TREATMENT",
    "NOT CLINICALLY VALIDATED",
)

PHASE35_SUPPLEMENTAL_FILES: dict[str, str] = {
    "safety_summary": "phase35/phase35_safety_summary.csv",
    "gtex_v8": "phase35/phase35_gtex_v8_tissue_expression.csv",
    "hpa_evidence": "phase35/phase35_hpa_safety_evidence.csv",
    "depmap_cn": "phase35/phase35_depmap_cn_safety_context.csv",
    "gse302493_abseq": "phase34/gse302493_baseline_abseq_rna_concordance.csv",
    "gse302493_summary": "phase34/gse302493_baseline_summary.json",
}

EXPECTED_PHASE29_COUNTS: dict[str, int] = {
    "total_hypotheses": 296,
    "prioritization_rows": 285,
    "watchlist_rows": 11,
    "resolved_queue_drugs": 268,
    "HIGH": 0,
    "MODERATE": 2,
    "LOW": 224,
    "INSUFFICIENT_EVIDENCE": 70,
}

DISPLAY_RANKING_COLUMNS: tuple[str, ...] = (
    "priority_rank",
    "hypothesis_id",
    "compound_name",
    "molecule_chembl_id",
    "target_antigen",
    "conservative_score_0_to_0_70",
    "confidence_tier",
    "hypothesis_direction_role",
    "hypothesis_path_type",
    "linked_intermediate_target",
    "supporting_rna_datasets",
    "rna_modalities_present",
    "per_line_rna_summary",
    "n_independent_rna_up_datasets",
    "welch_fdr_kopn8",
    "same_dataset_cd19_or_cd22_down",
    "best_human_pchembl",
    "n_human_pchembl_records",
    "mechanisms_of_action",
    "collateral_risk_class",
    "collateral_risk_score",
    "uncertainty_flags",
    "cellgemma_weight",
    "post_treatment_surface_protein_status",
    "car_t_efficacy_claimed",
    "clinical_efficacy_claimed",
)

COMPACT_RANKING_COLUMNS: tuple[str, ...] = (
    "priority_rank",
    "compound_name",
    "molecule_chembl_id",
    "target_antigen",
    "conservative_score_0_to_0_70",
    "confidence_tier",
    "hypothesis_direction_role",
    "supporting_rna_datasets",
    "welch_fdr_kopn8",
    "best_human_pchembl",
    "collateral_risk_class",
    "cellgemma_weight",
    "post_treatment_surface_protein_status",
)

BASELINE_SURFACE_MODALITIES = frozenset({
    "bd_rhapsody_citeseq_abseq_clr",
    "lcms_surfaceome_biotin_log2",
})
BASELINE_TOTAL_LYSATE_MODALITIES = frozenset({"lcms_total_lysate_proteomics"})
UNPROCESSED_OR_MISSING_PROTEIN_MODALITIES = frozenset({
    "abseq_raw_archive_unprocessed_in_p29",
    "flow_cytometry_or_post_tx_abseq_missing",
})


@dataclass
class Phase29Bundle:
    """Container for authoritative Phase 27-29 tables loaded strictly read-only."""

    reports_rel_prefix: str
    prioritization: pd.DataFrame | None = None
    hypotheses: pd.DataFrame | None = None
    watchlist: pd.DataFrame | None = None
    rna_evidence: pd.DataFrame | None = None
    protein_evidence: pd.DataFrame | None = None
    chembl_evidence: pd.DataFrame | None = None
    cellgemma_emissions: pd.DataFrame | None = None
    safety_context: pd.DataFrame | None = None
    phase28_target_qc: pd.DataFrame | None = None
    phase28_qc_summary: dict[str, Any] = field(default_factory=dict)
    missing_required: list[str] = field(default_factory=list)
    missing_optional: list[str] = field(default_factory=list)
    errors: list[str] = field(default_factory=list)

    @property
    def is_ready(self) -> bool:
        return (
            not self.missing_required
            and not self.errors
            and self.prioritization is not None
            and self.hypotheses is not None
            and self.watchlist is not None
        )


@dataclass
class Phase35SupplementalBundle:
    """Strictly read-only supplemental safety and baseline context (never fed into Phase 29 scores)."""

    reports_rel_prefix: str = "reports"
    safety_summary: pd.DataFrame | None = None
    gtex_v8: pd.DataFrame | None = None
    hpa_evidence: pd.DataFrame | None = None
    depmap_cn: pd.DataFrame | None = None
    gse302493_abseq: pd.DataFrame | None = None
    gse302493_summary: dict[str, Any] = field(default_factory=dict)
    missing_files: list[str] = field(default_factory=list)
    errors: list[str] = field(default_factory=list)
    phase29_score_impact: str = "NONE_READ_ONLY_SEPARATE_SUPPLEMENTAL"
    status_labels: tuple[str, ...] = PHASE35_SUPPLEMENTAL_LABELS

    @property
    def is_any_ready(self) -> bool:
        return any(
            obj is not None
            for obj in (
                self.safety_summary,
                self.gtex_v8,
                self.hpa_evidence,
                self.depmap_cn,
                self.gse302493_abseq,
            )
        )

    @property
    def is_complete(self) -> bool:
        return not self.missing_files and not self.errors and self.is_any_ready


def load_phase35_supplemental_bundle(reports_dir: Path | None = None) -> Phase35SupplementalBundle:
    """Load isolated Phase 35 safety tables and Phase 34 GSE302493 baseline AbSeq/RNA files."""
    rep_dir = resolve_reports_dir(reports_dir)
    bundle = Phase35SupplementalBundle(reports_rel_prefix="reports")

    for attr, rel in PHASE35_SUPPLEMENTAL_FILES.items():
        fp = rep_dir / rel
        if not fp.exists():
            bundle.missing_files.append(f"reports/{rel}")
            continue
        try:
            if rel.endswith(".json"):
                setattr(bundle, attr, json.loads(fp.read_text(encoding="utf-8")))
            else:
                setattr(bundle, attr, _read_csv_safe(fp))
        except Exception as exc:  # pragma: no cover - defensive read guard
            bundle.errors.append(f"Failed to read reports/{rel}: {exc}")

    return bundle


def filter_supplemental_by_genes(
    df: pd.DataFrame | None,
    genes: list[str] | tuple[str, ...] | None,
) -> pd.DataFrame:
    """Filter a supplemental evidence table by ``gene_symbol`` without modifying values or NaNs."""
    if df is None or df.empty:
        return pd.DataFrame()
    if genes is None:
        return df.copy()
    if "gene_symbol" not in df.columns:
        return df.copy()
    allowed = {str(g).strip().upper() for g in genes}
    return df[df["gene_symbol"].astype(str).str.strip().str.upper().isin(allowed)].reset_index(drop=True)


def resolve_reports_dir(reports_dir: Path | None = None) -> Path:
    """Return the configured repository ``reports/`` directory without hardcoded user paths."""
    if reports_dir is not None:
        return Path(reports_dir)
    return get_settings().reports_dir


def _read_csv_safe(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, low_memory=False)


def load_phase29_bundle(reports_dir: Path | None = None) -> Phase29Bundle:
    """Load the three required authoritative Phase 29 CSVs plus optional evidence tables."""
    rep_dir = resolve_reports_dir(reports_dir)
    bundle = Phase29Bundle(reports_rel_prefix="reports")

    for attr, rel in REQUIRED_P29_FILES.items():
        fp = rep_dir / rel
        if not fp.exists():
            bundle.missing_required.append(f"reports/{rel}")
            continue
        try:
            setattr(bundle, attr, _read_csv_safe(fp))
        except Exception as exc:  # pragma: no cover - defensive read guard
            bundle.errors.append(f"Failed to read reports/{rel}: {exc}")

    for attr, rel in OPTIONAL_SUPPORT_FILES.items():
        fp = rep_dir / rel
        if not fp.exists():
            bundle.missing_optional.append(f"reports/{rel}")
            continue
        try:
            if rel.endswith(".json"):
                setattr(bundle, attr, json.loads(fp.read_text(encoding="utf-8")))
            else:
                setattr(bundle, attr, _read_csv_safe(fp))
        except Exception as exc:  # pragma: no cover - defensive read guard
            bundle.errors.append(f"Failed to read reports/{rel}: {exc}")

    return bundle


def _count_real_chembl_ids(series: pd.Series) -> int:
    vals = series.dropna().astype(str).str.strip()
    return len({v for v in vals if CHEMBL_ID_RE.match(v)})


def compute_phase29_summary(bundle: Phase29Bundle) -> dict[str, Any]:
    """Derive live summary counts directly from the authoritative Phase 29 CSVs."""
    if not bundle.is_ready:
        return {
            "ready": False,
            "matches_expected_invariants": False,
            "discrepancies": ["Required Phase 29 CSVs are missing or unreadable."],
        }

    assert bundle.prioritization is not None
    assert bundle.hypotheses is not None
    assert bundle.watchlist is not None

    prio = bundle.prioritization
    wl = bundle.watchlist
    hyp = bundle.hypotheses
    combined = pd.concat([prio, wl], ignore_index=True)

    tier_counts_all = {
        t: int((combined["confidence_tier"].astype(str) == t).sum())
        for t in CONFIDENCE_TIERS
    }
    tier_counts_prio = {
        t: int((prio["confidence_tier"].astype(str) == t).sum())
        for t in CONFIDENCE_TIERS
    }
    tier_counts_wl = {
        t: int((wl["confidence_tier"].astype(str) == t).sum())
        for t in CONFIDENCE_TIERS
    }

    actual: dict[str, Any] = {
        "ready": True,
        "total_hypotheses": int(len(hyp)),
        "combined_queue_plus_watchlist": int(len(combined)),
        "prioritization_rows": int(len(prio)),
        "watchlist_rows": int(len(wl)),
        "resolved_queue_drugs": _count_real_chembl_ids(prio["molecule_chembl_id"]),
        "watchlist_unique_drugs": int(wl["compound_name_norm"].dropna().astype(str).nunique()),
        "core5_antigens_present": sorted(prio["target_antigen"].dropna().astype(str).unique().tolist()),
        "HIGH": tier_counts_all["HIGH"],
        "MODERATE": tier_counts_all["MODERATE"],
        "LOW": tier_counts_all["LOW"],
        "INSUFFICIENT_EVIDENCE": tier_counts_all["INSUFFICIENT_EVIDENCE"],
        "tier_counts_queue": tier_counts_prio,
        "tier_counts_watchlist": tier_counts_wl,
        "max_cellgemma_weight": float(pd.to_numeric(combined["cellgemma_weight"], errors="coerce").fillna(0.0).max()),
        "post_treatment_surface_statuses": sorted(
            combined["post_treatment_surface_protein_status"].dropna().astype(str).unique().tolist()
        ),
        "queue_watchlist_id_overlap": int(
            len(set(prio["hypothesis_id"].astype(str)) & set(wl["hypothesis_id"].astype(str)))
        ),
    }

    discrepancies: list[str] = []
    for key, exp in EXPECTED_PHASE29_COUNTS.items():
        if actual.get(key) != exp:
            discrepancies.append(f"{key}: expected {exp}, observed {actual.get(key)}")
    if actual["combined_queue_plus_watchlist"] != actual["total_hypotheses"]:
        discrepancies.append(
            f"queue + watchlist ({actual['combined_queue_plus_watchlist']}) != hypotheses ({actual['total_hypotheses']})"
        )
    if actual["max_cellgemma_weight"] != 0.0:
        discrepancies.append(f"cellgemma_weight must be 0.0, observed {actual['max_cellgemma_weight']}")
    if actual["queue_watchlist_id_overlap"] != 0:
        discrepancies.append(f"queue and watchlist share {actual['queue_watchlist_id_overlap']} hypothesis_id(s)")

    actual["matches_expected_invariants"] = len(discrepancies) == 0
    actual["discrepancies"] = discrepancies
    return actual


def available_risk_statuses(df: pd.DataFrame) -> list[str]:
    """Return sorted collateral risk status values present in the given table."""
    if df is None or df.empty or "collateral_risk_class" not in df.columns:
        return []
    return sorted(df["collateral_risk_class"].fillna("UNKNOWN").astype(str).unique().tolist())


def filter_prioritization_df(
    df: pd.DataFrame,
    *,
    antigens: list[str] | tuple[str, ...] | None = None,
    drug_query: str = "",
    confidence_tiers: list[str] | tuple[str, ...] | None = None,
    evidence_types: list[str] | tuple[str, ...] | None = None,
    risk_statuses: list[str] | tuple[str, ...] | None = None,
    same_dataset_down_only: bool = False,
) -> pd.DataFrame:
    """Filter the prioritization queue without altering Phase 29 ranks or scores."""
    out = df.copy()
    if out.empty:
        return out

    if antigens is not None:
        allowed_ag = {str(a).strip().upper() for a in antigens}
        out = out[out["target_antigen"].astype(str).str.strip().str.upper().isin(allowed_ag)]

    q = str(drug_query or "").strip().lower()
    if q:
        name_hit = out["compound_name"].fillna("").astype(str).str.lower().str.contains(q, regex=False)
        norm_hit = out["compound_name_norm"].fillna("").astype(str).str.lower().str.contains(q, regex=False)
        id_hit = out["molecule_chembl_id"].fillna("").astype(str).str.lower().str.contains(q, regex=False)
        out = out[name_hit | norm_hit | id_hit]

    if confidence_tiers is not None:
        allowed_t = {str(t).strip() for t in confidence_tiers}
        out = out[out["confidence_tier"].astype(str).str.strip().isin(allowed_t)]

    if evidence_types is not None:
        allowed_e = {str(e).strip() for e in evidence_types}
        out = out[out["hypothesis_path_type"].astype(str).str.strip().isin(allowed_e)]

    if risk_statuses is not None:
        allowed_r = {str(r).strip() for r in risk_statuses}
        out = out[out["collateral_risk_class"].fillna("UNKNOWN").astype(str).str.strip().isin(allowed_r)]

    if same_dataset_down_only and "same_dataset_cd19_or_cd22_down" in out.columns:
        out = out[out["same_dataset_cd19_or_cd22_down"].astype(str).str.lower() == "true"]

    if "priority_rank" in out.columns:
        out = out.assign(_sort_rank=pd.to_numeric(out["priority_rank"], errors="coerce"))
        out = out.sort_values("_sort_rank", kind="mergesort").drop(columns=["_sort_rank"])
    return out.reset_index(drop=True)


def filter_watchlist_df(
    wl_df: pd.DataFrame,
    *,
    antigens: list[str] | tuple[str, ...] | None = None,
    drug_query: str = "",
    confidence_tiers: list[str] | tuple[str, ...] | None = None,
    evidence_types: list[str] | tuple[str, ...] | None = None,
    risk_statuses: list[str] | tuple[str, ...] | None = None,
    same_dataset_down_only: bool = False,
) -> pd.DataFrame:
    """Filter the quarantined adverse/unresolved watchlist separately from the queue."""
    out = wl_df.copy()
    if out.empty:
        return out

    if antigens is not None:
        allowed_ag = {str(a).strip().upper() for a in antigens}
        out = out[out["target_antigen"].astype(str).str.strip().str.upper().isin(allowed_ag)]

    q = str(drug_query or "").strip().lower()
    if q:
        name_hit = out["compound_name"].fillna("").astype(str).str.lower().str.contains(q, regex=False)
        norm_hit = out["compound_name_norm"].fillna("").astype(str).str.lower().str.contains(q, regex=False)
        id_hit = out["molecule_chembl_id"].fillna("").astype(str).str.lower().str.contains(q, regex=False)
        out = out[name_hit | norm_hit | id_hit]

    if confidence_tiers is not None:
        allowed_t = {str(t).strip() for t in confidence_tiers}
        out = out[out["confidence_tier"].astype(str).str.strip().isin(allowed_t)]

    if evidence_types is not None:
        allowed_e = {str(e).strip() for e in evidence_types}
        out = out[out["hypothesis_path_type"].astype(str).str.strip().isin(allowed_e)]

    if risk_statuses is not None and "collateral_risk_class" in out.columns:
        allowed_r = {str(r).strip() for r in risk_statuses}
        out = out[out["collateral_risk_class"].fillna("UNKNOWN").astype(str).str.strip().isin(allowed_r)]

    if same_dataset_down_only and "same_dataset_cd19_or_cd22_down" in out.columns:
        out = out[out["same_dataset_cd19_or_cd22_down"].astype(str).str.lower() == "true"]

    if "watchlist_rank" in out.columns:
        out = out.assign(_sort_rank=pd.to_numeric(out["watchlist_rank"], errors="coerce"))
        out = out.sort_values("_sort_rank", kind="mergesort").drop(columns=["_sort_rank"])
    return out.reset_index(drop=True)


def _split_flags(raw: Any) -> list[str]:
    if raw is None or pd.isna(raw):
        return []
    return [tok.strip() for tok in str(raw).split(";") if tok.strip() and tok.strip().lower() != "none"]


def build_candidate_evidence_detail(bundle: Phase29Bundle, row: pd.Series) -> dict[str, Any]:
    """Assemble strictly modality-separated evidence details for a single hypothesis row."""
    compound_norm = str(row.get("compound_name_norm", "")).strip()
    antigen = str(row.get("target_antigen", "")).strip()
    path_type = str(row.get("hypothesis_path_type", "")).strip()
    inter_target = str(row.get("linked_intermediate_target", "")).strip()

    # 1. RNA evidence (never fabricated for indirect target-only hypotheses)
    rna_df = pd.DataFrame()
    rna_note = ""
    if bundle.rna_evidence is not None:
        if path_type == "DIRECT_DRUG_TO_ANTIGEN_RNA":
            sub = bundle.rna_evidence[
                (bundle.rna_evidence["compound_or_target_norm"].astype(str).str.strip() == compound_norm)
                & (bundle.rna_evidence["target_gene"].astype(str).str.strip() == antigen)
            ].copy()
            rna_df = sub.reset_index(drop=True)
            if rna_df.empty:
                rna_note = (
                    "No matching drug-treatment RNA rows found in phase29_rna_evidence.csv "
                    "for this compound-antigen pair."
                )
        else:
            rna_note = (
                "No direct B-ALL drug-treatment RNA perturbation evidence exists for this "
                "indirect ChEMBL target hypothesis."
            )
    else:
        rna_note = "Optional file reports/phase29/phase29_rna_evidence.csv is unavailable."

    # 2. Protein evidence strictly partitioned by compartment / assay timing
    baseline_surface = pd.DataFrame()
    baseline_total = pd.DataFrame()
    unprocessed_or_missing = pd.DataFrame()
    if bundle.protein_evidence is not None:
        p_sub = bundle.protein_evidence[
            bundle.protein_evidence["gene_symbol"].astype(str).str.strip() == antigen
        ].copy()
        baseline_surface = p_sub[
            p_sub["modality_platform"].astype(str).isin(BASELINE_SURFACE_MODALITIES)
        ].reset_index(drop=True)
        baseline_total = p_sub[
            p_sub["modality_platform"].astype(str).isin(BASELINE_TOTAL_LYSATE_MODALITIES)
        ].reset_index(drop=True)
        unprocessed_or_missing = p_sub[
            p_sub["modality_platform"].astype(str).isin(UNPROCESSED_OR_MISSING_PROTEIN_MODALITIES)
        ].reset_index(drop=True)

    # 3. ChEMBL primary-target evidence (never direct antigen binding unless target == antigen)
    chembl_df = pd.DataFrame()
    if bundle.chembl_evidence is not None:
        c_sub = bundle.chembl_evidence[
            bundle.chembl_evidence["compound_name_norm"].astype(str).str.strip() == compound_norm
        ].copy()
        if path_type != "DIRECT_DRUG_TO_ANTIGEN_RNA" and inter_target and inter_target != "COHORT_DRUG_MULTI_TARGET":
            narrowed = c_sub[c_sub["linked_target_gene"].astype(str).str.strip() == inter_target]
            chembl_df = (narrowed if not narrowed.empty else c_sub).reset_index(drop=True)
        else:
            chembl_df = c_sub.reset_index(drop=True)

    # 4. Normal-tissue safety & DepMap CN baseline context
    safety_genes = [antigen]
    if inter_target and inter_target not in ("COHORT_DRUG_MULTI_TARGET", antigen):
        safety_genes.append(inter_target)
    safety_df = pd.DataFrame()
    if bundle.safety_context is not None:
        safety_df = bundle.safety_context[
            bundle.safety_context["gene_symbol"].astype(str).str.strip().isin(safety_genes)
        ].reset_index(drop=True)

    # 5. CellGemma Stage 1 technical emissions (weight strictly 0.0; filter out NOT_EMITTED placeholder rows)
    cg_antigen_df = pd.DataFrame()
    cg_inter_df = pd.DataFrame()
    p28_qc_rows = pd.DataFrame()
    cg_emission_status = "NOT_AVAILABLE"
    cg_antigen_rank_tok: str | None = None
    if bundle.cellgemma_emissions is not None:
        raw_ag = bundle.cellgemma_emissions[
            bundle.cellgemma_emissions["emitted_gene"].astype(str).str.strip() == antigen
        ].copy()
        is_placeholder = raw_ag["emission_direction"].astype(str).str.strip() == "NOT_EMITTED_0_OF_17"
        cg_antigen_df = raw_ag[~is_placeholder].reset_index(drop=True)
        if not cg_antigen_df.empty:
            cg_emission_status = f"EMITTED_TECHNICAL_ONLY_{len(cg_antigen_df)}_OF_17"
        else:
            cg_emission_status = "NOT_EMITTED_0_OF_17"
            if not raw_ag.empty and "emitted_gene_rank_tok_source" in raw_ag.columns:
                rk_val = raw_ag.iloc[0]["emitted_gene_rank_tok_source"]
                if pd.notna(rk_val):
                    try:
                        cg_antigen_rank_tok = str(int(float(rk_val)))
                    except (ValueError, TypeError):
                        cg_antigen_rank_tok = str(rk_val).strip()

        if inter_target and inter_target not in ("COHORT_DRUG_MULTI_TARGET", antigen):
            raw_int = bundle.cellgemma_emissions[
                bundle.cellgemma_emissions["emitted_gene"].astype(str).str.strip() == inter_target
            ].copy()
            int_placeholder = raw_int["emission_direction"].astype(str).str.strip() == "NOT_EMITTED_0_OF_17"
            cg_inter_df = raw_int[~int_placeholder].reset_index(drop=True)

        if bundle.phase28_target_qc is not None:
            combined_em = pd.concat([cg_antigen_df, cg_inter_df], ignore_index=True)
            if not combined_em.empty:
                emitting_targets = set(combined_em["perturbation_target_library"].dropna().astype(str).tolist())
                if emitting_targets:
                    p28_qc_rows = bundle.phase28_target_qc[
                        bundle.phase28_target_qc["library_target_symbol"].astype(str).isin(emitting_targets)
                    ].reset_index(drop=True)

    return {
        "hypothesis_id": str(row.get("hypothesis_id", "")),
        "compound_name": str(row.get("compound_name", "")),
        "molecule_chembl_id": str(row.get("molecule_chembl_id", "")),
        "target_antigen": antigen,
        "confidence_tier": str(row.get("confidence_tier", "")),
        "score": float(row["conservative_score_0_to_0_70"]) if pd.notna(row.get("conservative_score_0_to_0_70")) else None,
        "cellgemma_weight": float(row["cellgemma_weight"]) if pd.notna(row.get("cellgemma_weight")) else 0.0,
        "b_all_decoder_matched": bool(row.get("b_all_decoder_matched", False)),
        "experimental_validation_status": (
            "NOT_EXPERIMENTALLY_MEASURED (0 post-treatment surface-protein assays; "
            "0 CAR-T cytolysis/efficacy assays)"
        ),
        "rna_evidence": rna_df,
        "rna_note": rna_note,
        "baseline_surface_protein": baseline_surface,
        "baseline_total_lysate_protein": baseline_total,
        "post_tx_or_unprocessed_protein": unprocessed_or_missing,
        "chembl_evidence": chembl_df,
        "safety_context": safety_df,
        "cellgemma_antigen_emissions": cg_antigen_df,
        "cellgemma_emission_status": cg_emission_status,
        "cellgemma_antigen_rank_tok_source": cg_antigen_rank_tok,
        "cellgemma_intermediate_emissions": cg_inter_df,
        "phase28_target_qc_rows": p28_qc_rows,
        "phase28_qc_summary": bundle.phase28_qc_summary or {},
        "uncertainty_flags": _split_flags(row.get("uncertainty_flags")),
        "on_watchlist": bool(row.get("on_adverse_or_unresolved_watchlist", False)),
        "same_dataset_cd19_or_cd22_down": bool(row.get("same_dataset_cd19_or_cd22_down", False)),
        "same_dataset_cd19_or_cd22_down_detail": str(row.get("same_dataset_cd19_or_cd22_down_detail", "none")),
        "welch_fdr_kopn8": row.get("welch_fdr_kopn8"),
        "chembl_bioactivity_scope": str(
            row.get("chembl_bioactivity_scope", "biochemical_potency_primary_drug_target_not_direct_antigen_binding")
        ),
    }


def format_ranking_export_df(df: pd.DataFrame) -> pd.DataFrame:
    """Select authoritative display/export columns without altering any scores."""
    cols = [c for c in DISPLAY_RANKING_COLUMNS if c in df.columns]
    return df[cols].copy()


def _md_escape(val: Any) -> str:
    if val is None or (isinstance(val, float) and pd.isna(val)):
        return ""
    return str(val).replace("|", "\\|").replace("\n", " ").strip()


def build_markdown_export(
    filtered_df: pd.DataFrame,
    *,
    filters_applied: dict[str, Any],
    summary: dict[str, Any],
    watchlist_count_visible: int = 0,
) -> str:
    """Build an auditable Markdown report of the filtered Phase 29 ranking."""
    ts = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    export_df = format_ranking_export_df(filtered_df)

    lines: list[str] = [
        "# Phase 29 Filtered Drug-Antigen Prioritization Export",
        "",
        f"**Exported UTC:** `{ts}`  ",
        "**Authoritative Source Files:**",
        "- `reports/phase29/phase29_candidate_prioritization.csv`",
        "- `reports/phase29/phase29_drug_target_antigen_hypotheses.csv`",
        "- `reports/phase29/phase29_adverse_and_unresolved_watchlist.csv`",
        "- `reports/phase28/phase28_qc_summary.json`",
        "",
        "## Scientific Boundaries & Evidence Limitations",
        "- **Hypothesis-generating computational output only:** Zero candidates represent experimentally validated antigen restoration.",
        "- **Post-treatment surface-protein restoration:** `NOT_EXPERIMENTALLY_MEASURED` (`0` assays).",
        "- **CAR-T cytolysis / clinical efficacy validation:** `NOT_PERFORMED` (`0` assays).",
        "- **CellGemma technical emissions:** `0/13` official `ExpressionDecoder` checkpoints match B-ALL; `cellgemma_weight = 0.0`.",
        "- **Modality separation:** RNA shifts do NOT prove surface-protein restoration; baseline surface assays (`Mendeley`, `PXD016800`) are NOT post-treatment rescue; `CCLE_PROTEOMICS_2020` is total whole-cell lysate (NOT surface protein).",
        "- **ChEMBL scope:** Biochemical potency (`pChEMBL`) reflects primary drug-target binding (`HDAC`, `GR`, etc.), NOT direct antigen binding unless target == antigen.",
        "- **Watchlist quarantine:** The `11` adverse/discordant/checkpoint/unresolved watchlist rows are intentionally excluded from the prioritization queue.",
        "",
        "## Authoritative Unfiltered Summary",
        f"- Total hypotheses: `{summary.get('total_hypotheses', 'N/A')}` (`{summary.get('prioritization_rows', 'N/A')}` queue + `{summary.get('watchlist_rows', 'N/A')}` watchlist)",
        f"- Resolved unique queue drugs: `{summary.get('resolved_queue_drugs', 'N/A')}`",
        f"- Confidence tiers: `HIGH = {summary.get('HIGH', 'N/A')}`, `MODERATE = {summary.get('MODERATE', 'N/A')}`, `LOW = {summary.get('LOW', 'N/A')}`, `INSUFFICIENT_EVIDENCE = {summary.get('INSUFFICIENT_EVIDENCE', 'N/A')}`",
        f"- Filtered queue rows exported: `{len(export_df)}` (matching watchlist rows kept separate: `{watchlist_count_visible}`)",
        "",
        "## Active Filters",
    ]
    for k, v in filters_applied.items():
        lines.append(f"- **{k}:** `{v}`")

    lines.extend(["", "## Filtered Prioritization Queue", ""])
    if export_df.empty:
        lines.append("_No prioritization queue rows matched the active filters._")
    else:
        hdr_cols = [
            "priority_rank",
            "hypothesis_id",
            "compound_name",
            "molecule_chembl_id",
            "target_antigen",
            "conservative_score_0_to_0_70",
            "confidence_tier",
            "hypothesis_direction_role",
            "hypothesis_path_type",
            "supporting_rna_datasets",
            "per_line_rna_summary",
            "n_independent_rna_up_datasets",
            "welch_fdr_kopn8",
            "same_dataset_cd19_or_cd22_down",
            "best_human_pchembl",
            "collateral_risk_class",
            "uncertainty_flags",
        ]
        use_cols = [c for c in hdr_cols if c in export_df.columns]
        lines.append("| " + " | ".join(use_cols) + " |")
        lines.append("| " + " | ".join(["---"] * len(use_cols)) + " |")
        for _, r in export_df.iterrows():
            lines.append("| " + " | ".join(_md_escape(r[c]) for c in use_cols) + " |")

    lines.append("")
    return "\n".join(lines)
