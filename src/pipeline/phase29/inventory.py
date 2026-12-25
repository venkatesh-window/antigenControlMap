"""Input inventory, constants, availability classification, and SHA-256 provenance for Phase 29."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

from src.pipeline.phase28.qc_analysis import sha256_file, utc_now_iso

ROOT = Path(__file__).resolve().parents[3]
DEFAULT_REPORTS_DIR = ROOT / "reports" / "phase29"
DEFAULT_DOWNLOADS_ZIP = Path(r"C:\Users\gsven\Downloads\phase27_kaggle_cellgemma_outputs.zip")

EXPECTED_MODEL_ID = "google/cellgemma-e4b"
EXPECTED_REVISION = "6212145e0131d3744171739ea5232afc6aaa7c76"

CORE_5_ANTIGENS: tuple[str, ...] = ("CD19", "CD22", "MS4A1", "CD33", "CD276")
EXTENDED_5_ANTIGENS: tuple[str, ...] = ("CD79A", "CD72", "CD81", "CD38", "GPNMB")
ALL_10_ANTIGENS: tuple[str, ...] = CORE_5_ANTIGENS + EXTENDED_5_ANTIGENS
PRIORITY_REGULATORS: tuple[str, ...] = (
    "PAX5",
    "EBF1",
    "IKZF1",
    "ZNF143",
    "NUDT21",
    "SRSF3",
    "SPPL3",
    "BTK",
    "TCF3",
    "PRDX1",
    "STAT1",
    "TMEM131L",
    "CMIP",
    "KLF16",
    "ZC3H11A",
    "MYB",
)

SCIENTIFIC_DISCLAIMER = (
    "Phase 29 integrates existing local computational and published baseline/RNA datasets only. "
    "CellGemma Stage 1 outputs are out-of-context technical token emissions (0/13 B-ALL-matched decoders; "
    "cellgemma_weight = 0.0). RNA changes do NOT prove surface-protein restoration, baseline protein "
    "abundance is NOT post-treatment evidence, total-cell lysate proteomics is NOT surface protein, "
    "and NO candidate receives HIGH confidence or CAR-T efficacy claims."
)

POST_TREATMENT_NOT_MEASURED = "NOT_EXPERIMENTALLY_MEASURED"


@dataclass(frozen=True)
class EvidenceSourceSpec:
    """Metadata specification for one local Phase 29 input source."""

    source_id: str
    layer: str
    rel_or_abs_path: str
    expected_status: str
    is_primary_input: bool
    modality_note: str
    limitation_note: str


def default_input_specs(downloads_zip: Path = DEFAULT_DOWNLOADS_ZIP) -> list[EvidenceSourceSpec]:
    """Return the complete audited list of local Phase 29 input sources."""
    return [
        EvidenceSourceSpec(
            "P27_KAGGLE_OUTPUT_ZIP", "cellgemma_stage1", str(downloads_zip),
            "available_verified", True,
            "Stage 1 raw outputs (google/cellgemma-e4b @ 6212145e0131)",
            "0/13 B-ALL decoders; 11/17 potentially truncated; 6/17 zero-DOWN early stops; immutable.",
        ),
        EvidenceSourceSpec(
            "P28_QC_SUMMARY", "cellgemma_qc", "reports/phase28/phase28_qc_summary.json",
            "available_verified", True, "Phase 28 QC summary JSON", "Technical QC only.",
        ),
        EvidenceSourceSpec(
            "P28_TARGET_QC", "cellgemma_qc", "reports/phase28/phase28_target_qc.csv",
            "available_verified", True, "Per-target Phase 28 QC flags (17 targets)", "Technical QC only.",
        ),
        EvidenceSourceSpec(
            "P28_GENE_FREQ", "cellgemma_qc", "reports/phase28/phase28_gene_frequency.csv",
            "available_verified", True, "Cross-target emitted token frequencies (1,358 genes)", "Technical token emissions only.",
        ),
        EvidenceSourceSpec(
            "P28_PARSING_AUDIT", "cellgemma_qc", "reports/phase28/phase28_parsing_audit.csv",
            "available_verified", True, "113 raw-vs-parsed vocabulary discrepancies", "112 in tokenizer/KG; 1 (-Y in KIAA0922) in none.",
        ),
        EvidenceSourceSpec(
            "P28_DUPLICATE_SYMBOLS", "cellgemma_qc", "reports/phase28/phase28_duplicate_symbols.csv",
            "available_verified", True, "39 duplicate-symbol rows preserved verbatim", "Stochastic repetition artifacts.",
        ),
        EvidenceSourceSpec(
            "P28_TRUNCATION_AUDIT", "cellgemma_qc", "reports/phase28/phase28_truncation_audit.csv",
            "available_verified", True, "17 generation-limit records", "11/17 potentially truncated (1 Gate 1 + 10 Gate 2).",
        ),
        EvidenceSourceSpec(
            "P26_TARGET_VISIBILITY", "cellgemma_visibility", "reports/phase26/phase26_target_visibility.csv",
            "available_verified", True, "Official top_k=1000 Source prompt rank audit", "CD19/CD22/MS4A1/CD33/CD276/CD79A/CD72/PAX5 outside top 1000.",
        ),
        EvidenceSourceSpec(
            "P21_DECODER_MATRIX", "cellgemma_decoders", "reports/phase21/decoder_compatibility_matrix.csv",
            "available_verified", True, "Official CellGemma decoder audit (13 decoders)", "0/13 B-ALL matched.",
        ),
        EvidenceSourceSpec(
            "P27_GSE214319_DESEQ2", "rna_perturbation", "reports/phase27/stage_b_gse214319_target_antigens_deseq2.csv",
            "available_verified", True, "rnaseq_gpl24676_ncbi_raw_counts_pydeseq2 (primary GSE214319)",
            "n=2 vs 2 exploratory; REH-WT disp_fit_mean Jaccard=0.0041; CD276 low-count filtered.",
        ),
        EvidenceSourceSpec(
            "P27_GSE214319_SENSITIVITY", "rna_perturbation", "reports/phase27/stage_b_gse214319_sensitivity.csv",
            "available_verified", True, "PyDESeq2 count-filter & dispersion sensitivity", "Documents small-n instability.",
        ),
        EvidenceSourceSpec(
            "P27_GSE214319_GENE_MAP", "harmonization", "data/processed/phase27/gse214319_gene_mapping.csv",
            "available_verified", True, "Entrez -> HGNC / Ensembl mapping", "Reference ID map.",
        ),
        EvidenceSourceSpec(
            "P18_EXTERNAL_RNA", "rna_perturbation", "reports/phase18/ball_external_evidence.csv",
            "available_verified", True, "GSE214319 VST (non-primary), GSE78234 RMA, GSE272398 RSEM-DESeq2",
            "Do NOT double-count GSE214319 VST with Phase 27 PyDESeq2; Jurkat is T-ALL.",
        ),
        EvidenceSourceSpec(
            "P27_CROPSEQ_17TARGETS", "rna_perturbation", "reports/phase27/stage_c_nalm6_cropseq_17targets_summary.csv",
            "available_verified", True, "E-MTAB-13204 NALM6 noNK target QC summary", "Single pooled lane (n_bio_rep=1; 3 sgRNAs != bio reps).",
        ),
        EvidenceSourceSpec(
            "P27_CROPSEQ_5ANTIGENS", "rna_perturbation", "reports/phase27/stage_c_nalm6_cropseq_5antigens.csv",
            "available_verified", True, "scrna_10x_cropseq_nalm6_noNK_log1p_cp10k (85 rows)", "Descriptive n=1 pseudobulk only; no cell-level p-values.",
        ),
        EvidenceSourceSpec(
            "P27_STAGE_C_TARGETS", "pathway_targets", "reports/phase27/stage_c_derived_target_genes.csv",
            "available_verified", True, "28 Stage C derived target/regulator/antigen genes", "Only 14/28 map to human ChEMBL targets.",
        ),
        EvidenceSourceSpec(
            "P27_DRUG_RNA_SEPARATED", "rna_perturbation", "reports/phase27/stage_e_drug_rna_evidence_separated.csv",
            "available_incomplete", True, "Drug-RNA panel including legacy direction-only cohorts",
            "GSE212591, GSE34880, GSE221273 lack effect sizes/padj/n_rep here (direction-only).",
        ),
        EvidenceSourceSpec(
            "P14_GSE153697_SUBCLONES", "rna_clinical_context", "reports/phase14/gse153697_subclone_contrasts.csv",
            "available_verified", True, "Pre/post CAR-T B-ALL subclone scRNA", "n=1 patient only; descriptive.",
        ),
        EvidenceSourceSpec(
            "P14_GSE176418_PROGRAMS", "rna_perturbation", "reports/phase14/gse176418_rna_atac_programs.csv",
            "available_verified", True, "NALM6 CAR-T-exposed scRNA + ATAC", "Single cell line, cell-level descriptive.",
        ),
        EvidenceSourceSpec(
            "P14_IKAROS_RNA_ATAC", "rna_chromatin", "reports/phase14/ikaros_2025_rna_atac_integration.csv",
            "available_verified", True, "GSE225754 shIKZF1 RNA + GSE225755 ATAC (22 genes)", "RNA/chromatin only; no post-treatment surface assay.",
        ),
        EvidenceSourceSpec(
            "P14_MENDELEY_ABSEQ", "baseline_surface_protein", "reports/phase14/mendeley_citeseq_paired_concordance.csv",
            "available_verified", True, "bd_rhapsody_citeseq_abseq_clr (CD19, MS4A1, CD38)", "Baseline only; omits CD22, CD33, CD276; BM17492 is healthy bridge.",
        ),
        EvidenceSourceSpec(
            "P14_MENDELEY_PAIRS", "baseline_surface_protein", "reports/phase14/mendeley_pre_vs_relapse_pairs.csv",
            "available_verified", True, "3 paired diagnosis/relapse B-ALL patients", "Proves surface CD19 collapse despite near-flat mRNA.",
        ),
        EvidenceSourceSpec(
            "PXD016800_SURFACEOME", "baseline_surface_protein", "data/processed/protein/PXD016800/pxd016800_surfaceome_log2.parquet",
            "available_verified", True, "lcms_surfaceome_biotin_log2 (27 baseline samples)", "Baseline only; covers 9/10 antigens (GPNMB absent); Bcell is healthy.",
        ),
        EvidenceSourceSpec(
            "PXD016800_META", "baseline_surface_protein", "data/processed/protein/PXD016800/pxd016800_sample_metadata.csv",
            "available_verified", True, "PXD016800 sample metadata", "Reference sample lineage mapping.",
        ),
        EvidenceSourceSpec(
            "GSE302493_RAW_ARCHIVE", "baseline_surface_protein", "data/raw/geo/phase6/GSE302493_Matrix_all_samples.csv.gz",
            "available_incomplete", False, "Raw GSE302493 AbSeq archive", "No standalone processed Phase 14-28 concordance CSV.",
        ),
        EvidenceSourceSpec(
            "CCLE_TOTAL_PROTEIN", "baseline_total_lysate_protein", "data/processed/protein/CCLE_PROTEOMICS_2020/ccle_total_protein_normalized.parquet",
            "available_verified", True, "lcms_total_lysate_proteomics (whole-cell lysate)", "NOT surface protein; baseline only; 3 B-ALL lines (REH, NALM6, SEM).",
        ),
        EvidenceSourceSpec(
            "CCLE_TOTAL_PROTEIN_META", "baseline_total_lysate_protein", "data/processed/protein/CCLE_PROTEOMICS_2020/ccle_protein_sample_metadata.csv",
            "available_verified", True, "CCLE proteomics sample metadata", "Identifies REH, NALM6, SEM.",
        ),
        EvidenceSourceSpec(
            "P27_CHEMBL_TARGETS", "chembl_drug_target", "reports/phase27/stage_d_chembl_targets.csv",
            "available_verified", True, "28 Stage C targets mapped to UniProt/ChEMBL", "14/28 NO_HUMAN_CHEMBL_TARGET.",
        ),
        EvidenceSourceSpec(
            "P27_CHEMBL_COMPOUNDS", "chembl_drug_target", "reports/phase27/stage_d_discovered_compounds.csv",
            "available_verified", True, "70 dynamically discovered ChEMBL compounds", "Biochemical binding != B-ALL efficacy.",
        ),
        EvidenceSourceSpec(
            "P27_CHEMBL_BIOACTIVITIES", "chembl_drug_target", "reports/phase27/stage_d_chembl_bioactivities.csv",
            "available_verified", True, "254 human pChEMBL bioactivity rows", "Biochemical potency != B-ALL cellular efficacy.",
        ),
        EvidenceSourceSpec(
            "P27_CHEMBL_MECHANISMS", "chembl_drug_target", "reports/phase27/stage_d_chembl_mechanisms.csv",
            "available_verified", True, "61 ChEMBL approved/clinical mechanism rows", "Mechanism label only.",
        ),
        EvidenceSourceSpec(
            "P27_COHORT_CHEMBL", "chembl_drug_target", "reports/phase27/phase27_cohort_chembl_evidence.csv",
            "available_verified", True, "6 cohort drugs resolved via ChEMBL", "Malt1-Mi2 fuzzy match rejected (unresolved); Panobinostat 0 MoA rows.",
        ),
        EvidenceSourceSpec(
            "P27_COHORT_BIOACTIVITIES", "chembl_drug_target", "reports/phase27/phase27_cohort_chembl_bioactivities.csv",
            "available_verified", True, "86 human pChEMBL cohort bioactivity rows", "Biochemical potency != B-ALL cellular efficacy.",
        ),
        EvidenceSourceSpec(
            "P14_GTEX_SAFETY", "safety_context", "reports/phase14/gtex_v8_safety_summary.csv",
            "available_verified", True, "GTEx v8 median TPM across 54 tissues (22 genes)", "Covers 22 panel genes only.",
        ),
        EvidenceSourceSpec(
            "P5_HPA_SAFETY", "safety_context", "data/processed/protein/HPA_ANTIGEN_PANEL_P5/hpa_20gene_expanded_evidence.csv",
            "available_verified", True, "HPA v20+ normal-tissue IHC/RNA safety (20 genes)", "Covers 20 panel genes only; missing IHC != absent protein.",
        ),
        EvidenceSourceSpec(
            "P5_DEPMAP_CN", "genetic_context", "reports/phase5/phase5_copy_number_summary.csv",
            "available_verified", True, "DepMap 24Q4 absolute CN summary (20 genes)", "Baseline genomic context only.",
        ),
        EvidenceSourceSpec(
            "P14_SECONDARY_RISK", "safety_context", "reports/phase14/phase14_secondary_antigen_risk.csv",
            "available_verified", True, "Collateral antigen loss & checkpoint induction flags", "RNA-level risk only (GSE221273 Malt1-Mi2 risk=1.0; Decitabine CD276 +1.30).",
        ),
        EvidenceSourceSpec(
            "P27_SHORTLIST_BASELINE", "historical_comparison", "reports/phase27/phase27_final_shortlist_corrected.csv",
            "available_verified", False, "Historical Phase 27 corrected shortlist (380 rows)", "Read-only comparison baseline; never mutated.",
        ),
        EvidenceSourceSpec(
            "P19_RANKINGS_BASELINE", "historical_comparison", "reports/phase19/candidate_rankings.csv",
            "available_verified", False, "Historical Phase 19 candidate rankings (95 rows)", "Read-only comparison baseline; never mutated.",
        ),
        EvidenceSourceSpec(
            "GSE190841_CD19_APA", "rna_splicing_apa", "data/processed/perturbation/GSE190841/GSE190841_cd19_apa_events.csv",
            "missing", False, "Direct CD19 APA perturbation events", "0 data rows present locally.",
        ),
        EvidenceSourceSpec(
            "BALL_CELLGEMMA_DECODER", "cellgemma_decoders", "MISSING::no_b_all_expression_decoder",
            "missing", False, "B-ALL-matched CellGemma ExpressionDecoder", "0/13 official or community decoders match B-ALL.",
        ),
        EvidenceSourceSpec(
            "POST_TREATMENT_SURFACE_ASSAY", "post_treatment_surface_protein", "NOT_MEASURED::post_treatment_flow_or_abseq",
            "not_experimentally_measured", False, "Post-treatment/KO surface flow cytometry or AbSeq",
            "Zero post-perturbation surface-protein restoration assays exist locally.",
        ),
        EvidenceSourceSpec(
            "CAR_T_CYTOLYSIS_ASSAY", "functional_efficacy", "NOT_MEASURED::car_t_cytolysis_and_viability",
            "not_experimentally_measured", False, "Post-treatment viability/apoptosis & CAR-T killing",
            "Required before any claim of CAR-T efficacy.",
        ),
    ]


def _resolve_path(raw: str) -> Path | None:
    if raw.startswith(("MISSING::", "NOT_MEASURED::")):
        return None
    p = Path(raw)
    return p if p.is_absolute() else (ROOT / p)


def build_evidence_inventory(
    *,
    downloads_zip: Path = DEFAULT_DOWNLOADS_ZIP,
    specs: list[EvidenceSourceSpec] | None = None,
) -> tuple[list[dict[str, Any]], dict[str, dict[str, Any]]]:
    """Hash every existing local input source and classify availability honestly."""
    active_specs = specs if specs is not None else default_input_specs(downloads_zip)
    rows: list[dict[str, Any]] = []
    pre_hashes: dict[str, dict[str, Any]] = {}
    ts = utc_now_iso()

    for sp in active_specs:
        fp = _resolve_path(sp.rel_or_abs_path)
        if fp is None:
            status = sp.expected_status
            exists = False
            size_b = ""
            sha = ""
            row_count = ""
        elif not fp.exists():
            status = "missing"
            exists = False
            size_b = ""
            sha = ""
            row_count = ""
        else:
            exists = True
            size_b = int(fp.stat().st_size)
            sha = sha256_file(fp)
            pre_hashes[sp.source_id] = {"path": str(fp), "bytes": size_b, "sha256": sha}
            if fp.suffix.lower() == ".csv":
                with fp.open("rb") as fh:
                    n_lines = max(0, sum(1 for _ in fh) - 1)
                row_count = n_lines
                status = "missing" if n_lines == 0 else sp.expected_status
            else:
                row_count = ""
                status = sp.expected_status

        rows.append(
            {
                "source_id": sp.source_id,
                "layer": sp.layer,
                "path": sp.rel_or_abs_path,
                "exists_locally": exists,
                "availability_status": status,
                "is_primary_input": sp.is_primary_input,
                "bytes": size_b,
                "data_rows_csv": row_count,
                "sha256_pre": sha,
                "audited_utc": ts,
                "modality_note": sp.modality_note,
                "limitation_note": sp.limitation_note,
            }
        )
    return rows, pre_hashes


def verify_inputs_unchanged(pre_hashes: dict[str, dict[str, Any]]) -> dict[str, Any]:
    """Re-hash every read input file to prove strict read-only immutability."""
    mismatches: list[dict[str, Any]] = []
    verified = 0
    for sid, meta in pre_hashes.items():
        fp = Path(meta["path"])
        if not fp.exists():
            mismatches.append({"source_id": sid, "path": str(fp), "error": "missing_post_run"})
            continue
        post_b = int(fp.stat().st_size)
        post_sha = sha256_file(fp)
        if post_b != meta["bytes"] or post_sha != meta["sha256"]:
            mismatches.append(
                {
                    "source_id": sid,
                    "path": str(fp),
                    "expected_bytes": meta["bytes"],
                    "actual_bytes": post_b,
                    "expected_sha256": meta["sha256"],
                    "actual_sha256": post_sha,
                }
            )
        else:
            verified += 1
    return {
        "total_hashed_inputs": len(pre_hashes),
        "verified_unchanged": verified,
        "all_unchanged": len(mismatches) == 0,
        "mismatches": mismatches,
    }
