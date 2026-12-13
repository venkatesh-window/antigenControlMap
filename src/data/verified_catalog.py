"""Verified Phase 1 public dataset catalog grounded in inspected API and primary-study metadata.

Every record stored here was verified via official public endpoints (NCBI E-utilities/GEO SOFT,
Human Protein Atlas JSON API, PRIDE REST API, Figshare API, CZ CELLxGENE REST API, Hugging Face Hub)
and peer-reviewed study metadata. No synthetic fixtures or fabricated accessions appear in this file.
"""

from __future__ import annotations

from typing import Any

from src.data.metadata_validator import (
    MeasurementCategory,
    SuitabilityLevel,
    VerificationStatus,
)

VERIFICATION_DATE = "2026-12-13"


def get_verified_phase1_catalog() -> list[dict[str, Any]]:
    """Return all verified public dataset metadata records for Phase 1 registry synchronization."""
    return [
        # 1. GSE191007 — Witkowski et al. Nat Immunol 2022 RNA-seq (NUDT21 / ZNF143 CD19 regulators)
        {
            "dataset_name": "[RNA-seq] Transcriptional regulation of CD19 antigen abundance in B-cell malignancy",
            "accession": "GSE191007",
            "source": "NCBI GEO",
            "source_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE191007",
            "publication_reference": "Witkowski MT et al., Nat Immunol (2022 Oct), PMID: 36138187",
            "cancer_type": "B-cell progenitor acute lymphoblastic leukemia (BCP-ALL), CLL, and B-cell lymphoma",
            "cell_type_or_line": "Reh, NALM6, 697 (BCP-ALL); HG3 (CLL); TMD8 (B-cell lymphoma)",
            "antigen_info": "CD19 RNA abundance and polyadenylation regulation upon NUDT21 or ZNF143 CRISPR knockout",
            "antigens_covered": ["CD19", "CD22", "MS4A1", "CD79A"],
            "experimental_design": (
                "Bulk RNA-seq of three BCP-ALL cell lines (Reh, NALM6, 697) and two mature B-cell lines "
                "(HG3, TMD8) transduced with sgROSA control, sgNUDT21, or sgZNF143."
            ),
            "measurement_type": "Bulk RNA-seq (Illumina high-throughput sequencing, GPL24676)",
            "data_modality": "RNA, CRISPR Perturbation",
            "measurement_categories": [
                MeasurementCategory.CD19_RNA_BULK.value,
                MeasurementCategory.CRISPR_PERTURBATION.value,
                MeasurementCategory.OTHER_ANTIGEN_RNA.value,
            ],
            "sample_count": 41,
            "sample_count_notes": "41 GSM samples verified from GEO SOFT !Series_sample_id list.",
            "has_control_and_treated": True,
            "control_treated_notes": "sgROSA control vs. sgNUDT21 and sgZNF143 knockout replicates.",
            "has_perturbation_info": True,
            "perturbation_details": "CRISPR/Cas9 knockout of NUDT21 (repressor via APA) and ZNF143 (transcriptional activator).",
            "independent_validation_possible": True,
            "validation_notes": "Direct blind validation anchor for CD19 regulator recovery (NUDT21, ZNF143).",
            "access_conditions_and_license": "Public open access via NCBI GEO (BioProject PRJNA789316).",
            "download_method": "NCBI GEO FTP / GEOparse.get_GEO('GSE191007')",
            "overall_suitability": SuitabilityLevel.HIGH.value,
            "suitability_rationale": (
                "Directly profiles CD19 mRNA regulation under NUDT21 and ZNF143 genetic perturbations "
                "across three human B-ALL lines (Reh, NALM6, 697) plus mature B-cell lines."
            ),
            "pillar_suitability": {
                "pillar_1_context": "HIGH",
                "pillar_2_regulators": "HIGH",
                "pillar_3_protein": "LOW",
                "pillar_4_drug_risk": "UNSUITABLE",
                "pillar_5_escape": "MEDIUM",
                "pillar_6_validation": "HIGH",
            },
            "limitations_and_missing_info": (
                "Bulk RNA-seq only (no direct surface CD19 protein flow cytometry in the GEO matrix itself; "
                "protein findings reside in the associated publication). Cell lines only, not primary patient blasts."
            ),
            "verification_status": VerificationStatus.VERIFIED.value,
            "verification_source": "NCBI E-utilities + GEO SOFT (GSE191007) + PubMed PMID 36138187",
            "inspected_metadata_fields": ["title", "summary", "overall_design", "sample_ids", "pubmed_id", "platform_id"],
            "cellgemma_compatibility": "Not in CellGemma fine-tuning set; suitable for external B-ALL validation and custom baseline tests.",
            "verified_at": VERIFICATION_DATE,
        },
        # 2. GSE190844 — SuperSeries combining RNA-seq, eCLIP, MACE-seq, Hi-C
        {
            "dataset_name": "Transcriptional regulation of CD19 antigen abundance in B-cell malignancy (SuperSeries)",
            "accession": "GSE190844",
            "source": "NCBI GEO",
            "source_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE190844",
            "publication_reference": "Witkowski MT et al., Nat Immunol (2022 Oct), PMID: 36138187",
            "cancer_type": "B-cell acute lymphoblastic leukemia (BCP-ALL) and mature B-cell malignancies",
            "cell_type_or_line": "Reh, NALM6, 697, HG3, TMD8",
            "antigen_info": "CD19 promoter chromatin looping (Hi-C), NUDT21 RNA binding (eCLIP), 3'-end APA (MACE-seq), and RNA-seq",
            "antigens_covered": ["CD19"],
            "experimental_design": (
                "SuperSeries integrating four subseries: GSE190841 (MACE-seq), GSE190842 (eCLIP), "
                "GSE190843 (Hi-C), and GSE191007 (RNA-seq) dissecting transcriptional and post-transcriptional CD19 control."
            ),
            "measurement_type": "Multi-assay sequencing (RNA-seq, MACE-seq, eCLIP, Hi-C)",
            "data_modality": "RNA, Chromatin/RNA-binding, CRISPR Perturbation",
            "measurement_categories": [
                MeasurementCategory.CD19_RNA_BULK.value,
                MeasurementCategory.CRISPR_PERTURBATION.value,
            ],
            "sample_count": 67,
            "sample_count_notes": "67 GSM samples across subseries GSE190841/190842/190843/191007 verified via GEO SOFT.",
            "has_control_and_treated": True,
            "control_treated_notes": "Control vs. NUDT21/ZNF143 perturbation arms in subseries.",
            "has_perturbation_info": True,
            "perturbation_details": "NUDT21 and ZNF143 knockout with APA/eCLIP mechanistic validation.",
            "independent_validation_possible": True,
            "validation_notes": "Supports mechanistic verification of transcription vs. RNA stability layers (Pillar 1/6).",
            "access_conditions_and_license": "Public open access via NCBI GEO.",
            "download_method": "NCBI GEO FTP / GEOparse.get_GEO('GSE190844')",
            "overall_suitability": SuitabilityLevel.HIGH.value,
            "suitability_rationale": (
                "Comprehensive multi-modal mechanistic dataset separating promoter transcription (ZNF143) "
                "from 3' UTR alternative polyadenylation (NUDT21) of CD19."
            ),
            "pillar_suitability": {
                "pillar_1_context": "HIGH",
                "pillar_2_regulators": "HIGH",
                "pillar_3_protein": "LOW",
                "pillar_4_drug_risk": "UNSUITABLE",
                "pillar_5_escape": "LOW",
                "pillar_6_validation": "HIGH",
            },
            "limitations_and_missing_info": (
                "eCLIP, Hi-C, and MACE-seq subseries are mechanistic assays rather than direct inputs for "
                "CellGemma ExpressionDecoders; use GSE191007 specifically for expression profiles."
            ),
            "verification_status": VerificationStatus.VERIFIED.value,
            "verification_source": "NCBI E-utilities + GEO SOFT (GSE190844)",
            "inspected_metadata_fields": ["title", "relations", "sample_ids", "pubmed_id"],
            "cellgemma_compatibility": "Subseries GSE191007 provides RNA expression; Hi-C/eCLIP/MACE-seq are non-CellGemma mechanistic evidence.",
            "verified_at": VERIFICATION_DATE,
        },
        # 3. GSE153697 — Rabilloud et al. Nat Commun 2021 single-cell B-ALL pre/post CAR-T CD19-neg relapse
        {
            "dataset_name": "Single-cell profiling identifies pre-existing CD19-negative subclones in a B-ALL patient with CD19-negative relapse after CAR-T therapy",
            "accession": "GSE153697",
            "source": "NCBI GEO",
            "source_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE153697",
            "publication_reference": "Rabilloud T et al., Nat Commun (2021 Feb 8), PMID: 33558546",
            "cancer_type": "B-cell acute lymphoblastic leukemia (B-ALL)",
            "cell_type_or_line": "Primary patient B-ALL leukemic bone marrow/sorted cells",
            "antigen_info": "CD19-positive pre-therapy vs. CD19-negative post-CAR-T relapse single-cell RNA profiles",
            "antigens_covered": ["CD19", "CD22", "MS4A1", "CD79A"],
            "experimental_design": (
                "Paired single-cell RNA-seq from one B-ALL patient at two clinical time points: pre-CAR-T (T1) "
                "and CD19-negative relapse post-anti-CD19 CAR-T therapy (T2)."
            ),
            "measurement_type": "Single-cell RNA-seq (scRNA-seq)",
            "data_modality": "RNA",
            "measurement_categories": [
                MeasurementCategory.CD19_RNA_SINGLE_CELL.value,
                MeasurementCategory.OTHER_ANTIGEN_RNA.value,
                MeasurementCategory.CYTOKINE_OR_CLINICAL_CONTEXT.value,
            ],
            "sample_count": 2,
            "sample_count_notes": "2 clinical time-point scRNA-seq samples (T1 pre-CAR-T, T2 post-CAR-T CD19-negative relapse).",
            "has_control_and_treated": True,
            "control_treated_notes": "Matched longitudinal pre-therapy (T1) vs. post-CAR-T relapse (T2) patient samples.",
            "has_perturbation_info": True,
            "perturbation_details": "Clinical anti-CD19 CAR-T selective pressure in vivo.",
            "independent_validation_possible": True,
            "validation_notes": "Ideal patient-derived antigen-low vs. antigen-high state builder benchmark (held-out from CellGemma).",
            "access_conditions_and_license": "Public open access via NCBI GEO.",
            "download_method": "NCBI GEO FTP / GEOparse.get_GEO('GSE153697')",
            "overall_suitability": SuitabilityLevel.HIGH.value,
            "suitability_rationale": (
                "Directly captures longitudinal pre- and post-CAR-T CD19-negative relapse at single-cell "
                "resolution in a human B-ALL patient."
            ),
            "pillar_suitability": {
                "pillar_1_context": "HIGH",
                "pillar_2_regulators": "MEDIUM",
                "pillar_3_protein": "UNSUITABLE",
                "pillar_4_drug_risk": "UNSUITABLE",
                "pillar_5_escape": "MEDIUM",
                "pillar_6_validation": "HIGH",
            },
            "limitations_and_missing_info": (
                "Single-patient cohort (n=2 time points); limited statistical generalization across B-ALL subtypes. "
                "Measures scRNA expression rather than quantitative surface CD19 protein in the matrix."
            ),
            "verification_status": VerificationStatus.VERIFIED.value,
            "verification_source": "NCBI E-utilities + GEO SOFT (GSE153697) + PubMed PMID 33558546",
            "inspected_metadata_fields": ["title", "summary", "overall_design", "sample_ids", "pubmed_id"],
            "cellgemma_compatibility": "Compatible with CellGemma Source top-1000 gene formatting after pseudobulk/log1p; requires external/custom B-ALL validation.",
            "verified_at": VERIFICATION_DATE,
        },
        # 4. GSE255306 — REH CD19 & CD22 reduced immunotherapy-resistant ALL
        {
            "dataset_name": "Immunotherapy-resistant acute lymphoblastic leukemia cells exhibit reduced CD19 and CD22 expression and BTK pathway dependency [RNA-seq]",
            "accession": "GSE255306",
            "source": "NCBI GEO",
            "source_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE255306",
            "publication_reference": "NCBI BioProject PRJNA1074409 (linked manuscript pending PMID link on GEO)",
            "cancer_type": "B-cell acute lymphoblastic leukemia (B-ALL)",
            "cell_type_or_line": "REH (human B-ALL cell line: parental vs. anti-CD19-immunotoxin-resistant)",
            "antigen_info": "Co-downregulated CD19 and CD22 expression in adaptive immunotherapy-resistant B-ALL",
            "antigens_covered": ["CD19", "CD22"],
            "experimental_design": (
                "Bulk RNA-seq comparing parental REH cells and adaptive CD19-immunotoxin-resistant REH cells "
                "(paired with ATAC-seq in sibling GSE255305)."
            ),
            "measurement_type": "Bulk RNA-seq (GPL11154, GPL16791)",
            "data_modality": "RNA",
            "measurement_categories": [
                MeasurementCategory.CD19_RNA_BULK.value,
                MeasurementCategory.OTHER_ANTIGEN_RNA.value,
            ],
            "sample_count": 2,
            "sample_count_notes": "2 GSM samples (parental REH vs. resistant REH) verified via GEO SOFT; paired ATAC-seq in GSE255305 (n=2).",
            "has_control_and_treated": True,
            "control_treated_notes": "Parental REH vs. anti-CD19-immunotoxin-adapted resistant REH.",
            "has_perturbation_info": True,
            "perturbation_details": "Chronic exposure to anti-CD19 immunotoxin selecting CD19low/CD22low resistant cells.",
            "independent_validation_possible": True,
            "validation_notes": "Directly tests Pillar 5 dual CD19/CD22 escape hypothesis.",
            "access_conditions_and_license": "Public open access via NCBI GEO (PRJNA1074409).",
            "download_method": "NCBI GEO FTP / GEOparse.get_GEO('GSE255306')",
            "overall_suitability": SuitabilityLevel.HIGH.value,
            "suitability_rationale": (
                "Directly captures adaptive dual downregulation of CD19 and CD22 in human B-ALL REH cells, "
                "linking primary CD19 escape with secondary CD22 antigen loss."
            ),
            "pillar_suitability": {
                "pillar_1_context": "HIGH",
                "pillar_2_regulators": "MEDIUM",
                "pillar_3_protein": "UNSUITABLE",
                "pillar_4_drug_risk": "UNSUITABLE",
                "pillar_5_escape": "HIGH",
                "pillar_6_validation": "MEDIUM",
            },
            "limitations_and_missing_info": (
                "Very small sample count (n=2 bulk RNA-seq samples; no linked PMID in GEO header yet). "
                "Model used anti-CD19 immunotoxin selection rather than CAR-T co-culture."
            ),
            "verification_status": VerificationStatus.VERIFIED.value,
            "verification_source": "NCBI E-utilities + GEO SOFT (GSE255306)",
            "inspected_metadata_fields": ["title", "summary", "overall_design", "sample_ids", "relations"],
            "cellgemma_compatibility": "Bulk RNA-seq baseline pair (CD19-high parental vs. CD19-low resistant REH); cannot use single-cell decoders directly without calibration.",
            "verified_at": VERIFICATION_DATE,
        },
        # 5. GSE309375 — CART19 / CART22 B-ALL patient scRNA-seq + NALM6/UOCB bulk RNA-seq
        {
            "dataset_name": "Elevated Serum IL-10 in the Setting of Relapsed B-ALL in Patients Previously Treated with CART",
            "accession": "GSE309375",
            "source": "NCBI GEO",
            "source_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE309375",
            "publication_reference": "NCBI PubMed PMID: 42320984 (BioProject PRJNA1335263)",
            "cancer_type": "B-cell acute lymphoblastic leukemia (B-ALL)",
            "cell_type_or_line": "Primary B-ALL patient PBMC/bone marrow + NALM6 and UOCB cell lines",
            "antigen_info": "CD19-directed CAR-T (CART19) and CD22-directed CAR-T (CART22) patient cohorts",
            "antigens_covered": ["CD19", "CD22", "MS4A1", "CD79A"],
            "experimental_design": (
                "Single-cell RNA-seq of peripheral blood and bone marrow from B-ALL patients treated with "
                "CART19 (n=3 PB, n=5 BM) or CART22 (n=4 PB, n=4 BM), plus bulk RNA-seq of NALM6 and UOCB with IL-10."
            ),
            "measurement_type": "Single-cell RNA-seq and bulk RNA-seq (GPL24676)",
            "data_modality": "RNA, Cytokine Perturbation",
            "measurement_categories": [
                MeasurementCategory.CD19_RNA_SINGLE_CELL.value,
                MeasurementCategory.CD19_RNA_BULK.value,
                MeasurementCategory.OTHER_ANTIGEN_RNA.value,
                MeasurementCategory.CYTOKINE_OR_CLINICAL_CONTEXT.value,
            ],
            "sample_count": 65,
            "sample_count_notes": "65 GSM samples verified via GEO SOFT across clinical scRNA-seq and NALM6/UOCB bulk RNA-seq.",
            "has_control_and_treated": True,
            "control_treated_notes": "CART19 vs. CART22 cohorts and control vs. IL-10-treated NALM6/UOCB cell lines.",
            "has_perturbation_info": True,
            "perturbation_details": "Clinical CART19/CART22 therapy exposure plus IL-10 cytokine stimulation in NALM6/UOCB.",
            "independent_validation_possible": True,
            "validation_notes": "Supports both CD19 and CD22 antigen escape/microenvironment validation (Pillars 1, 5, 6).",
            "access_conditions_and_license": "Public open access via NCBI GEO (PRJNA1335263).",
            "download_method": "NCBI GEO FTP / GEOparse.get_GEO('GSE309375')",
            "overall_suitability": SuitabilityLevel.HIGH.value,
            "suitability_rationale": (
                "Multi-patient scRNA-seq cohort covering both CART19 and CART22 B-ALL patients alongside "
                "matched NALM6/UOCB B-ALL cell-line cytokine perturbation RNA-seq."
            ),
            "pillar_suitability": {
                "pillar_1_context": "HIGH",
                "pillar_2_regulators": "MEDIUM",
                "pillar_3_protein": "UNSUITABLE",
                "pillar_4_drug_risk": "LOW",
                "pillar_5_escape": "HIGH",
                "pillar_6_validation": "HIGH",
            },
            "limitations_and_missing_info": (
                "Primary clinical focus is IL-10 and CRS modulation; RNA-only measurements without paired surface CITE-seq protein."
            ),
            "verification_status": VerificationStatus.VERIFIED.value,
            "verification_source": "NCBI E-utilities + GEO SOFT (GSE309375)",
            "inspected_metadata_fields": ["title", "summary", "overall_design", "sample_ids", "pubmed_id"],
            "cellgemma_compatibility": "Independent B-ALL clinical scRNA-seq and cell-line perturbation cohort; not in CellGemma training.",
            "verified_at": VERIFICATION_DATE,
        },
        # 6. GSE153670 — ENSIGN / ELIANA CART19 pre-treatment bone marrow RNA-seq
        {
            "dataset_name": "Bulk RNA sequencing from patient bone marrow samples (ENSIGN and ELIANA CART19 trials)",
            "accession": "GSE153670",
            "source": "NCBI GEO",
            "source_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE153670",
            "publication_reference": "Singh N et al., Cancer Discov (2020 Apr), PMID: 32001516",
            "cancer_type": "B-cell acute lymphoblastic leukemia (B-ALL)",
            "cell_type_or_line": "Pre-infusion patient bone marrow mononuclear/leukemic samples",
            "antigen_info": "Pre-treatment B-ALL transcriptome annotated by clinical CART19 response (CR vs. NR)",
            "antigens_covered": ["CD19", "CD22", "MS4A1", "CD79A"],
            "experimental_design": (
                "Bulk RNA-seq from bone marrow of 27 pediatric/young-adult B-ALL patients enrolled in ENSIGN or "
                "ELIANA prior to CART19 infusion, labeled Complete Response (CR) vs. No Response (NR)."
            ),
            "measurement_type": "Bulk RNA-seq (normalized read counts matrix)",
            "data_modality": "RNA, Clinical Response",
            "measurement_categories": [
                MeasurementCategory.CD19_RNA_BULK.value,
                MeasurementCategory.OTHER_ANTIGEN_RNA.value,
                MeasurementCategory.CYTOKINE_OR_CLINICAL_CONTEXT.value,
            ],
            "sample_count": 27,
            "sample_count_notes": "27 pre-treatment patient bone marrow samples verified via GEO SOFT.",
            "has_control_and_treated": True,
            "control_treated_notes": "Annotated clinical outcome groups: Complete Response (CR) vs. No Response (NR).",
            "has_perturbation_info": False,
            "perturbation_details": "Baseline pre-CART19 patient profiles without in vitro drug/CRISPR treatment.",
            "independent_validation_possible": True,
            "validation_notes": "Strong clinical responder vs. non-responder baseline cohort for Pillar 1/6.",
            "access_conditions_and_license": "Normalized counts publicly available on GEO; raw FASTQ restricted due to patient privacy.",
            "download_method": "NCBI GEO FTP / GEOparse.get_GEO('GSE153670') supplementary normalized counts",
            "overall_suitability": SuitabilityLevel.HIGH.value,
            "suitability_rationale": (
                "Clinical trial bone marrow RNA-seq cohort (ENSIGN/ELIANA) directly linking baseline B-ALL "
                "transcriptomes to anti-CD19 CAR-T response and primary resistance."
            ),
            "pillar_suitability": {
                "pillar_1_context": "HIGH",
                "pillar_2_regulators": "MEDIUM",
                "pillar_3_protein": "UNSUITABLE",
                "pillar_4_drug_risk": "UNSUITABLE",
                "pillar_5_escape": "MEDIUM",
                "pillar_6_validation": "HIGH",
            },
            "limitations_and_missing_info": (
                "Bulk bone marrow mixture (tumor blast fraction varies); raw FASTQ unavailable (only normalized counts); "
                "pre-treatment only without paired post-relapse samples in this subseries."
            ),
            "verification_status": VerificationStatus.VERIFIED.value,
            "verification_source": "NCBI E-utilities + GEO SOFT (GSE153670) + PubMed PMID 32001516",
            "inspected_metadata_fields": ["title", "summary", "overall_design", "sample_ids", "pubmed_id"],
            "cellgemma_compatibility": "Bulk normalized counts (non-single-cell); useful for clinical baseline gene ranking validation, not CellGemma scRNA decoders.",
            "verified_at": VERIFICATION_DATE,
        },
        # 7. GSE130819 — Nalm6 genome-wide Brunello CRISPR screen under CART19 selective pressure
        {
            "dataset_name": "Genome-wide CRISPR/Cas9 guide library knockout screening in Nalm6 ALL cells under CART19 selective pressure",
            "accession": "GSE130819",
            "source": "NCBI GEO",
            "source_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE130819",
            "publication_reference": "Singh N et al., Cancer Discov (2020 Apr), PMID: 32001516",
            "cancer_type": "B-cell acute lymphoblastic leukemia (B-ALL)",
            "cell_type_or_line": "Nalm6 (human B-ALL cell line, Brunello genome-wide sgRNA library)",
            "antigen_info": "Genome-wide CRISPR resistance screen under anti-CD19 CAR-T killing (24h and 36d selection)",
            "antigens_covered": ["CD19"],
            "experimental_design": (
                "Brunello pooled genome-wide CRISPR/Cas9 knockout screen in Nalm6 B-ALL cells exposed to "
                "CART19 or non-transduced control T cells across short-term (24h) and long-term (36d) co-cultures."
            ),
            "measurement_type": "Pooled CRISPR sgRNA library sequencing",
            "data_modality": "CRISPR Perturbation",
            "measurement_categories": [MeasurementCategory.CRISPR_PERTURBATION.value],
            "sample_count": 9,
            "sample_count_notes": "9 pooled sgRNA sequencing samples verified via GEO SOFT.",
            "has_control_and_treated": True,
            "control_treated_notes": "Non-transduced T-cell control (NTD) vs. CART19 selection arms.",
            "has_perturbation_info": True,
            "perturbation_details": "Genome-wide Brunello CRISPR/Cas9 knockout library in Nalm6 under CART19 pressure.",
            "independent_validation_possible": True,
            "validation_notes": "Provides independent Nalm6 functional gene-hit benchmark for Pillar 2/6.",
            "access_conditions_and_license": "Public open access via NCBI GEO (SubSeries of GSE130663).",
            "download_method": "NCBI GEO FTP / SRA (BioProject PRJNA541515)",
            "overall_suitability": SuitabilityLevel.HIGH.value,
            "suitability_rationale": (
                "Genome-wide CRISPR knockout screen directly in human Nalm6 B-ALL cells identifying leukemia-intrinsic "
                "determinants of CART19 sensitivity and resistance."
            ),
            "pillar_suitability": {
                "pillar_1_context": "MEDIUM",
                "pillar_2_regulators": "HIGH",
                "pillar_3_protein": "UNSUITABLE",
                "pillar_4_drug_risk": "UNSUITABLE",
                "pillar_5_escape": "LOW",
                "pillar_6_validation": "HIGH",
            },
            "limitations_and_missing_info": (
                "Measures sgRNA enrichment/depletion fitness rather than transcriptomic expression or CD19 surface abundance directly."
            ),
            "verification_status": VerificationStatus.VERIFIED.value,
            "verification_source": "NCBI E-utilities + GEO SOFT (GSE130819)",
            "inspected_metadata_fields": ["title", "summary", "overall_design", "sample_ids"],
            "cellgemma_compatibility": "Functional CRISPR selection readout (not RNA-seq); serves as biological hit-validation reference.",
            "verified_at": VERIFICATION_DATE,
        },
        # 8. DepMap 24Q4 Public — Expression, CN, Somatic Mutations, CRISPR dependency
        {
            "dataset_name": "DepMap 24Q4 Public (Expression, Copy Number, Somatic Mutations, CRISPR Dependency)",
            "accession": "DEPMAP_24Q4_PUBLIC",
            "source": "DepMap",
            "source_url": "https://plus.figshare.com/articles/dataset/DepMap_24Q4_Public/27993248",
            "publication_reference": "Broad Institute DepMap Consortium (2024), DOI: 10.25452/figshare.plus.27993248.v1",
            "cancer_type": "Pan-cancer human cell lines including B-ALL and B-cell lymphoma lineages",
            "cell_type_or_line": "CCLE / DepMap cancer cell lines indexed via Model.csv (includes NALM6, REH, 697, Raji, etc.)",
            "antigen_info": "CD19, CD22, MS4A1, CD79A RNA expression, gene-level copy number, somatic mutations, and CRISPR effect",
            "antigens_covered": ["CD19", "CD22", "MS4A1", "CD79A", "CD276"],
            "experimental_design": (
                "Multi-omic baseline characterization and genome-wide CRISPR dependency profiling across >1,000 "
                "human cancer cell lines (73 release files including OmicsExpressionProteinCodingGenesTPMLogp1.csv, "
                "OmicsCNGene.csv, OmicsSomaticMutations.csv, CRISPRGeneEffect.csv, Model.csv)."
            ),
            "measurement_type": "Bulk RNA-seq (log2 TPM+1), WES/WGS CN & somatic mutations, pooled CRISPR Chronos effect",
            "data_modality": "RNA, Genomic, CRISPR Perturbation",
            "measurement_categories": [
                MeasurementCategory.CD19_RNA_BULK.value,
                MeasurementCategory.CD19_GENETIC_ALTERATIONS.value,
                MeasurementCategory.OTHER_ANTIGEN_RNA.value,
                MeasurementCategory.CRISPR_PERTURBATION.value,
            ],
            "sample_count": None,
            "sample_count_notes": "73 release matrices spanning >1,000 DepMap cell-line models (exact line count in Model.csv).",
            "has_control_and_treated": False,
            "control_treated_notes": "Unperturbed baseline cell-line omics plus genome-wide CRISPR gene-effect scores.",
            "has_perturbation_info": True,
            "perturbation_details": "Genome-wide CRISPR/Cas9 knockout dependency scores (CRISPRGeneEffect.csv).",
            "independent_validation_possible": True,
            "validation_notes": "Essential reference for Pillar 1 genetic irreversibility checks (CN loss/mutations).",
            "access_conditions_and_license": "Public open access under CC BY 4.0 (Figshare Plus DOI 10.25452/figshare.plus.27993248.v1).",
            "download_method": (
                "Direct Figshare API / ndownloader URLs (e.g., Model.csv, OmicsCNGene.csv, "
                "OmicsSomaticMutations.csv, OmicsExpressionProteinCodingGenesTPMLogp1.csv); note depmap.org web API has interactive verification."
            ),
            "overall_suitability": SuitabilityLevel.HIGH.value,
            "suitability_rationale": (
                "Provides verified public RNA expression, copy-number deletion, and somatic mutation status "
                "needed to flag genetically irreversible CD19 loss in cell-line models."
            ),
            "pillar_suitability": {
                "pillar_1_context": "HIGH",
                "pillar_2_regulators": "HIGH",
                "pillar_3_protein": "MEDIUM",
                "pillar_4_drug_risk": "LOW",
                "pillar_5_escape": "HIGH",
                "pillar_6_validation": "MEDIUM",
            },
            "limitations_and_missing_info": (
                "Cell-line panel lacks tumor microenvironment and CAR-T therapy exposure; direct depmap.org/portal/api "
                "scraping triggers an interactive human verification page so Figshare release archives should be used."
            ),
            "verification_status": VerificationStatus.VERIFIED.value,
            "verification_source": "Figshare REST API (article 27993248, DepMap 24Q4 Public metadata & 73 file manifests)",
            "inspected_metadata_fields": ["title", "doi", "license", "files"],
            "cellgemma_compatibility": "Bulk TPM expression and genetic metadata; useful for reversibility gating and baseline cell-line context matching.",
            "verified_at": VERIFICATION_DATE,
        },
        # 9. Human Protein Atlas — Healthy Tissue RNA & Protein Selectivity Panel
        {
            "dataset_name": "Human Protein Atlas Target Antigen Healthy-Tissue Reference (CD19, CD22, MS4A1, CD79A, CD276)",
            "accession": "HPA_ANTIGEN_PANEL",
            "source": "Human Protein Atlas",
            "source_url": "https://www.proteinatlas.org/ENSG00000177455-CD19",
            "publication_reference": "Uhlen M et al., Science (2015); HPA JSON API v24+ (ENSG00000177455/12124/156738/105369/103855)",
            "cancer_type": "Healthy human normal tissues and immune blood subsets (selectivity safety reference)",
            "cell_type_or_line": "Normal human organs, lymphoid tissue, intestine, ovary, naive/memory B cells",
            "antigen_info": "CD19 (lymphoid 70.8 nTPM, intestine 31.2 nTPM), CD22 (lymphoid 215.0, ovary 124.5), MS4A1 (lymphoid 631.0), CD79A (lymphoid 510.4, intestine 157.7), CD276 (low tissue specificity)",
            "antigens_covered": ["CD19", "CD22", "MS4A1", "CD79A", "CD276"],
            "experimental_design": "Multi-tissue consensus bulk RNA-seq (nTPM), blood cell RNA-seq, and immunohistochemistry (IHC) protein scoring.",
            "measurement_type": "Normal tissue consensus RNA-seq (nTPM) and Immunohistochemistry (IHC, Enhanced reliability)",
            "data_modality": "RNA, Protein (IHC Tissue)",
            "measurement_categories": [
                MeasurementCategory.HEALTHY_TISSUE_EXPRESSION.value,
                MeasurementCategory.CD19_TOTAL_PROTEIN.value,
                MeasurementCategory.OTHER_TOTAL_PROTEIN.value,
            ],
            "sample_count": None,
            "sample_count_notes": "Multi-tissue reference atlas spanning human normal tissues and sorted blood cell populations.",
            "has_control_and_treated": False,
            "control_treated_notes": "Unperturbed healthy tissue baseline reference (no drug perturbations).",
            "has_perturbation_info": False,
            "perturbation_details": "No perturbation; used as healthy-tissue off-tumor target safety baseline.",
            "independent_validation_possible": True,
            "validation_notes": "Primary reference for Pillar 4 Antigen Therapeutic Index and on-target/off-tumor toxicity flags.",
            "access_conditions_and_license": "Public open access under Creative Commons Attribution-ShareAlike 3.0 (CC BY-SA 3.0).",
            "download_method": "Official JSON API (https://www.proteinatlas.org/{ENSG}.json) and bulk HPA TSV downloads",
            "overall_suitability": SuitabilityLevel.HIGH.value,
            "suitability_rationale": (
                "Directly quantifies normal-tissue expression and IHC protein reliability across CD19, CD22, "
                "MS4A1, CD79A, and CD276 (e.g., highlighting CD276 broad tissue expression vs. B-lineage restriction)."
            ),
            "pillar_suitability": {
                "pillar_1_context": "LOW",
                "pillar_2_regulators": "UNSUITABLE",
                "pillar_3_protein": "MEDIUM",
                "pillar_4_drug_risk": "HIGH",
                "pillar_5_escape": "HIGH",
                "pillar_6_validation": "MEDIUM",
            },
            "limitations_and_missing_info": (
                "Unperturbed healthy baseline only; IHC scores reflect antibody staining rather than live cell-surface "
                "CAR-T epitope accessibility, and CD19/CD22/CD79A subcellular annotation is null in HPA JSON."
            ),
            "verification_status": VerificationStatus.VERIFIED.value,
            "verification_source": "Human Protein Atlas official JSON API (5 Ensembl IDs queried live)",
            "inspected_metadata_fields": ["Gene", "Uniprot", "Reliability (IH)", "RNA tissue specificity", "RNA tissue specific nTPM", "RNA blood cell specific nTPM"],
            "cellgemma_compatibility": "Safety reference external to CellGemma; pairs with healthy PBMC/normal cell predictions for Therapeutic Index.",
            "verified_at": VERIFICATION_DATE,
        },
        # 10. PXD016800 — PRIDE B-ALL / B-cell surface proteomics (Nix et al., Cancer Discov 2021)
        {
            "dataset_name": "Surface proteomics reveals CD72 as a target for in vitro-evolved nanobody-based CAR-T cells in refractory B-cell malignancies",
            "accession": "PXD016800",
            "source": "PRIDE",
            "source_url": "https://www.ebi.ac.uk/pride/archive/projects/PXD016800",
            "publication_reference": "Nix MA et al., Cancer Discov (2021 Aug), 11(8):2032-2049, PMC8338785",
            "cancer_type": "KMT2A/MLL1-rearranged B-ALL and refractory B-cell malignancies",
            "cell_type_or_line": "Human KMT2A/MLL1-rearranged B-ALL and B-cell malignancy models",
            "antigen_info": "Cell-surface N-linked glycoprotein surfaceome profiling (CD72, CD19, B-cell surface markers)",
            "antigens_covered": ["CD72", "CD19", "CD22", "CD79A"],
            "experimental_design": (
                "Live-cell N-linked glycosylation-site biotin surface labeling followed by Q Exactive LC-MS/MS "
                "cell-surface proteomics integrated with epigenetic analysis."
            ),
            "measurement_type": "Cell-surface N-glycoprotein biotinylation LC-MS/MS (Surfaceome)",
            "data_modality": "Protein (Surface)",
            "measurement_categories": [
                MeasurementCategory.CD19_SURFACE_PROTEIN.value,
                MeasurementCategory.OTHER_SURFACE_PROTEIN.value,
            ],
            "sample_count": 3,
            "sample_count_notes": "3 sample attribute groups recorded in PRIDE project metadata (Q Exactive raw/mzIdentML files).",
            "has_control_and_treated": False,
            "control_treated_notes": "Surfaceome characterization across B-cell malignancy subtypes/models.",
            "has_perturbation_info": False,
            "perturbation_details": "Baseline surfaceome target discovery (no small-molecule drug screen in PRIDE raw deposit).",
            "independent_validation_possible": True,
            "validation_notes": "Rare genuine cell-surface MS proteomics dataset for Pillar 3 and Pillar 5 (CD72 escape target).",
            "access_conditions_and_license": "Public open access via EBI PRIDE Archive.",
            "download_method": "PRIDE REST API / FTP (https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD016800)",
            "overall_suitability": SuitabilityLevel.HIGH.value,
            "suitability_rationale": (
                "Directly measures biotin-enriched cell-surface proteins (not bulk lysate) in human B-ALL and "
                "refractory B-cell malignancies, directly validating Pillar 3 surfaceomics and Pillar 5 CD72 escape target."
            ),
            "pillar_suitability": {
                "pillar_1_context": "MEDIUM",
                "pillar_2_regulators": "LOW",
                "pillar_3_protein": "HIGH",
                "pillar_4_drug_risk": "LOW",
                "pillar_5_escape": "HIGH",
                "pillar_6_validation": "MEDIUM",
            },
            "limitations_and_missing_info": (
                "Focused primarily on MLL/KMT2A-rearranged B-ALL and CD72 discovery; lacks paired post-drug perturbation "
                "time courses."
            ),
            "verification_status": VerificationStatus.VERIFIED.value,
            "verification_source": "EBI PRIDE REST API v2 (PXD016800 metadata and sampleProcessingProtocol)",
            "inspected_metadata_fields": ["title", "references", "sampleProcessingProtocol", "projectDescription", "instruments"],
            "cellgemma_compatibility": "Proteomics validation benchmark (non-RNA); directly tests RNA-to-surface-protein concordance.",
            "verified_at": VERIFICATION_DATE,
        },
        # 11. CCLE Quantitative Proteomics (Nusinow et al., Cell 2020)
        {
            "dataset_name": "Quantitative Proteomics of the Cancer Cell Line Encyclopedia (CCLE / DepMap Gygi Lab)",
            "accession": "CCLE_PROTEOMICS_2020",
            "source": "DepMap",
            "source_url": "https://pubmed.ncbi.nlm.nih.gov/31978347/",
            "publication_reference": "Nusinow DP et al., Cell (2020 Jan 23), PMID: 31978347",
            "cancer_type": "Pan-cancer CCLE cell lines (including hematologic/lymphoid lines)",
            "cell_type_or_line": "375 CCLE cancer cell lines profiled by TMT10-MS3 proteomics",
            "antigen_info": "Total cellular protein abundance across CCLE lines matched to DepMap RNA-seq",
            "antigens_covered": ["CD19", "CD22", "MS4A1", "CD79A", "CD276"],
            "experimental_design": (
                "Multiplexed tandem mass tag (TMT) mass spectrometry measuring total whole-cell protein expression "
                "across 375 CCLE cancer cell lines paired with CCLE/DepMap RNA-seq."
            ),
            "measurement_type": "TMT-MS3 quantitative whole-cell lysate proteomics (TOTAL PROTEIN ONLY)",
            "data_modality": "Protein (Total)",
            "measurement_categories": [
                MeasurementCategory.CD19_TOTAL_PROTEIN.value,
                MeasurementCategory.OTHER_TOTAL_PROTEIN.value,
            ],
            "sample_count": 375,
            "sample_count_notes": "375 CCLE cell lines profiled in the published normalized total-protein matrix.",
            "has_control_and_treated": False,
            "control_treated_notes": "Unperturbed baseline cell-line proteome across 375 lines.",
            "has_perturbation_info": False,
            "perturbation_details": "No perturbation; cross-line RNA-to-total-protein correlation baseline.",
            "independent_validation_possible": True,
            "validation_notes": "Benchmark for Pillar 3 baseline RNA-to-total-protein concordance across DepMap lines.",
            "access_conditions_and_license": "Public open access supplementary / DepMap portal protein matrix.",
            "download_method": "DepMap Portal Downloads (Protein_Quant_Normalized) / Gygi Lab CCLE proteomics download",
            "overall_suitability": SuitabilityLevel.HIGH.value,
            "suitability_rationale": (
                "Enables direct paired RNA-to-protein correlation across CCLE/DepMap lines, while clearly "
                "distinguishing whole-cell total protein from surface protein presentation."
            ),
            "pillar_suitability": {
                "pillar_1_context": "LOW",
                "pillar_2_regulators": "UNSUITABLE",
                "pillar_3_protein": "HIGH",
                "pillar_4_drug_risk": "LOW",
                "pillar_5_escape": "MEDIUM",
                "pillar_6_validation": "MEDIUM",
            },
            "limitations_and_missing_info": (
                "Measures TOTAL whole-cell protein lysate rather than cell-surface membrane CD19; missing values "
                "occur across TMT plexes for lower-abundance lineage markers."
            ),
            "verification_status": VerificationStatus.VERIFIED.value,
            "verification_source": "NCBI PubMed eSummary (PMID 31978347) + DepMap proteomics specification",
            "inspected_metadata_fields": ["title", "source", "pubdate"],
            "cellgemma_compatibility": "External proteomics validation reference; not RNA input for CellGemma.",
            "verified_at": VERIFICATION_DATE,
        },
        # 12. GSE283984 — CITE-seq CD19+ human B-cell surface protein + scRNA-seq
        {
            "dataset_name": "Multiomic CITE-seq profiling of human peripheral blood CD19+ B cell compartments",
            "accession": "GSE283984",
            "source": "NCBI GEO",
            "source_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE283984",
            "publication_reference": "NCBI PubMed PMID: 41679729 (BioProject PRJNA1196477)",
            "cancer_type": "Non-malignant healthy donor human peripheral blood B cells",
            "cell_type_or_line": "Primary human CD19+ IgM+ IgDlow/- and CD19+ IgM+ IgDhigh peripheral blood B cells",
            "antigen_info": "Simultaneous single-cell RNA and surface protein ADT measurement on CD19+ B cells",
            "antigens_covered": ["CD19", "CD22", "MS4A1", "CD79A"],
            "experimental_design": (
                "CITE-seq (simultaneous transcriptome + antibody-derived tag surface epitope sequencing) "
                "across 3 deidentified human donor samples sorted on CD19+ B-cell subsets."
            ),
            "measurement_type": "10x Genomics scRNA-seq + CITE-seq ADT surface protein",
            "data_modality": "RNA, Protein (Surface)",
            "measurement_categories": [
                MeasurementCategory.CD19_RNA_SINGLE_CELL.value,
                MeasurementCategory.CD19_SURFACE_PROTEIN.value,
                MeasurementCategory.OTHER_SURFACE_PROTEIN.value,
            ],
            "sample_count": 3,
            "sample_count_notes": "3 donor CITE-seq multiplexed libraries verified via GEO SOFT.",
            "has_control_and_treated": False,
            "control_treated_notes": "Compares distinct normal CD19+ B-cell subsets without drug/CAR-T treatment.",
            "has_perturbation_info": False,
            "perturbation_details": "No perturbation; observational single-cell RNA vs. surface epitope comparison.",
            "independent_validation_possible": True,
            "validation_notes": "Supports Pillar 3 testing of single-cell mRNA-to-surface-protein correlation in human B cells.",
            "access_conditions_and_license": "Public open access via NCBI GEO (PRJNA1196477).",
            "download_method": "NCBI GEO FTP / GEOparse.get_GEO('GSE283984')",
            "overall_suitability": SuitabilityLevel.MEDIUM.value,
            "suitability_rationale": (
                "Provides genuine paired single-cell RNA and surface-protein (CITE-seq ADT) data in human "
                "CD19+ B cells, though derived from healthy donors rather than B-ALL tumors."
            ),
            "pillar_suitability": {
                "pillar_1_context": "LOW",
                "pillar_2_regulators": "LOW",
                "pillar_3_protein": "HIGH",
                "pillar_4_drug_risk": "MEDIUM",
                "pillar_5_escape": "MEDIUM",
                "pillar_6_validation": "LOW",
            },
            "limitations_and_missing_info": (
                "Healthy donor B cells rather than malignant B-ALL blasts or CAR-T-treated relapse samples."
            ),
            "verification_status": VerificationStatus.VERIFIED.value,
            "verification_source": "NCBI E-utilities + GEO SOFT (GSE283984)",
            "inspected_metadata_fields": ["title", "summary", "overall_design", "sample_ids", "pubmed_id"],
            "cellgemma_compatibility": "Healthy B-cell RNA modality compatible with CellGemma Source formatting; ADT tags require external Pillar 3 analysis.",
            "verified_at": VERIFICATION_DATE,
        },
        # 13. GSE202083 — PAX5/CD58/CD19 Blinatumomab Resistance SuperSeries
        {
            "dataset_name": "Genome-Wide CRISPR Screen Identifies Pharmacogenomic Determinants of Blinatumomab Resistance in ALL (SuperSeries)",
            "accession": "GSE202083",
            "source": "NCBI GEO",
            "source_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE202083",
            "publication_reference": "Zheng Y et al., Sci Adv (2022 Dec 14), PMID: 36516256",
            "cancer_type": "B-cell acute lymphoblastic leukemia (B-ALL)",
            "cell_type_or_line": "697 and Nalm6 human B-ALL cell lines + human pan-T cells",
            "antigen_info": "CD58 and CD19 determinants of CD19-targeted bispecific T-cell engager (blinatumomab) resistance",
            "antigens_covered": ["CD19", "CD58"],
            "experimental_design": (
                "SuperSeries combining PAX5-edited 697 B-ALL ATAC-seq (GSE202081), ChIP-seq (GSE202082), "
                "and co-cultured pan-T-cell RNA-seq (GSE201831)."
            ),
            "measurement_type": "ChIP-seq, ATAC-seq, and T-cell RNA-seq across subseries",
            "data_modality": "Epigenomic, RNA",
            "measurement_categories": [
                MeasurementCategory.CRISPR_PERTURBATION.value,
                MeasurementCategory.OTHER_ANTIGEN_RNA.value,
            ],
            "sample_count": 36,
            "sample_count_notes": "Combined subseries samples: GSE202081 (8) + GSE202082 (16) + GSE201831 (12).",
            "has_control_and_treated": True,
            "control_treated_notes": "Parental vs. PAX5-edited 697 clones and WT vs. CD19-KO/CD58-KO Nalm6 co-cultures.",
            "has_perturbation_info": True,
            "perturbation_details": "PAX5, CD19, and CD58 genetic edits with blinatumomab immunotherapy challenge.",
            "independent_validation_possible": True,
            "validation_notes": "Useful epigenomic context for B-ALL lineage factor PAX5 (known upstream regulator of CD19).",
            "access_conditions_and_license": "Public open access via NCBI GEO (PRJNA834427).",
            "download_method": "NCBI GEO FTP / GEOparse.get_GEO('GSE202083')",
            "overall_suitability": SuitabilityLevel.MEDIUM.value,
            "suitability_rationale": (
                "Relevant to CD19/CD58 immunotherapy resistance in B-ALL, but subseries RNA-seq (GSE201831) "
                "profiles T cells while B-ALL 697 subseries are ChIP-seq/ATAC-seq rather than tumor RNA-seq."
            ),
            "pillar_suitability": {
                "pillar_1_context": "MEDIUM",
                "pillar_2_regulators": "MEDIUM",
                "pillar_3_protein": "UNSUITABLE",
                "pillar_4_drug_risk": "UNSUITABLE",
                "pillar_5_escape": "MEDIUM",
                "pillar_6_validation": "MEDIUM",
            },
            "limitations_and_missing_info": (
                "Tumor-intrinsic RNA-seq of PAX5-edited B-ALL is not the primary subseries readout in GSE201831."
            ),
            "verification_status": VerificationStatus.VERIFIED.value,
            "verification_source": "NCBI E-utilities + GEO SOFT (GSE202083, GSE202082, GSE201831)",
            "inspected_metadata_fields": ["title", "relations", "overall_design", "pubmed_id"],
            "cellgemma_compatibility": "ChIP/ATAC and T-cell RNA subseries are not direct tumor baseline inputs for CellGemma.",
            "verified_at": VERIFICATION_DATE,
        },
        # 14. GSE342250 — RHOA deletion downregulates CD19 (Mouse A20 B-cell lymphoma)
        {
            "dataset_name": "RHOA Deletion Downregulates CD19 and Promotes Dysfunctional Immune Microenvironments in CAR-T Resistant Large B-cell Lymphomas",
            "accession": "GSE342250",
            "source": "NCBI GEO",
            "source_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE342250",
            "publication_reference": "NCBI PubMed PMID: 42757854",
            "cancer_type": "Large B-cell lymphoma (murine A20 immunocompetent model)",
            "cell_type_or_line": "Mus musculus A20 B-cell lymphoma tumors (WT, sgB2m, shRhoa)",
            "antigen_info": "RHOA deficiency shown to downregulate CD19 and confer CAR-19 resistance",
            "antigens_covered": ["CD19"],
            "experimental_design": (
                "10x Genomics Flex scRNA-seq of mouse A20 B-cell lymphoma tumors harvested from Balb/c mice "
                "comparing WT, sgB2m, and shRhoa with and without CD19 CAR-T exposure."
            ),
            "measurement_type": "Single-cell Fixed RNA Profiling (10x Genomics Flex, Mus musculus)",
            "data_modality": "RNA, Genetic Knockdown",
            "measurement_categories": [
                MeasurementCategory.CD19_RNA_SINGLE_CELL.value,
                MeasurementCategory.CRISPR_PERTURBATION.value,
            ],
            "sample_count": 10,
            "sample_count_notes": "10 GSM samples verified via GEO SOFT.",
            "has_control_and_treated": True,
            "control_treated_notes": "WT vs. shRhoa / sgB2m tumors with and without CAR-T treatment.",
            "has_perturbation_info": True,
            "perturbation_details": "shRhoa knockdown / RHOA deletion and sgB2m knockout plus CD19 CAR-T treatment.",
            "independent_validation_possible": True,
            "validation_notes": "Mechanistic cross-species evidence nominating RHOA as a positive CD19 regulator.",
            "access_conditions_and_license": "Public open access via NCBI GEO.",
            "download_method": "NCBI GEO FTP / GEOparse.get_GEO('GSE342250')",
            "overall_suitability": SuitabilityLevel.MEDIUM.value,
            "suitability_rationale": (
                "Directly connects RHOA loss to CD19 downregulation and CAR-19 resistance at single-cell "
                "resolution, but downgraded from HIGH because the model is murine A20 lymphoma rather than human B-ALL."
            ),
            "pillar_suitability": {
                "pillar_1_context": "MEDIUM",
                "pillar_2_regulators": "MEDIUM",
                "pillar_3_protein": "UNSUITABLE",
                "pillar_4_drug_risk": "UNSUITABLE",
                "pillar_5_escape": "LOW",
                "pillar_6_validation": "MEDIUM",
            },
            "limitations_and_missing_info": (
                "Mouse (Mus musculus) A20 lymphoma model rather than human B-ALL; mouse gene ortholog mapping required."
            ),
            "verification_status": VerificationStatus.VERIFIED.value,
            "verification_source": "NCBI E-utilities + GEO SOFT (GSE342250)",
            "inspected_metadata_fields": ["title", "summary", "overall_design", "sample_ids", "pubmed_id"],
            "cellgemma_compatibility": "Requires mouse-to-human HGNC ortholog mapping; CellGemma decoders are human protein-coding genes.",
            "verified_at": VERIFICATION_DATE,
        },
        # 15. Tahoe-100M — Large-scale single-cell drug perturbation atlas
        {
            "dataset_name": "Tahoe-100M Single-Cell Drug Perturbation Atlas",
            "accession": "TAHOE_100M",
            "source": "Tahoe-100M",
            "source_url": "https://huggingface.co/datasets/tahoebio/Tahoe-100M",
            "publication_reference": "Tahoe Therapeutics / Arc Institute (2025), Hugging Face tahoebio/Tahoe-100M",
            "cancer_type": "Pan-cancer solid tumor cell lines (102 lines across 15 solid organ groups; 0 B-ALL lines)",
            "cell_type_or_line": "102 cancer cell lines (Lung, Bowel, Breast, Pancreas, Skin, Brain, Liver, etc.)",
            "antigen_info": "Covers CD19, CD22, MS4A1, CD79A, and CD276 (B7-H3) in 19,720-gene tahoe decoder",
            "antigens_covered": ["CD276", "CD19", "CD22", "MS4A1", "CD79A"],
            "experimental_design": (
                "95.6 million single-cell RNA profiles across diverse small-molecule drugs, doses, SMILES, "
                "and mechanism-of-action annotations across 102 solid cancer lines."
            ),
            "measurement_type": "Single-cell combinatorial RNA-seq (scRNA-seq)",
            "data_modality": "RNA, Drug-response",
            "measurement_categories": [
                MeasurementCategory.DRUG_INDUCED_EXPRESSION.value,
                MeasurementCategory.OTHER_ANTIGEN_RNA.value,
            ],
            "sample_count": 95624334,
            "sample_count_notes": "95,624,334 single-cell examples recorded in Hugging Face dataset_info.",
            "has_control_and_treated": True,
            "control_treated_notes": "DMSO/vehicle controls paired with small-molecule drug treatments.",
            "has_perturbation_info": True,
            "perturbation_details": "Small-molecule perturbations with drug names, canonical SMILES, PubChem CIDs, and MoA tags.",
            "independent_validation_possible": True,
            "validation_notes": "HIGH for B7-H3 (CD276) solid-tumor validation; CellGemma training leakage must be respected via held-out splits.",
            "access_conditions_and_license": "Public open access under CC0 1.0 Universal (CC0-1.0).",
            "download_method": "Hugging Face datasets / Parquet metadata (pseudobulk_differential_expression + metadata parquets)",
            "overall_suitability": SuitabilityLevel.MEDIUM.value,
            "suitability_rationale": (
                "Backbone for CellGemma's primary small-molecule decoder ('tahoe') and ideal for B7-H3 solid-tumor "
                "generalization, but inspection of cell_line_metadata.parquet confirmed 0 B-ALL or hematologic lines."
            ),
            "pillar_suitability": {
                "pillar_1_context": "LOW",
                "pillar_2_regulators": "HIGH",
                "pillar_3_protein": "UNSUITABLE",
                "pillar_4_drug_risk": "LOW",
                "pillar_5_escape": "MEDIUM",
                "pillar_6_validation": "HIGH",
            },
            "limitations_and_missing_info": (
                "No B-ALL or lymphoid cell lines present in cell_line_metadata.parquet (solid-tumor panel only); "
                "used in CellGemma fine-tuning, requiring strict held-out split adherence."
            ),
            "verification_status": VerificationStatus.VERIFIED.value,
            "verification_source": "Hugging Face API + live inspection of metadata/cell_line_metadata.parquet (102 unique lines)",
            "inspected_metadata_fields": ["cardData", "dataset_info", "cell_line_metadata.parquet"],
            "cellgemma_compatibility": "Direct match for CellGemma 'tahoe' ExpressionDecoder (19,720 genes; all target genes present).",
            "verified_at": VERIFICATION_DATE,
        },
        # 16. GSE139944 — SciPlex 3
        {
            "dataset_name": "SciPlex 3: Massively multiplex chemical transcriptomics at single cell resolution",
            "accession": "GSE139944",
            "source": "NCBI GEO",
            "source_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE139944",
            "publication_reference": "Srivatsan SR et al., Science (2020 Jan), PMID: 31806696",
            "cancer_type": "Lung adenocarcinoma (A549), CML (K562), breast cancer (MCF7)",
            "cell_type_or_line": "A549, K562, MCF7 (plus NIH3T3/HEK293T)",
            "antigen_info": "Transcriptome-wide drug responses including CD276 and CD19 gene counts in K562/solid lines",
            "antigens_covered": ["CD276", "CD19"],
            "experimental_design": (
                "Single-cell combinatorial indexing RNA-seq (sci-RNA-seq3) of A549, K562, and MCF7 cells "
                "exposed to 188 small molecules across multiple concentrations."
            ),
            "measurement_type": "Single-cell sci-RNA-seq3",
            "data_modality": "RNA, Drug-response",
            "measurement_categories": [
                MeasurementCategory.DRUG_INDUCED_EXPRESSION.value,
                MeasurementCategory.OTHER_ANTIGEN_RNA.value,
            ],
            "sample_count": 4,
            "sample_count_notes": "4 pooled GEO library submissions representing ~650,000 hashed single-cell transcriptomes.",
            "has_control_and_treated": True,
            "control_treated_notes": "Vehicle controls vs. multi-dose compound treatments.",
            "has_perturbation_info": True,
            "perturbation_details": "Small-molecule chemical perturbations with dose and mechanism-of-action annotations.",
            "independent_validation_possible": True,
            "validation_notes": "Supports secondary drug MoA benchmarking on held-out CellGemma splits.",
            "access_conditions_and_license": "Public open access via NCBI GEO (BioProject PRJNA587707).",
            "download_method": "NCBI GEO FTP / GEOparse.get_GEO('GSE139944') supplementary count matrices",
            "overall_suitability": SuitabilityLevel.MEDIUM.value,
            "suitability_rationale": (
                "Matches CellGemma's 'sciplex' decoder and tests dose-dependent drug mechanisms, but includes "
                "K562 (CML) rather than B-ALL tumor lines."
            ),
            "pillar_suitability": {
                "pillar_1_context": "LOW",
                "pillar_2_regulators": "HIGH",
                "pillar_3_protein": "UNSUITABLE",
                "pillar_4_drug_risk": "LOW",
                "pillar_5_escape": "LOW",
                "pillar_6_validation": "MEDIUM",
            },
            "limitations_and_missing_info": (
                "No B-ALL cell lines (K562 is myeloid/erythroid CML); part of CellGemma fine-tuning corpus."
            ),
            "verification_status": VerificationStatus.VERIFIED.value,
            "verification_source": "NCBI E-utilities + GEO SOFT (GSE139944) + PubMed PMID 31806696",
            "inspected_metadata_fields": ["title", "summary", "overall_design", "sample_ids", "pubmed_id"],
            "cellgemma_compatibility": "Direct match for CellGemma 'sciplex' ExpressionDecoder (18,947 genes; all target genes present).",
            "verified_at": VERIFICATION_DATE,
        },
        # 17. GSE92742 — LINCS L1000 Phase I
        {
            "dataset_name": "LINCS L1000 Connectivity Map Perturbational Profiles Phase I",
            "accession": "GSE92742",
            "source": "LINCS",
            "source_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE92742",
            "publication_reference": "Subramanian A et al., Cell (2017 Nov 30), PMID: 29195078",
            "cancer_type": "Broad human cancer and primary cell-line panel",
            "cell_type_or_line": "LINCS core and touchstone human cell lines",
            "antigen_info": "Bulk L1000 profiles (978 measured landmark genes + inferred transcriptome; CD19 inferred)",
            "antigens_covered": ["CD19", "CD22", "MS4A1", "CD79A"],
            "experimental_design": (
                "High-throughput Luminex L1000 bead-based bulk gene-expression profiling across thousands of "
                "small molecules and genetic perturbations (1,319,138 Phase I profiles)."
            ),
            "measurement_type": "Bulk L1000 Luminex bead expression array (landmark + inferred genes)",
            "data_modality": "RNA, Drug-response, Genetic Perturbation",
            "measurement_categories": [
                MeasurementCategory.DRUG_INDUCED_EXPRESSION.value,
                MeasurementCategory.CD19_RNA_BULK.value,
            ],
            "sample_count": 1319138,
            "sample_count_notes": "1,319,138 perturbational profiles documented in official GEO Series title/summary (0 GSM rows, GCTX matrix).",
            "has_control_and_treated": True,
            "control_treated_notes": "Plate-matched DMSO vehicle and empty-vector controls vs. treated signatures.",
            "has_perturbation_info": True,
            "perturbation_details": "Chemical compounds, shRNA knockdowns, and cDNA overexpression across doses/time points.",
            "independent_validation_possible": True,
            "validation_notes": "Wide drug coverage; must use matched bulk 'l1000' decoder and never mix with scRNA results.",
            "access_conditions_and_license": "Public open access via NCBI GEO supplementary GCTX files.",
            "download_method": "NCBI GEO supplementary GCTX downloads / cmapPy",
            "overall_suitability": SuitabilityLevel.MEDIUM.value,
            "suitability_rationale": (
                "Broadest public chemical perturbation compendium with a dedicated CellGemma 'l1000' decoder, "
                "but bulk L1000 relies on inferred rather than directly measured CD19 expression and lacks B-ALL depth."
            ),
            "pillar_suitability": {
                "pillar_1_context": "LOW",
                "pillar_2_regulators": "MEDIUM",
                "pillar_3_protein": "UNSUITABLE",
                "pillar_4_drug_risk": "LOW",
                "pillar_5_escape": "LOW",
                "pillar_6_validation": "MEDIUM",
            },
            "limitations_and_missing_info": (
                "Bulk L1000 assay measures 978 landmark transcripts and computationally infers the rest; CellGemma "
                "l1000 decoder contains 11,923 genes and lacks CD276 and SPPL3. CellGemma unseen-cell-line Pearson delta on L1000 is low (0.15)."
            ),
            "verification_status": VerificationStatus.VERIFIED.value,
            "verification_source": "NCBI E-utilities + GEO SOFT (GSE92742) + CellGemma l1000 decoder check",
            "inspected_metadata_fields": ["title", "summary", "overall_design", "pubmed_id"],
            "cellgemma_compatibility": "Direct match for CellGemma 'l1000' decoder (11,923 genes; CD276 & SPPL3 missing; do not mix with scRNA).",
            "verified_at": VERIFICATION_DATE,
        },
        # 18. GSE70138 — LINCS L1000 Phase II
        {
            "dataset_name": "LINCS L1000 Connectivity Map Perturbational Profiles Phase II",
            "accession": "GSE70138",
            "source": "LINCS",
            "source_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE70138",
            "publication_reference": "Broad Institute LINCS Center for Transcriptomics (2017)",
            "cancer_type": "Broad human cancer cell-line panel",
            "cell_type_or_line": "LINCS expanded cancer cell-line panel",
            "antigen_info": "Bulk L1000 drug-induced expression signatures across expanded chemical library",
            "antigens_covered": ["CD19", "CD22", "MS4A1", "CD79A"],
            "experimental_design": "Phase II expansion of L1000 bulk small-molecule perturbational profiling (354,123 profiles).",
            "measurement_type": "Bulk L1000 Luminex bead expression array",
            "data_modality": "RNA, Drug-response",
            "measurement_categories": [
                MeasurementCategory.DRUG_INDUCED_EXPRESSION.value,
                MeasurementCategory.CD19_RNA_BULK.value,
            ],
            "sample_count": 354123,
            "sample_count_notes": "354,123 perturbational profiles documented in GEO Series title (GCTX supplementary distribution).",
            "has_control_and_treated": True,
            "control_treated_notes": "Plate-matched vehicle controls vs. small-molecule perturbations.",
            "has_perturbation_info": True,
            "perturbation_details": "Expanded small-molecule compound panel with dose and time metadata.",
            "independent_validation_possible": True,
            "validation_notes": "Secondary bulk drug-response check alongside GSE92742.",
            "access_conditions_and_license": "Public open access via NCBI GEO supplementary GCTX files.",
            "download_method": "NCBI GEO supplementary GCTX downloads / cmapPy",
            "overall_suitability": SuitabilityLevel.MEDIUM.value,
            "suitability_rationale": (
                "Expands chemical perturbation coverage beyond Phase I, subject to the same L1000 bulk assay "
                "inference constraints and CellGemma training overlap."
            ),
            "pillar_suitability": {
                "pillar_1_context": "LOW",
                "pillar_2_regulators": "MEDIUM",
                "pillar_3_protein": "UNSUITABLE",
                "pillar_4_drug_risk": "LOW",
                "pillar_5_escape": "LOW",
                "pillar_6_validation": "MEDIUM",
            },
            "limitations_and_missing_info": (
                "Bulk inferred gene assay; incompatible with single-cell decoders; lacks CD276 and SPPL3 in CellGemma l1000 decoder."
            ),
            "verification_status": VerificationStatus.VERIFIED.value,
            "verification_source": "NCBI E-utilities + GEO SOFT (GSE70138)",
            "inspected_metadata_fields": ["title", "summary", "overall_design"],
            "cellgemma_compatibility": "Direct match for CellGemma 'l1000' decoder (bulk only; 11,923 genes).",
            "verified_at": VERIFICATION_DATE,
        },
        # 19. GSE133344 — Norman Combinatorial Perturb-seq
        {
            "dataset_name": "Norman Combinatorial CRISPRa Perturb-seq in K562 Cells",
            "accession": "GSE133344",
            "source": "NCBI GEO",
            "source_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE133344",
            "publication_reference": "Norman TM et al., Science (2019 Aug 23), PMID: 31395745",
            "cancer_type": "Chronic myelogenous leukemia (K562)",
            "cell_type_or_line": "K562 human leukemia cell line",
            "antigen_info": "Single-cell CRISPR activation transcriptome response across transcription factors & signaling genes",
            "antigens_covered": ["CD19", "CD22", "CD276"],
            "experimental_design": (
                "Pooled single-cell CRISPR activation (CRISPRa) Perturb-seq profiling single and pairwise gene "
                "overexpressions across 16 sequencing lanes."
            ),
            "measurement_type": "Single-cell Perturb-seq (10x Genomics scRNA-seq + sgRNA capture)",
            "data_modality": "RNA, CRISPR Perturbation",
            "measurement_categories": [
                MeasurementCategory.CRISPR_PERTURBATION.value,
                MeasurementCategory.OTHER_ANTIGEN_RNA.value,
            ],
            "sample_count": 16,
            "sample_count_notes": "16 GEO GSM sequencing lanes verified via GEO SOFT.",
            "has_control_and_treated": True,
            "control_treated_notes": "Non-targeting control sgRNAs vs. single and combinatorial CRISPRa perturbations.",
            "has_perturbation_info": True,
            "perturbation_details": "Single and pairwise CRISPRa transcriptional activation screens in K562.",
            "independent_validation_possible": True,
            "validation_notes": "Evaluates combinatorial regulator activation generalization on held-out CellGemma splits.",
            "access_conditions_and_license": "Public open access via NCBI GEO (BioProject PRJNA551220).",
            "download_method": "NCBI GEO FTP / GEOparse.get_GEO('GSE133344')",
            "overall_suitability": SuitabilityLevel.MEDIUM.value,
            "suitability_rationale": (
                "Matches CellGemma's 'norman' decoder for CRISPRa regulator discovery, but K562 is myeloid/erythroid "
                "CML rather than CD19-positive B-ALL."
            ),
            "pillar_suitability": {
                "pillar_1_context": "LOW",
                "pillar_2_regulators": "MEDIUM",
                "pillar_3_protein": "UNSUITABLE",
                "pillar_4_drug_risk": "UNSUITABLE",
                "pillar_5_escape": "LOW",
                "pillar_6_validation": "MEDIUM",
            },
            "limitations_and_missing_info": (
                "K562 cells do not represent B-ALL biology; CellGemma was fine-tuned on Norman Perturb-seq."
            ),
            "verification_status": VerificationStatus.VERIFIED.value,
            "verification_source": "NCBI E-utilities + GEO SOFT (GSE133344) + PubMed PMID 31395745",
            "inspected_metadata_fields": ["title", "summary", "overall_design", "sample_ids", "pubmed_id"],
            "cellgemma_compatibility": "Direct match for CellGemma 'norman' ExpressionDecoder (18,149 genes).",
            "verified_at": VERIFICATION_DATE,
        },
        # 20. Nadig & Replogle Genome-Scale Perturb-seq Summary Statistics
        {
            "dataset_name": "Nadig & Replogle Genome-Scale CRISPRi Perturb-Seq Differential Expression Atlas (HepG2, Jurkat, K562, RPE1)",
            "accession": "FIGSHARE_29498366",
            "source": "Figshare",
            "source_url": "https://figshare.com/articles/dataset/Differential_Expression_Summary_Statistics_for_Perturb-Seq_datasets_analyzed_in_Nadig_et_al_2025_Nature_Genetics_/29498366",
            "publication_reference": "Nadig A et al., Nat Genet (2025), DOI: 10.6084/m9.figshare.29498366.v1 (building on Replogle et al., Cell 2022)",
            "cancer_type": "CML (K562), T-ALL (Jurkat), Hepatocellular (HepG2), Retinal epithelial (RPE1)",
            "cell_type_or_line": "K562, Jurkat, HepG2, RPE1",
            "antigen_info": "Transcriptome-wide CRISPRi knockdown responses across 18,238 genes in CellGemma genetic decoders",
            "antigens_covered": ["CD19", "CD22", "MS4A1", "CD79A", "CD276"],
            "experimental_design": (
                "Genome-scale single-cell CRISPRi Perturb-seq screens measuring transcriptional responses to "
                "individual gene knockdowns across four human cell lines."
            ),
            "measurement_type": "Single-cell CRISPRi Perturb-seq differential expression statistics",
            "data_modality": "RNA, CRISPR Perturbation",
            "measurement_categories": [
                MeasurementCategory.CRISPR_PERTURBATION.value,
                MeasurementCategory.OTHER_ANTIGEN_RNA.value,
            ],
            "sample_count": None,
            "sample_count_notes": "Multi-cell-line summary matrix across thousands of single-gene CRISPRi perturbations.",
            "has_control_and_treated": True,
            "control_treated_notes": "Non-targeting sgRNA controls vs. gene-specific CRISPRi knockdowns.",
            "has_perturbation_info": True,
            "perturbation_details": "Single-gene CRISPRi knockdowns covering expressed and non-essential regulators.",
            "independent_validation_possible": True,
            "validation_notes": "Primary reference for CellGemma virtual CRISPR regulator route ('k562', 'jurkat', 'hepg2', 'rpe1').",
            "access_conditions_and_license": "Public open access via Figshare (DOI 10.6084/m9.figshare.29498366.v1).",
            "download_method": "Figshare REST API / direct Figshare download",
            "overall_suitability": SuitabilityLevel.MEDIUM.value,
            "suitability_rationale": (
                "Powers CellGemma's four genetic-perturbation decoders (k562, jurkat, hepg2, rpe1), but none "
                "of the four lines are B-ALL (Jurkat is T-cell ALL and K562 is CML)."
            ),
            "pillar_suitability": {
                "pillar_1_context": "LOW",
                "pillar_2_regulators": "MEDIUM",
                "pillar_3_protein": "UNSUITABLE",
                "pillar_4_drug_risk": "UNSUITABLE",
                "pillar_5_escape": "LOW",
                "pillar_6_validation": "MEDIUM",
            },
            "limitations_and_missing_info": (
                "Lacks a B-cell leukemia (B-ALL) line; CellGemma trained directly on these Perturb-seq sets."
            ),
            "verification_status": VerificationStatus.VERIFIED.value,
            "verification_source": "Figshare API search & Hugging Face CellGemma decoder audit (18,238 genes each)",
            "inspected_metadata_fields": ["title", "doi", "url_public_html"],
            "cellgemma_compatibility": "Direct match for CellGemma 'k562', 'jurkat', 'hepg2', 'rpe1' decoders.",
            "verified_at": VERIFICATION_DATE,
        },
        # 21. CZ CELLxGENE HTAN-CHOP KMT2A-rearranged B-ALL Single-Cell Multiomics
        {
            "dataset_name": "HTAN-CHOP: Single-cell multiomics reveals resistant populations in KMT2A-rearranged B-ALL",
            "accession": "CXG_10EC9198",
            "source": "CELLxGENE",
            "source_url": "https://cellxgene.cziscience.com/collections/10ec9198-584e-4a7e-8a24-4a332915a4ef",
            "publication_reference": "Chen C et al., Blood (2022), DOI: 10.1182/blood.2021013442",
            "cancer_type": "KMT2A-rearranged B-cell acute lymphoblastic leukemia (B-ALL)",
            "cell_type_or_line": "Primary pediatric B-ALL patient bone marrow blasts and immune cells",
            "antigen_info": "CD19, CD22, MS4A1, CD79A single-cell expression across plastic/resistant B-ALL blast states",
            "antigens_covered": ["CD19", "CD22", "MS4A1", "CD79A"],
            "experimental_design": "10x Genomics 3' v3 scRNA-seq across 2 curated datasets totaling 164,901 primary cells.",
            "measurement_type": "Single-cell RNA-seq (10x 3' v3, AnnData/H5AD)",
            "data_modality": "RNA",
            "measurement_categories": [
                MeasurementCategory.CD19_RNA_SINGLE_CELL.value,
                MeasurementCategory.OTHER_ANTIGEN_RNA.value,
            ],
            "sample_count": 164901,
            "sample_count_notes": "164,901 cells across 2 curated datasets verified via CZ CELLxGENE Discover API.",
            "has_control_and_treated": False,
            "control_treated_notes": "Clinical disease plasticity atlas across patient samples.",
            "has_perturbation_info": False,
            "perturbation_details": "Clinical disease cohort without controlled in vitro drug perturbation.",
            "independent_validation_possible": False,
            "validation_notes": "Cannot serve as blind validation if included in CellGemma pre-training on CELLxGENE.",
            "access_conditions_and_license": "Public open access via CZ CELLxGENE Discover (CC BY 4.0).",
            "download_method": "CZ CELLxGENE Discover API / cellxgene-census",
            "overall_suitability": SuitabilityLevel.MEDIUM.value,
            "suitability_rationale": (
                "Large standardized primary B-ALL single-cell atlas (164,901 cells) useful for defining "
                "antigen-low vs. antigen-high primary B-ALL cell states, tempered by potential CellGemma pre-training overlap."
            ),
            "pillar_suitability": {
                "pillar_1_context": "HIGH",
                "pillar_2_regulators": "LOW",
                "pillar_3_protein": "UNSUITABLE",
                "pillar_4_drug_risk": "LOW",
                "pillar_5_escape": "HIGH",
                "pillar_6_validation": "LOW",
            },
            "limitations_and_missing_info": (
                "CZ CELLxGENE corpus was used in CellGemma pre-training, creating potential training-set leakage for Pillar 6."
            ),
            "verification_status": VerificationStatus.VERIFIED.value,
            "verification_source": "CZ CELLxGENE Discover REST API (/curation/v1/collections/10ec9198...)",
            "inspected_metadata_fields": ["collection_id", "doi", "datasets.cell_count", "assay", "disease"],
            "cellgemma_compatibility": "Standardized human HGNC AnnData compatible with CellGemma Source preprocessing (verify pre-training overlap).",
            "verified_at": VERIFICATION_DATE,
        },
        # 22. CZ CELLxGENE B-cell NHL post-CD19 CAR-T Bone Marrow Atlas
        {
            "dataset_name": "Single-cell RNA sequencing of bone marrow from healthy donors and B-cell lymphoma patients after CD19 CAR-T",
            "accession": "CXG_26B5B4F6",
            "source": "CELLxGENE",
            "source_url": "https://cellxgene.cziscience.com/collections/26b5b4f6-828c-4791-b4a3-abb19e3b1952",
            "publication_reference": "Cell Reports Medicine (2023), DOI: 10.1016/j.xcrm.2023.101158",
            "cancer_type": "B-cell non-Hodgkin lymphoma (plus healthy donor bone marrow)",
            "cell_type_or_line": "Primary bone marrow mononuclear cells (normal + post-CAR19 patient marrow)",
            "antigen_info": "CD19, CD22, MS4A1, CD79A single-cell expression across B-lineage and healthy marrow niches",
            "antigens_covered": ["CD19", "CD22", "MS4A1", "CD79A"],
            "experimental_design": "10x Genomics 5' v1 scRNA-seq of 92,676 bone marrow cells from healthy donors and CD19 CAR-T-treated patients.",
            "measurement_type": "Single-cell RNA-seq (10x 5' v1)",
            "data_modality": "RNA, Clinical Context",
            "measurement_categories": [
                MeasurementCategory.CD19_RNA_SINGLE_CELL.value,
                MeasurementCategory.CYTOKINE_OR_CLINICAL_CONTEXT.value,
            ],
            "sample_count": 92676,
            "sample_count_notes": "92,676 cells in 1 curated dataset verified via CZ CELLxGENE Discover API.",
            "has_control_and_treated": True,
            "control_treated_notes": "Healthy donor controls vs. post-CD19 CAR-T lymphoma patient bone marrow.",
            "has_perturbation_info": True,
            "perturbation_details": "Clinical CD19 CAR-T therapy exposure.",
            "independent_validation_possible": False,
            "validation_notes": "Useful healthy bone-marrow context; not an independent B-ALL test set.",
            "access_conditions_and_license": "Public open access via CZ CELLxGENE Discover.",
            "download_method": "CZ CELLxGENE Discover API / H5AD download",
            "overall_suitability": SuitabilityLevel.MEDIUM.value,
            "suitability_rationale": (
                "Captures normal bone marrow and post-CAR19 lymphoma B cells, supporting healthy-marrow safety "
                "baselines, though lymphoma rather than B-ALL and pre-trained in CELLxGENE."
            ),
            "pillar_suitability": {
                "pillar_1_context": "MEDIUM",
                "pillar_2_regulators": "LOW",
                "pillar_3_protein": "UNSUITABLE",
                "pillar_4_drug_risk": "MEDIUM",
                "pillar_5_escape": "MEDIUM",
                "pillar_6_validation": "LOW",
            },
            "limitations_and_missing_info": (
                "B-cell NHL rather than B-ALL; CELLxGENE overlap with CellGemma pre-training."
            ),
            "verification_status": VerificationStatus.VERIFIED.value,
            "verification_source": "CZ CELLxGENE Discover REST API (/curation/v1/collections/26b5b4f6...)",
            "inspected_metadata_fields": ["collection_id", "doi", "datasets.cell_count", "assay", "disease"],
            "cellgemma_compatibility": "Standardized AnnData format for baseline state inspection.",
            "verified_at": VERIFICATION_DATE,
        },
        # 23. PXD078136 — PRIDE Triciribine Proteomic Profiling in ALL
        {
            "dataset_name": "Proteomic profiling of triciribine in acute lymphoblastic leukemia",
            "accession": "PXD078136",
            "source": "PRIDE",
            "source_url": "https://www.ebi.ac.uk/pride/archive/projects/PXD078136",
            "publication_reference": "EBI PRIDE Submission PXD078136 (manuscript reference pending link)",
            "cancer_type": "Acute lymphoblastic leukemia (ALL)",
            "cell_type_or_line": "Human ALL cellular models (DMSO vehicle vs. 1 uM triciribine at 6h and 24h)",
            "antigen_info": "Drug-perturbed whole-cell proteome changes in ALL (requires checking CD19 detection coverage)",
            "antigens_covered": ["CD19", "CD22"],
            "experimental_design": (
                "Quantitative whole-cell proteomics of ALL models treated with 1 uM triciribine vs. DMSO "
                "vehicle across 4 biological replicates per condition at 6h and 24h."
            ),
            "measurement_type": "Whole-cell quantitative LC-MS/MS proteomics (Orbitrap Exploris 480 / Q Exactive HF; TOTAL PROTEIN)",
            "data_modality": "Protein (Total), Drug-response",
            "measurement_categories": [
                MeasurementCategory.CD19_TOTAL_PROTEIN.value,
                MeasurementCategory.OTHER_TOTAL_PROTEIN.value,
            ],
            "sample_count": 3,
            "sample_count_notes": "3 sample attribute groups with 4 biological replicates per condition documented in PRIDE protocol.",
            "has_control_and_treated": True,
            "control_treated_notes": "DMSO vehicle control vs. 1 uM triciribine drug treatment.",
            "has_perturbation_info": True,
            "perturbation_details": "1 uM triciribine (purine/AKT inhibitor analog) at 6h and 24h.",
            "independent_validation_possible": True,
            "validation_notes": "Supports testing whether drug-induced proteomic shifts include total CD19/CD22 changes.",
            "access_conditions_and_license": "Public open access via EBI PRIDE Archive.",
            "download_method": "PRIDE REST API / FTP (https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD078136)",
            "overall_suitability": SuitabilityLevel.MEDIUM.value,
            "suitability_rationale": (
                "Rare drug-perturbed quantitative proteomics dataset in ALL, but measures whole-cell total protein "
                "for a single drug (triciribine) without surfaceome enrichment or linked publication yet."
            ),
            "pillar_suitability": {
                "pillar_1_context": "LOW",
                "pillar_2_regulators": "LOW",
                "pillar_3_protein": "MEDIUM",
                "pillar_4_drug_risk": "LOW",
                "pillar_5_escape": "LOW",
                "pillar_6_validation": "LOW",
            },
            "limitations_and_missing_info": (
                "Whole-cell lysate proteomics (not cell-surface enriched); single drug (triciribine); no linked peer-reviewed PMID yet."
            ),
            "verification_status": VerificationStatus.VERIFIED.value,
            "verification_source": "EBI PRIDE REST API v2 (PXD078136 metadata and sampleProcessingProtocol)",
            "inspected_metadata_fields": ["title", "sampleProcessingProtocol", "projectDescription", "instruments"],
            "cellgemma_compatibility": "Proteomics-only drug readout; useful as external protein validation if triciribine is tested.",
            "verified_at": VERIFICATION_DATE,
        },
        # 24. PMC9188573 / GSE130663 — SPPL3 CD19 Glycosylation Post-Translational Escape Study
        {
            "dataset_name": "Antigen glycosylation regulates efficacy of CAR T cells targeting CD19 (SPPL3 escape benchmark)",
            "accession": "PMC9188573",
            "source": "Published Literature",
            "source_url": "https://pmc.ncbi.nlm.nih.gov/articles/PMC9188573/",
            "publication_reference": "Heard A et al., Nat Commun (2022 Jun 11), PMID: 35690611 (guide data via GSE130663)",
            "cancer_type": "B-cell acute lymphoblastic leukemia / B-cell malignancies",
            "cell_type_or_line": "Human Nalm6 B-ALL cells (CRISPR/Cas9 SPPL3 loss & overexpression)",
            "antigen_info": "SPPL3 post-translational glycosylation changes altering CAR-T CD19 epitope recognition without RNA loss",
            "antigens_covered": ["CD19"],
            "experimental_design": (
                "Genome-wide CRISPR/Cas9 screen and functional flow-cytometry/glycosylation assays establishing "
                "SPPL3 as an RNA-blind post-translational regulator of CD19 CAR-T recognition."
            ),
            "measurement_type": "CRISPR guide sequencing (GSE130663) + flow-cytometry surface epitope & glycosylation assays",
            "data_modality": "CRISPR Perturbation, Literature Benchmark",
            "measurement_categories": [
                MeasurementCategory.LITERATURE_CURATED_EVIDENCE.value,
                MeasurementCategory.CRISPR_PERTURBATION.value,
            ],
            "sample_count": 45,
            "sample_count_notes": "45 samples in linked SuperSeries GSE130663 (PMID 35690611 / 32001516).",
            "has_control_and_treated": True,
            "control_treated_notes": "Wild-type vs. SPPL3-perturbed Nalm6 cells under CAR-T challenge.",
            "has_perturbation_info": True,
            "perturbation_details": "SPPL3 knockout and overexpression altering CD19 N-glycosylation.",
            "independent_validation_possible": True,
            "validation_notes": "Designated RNA-blind negative-control benchmark for AntigenBench and Pillar 1/3.",
            "access_conditions_and_license": "Open access PMC article (CC BY 4.0) + public GEO guide library (GSE130663).",
            "download_method": "PMC Open Access / GEO GSE130663 / curated AntigenBench table",
            "overall_suitability": SuitabilityLevel.MEDIUM.value,
            "suitability_rationale": (
                "Critical negative-control benchmark proving post-translational CD19 glycosylation (SPPL3) alters "
                "CAR-T susceptibility independently of CD19 mRNA abundance."
            ),
            "pillar_suitability": {
                "pillar_1_context": "HIGH",
                "pillar_2_regulators": "MEDIUM",
                "pillar_3_protein": "HIGH",
                "pillar_4_drug_risk": "UNSUITABLE",
                "pillar_5_escape": "LOW",
                "pillar_6_validation": "HIGH",
            },
            "limitations_and_missing_info": (
                "Post-translational glycosylation mechanism is invisible to transcriptomic models like CellGemma; "
                "must be used as an explicit RNA-blind negative control rather than an RNA recovery target."
            ),
            "verification_status": VerificationStatus.VERIFIED.value,
            "verification_source": "NCBI PMC XML + PubMed PMID 35690611 + GEO GSE130663",
            "inspected_metadata_fields": ["title", "authors", "data_availability", "pmid"],
            "cellgemma_compatibility": "Negative-control mechanism benchmark (SPPL3 is absent from CellGemma l1000 decoder and post-translational in effect).",
            "verified_at": VERIFICATION_DATE,
        },
        # 25. GSE201831 — LOW (Title looks like ALL blinatumomab RNA-seq, actually T-cell RNA-seq!)
        {
            "dataset_name": "Genome-Wide CRISPR Screen Identifies Pharmacogenomic Determinants of Blinatumomab Resistance in ALL [T-cell RNA-seq]",
            "accession": "GSE201831",
            "source": "NCBI GEO",
            "source_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE201831",
            "publication_reference": "Zheng Y et al., Sci Adv (2022 Dec 14), PMID: 36516256",
            "cancer_type": "B-ALL co-culture (sequenced cells are healthy human pan-T cells, NOT B-ALL blasts)",
            "cell_type_or_line": "Human pan-T cells co-cultured with Nalm6 (WT, CD58-KO, CD19-KO)",
            "antigen_info": "Measures T-cell activation transcriptomes upon CD19-KO or CD58-KO Nalm6 stimulation",
            "antigens_covered": ["CD19", "CD58"],
            "experimental_design": (
                "Total RNA-seq purified from human pan-T cells after co-culture with parental, CD58-KO, or "
                "CD19-KO Nalm6 cells with/without blinatumomab."
            ),
            "measurement_type": "Bulk RNA-seq of effector T cells (not leukemia tumor cells)",
            "data_modality": "RNA",
            "measurement_categories": [MeasurementCategory.OTHER_ANTIGEN_RNA.value],
            "sample_count": 12,
            "sample_count_notes": "12 GSM samples verified via GEO SOFT.",
            "has_control_and_treated": True,
            "control_treated_notes": "Parental vs. CD19-KO/CD58-KO Nalm6 co-culture with/without blinatumomab.",
            "has_perturbation_info": True,
            "perturbation_details": "Blinatumomab + Nalm6 target antigen KO affecting T-cell activation readout.",
            "independent_validation_possible": False,
            "validation_notes": "Cannot validate tumor-intrinsic CD19 regulation because sequenced RNA comes from T cells.",
            "access_conditions_and_license": "Public open access via NCBI GEO.",
            "download_method": "NCBI GEO FTP / GEOparse.get_GEO('GSE201831')",
            "overall_suitability": SuitabilityLevel.LOW.value,
            "suitability_rationale": (
                "Despite a promising title mentioning ALL and CD19, metadata inspection confirmed that total RNA was "
                "purified from pan-T cells rather than Nalm6 B-ALL cells."
            ),
            "pillar_suitability": {
                "pillar_1_context": "LOW",
                "pillar_2_regulators": "UNSUITABLE",
                "pillar_3_protein": "UNSUITABLE",
                "pillar_4_drug_risk": "UNSUITABLE",
                "pillar_5_escape": "LOW",
                "pillar_6_validation": "LOW",
            },
            "limitations_and_missing_info": (
                "Wrong cellular compartment sequenced (effector T cells instead of B-ALL tumor cells)."
            ),
            "verification_status": VerificationStatus.VERIFIED.value,
            "verification_source": "NCBI GEO SOFT inspection (GSE201831 !Series_overall_design)",
            "inspected_metadata_fields": ["title", "summary", "overall_design", "sample_ids"],
            "cellgemma_compatibility": "Not suitable as B-ALL tumor baseline.",
            "verified_at": VERIFICATION_DATE,
        },
        # 26. GSE344578 — LOW (CD19+ B-cell RNA-seq in Multiple Sclerosis, non-oncology)
        {
            "dataset_name": "EBV reactivation priming of the peripheral immune system in multiple sclerosis relapse [CD19+ B cell bulk RNA-seq]",
            "accession": "GSE344578",
            "source": "NCBI GEO",
            "source_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE344578",
            "publication_reference": "NCBI PubMed PMID: 42749888",
            "cancer_type": "Non-oncology (Multiple Sclerosis autoimmune peripheral CD19+ B cells)",
            "cell_type_or_line": "Sorted peripheral CD19+ B cells from MS patients and controls",
            "antigen_info": "CD19+ sorted healthy/autoimmune B-cell RNA baseline (not B-cell malignancy)",
            "antigens_covered": ["CD19", "CD22", "MS4A1", "CD79A"],
            "experimental_design": "Bulk RNA-seq of 130 peripheral CD19+ B-cell samples across MS relapse/remission states.",
            "measurement_type": "Bulk RNA-seq",
            "data_modality": "RNA",
            "measurement_categories": [MeasurementCategory.CD19_RNA_BULK.value],
            "sample_count": 130,
            "sample_count_notes": "130 GSM samples verified via GEO eSummary.",
            "has_control_and_treated": False,
            "control_treated_notes": "Autoimmune disease states without cancer therapy or CAR-T resistance.",
            "has_perturbation_info": False,
            "perturbation_details": "No drug or CRISPR antigen-modulation perturbation.",
            "independent_validation_possible": False,
            "validation_notes": "Indirect non-malignant B-cell baseline reference only.",
            "access_conditions_and_license": "Public open access via NCBI GEO.",
            "download_method": "NCBI GEO FTP / GEOparse.get_GEO('GSE344578')",
            "overall_suitability": SuitabilityLevel.LOW.value,
            "suitability_rationale": (
                "Large cohort of human CD19+ B cells, but non-cancer autoimmune multiple sclerosis context "
                "does not model malignant B-ALL or CAR-T antigen loss."
            ),
            "pillar_suitability": {
                "pillar_1_context": "LOW",
                "pillar_2_regulators": "UNSUITABLE",
                "pillar_3_protein": "UNSUITABLE",
                "pillar_4_drug_risk": "LOW",
                "pillar_5_escape": "UNSUITABLE",
                "pillar_6_validation": "UNSUITABLE",
            },
            "limitations_and_missing_info": (
                "Non-malignant autoimmune condition; no CAR-T exposure or CD19-negative antigen escape."
            ),
            "verification_status": VerificationStatus.VERIFIED.value,
            "verification_source": "NCBI E-utilities GDS eSummary (GSE344578)",
            "inspected_metadata_fields": ["title", "n_samples", "taxon", "pubmed_ids"],
            "cellgemma_compatibility": "Healthy/autoimmune B-cell reference only; not B-ALL tumor context.",
            "verified_at": VERIFICATION_DATE,
        },
        # 27. GSE298663 — UNSUITABLE (CAR-T cell product RNA-seq only, no tumor blasts)
        {
            "dataset_name": "Immunometabolic determinants of long-term response in leukemia patients receiving CD19 CAR T cell therapy",
            "accession": "GSE298663",
            "source": "NCBI GEO",
            "source_url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE298663",
            "publication_reference": "NCBI PubMed PMID: 41720802 (BioProject PRJNA1270837)",
            "cancer_type": "B-ALL patient T-cell apheresis products (no tumor cells profiled)",
            "cell_type_or_line": "CAR-transduced human T cells (Tn/mem leukapheresis with rapamycin/IL-2)",
            "antigen_info": "CD19-CAR effector T-cell immunometabolism; does NOT measure leukemia tumor CD19",
            "antigens_covered": [],
            "experimental_design": (
                "Bulk RNA-seq of CD19R(EQ):CD28:zeta CAR-engineered T-cell manufacturing products derived from "
                "relapsed/refractory B-ALL patient leukapheresis."
            ),
            "measurement_type": "Bulk RNA-seq of CAR-T cell products (GPL34281)",
            "data_modality": "RNA",
            "measurement_categories": [MeasurementCategory.CYTOKINE_OR_CLINICAL_CONTEXT.value],
            "sample_count": 12,
            "sample_count_notes": "12 GSM samples verified via GEO SOFT.",
            "has_control_and_treated": True,
            "control_treated_notes": "CAR-T product manufacturing comparisons (not tumor antigen perturbation).",
            "has_perturbation_info": True,
            "perturbation_details": "Rapamycin T-cell manufacturing modulation (T-cell intrinsic, not tumor antigen).",
            "independent_validation_possible": False,
            "validation_notes": "Cannot evaluate tumor CD19 expression or antigen restoration.",
            "access_conditions_and_license": "Public open access via NCBI GEO.",
            "download_method": "NCBI GEO FTP / GEOparse.get_GEO('GSE298663')",
            "overall_suitability": SuitabilityLevel.UNSUITABLE.value,
            "suitability_rationale": (
                "Title refers to CD19 CAR-T therapy in leukemia, but actual GEO design shows only engineered "
                "T-cell products are sequenced; no malignant B-ALL blasts or tumor CD19 antigen data exist."
            ),
            "pillar_suitability": {
                "pillar_1_context": "UNSUITABLE",
                "pillar_2_regulators": "UNSUITABLE",
                "pillar_3_protein": "UNSUITABLE",
                "pillar_4_drug_risk": "UNSUITABLE",
                "pillar_5_escape": "UNSUITABLE",
                "pillar_6_validation": "UNSUITABLE",
            },
            "limitations_and_missing_info": (
                "Contains T-cell product transcriptomes only; completely lacks tumor B-ALL antigen measurements."
            ),
            "verification_status": VerificationStatus.VERIFIED.value,
            "verification_source": "NCBI GEO SOFT inspection (GSE298663 !Series_overall_design)",
            "inspected_metadata_fields": ["title", "summary", "overall_design", "sample_ids", "pubmed_id"],
            "cellgemma_compatibility": "Unsuitable for tumor antigen control mapping.",
            "verified_at": VERIFICATION_DATE,
        },
        # 28. PXD069989 — UNSUITABLE (ETP-ALL T-cell precursor leukemia proteomics, wrong lineage)
        {
            "dataset_name": "4D label-free quantitative proteomics of 32 leukemia patient samples (ETP-ALL)",
            "accession": "PXD069989",
            "source": "PRIDE",
            "source_url": "https://www.ebi.ac.uk/pride/archive/projects/PXD069989",
            "publication_reference": "EBI PRIDE Submission PXD069989 (no linked publication reference)",
            "cancer_type": "Early T-cell precursor acute lymphoblastic leukemia (ETP-ALL, T-cell lineage)",
            "cell_type_or_line": "Human ETP-ALL patient bone marrow/leukemia protein extracts",
            "antigen_info": "ETP-ALL T-cell precursor total proteome (wrong lineage for CD19 B-ALL)",
            "antigens_covered": [],
            "experimental_design": "Urea-lysis whole-cell protein extraction and 4D label-free timsTOF Pro 2 proteomics.",
            "measurement_type": "Whole-cell lysate 4D-LFQ timsTOF Pro 2 proteomics (TOTAL PROTEIN)",
            "data_modality": "Protein (Total)",
            "measurement_categories": [MeasurementCategory.OTHER_TOTAL_PROTEIN.value],
            "sample_count": 32,
            "sample_count_notes": "32 leukemia patient samples stated in title (3 attribute groups in PRIDE).",
            "has_control_and_treated": False,
            "control_treated_notes": "Patient vs. control ETP-ALL proteomic profiling.",
            "has_perturbation_info": False,
            "perturbation_details": "No perturbation.",
            "independent_validation_possible": False,
            "validation_notes": "Wrong hematologic lineage (T-cell precursor ALL vs. CD19+ B-ALL).",
            "access_conditions_and_license": "Public open access via EBI PRIDE Archive.",
            "download_method": "PRIDE REST API / FTP (https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD069989)",
            "overall_suitability": SuitabilityLevel.UNSUITABLE.value,
            "suitability_rationale": (
                "Generic PRIDE title ('32 leukemia patient samples') masked lineage: inspection of "
                "projectDescription revealed Early T-cell precursor T-ALL (ETP-ALL), not B-ALL, using urea total lysis."
            ),
            "pillar_suitability": {
                "pillar_1_context": "UNSUITABLE",
                "pillar_2_regulators": "UNSUITABLE",
                "pillar_3_protein": "UNSUITABLE",
                "pillar_4_drug_risk": "UNSUITABLE",
                "pillar_5_escape": "UNSUITABLE",
                "pillar_6_validation": "UNSUITABLE",
            },
            "limitations_and_missing_info": (
                "ETP-ALL is a T-cell malignancy lacking B-lineage CD19 target biology, and urea lysis yields total lysate only."
            ),
            "verification_status": VerificationStatus.VERIFIED.value,
            "verification_source": "EBI PRIDE REST API v2 (PXD069989 projectDescription & sampleProcessingProtocol)",
            "inspected_metadata_fields": ["title", "projectDescription", "sampleProcessingProtocol", "instruments"],
            "cellgemma_compatibility": "Unsuitable (T-cell precursor lineage & non-surface proteomics).",
            "verified_at": VERIFICATION_DATE,
        },
        # 29. TISCH2 — Tumor Immune Single-cell Hub 2
        {
            "dataset_name": "TISCH2: Tumor Immune Single-cell Hub 2 Clinical Microenvironment Atlas",
            "accession": "TISCH2_PORTAL",
            "source": "TISCH2",
            "source_url": "http://tisch.comp-genomics.org/",
            "publication_reference": "Han Y et al., Nucleic Acids Res (2023), TISCH2 Portal",
            "cancer_type": "Pan-cancer patient tumor microenvironment cohorts (includes ALL/AML/NHL cohorts)",
            "cell_type_or_line": "Patient tumor malignant and infiltrating immune cells (single-cell RNA-seq)",
            "antigen_info": "Covers CD19, CD22, MS4A1, CD79A, CD276 across curated clinical scRNA-seq cohorts (18,542 decoder genes)",
            "antigens_covered": ["CD19", "CD22", "MS4A1", "CD79A", "CD276"],
            "experimental_design": (
                "Harmonized single-cell RNA-seq portal aggregating clinical tumor microenvironment cohorts "
                "across cancer types and therapies, used to train CellGemma's 'tisch' ExpressionDecoder."
            ),
            "measurement_type": "Single-cell RNA-seq (harmonized clinical tumor cohorts)",
            "data_modality": "RNA, Clinical Microenvironment",
            "measurement_categories": [
                MeasurementCategory.CD19_RNA_SINGLE_CELL.value,
                MeasurementCategory.OTHER_ANTIGEN_RNA.value,
                MeasurementCategory.CYTOKINE_OR_CLINICAL_CONTEXT.value,
            ],
            "sample_count": None,
            "sample_count_notes": "Multi-cohort portal (specific cohort sample counts vary by dataset download on TISCH2).",
            "has_control_and_treated": True,
            "control_treated_notes": "Includes baseline and therapy-exposed patient tumor cohorts depending on selected study.",
            "has_perturbation_info": True,
            "perturbation_details": "Clinical treatment annotations in subset cohorts (modeled by CellGemma 'tisch' decoder).",
            "independent_validation_possible": False,
            "validation_notes": "Used in CellGemma fine-tuning; not leak-free unless held-out splits are verified.",
            "access_conditions_and_license": "Public academic open access via TISCH2 portal.",
            "download_method": "TISCH2 Web Gallery / direct cohort H5/RDS downloads (http://tisch.comp-genomics.org/gallery/)",
            "overall_suitability": SuitabilityLevel.MEDIUM.value,
            "suitability_rationale": (
                "Provides clinical tumor context and powers CellGemma's 'tisch' decoder, but represents a multi-cohort "
                "portal used in CellGemma fine-tuning rather than a pure held-out B-ALL CAR-T antigen-escape dataset."
            ),
            "pillar_suitability": {
                "pillar_1_context": "MEDIUM",
                "pillar_2_regulators": "LOW",
                "pillar_3_protein": "UNSUITABLE",
                "pillar_4_drug_risk": "MEDIUM",
                "pillar_5_escape": "MEDIUM",
                "pillar_6_validation": "LOW",
            },
            "limitations_and_missing_info": (
                "Portal aggregates heterogeneous clinical cohorts; individual B-ALL/NHL studies must be filtered "
                "separately and audited for overlap with CellGemma fine-tuning splits."
            ),
            "verification_status": VerificationStatus.VERIFIED.value,
            "verification_source": "Live TISCH2 portal check + CellGemma 'tisch' decoder inspection (18,542 genes)",
            "inspected_metadata_fields": ["portal_accessibility", "cellgemma_tisch_decoder_genes"],
            "cellgemma_compatibility": "Direct match for CellGemma 'tisch' ExpressionDecoder (18,542 genes; all key targets present).",
            "verified_at": VERIFICATION_DATE,
        },
    ]
