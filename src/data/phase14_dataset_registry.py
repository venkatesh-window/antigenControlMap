"""Central Phase 14 machine-readable dataset registry with strict provenance statuses."""

from __future__ import annotations

from datetime import datetime, timezone
import json
from pathlib import Path
from typing import Any

import pandas as pd
import yaml

from config.settings import AppSettings, get_settings

ALLOWED_REGISTRY_STATUSES: tuple[str, ...] = (
    "DISCOVERED",
    "ACCESS_VERIFIED",
    "DOWNLOADED",
    "PREPROCESSED",
    "QC_PASSED",
    "INTEGRATED",
    "ANALYSED",
    "BLOCKED",
)

REQUIRED_REGISTRY_FIELDS: tuple[str, ...] = (
    "accession",
    "title",
    "source_url",
    "publication_reference",
    "organism",
    "disease_context",
    "experimental_model",
    "dataset_role",
    "assay_type",
    "sample_count",
    "patient_count",
    "cell_count",
    "treatment_conditions",
    "antigen_information",
    "rna_available",
    "protein_available",
    "atac_chromatin_available",
    "raw_data_available",
    "processed_data_available",
    "download_status",
    "preprocessing_status",
    "qc_status",
    "integration_status",
    "data_licence",
    "citation",
    "known_limitations",
)


def _utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _exists_nonempty(path: Path) -> bool:
    return path.exists() and path.is_file() and path.stat().st_size > 0


def _derive_statuses(
    *,
    is_blocked: bool,
    downloaded: bool,
    preprocessed: bool,
    qc_passed: bool,
    analysed: bool,
    access_verified: bool = True,
) -> tuple[str, str, str, str]:
    """Compute honest download, preprocessing, QC, and integration statuses from live files."""
    if is_blocked:
        return "BLOCKED", "BLOCKED", "BLOCKED", "BLOCKED"
    dl = "DOWNLOADED" if downloaded else ("ACCESS_VERIFIED" if access_verified else "DISCOVERED")
    pp = "PREPROCESSED" if preprocessed else ("DISCOVERED" if not downloaded else "DOWNLOADED")
    qc = "QC_PASSED" if qc_passed else ("NOT_RUN" if not preprocessed else "PREPROCESSED")
    if analysed and qc_passed:
        integ = "ANALYSED"
    elif qc_passed and preprocessed:
        integ = "INTEGRATED"
    elif preprocessed:
        integ = "PREPROCESSED"
    elif downloaded:
        integ = "DOWNLOADED"
    elif access_verified:
        integ = "ACCESS_VERIFIED"
    else:
        integ = "DISCOVERED"
    return dl, pp, qc, integ


def build_phase14_dataset_registry(
    settings: AppSettings | None = None,
    *,
    write_files: bool = True,
) -> dict[str, Any]:
    """Build central YAML/JSON/CSV dataset registry verified against live local artifacts."""
    cfg = settings or get_settings()
    raw = cfg.raw_data_dir
    proc = cfg.processed_data_dir
    p14_proc = proc / "phase14"
    rep14 = cfg.reports_dir / "phase14"

    # File-existence probes (no hardcoded false claims)
    g153697_dl = _exists_nonempty(raw / "geo" / "GSE153697" / "GSE153697_filtered_raw_expression_matrix.tsv.gz")
    g153697_norm = _exists_nonempty(raw / "geo" / "GSE153697" / "GSE153697_filtered_normalized_expression_matrix.tsv.gz")
    g153697_pp = _exists_nonempty(proc / "single_cell" / "GSE153697" / "GSE153697_processed.h5ad")
    g153697_an = _exists_nonempty(p14_proc / "gse153697_subclone_analysis.json")

    g176418_rna = _exists_nonempty(raw / "geo" / "phase6" / "GSE176418_052721_countmatrix_scRNAseq.csv.gz")
    g176418_atac = _exists_nonempty(raw / "geo" / "phase6" / "GSE176418_052721_countmatrix_scATACseq.csv.gz")
    g176418_pp = _exists_nonempty(p14_proc / "gse176418_multimodal_summary.json")
    g176418_an = _exists_nonempty(rep14 / "gse176418_rna_atac_programs.csv")

    g225754_dl = _exists_nonempty(raw / "geo" / "phase5" / "GSE225754_RAW.tar")
    g225754_pp = _exists_nonempty(proc / "validation_phase5" / "gse225754_target_panel_log2.parquet")

    g225752_np_dir = raw / "geo" / "phase14" / "GSE225752"
    g225752_np_count = len(list(g225752_np_dir.glob("*.narrowPeak.gz"))) if g225752_np_dir.exists() else 0
    g225752_dl = g225752_np_count == 12
    g225752_pp = _exists_nonempty(p14_proc / "gse225752_atac_peak_summary.csv")
    g225752_an = _exists_nonempty(rep14 / "ikaros_2025_rna_atac_integration.csv")

    g225755_soft = _exists_nonempty(raw / "geo" / "phase14" / "GSE225755_family.soft.txt")

    mend_dir = raw / "mendeley_ikaros_2025"
    mend_tags = len(list(mend_dir.glob("*Tag_Calls.csv"))) if mend_dir.exists() else 0
    mend_mats = len(list(mend_dir.glob("Combined_Cartridge*_RSEC_MolsPerCell.csv"))) if mend_dir.exists() else 0
    mend_dl = mend_tags == 3 and mend_mats >= 1
    mend_pp = _exists_nonempty(p14_proc / "mendeley_citeseq_rna_protein_summary.csv")
    mend_an = _exists_nonempty(rep14 / "mendeley_citeseq_paired_concordance.csv")

    g235760_dl = _exists_nonempty(raw / "geo" / "phase14" / "GSE235760" / "GSE235760_RAW.tar")
    g235760_pp = _exists_nonempty(p14_proc / "gse235760_cart_product_summary.csv")

    g197215_soft = _exists_nonempty(raw / "geo" / "phase14" / "GSE197215" / "GSE197215_family.soft.txt")
    gtex_dl = _exists_nonempty(raw / "gtex_v8" / "gtex_v8_median_tpm_panel.json")
    gtex_pp = _exists_nonempty(p14_proc / "gtex_v8_safety_summary.csv")
    chembl_dl = _exists_nonempty(raw / "chembl" / "chembl_phase14_drugs.json")
    chembl_pp = _exists_nonempty(p14_proc / "chembl_phase14_moa.csv")

    depmap_dl = _exists_nonempty(raw / "depmap_24q4" / "OmicsExpressionProteinCodingGenesTPMLogp1.csv")
    ccle_dl = _exists_nonempty(raw / "proteomics" / "CCLE_PROTEOMICS_2020" / "protein_quant_current_normalized.csv.gz")
    pxd_dl = _exists_nonempty(raw / "proteomics" / "PXD016800" / "proteinGroups-surfaceome.txt")
    hpa_dl = _exists_nonempty(raw / "hpa" / "rna_tissue_consensus.tsv.zip")
    g302493_dl = _exists_nonempty(raw / "geo" / "phase6" / "GSM9104967_ALL-CR-72_RSEC_MolsPerCell.csv.gz")
    tahoe_dl = _exists_nonempty(raw / "tahoe_100m" / "cell_line_metadata.parquet")
    g191007_dl = _exists_nonempty(raw / "geo" / "GSE191007" / "GSE191007_Bulk_RNAseq_raw_counts_matrix.csv.gz")
    g153670_dl = _exists_nonempty(raw / "geo" / "GSE153670" / "GSE153670_Tisagenlecleucel_patient_RNAseq_Count_matrix.xlsx")
    g212591_dl = _exists_nonempty(raw / "geo" / "phase6" / "GSE212591_tmm_counts.txt.gz")
    g221273_dl = _exists_nonempty(raw / "geo" / "phase6" / "GSE221273_ControlvsMi2.geneExpressionCounts.tsv.gz")
    g78234_dl = _exists_nonempty(raw / "geo" / "phase5" / "GSE78234_series_matrix.txt.gz")
    g34880_dl = _exists_nonempty(raw / "geo" / "phase5" / "GSE34880_series_matrix.txt.gz")
    g283984_dl = _exists_nonempty(raw / "geo" / "GSE283984" / "GSE283984_Combined_IGD-Low-Abseq_DBEC_MolsPerCell.csv.gz")

    def _entry(
        *,
        accession: str,
        title: str,
        source_url: str,
        pub_ref: str,
        disease_context: str,
        model: str,
        role: str,
        assay: str,
        sample_count: int | None,
        patient_count: int | None,
        cell_count: int | None,
        treatments: str,
        antigens: str,
        rna: bool,
        protein: bool,
        atac: bool,
        raw_avail: bool,
        proc_avail: bool,
        licence: str,
        citation: str,
        limitations: str,
        statuses: tuple[str, str, str, str],
        extra_note: str = "",
    ) -> dict[str, Any]:
        dl, pp, qc, integ = statuses
        return {
            "accession": accession,
            "title": title,
            "source_url": source_url,
            "publication_reference": pub_ref,
            "organism": "Homo sapiens",
            "disease_context": disease_context,
            "experimental_model": model,
            "dataset_role": role,
            "assay_type": assay,
            "sample_count": sample_count,
            "patient_count": patient_count,
            "cell_count": cell_count,
            "treatment_conditions": treatments,
            "antigen_information": antigens,
            "rna_available": rna,
            "protein_available": protein,
            "atac_chromatin_available": atac,
            "raw_data_available": raw_avail,
            "processed_data_available": proc_avail,
            "download_status": dl,
            "preprocessing_status": pp,
            "qc_status": qc,
            "integration_status": integ,
            "data_licence": licence,
            "citation": citation,
            "known_limitations": limitations,
            "notes": extra_note,
        }

    records: list[dict[str, Any]] = [
        _entry(
            accession="GSE153697",
            title="Single-cell profiling identifies pre-existing CD19-negative subclones in a B-ALL patient with CD19-negative relapse after CAR-T therapy",
            source_url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE153697",
            pub_ref="PMID: 33558546 (Nat Commun 2021)",
            disease_context="B-ALL (relapse post-anti-CD19 CAR-T)",
            model="Primary patient bone marrow leukemic cells (paired longitudinal)",
            role="primary_cart_tumor",
            assay="10x scRNA-seq with HTO hash demultiplexing",
            sample_count=2,
            patient_count=1,
            cell_count=2919,
            treatments="Pre-CAR-T (T1: CD19pos=1189, CD19neg=524) vs Post-CAR-T relapse (T2: CD19pos=442, CD19neg=764)",
            antigens="CD19 (FACS/hash sorted + RNA), CD22, MS4A1, CD79A, CD72, CD276, GPNMB",
            rna=True,
            protein=False,
            atac=False,
            raw_avail=True,
            proc_avail=True,
            licence="NCBI GEO Open Access (public de-identified)",
            citation="Rabilloud T et al., Nat Commun 2021; PMID:33558546",
            limitations="Single patient (n=1 patient; 2,919 cells != 2,919 patients). Gene-level count matrix lacks intron/junction reads; cannot quantify CD19 intron retention directly without BAM/SRA reprocessing.",
            statuses=_derive_statuses(is_blocked=False, downloaded=g153697_dl, preprocessed=g153697_pp, qc_passed=g153697_pp, analysed=g153697_an),
            extra_note=f"Normalized matrix downloaded={g153697_norm}",
        ),
        _entry(
            accession="GSE176418",
            title="Regulatory programs of B-cell activation and germinal center reaction allow for B-ALL escape from CD19 CAR T-cell therapy",
            source_url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE176418",
            pub_ref="PMID: 35759797",
            disease_context="B-ALL (CAR-T exposure cell model)",
            model="NALM-6 human B-ALL cell line co-culture (1 experiment)",
            role="primary_cart_tumor",
            assay="SMART-seq2 scRNA-seq (728 cells) + scATAC-seq (245 cells)",
            sample_count=973,
            patient_count=0,
            cell_count=973,
            treatments="CAR T-cell co-culture (24h, 5:1) vs Uninfected T-cell control",
            antigens="CD19, CD22, MS4A1, CD79A, CD72, CD276 (RNA + ATAC gene/peak accessibility)",
            rna=True,
            protein=False,
            atac=True,
            raw_avail=True,
            proc_avail=True,
            licence="NCBI GEO Open Access",
            citation="Knoechel Lab, GEO GSE176418; PMID:35759797",
            limitations="Cell-line model (0 patients; 973 GSM records = 728 RNA + 245 ATAC cells from 1 co-culture dish/arm). Excluded from patient-level significance claims due to pseudoreplication.",
            statuses=_derive_statuses(is_blocked=False, downloaded=g176418_rna and g176418_atac, preprocessed=g176418_pp, qc_passed=g176418_pp, analysed=g176418_an),
        ),
        _entry(
            accession="MENDELEY_X6KKJP7XYV",
            title="CITE-seq data from Domizi, P et al. Nat Commun 2025 (IKAROS facilitates antigen escape)",
            source_url="https://data.mendeley.com/datasets/x6kkjp7xyv/1",
            pub_ref="DOI: 10.1038/s41467-025-58868-2; DOI: 10.17632/x6kkjp7xyv.1",
            disease_context="B-ALL (paired pre- vs post-treatment / relapse + healthy BM)",
            model="Primary B-ALL patient samples (CHP105/R, CHP136/R, UP29B/R, CHP147, CHP160, CHP6008) + BM17492 bridge",
            role="primary_cart_tumor",
            assay="BD Rhapsody WTA scRNA-seq + AbSeq CITE-seq surface protein (pAbO)",
            sample_count=10,
            patient_count=7,
            cell_count=35716,
            treatments="Pre-treatment vs Relapse pairs (CHP105/105R, CHP136/136R, UP29B/29BR) + unpaired + healthy BM17492",
            antigens="Paired RNA + AbSeq surface protein (CD19, CD22, CD20/MS4A1, etc., verified from RSEC columns)",
            rna=True,
            protein=True,
            atac=False,
            raw_avail=False,
            proc_avail=True,
            licence="Mendeley Data Public Access (no explicit SPDX tag in API JSON; cite Nat Commun 2025)",
            citation="Domizi P et al., Nat Commun 2025; doi:10.1038/s41467-025-58868-2",
            limitations="Small paired pre/relapse cohort (n=3 matched pairs). Multiplet and Undetermined droplets excluded prior to analysis. License field blank in Mendeley API response; academic citation required.",
            statuses=_derive_statuses(is_blocked=False, downloaded=mend_dl, preprocessed=mend_pp, qc_passed=mend_pp, analysed=mend_an),
            extra_note=f"Tag CSVs={mend_tags}/3, RSEC Cartridge CSVs={mend_mats}/3",
        ),
        _entry(
            accession="GSE225755",
            title="IKAROS facilitates antigen escape in the face of CD19- and CD22-targeted therapies [SuperSeries]",
            source_url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE225755",
            pub_ref="PMID: 40268897; Nat Commun 2025 (s41467-025-58868-2)",
            disease_context="B-ALL (IKZF1/IKAROS regulation)",
            model="NALM6, REH, SUP-B15 human B-ALL cell lines",
            role="primary_cart_tumor",
            assay="SuperSeries combining GSE225754 bulk RNA-seq (12 GSMs) + GSE225752 bulk ATAC-seq (12 GSMs)",
            sample_count=24,
            patient_count=0,
            cell_count=None,
            treatments="Scramble shRNA (WT) vs IKZF1 knockdown (shIKZF1, 72h)",
            antigens="CD19, CD22, MS4A1, CD79A, CD72, CD276, GPNMB (RNA + ATAC narrowPeak)",
            rna=True,
            protein=False,
            atac=True,
            raw_avail=True,
            proc_avail=True,
            licence="NCBI GEO Open Access",
            citation="Domizi P et al., Nat Commun 2025; PMID:40268897",
            limitations="SuperSeries raw tar (4.95 GB) mostly bigWig tracks; integrated cleanly via subseries GSE225754 RNA + GSE225752 12 narrowPeak.gz files (51 MB).",
            statuses=_derive_statuses(is_blocked=False, downloaded=g225755_soft and g225754_dl and g225752_dl, preprocessed=g225754_pp and g225752_pp, qc_passed=g225754_pp and g225752_pp, analysed=g225752_an),
        ),
        _entry(
            accession="GSE225752",
            title="IKAROS modulates CD19 surface expression and CD19-directed CAR-T response [ATAC-seq]",
            source_url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE225752",
            pub_ref="PMID: 40268897 (SubSeries of GSE225755)",
            disease_context="B-ALL chromatin accessibility",
            model="NALM6, REH, SUP-B15 human B-ALL cell lines (2 reps x WT/KD)",
            role="primary_cart_tumor",
            assay="Bulk ATAC-seq (12 narrowPeak.gz peak calls, GRCh38/hg38)",
            sample_count=12,
            patient_count=0,
            cell_count=None,
            treatments="WT vs shIKZF1 knockdown (72h)",
            antigens="Cis-regulatory chromatin peaks near CD19, CD22, MS4A1, CD79A, CD72, CD276, GPNMB & regulators",
            rna=False,
            protein=False,
            atac=True,
            raw_avail=True,
            proc_avail=True,
            licence="NCBI GEO Open Access",
            citation="Domizi P et al., Nat Commun 2025; PMID:40268897",
            limitations="Uses narrowPeak peak calls (skips 4.95 GB bigWigs); peak signal changes represent accessibility shifts, not direct TF occupancy or surface protein.",
            statuses=_derive_statuses(is_blocked=False, downloaded=g225752_dl, preprocessed=g225752_pp, qc_passed=g225752_pp, analysed=g225752_an),
            extra_note=f"Downloaded {g225752_np_count}/12 narrowPeak.gz files",
        ),
        _entry(
            accession="GSE225754",
            title="IKAROS modulates CD19 surface expression and CD19-directed CAR-T response [RNA-seq]",
            source_url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE225754",
            pub_ref="PMID: 40268897 (SubSeries of GSE225755)",
            disease_context="B-ALL transcriptomics",
            model="NALM6, REH, SUP-B15 human B-ALL cell lines (2 reps x WT/KD)",
            role="primary_cart_tumor",
            assay="Bulk RNA-seq (log2 expression)",
            sample_count=12,
            patient_count=0,
            cell_count=None,
            treatments="WT vs shIKZF1 knockdown (72h)",
            antigens="CD19, CD22, MS4A1, CD79A, CD72, CD276",
            rna=True,
            protein=False,
            atac=False,
            raw_avail=True,
            proc_avail=True,
            licence="NCBI GEO Open Access",
            citation="Domizi P et al., Nat Commun 2025; PMID:40268897",
            limitations="Cell-line bulk RNA-seq only (n=3 independent lines); surface flow cytometry resides in paired publication / Cytobank.",
            statuses=_derive_statuses(is_blocked=False, downloaded=g225754_dl, preprocessed=g225754_pp, qc_passed=g225754_pp, analysed=g225754_pp),
        ),
        _entry(
            accession="CYTOBANK_121064",
            title="IKAROS 2025 Study Flow/CyTOF Dataset 121064",
            source_url="https://community.cytobank.org/cytobank/experiments/121064",
            pub_ref="Domizi P et al., Nat Commun 2025 (s41467-025-58868-2)",
            disease_context="B-ALL / B-cell malignancy surface cytometry",
            model="See restricted Cytobank experiment metadata",
            role="blocked_auth_required",
            assay="Flow cytometry / CyTOF (access-gated)",
            sample_count=None,
            patient_count=None,
            cell_count=None,
            treatments="Unavailable without Cytobank login",
            antigens="CD19/CD22 surface protein (unverified locally due to login gate)",
            rna=False,
            protein=True,
            atac=False,
            raw_avail=False,
            proc_avail=False,
            licence="Cytobank Community Account Required",
            citation="Domizi P et al., Nat Commun 2025 (Cytobank 121064)",
            limitations="BLOCKED: HTTP 302 redirect to https://community.cytobank.org/cytobank/login. Not downloaded and never fabricated.",
            statuses=("BLOCKED", "BLOCKED", "BLOCKED", "BLOCKED"),
        ),
        _entry(
            accession="CYTOBANK_121078",
            title="IKAROS 2025 Study Flow/CyTOF Dataset 121078",
            source_url="https://community.cytobank.org/cytobank/experiments/121078",
            pub_ref="Domizi P et al., Nat Commun 2025 (s41467-025-58868-2)",
            disease_context="B-ALL / B-cell malignancy surface cytometry",
            model="See restricted Cytobank experiment metadata",
            role="blocked_auth_required",
            assay="Flow cytometry / CyTOF (access-gated)",
            sample_count=None,
            patient_count=None,
            cell_count=None,
            treatments="Unavailable without Cytobank login",
            antigens="CD19/CD22 surface protein (unverified locally due to login gate)",
            rna=False,
            protein=True,
            atac=False,
            raw_avail=False,
            proc_avail=False,
            licence="Cytobank Community Account Required",
            citation="Domizi P et al., Nat Commun 2025 (Cytobank 121078)",
            limitations="BLOCKED: HTTP 302 redirect to https://community.cytobank.org/cytobank/login. Not downloaded and never fabricated.",
            statuses=("BLOCKED", "BLOCKED", "BLOCKED", "BLOCKED"),
        ),
        _entry(
            accession="CYTOBANK_121091",
            title="IKAROS 2025 Study Flow/CyTOF Dataset 121091",
            source_url="https://community.cytobank.org/cytobank/experiments/121091",
            pub_ref="Domizi P et al., Nat Commun 2025 (s41467-025-58868-2)",
            disease_context="B-ALL / B-cell malignancy surface cytometry",
            model="See restricted Cytobank experiment metadata",
            role="blocked_auth_required",
            assay="Flow cytometry / CyTOF (access-gated)",
            sample_count=None,
            patient_count=None,
            cell_count=None,
            treatments="Unavailable without Cytobank login",
            antigens="CD19/CD22 surface protein (unverified locally due to login gate)",
            rna=False,
            protein=True,
            atac=False,
            raw_avail=False,
            proc_avail=False,
            licence="Cytobank Community Account Required",
            citation="Domizi P et al., Nat Commun 2025 (Cytobank 121091)",
            limitations="BLOCKED: HTTP 302 redirect to https://community.cytobank.org/cytobank/login. Not downloaded and never fabricated.",
            statuses=("BLOCKED", "BLOCKED", "BLOCKED", "BLOCKED"),
        ),
        _entry(
            accession="GSE235760",
            title="Integrative single-cell multi-omics of CD19-CARpos and CARneg T cells suggest drivers of immunotherapy response in B-ALL",
            source_url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE235760",
            pub_ref="PMID: 39471818",
            disease_context="CAR-T cell product & immune context in B-ALL (NOT tumor cells)",
            model="Patient-derived CARpos & CARneg T cells (infusion & peak expansion)",
            role="secondary_cart_product_immune",
            assay="scRNA-seq + scTCR-seq (40 GSM libraries, 10x MTX)",
            sample_count=40,
            patient_count=5,
            cell_count=None,
            treatments="Infusion vs Peak expansion; CARpos vs CARneg T cells",
            antigens="Immune/T-cell exhaustion & memory context only (NEVER mixed with tumor CD19 expression)",
            rna=True,
            protein=False,
            atac=False,
            raw_avail=True,
            proc_avail=True,
            licence="NCBI GEO Open Access",
            citation="Guerrero Murillo M et al., GEO GSE235760; PMID:39471818",
            limitations="Secondary immune-product dataset: profiles CAR-T T cells, NOT leukemic B-ALL tumor blasts.",
            statuses=_derive_statuses(is_blocked=False, downloaded=g235760_dl, preprocessed=g235760_pp, qc_passed=g235760_pp, analysed=g235760_pp),
        ),
        _entry(
            accession="GSE197215",
            title="Single-cell antigen-specific landscape of CAR T infusion product identifies determinants of CD19-positive relapse in patients with ALL",
            source_url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE197215",
            pub_ref="PMID: 35675405",
            disease_context="CAR-T infusion product immune context in ALL (NOT tumor cells)",
            model="CAR-T infusion product stimulated with CD19-3T3 / beads / mesothelin / unstimulated",
            role="secondary_cart_product_immune",
            assay="scRNA-seq + CITE-seq (R Seurat RDS objects, ~1 GB each x 4 = ~4 GB)",
            sample_count=120,
            patient_count=None,
            cell_count=None,
            treatments="Unstimulated, CD3/CD28 beads, CD19-3T3, Mesothelin-3T3",
            antigens="CAR-T T-cell CITE-seq/RNA immune state only (NOT tumor antigen loss)",
            rna=True,
            protein=True,
            atac=False,
            raw_avail=False,
            proc_avail=True,
            licence="NCBI GEO Open Access",
            citation="Fan R et al., GEO GSE197215; PMID:35675405",
            limitations="Metadata verified; 4 Seurat RDS binary archives (~1.01 GB each) skipped to avoid ~4 GB unnecessary R-binary download. CAR-T product only.",
            statuses=_derive_statuses(is_blocked=False, downloaded=False, preprocessed=False, qc_passed=False, analysed=False, access_verified=g197215_soft),
        ),
        _entry(
            accession="GTEX_V8",
            title="GTEx Portal v8 Normal Human Tissue Median Gene Expression (54 Tissues)",
            source_url="https://gtexportal.org/home/",
            pub_ref="GTEx Consortium, Science 2020 (API v2 gtex_v8 / GENCODE v26)",
            disease_context="Healthy human normal tissues (safety & selectivity reference)",
            model="Non-diseased post-mortem human donor tissues (54 sites)",
            role="supporting_reference",
            assay="Bulk RNA-seq median TPM",
            sample_count=54,
            patient_count=None,
            cell_count=None,
            treatments="Unperturbed healthy tissues",
            antigens="CD19, CD22, MS4A1, CD79A, CD72, CD276, GPNMB + 15 priority regulators",
            rna=True,
            protein=False,
            atac=False,
            raw_avail=False,
            proc_avail=True,
            licence="GTEx Open Access (API v2 public endpoints)",
            citation="GTEx Consortium, Science 2020",
            limitations="Healthy bulk RNA-seq only (not tumor, not CAR-T, not surface protein). Complements HPA v24+.",
            statuses=_derive_statuses(is_blocked=False, downloaded=gtex_dl, preprocessed=gtex_pp, qc_passed=gtex_pp, analysed=gtex_pp),
        ),
        _entry(
            accession="CHEMBL_REST_V35",
            title="EBI ChEMBL Priority Drug Mechanism-of-Action & Target Reference",
            source_url="https://www.ebi.ac.uk/chembl/",
            pub_ref="Zdrazil B et al., Nucleic Acids Res 2024 (ChEMBL REST API)",
            disease_context="Cross-disease pharmacology / drug-target mapping",
            model="Curated bioactivity & mechanism-of-action database",
            role="supporting_reference",
            assay="Curated compound-target MoA, clinical phase, SMILES",
            sample_count=16,
            patient_count=None,
            cell_count=None,
            treatments="16 priority antigen-restoration / comparator compounds",
            antigens="Target mappings to BTK, NAE1/CUL1, PRKCD, HDAC, DNMT1, SYK, EZH2, CRBN, PSMB5",
            rna=False,
            protein=False,
            atac=False,
            raw_avail=False,
            proc_avail=True,
            licence="CC BY-SA 3.0 (EBI ChEMBL)",
            citation="Zdrazil B et al., Nucleic Acids Res 2024",
            limitations="Target binding/MoA does not imply CD19 restoration in B-ALL without experimental validation.",
            statuses=_derive_statuses(is_blocked=False, downloaded=chembl_dl, preprocessed=chembl_pp, qc_passed=chembl_pp, analysed=chembl_pp),
        ),
        _entry(
            accession="DRUGBANK_PUBLIC",
            title="DrugBank Reference (Academic Registration Required for Full XML)",
            source_url="https://go.drugbank.com/",
            pub_ref="Knox C et al., Nucleic Acids Res 2024",
            disease_context="Drug-target annotation reference",
            model="Curated pharmacology database",
            role="blocked_auth_required",
            assay="Curated drug metadata (full XML download requires registration)",
            sample_count=None,
            patient_count=None,
            cell_count=None,
            treatments="N/A",
            antigens="N/A",
            rna=False,
            protein=False,
            atac=False,
            raw_avail=False,
            proc_avail=False,
            licence="Academic registration required for bulk XML downloads",
            citation="Knox C et al., Nucleic Acids Res 2024",
            limitations="BLOCKED for automated bulk download without DrugBank academic login; ChEMBL & PubChem open APIs used instead.",
            statuses=("BLOCKED", "BLOCKED", "BLOCKED", "BLOCKED"),
        ),
        # Existing integrated supporting datasets carried forward cleanly (no duplicate downloads)
        _entry(
            accession="GSE191007",
            title="[RNA-seq] Transcriptional regulation of CD19 antigen abundance in B-cell malignancy",
            source_url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE191007",
            pub_ref="PMID: 36138187 (Nat Immunol 2022)",
            disease_context="BCP-ALL (697, NALM6, Reh) + mature B-cell (HG3, TMD8)",
            model="Human cell lines with CRISPR KO (sgROSA, sgNUDT21, sgZNF143)",
            role="supporting_reference",
            assay="Bulk RNA-seq",
            sample_count=41,
            patient_count=0,
            cell_count=None,
            treatments="sgROSA vs sgNUDT21 vs sgZNF143",
            antigens="CD19, CD22, MS4A1, CD79A, CD72, CD276",
            rna=True, protein=False, atac=False, raw_avail=True, proc_avail=True,
            licence="NCBI GEO Open Access",
            citation="Witkowski MT et al., Nat Immunol 2022; PMID:36138187",
            limitations="Cell lines only; no surface flow cytometry inside GEO matrix.",
            statuses=_derive_statuses(is_blocked=False, downloaded=g191007_dl, preprocessed=g191007_dl, qc_passed=g191007_dl, analysed=g191007_dl),
        ),
        _entry(
            accession="GSE153670",
            title="ENSIGN and ELIANA CART19 pre-infusion patient bone marrow RNA-seq",
            source_url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE153670",
            pub_ref="PMID: 32001516 (Cancer Discov 2020)",
            disease_context="B-ALL clinical trial cohort (pre-CART19)",
            model="Primary pediatric/YA bone marrow samples (19 CR vs 8 NR)",
            role="supporting_reference",
            assay="Bulk RNA-seq normalized counts",
            sample_count=27,
            patient_count=27,
            cell_count=None,
            treatments="Baseline pre-CART19 (CR vs NR outcomes)",
            antigens="CD19, CD22, MS4A1, CD79A, CD72, CD276",
            rna=True, protein=False, atac=False, raw_avail=False, proc_avail=True,
            licence="NCBI GEO Open Access (counts only)",
            citation="Singh N et al., Cancer Discov 2020; PMID:32001516",
            limitations="Pre-treatment baseline only; no post-relapse paired sample in this subseries.",
            statuses=_derive_statuses(is_blocked=False, downloaded=g153670_dl, preprocessed=g153670_dl, qc_passed=g153670_dl, analysed=g153670_dl),
        ),
        _entry(
            accession="GSE302493",
            title="Adult BCP-ALL PDX PDLTC-CR paired BD Rhapsody WTA + AbSeq surfaceome",
            source_url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE302493",
            pub_ref="GEO GSE302493 (paired M72/M73 AbSeq + M60/62/63 CD44 sorted)",
            disease_context="Adult BCP-ALL PDX",
            model="Patient-derived xenografts (1 donor PDLTC-CR; 2 AbSeq mice + 3 sorted mice)",
            role="supporting_reference",
            assay="BD Rhapsody scRNA + AbSeq surface epitope (pAbO)",
            sample_count=5,
            patient_count=1,
            cell_count=42999,
            treatments="Unperturbed baseline (AbSeq) + CD44+/CD44- sorting",
            antigens="CD19:SJ25C1, CD22, CD81 surface AbSeq + paired RNA",
            rna=True, protein=True, atac=False, raw_avail=True, proc_avail=True,
            licence="NCBI GEO Open Access",
            citation="GEO GSE302493",
            limitations="Single donor PDLTC-CR; 42,999 cells != 42,999 patients.",
            statuses=_derive_statuses(is_blocked=False, downloaded=g302493_dl, preprocessed=g302493_dl, qc_passed=g302493_dl, analysed=g302493_dl),
        ),
        _entry(
            accession="DEPMAP_24Q4_PUBLIC",
            title="DepMap 24Q4 Public (Expression, Absolute CN, Mutations, CRISPR Chronos)",
            source_url="https://plus.figshare.com/articles/dataset/DepMap_24Q4_Public/27993248",
            pub_ref="DOI: 10.25452/figshare.plus.27993248.v1",
            disease_context="Pan-cancer / 186 lymphoid / 33 B-ALL cell lines",
            model="Human cancer cell lines",
            role="supporting_reference",
            assay="Bulk RNA TPM, WES CN/mutations, CRISPR Chronos",
            sample_count=1607,
            patient_count=0,
            cell_count=None,
            treatments="Genome-wide CRISPR dependency + baseline omics",
            antigens="CD19, CD22, MS4A1, CD79A, CD72, CD276, GPNMB",
            rna=True, protein=False, atac=False, raw_avail=True, proc_avail=True,
            licence="CC BY 4.0",
            citation="Broad Institute DepMap 24Q4 Public (2024)",
            limitations="Unperturbed cell-line panel; BTK missing from OmicsAbsoluteCNGene (chrX).",
            statuses=_derive_statuses(is_blocked=False, downloaded=depmap_dl, preprocessed=depmap_dl, qc_passed=depmap_dl, analysed=depmap_dl),
        ),
        _entry(
            accession="CCLE_PROTEOMICS_2020",
            title="Quantitative Proteomics of the CCLE (TMT10-MS3 Whole-Cell Lysate)",
            source_url="https://pubmed.ncbi.nlm.nih.gov/31978347/",
            pub_ref="PMID: 31978347 (Cell 2020)",
            disease_context="Pan-cancer / lymphoid cell lines",
            model="375 CCLE cell lines (whole-cell lysate, NOT surfaceome)",
            role="supporting_reference",
            assay="TMT10-MS3 total-cell lysate proteomics",
            sample_count=375,
            patient_count=0,
            cell_count=None,
            treatments="Baseline unperturbed",
            antigens="Total lysate CD19, CD22, MS4A1, CD79A, CD72, CD276",
            rna=False, protein=True, atac=False, raw_avail=True, proc_avail=True,
            licence="Open Access supplementary",
            citation="Nusinow DP et al., Cell 2020; PMID:31978347",
            limitations="Total lysate only; never infers cell-surface localization.",
            statuses=_derive_statuses(is_blocked=False, downloaded=ccle_dl, preprocessed=ccle_dl, qc_passed=ccle_dl, analysed=ccle_dl),
        ),
        _entry(
            accession="PXD016800",
            title="Cell-surface N-glycoprotein LC-MS/MS proteomics of B-cell malignancies",
            source_url="https://www.ebi.ac.uk/pride/archive/projects/PXD016800",
            pub_ref="PMC8338785 (Cancer Discov 2021)",
            disease_context="KMT2A-r B-ALL & refractory B-cell malignancies",
            model="27 cell-surface biotin-labeled MS runs",
            role="supporting_reference",
            assay="Biotin N-glycoprotein LC-MS/MS (Surfaceome)",
            sample_count=27,
            patient_count=0,
            cell_count=None,
            treatments="Baseline surfaceome (no drug screen in PRIDE deposit)",
            antigens="CD19, CD22, MS4A1, CD79A, CD72, CD276",
            rna=False, protein=True, atac=False, raw_avail=True, proc_avail=True,
            licence="PRIDE Open Access",
            citation="Nix MA et al., Cancer Discov 2021; PMC8338785",
            limitations="Co-captures some intracellular proteins via biotin; no drug perturbation time course.",
            statuses=_derive_statuses(is_blocked=False, downloaded=pxd_dl, preprocessed=pxd_dl, qc_passed=pxd_dl, analysed=pxd_dl),
        ),
        _entry(
            accession="HPA_ANTIGEN_PANEL",
            title="Human Protein Atlas v24+ Normal Tissue RNA & IHC Safety Panel",
            source_url="https://www.proteinatlas.org/",
            pub_ref="Uhlen M et al., Science 2015; HPA v24+",
            disease_context="Healthy human tissues & immune cells",
            model="51 normal tissues + sorted blood subsets + IHC",
            role="supporting_reference",
            assay="Consensus RNA (nTPM) + IHC staining",
            sample_count=51,
            patient_count=None,
            cell_count=None,
            treatments="Healthy baseline",
            antigens="20-gene antigen & regulator safety panel",
            rna=True, protein=True, atac=False, raw_avail=True, proc_avail=True,
            licence="CC BY-SA 3.0",
            citation="Uhlen M et al., Science 2015",
            limitations="IHC reflects fixed tissue antibody binding, not live CAR-T epitope accessibility.",
            statuses=_derive_statuses(is_blocked=False, downloaded=hpa_dl, preprocessed=hpa_dl, qc_passed=hpa_dl, analysed=hpa_dl),
        ),
        _entry(
            accession="GSE212591",
            title="Hypomethylating agents (Decitabine, 5-Azacytidine) in 6 KMT2A-r ALL lines",
            source_url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE212591",
            pub_ref="PMID: 36380143",
            disease_context="KMT2A-rearranged B-ALL",
            model="6 human ALL cell lines (3 reps/arm)",
            role="supporting_reference",
            assay="Bulk RNA-seq (TMM counts)",
            sample_count=54,
            patient_count=0,
            cell_count=None,
            treatments="Control vs Decitabine / 5-Azacytidine (72h)",
            antigens="CD19, CD22, MS4A1, CD79A, CD72, CD276",
            rna=True, protein=False, atac=False, raw_avail=True, proc_avail=True,
            licence="NCBI GEO Open Access",
            citation="GEO GSE212591; PMID:36380143",
            limitations="RNA only; no surface flow cytometry.",
            statuses=_derive_statuses(is_blocked=False, downloaded=g212591_dl, preprocessed=g212591_dl, qc_passed=g212591_dl, analysed=g212591_dl),
        ),
        _entry(
            accession="GSE221273",
            title="MALT1 inhibitor MI-2 across 12 matched human B-ALL cell lines",
            source_url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE221273",
            pub_ref="PMID: 37767562",
            disease_context="Precursor B-ALL",
            model="12 matched human B-ALL cell lines",
            role="supporting_reference",
            assay="Bulk RNA-seq read counts",
            sample_count=24,
            patient_count=0,
            cell_count=None,
            treatments="DMSO vs MI-2",
            antigens="CD19, CD22, MS4A1, CD79A, CD72, CD276",
            rna=True, protein=False, atac=False, raw_avail=True, proc_avail=True,
            licence="NCBI GEO Open Access",
            citation="GEO GSE221273; PMID:37767562",
            limitations="RNA only; documents collateral CD22/MS4A1/CD79A/CD72 suppression.",
            statuses=_derive_statuses(is_blocked=False, downloaded=g221273_dl, preprocessed=g221273_dl, qc_passed=g221273_dl, analysed=g221273_dl),
        ),
        _entry(
            accession="GSE78234",
            title="Panobinostat (LBH589) transcriptomics in B-ALL (SEM, KOPN8, REH)",
            source_url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE78234",
            pub_ref="PMID: 28690313",
            disease_context="B-ALL cell lines (Jurkat T-ALL excluded)",
            model="SEM, KOPN8, REH (4 reps/arm)",
            role="supporting_reference",
            assay="Affymetrix GPL570 microarray (log2 RMA)",
            sample_count=24,
            patient_count=0,
            cell_count=None,
            treatments="Control vs 5 nM Panobinostat (24h)",
            antigens="CD19, CD22, MS4A1, CD79A, CD72, CD276",
            rna=True, protein=False, atac=False, raw_avail=True, proc_avail=True,
            licence="NCBI GEO Open Access",
            citation="GEO GSE78234; PMID:28690313",
            limitations="Microarray RNA only; small n=3 independent B-ALL lines.",
            statuses=_derive_statuses(is_blocked=False, downloaded=g78234_dl, preprocessed=g78234_dl, qc_passed=g78234_dl, analysed=g78234_dl),
        ),
        _entry(
            accession="GSE34880",
            title="Vorinostat epigenetic reprogramming in primary childhood pre-B ALL",
            source_url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE34880",
            pub_ref="PMID: 22496163",
            disease_context="Primary pediatric pre-B ALL",
            model="6 primary patients (3 vs 3; cell lines separated)",
            role="supporting_reference",
            assay="Affymetrix GPL570 microarray (log2 MAS5+1)",
            sample_count=6,
            patient_count=6,
            cell_count=None,
            treatments="Baseline vs Vorinostat (24h)",
            antigens="CD19, CD22, MS4A1, CD79A, CD72, CD276",
            rna=True, protein=False, atac=False, raw_avail=True, proc_avail=True,
            licence="NCBI GEO Open Access",
            citation="GEO GSE34880; PMID:22496163",
            limitations="Small unpaired cohort (n=3 vs 3 patients); RNA only.",
            statuses=_derive_statuses(is_blocked=False, downloaded=g34880_dl, preprocessed=g34880_dl, qc_passed=g34880_dl, analysed=g34880_dl),
        ),
        _entry(
            accession="GSE283984",
            title="Multiomic CITE-seq profiling of healthy donor human CD19+ B cells",
            source_url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE283984",
            pub_ref="PMID: 41679729",
            disease_context="Healthy donor B cells (reference)",
            model="3 healthy human donors (CD19+ IgM+/IgD subsets)",
            role="supporting_reference",
            assay="10x scRNA + CITE-seq ADT surface protein",
            sample_count=3,
            patient_count=3,
            cell_count=None,
            treatments="Unperturbed normal B-cell subsets",
            antigens="CD19, CD22, MS4A1, CD79A (RNA + ADT)",
            rna=True, protein=True, atac=False, raw_avail=True, proc_avail=True,
            licence="NCBI GEO Open Access",
            citation="GEO GSE283984; PMID:41679729",
            limitations="Healthy donor B cells, not malignant B-ALL.",
            statuses=_derive_statuses(is_blocked=False, downloaded=g283984_dl, preprocessed=g283984_dl, qc_passed=g283984_dl, analysed=g283984_dl),
        ),
        _entry(
            accession="TAHOE_100M",
            title="Tahoe-100M Single-Cell Drug Perturbation Atlas (CellGemma tahoe decoder)",
            source_url="https://huggingface.co/datasets/tahoebio/Tahoe-100M",
            pub_ref="Tahoe Therapeutics / Arc Institute (2025)",
            disease_context="102 solid tumor cell lines (0 B-ALL lines)",
            model="Solid cancer lines across 15 organs",
            role="supporting_reference",
            assay="scRNA-seq drug perturbation metadata (95.6M cells)",
            sample_count=102,
            patient_count=0,
            cell_count=95624334,
            treatments="Small molecules + DMSO vehicle",
            antigens="CD19, CD22, MS4A1, CD79A, CD72, CD276 (solid tumors; CD276 positive-control context)",
            rna=True, protein=False, atac=False, raw_avail=False, proc_avail=True,
            licence="CC0 1.0 Universal",
            citation="Tahoe Therapeutics / Arc Institute (2025)",
            limitations="0 B-ALL lines; part of CellGemma pretraining (never independent validation for tahoe decoder).",
            statuses=_derive_statuses(is_blocked=False, downloaded=tahoe_dl, preprocessed=tahoe_dl, qc_passed=tahoe_dl, analysed=tahoe_dl),
        ),
    ]

    # Validate strict schema & allowed statuses
    for r in records:
        missing = [f for f in REQUIRED_REGISTRY_FIELDS if f not in r]
        if missing:
            raise ValueError(f"Registry entry {r.get('accession')} missing fields: {missing}")
        if r["integration_status"] not in ALLOWED_REGISTRY_STATUSES:
            raise ValueError(f"Invalid status {r['integration_status']} on {r['accession']}")
        if r["download_status"] not in ALLOWED_REGISTRY_STATUSES:
            raise ValueError(f"Invalid download_status {r['download_status']} on {r['accession']}")

    df = pd.DataFrame(records)
    summary = {
        "generated_at_utc": _utc_now(),
        "total_datasets": int(len(records)),
        "integration_status_counts": df["integration_status"].value_counts().to_dict(),
        "dataset_role_counts": df["dataset_role"].value_counts().to_dict(),
        "blocked_datasets": df[df["integration_status"] == "BLOCKED"]["accession"].tolist(),
        "primary_cart_tumor_datasets": df[df["dataset_role"] == "primary_cart_tumor"]["accession"].tolist(),
        "secondary_cart_immune_datasets": df[df["dataset_role"] == "secondary_cart_product_immune"]["accession"].tolist(),
        "datasets": records,
    }

    if write_files:
        yaml_path = cfg.project_root / "data" / "dataset_registry.yaml"
        json_path = cfg.registry_dir / "phase14_dataset_registry.json"
        csv_path = cfg.registry_dir / "phase14_dataset_registry.csv"
        yaml_path.parent.mkdir(parents=True, exist_ok=True)
        cfg.registry_dir.mkdir(parents=True, exist_ok=True)
        yaml_path.write_text(yaml.safe_dump(summary, sort_keys=False, allow_unicode=False), encoding="utf-8")
        json_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
        df.to_csv(csv_path, index=False)

    return summary


if __name__ == "__main__":
    s = build_phase14_dataset_registry(write_files=True)
    print("Registry built:", s["total_datasets"], s["integration_status_counts"])
