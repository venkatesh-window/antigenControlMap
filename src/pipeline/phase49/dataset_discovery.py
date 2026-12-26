"""Phase 49 dataset discovery, provenance verification & post-treatment surface-gap inventory."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

import pandas as pd


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1048576), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_download_manifests(repo_root: Path) -> dict[str, Any]:
    """Verify SHA-256 checksums for Phase 46-47, Phase 48, and Phase 49 raw GEO downloads."""
    manifests = [
        repo_root / "data" / "raw" / "geo" / "phase46_47" / "download_manifest_phase46_47.json",
        repo_root / "data" / "raw" / "geo" / "phase48" / "download_manifest_phase48.json",
        repo_root / "data" / "raw" / "geo" / "phase49" / "download_manifest_phase49.json",
    ]
    results: list[dict[str, Any]] = []
    ok = bad = missing = 0
    for mf in manifests:
        if not mf.exists():
            missing += 1
            results.append({"manifest": mf.relative_to(repo_root).as_posix(), "status": "MISSING", "ok": 0, "bad": 0})
            continue
        data = json.loads(mf.read_text(encoding="utf-8"))
        m_ok = m_bad = m_miss = 0
        for rec in data.get("files", []):
            p = repo_root / rec["path"]
            if not p.exists():
                m_miss += 1
                missing += 1
            elif sha256_file(p) == rec["sha256"]:
                m_ok += 1
                ok += 1
            else:
                m_bad += 1
                bad += 1
        results.append({
            "manifest": mf.relative_to(repo_root).as_posix(),
            "phase": data.get("phase"),
            "total_bytes": data.get("total_bytes", 0),
            "ok": m_ok,
            "bad": m_bad,
            "missing": m_miss,
            "status": "OK" if (m_bad == 0 and m_miss == 0) else "ERROR",
        })
    return {"manifests": results, "total_ok": ok, "total_bad": bad, "total_missing": missing}


def build_phase49_dataset_inventory(repo_root: Path) -> pd.DataFrame:
    """Comprehensive, modality-strict inventory of existing + newly discovered Phase 49 datasets."""
    rows = [
        # --- Drug Perturbation RNA (HDACi & comparators) ---
        ("GSE297397", "42328790", "NEW_P46_PROCESSED_P49", "B-ALL (NALM6)", "NALM6 Cas9 WT / ARID5B KO", "Entinostat 500 nM; ARID5B KO", "24 h", "12 samples (n=3/arm)", "3 bio reps/arm", "Bulk RNA-seq normalized counts", "RNA_POST_TX", False, "No raw integer counts; single cell line; stress (CDKN1A/PMAIP1) and PAX5 drop confounders."),
        ("GSE297398", "42328790", "NEW_P49_METADATA", "B-ALL (NALM6)", "NALM6 Cas9 WT / ARID5B KO", "CUT&Run (HDAC1, ARID5B, H3K27ac/me3, H3K9me2, H3K4me1)", "Baseline", "47 samples", "2 reps/mark", "CUT&Run metadata (no bigWig downloaded)", "CHROMATIN_MECHANISM_METADATA", False, "Supports ARID5B-HDAC1/2 repressor complex context; does NOT prove Entinostat CD22 mediation."),
        ("GSE234091", "38124624;40454411", "NEW_P48_REANALYZED_P49", "B-ALL (NALM6, RCH-ACV)", "NALM6 WT/TP53-KO; RCH-ACV WT/TP53-KO", "Romidepsin 2 nM +/- Cytarabine 200 nM", "16 h", "45 FPKM samples", "n=3/arm (RA_WT & N6_WT_ARA n=2)", "Bulk RNA-seq FPKM xlsx", "RNA_POST_TX", False, "FPKM (not raw integer counts); RA_WT & N6_WT_ARA n=2 exploratory only."),
        ("GSE78234", "28735300", "EXISTING_REANALYZED_P49", "MLL-r / B-ALL", "KOPN-8, REH, SEM (+ others)", "Panobinostat (LBH589) 5 nM", "24 h", "32 arrays (3 B-ALL lines x n=4/arm)", "n=4 paired/arm", "Microarray GPL570 RMA log2", "RNA_POST_TX", False, "Single-line KOPN-8 drives MS4A1/CD22; 17.8% global DE storm."),
        ("GSE26790", "22307227", "NEW_P46_REANALYZED_P49", "B-ALL (TOM-1) / T-ALL (MOLT-4)", "TOM-1; MOLT-4", "Panobinostat (LBH589)", "6 h", "12 arrays", "n=3/arm", "Microarray GPL6244 log2", "RNA_POST_TX", False, "Short 6 h exposure yields 0.01% global DE in TOM-1; MOLT-4 is T-ALL."),
        ("GSE26789", "22307227", "NEW_P49_METADATA", "Primary B-ALL & T-ALL + PDX", "LALB (B-ALL), S421/S739; LALT (T-ALL), S1/S226", "Untreated baseline profiling (companion to GSE26790)", "Baseline", "6 arrays", "1 patient + 2 xenografts/lineage", "Microarray GPL6244", "RNA_BASELINE_PATIENT_PDX", False, "Untreated primary/PDX baseline only (no drug-treated arrays in GSE26789)."),
        ("GSE138177", "32733069", "NEW_P49_DOWNLOADED", "pro-B MLL-r B-ALL", "RS4;11 & SEM (bortezomib-resistant)", "LBH589 (Panobinostat); SAHA (Vorinostat)", "Per protocol", "16 samples (drug arms n=1/arm!)", "Parental/res n=2; LBH589/SAHA n=1!", "Bulk RNA-seq FPKM", "RNA_POST_TX_EXPLORATORY_N1", False, "CRITICAL: n=1 per drug arm (zero p-value claimed); exposes severe CD19/CD22/CD72/IKZF1 loss under LBH589 & SAHA in RS4;11 resistant!"),
        ("GSE77270", "28331226;39071567", "NEW_P48_REANALYZED_P49", "CRLF2-r BCP-ALL PDX", "xeno22, xeno1L, xeno17, xeno31, xeno26", "Givinostat (ITF2357) 0.2 uM ex vivo", "6 h", "10 arrays (5 paired PDXs)", "5 paired PDX donors", "Microarray GPL570 log2", "RNA_POST_TX_PDX", False, "Pan-HDACi suppresses EBF1/PAX5/CD19/IKZF1 in CRLF2-r PDXs (collateral warning)."),
        ("GSE34880", "22496163", "EXISTING_REANALYZED_P49", "Primary ALL + REH", "3 primary ALL pairs + REH dose series", "Vorinostat (SAHA) 1 uM; REH 0-2.5 uM", "Per protocol", "Primary 3 pairs; REH n=1/dose", "3 paired primary; n=1/dose REH", "Microarray RMA log2", "RNA_POST_TX", False, "Small cohort; REH dose series has n=1 per dose (no EC50 fit claimed)."),
        ("GSE215385", "not_listed_in_soft", "NEW_P46_REANALYZED_P49", "B-ALL (NALM6)", "NALM6", "Dex 5/50 nM +/- Idelalisib 250 nM", "24 h", "18 samples", "n=3/arm", "Bulk RNA-seq raw counts", "RNA_POST_TX", False, "Fails to replicate GSE214319 CD33/MS4A1; replicates CD22 collapse under Dex."),
        ("GSE214319", "existing_local", "EXISTING_LOCAL", "B-ALL (NALM6, REH)", "NALM6, REH-WT, REH-GCR", "Dexamethasone vs vehicle", "Per protocol", "12 samples (n=2/arm)", "n=2/arm exploratory", "Bulk RNA-seq raw counts (DESeq2)", "RNA_POST_TX", False, "Only n=2/arm; cannot satisfy independent replication alone."),
        ("GSE304223", "existing_local", "EXISTING_LOCAL", "B-ALL (NALM6)", "NALM6", "Albendazole vs DMSO", "Per protocol", "6 samples", "n=3/arm", "Bulk RNA-seq log2 CPM", "RNA_POST_TX", False, "All Core-5 antigens NS."),
        # --- Patient / PDX Longitudinal & Single-Cell Cohorts ---
        ("GSE73578", "unlisted_in_soft", "NEW_P46_REANALYZED_P49", "Primary childhood B-ALL", "37 primary B-ALL patients (T-ALL excluded)", "Glucocorticoid monotherapy in vivo", "0 h, 6 h, 24 h", "31 pairs (6h), 32 pairs (24h)", "Patient-paired (n=31-32)", "Microarray GPL570 RMA log2", "RNA_POST_TX_PATIENT", False, "Glucocorticoid (not HDACi); shows reproducible MS4A1 RNA rise alongside PAX5 dip."),
        ("GSE222685", "39198446", "NEW_P46_REANALYZED_P49", "Primary pediatric B-ALL", "12 paired Dx vs Relapse patients", "Standard chemotherapy relapse", "Dx vs Relapse", "24 samples (12 pairs)", "12 paired patients", "Bulk RNA-seq raw counts", "RNA_BASELINE_RELAPSE_PATIENT", False, "Standard chemo relapse (not CAR-T or HDACi); all Core-5 NS."),
        ("GSE309451", "existing_p46", "NEW_P46_REANALYZED_P49", "In vivo B-ALL PDX", "PDX_HBALL10 bone marrow", "Multi-agent CHEMO MRD vs Vehicle", "In vivo", "6 mice (n=3/arm)", "n=3 mice/arm (1 PDX donor!)", "Bulk RNA-seq expected counts", "RNA_POST_TX_PDX", False, "Single PDX donor (3 mice/arm, NOT 3 patients); multi-agent chemo MRD."),
        ("GSE153670", "32001516;35690611", "EXISTING_REANALYZED_P49", "R/R B-ALL (ENSIGN/ELIANA)", "27 pre-CART19 patient BM samples", "Pre-infusion baseline (19 CR / 8 NR)", "Pre-CART19", "27 patients", "19 CR vs 8 NR", "Bulk RNA-seq normalized", "RNA_BASELINE_PATIENT", False, "Blast-purity confounder; no drug treatment."),
        ("GSE153697", "33558546", "EXISTING_REANALYZED_P49", "R/R B-ALL", "n=1 patient (2,919 cells, 4 hash.ID pops)", "Pre/post-CART19 T1/T2 CD19+/CD19- sorted", "T1 & T2", "2,919 cells (1 patient!)", "n=1 patient (NOT n=2,919!)", "scRNA-seq normalized matrix", "SCRNA_PATIENT_N1_BASELINE_RELAPSE", False, "Single patient only; zero intron-retention/junction features; scRNA dropout inflates %==0."),
        ("GSE309375", "42320984", "EXISTING_REANALYZED_P49", "Post-CAR-T relapsed B-ALL", "7 patient pseudobulks (4 PB CART22, 3 BM CART19)", "Post-CART19/CART22 relapse", "Relapse", "7 patients (pseudobulk)", "Compartment-confounded", "scRNA-seq pseudobulk log2 CPM", "SCRNA_DESCRIPTIVE_CONFOUNDED", False, "PB vs BM completely confounded with CART22 vs CART19; descriptive only (no p-value)."),
        ("GSE302493", "unlisted_in_soft", "NEW_P49_DOWNLOADED", "Adult B-ALL PDLTC / PDX", "PDLTC-BV (CITE-seq/AbSeq) + CD44+/- bulk (n=3)", "Untreated clonal differentiation hierarchy", "Baseline", "ALL-BV AbSeq+WTA single-cell; bulk n=3 vs 3", "n=1 PDLTC for AbSeq; n=3 sorts bulk", "BD AbSeq ADT + WTA scRNA + bulk RNA", "BASELINE_SURFACE_PROTEIN_AND_RNA", False, "REAL baseline surface AbSeq for CD19/CD22/CD33/CD38/CD81! STILL NOT post-drug treatment surface protein."),
        ("GSE255306", "existing_local", "EXISTING_LOCAL", "B-ALL (REH)", "REH CD19-immunotoxin-resistant vs parental", "Chronic CD19-targeted selection", "Chronic", "2 samples", "n=1 vs 1 exploratory", "Bulk RNA-seq normalized", "RNA_ADAPTIVE_EXPLORATORY_N1", False, "n=1 vs 1 only; no statistical test."),
        ("GSE176418", "existing_local", "EXISTING_LOCAL", "B-ALL (NALM6)", "NALM6 CAR-T co-culture (728 scRNA, 245 ATAC)", "CART19 co-culture 24 h", "24 h", "728 RNA cells (0 patients!)", "Cell line only (0 patients)", "scRNA-seq + scATAC-seq", "SCRNA_CELL_LINE_CART", False, "0 patients; ATAC has 0 control cells."),
        # --- Baseline Surface & Total Protein (Non-Drug!) ---
        ("MENDELEY_X6KKJP7XYV", "published_ikaros_2025", "EXISTING_LOCAL", "B-ALL paired pre/relapse", "3 patient pairs (RNA + AbSeq)", "Pre- vs relapse (non-HDACi)", "Pre/Relapse", "3 paired patients", "n=3 pairs", "Paired RNA + AbSeq surface protein", "BASELINE_AND_RELAPSE_SURFACE_PROTEIN", False, "Demonstrates CD19 surface drop (-2.38 to -2.93 CLR) despite minimal RNA change; NOT HDACi post-tx."),
        ("PXD016800", "existing_local", "EXISTING_LOCAL", "B-ALL cell lines", "Cell-line surfaceome panel", "Untreated baseline", "Baseline", "9 rows/antigen", "Baseline only", "LC-MS/MS surfaceome proteomics", "BASELINE_SURFACE_PROTEIN", False, "Baseline untreated surfaceome only; NOT post-treatment."),
        ("CCLE_PROTEOMICS_2020", "existing_local", "EXISTING_LOCAL", "B-ALL cell lines", "3 B-ALL lines (total lysate)", "Untreated baseline", "Baseline", "3 lines", "Baseline only", "Total cell lysate proteomics", "BASELINE_TOTAL_PROTEIN_NOT_SURFACE", False, "Whole-cell lysate ONLY (never label as surface protein!)."),
        ("GSE283984", "existing_local", "EXISTING_LOCAL", "Healthy PB B-cells", "Healthy donors (IgD+/low)", "Untreated baseline", "Baseline", "4 healthy sorts", "4 donor sorts", "BD AbSeq ADT (CD21/CD24/CD27/CD38)", "BASELINE_HEALTHY_SURFACE_PROTEIN", False, "Healthy B-cells only; lacks CD19/CD22/MS4A1 in summary."),
        # --- Audited & Excluded External CITE-seq / CAR-T Hits ---
        ("GSE262394", "unlisted_in_soft", "NEW_P49_AUDITED_EXCLUDED", "Murine leukemia T-cells", "Mouse CD4/CD8 T cells + Nilotinib/aPDL1/aIL10R", "Not human B-ALL blast antigen restoration", "In vivo", "3 samples (1.9 GB RDS skipped)", "Murine T-cell ADT", "CITE-seq README audited", "EXCLUDED_WRONG_SPECIES_AND_CELLTYPE", False, "Murine T-cell ADT panel (CD4/CD39/CD49b/PD-1/Tim-3/LAG-3); excluded from human B-ALL target evidence."),
        ("GSE314616", "42694115", "NEW_P49_AUDITED_EXCLUDED", "B-ALL Blinatumomab T-cells", "Pre-treatment T-cells (R vs NR)", "Pre-BiTE baseline T-cell milieu", "Pre-BiTE", "3 multiplexed samples", "T-cell ADT only", "BD AbSeq feature ref audited", "EXCLUDED_T_CELL_ONLY_NO_CORE5_ADT", False, "ADT panel covers T-cell markers only (CD4/CD8/CD45RA/CCR7/CD127/CX3CR1/PD-1); no CD19/CD22/CD20."),
        ("GSE298663", "unlisted_in_soft", "NEW_P49_AUDITED_EXCLUDED", "R/R B-ALL CAR-T T-cells", "Peripheral blood T cells +/- Rapamycin", "T-cell immunometabolism (not blast surface)", "Pre/post", "12 samples", "T-cell RNA", "Bulk RNA-seq metadata audited", "EXCLUDED_T_CELL_ONLY_NO_BLAST_ANTIGEN", False, "Measures CAR-T T-cell metabolism +/- Rapamycin, not leukemic blast antigen expression."),
    ]
    cols = [
        "dataset_id", "pmid", "phase49_source_status", "disease_subtype", "patient_or_model_id",
        "treatment", "time_point", "sample_size", "replicate_structure", "expression_modalities",
        "antigen_measurement_category", "is_post_tx_surface_protein", "limitations",
    ]
    return pd.DataFrame(rows, columns=cols)


def get_phase49_external_gap_summary() -> dict[str, Any]:
    return {
        "pride_api_queries_checked": [
            "panobinostat B-ALL (0 projects)",
            "entinostat B-ALL (0 projects)",
            "romidepsin B-ALL (0 projects)",
            "CD22 CAR-T surfaceome (0 projects)",
        ],
        "post_treatment_surface_protein_public_datasets_found": 0,
        "baseline_surface_protein_datasets_verified": ["GSE302493 (ALL-BV AbSeq: CD19, CD22, CD33, CD38, CD81)", "MENDELEY_X6KKJP7XYV (3 pre/relapse pairs AbSeq)", "PXD016800 (baseline surfaceome)", "GSE283984 (healthy B-cell AbSeq)"],
        "additional_entinostat_ball_rna_datasets_found": 0,
        "additional_panobinostat_ball_rna_datasets_found": 1,
        "additional_panobinostat_ball_accession": "GSE138177 (RS4;11 & SEM bortezomib-resistant pro-B MLL-r; n=1/drug arm exploratory only!)",
        "experimental_upload_pathway_preserved": "src/pipeline/phase37 + src/pipeline/phase38 + src/pipeline/phase48/surface_and_cart_workflows.py + Phase 49 validator extensions",
    }
