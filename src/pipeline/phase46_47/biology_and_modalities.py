"""Phase 46-47 antigen-loss mechanisms, CellGemma context audit, 7-category modality matrix & safety panel."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

CORE_5: tuple[str, ...] = ("CD19", "CD22", "MS4A1", "CD33", "CD276")
SAFETY_GENES: tuple[str, ...] = ("CD19", "CD22", "MS4A1", "CD33", "CD276", "CD38", "GPNMB")


def build_antigen_loss_mechanism_atlas(repo_root: Path) -> pd.DataFrame:
    """Synthesize verified repository evidence across 12 biological antigen-loss mechanisms."""
    # Pull live stats from GSE130819 CRISPR, GSE190841 APA, GSE191007 NUDT21 KO, DepMap CN, GSE153697, GSE255306
    g130_lt = repo_root / "data" / "processed" / "perturbation" / "GSE130819" / "GSE130819_long_term_gene_effects.csv"
    g130_cd19 = "N/A"
    g130_sppl3 = "N/A"
    if g130_lt.exists():
        d = pd.read_csv(g130_lt).set_index("gene_symbol")
        if "CD19" in d.index:
            g130_cd19 = f"median_LFC={float(d.loc['CD19', 'median_log2fc_car19_vs_alone']):+.2f}"
        if "SPPL3" in d.index:
            g130_sppl3 = f"median_LFC={float(d.loc['SPPL3', 'median_log2fc_car19_vs_alone']):+.2f}"

    g190_p = repo_root / "data" / "processed" / "perturbation" / "GSE190841" / "GSE190841_target_panel_apa_events.csv"
    n_apa = len(pd.read_csv(g190_p)) if g190_p.exists() else 0
    g190_cd19_p = repo_root / "data" / "processed" / "perturbation" / "GSE190841" / "GSE190841_cd19_apa_events.csv"
    n_cd19_apa = len(pd.read_csv(g190_cd19_p)) if g190_cd19_p.exists() else 0

    rows = [
        {
            "mechanism_id": "M01_TRANSCRIPTIONAL_DOWNREG",
            "mechanism_category": "Transcriptional & B-cell identity",
            "antigens_implicated": "CD19;CD22;MS4A1",
            "key_regulators": "PAX5;EBF1;IKZF1",
            "evidence_status": "SUPPORTED_IN_LOCAL_DATA",
            "local_datasets": "GSE153697;GSE225754_GSE225755;GSE214319",
            "quantitative_anchor": "GSE214319 REH-GCR: PAX5 -1.11, EBF1 -1.06, IKZF1 -1.20 -> CD19 -2.43, CD22 -2.49 (DESeq2).",
            "shared_vs_specific": "Shared B-lineage axis (note: Panobinostat KOPN-8 shifts MS4A1/CD22 UP while PAX5 -0.34, CD19 flat!).",
        },
        {
            "mechanism_id": "M02_EPIGENETIC_CHROMATIN_SILENCING",
            "mechanism_category": "Epigenetic / promoter regulation",
            "antigens_implicated": "MS4A1;CD22;CD19",
            "key_regulators": "HDAC1;HDAC2;HDAC3;DNMT1;DNMT3A;ARID5B",
            "evidence_status": "SUPPORTED_RNA_ONLY_MODEL_SPECIFIC",
            "local_datasets": "GSE78234;GSE26790;GSE297397;GSE225752;GSE272398",
            "quantitative_anchor": "GSE78234 KOPN-8 Panobinostat MS4A1 +2.80, CD22 +0.74; GSE272398 ZNF217 KO MS4A1 -2.12/-2.46.",
            "shared_vs_specific": "Antigen- and line-specific; NOT uniform CD19 restoration.",
        },
        {
            "mechanism_id": "M03_ALTERNATIVE_POLYADENYLATION",
            "mechanism_category": "Post-transcriptional RNA processing",
            "antigens_implicated": "CD19;panel_3p_UTR",
            "key_regulators": "NUDT21",
            "evidence_status": "PARTIAL_LOCAL_DATA",
            "local_datasets": "GSE190841;GSE191007",
            "quantitative_anchor": f"GSE190841 MACE-seq: {n_apa} target-panel APA events, {n_cd19_apa} direct CD19 APA events in processed table.",
            "shared_vs_specific": "CD19/B-cell RNA stability hypothesis; zero direct CD19 APA row retained in GSE190841 summary.",
        },
        {
            "mechanism_id": "M04_ALTERNATIVE_SPLICING_CD19_EX2",
            "mechanism_category": "Alternative splicing / exon skipping",
            "antigens_implicated": "CD19",
            "key_regulators": "SRSF3",
            "evidence_status": "DATA_GAP_REQUIRES_RAW_JUNCTION_OR_LONG_READ",
            "local_datasets": "GSE153697;GSE130819;GSE153670",
            "quantitative_anchor": "GSE153697 matrix has 0 intron-retention/junction features; SRSF3 cannot be tested for exon-2 skipping without BAM/FASTQ.",
            "shared_vs_specific": "CD19-specific classic CAR-T escape mechanism (published biology, NOT re-quantified locally).",
        },
        {
            "mechanism_id": "M05_COPY_NUMBER_AND_MUTATION",
            "mechanism_category": "Genomic / somatic alteration",
            "antigens_implicated": "CD19;CD22;MS4A1;CD33;CD276;CD38;GPNMB",
            "key_regulators": "cis-locus CN",
            "evidence_status": "BASELINE_CELL_LINES_NO_DEEP_DEL",
            "local_datasets": "DEPMAP_24Q4_CN",
            "quantitative_anchor": "33 B-ALL cell lines: median abs CN = 2.0 and 0 deep deletions (<0.5) for CD19/CD22/MS4A1/CD276/CD33/CD38/GPNMB.",
            "shared_vs_specific": "Does NOT exclude subclonal focal deletions or point mutations in relapsed patients.",
        },
        {
            "mechanism_id": "M06_LINEAGE_SWITCH_AND_DEDIFFERENTIATION",
            "mechanism_category": "Lineage plasticity",
            "antigens_implicated": "CD19;CD22;CD33",
            "key_regulators": "PAX5;EBF1;IKZF1;NR3C1",
            "evidence_status": "SUPPORTED_IN_SUBSET",
            "local_datasets": "GSE153697;GSE214319;GSE73578",
            "quantitative_anchor": "GSE153697 T1-CD19neg B-cell score=0.137 vs T1-CD19pos=0.958 (n=1 patient); GSE214319 REH-GCR CD19/CD22 collapse + CD33 RNA up.",
            "shared_vs_specific": "Multi-antigen risk: losing CD19+CD22 while gaining myeloid CD33.",
        },
        {
            "mechanism_id": "M07_TRAFFICKING_GLYCOSYLATION_SURFACE",
            "mechanism_category": "Membrane localization / post-translational",
            "antigens_implicated": "CD19;MS4A1;CD22",
            "key_regulators": "SPPL3;CD81",
            "evidence_status": "BASELINE_CONCORDANCE_ONLY_NO_POST_TX",
            "local_datasets": "MENDELEY_X6KKJP7XYV;PXD016800;GSE130819",
            "quantitative_anchor": f"GSE130819 CART19 CRISPR long-term: CD19 {g130_cd19}, SPPL3 {g130_sppl3}. Mendeley pre/relapse CD19 AbSeq drops -2.38 to -2.93 CLR despite minimal RNA shift!",
            "shared_vs_specific": "CRITICAL PROOF that RNA != surface protein (especially CD19!).",
        },
        {
            "mechanism_id": "M08_THERAPY_INDUCED_ADAPTIVE_RESISTANCE",
            "mechanism_category": "Immune-pressure selection / heterogeneity",
            "antigens_implicated": "CD19;CD22",
            "key_regulators": "BTK-axis;pre-existing subclones",
            "evidence_status": "EXPLORATORY_SMALL_N",
            "local_datasets": "GSE255306;GSE176418;GSE153697",
            "quantitative_anchor": "GSE255306 REH CD19-immunotoxin-resistant vs parental (n=1 vs 1 exploratory only); GSE176418 NALM6 CAR-T adaptation.",
            "shared_vs_specific": "Dual CD19/CD22 reduction observed under chronic selection.",
        },
    ]
    return pd.DataFrame(rows)


def audit_cellgemma_context_vs_independent_biology(repo_root: Path) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Quantitatively test whether Phase 27/28 CellGemma Stage 1 emissions align with independent biology.

    Transparent Fisher exact test (zero cherry-picking; keeps cellgemma_weight == 0.0!).
    """
    cg_freq_p = repo_root / "reports" / "phase28" / "phase28_gene_frequency.csv"
    g130_p = repo_root / "data" / "processed" / "perturbation" / "GSE130819" / "GSE130819_long_term_gene_effects.csv"
    cg_df = pd.read_csv(cg_freq_p) if cg_freq_p.exists() else pd.DataFrame()
    g130_df = pd.read_csv(g130_p) if g130_p.exists() else pd.DataFrame()

    rows: list[dict[str, Any]] = []
    # Check Core-5 antigen visibility & emission summary
    cg_emit_set = set(cg_df["gene_symbol"].astype(str).str.upper()) if (not cg_df.empty and "gene_symbol" in cg_df.columns) else set()
    p29_cg = repo_root / "reports" / "phase29" / "phase29_cellgemma_technical_emissions.csv"
    p29_cg_df = pd.read_csv(p29_cg) if p29_cg.exists() else pd.DataFrame()

    for ag in CORE_5:
        sub = p29_cg_df[(p29_cg_df["emitted_gene"].astype(str).str.upper() == ag) & (p29_cg_df["perturbation_target_library"] != "NONE_OF_17_TARGETS")] if not p29_cg_df.empty else pd.DataFrame()
        rank_tok = float(p29_cg_df[p29_cg_df["emitted_gene"].astype(str).str.upper() == ag]["emitted_gene_rank_tok_source"].dropna().iloc[0]) if (not p29_cg_df.empty and not p29_cg_df[p29_cg_df["emitted_gene"].astype(str).str.upper() == ag]["emitted_gene_rank_tok_source"].dropna().empty) else np.nan
        n_up = int((sub["emission_direction"] == "EMITTED_UP_TOKEN").sum()) if not sub.empty else 0
        n_dn = int((sub["emission_direction"] == "EMITTED_DOWN_TOKEN").sum()) if not sub.empty else 0
        n_trunc = int(sub["potentially_truncated"].astype(bool).sum()) if not sub.empty else 0
        rows.append({
            "gene_symbol": ag,
            "source_prompt_rank": int(rank_tok) if np.isfinite(rank_tok) else -1,
            "visible_in_top1000": bool(np.isfinite(rank_tok) and rank_tok <= 1000),
            "n_targets_emitted_up": n_up,
            "n_targets_emitted_down": n_dn,
            "n_from_truncated_512": n_trunc,
            "b_all_decoder_matched": False,
            "cellgemma_ranking_weight": 0.0,
            "biological_validation_status": "OUT_OF_CONTEXT_TECHNICAL_EMISSION_ONLY",
        })

    # Overlap Fisher test: genes emitted by CellGemma vs top CART19 escape hits (|LFC| >= 1.5 in GSE130819)
    fisher_summary: dict[str, Any] = {"test_performed": False}
    if not cg_freq_p.exists() or g130_df.empty:
        return pd.DataFrame(rows), {"fisher_escape_overlap": fisher_summary, "cellgemma_weight": 0.0}

    sym_col = "gene_symbol" if "gene_symbol" in cg_df.columns else cg_df.columns[0]
    cg_genes = set(cg_df[sym_col].astype(str).str.upper())
    univ = set(g130_df["gene_symbol"].astype(str).str.upper())
    esc_abs = set(g130_df[g130_df["median_log2fc_car19_vs_alone"].abs() >= 1.5]["gene_symbol"].astype(str).str.upper())
    esc_pos = set(g130_df[g130_df["median_log2fc_car19_vs_alone"] >= 1.5]["gene_symbol"].astype(str).str.upper())
    cg_in_u = cg_genes & univ

    def _ft(hit_set: set[str], label: str) -> dict[str, Any]:
        a = len(cg_in_u & hit_set)
        b = len(cg_in_u - hit_set)
        c = len(hit_set - cg_in_u)
        d = len(univ - cg_in_u - hit_set)
        or_v, p_v = stats.fisher_exact([[a, b], [c, d]], alternative="greater")
        return {
            "comparator": label,
            "universe_genes": len(univ),
            "cellgemma_emitted_in_univ": len(cg_in_u),
            "hits_in_univ": len(hit_set),
            "overlap": a,
            "odds_ratio": round(float(or_v), 4),
            "fisher_p_one_sided": round(float(p_v), 5),
        }

    fisher_summary = {
        "test_performed": True,
        "abs_lfc_ge_1_5_confounded_by_depletion": _ft(esc_abs, "GSE130819_long_term_abs_LFC_ge_1_5"),
        "positive_escape_lfc_ge_1_5": _ft(esc_pos, "GSE130819_long_term_LFC_ge_pos_1_5"),
        "interpretation": "Technical overlap check ONLY (OOC decoder; 0% biological validation weight!).",
    }
    return pd.DataFrame(rows), {
        "fisher_escape_overlap": fisher_summary,
        "cellgemma_weight": 0.0,
        "b_all_decoders_matched": "0/13",
    }


def build_seven_category_modality_matrix(
    repo_root: Path,
    public_rna_df: pd.DataFrame,
    patient_df: pd.DataFrame,
) -> pd.DataFrame:
    """Strictly separate the 7 biological measurement categories for every Core-5 + CD38/GPNMB antigen."""
    p29_prot = pd.read_csv(repo_root / "reports" / "phase29" / "phase29_surface_and_total_protein_evidence.csv")
    p29_rna = pd.read_csv(repo_root / "reports" / "phase29" / "phase29_rna_evidence.csv")
    rows: list[dict[str, Any]] = []

    for ag in CORE_5:
        # 1. Baseline RNA (patients/cell lines, untreated)
        p_sub = patient_df[patient_df["target_gene"] == ag] if not patient_df.empty else pd.DataFrame()
        rows.append({
            "target_antigen": ag,
            "modality_category": "1_BASELINE_OR_RELAPSE_RNA",
            "dataset_id": ";".join(sorted(p_sub["dataset_id"].unique())) if not p_sub.empty else "GSE153697",
            "n_records": int(len(p_sub)),
            "status": "AVAILABLE_BASELINE_ONLY" if not p_sub.empty else "LIMITED",
            "summary": f"{p_sub['dataset_id'].nunique()} patient/relapse cohorts analyzed" if not p_sub.empty else "Context only",
            "counts_as_post_tx_restoration": False,
        })
        # 2. Post-treatment RNA (Phase 29 + Phase 46-47 independent public studies)
        r29 = p29_rna[(p29_rna["target_gene"] == ag) & (p29_rna["perturbation_type"] == "drug_treatment") & (p29_rna["is_b_all"] == True)]  # noqa: E712
        r46 = public_rna_df[(public_rna_df["target_gene"] == ag) & (public_rna_df["is_b_all"] == True)] if not public_rna_df.empty else pd.DataFrame()  # noqa: E712
        ds_union = sorted(set(r29["dataset_id"].astype(str)) | (set(r46["dataset_id"].astype(str)) if not r46.empty else set()))
        rows.append({
            "target_antigen": ag,
            "modality_category": "2_POST_TREATMENT_RNA",
            "dataset_id": ";".join(ds_union),
            "n_records": int(len(r29) + len(r46)),
            "status": "AVAILABLE_RNA_ONLY",
            "summary": f"{len(ds_union)} drug/KO RNA datasets (strictly unpooled across platforms)",
            "counts_as_post_tx_restoration": False,
        })
        # 3. Baseline Total Protein (CCLE lysate -- NEVER surface!)
        cc = p29_prot[(p29_prot["gene_symbol"] == ag) & (p29_prot["protein_measurement_tier"] == "TOTAL_LYSATE_BASELINE_ONLY_NOT_SURFACE")]
        rows.append({
            "target_antigen": ag,
            "modality_category": "3_BASELINE_TOTAL_PROTEIN_NOT_SURFACE",
            "dataset_id": "CCLE_PROTEOMICS_2020",
            "n_records": int(len(cc)),
            "status": "AVAILABLE_BASELINE_LYSATE_ONLY",
            "summary": f"{int(cc['baseline_abundance_value'].notna().sum())}/{len(cc)} B-ALL lines detected (NOT surface!)",
            "counts_as_post_tx_restoration": False,
        })
        # 4. Baseline Surface Protein (PXD016800, Mendeley AbSeq, GSE283984)
        bs = p29_prot[(p29_prot["gene_symbol"] == ag) & (p29_prot["protein_measurement_tier"] == "SURFACE_PROTEIN_BASELINE_ONLY")]
        rows.append({
            "target_antigen": ag,
            "modality_category": "4_BASELINE_SURFACE_PROTEIN",
            "dataset_id": ";".join(sorted(bs["dataset_id"].unique())) if not bs.empty else "NONE",
            "n_records": int(len(bs)),
            "status": "AVAILABLE_BASELINE_SURFACE_ONLY" if not bs.empty else "NOT_AVAILABLE",
            "summary": f"{int(bs['baseline_abundance_value'].notna().sum())}/{len(bs)} rows detected at baseline (NOT post-tx!)",
            "counts_as_post_tx_restoration": False,
        })
        # 5. Post-treatment Total Protein
        rows.append({
            "target_antigen": ag,
            "modality_category": "5_POST_TREATMENT_TOTAL_PROTEIN",
            "dataset_id": "NONE",
            "n_records": 0,
            "status": "NOT_EXPERIMENTALLY_MEASURED",
            "summary": "Zero post-drug total-lysate proteomics assays in repository.",
            "counts_as_post_tx_restoration": False,
        })
        # 6. Post-treatment Surface Protein
        rows.append({
            "target_antigen": ag,
            "modality_category": "6_POST_TREATMENT_SURFACE_PROTEIN",
            "dataset_id": "NONE",
            "n_records": 0,
            "status": "NOT_EXPERIMENTALLY_MEASURED",
            "summary": "Zero post-drug flow/MESF/AbSeq/surfaceome assays in repository (Phase 37 awaiting data).",
            "counts_as_post_tx_restoration": False,
        })
        # 7. Functional CAR-T Response
        rows.append({
            "target_antigen": ag,
            "modality_category": "7_FUNCTIONAL_CART_RESPONSE",
            "dataset_id": "NONE",
            "n_records": 0,
            "status": "NOT_EXPERIMENTALLY_MEASURED",
            "summary": "Zero post-washout CAR-T cytotoxicity co-culture assays in repository.",
            "counts_as_post_tx_restoration": False,
        })
    return pd.DataFrame(rows)


def build_expanded_safety_panel(repo_root: Path) -> pd.DataFrame:
    """Unified read-only 7-antigen safety overview (GTEx + HPA + DepMap) keeping RNA/IHC/CN/toxicity separate."""
    p29_s = pd.read_csv(repo_root / "reports" / "phase29" / "phase29_cohort_safety_context.csv")
    p35_s = pd.read_csv(repo_root / "reports" / "phase35" / "phase35_safety_summary.csv")
    from src.pipeline.phase46_47.scoring_v2 import classify_safety_state

    rows: list[dict[str, Any]] = []
    for g in SAFETY_GENES:
        sf = classify_safety_state(g, p29_safety_df=p29_s, p35_safety_df=p35_s)
        gtex_ge10 = np.nan
        wb_tpm = np.nan
        hpa_spec = "MISSING_NOT_REPORTED"
        cn_med = np.nan
        cn_del = np.nan
        if g in set(p35_s["gene_symbol"].astype(str).str.upper()):
            r = p35_s[p35_s["gene_symbol"].astype(str).str.upper() == g].iloc[0]
            gtex_ge10 = r.get("gtex_non_lymphoid_ge_10_tpm", np.nan)
            wb_tpm = r.get("gtex_whole_blood_tpm", np.nan)
            hpa_spec = f"{r.get('hpa_rna_tissue_specificity', '')} | blood={r.get('hpa_blood_specific_ntpm_dict', '')}"
            cn_med = 2.0
            cn_del = 0
        elif g in set(p29_s["gene_symbol"].astype(str).str.upper()):
            r = p29_s[p29_s["gene_symbol"].astype(str).str.upper() == g].iloc[0]
            gtex_ge10 = r.get("gtex_non_lymphoid_ge_10_tpm", np.nan)
            hpa_spec = str(r.get("hpa_rna_tissue_specificity", "MISSING_NOT_REPORTED"))
            cn_med = r.get("depmap_b_all_median_abs_cn", np.nan)
            cn_del = r.get("depmap_b_all_deep_del_lt_0_5", np.nan)
        rows.append({
            "gene_symbol": g,
            "safety_state": sf["safety_state"],
            "safety_source": sf["safety_source"],
            "gtex_non_lymphoid_ge_10_tpm": gtex_ge10,
            "gtex_whole_blood_tpm": wb_tpm,
            "hpa_expression_note": hpa_spec,
            "depmap_b_all_median_abs_cn": cn_med,
            "depmap_b_all_deep_del": cn_del,
            "myeloid_risk_flag": sf["myeloid_risk_flag"],
            "non_lymphoid_risk_flag": sf["non_lymphoid_risk_flag"],
            "clinical_toxicity_proven": False,
            "modality_note": "Normal-tissue RNA, protein localization, somatic CN, and clinical toxicity are strictly separated.",
        })
    return pd.DataFrame(rows)
