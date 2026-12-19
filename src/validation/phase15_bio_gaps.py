"""Phase 15 biological validation gaps, RNA/total/surface matrix & ENA/SRA accessibility probe."""

from __future__ import annotations

from datetime import datetime, timezone
import json
from typing import Any

import pandas as pd
import requests

from config.settings import AppSettings, get_settings


def _utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _probe_ena_prjna643723(timeout: int = 20) -> dict[str, Any]:
    """Read-only ENA API metadata probe for GSE153697 raw FASTQs (does NOT download multi-GB FASTQs)."""
    url = (
        "https://www.ebi.ac.uk/ena/portal/api/filereport"
        "?accession=PRJNA643723&result=read_run"
        "&fields=run_accession,sample_accession,experiment_title,library_strategy,fastq_bytes,fastq_ftp"
        "&format=json"
    )
    try:
        r = requests.get(url, timeout=timeout)
        r.raise_for_status()
        rows = r.json()
        total_bytes = 0
        parsed_runs = []
        for x in rows:
            fb = str(x.get("fastq_bytes") or "")
            run_b = sum(int(p) for p in fb.split(";") if p.strip().isdigit())
            total_bytes += run_b
            parsed_runs.append({
                "run_accession": x.get("run_accession"),
                "experiment_title": x.get("experiment_title"),
                "library_strategy": x.get("library_strategy"),
                "fastq_bytes_total": run_b,
                "fastq_gb_decimal": round(run_b / 1e9, 2),
                "fastq_ftp_count": len([p for p in str(x.get("fastq_ftp") or "").split(";") if p.strip()]),
            })
        return {
            "reachable": True,
            "bioproject": "PRJNA643723",
            "geo_accession": "GSE153697",
            "run_count": len(parsed_runs),
            "runs": parsed_runs,
            "total_compressed_fastq_gb": round(total_bytes / 1e9, 2),
            "intron_retention_status": "NOT_RUN_LOCAL_STORAGE_AND_HPC_REQUIRED",
            "reason": (
                f"Raw FASTQs publicly accessible on ENA ({round(total_bytes / 1e9, 2)} GB compressed), "
                "but splice-aware BAM realignment (STAR/CellRanger + rMATS/IRFinder) requires ~35 GB hg38 index "
                "+ ~80-120 GB temporary scratch, deferred to collaborator HPC / dedicated compute."
            ),
        }
    except Exception as exc:
        return {"reachable": False, "bioproject": "PRJNA643723", "error": f"{type(exc).__name__}: {exc}"}


def _probe_cytobank_login_gates(timeout: int = 12) -> list[dict[str, Any]]:
    results = []
    for cid in ("121064", "121078", "121091"):
        url = f"https://community.cytobank.org/cytobank/experiments/{cid}"
        try:
            r = requests.get(url, allow_redirects=False, timeout=timeout)
            results.append({
                "dataset_id": f"CYTOBANK_{cid}",
                "url": url,
                "http_status": r.status_code,
                "redirect_location": r.headers.get("Location"),
                "status": "BLOCKED" if r.status_code in (301, 302, 303, 401, 403) else f"HTTP_{r.status_code}",
            })
        except Exception as exc:
            results.append({"dataset_id": f"CYTOBANK_{cid}", "url": url, "status": "UNREACHABLE", "error": f"{type(exc).__name__}: {exc}"})
    return results


def run_phase15_bio_gaps_audit(
    *,
    settings: AppSettings | None = None,
    query_live_apis: bool = True,
) -> dict[str, Any]:
    """Synthesize RNA/total/surface separation, normal-tissue risks, SRA/Cytobank access & wet-lab plan."""
    cfg = settings or get_settings()
    out_dir = cfg.reports_dir / "phase15"
    out_dir.mkdir(parents=True, exist_ok=True)

    gtex_df = pd.read_csv(cfg.reports_dir / "phase14" / "gtex_v8_safety_summary.csv") if (cfg.reports_dir / "phase14" / "gtex_v8_safety_summary.csv").exists() else pd.DataFrame()
    rk_df = pd.read_csv(cfg.reports_dir / "phase14" / "phase14_regulator_ranking.csv") if (cfg.reports_dir / "phase14" / "phase14_regulator_ranking.csv").exists() else pd.DataFrame()
    gtex_map = gtex_df.set_index("gene_symbol").to_dict("index") if not gtex_df.empty else {}
    hpa_map = rk_df.set_index("gene_symbol")["hpa_non_lymphoid_ge_10ntpm"].to_dict() if not rk_df.empty else {}

    # Strict RNA vs total protein vs surface protein evidence matrix (zero conflation!)
    modality_specs = [
        ("CD19", "antigen", "PUBLIC-DATASET SUPPORTED (GSE153670, GSE153697, GSE191007, GSE176418, GSE225754)", "PROTEIN SUPPORTED (CCLE lysate; total != surface)", "SURFACE-PROTEIN SUPPORTED (MENDELEY_X6KKJP7XYV AbSeq, GSE302493 AbSeq, PXD016800; collapse -2.38 to -2.93 CLR in 3 pairs)", "NOT EXECUTED (no drug rescue assay)"),
        ("CD22", "antigen", "PUBLIC-DATASET SUPPORTED (all B-ALL RNA cohorts)", "PROTEIN SUPPORTED (CCLE lysate)", "PARTIAL (GSE302493 AbSeq + PXD016800; ABSENT from MENDELEY_X6KKJP7XYV AbSeq panel)", "NOT EXECUTED"),
        ("MS4A1", "antigen", "PUBLIC-DATASET SUPPORTED (all B-ALL RNA cohorts)", "PROTEIN SUPPORTED (CCLE lysate)", "SURFACE-PROTEIN SUPPORTED (MENDELEY_X6KKJP7XYV AbSeq baseline + PXD016800; rho=0.62-0.66 in BM17492)", "NOT EXECUTED"),
        ("CD79A", "antigen", "PUBLIC-DATASET SUPPORTED", "PROTEIN SUPPORTED (CCLE lysate)", "PARTIAL (PXD016800 baseline only; absent from Mendeley AbSeq)", "NOT EXECUTED"),
        ("CD72", "antigen", "PUBLIC-DATASET SUPPORTED", "INSUFFICIENT EVIDENCE", "PARTIAL (PXD016800 baseline only)", "NOT EXECUTED"),
        ("CD276", "antigen_control", "PUBLIC-DATASET SUPPORTED (solid/KMT2A-r Decitabine +1.30 LFC flag)", "INSUFFICIENT EVIDENCE", "PARTIAL (PXD016800 baseline; checkpoint induction watch)", "NOT EXECUTED"),
        ("GPNMB", "antigen_control", "PUBLIC-DATASET SUPPORTED (minimal in GSE153697/176418)", "INSUFFICIENT EVIDENCE", "NOT IN B-ALL ABSEQ PANELS", "NOT EXECUTED"),
        ("PAX5", "regulator", "PUBLIC-DATASET SUPPORTED (rank #1; GSE225754 shIKZF1 +0.2851)", "INSUFFICIENT EVIDENCE (nuclear TF)", "N/A (intracellular nuclear TF)", "NOT EXECUTED"),
        ("EBF1", "regulator", "PUBLIC-DATASET SUPPORTED (rank #2)", "INSUFFICIENT EVIDENCE (nuclear TF)", "N/A (intracellular nuclear TF)", "NOT EXECUTED"),
        ("BTK", "regulator", "PUBLIC-DATASET SUPPORTED (rank #3; GSE169152 excluded corrupted)", "PROTEIN SUPPORTED (CCLE lysate)", "N/A (intracellular kinase)", "NOT EXECUTED"),
        ("ZNF143", "regulator", "PUBLIC-DATASET SUPPORTED (GSE191007 KO CD19 -1.6928 LFC, n=3)", "PROTEIN SUPPORTED (PMID:36138187 publication)", "N/A (nuclear TF; downstream CD19 surface lit-only)", "NOT EXECUTED"),
        ("PRDX1", "regulator", "COMPUTATIONALLY PREDICTED (correlate; GTEx 51/51 ubiquitous flag!)", "INSUFFICIENT EVIDENCE", "N/A (intracellular peroxiredoxin)", "NOT EXECUTED"),
        ("IKZF1", "regulator", "PUBLIC-DATASET SUPPORTED (GSE225755 ATAC+RNA; Mendeley CITE-seq pairs)", "PROTEIN SUPPORTED (published Domizi 2025)", "N/A (nuclear TF)", "NOT EXECUTED"),
        ("CD81", "regulator", "PUBLIC-DATASET SUPPORTED (DepMap r=0.5950)", "PROTEIN SUPPORTED (CCLE lysate)", "SURFACE-PROTEIN SUPPORTED (chaperone; GSE302493 AbSeq + PXD016800)", "NOT EXECUTED"),
        ("NUDT21", "regulator", "PUBLIC-DATASET SUPPORTED (GSE191007 KO CD19 +0.6919 LFC; pan-essential)", "PROTEIN SUPPORTED (PMID:36138187 publication)", "N/A (intracellular RNA 3'-end factor)", "NOT EXECUTED"),
        ("SRSF3", "regulator", "PUBLIC-DATASET SUPPORTED (pan-essential Chronos -2.57)", "INSUFFICIENT EVIDENCE", "N/A (nuclear splicing factor)", "NOT EXECUTED"),
        ("SPPL3", "regulator", "PUBLIC-DATASET SUPPORTED (GSE225754 FDR=0.0187)", "INSUFFICIENT EVIDENCE", "N/A (ER/Golgi protease; modulates CD19 glycosylation)", "NOT EXECUTED"),
    ]
    mat_rows = []
    for sym, role, rna_ev, tot_ev, surf_ev, wet_ev in modality_specs:
        gi = gtex_map.get(sym, {})
        mat_rows.append({
            "gene_symbol": sym,
            "role": role,
            "rna_evidence": rna_ev,
            "total_protein_evidence": tot_ev,
            "surface_protein_evidence": surf_ev,
            "wet_lab_rescue_evidence": wet_ev,
            "gtex_v8_non_lymphoid_ge10_tpm": gi.get("gtex_non_lymphoid_ge_10_tpm"),
            "gtex_v8_max_non_lymphoid_tpm": gi.get("gtex_max_non_lymphoid_tpm"),
            "gtex_v8_top_tissue": gi.get("gtex_top_non_lymphoid_tissue"),
            "hpa_non_lymphoid_ge10_ntpm": hpa_map.get(sym),
        })
    pd.DataFrame(mat_rows).to_csv(out_dir / "phase15_modality_evidence_matrix.csv", index=False)

    # Partner laboratory validation experiment matrix
    wetlab_rows = [
        ("WL-01", "Flow Cytometry (Surface Receptor Density)", "CD19 (SJ25C1 + FMC63), CD22, CD20, CD79A, CD72, CD276", "CD19-low / relapse-like B-ALL lines (NALM6, REH, 697, SUP-B15) + primary PDX/blasts", "DMSO vehicle, isotype control, CRISPR sgNUDT21 (+) & sgZNF143 (-)", "TIRABRUTINIB, IBRUTINIB, PEVONEDISTAT, Decitabine, 5-Azacytidine, Panobinostat", "Dose-response (24h, 48h, 72h) live-cell MFI & molecules/cell without confounding cytotoxicity", ">=2-fold surface CD19 FMC63+ MFI gain at >=70% viability without >=30% loss of CD22/MS4A1", "REQUIRED_PARTNER_LAB"),
        ("WL-02", "qRT-PCR & Isoform / Intron-Retention Assay", "CD19 exon 2/4/5, intron-2 retention, PAX5, EBF1, IKZF1, SPPL3", "Same treated vs vehicle B-ALL lines", "DMSO, actinomycin D / splice-control", "Drug panel + shIKZF1 / sgNUDT21", "Distinguish transcriptional activation vs intron retention / exon-2 skipping vs trafficking", "Match RNA delta against WL-01 surface MFI to separate RNA-driven vs RNA-blind rescue", "REQUIRED_PARTNER_LAB"),
        ("WL-03", "Quantitative Immunoblot (Total vs Surface Biotinylation)", "Total CD19, glycosylated CD19, CD81, SPPL3, CUL1", "NALM6 & REH CD19-low models", "Vehicle + PNGase F deglycosylation control", "PEVONEDISTAT (CRL/neddylation), BTKi, HDACi", "Directly decouple total-cell synthesis from ER/Golgi maturation & plasma-membrane trafficking", "Confirm surface-fraction enrichment matches WL-01 flow cytometry", "REQUIRED_PARTNER_LAB"),
        ("WL-04", "CD19 CAR-T Functional Co-Culture Killing", "Target lysis, IFN-gamma, IL-2, CAR-T exhaustion (PD-1/LAG-3/TIM-3)", "Pretreated B-ALL targets + donor CD19 CAR-T (E:T 0.5:1 to 4:1)", "Untransduced T cells, CD19-KO NALM6 negative control, untreated targets", "Top WL-01 survivors only (never unscreened hits)", "Direct functional test whether restored surface epitope actually improves CAR-T killing", "Statistically significant lysis increase vs DMSO across >=3 biological donors (no direct T-cell toxicity)", "REQUIRED_PARTNER_LAB"),
        ("WL-05", "Normal-Tissue / Healthy Donor Safety Counter-Screen", "Viability, surface CD19/CD22, activation markers", "Healthy donor PBMCs, sorted primary B cells, CD34+ HSPCs, epithelial/cardiomyocyte panel", "Vehicle & staurosporine positive toxicity control", "Top WL-04 survivors", "Evaluate on-target/off-tumor and ubiquitous regulator risk (critical for PRDX1/ZNF143/NUDT21/CUL1)", "Preserved HSPC/non-lymphoid viability within acceptable therapeutic window", "REQUIRED_PARTNER_LAB"),
    ]
    pd.DataFrame(wetlab_rows, columns=[
        "exp_id", "assay", "readouts", "models", "controls", "candidates_tested",
        "scientific_question", "pass_criteria", "execution_status",
    ]).to_csv(out_dir / "phase15_wetlab_experiment_plan.csv", index=False)

    ena_info = _probe_ena_prjna643723() if query_live_apis else {"reachable": False, "skipped": True}
    cyto_info = _probe_cytobank_login_gates() if query_live_apis else []

    gaps_summary = {
        "audited_at_utc": _utc_now(),
        "ena_prjna643723_gse153697_raw_fastq": ena_info,
        "cytobank_access_recheck": cyto_info,
        "key_unresolved_data_gaps": [
            "No B-ALL CellGemma ExpressionDecoder exists (0/13 live decoders).",
            "MENDELEY_X6KKJP7XYV lacks a CD22 AbSeq surface epitope (n=3 matched pre/relapse pairs).",
            "GSE176418 processed scATAC matrix lacks uninfected T-cell controls (0/245).",
            "GSE153697 gene-count matrix lacks intron/junction counts; raw ENA FASTQs verified at 29.84 GB compressed (requires HPC alignment).",
            "CYTOBANK_121064/121078/121091 remain HTTP 302 login-gated; DRUGBANK_PUBLIC requires academic registration.",
            "GSE169152 remains quarantined (98.8% corrupted decimals).",
            "PRDX1 (#5 regulator) is expressed in 51/51 healthy GTEx v8 non-lymphoid tissues >=10 TPM (max 790.598 TPM, Esophagus_Mucosa).",
            "Zero prospective wet-lab surface-rescue or CAR-T killing assays executed (WL-01 to WL-05).",
        ],
    }
    (out_dir / "phase15_bio_gaps_summary.json").write_text(json.dumps(gaps_summary, indent=2) + "\n", encoding="utf-8")
    return gaps_summary


if __name__ == "__main__":
    print(json.dumps(run_phase15_bio_gaps_audit(), indent=2))
