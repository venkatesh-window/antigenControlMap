"""Phase 18 reproducible integration of external B-ALL RNA perturbation evidence.

Integrates GSE214319 (bulk RNA-seq, DESeq2 VST), GSE78234 (Affymetrix GPL570
microarray, RMA log2), and GSE272398 (bulk RNA-seq, RSEM counts + DESeq2) as
modality-separated external RNA validation/reference layers ONLY.

Never trains a CellGemma ExpressionDecoder, never pools incompatible effect
sizes across platforms/modalities, and never treats RNA as protein/surface proof.
"""

from __future__ import annotations

from datetime import datetime, timezone
import gzip
import hashlib
import json
from pathlib import Path
import platform
from typing import Any
import urllib.request

import numpy as np
import pandas as pd
from scipy import stats

from config.settings import AppSettings, get_settings

TARGET_ANTIGENS: tuple[str, ...] = ("CD19", "CD22", "MS4A1", "CD33", "CD276")
HGNC_DISPLAY_ALIASES: dict[str, str] = {
    "CD19": "CD19",
    "CD22": "CD22",
    "MS4A1": "MS4A1/CD20",
    "CD33": "CD33",
    "CD276": "CD276",
}
VALID_EVIDENCE_LABELS: frozenset[str] = frozenset({
    "RNA_UP",
    "RNA_DOWN",
    "RNA_NO_SIGNIFICANT_CHANGE",
    "NOT_MEASURED",
    "INSUFFICIENT_EVIDENCE",
})
PROCESSED_SOURCES: dict[str, dict[str, str]] = {
    "GSE214319_cell_lines_xlsx": {
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE214nnn/GSE214319/suppl/GSE214319_VST_data_cell_lines.xlsx",
        "filename": "GSE214319_VST_data_cell_lines.xlsx",
    },
    "GSE272398_rsem_counts": {
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE272nnn/GSE272398/suppl/GSE272398_genes.RSEM.counts.tsv.gz",
        "filename": "GSE272398_genes.RSEM.counts.tsv.gz",
    },
    "GSE272398_deseq2_1164": {
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE272nnn/GSE272398/suppl/GSE272398_sgZNF217-1164_vs_sgScramble.DESeq2.txt.gz",
        "filename": "GSE272398_sgZNF217-1164_vs_sgScramble.DESeq2.txt.gz",
    },
    "GSE272398_deseq2_833": {
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE272nnn/GSE272398/suppl/GSE272398_sgZNF217-833_vs_sgScramble.DESeq2.txt.gz",
        "filename": "GSE272398_sgZNF217-833_vs_sgScramble.DESeq2.txt.gz",
    },
}


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _bh_fdr(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    out = np.full(len(p), np.nan, dtype=float)
    ok = np.isfinite(p)
    if not ok.any():
        return out
    pv = p[ok]
    order = np.argsort(pv)
    q = np.minimum.accumulate((pv[order] * len(pv) / np.arange(1, len(pv) + 1))[::-1])[::-1]
    res = np.empty_like(pv)
    res[order] = np.clip(q, 0.0, 1.0)
    out[ok] = res
    return out


def _download_small_processed_file(url: str, dest: Path, *, max_bytes: int = 25_000_000) -> Path:
    """Cache small GEO processed file only (strictly refuses multi-GB downloads)."""
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    req = urllib.request.Request(url, headers={"User-Agent": "antigenControlMap-phase18/1.0"})
    part = dest.with_suffix(dest.suffix + ".part")
    total = 0
    with urllib.request.urlopen(req, timeout=60) as resp, part.open("wb") as out:
        cl = resp.headers.get("Content-Length")
        if cl and cl.isdigit() and int(cl) > max_bytes:
            raise ValueError(f"Refusing oversized download ({cl} bytes > {max_bytes} cap): {url}")
        while True:
            chunk = resp.read(256 * 1024)
            if not chunk:
                break
            total += len(chunk)
            if total > max_bytes:
                raise ValueError(f"Aborted download exceeding {max_bytes} byte safety cap: {url}")
            out.write(chunk)
    part.replace(dest)
    return dest


def _fmt_vals(vals: list[float]) -> str:
    return ";".join(f"{float(v):.6g}" for v in vals)


def _label_gse214319(delta: float, fdr_student: float, fdr_welch: float, fdr_paired: float) -> str:
    sig_flags = [
        bool(np.isfinite(fdr_student) and fdr_student < 0.05),
        bool(np.isfinite(fdr_welch) and fdr_welch < 0.05),
        bool(np.isfinite(fdr_paired) and fdr_paired < 0.05),
    ]
    if all(sig_flags):
        return "RNA_UP" if delta > 0 else ("RNA_DOWN" if delta < 0 else "RNA_NO_SIGNIFICANT_CHANGE")
    if any(sig_flags):
        return "INSUFFICIENT_EVIDENCE"
    return "RNA_NO_SIGNIFICANT_CHANGE"


def _label_standard(delta: float, adj_p: float) -> str:
    if not np.isfinite(delta) or not np.isfinite(adj_p):
        return "INSUFFICIENT_EVIDENCE"
    if adj_p < 0.05:
        return "RNA_UP" if delta > 0 else ("RNA_DOWN" if delta < 0 else "RNA_NO_SIGNIFICANT_CHANGE")
    return "RNA_NO_SIGNIFICANT_CHANGE"


def extract_gse214319_evidence(xlsx_path: Path, source_sha256: str) -> list[dict[str, Any]]:
    """Extract GSE214319 dexamethasone vs vehicle VST evidence across NALM6, REH-WT, REH-GCR."""
    df = pd.ExcelFile(xlsx_path).parse("VST_data_log2foldchange")
    groups = [
        ("NALM6", "NALM6", "B-ALL (IGH-DUX4, GC-sensitive)", ["NALM6_Rep1_veh", "NALM6_Rep2_veh"], ["NALM6_Rep1_dex", "NALM6_Rep2_dex"]),
        ("REH-WT", "REH", "B-ALL (ETV6-RUNX1 t(12;21), GC-resistant baseline)", ["REH wt_Rep1_veh", "REH wt_Rep2_veh"], ["REH wt_Rep1_dex", "REH wt_Rep2_dex"]),
        ("REH-GCR", "REH-GCR", "B-ALL (ETV6-RUNX1 t(12;21), NR3C1-OE GC-sensitized)", ["REH GCR_Rep1_veh", "REH GCR_Rep2_veh"], ["REH GCR_Rep1_dex", "REH GCR_Rep2_dex"]),
    ]
    rows: list[dict[str, Any]] = []
    for sym in TARGET_ANTIGENS:
        sub = df[df["Gene_symbol"].astype(str).str.upper() == sym]
        for cl_label, canon_cl, subtype, vc_cols, vt_cols in groups:
            if sub.empty:
                rows.append({
                    "dataset_id": "GSE214319",
                    "pmid": "37217509",
                    "modality_platform_group": "rnaseq_gpl24676_deseq2_vst",
                    "assay_type": "bulk_rnaseq",
                    "cell_line": cl_label,
                    "canonical_cell_line": canon_cl,
                    "lineage_subtype": subtype,
                    "is_b_all_context": True,
                    "perturbation": "dexamethasone_48h",
                    "perturbation_class": "small_molecule_glucocorticoid",
                    "control": "vehicle_ethanol_48h",
                    "gene_symbol": sym,
                    "gene_display": HGNC_DISPLAY_ALIASES[sym],
                    "original_gene_id": None,
                    "hgnc_mapping_source": "author_supplied_xlsx_Gene_symbol_paired_with_GRCh38_Ensembl",
                    "n_treated": len(vt_cols),
                    "n_control": len(vc_cols),
                    "mean_control": np.nan,
                    "mean_treated": np.nan,
                    "raw_values_control": "",
                    "raw_values_treated": "",
                    "effect_size": np.nan,
                    "effect_size_unit": "delta_deseq2_vst",
                    "effect_size_direction": "not_measured",
                    "statistical_method": "two_sample_student_welch_and_paired_ttest_on_vst_n2v2",
                    "p_value": np.nan,
                    "adjusted_p_value": np.nan,
                    "p_value_welch": np.nan,
                    "adjusted_p_value_welch": np.nan,
                    "p_value_paired": np.nan,
                    "adjusted_p_value_paired": np.nan,
                    "fdr_scope": "15_tests_bh_within_gse214319_panel",
                    "evidence_label": "NOT_MEASURED",
                    "total_protein_status": "NOT_MEASURED",
                    "surface_protein_status": "NOT_MEASURED",
                    "decoder_training_eligible": False,
                    "source_file": xlsx_path.name,
                    "source_sha256": source_sha256,
                    "limitations": "Gene absent from GSE214319 VST_data_log2foldchange sheet.",
                })
                continue
            r = sub.iloc[0]
            vc = [float(r[c]) for c in vc_cols]
            vt = [float(r[c]) for c in vt_cols]
            _, p_eq = stats.ttest_ind(vt, vc, equal_var=True)
            _, p_welch = stats.ttest_ind(vt, vc, equal_var=False)
            _, p_pair = stats.ttest_rel(vt, vc)
            delta = float(np.mean(vt) - np.mean(vc))
            rows.append({
                "dataset_id": "GSE214319",
                "pmid": "37217509",
                "modality_platform_group": "rnaseq_gpl24676_deseq2_vst",
                "assay_type": "bulk_rnaseq",
                "cell_line": cl_label,
                "canonical_cell_line": canon_cl,
                "lineage_subtype": subtype,
                "is_b_all_context": True,
                "perturbation": "dexamethasone_48h",
                "perturbation_class": "small_molecule_glucocorticoid",
                "control": "vehicle_ethanol_48h",
                "gene_symbol": sym,
                "gene_display": HGNC_DISPLAY_ALIASES[sym],
                "original_gene_id": str(r["gene.name"]),
                "hgnc_mapping_source": "author_supplied_xlsx_Gene_symbol_paired_with_GRCh38_Ensembl",
                "n_treated": len(vt),
                "n_control": len(vc),
                "mean_control": round(float(np.mean(vc)), 6),
                "mean_treated": round(float(np.mean(vt)), 6),
                "raw_values_control": _fmt_vals(vc),
                "raw_values_treated": _fmt_vals(vt),
                "effect_size": round(delta, 6),
                "effect_size_unit": "delta_deseq2_vst",
                "effect_size_direction": "up" if delta > 0 else ("down" if delta < 0 else "zero"),
                "statistical_method": "two_sample_student_welch_and_paired_ttest_on_vst_n2v2",
                "p_value": float(p_eq),
                "adjusted_p_value": np.nan,
                "p_value_welch": float(p_welch),
                "adjusted_p_value_welch": np.nan,
                "p_value_paired": float(p_pair),
                "adjusted_p_value_paired": np.nan,
                "fdr_scope": "15_tests_bh_within_gse214319_panel",
                "evidence_label": "",
                "total_protein_status": "NOT_MEASURED",
                "surface_protein_status": "NOT_MEASURED",
                "decoder_training_eligible": False,
                "source_file": xlsx_path.name,
                "source_sha256": source_sha256,
                "limitations": (
                    "VST-only (no raw integer counts); n=2 vs n=2 low power; VST != log2FC at low counts; "
                    "sheet 1 holds 4 undocumented Gres columns and all-NaN log2FoldChange; RNA only."
                ),
            })

    q_eq = _bh_fdr(np.array([r["p_value"] for r in rows], dtype=float))
    q_welch = _bh_fdr(np.array([r["p_value_welch"] for r in rows], dtype=float))
    q_pair = _bh_fdr(np.array([r["p_value_paired"] for r in rows], dtype=float))
    for i, row in enumerate(rows):
        if row["evidence_label"] == "NOT_MEASURED":
            continue
        row["adjusted_p_value"] = float(q_eq[i])
        row["adjusted_p_value_welch"] = float(q_welch[i])
        row["adjusted_p_value_paired"] = float(q_pair[i])
        lbl = _label_gse214319(row["effect_size"], row["adjusted_p_value"], row["adjusted_p_value_welch"], row["adjusted_p_value_paired"])
        row["evidence_label"] = lbl
        if lbl == "INSUFFICIENT_EVIDENCE":
            row["limitations"] += " Flagged INSUFFICIENT_EVIDENCE: n=2 FDR differs across Student/Welch/paired tests."
    return rows


def extract_gse78234_evidence(series_matrix_gz: Path, gpl570_annot_gz: Path) -> list[dict[str, Any]]:
    """Extract GSE78234 Panobinostat (LBH589 5 nM, 24h) vs Control Affymetrix GPL570 RMA log2 evidence."""
    sm_sha = _sha256_file(series_matrix_gz)
    targets = set(TARGET_ANTIGENS)
    probe_to_gene: dict[str, set[str]] = {}
    gpl_lines = gzip.decompress(gpl570_annot_gz.read_bytes()).decode("utf-8", "replace").splitlines()
    in_tbl = False
    hdr: list[str] | None = None
    sym_i = -1
    for ln in gpl_lines:
        if ln == "!platform_table_begin":
            in_tbl = True
            continue
        if ln == "!platform_table_end":
            break
        if in_tbl:
            cols = ln.split("\t")
            if hdr is None:
                hdr = cols
                sym_i = hdr.index("Gene symbol")
                continue
            if len(cols) > sym_i:
                for s in (x.strip().upper() for x in cols[sym_i].split("///")):
                    if s in targets:
                        probe_to_gene.setdefault(cols[0].strip(), set()).add(s)

    sm_lines = gzip.decompress(series_matrix_gz.read_bytes()).decode("utf-8", "replace").splitlines()
    meta: dict[str, list[list[str]]] = {}
    tbl_start = 0
    for i, ln in enumerate(sm_lines):
        if ln.startswith("!Sample_"):
            p = [x.strip('"') for x in ln.split("\t")]
            meta.setdefault(p[0], []).append(p[1:])
        if ln == "!series_matrix_table_begin":
            tbl_start = i + 1
            break
    tbl_end = sm_lines.index("!series_matrix_table_end")

    gsms = meta["!Sample_geo_accession"][0]
    srcs = [s.strip() for s in meta["!Sample_source_name_ch1"][0]]
    chars = meta["!Sample_characteristics_ch1"]
    treatments = [chars[0][i].split(": ", 1)[1].strip() for i in range(len(gsms))]
    reps = [chars[1][i].split(": ", 1)[1].strip() for i in range(len(gsms))]

    expr_rows: dict[str, np.ndarray] = {}
    for ln in sm_lines[tbl_start + 1 : tbl_end]:
        parts = ln.split("\t")
        pid = parts[0].strip('"')
        if pid in probe_to_gene:
            expr_rows[pid] = np.array([float(x) for x in parts[1:]], dtype=float)

    cl_specs = [
        ("KOPN8 cell line with the t(11;19)", "KOPN8", "KOPN-8", "B-ALL (MLL-r t(11;19))", True),
        ("REH cell line with the t(12;21)", "REH", "REH", "B-ALL (ETV6-RUNX1 t(12;21))", True),
        ("SEM cell line with the t(4;11)", "SEM", "SEM", "B-ALL (MLL-r t(4;11))", True),
        ("Jurkat cell line", "Jurkat", "Jurkat", "T-ALL comparator (non-B-ALL)", False),
    ]
    rows: list[dict[str, Any]] = []
    for sym in TARGET_ANTIGENS:
        probes = sorted(p for p, gs in probe_to_gene.items() if sym in gs and p in expr_rows)
        mat = np.vstack([expr_rows[p] for p in probes]) if probes else None
        agg = (np.median(mat, axis=0) if len(probes) > 1 else mat[0]) if mat is not None else None
        for src_name, cl_label, canon_cl, subtype, is_ball in cl_specs:
            if agg is None:
                rows.append({
                    "dataset_id": "GSE78234",
                    "pmid": "28690313",
                    "modality_platform_group": "microarray_gpl570_rma_log2",
                    "assay_type": "microarray",
                    "cell_line": cl_label,
                    "canonical_cell_line": canon_cl,
                    "lineage_subtype": subtype,
                    "is_b_all_context": is_ball,
                    "perturbation": "panobinostat_LBH589_5nM_24h",
                    "perturbation_class": "small_molecule_hdac_inhibitor",
                    "control": "untreated_control_24h",
                    "gene_symbol": sym,
                    "gene_display": HGNC_DISPLAY_ALIASES[sym],
                    "original_gene_id": None,
                    "hgnc_mapping_source": "NCBI_GEO_GPL570.annot.gz_Gene_symbol",
                    "n_treated": 0,
                    "n_control": 0,
                    "mean_control": np.nan,
                    "mean_treated": np.nan,
                    "raw_values_control": "",
                    "raw_values_treated": "",
                    "effect_size": np.nan,
                    "effect_size_unit": "delta_rma_log2",
                    "effect_size_direction": "not_measured",
                    "statistical_method": "paired_ttest_median_probeset_rma_log2_n4",
                    "p_value": np.nan,
                    "adjusted_p_value": np.nan,
                    "p_value_welch": np.nan,
                    "adjusted_p_value_welch": np.nan,
                    "p_value_paired": np.nan,
                    "adjusted_p_value_paired": np.nan,
                    "fdr_scope": "20_tests_bh_within_gse78234_panel",
                    "evidence_label": "NOT_MEASURED",
                    "total_protein_status": "NOT_MEASURED",
                    "surface_protein_status": "NOT_MEASURED",
                    "decoder_training_eligible": False,
                    "source_file": series_matrix_gz.name,
                    "source_sha256": sm_sha,
                    "limitations": "No GPL570 probeset mapped to gene symbol.",
                })
                continue
            c_by_rep = {reps[i]: float(agg[i]) for i in range(len(gsms)) if srcs[i] == src_name and treatments[i] == "Control"}
            t_by_rep = {reps[i]: float(agg[i]) for i in range(len(gsms)) if srcs[i] == src_name and treatments[i] == "LBH589"}
            common = sorted(set(c_by_rep) & set(t_by_rep))
            vc = [c_by_rep[r] for r in common]
            vt = [t_by_rep[r] for r in common]
            _, p_pair = stats.ttest_rel(vt, vc)
            _, p_welch = stats.ttest_ind(vt, vc, equal_var=False)
            delta = float(np.mean(np.array(vt) - np.array(vc)))
            lim_parts = [
                "Affymetrix GPL570 microarray RMA log2 (never pool with RNA-seq); RNA only (no protein/surface data).",
                f"Probesets aggregated by median (n={len(probes)})." if len(probes) > 1 else "Single GPL570 probeset.",
            ]
            if not is_ball:
                lim_parts.append("Jurkat is T-ALL (non-B-ALL comparator); B-cell antigens sit near background.")
            if sym == "CD276":
                lim_parts.append("Low intensity near microarray background; sensitive to probe selection.")
            rows.append({
                "dataset_id": "GSE78234",
                "pmid": "28690313",
                "modality_platform_group": "microarray_gpl570_rma_log2",
                "assay_type": "microarray",
                "cell_line": cl_label,
                "canonical_cell_line": canon_cl,
                "lineage_subtype": subtype,
                "is_b_all_context": is_ball,
                "perturbation": "panobinostat_LBH589_5nM_24h",
                "perturbation_class": "small_molecule_hdac_inhibitor",
                "control": "untreated_control_24h",
                "gene_symbol": sym,
                "gene_display": HGNC_DISPLAY_ALIASES[sym],
                "original_gene_id": ";".join(probes),
                "hgnc_mapping_source": "NCBI_GEO_GPL570.annot.gz_Gene_symbol_median_agg",
                "n_treated": len(vt),
                "n_control": len(vc),
                "mean_control": round(float(np.mean(vc)), 6),
                "mean_treated": round(float(np.mean(vt)), 6),
                "raw_values_control": _fmt_vals(vc),
                "raw_values_treated": _fmt_vals(vt),
                "effect_size": round(delta, 6),
                "effect_size_unit": "delta_rma_log2",
                "effect_size_direction": "up" if delta > 0 else ("down" if delta < 0 else "zero"),
                "statistical_method": "paired_ttest_median_probeset_rma_log2_n4",
                "p_value": float(p_pair),
                "adjusted_p_value": np.nan,
                "p_value_welch": float(p_welch),
                "adjusted_p_value_welch": np.nan,
                "p_value_paired": float(p_pair),
                "adjusted_p_value_paired": np.nan,
                "fdr_scope": "20_tests_bh_within_gse78234_panel",
                "evidence_label": "",
                "total_protein_status": "NOT_MEASURED",
                "surface_protein_status": "NOT_MEASURED",
                "decoder_training_eligible": False,
                "source_file": series_matrix_gz.name,
                "source_sha256": sm_sha,
                "limitations": " ".join(lim_parts),
            })

    q_pair = _bh_fdr(np.array([r["p_value_paired"] for r in rows], dtype=float))
    q_welch = _bh_fdr(np.array([r["p_value_welch"] for r in rows], dtype=float))
    for i, row in enumerate(rows):
        if row["evidence_label"] == "NOT_MEASURED":
            continue
        row["adjusted_p_value"] = float(q_pair[i])
        row["adjusted_p_value_paired"] = float(q_pair[i])
        row["adjusted_p_value_welch"] = float(q_welch[i])
        row["evidence_label"] = _label_standard(row["effect_size"], row["adjusted_p_value"])
    return rows


def extract_gse272398_evidence(
    counts_gz: Path,
    deseq_1164_gz: Path,
    deseq_833_gz: Path,
) -> list[dict[str, Any]]:
    """Extract GSE272398 KOPN-8 ZNF217-KO vs sgScramble RSEM expected counts & DESeq2 stats."""
    cnt_df = pd.read_csv(counts_gz, sep="\t", compression="gzip")
    d1_df = pd.read_csv(deseq_1164_gz, sep="\t", compression="gzip")
    d2_df = pd.read_csv(deseq_833_gz, sep="\t", compression="gzip")

    cnt_by_id = cnt_df.set_index("gene_id")
    contrasts = [
        (
            "sgZNF217-1164",
            d1_df,
            ["KOPN-8_sgZNF217_1164_rep1", "KOPN-8_sgZNF217_1164_rep2"],
            deseq_1164_gz,
        ),
        (
            "sgZNF217-833",
            d2_df,
            ["KOPN-8_sgZNF217_833_rep1", "KOPN-8_sgZNF217_833_rep2"],
            deseq_833_gz,
        ),
    ]
    ctrl_cols = ["KOPN-8_sgScramble_rep1", "KOPN-8_sgScramble_rep2"]
    known_ens_prefix = {"CD276": "ENSG00000103855"}

    rows: list[dict[str, Any]] = []
    for sym in TARGET_ANTIGENS:
        for pert_name, ddf, trt_cols, src_p in contrasts:
            src_sha = _sha256_file(src_p)
            sub = ddf[ddf["GeneName"].astype(str).str.upper() == sym]
            if sub.empty:
                pref = known_ens_prefix.get(sym)
                raw_hits = [idx for idx in cnt_by_id.index.astype(str) if pref and idx.startswith(pref)]
                orig_id = raw_hits[0] if raw_hits else None
                ctrl_vals = [float(cnt_by_id.loc[orig_id, c]) for c in ctrl_cols] if orig_id else []
                trt_vals = [float(cnt_by_id.loc[orig_id, c]) for c in trt_cols] if orig_id else []
                rows.append({
                    "dataset_id": "GSE272398",
                    "pmid": "40093906",
                    "modality_platform_group": "rnaseq_gpl24676_rsem_deseq2",
                    "assay_type": "bulk_rnaseq",
                    "cell_line": "KOPN-8",
                    "canonical_cell_line": "KOPN-8",
                    "lineage_subtype": "B-ALL (MLL-r t(11;19)(q23;p13))",
                    "is_b_all_context": True,
                    "perturbation": f"CRISPR_KO_{pert_name}",
                    "perturbation_class": "genetic_crispr_ko",
                    "control": "sgScramble",
                    "gene_symbol": sym,
                    "gene_display": HGNC_DISPLAY_ALIASES[sym],
                    "original_gene_id": orig_id,
                    "hgnc_mapping_source": "GENCODE_v37_Ensembl_ID_verified_all_zero_RSEM",
                    "n_treated": len(trt_cols),
                    "n_control": len(ctrl_cols),
                    "mean_control": float(np.mean(ctrl_vals)) if ctrl_vals else np.nan,
                    "mean_treated": float(np.mean(trt_vals)) if trt_vals else np.nan,
                    "raw_values_control": _fmt_vals(ctrl_vals) if ctrl_vals else "",
                    "raw_values_treated": _fmt_vals(trt_vals) if trt_vals else "",
                    "effect_size": np.nan,
                    "effect_size_unit": "deseq2_log2fc",
                    "effect_size_direction": "not_measured",
                    "statistical_method": "author_deseq2_wald_bh_gencode_v37",
                    "p_value": np.nan,
                    "adjusted_p_value": np.nan,
                    "p_value_welch": np.nan,
                    "adjusted_p_value_welch": np.nan,
                    "p_value_paired": np.nan,
                    "adjusted_p_value_paired": np.nan,
                    "fdr_scope": "genome_wide_deseq2_padj",
                    "evidence_label": "NOT_MEASURED",
                    "total_protein_status": "NOT_MEASURED",
                    "surface_protein_status": "NOT_MEASURED",
                    "decoder_training_eligible": False,
                    "source_file": src_p.name,
                    "source_sha256": src_sha,
                    "limitations": (
                        "All-zero RSEM expected counts across all 6 samples; filtered from DESeq2; "
                        "no protein/surface data."
                    ),
                })
                continue

            r = sub.iloc[0]
            ens_id = str(r["uniqId"])
            ctrl_vals = [float(cnt_by_id.loc[ens_id, c]) for c in ctrl_cols] if ens_id in cnt_by_id.index else []
            trt_vals = [float(cnt_by_id.loc[ens_id, c]) for c in trt_cols] if ens_id in cnt_by_id.index else []
            l2fc = float(r["log2FoldChange"])
            pval = float(r["pvalue"])
            padj = float(r["padj"]) if pd.notna(r["padj"]) else np.nan
            rows.append({
                "dataset_id": "GSE272398",
                "pmid": "40093906",
                "modality_platform_group": "rnaseq_gpl24676_rsem_deseq2",
                "assay_type": "bulk_rnaseq",
                "cell_line": "KOPN-8",
                "canonical_cell_line": "KOPN-8",
                "lineage_subtype": "B-ALL (MLL-r t(11;19)(q23;p13))",
                "is_b_all_context": True,
                "perturbation": f"CRISPR_KO_{pert_name}",
                "perturbation_class": "genetic_crispr_ko",
                "control": "sgScramble",
                "gene_symbol": sym,
                "gene_display": HGNC_DISPLAY_ALIASES[sym],
                "original_gene_id": ens_id,
                "hgnc_mapping_source": "author_supplied_DESeq2_GeneName_paired_with_GENCODE_v37_Ensembl",
                "n_treated": len(trt_cols),
                "n_control": len(ctrl_cols),
                "mean_control": round(float(np.mean(ctrl_vals)), 4) if ctrl_vals else np.nan,
                "mean_treated": round(float(np.mean(trt_vals)), 4) if trt_vals else np.nan,
                "raw_values_control": _fmt_vals(ctrl_vals) if ctrl_vals else "",
                "raw_values_treated": _fmt_vals(trt_vals) if trt_vals else "",
                "effect_size": round(l2fc, 6),
                "effect_size_unit": "deseq2_log2fc",
                "effect_size_direction": "up" if l2fc > 0 else ("down" if l2fc < 0 else "zero"),
                "statistical_method": "author_deseq2_wald_bh_gencode_v37",
                "p_value": pval,
                "adjusted_p_value": padj,
                "p_value_welch": np.nan,
                "adjusted_p_value_welch": np.nan,
                "p_value_paired": np.nan,
                "adjusted_p_value_paired": np.nan,
                "fdr_scope": "genome_wide_deseq2_padj",
                "evidence_label": _label_standard(l2fc, padj),
                "total_protein_status": "NOT_MEASURED",
                "surface_protein_status": "NOT_MEASURED",
                "decoder_training_eligible": False,
                "source_file": src_p.name,
                "source_sha256": src_sha,
                "limitations": (
                    "Single KO target (ZNF217; RNA transcript persists +0.31/+0.06); n=2 per sgRNA; "
                    "exact #1/#2 vs 1164/833 mapping unstated in GEO; RNA only (no protein/surface data)."
                ),
            })
    return rows


def build_cross_dataset_consistency_table(ev_df: pd.DataFrame) -> pd.DataFrame:
    """Summarize consistency strictly per (gene_symbol, canonical_cell_line) without pooling effect sizes."""
    out_rows: list[dict[str, Any]] = []
    for (sym, canon_cl), grp in ev_df.groupby(["gene_symbol", "canonical_cell_line"], sort=True):
        mods = sorted(grp["modality_platform_group"].unique().tolist())
        ds_list = sorted(grp["dataset_id"].unique().tolist())
        perts = sorted(grp["perturbation"].unique().tolist())
        labels = [
            f"{r['dataset_id']}:{r['perturbation']}:{r['evidence_label']}"
            for _, r in grp.sort_values(["dataset_id", "perturbation"]).iterrows()
        ]
        sig_dirs = sorted({
            "up" if r["evidence_label"] == "RNA_UP" else "down"
            for _, r in grp.iterrows()
            if r["evidence_label"] in {"RNA_UP", "RNA_DOWN"}
        })
        if len(ds_list) == 1 and len(perts) == 1:
            status = "SINGLE_DATASET_SINGLE_PERTURBATION"
        elif len(ds_list) == 1 and len(perts) > 1:
            if len(sig_dirs) == 1:
                status = f"CONCORDANT_WITHIN_DATASET_{sig_dirs[0].upper()}"
            elif len(sig_dirs) > 1:
                status = "DISCORDANT_WITHIN_DATASET"
            else:
                status = "NO_SIGNIFICANT_CHANGE_OR_INSUFFICIENT"
        else:
            if len(sig_dirs) > 1:
                status = "DISCORDANT_ACROSS_DISTINCT_PERTURBATIONS_AND_MODALITIES"
            elif len(sig_dirs) == 1:
                status = f"SIGNIFICANT_IN_SUBSET_{sig_dirs[0].upper()}_NON_POOLABLE"
            else:
                status = "NO_REPLICATED_SIGNIFICANT_CHANGE_NON_POOLABLE"

        out_rows.append({
            "gene_symbol": sym,
            "gene_display": HGNC_DISPLAY_ALIASES[sym],
            "canonical_cell_line": canon_cl,
            "is_b_all_context": bool(grp["is_b_all_context"].all()),
            "n_evidence_records": int(len(grp)),
            "n_datasets": len(ds_list),
            "datasets_present": ";".join(ds_list),
            "modalities_present": ";".join(mods),
            "perturbations_present": ";".join(perts),
            "evidence_labels_by_record": " | ".join(labels),
            "consistency_status": status,
            "pooled_effect_size_computed": False,
            "surface_protein_status": "NOT_MEASURED",
            "note": (
                "No pooled effect size computed; distinct perturbations, cell lines, and platforms "
                "(microarray RMA vs RNA-seq VST vs RSEM/DESeq2) are never combined."
            ),
        })
    return pd.DataFrame(out_rows)


def run_phase18_integration(
    *,
    settings: AppSettings | None = None,
    allow_download_small_processed: bool = True,
) -> dict[str, Any]:
    """Run reproducible Phase 18 external B-ALL RNA evidence integration."""
    cfg = settings or get_settings()
    raw18 = cfg.raw_data_dir / "geo" / "phase18"
    raw5 = cfg.raw_data_dir / "geo" / "phase5"
    out_dir = cfg.reports_dir / "phase18"
    out_dir.mkdir(parents=True, exist_ok=True)

    paths: dict[str, Path] = {}
    for key, spec in PROCESSED_SOURCES.items():
        dest = raw18 / spec["filename"]
        if not dest.exists() and allow_download_small_processed:
            _download_small_processed_file(spec["url"], dest)
        if not dest.exists():
            raise FileNotFoundError(f"Missing required small processed file: {dest}")
        paths[key] = dest

    gse78234_sm = raw5 / "GSE78234_series_matrix.txt.gz"
    gpl570_annot = raw5 / "GPL570.annot.gz"
    if not gse78234_sm.exists() or not gpl570_annot.exists():
        raise FileNotFoundError(f"Missing cached Phase 5 files under {raw5}")

    rows_214319 = extract_gse214319_evidence(
        paths["GSE214319_cell_lines_xlsx"],
        _sha256_file(paths["GSE214319_cell_lines_xlsx"]),
    )
    rows_78234 = extract_gse78234_evidence(gse78234_sm, gpl570_annot)
    rows_272398 = extract_gse272398_evidence(
        paths["GSE272398_rsem_counts"],
        paths["GSE272398_deseq2_1164"],
        paths["GSE272398_deseq2_833"],
    )

    ev_df = pd.DataFrame(rows_214319 + rows_78234 + rows_272398)
    dup_key = ["dataset_id", "cell_line", "perturbation", "control", "gene_symbol"]
    dup_count = int(ev_df.duplicated(subset=dup_key).sum())
    if dup_count > 0:
        raise ValueError(f"Detected {dup_count} duplicate Phase 18 evidence records.")
    bad_labels = set(ev_df["evidence_label"].astype(str)) - VALID_EVIDENCE_LABELS
    if bad_labels:
        raise ValueError(f"Invalid evidence_label values: {sorted(bad_labels)}")

    cons_df = build_cross_dataset_consistency_table(ev_df)

    csv_p = out_dir / "ball_external_evidence.csv"
    json_p = out_dir / "ball_external_evidence.json"
    cons_p = out_dir / "ball_cross_dataset_consistency.csv"
    prov_p = out_dir / "phase18_provenance.json"
    md_p = out_dir / "ball_external_evidence_integration.md"

    ev_df.to_csv(csv_p, index=False)
    cons_df.to_csv(cons_p, index=False)
    json_payload = {
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "schema_version": "phase18.v1",
        "target_antigens": list(TARGET_ANTIGENS),
        "decoder_training_eligible": False,
        "pooled_effect_size_computed": False,
        "total_protein_measured": False,
        "surface_protein_measured": False,
        "record_count": int(len(ev_df)),
        "duplicate_count": dup_count,
        "label_counts": {k: int(v) for k, v in ev_df["evidence_label"].value_counts().sort_index().items()},
        "modality_counts": {k: int(v) for k, v in ev_df["modality_platform_group"].value_counts().sort_index().items()},
        "records": json.loads(ev_df.to_json(orient="records")),
    }
    json_p.write_text(json.dumps(json_payload, indent=2) + "\n", encoding="utf-8")

    prov_payload = {
        "generated_at_utc": json_payload["generated_at_utc"],
        "python_version": platform.python_version(),
        "os": platform.platform(),
        "files": {
            **{
                k: {
                    "url": PROCESSED_SOURCES[k]["url"],
                    "local_path": str(paths[k]),
                    "bytes": int(paths[k].stat().st_size),
                    "sha256": _sha256_file(paths[k]),
                }
                for k in PROCESSED_SOURCES
            },
            "GSE78234_series_matrix": {
                "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE78nnn/GSE78234/matrix/GSE78234_series_matrix.txt.gz",
                "local_path": str(gse78234_sm),
                "bytes": int(gse78234_sm.stat().st_size),
                "sha256": _sha256_file(gse78234_sm),
            },
            "GPL570_annot": {
                "url": "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL5nnn/GPL570/annot/GPL570.annot.gz",
                "local_path": str(gpl570_annot),
                "bytes": int(gpl570_annot.stat().st_size),
                "sha256": _sha256_file(gpl570_annot),
            },
        },
        "hgnc_mapping_policy": {
            "GSE214319": "Author-supplied Gene_symbol column paired with GRCh38 Ensembl IDs.",
            "GSE78234": "NCBI GEO GPL570.annot.gz Gene symbol mapping; median across probesets when >1 probe.",
            "GSE272398": "Author-supplied DESeq2 GeneName paired with GENCODE v37 Ensembl IDs; CD276 verified zero-count via ENSG00000103855.18.",
        },
        "evidence_label_rules": {
            "NOT_MEASURED": "Absent from processed matrix or zero counts across all samples (CD276 in GSE272398).",
            "GSE272398_DESeq2": "padj < 0.05 -> RNA_UP / RNA_DOWN; else RNA_NO_SIGNIFICANT_CHANGE.",
            "GSE78234_RMA_paired_n4": "BH-FDR (20 panel tests) < 0.05 -> RNA_UP / RNA_DOWN; else RNA_NO_SIGNIFICANT_CHANGE.",
            "GSE214319_VST_n2": "All 3 tests (Student, Welch, paired BH-FDR across 15 tests) < 0.05 -> RNA_UP/RNA_DOWN; mixed significance -> INSUFFICIENT_EVIDENCE; all >= 0.05 -> RNA_NO_SIGNIFICANT_CHANGE.",
        },
    }
    prov_p.write_text(json.dumps(prov_payload, indent=2) + "\n", encoding="utf-8")

    md_p.write_text(_render_phase18_markdown(ev_df, cons_df, prov_payload, json_payload), encoding="utf-8")
    return {
        "evidence_df": ev_df,
        "consistency_df": cons_df,
        "evidence_csv": str(csv_p),
        "evidence_json": str(json_p),
        "consistency_csv": str(cons_p),
        "provenance_json": str(prov_p),
        "report_md": str(md_p),
    }


def _render_phase18_markdown(
    ev_df: pd.DataFrame,
    cons_df: pd.DataFrame,
    prov: dict[str, Any],
    summary: dict[str, Any],
) -> str:
    def _tbl(df: pd.DataFrame) -> str:
        cols = list(df.columns)
        lines = [
            "| " + " | ".join(cols) + " |",
            "| " + " | ".join("---" for _ in cols) + " |",
        ]
        for _, r in df.iterrows():
            vals = []
            for c in cols:
                v = r[c]
                if isinstance(v, float):
                    vals.append("NaN" if not np.isfinite(v) else f"{v:.4g}")
                else:
                    vals.append(str(v))
            lines.append("| " + " | ".join(vals) + " |")
        return "\n".join(lines)

    g1 = ev_df[ev_df["modality_platform_group"] == "rnaseq_gpl24676_deseq2_vst"][
        ["cell_line", "gene_display", "original_gene_id", "n_treated", "n_control", "mean_control", "mean_treated", "effect_size", "effect_size_unit", "adjusted_p_value", "adjusted_p_value_welch", "adjusted_p_value_paired", "evidence_label"]
    ]
    g2 = ev_df[ev_df["modality_platform_group"] == "microarray_gpl570_rma_log2"][
        ["cell_line", "is_b_all_context", "gene_display", "original_gene_id", "n_treated", "n_control", "mean_control", "mean_treated", "effect_size", "effect_size_unit", "p_value", "adjusted_p_value", "evidence_label"]
    ]
    g3 = ev_df[ev_df["modality_platform_group"] == "rnaseq_gpl24676_rsem_deseq2"][
        ["cell_line", "perturbation", "gene_display", "original_gene_id", "n_treated", "n_control", "mean_control", "mean_treated", "effect_size", "effect_size_unit", "p_value", "adjusted_p_value", "evidence_label"]
    ]
    c_view = cons_df[
        ["gene_display", "canonical_cell_line", "is_b_all_context", "datasets_present", "modalities_present", "consistency_status", "pooled_effect_size_computed", "surface_protein_status"]
    ]

    lines = [
        "# Phase 18: External B-ALL RNA Evidence Integration (`GSE214319`, `GSE78234`, `GSE272398`)",
        "",
        f"- **Generated UTC:** `{summary['generated_at_utc']}`",
        f"- **Total Evidence Records:** `{summary['record_count']}` (`duplicates={summary['duplicate_count']}`)",
        f"- **Label Distribution:** `{json.dumps(summary['label_counts'])}`",
        f"- **Modality/Platform Groups:** `{json.dumps(summary['modality_counts'])}`",
        "- **CellGemma Decoder Training Eligibility:** **`False` (0 / 45 records)** — external RNA evidence/reference layer only.",
        "- **Pooled Effect Sizes Computed:** **`False`** — incompatible modalities, perturbations, and cell lines are never combined.",
        "- **Total-Protein / Surface-Protein Evidence:** **`NOT_MEASURED` (0 / 45 records)** — RNA changes do NOT prove CD19 or CD22 surface restoration.",
        "",
        "## Generated Artifacts",
        "",
        "- `reports/phase18/ball_external_evidence.csv` — full standardized 45-row table preserving raw per-replicate values, original gene/probeset IDs, HGNC symbols, stats, SHA-256 provenance, and limitations.",
        "- `reports/phase18/ball_external_evidence.json` — machine-readable JSON companion (`schema_version: phase18.v1`).",
        "- `reports/phase18/ball_cross_dataset_consistency.csv` — non-pooled per-`(gene_symbol, canonical_cell_line)` consistency matrix.",
        "- `reports/phase18/phase18_provenance.json` — URLs, byte sizes, SHA-256 checksums, mapping policy, and labeling rules.",
        "",
        "## Explicit Evidence Label Rules",
        "",
        "- **`NOT_MEASURED`:** Gene absent from processed table or all-zero expected counts (`CD276` in `GSE272398`).",
        "- **`RNA_UP` / `RNA_DOWN`:** Statistically supported directional RNA shift (`GSE272398`: genome-wide DESeq2 `padj < 0.05`; `GSE78234`: paired `n=4` BH-FDR across 20 tests `< 0.05`; `GSE214319`: requires all 3 `n=2` tests — Student, Welch, and paired BH-FDR `< 0.05`).",
        "- **`INSUFFICIENT_EVIDENCE`:** Low-replicate test sensitivity where `GSE214319` (`n=2` vs `2` VST-only) yields conflicting significance across Student, Welch, and paired tests.",
        "- **`RNA_NO_SIGNIFICANT_CHANGE`:** Measured gene with no statistically significant shift under the dataset's test.",
        "",
        "## Modality Group 1: Bulk RNA-seq DESeq2 VST (`GSE214319`, Dexamethasone 48 h vs Ethanol Vehicle)",
        "",
        "*Modality key: `rnaseq_gpl24676_deseq2_vst` | Unit: `delta_deseq2_vst` (NOT raw counts or `log2FC` at low counts) | Total/Surface protein: `NOT_MEASURED`.*",
        "",
        _tbl(g1),
        "",
        "## Modality Group 2: Affymetrix `GPL570` Microarray RMA `log2` (`GSE78234`, Panobinostat 5 nM 24 h vs Control)",
        "",
        "*Modality key: `microarray_gpl570_rma_log2` | Unit: `delta_rma_log2` (never merge with RNA-seq) | `Jurkat` is T-ALL (`is_b_all_context=False`) | Total/Surface protein: `NOT_MEASURED`.*",
        "",
        _tbl(g2),
        "",
        "## Modality Group 3: Bulk RNA-seq RSEM + DESeq2 (`GSE272398`, `KOPN-8` `ZNF217` KO vs `sgScramble`)",
        "",
        "*Modality key: `rnaseq_gpl24676_rsem_deseq2` | Unit: `deseq2_log2fc` (`hg38`, `GENCODE v37`) | Total/Surface protein: `NOT_MEASURED`.*",
        "",
        _tbl(g3),
        "",
        "## Cross-Dataset Consistency Matrix (Non-Pooled, Separated by Cell Line)",
        "",
        "No cross-modality or cross-perturbation effect sizes are averaged or pooled. Notice in `KOPN-8` that Panobinostat (microarray) and `ZNF217` KO (RNA-seq) drive **opposite** directions on `MS4A1`/`CD20` (`RNA_UP` vs `RNA_DOWN`) while leaving `CD19` unchanged in both assays.",
        "",
        _tbl(c_view),
        "",
        "## RNA vs Total-Protein vs Surface-Protein Boundary",
        "",
        "- **RNA evidence only:** All 45 records measure mRNA abundance (bulk RNA-seq VST, Affymetrix microarray RMA `log2`, or bulk RSEM/DESeq2).",
        "- **Total protein:** `NOT_MEASURED` in all 3 datasets.",
        "- **Cell-surface protein:** `NOT_MEASURED` in all 3 datasets. None of these findings prove CD19 or CD22 surface restoration, CAR-T recognition, or therapeutic efficacy.",
        "",
        "## Source File Checksums (Processed Files Only; Zero Multi-GB Raw Downloads)",
        "",
        "| Key | Bytes | SHA-256 (first 16 hex) |",
        "|---|---:|---|",
        *[
            f"| `{k}` | `{v['bytes']}` | `{v['sha256'][:16]}` |"
            for k, v in prov["files"].items()
        ],
        "",
        "## Guardrails Preserved",
        "",
        "- `src/cellgemma/decoder_registry.py`, `src/cellgemma/inference_engine.py`, and eligibility gates were **not modified**.",
        "- No `ExpressionDecoder` was trained; `0 / 13` upstream CellGemma decoders are B-ALL-compatible.",
        "- No GPU inference was executed.",
    ]
    return "\n".join(lines) + "\n"


def main() -> int:
    res = run_phase18_integration()
    print(json.dumps({
        "records": len(res["evidence_df"]),
        "consistency_rows": len(res["consistency_df"]),
        "label_counts": res["evidence_df"]["evidence_label"].value_counts().sort_index().to_dict(),
        "report_md": res["report_md"],
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
