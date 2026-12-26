"""Explicit exploratory validation wrapper running Phase 38 PyDESeq2 read-only on GSE214319.

Design rules:
- Standard Phase 38 validation (``min_bio_reps_per_group=3``) is NEVER relaxed or modified.
- Explicitly asserts standard Phase 38 rejects ``GSE214319`` (``n=2 < 3``) before running the
  clearly named exploratory mode (``EXPLORATORY_PUBLIC_DATASET_N2_LIMITATION``).
- Reads raw ``data/processed/phase27/gse214319_raw_counts.parquet`` immutably (SHA-256 checked
  before and after) and writes staged CSV inputs only inside ``output_dir/staged_csv/``.
- Strictly separates public ``dexamethasone`` validation from prospective ``Panobinostat`` wet-lab
  validation and never modifies frozen Phase 29 scores or ``reports/phase38/runtime_real_run/``.
"""

from __future__ import annotations

import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from src.pipeline.phase38.deseq2_adapter import (
    BulkRNASeqValidationError,
    run_bulk_rnaseq_deseq2,
    validate_bulk_rnaseq_inputs,
)

EXPLORATORY_MODE_LABEL = "EXPLORATORY_PUBLIC_DATASET_N2_LIMITATION"
GSE214319_CELL_LINES: tuple[str, ...] = ("NALM6", "REH-WT", "REH-GCR")
CORE5_ANTIGENS: tuple[str, ...] = ("CD19", "CD22", "MS4A1", "CD33", "CD276")


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def run_gse214319_exploratory_validation(
    repo_root: Path | str,
    output_dir: Path | str,
    *,
    min_total_count: int = 10,
    n_cpus: int = 1,
) -> dict[str, Any]:
    """Run Phase 38 PyDESeq2 in explicit exploratory n=2 mode across GSE214319 B-ALL cell lines."""
    root = Path(repo_root)
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    ts = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    counts_pq = root / "data" / "processed" / "phase27" / "gse214319_raw_counts.parquet"
    meta_csv = root / "data" / "processed" / "phase27" / "gse214319_sample_metadata.csv"
    gene_map_csv = root / "data" / "processed" / "phase27" / "gse214319_gene_mapping.csv"
    p27_ag_csv = root / "reports" / "phase27" / "stage_b_gse214319_target_antigens_deseq2.csv"
    p29_prio_csv = root / "reports" / "phase29" / "phase29_candidate_prioritization.csv"
    p29_wl_csv = root / "reports" / "phase29" / "phase29_adverse_and_unresolved_watchlist.csv"

    for req in (counts_pq, meta_csv, gene_map_csv, p27_ag_csv, p29_prio_csv, p29_wl_csv):
        if not req.exists():
            raise FileNotFoundError(f"Required repository input missing: {req}")

    # Immutable before-run hashes
    source_hashes_before = {
        p.name: _sha256(p) for p in (counts_pq, meta_csv, gene_map_csv, p27_ag_csv, p29_prio_csv, p29_wl_csv)
    }

    counts_df = pd.read_parquet(counts_pq)
    counts_df.index = counts_df.index.astype(str)
    meta_df = pd.read_csv(meta_csv)
    gene_map = pd.read_csv(gene_map_csv, dtype={"entrez_id": str})
    entrez_to_hgnc = dict(
        zip(gene_map["entrez_id"].astype(str), gene_map["hgnc_symbol"].fillna("").astype(str).str.upper())
    )
    hgnc_to_entrez = {}
    for eid, sym in entrez_to_hgnc.items():
        if sym in CORE5_ANTIGENS and sym not in hgnc_to_entrez:
            hgnc_to_entrez[sym] = eid

    p27_ag = pd.read_csv(p27_ag_csv, dtype={"entrez_id": str})
    p29_prio = pd.read_csv(p29_prio_csv)
    p29_wl = pd.read_csv(p29_wl_csv)

    per_line_results: dict[str, Any] = {}
    comparison_rows: list[dict[str, Any]] = []
    standard_mode_rejections: dict[str, list[str]] = {}

    for line in GSE214319_CELL_LINES:
        safe_line = line.lower().replace("-", "_")
        stage_dir = out / "staged_csv" / safe_line
        stage_dir.mkdir(parents=True, exist_ok=True)
        run_dir = out / "runs" / safe_line

        sub_meta = meta_df[
            (meta_df["sample_group"] == line)
            & (meta_df["present_in_ncbi_counts"].astype(bool))
            & (meta_df["condition"].isin(["vehicle", "dexamethasone"]))
        ].copy()
        sids = sub_meta["gsm_id"].astype(str).tolist()
        sub_counts = counts_df[sids].copy()
        sub_counts.insert(0, "gene_id", sub_counts.index.astype(str))

        meta_out = pd.DataFrame({
            "sample_id": sub_meta["gsm_id"].astype(str).tolist(),
            "condition": sub_meta["condition"].astype(str).tolist(),
            "bio_rep_id": [f"BR{int(r)}" for r in sub_meta["replicate"].tolist()],
            "cell_line": line,
            "dose_nM": "",
            "time_h": 48.0,
            "notes": f"GSE214319_{line}_{EXPLORATORY_MODE_LABEL}",
        })

        c_path = stage_dir / "bulk_rnaseq_counts.csv"
        m_path = stage_dir / "bulk_rnaseq_metadata.csv"
        sub_counts.to_csv(c_path, index=False)
        meta_out.to_csv(m_path, index=False)

        # Write external sha256sums.txt for staged files
        c_hash = _sha256(c_path)
        m_hash = _sha256(m_path)
        sha_path = stage_dir / "sha256sums.txt"
        sha_path.write_text(f"{c_hash}  {c_path.name}\n{m_hash}  {m_path.name}\n", encoding="utf-8")

        # 1. Explicitly confirm standard Phase 38 validation (min_bio_reps_per_group=3) REJECTS n=2
        std_check = validate_bulk_rnaseq_inputs(
            pd.read_csv(c_path),
            pd.read_csv(m_path),
            reference_level="vehicle",
            treated_level="dexamethasone",
            min_bio_reps_per_group=3,
            filename_hint=c_path.name,
        )
        if std_check["valid"]:
            raise RuntimeError(f"Expected standard Phase 38 validation (n>=3) to reject {line} (n=2)!")
        standard_mode_rejections[line] = std_check["errors"]

        # 2. Run explicit exploratory validation mode (min_bio_reps_per_group=2)
        payload = run_bulk_rnaseq_deseq2(
            c_path,
            m_path,
            run_dir,
            data_provenance_class="REAL_EXPERIMENTAL_DATA",
            reference_level="vehicle",
            treated_level="dexamethasone",
            min_total_count=min_total_count,
            min_bio_reps_per_group=2,
            sha256_file=sha_path,
            n_cpus=n_cpus,
        )
        de_full = pd.read_csv(run_dir / "deseq2_results_full.csv", dtype={"gene_id": str})
        de_idx = de_full.set_index("gene_id")

        # Compare core-5 target antigens against Phase 27 Stage B
        for ag in CORE5_ANTIGENS:
            eid = hgnc_to_entrez.get(ag)
            p27_match = p27_ag[(p27_ag["cell_line"] == line) & (p27_ag["target_antigen"] == ag)]
            p27_row = p27_match.iloc[0] if not p27_match.empty else None
            p38_row = de_idx.loc[eid] if (eid is not None and eid in de_idx.index) else None

            p27_lfc = float(p27_row["log2FoldChange"]) if (p27_row is not None and pd.notna(p27_row["log2FoldChange"])) else None
            p27_padj = float(p27_row["padj"]) if (p27_row is not None and pd.notna(p27_row["padj"])) else None
            p27_lbl = str(p27_row["evidence_label"]) if p27_row is not None else "NOT_MEASURED"

            p38_lfc = float(p38_row["log2FoldChange"]) if (p38_row is not None and pd.notna(p38_row["log2FoldChange"])) else None
            p38_padj = float(p38_row["padj"]) if (p38_row is not None and pd.notna(p38_row["padj"])) else None
            p38_lbl = str(p38_row["evidence_label"]) if p38_row is not None else "LOW_COUNT_FILTERED"

            abs_diff_lfc = (
                abs(p38_lfc - p27_lfc) if (p38_lfc is not None and p27_lfc is not None) else None
            )
            abs_diff_padj = (
                abs(p38_padj - p27_padj) if (p38_padj is not None and p27_padj is not None) else None
            )
            comparison_rows.append({
                "validation_mode": EXPLORATORY_MODE_LABEL,
                "dataset_id": "GSE214319",
                "perturbation": "dexamethasone_vs_vehicle_48h",
                "cell_line": line,
                "target_antigen": ag,
                "entrez_id": eid,
                "n_treated_bio_reps": 2,
                "n_control_bio_reps": 2,
                "phase38_adapter_log2fc": p38_lfc,
                "phase27_stage_b_log2fc": p27_lfc,
                "abs_diff_log2fc": abs_diff_lfc,
                "phase38_adapter_padj": p38_padj,
                "phase27_stage_b_padj": p27_padj,
                "abs_diff_padj": abs_diff_padj,
                "phase38_label": p38_lbl,
                "phase27_label": p27_lbl,
                "label_exact_match": p38_lbl == p27_lbl,
                "surface_protein_status": "NOT_MEASURED_BY_RNASEQ",
                "is_prospective_panobinostat_validation": False,
            })

        per_line_results[line] = {
            "design_formula": payload["config"]["design_formula"],
            "n_genes_input": payload["config"]["n_genes_input"],
            "n_genes_tested": payload["config"]["n_genes_tested"],
            "n_genes_filtered_out": payload["config"]["n_genes_filtered_out"],
            "n_sig_padj_0_05": payload["config"]["n_sig_padj_alpha"],
            "bio_reps_per_condition": payload["config"]["bio_reps_per_condition"],
            "fit_type_used": payload["config"]["fit_type_used"],
            "size_factors": payload["config"]["size_factors"],
            "sha256_verified": payload["config"]["sha256_verified"],
        }

    # Confirm source files remained 100% immutable
    source_hashes_after = {
        p.name: _sha256(p) for p in (counts_pq, meta_csv, gene_map_csv, p27_ag_csv, p29_prio_csv, p29_wl_csv)
    }
    if source_hashes_before != source_hashes_after:
        raise RuntimeError("One or more source repository files changed during read-only validation!")

    cmp_df = pd.DataFrame(comparison_rows)
    cmp_csv = out / "gse214319_phase38_vs_phase27_comparison.csv"
    cmp_df.to_csv(cmp_csv, index=False)

    # Check frozen Phase 29 context verbatim (zero modifications!)
    def _p29_score(hid: str) -> dict[str, Any]:
        hit = p29_prio[p29_prio["hypothesis_id"] == hid]
        if not hit.empty:
            r = hit.iloc[0]
            return {"table": "queue", "score": float(r["conservative_score_0_to_0_70"]), "tier": str(r["confidence_tier"])}
        hit_w = p29_wl[p29_wl["hypothesis_id"] == hid]
        if not hit_w.empty:
            r = hit_w.iloc[0]
            return {"table": "watchlist", "score": float(r["conservative_score_0_to_0_70"]), "tier": str(r["confidence_tier"])}
        return {"table": "ABSENT", "score": None, "tier": None}

    max_lfc_diff = float(cmp_df["abs_diff_log2fc"].dropna().max()) if cmp_df["abs_diff_log2fc"].notna().any() else 0.0
    max_padj_diff = float(cmp_df["abs_diff_padj"].dropna().max()) if cmp_df["abs_diff_padj"].notna().any() else 0.0
    all_labels_match = bool(cmp_df["label_exact_match"].all())

    summary = {
        "phase": "phase39",
        "generated_utc": ts,
        "validation_mode": EXPLORATORY_MODE_LABEL,
        "dataset_id": "GSE214319",
        "perturbation": "dexamethasone_vs_vehicle_48h_ethanol",
        "is_prospective_panobinostat_validation": False,
        "standard_phase38_min_bio_reps_relaxed": False,
        "standard_phase38_n3_rejections": standard_mode_rejections,
        "source_files_immutable_verified": True,
        "source_hashes": source_hashes_before,
        "per_line_results": per_line_results,
        "comparison_summary": {
            "rows": int(len(cmp_df)),
            "all_evidence_labels_match_phase27": all_labels_match,
            "max_abs_diff_log2fc": max_lfc_diff,
            "max_abs_diff_padj": max_padj_diff,
        },
        "frozen_phase29_snapshot": {
            "DIRECT::PANOBINOSTAT::CD22": _p29_score("DIRECT::PANOBINOSTAT::CD22"),
            "DIRECT::PANOBINOSTAT::MS4A1": _p29_score("DIRECT::PANOBINOSTAT::MS4A1"),
            "DIRECT::DEXAMETHASONE::CD33": _p29_score("DIRECT::DEXAMETHASONE::CD33"),
            "DIRECT::DEXAMETHASONE::CD19": _p29_score("DIRECT::DEXAMETHASONE::CD19"),
            "DIRECT::DEXAMETHASONE::CD22": _p29_score("DIRECT::DEXAMETHASONE::CD22"),
        },
        "phase29_scores_modified": False,
        "limitations": [
            "n=2 treated vs n=2 control biological replicates per cell line (exploratory only; sensitive dispersion estimates).",
            "Dataset tests dexamethasone (48 h, ethanol vehicle) — NOT Panobinostat.",
            "RNA-seq captures mRNA abundance only; surface_protein_status = NOT_MEASURED_BY_RNASEQ.",
            "Healthy donor BM B-cell samples (GPL20301, untreated) excluded from drug contrasts.",
        ],
    }
    (out / "gse214319_exploratory_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary
