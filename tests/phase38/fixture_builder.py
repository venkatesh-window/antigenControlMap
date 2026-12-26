"""Deterministic synthetic integer-count bulk RNA-seq fixture builder for Phase 38 tests."""

from __future__ import annotations

import hashlib
from pathlib import Path

import numpy as np
import pandas as pd


def write_synthetic_bulk_rnaseq(
    dest: Path,
    *,
    n_genes: int = 120,
    n_bio_reps: int = 4,
    with_batch: bool = True,
    confounded_batch: bool = False,
    seed: int = 42,
    counts_filename: str = "bulk_rnaseq_counts.csv",
) -> dict[str, str]:
    """Generate a reproducible negative-binomial raw integer-count matrix + metadata + sha256sums."""
    dest.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(seed)

    targets = ["CD19", "CD22", "MS4A1", "CD33", "CD276", "CD79A", "CD72"]
    genes = targets + [f"GENE_{i:03d}" for i in range(max(0, n_genes - len(targets)))]

    samples: list[str] = []
    meta_rows: list[dict[str, object]] = []
    for i in range(n_bio_reps):
        for cond in ("vehicle", "panobinostat"):
            sid = f"{'VEH' if cond == 'vehicle' else 'PANO'}_BR{i + 1}"
            samples.append(sid)
            if confounded_batch:
                batch = "B1" if cond == "vehicle" else "B2"
            elif with_batch:
                batch = "B1" if (i % 2 == 0) else "B2"
            else:
                batch = "B1"
            row: dict[str, object] = {
                "sample_id": sid,
                "condition": cond,
                "bio_rep_id": f"BR{i + 1}",
                "cell_line": "KOPN-8",
                "dose_nM": 0.0 if cond == "vehicle" else 5.0,
                "time_h": 24.0,
                "notes": "SYNTHETIC_TEST_FIXTURE",
            }
            if with_batch or confounded_batch:
                row["batch"] = batch
            meta_rows.append(row)

    # Generate raw negative-binomial integers with strong UP shifts in CD22 & MS4A1 (synthetic only!)
    data: dict[str, list[int]] = {"gene_id": genes}
    for sid, mrow in zip(samples, meta_rows):
        is_pano = mrow["condition"] == "panobinostat"
        is_b2 = mrow.get("batch") == "B2"
        col_vals: list[int] = []
        for g in genes:
            base_mu = 220.0
            if g in {"CD22", "MS4A1"} and is_pano:
                base_mu = 950.0 if g == "CD22" else 1400.0
            elif g == "CD33" and is_pano:
                base_mu = 90.0
            if is_b2 and (with_batch or confounded_batch):
                base_mu *= 1.25
            # Negative binomial with dispersion ~ 0.08
            r = 12.5
            p = r / (r + base_mu)
            col_vals.append(int(rng.negative_binomial(r, p)))
        data[sid] = col_vals

    c_path = dest / counts_filename
    m_path = dest / "bulk_rnaseq_metadata.csv"
    pd.DataFrame(data).to_csv(c_path, index=False)
    pd.DataFrame(meta_rows).to_csv(m_path, index=False)

    hashes: dict[str, str] = {}
    lines: list[str] = []
    for p in (c_path, m_path):
        h = hashlib.sha256(p.read_bytes()).hexdigest()
        hashes[p.name] = h
        lines.append(f"{h}  {p.name}")
    (dest / "sha256sums.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    return hashes
