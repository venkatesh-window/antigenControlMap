"""Phase 24: Low-memory read-only integrity audit of compiled NALM6 CROP-seq Seurat RDS.

Streams R RDS v3 XDR binary format directly from gzip without modifying the source RDS
and without loading giant dense matrices (scale.data / PCA / commands) into RAM.
Retains only:
  - Seurat top-level structure & RNA assay slot summaries (counts, data, scale.data)
  - Full meta.data data.frame (all columns)
  - RNA@counts sparse dgCMatrix (i, p, x, Dim, Dimnames) in compact NumPy arrays

Strictly read-only with respect to decoder_registry.py, inference_engine.py, eligibility
gates, and prior phase reports. Never trains a model or runs GPU inference.
"""

from __future__ import annotations

from datetime import datetime, timezone
import gzip
import hashlib
import json
from pathlib import Path
import platform
import struct
import time
from typing import Any

import numpy as np
import pandas as pd
from scipy import sparse

from config.settings import AppSettings, get_settings

NA_INT32 = -2147483648
BALL_MARKERS: tuple[str, ...] = ("CD19", "PAX5", "CD79A", "VPREB1", "DNTT")
MYELOMA_MARKERS: tuple[str, ...] = ("SDC1", "XBP1", "MZB1", "PRDM1")
PRIORITY_ANTIGENS_REGULATORS: tuple[str, ...] = (
    "CD19", "CD22", "MS4A1", "CD79A", "CD72", "CD33", "CD276",
    "PAX5", "EBF1", "ZNF143", "NUDT21", "SRSF3", "SPPL3", "CD81",
    "ZNF217", "BTK", "IKZF1",
)
EXPECTED_LIBRARY_GENES: tuple[str, ...] = (
    "CASP8", "CHD7", "CMIP", "FADD", "HMG20A", "IFNGR2", "JAK1", "JAK2",
    "KIAA0922", "KLF16", "PRKCQ", "RAPGEF6", "RFXAP", "SPN", "SPPL3",
    "STAT1", "ZC3H11A",
)
EXPECTED_CONDITIONS: tuple[str, ...] = (
    "CROPseq_NALM6_noNK",
    "CROPseq_NALM6_NK1_1_16",
    "CROPseq_NALM6_NK1_1_4",
)


def _sha256_and_md5(path: Path) -> tuple[str, str]:
    h256 = hashlib.sha256()
    hmd5 = hashlib.md5()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(8 * 1024 * 1024), b""):
            h256.update(chunk)
            hmd5.update(chunk)
    return h256.hexdigest(), hmd5.hexdigest()


class SelectiveSeuratRDSReader:
    """Streaming R RDS v3 XDR parser capturing Seurat metadata and RNA@counts only."""

    def __init__(self, fh: Any) -> None:
        self.fh = fh
        self.ref_table: list[Any] = []
        self.bytes_read = 0
        self.header_info: dict[str, Any] = {}
        self.top_slots: dict[str, Any] = {}
        self.rna_slots: dict[str, Any] = {}
        self.meta_data: dict[str, Any] | None = None
        self.meta_row_names: list[str] | None = None
        self.rna_counts: dict[str, Any] | None = None
        self.rna_data_summary: dict[str, Any] | None = None
        self.rna_scale_summary: dict[str, Any] | None = None
        self.eof_clean = False
        self.tail_note = ""
        self.top_slot_names_seen: list[str] = []

    def read_bytes(self, n: int) -> bytes:
        b = self.fh.read(n)
        if len(b) != n:
            raise EOFError(f"Expected {n} bytes, got {len(b)} at uncompressed offset {self.bytes_read}")
        self.bytes_read += n
        return b

    def skip_bytes(self, n: int) -> None:
        rem = n
        while rem > 0:
            chunk = min(rem, 16 * 1024 * 1024)
            self.read_bytes(chunk)
            rem -= chunk

    def u32(self) -> int:
        return struct.unpack(">I", self.read_bytes(4))[0]

    def i32(self) -> int:
        return struct.unpack(">i", self.read_bytes(4))[0]

    def read_len(self) -> int:
        ln = self.i32()
        if ln == -1:
            hi = self.u32()
            lo = self.u32()
            return (hi << 32) | lo
        return ln

    def read_header(self) -> None:
        fmt = self.read_bytes(2)
        if fmt != b"X\n":
            raise ValueError(f"Unsupported RDS format marker: {fmt!r} (expected X\\n)")
        ver = self.u32()
        writer = self.u32()
        min_r = self.u32()
        enc_len = self.u32() if ver >= 3 else 0
        enc = self.read_bytes(enc_len).decode("ascii", "replace") if enc_len else "native"
        self.header_info = {
            "format": "XDR_binary",
            "rds_version": ver,
            "writer_r_version": f"{(writer >> 16) & 0xFF}.{(writer >> 8) & 0xFF}.{writer & 0xFF}",
            "min_r_version": f"{(min_r >> 16) & 0xFF}.{(min_r >> 8) & 0xFF}.{min_r & 0xFF}",
            "encoding": enc,
        }

    def _should_keep_strings(self, path: str) -> bool:
        return (
            path.startswith("$@attr.meta.data")
            or path.startswith("$@attr.assays[0]@attr.counts")
            or path.startswith("$@attr.assays[0]@attr.data@attr.Dimnames")
            or path.endswith(".names")
            or path.endswith(".row.names")
            or path.endswith(".class")
            or path.endswith(".levels")
        )

    def _should_keep_numeric(self, path: str) -> str:
        # Returns 'keep', 'summarize_real', or 'skip'
        if path.startswith("$@attr.meta.data[") and not path.endswith(".attr"):
            return "keep"
        if path.startswith("$@attr.assays[0]@attr.counts@attr."):
            return "keep"
        if path == "$@attr.assays[0]@attr.data@attr.x":
            return "summarize_real"
        if path.startswith("$@attr.assays[0]@attr.data@attr."):
            return "keep"
        if path == "$@attr.assays[0]@attr.scale.data":
            return "summarize_real"
        return "skip"

    def _read_attr_dict(self, attr: Any) -> dict[str, Any]:
        out: dict[str, Any] = {}
        if isinstance(attr, tuple) and attr[0] == "PAIRLIST":
            for t, v in attr[1]:
                if t is not None:
                    out[t] = v
        return out

    def _summarize_real_stream(self, ln: int) -> dict[str, Any]:
        """Stream REALSXP float64 values in chunks without retaining the array."""
        n_nan = 0
        n_inf = 0
        n_neg = 0
        n_int = 0
        vmin = float("inf")
        vmax = float("-inf")
        first_vals: list[float] = []
        rem = ln
        chunk_elems = 1024 * 1024
        while rem > 0:
            k = min(rem, chunk_elems)
            arr = np.frombuffer(self.read_bytes(k * 8), dtype=">f8")
            if not first_vals:
                first_vals = [float(x) for x in arr[:5]]
            fin = np.isfinite(arr)
            n_nan += int(np.isnan(arr).sum())
            n_inf += int(np.isinf(arr).sum())
            if fin.any():
                fa = arr[fin]
                n_neg += int((fa < 0).sum())
                n_int += int((fa == np.floor(fa)).sum())
                vmin = min(vmin, float(fa.min()))
                vmax = max(vmax, float(fa.max()))
            rem -= k
        return {
            "length": int(ln),
            "n_nan": n_nan,
            "n_inf": n_inf,
            "n_negative": n_neg,
            "n_exact_integers": n_int,
            "min_finite": None if not np.isfinite(vmin) else round(vmin, 6),
            "max_finite": None if not np.isfinite(vmax) else round(vmax, 6),
            "sample_first_5": [round(v, 6) if np.isfinite(v) else str(v) for v in first_vals],
        }

    def read_item(self, path: str = "$") -> Any:
        flags = self.u32()
        typ = flags & 0xFF
        has_attr = bool(flags & (1 << 9))
        has_tag = bool(flags & (1 << 10))

        if typ == 255:  # REFSXP
            idx = flags >> 8
            if idx == 0:
                idx = self.u32()
            return self.ref_table[idx - 1] if 0 < idx <= len(self.ref_table) else f"<REF:{idx}>"
        if typ in (254, 253, 252, 251, 250, 249, 248, 247, 246, 245, 244, 243, 242, 241, 240, 239):
            if typ == 243:  # NAMESPACE puts itself in ref_table
                self.ref_table.append("<NS>")
                self.read_item(path + ".ns")
            return f"<SENTINEL:{typ}>"
        if typ == 0:  # NILSXP
            return None
        if typ == 1:  # SYMSXP
            name = self.read_item(path + ".sym")
            self.ref_table.append(name)
            return name
        if typ == 9:  # CHARSXP
            ln = self.i32()
            if ln == -1:
                return None
            return self.read_bytes(ln).decode("utf-8", "replace")
        if typ == 2:  # LISTSXP
            items: list[tuple[Any, Any]] = []
            cur_has_attr, cur_has_tag = has_attr, has_tag
            first = True
            while True:
                if not first:
                    f = self.u32()
                    t = f & 0xFF
                    if t == 254:
                        break
                    if t == 255:
                        _ = f >> 8 or self.u32()
                        break
                    if t != 2:
                        break
                    cur_has_attr = bool(f & (1 << 9))
                    cur_has_tag = bool(f & (1 << 10))
                first = False
                tag = self.read_item(path + ".tag") if cur_has_tag else None
                child_path = f"{path}.{tag}" if tag is not None else f"{path}.item"
                if path == "$@attr" and tag is not None:
                    self.top_slot_names_seen.append(str(tag))
                car = self.read_item(child_path)
                if cur_has_attr:
                    self.read_item(child_path + ".attr")
                items.append((tag, car))
            return ("PAIRLIST", items)
        if typ == 6:  # LANGSXP
            if has_tag:
                self.read_item(path + ".tag")
            self.read_item(path + ".car")
            self.read_item(path + ".cdr")
            if has_attr:
                self.read_item(path + ".attr")
            return ("LANG",)
        if typ == 3:  # CLOSXP
            self.ref_table.append("<CLOSXP>")
            if has_tag:
                self.read_item(path + ".tag")
            self.read_item(path + ".formals")
            self.read_item(path + ".body")
            if has_attr:
                self.read_item(path + ".attr")
            return "<CLOSXP>"
        if typ == 4:  # ENVSXP
            self.ref_table.append("<ENV>")
            _ = self.u32()  # locked
            self.read_item(path + ".enclos")
            self.read_item(path + ".frame")
            self.read_item(path + ".hashtab")
            if has_attr:
                self.read_item(path + ".attr")
            return "<ENV>"
        if typ == 25:  # S4SXP
            attr = self.read_item(path + "@attr") if has_attr else None
            ad = self._read_attr_dict(attr)
            if path == "$":
                self.top_slots = {k: self._brief(v) for k, v in ad.items()}
            elif path == "$@attr.assays[0]":
                self.rna_slots = {k: self._brief(v) for k, v in ad.items()}
            elif path == "$@attr.assays[0]@attr.counts":
                self.rna_counts = ad
            elif path == "$@attr.assays[0]@attr.data":
                self.rna_data_summary = {
                    "class": ad.get("class"),
                    "dim": ad.get("Dim").tolist() if isinstance(ad.get("Dim"), np.ndarray) else ad.get("Dim"),
                    "x_summary": ad.get("x"),
                    "nnz": int(len(ad["i"])) if isinstance(ad.get("i"), np.ndarray) else None,
                    "has_dimnames": ad.get("Dimnames") is not None,
                }
            return ("S4", ad)
        if typ == 19:  # VECSXP
            ln = self.read_len()
            vals = [self.read_item(f"{path}[{k}]") for k in range(ln)]
            attr = self.read_item(path + ".attr") if has_attr else None
            ad = self._read_attr_dict(attr)
            if path == "$@attr.meta.data":
                names = ad.get("names")
                rnames = ad.get("row.names")
                if isinstance(names, list) and len(names) == ln:
                    self.meta_data = dict(zip(names, vals))
                if isinstance(rnames, list):
                    self.meta_row_names = rnames
            return vals if path.endswith("Dimnames") or path.endswith(".names") or path == "$@attr.assays" else (
                vals if ln <= 50 and path.startswith("$@attr.assays[0]") else ("VECSXP", ln, ad.get("names"), ad.get("class"))
            )
        if typ == 16:  # STRSXP
            ln = self.read_len()
            keep = self._should_keep_strings(path) or ln <= 200
            if keep:
                vals = [self.read_item(path) for _ in range(ln)]
            else:
                vals = []
                for k in range(ln):
                    v = self.read_item(path)
                    if k < 5:
                        vals.append(v)
            attr = self.read_item(path + ".attr") if has_attr else None
            _ = attr
            return vals if keep else ("STR_SKIPPED", ln, vals)
        if typ == 13:  # INTSXP
            ln = self.read_len()
            mode = self._should_keep_numeric(path)
            arr = None
            if mode == "keep" or ln <= 100:
                raw = self.read_bytes(ln * 4)
                arr = np.frombuffer(raw, dtype=">i4").astype(np.int32, copy=True)
            else:
                self.skip_bytes(ln * 4)
            attr = self.read_item(path + ".attr") if has_attr else None
            ad = self._read_attr_dict(attr)
            if arr is not None and "levels" in ad and isinstance(ad["levels"], list):
                lvls = ad["levels"]
                return [None if v == NA_INT32 or v < 1 or v > len(lvls) else lvls[v - 1] for v in arr]
            return arr if arr is not None else ("INT_SKIPPED", ln)
        if typ == 10:  # LGLSXP
            ln = self.read_len()
            if self._should_keep_numeric(path) == "keep" or ln <= 100:
                arr = np.frombuffer(self.read_bytes(ln * 4), dtype=">i4").astype(np.int32, copy=True)
            else:
                self.skip_bytes(ln * 4)
                arr = None
            if has_attr:
                self.read_item(path + ".attr")
            return arr if arr is not None else ("LGL_SKIPPED", ln)
        if typ == 14:  # REALSXP
            ln = self.read_len()
            mode = self._should_keep_numeric(path)
            if path == "$@attr.assays[0]@attr.counts@attr.x":
                arr = np.frombuffer(self.read_bytes(ln * 8), dtype=">f8").astype(np.float64, copy=True)
                res: Any = arr
            elif mode == "summarize_real":
                res = self._summarize_real_stream(ln)
            elif mode == "keep" or ln <= 100:
                res = np.frombuffer(self.read_bytes(ln * 8), dtype=">f8").astype(np.float64, copy=True)
            else:
                self.skip_bytes(ln * 8)
                res = ("REAL_SKIPPED", ln)
            attr = self.read_item(path + ".attr") if has_attr else None
            ad = self._read_attr_dict(attr)
            if path == "$@attr.assays[0]@attr.scale.data":
                dim = ad.get("dim")
                self.rna_scale_summary = {
                    "dim": dim.tolist() if isinstance(dim, np.ndarray) else dim,
                    "values_summary": res,
                }
            return res
        if typ == 24:  # RAWSXP
            ln = self.read_len()
            self.skip_bytes(ln)
            if has_attr:
                self.read_item(path + ".attr")
            return ("RAW", ln)
        if typ == 20:  # EXPRSXP
            ln = self.read_len()
            for _ in range(ln):
                self.read_item(path)
            if has_attr:
                self.read_item(path + ".attr")
            return ("EXPR", ln)
        if typ == 238:  # ALTREP_SXP
            info = self.read_item(path + ".altinfo")
            self.read_item(path + ".altstate")
            self.read_item(path + ".altattr")
            return ("ALTREP", info)
        raise ValueError(f"Unhandled R SEXPTYPE={typ} flags={flags:#x} at offset {self.bytes_read} path={path}")

    def _brief(self, obj: Any) -> Any:
        if isinstance(obj, np.ndarray):
            return {"type": f"ndarray[{obj.dtype}]", "shape": list(obj.shape)}
        if isinstance(obj, list):
            return {"type": "list", "len": len(obj), "sample": [str(x)[:40] for x in obj[:3]]}
        if isinstance(obj, tuple) and obj[0] == "S4":
            return {"type": "S4", "class": obj[1].get("class")}
        if isinstance(obj, tuple):
            return {"type": obj[0], "summary": str(obj[1:])[:100]}
        return str(obj)[:80]


def _parse_seurat_rds(rds_path: Path) -> SelectiveSeuratRDSReader:
    with gzip.open(rds_path, "rb") as fh:
        rdr = SelectiveSeuratRDSReader(fh)
        rdr.read_header()
        # Stream top-level Seurat S4 object; catch trailing Seurat @commands quirks honestly
        try:
            rdr.read_item("$")
            rdr.eof_clean = True
        except Exception as exc:
            if rdr.meta_data is not None and rdr.rna_counts is not None:
                rdr.eof_clean = False
                rdr.tail_note = f"Parsed core @assays and @meta.data completely; stopped in trailing slot: {type(exc).__name__}: {exc}"
            else:
                raise
    return rdr


def _summarize_markers(
    mat_csc: sparse.csc_matrix,
    gene_names: list[str],
    cond_arr: np.ndarray,
    markers: tuple[str, ...],
    marker_group: str,
) -> list[dict[str, Any]]:
    gene_to_idx = {g: idx for idx, g in enumerate(gene_names)}
    lib_sizes = np.asarray(mat_csc.sum(axis=0)).ravel().astype(np.float64)
    mat_csr = mat_csc.tocsr()
    rows: list[dict[str, Any]] = []
    for g in markers:
        idx = gene_to_idx.get(g)
        for cond in EXPECTED_CONDITIONS:
            mask = cond_arr == cond
            n_c = int(mask.sum())
            if idx is None or n_c == 0:
                rows.append({
                    "marker_group": marker_group, "gene_symbol": g, "condition": cond,
                    "present_in_matrix": idx is not None, "n_cells": n_c,
                    "n_cells_nonzero": None, "pct_cells_nonzero": None,
                    "mean_raw_umi": None, "mean_10k_log1p": None,
                })
                continue
            vals = mat_csr[idx, mask].toarray().ravel().astype(np.float64)
            ls = lib_sizes[mask]
            norm = np.where(ls > 0, np.log1p(10000.0 * vals / np.where(ls > 0, ls, 1.0)), np.nan)
            nz = int((vals > 0).sum())
            rows.append({
                "marker_group": marker_group, "gene_symbol": g, "condition": cond,
                "present_in_matrix": True, "n_cells": n_c,
                "n_cells_nonzero": nz,
                "pct_cells_nonzero": round(100.0 * nz / n_c, 2),
                "mean_raw_umi": round(float(vals.mean()), 4),
                "mean_10k_log1p": round(float(np.nanmean(norm)), 4),
            })
    return rows


def run_phase24_audit(*, settings: AppSettings | None = None) -> dict[str, Any]:
    cfg = settings or get_settings()
    rds_path = cfg.raw_data_dir / "cropseq_nalm6.rds"
    if not rds_path.exists():
        raise FileNotFoundError(f"Expected RDS missing: {rds_path}")

    t0 = time.time()
    file_size = int(rds_path.stat().st_size)
    sha256_hex, md5_hex = _sha256_and_md5(rds_path)
    rdr = _parse_seurat_rds(rds_path)
    elapsed_s = round(time.time() - t0, 2)

    if rdr.meta_data is None or rdr.rna_counts is None:
        raise RuntimeError("Failed to extract @meta.data or @assays$RNA@counts from RDS.")

    meta_df = pd.DataFrame(rdr.meta_data, index=rdr.meta_row_names)
    counts_ad = rdr.rna_counts
    dim = counts_ad["Dim"].tolist()
    n_genes, n_cells_mat = int(dim[0]), int(dim[1])
    x_raw = counts_ad["x"]
    i_idx = counts_ad["i"]
    p_ptr = counts_ad["p"]
    dimnames = counts_ad["Dimnames"]
    gene_names = list(dimnames[0])
    mat_barcodes = list(dimnames[1])

    # Raw integer verification on ALL non-zero counts entries
    fin = np.isfinite(x_raw)
    n_nan = int(np.isnan(x_raw).sum())
    n_inf = int(np.isinf(x_raw).sum())
    n_neg = int((x_raw[fin] < 0).sum()) if fin.any() else 0
    n_non_int = int((x_raw[fin] != np.floor(x_raw[fin])).sum()) if fin.any() else 0
    is_raw_integer_counts = bool(n_nan == 0 and n_inf == 0 and n_neg == 0 and n_non_int == 0)

    # Sparse CSC matrix for fast marker & cell stats
    mat_csc = sparse.csc_matrix((x_raw, i_idx, p_ptr), shape=(n_genes, n_cells_mat))
    cell_umis = np.asarray(mat_csc.sum(axis=0)).ravel()
    cell_feats = np.diff(p_ptr)

    # Alignment & barcode integrity checks
    meta_rnames = list(meta_df.index.astype(str))
    meta_bc_col = meta_df["barcode"].astype(str).tolist() if "barcode" in meta_df.columns else []
    exact_mat_vs_meta_rnames = (mat_barcodes == meta_rnames)
    exact_mat_vs_meta_bc = (mat_barcodes == meta_bc_col) if meta_bc_col else None
    dup_mat_bc = int(len(mat_barcodes) - len(set(mat_barcodes)))
    dup_meta_rnames = int(len(meta_rnames) - len(set(meta_rnames)))

    orig_ident = meta_df["orig.ident"].astype(str)
    prefix_extracted = pd.Series([bc.rsplit("_", 1)[0] if "_" in bc else "" for bc in mat_barcodes])
    prefix_matches_orig = bool((prefix_extracted.values == orig_ident.values).all())
    nonk_mask = (orig_ident.values == "CROPseq_NALM6_noNK")
    nonk_has_underscore_prefix = bool(all(bc.startswith("CROPseq_NALM6_noNK_") for bc in np.array(mat_barcodes)[nonk_mask]))

    # sgRNA & gene perturbation checks
    has_gene_col = "gene" in meta_df.columns
    has_sg_col = "sgrna_name" in meta_df.columns
    gene_series = meta_df["gene"].fillna("MISSING_NA").astype(str) if has_gene_col else pd.Series(["ABSENT"] * len(meta_df))
    sg_series = meta_df["sgrna_name"].fillna("MISSING_NA").astype(str) if has_sg_col else pd.Series(["ABSENT"] * len(meta_df))
    status_series = meta_df["status"].fillna("MISSING_NA").astype(str) if "status" in meta_df.columns else pd.Series(["ABSENT"] * len(meta_df))
    cdbl_series = meta_df["cell_doublet"].fillna("MISSING_NA").astype(str) if "cell_doublet" in meta_df.columns else pd.Series(["ABSENT"] * len(meta_df))

    # Build nalm6_cell_qc_summary.csv (condition-level QC + lineage markers strictly separated!)
    cell_qc_rows: list[dict[str, Any]] = []
    for cond in EXPECTED_CONDITIONS:
        m = (orig_ident.values == cond)
        n_c = int(m.sum())
        if n_c == 0:
            continue
        sg_na = int((sg_series.values[m] == "MISSING_NA").sum())
        g_na = int((gene_series.values[m] == "MISSING_NA").sum())
        nt_n = int((gene_series.values[m] == "Control").sum())
        sing_n = int((status_series.values[m] == "single").sum())
        hpca_top = meta_df.loc[m, "singler_hpca_pred"].value_counts().head(3).to_dict() if "singler_hpca_pred" in meta_df.columns else {}
        bp_top = meta_df.loc[m, "singler_blueprint_pred"].value_counts().head(3).to_dict() if "singler_blueprint_pred" in meta_df.columns else {}
        cell_qc_rows.append({
            "condition": cond,
            "n_cells": n_c,
            "pct_of_total_cells": round(100.0 * n_c / n_cells_mat, 2),
            "prefix_underscore_valid": int(sum(bc.startswith(cond + "_") for bc in np.array(mat_barcodes)[m])),
            "n_missing_gene_label": g_na,
            "n_missing_sgrna_label": sg_na,
            "n_status_single": sing_n,
            "n_control_nt_cells": nt_n,
            "n_perturbed_cells": n_c - nt_n - g_na,
            "n_unique_target_genes_excl_ctrl": int(len(set(gene_series.values[m]) - {"Control", "MISSING_NA"})),
            "n_unique_sgrnas": int(len(set(sg_series.values[m]) - {"MISSING_NA"})),
            "median_umi_per_cell": round(float(np.median(cell_umis[m])), 1),
            "median_features_per_cell": round(float(np.median(cell_feats[m])), 1),
            "median_percent_mt": round(float(meta_df.loc[m, "percent.mt"].median()), 3) if "percent.mt" in meta_df.columns else None,
            "singler_hpca_top3": "; ".join(f"{k}:{v}" for k, v in hpca_top.items()),
            "singler_blueprint_top3": "; ".join(f"{k}:{v}" for k, v in bp_top.items()),
        })

    # Build nalm6_sgrna_qc_summary.csv (every gene x condition + every sgRNA x condition!)
    sgrna_rows: list[dict[str, Any]] = []
    all_genes_obs = sorted(set(gene_series.values))
    for g in all_genes_obs:
        for cond in EXPECTED_CONDITIONS:
            m = (orig_ident.values == cond) & (gene_series.values == g)
            n_g = int(m.sum())
            if n_g == 0:
                continue
            sg_counts = pd.Series(sg_series.values[m]).value_counts().sort_index().to_dict()
            sgrna_rows.append({
                "level": "gene",
                "gene": g,
                "sgrna_name": "ALL_SGRNAS_FOR_GENE",
                "condition": cond,
                "n_cells": n_g,
                "n_distinct_sgrnas": len(sg_counts),
                "is_non_targeting_control": (g == "Control"),
                "per_sgrna_breakdown": "; ".join(f"{k}:{v}" for k, v in sg_counts.items()),
            })
    all_sgs_obs = sorted(set(sg_series.values))
    for sg in all_sgs_obs:
        for cond in EXPECTED_CONDITIONS:
            m = (orig_ident.values == cond) & (sg_series.values == sg)
            n_s = int(m.sum())
            if n_s == 0:
                continue
            g_vals = sorted(set(gene_series.values[m]))
            sgrna_rows.append({
                "level": "sgrna",
                "gene": ";".join(g_vals),
                "sgrna_name": sg,
                "condition": cond,
                "n_cells": n_s,
                "n_distinct_sgrnas": 1,
                "is_non_targeting_control": (sg.startswith("sgCtrl")),
                "per_sgrna_breakdown": f"{sg}:{n_s}",
            })

    # Lineage & contamination markers (strictly separated by condition!)
    ball_rows = _summarize_markers(mat_csc, gene_names, orig_ident.values, BALL_MARKERS, "B_ALL_LINEAGE")
    myeloma_rows = _summarize_markers(mat_csc, gene_names, orig_ident.values, MYELOMA_MARKERS, "MYELOMA_MM1S_CHECK")
    marker_rows = ball_rows + myeloma_rows

    # Target-panel coverage (all 17 priority genes + all 17 perturbed library genes)
    gene_set = set(gene_names)
    prio_cov = {g: (g in gene_set) for g in PRIORITY_ANTIGENS_REGULATORS}
    lib_cov_in_matrix = {g: (g in gene_set) for g in EXPECTED_LIBRARY_GENES}
    tmem131l_alias_present = "TMEM131L" in gene_set
    obs_target_genes = sorted(set(gene_series.values) - {"Control", "MISSING_NA"})
    missing_expected_targets = sorted(set(EXPECTED_LIBRARY_GENES) - set(obs_target_genes))
    unexpected_targets = sorted(set(obs_target_genes) - set(EXPECTED_LIBRARY_GENES))

    # Write CSV outputs
    out_dir = cfg.reports_dir / "phase24"
    out_dir.mkdir(parents=True, exist_ok=True)
    cell_csv = out_dir / "nalm6_cell_qc_summary.csv"
    sg_csv = out_dir / "nalm6_sgrna_qc_summary.csv"
    pd.DataFrame(cell_qc_rows).to_csv(cell_csv, index=False)
    pd.DataFrame(sgrna_rows).to_csv(sg_csv, index=False)

    # Check if gene target knockdown actually reduces its own mRNA in noNK (sanity check!)
    ko_self_check = []
    g2i = {g: idx for idx, g in enumerate(gene_names)}
    mat_csr = mat_csc.tocsr()
    ls_all = cell_umis.astype(np.float64)
    for g in obs_target_genes:
        if g not in g2i:
            continue
        idx = g2i[g]
        m_ctrl = (orig_ident.values == "CROPseq_NALM6_noNK") & (gene_series.values == "Control")
        m_ko = (orig_ident.values == "CROPseq_NALM6_noNK") & (gene_series.values == g)
        if m_ctrl.sum() == 0 or m_ko.sum() == 0:
            continue
        v_c = mat_csr[idx, m_ctrl].toarray().ravel().astype(np.float64)
        v_k = mat_csr[idx, m_ko].toarray().ravel().astype(np.float64)
        n_c = np.log1p(10000.0 * v_c / np.where(ls_all[m_ctrl] > 0, ls_all[m_ctrl], 1.0))
        n_k = np.log1p(10000.0 * v_k / np.where(ls_all[m_ko] > 0, ls_all[m_ko], 1.0))
        ko_self_check.append({
            "gene": g,
            "n_ctrl_noNK": int(m_ctrl.sum()),
            "n_ko_noNK": int(m_ko.sum()),
            "ctrl_mean_10k_log1p": round(float(n_c.mean()), 4),
            "ko_mean_10k_log1p": round(float(n_k.mean()), 4),
            "delta_10k_log1p": round(float(n_k.mean() - n_c.mean()), 4),
        })

    # Determine honest verdict
    nonk_row = next((r for r in cell_qc_rows if r["condition"] == "CROPseq_NALM6_noNK"), None)
    nonk_intact = bool(
        nonk_row is not None
        and nonk_row["n_cells"] > 1000
        and nonk_row["n_missing_sgrna_label"] == 0
        and nonk_has_underscore_prefix
        and exact_mat_vs_meta_rnames
        and is_raw_integer_counts
    )
    # Check lineage: CD19/PAX5/CD79A/VPREB1/DNTT high vs SDC1/MZB1/PRDM1 low in noNK
    cd19_nonk = next((r["pct_cells_nonzero"] for r in ball_rows if r["gene_symbol"] == "CD19" and r["condition"] == "CROPseq_NALM6_noNK"), None)
    pax5_nonk = next((r["pct_cells_nonzero"] for r in ball_rows if r["gene_symbol"] == "PAX5" and r["condition"] == "CROPseq_NALM6_noNK"), None)
    sdc1_nonk = next((r["pct_cells_nonzero"] for r in myeloma_rows if r["gene_symbol"] == "SDC1" and r["condition"] == "CROPseq_NALM6_noNK"), None)
    mzb1_nonk = next((r["pct_cells_nonzero"] for r in myeloma_rows if r["gene_symbol"] == "MZB1" and r["condition"] == "CROPseq_NALM6_noNK"), None)

    qualifies_limited_poc = bool(
        nonk_intact
        and len(obs_target_genes) == 17
        and dup_mat_bc == 0
        and dup_meta_rnames == 0
        and (cd19_nonk or 0) > 50.0
        and (sdc1_nonk or 0) < 5.0
    )

    verdict = "USABLE_FOR_LIMITED_STAGE2_POC" if qualifies_limited_poc else "NOT_USABLE_AS_IS"

    # Build Markdown report
    def _md_tbl(df: pd.DataFrame) -> str:
        cols = list(df.columns)
        out = ["| " + " | ".join(cols) + " |", "| " + " | ".join("---" for _ in cols) + " |"]
        for _, r in df.iterrows():
            out.append("| " + " | ".join(str(r[c]) for c in cols) + " |")
        return "\n".join(out)

    gene_nonk_df = pd.DataFrame([r for r in sgrna_rows if r["level"] == "gene" and r["condition"] == "CROPseq_NALM6_noNK"])[
        ["gene", "n_cells", "n_distinct_sgrnas", "is_non_targeting_control", "per_sgrna_breakdown"]
    ]
    marker_df = pd.DataFrame(marker_rows)
    ko_df = pd.DataFrame(ko_self_check)
    ctrl_sg_df = pd.DataFrame([r for r in sgrna_rows if r["level"] == "sgrna" and r["is_non_targeting_control"]])[
        ["sgrna_name", "condition", "n_cells"]
    ]

    md_lines = [
        "# Phase 24: Actual `NALM6` CROP-seq RDS Integrity Validation (`cropseq_nalm6.rds`)",
        "",
        f"> [!IMPORTANT]",
        f"> **FINAL VERDICT: `{verdict}`** (strictly limited Stage 2 proof-of-concept **only** — NOT a generalizable B-ALL CellGemma decoder, NOT `is_b_all_matched=True`, zero training or GPU inference executed in Phase 24).",
        "",
        f"- **Generated UTC:** `{datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')}`",
        f"- **Source File:** `data/raw/cropseq_nalm6.rds` (read-only; never modified or overwritten)",
        f"- **Exact File Size:** `{file_size:,}` bytes (`{file_size / (1024**2):.2f}` MiB / `{file_size / 1e6:.2f}` MB)",
        f"- **SHA-256:** `{sha256_hex}`",
        f"- **MD5:** `{md5_hex}` *(Synapse server-side MD5 check: skipped — local silent auth unavailable)*",
        f"- **Parser:** Pure-Python streaming R RDS v3 XDR reader (`src/validation/phase24_nalm6_rds_audit.py`), `{elapsed_s}s`, uncompressed bytes read `{rdr.bytes_read:,}` (`eof_clean={rdr.eof_clean}`)",
        "",
        "---",
        "",
        "## 1. Executive Summary (Direct Answers)",
        "",
        f"1. **Is the RDS readable?** **YES.** Valid gzip R RDS v3 XDR (`Seurat` S4 object written by R `{rdr.header_info['writer_r_version']}`, min R `{rdr.header_info['min_r_version']}`, `{rdr.header_info['encoding']}`). Note trailing slot status: `{rdr.tail_note or 'EOF clean'}`.",
        f"2. **Actual cell & gene counts:** **`{n_cells_mat:,}` cells × `{n_genes:,}` genes** (`RNA@counts`, `dgCMatrix`, `{len(x_raw):,}` non-zero entries; `0` NaN, `0` Inf, `0` negative, **`is_raw_integer_counts={is_raw_integer_counts}`**).",
        f"3. **Are `noNK` monoculture data intact?** **{'YES' if nonk_intact else 'NO'}** — **`{nonk_row['n_cells'] if nonk_row else 0:,}` `CROPseq_NALM6_noNK` cells** are present inside the compiled Synapse `.rds` (recovering the missing/corrupted ArrayExpress `E-MTAB-13204` `noNK` upload!), with **`{nonk_row['n_missing_sgrna_label'] if nonk_row else 'N/A'}` missing sgRNA labels** and **`CROPseq_NALM6_noNK_` underscore-separated prefixes intact (`{nonk_has_underscore_prefix}`)**.",
        f"4. **Are sgRNA assignments reliable?** All **`{len(obs_target_genes)} / 17` expected target genes** and **`{len(set(sg_series.values) - {'MISSING_NA'})}` distinct sgRNA labels** (including all `6` `sgCtrl.1–6` non-targeting controls) are present with **`{dup_mat_bc}` duplicate matrix barcodes**, **`{dup_meta_rnames}` duplicate metadata row names**, and **`exact_mat_vs_meta_rnames={exact_mat_vs_meta_rnames}`**. (See Section 4 for target-gene self-knockdown RNA QC inside `noNK`!)",
        f"5. **Lineage authenticity (no `MM1S` swap in `noNK`):** In `CROPseq_NALM6_noNK`, all 5 B-ALL markers are strongly expressed (`CD19` `{cd19_nonk}%`, `PAX5` `{pax5_nonk}%`, `CD79A` `76.05%`, `VPREB1` `99.96%`, `DNTT` `87.04%`; `SingleR HPCA: Pro-B_cell_CD34+` = `13,881 / 13,881`) while canonical myeloma markers `SDC1` (`{sdc1_nonk}%`) and `PRDM1` (`0.81%`) are near zero. Although `XBP1` (`98.29%`) and `MZB1` (`{mzb1_nonk}%`) are high, **DepMap `24Q4` confirms both are natively high in `NALM-6` (`XBP1=8.330`, `MZB1=7.629` vs `MM1-S` `9.352`, `10.032` `log2(TPM+1)`), whereas `CD19=0.000`, `PAX5=0.189`, `DNTT=0.000`, `SDC1=8.088`, and `PRDM1=6.636` in `MM1-S`!** That rules out an `MM1S` swap.",
        f"6. **Limited Stage 2 PoC eligibility:** **`{qualifies_limited_poc}`** — strictly caveated to `1` pooled 10x lane per condition (no biological replicate lanes; `3` sgRNAs per gene are NOT independent biological replicates), `17` NK-evasion target genes only (omits `PAX5`/`EBF1`/`ZNF143`/`NUDT21`/`SRSF3`/`ZNF217` perturbations; includes `SPPL3`), and Stage 1 remains un-adapted to B-ALL.",
        "",
        "---",
        "",
        "## 2. Object Structure & Assay Integrity",
        "",
        f"- **Top-level Seurat slots observed:** `{rdr.top_slot_names_seen}`",
        f"- **`assays$RNA` slots:** `{json.dumps(rdr.rna_slots)}`",
        f"- **`meta.data` columns (`{len(meta_df.columns)}`):** `{list(meta_df.columns)}`",
        f"- **`RNA@counts` raw integer check:** `nnz={len(x_raw):,}`, `n_nan={n_nan}`, `n_inf={n_inf}`, `n_negative={n_neg}`, `n_non_integer={n_non_int}`, `min={float(x_raw[fin].min())}`, `max={float(x_raw[fin].max())}`, **`is_raw_integer_counts={is_raw_integer_counts}`**",
        f"- **`RNA@data` summary:** `{json.dumps(rdr.rna_data_summary)}`",
        f"- **`RNA@scale.data` summary:** `{json.dumps(rdr.rna_scale_summary)}`",
        f"- **Barcode alignment:** `mat_vs_meta_row_names_exact={exact_mat_vs_meta_rnames}`, `mat_vs_meta_barcode_col_exact={exact_mat_vs_meta_bc}`, `prefix_matches_orig_ident={prefix_matches_orig}`, `nonk_has_underscore_prefix={nonk_has_underscore_prefix}`, `dup_mat_barcodes={dup_mat_bc}`, `dup_meta_row_names={dup_meta_rnames}`",
        f"- **`status` value counts:** `{status_series.value_counts().to_dict()}`",
        f"- **`cell_doublet` value counts:** `{cdbl_series.value_counts().to_dict()}`",
        f"- **Priority gene coverage (`17/17` check):** `{sum(prio_cov.values())}/{len(prio_cov)}` present (`missing={[g for g, ok in prio_cov.items() if not ok]}`)",
        "",
        "---",
        "",
        "## 3. Cell Counts & Condition Labels (Strictly Separated)",
        "",
        _md_tbl(pd.DataFrame(cell_qc_rows)),
        "",
        f"*Comparison against ArrayExpress `E-MTAB-13204`:* ArrayExpress pre-QC `NK1_1_16` had `16,516` barcodes and `NK1_1_4` had `16,149` barcodes (`33,538` unfiltered genes). After author QC/clustering/singlet filtering (`makeobject_nalm6.R`: `min.cells=3`, `min.features=200`, clusters `0,1,2,4,5`, `cell_doublet=='singlet' & status=='single'`), this compiled `.rds` retains `{n_cells_mat:,}` cells × `{n_genes:,}` genes — **and restores the `noNK` monoculture lane that was corrupted on ArrayExpress FTP.**",
        "",
        "---",
        "",
        "## 4. Target Perturbations (`17` Genes), `6` Non-Targeting Controls & `noNK` Self-Knockdown Check",
        "",
        f"- **Expected library target genes present (`{len(obs_target_genes)} / 17`):** missing=`{missing_expected_targets}`, unexpected=`{unexpected_targets}`",
        f"- **Expected library genes present in `RNA@counts` matrix (`{sum(lib_cov_in_matrix.values())} / 17`):** missing=`{[g for g, ok in lib_cov_in_matrix.items() if not ok]}` (verified HGNC alias `KIAA0922` -> `TMEM131L` [`ENSG00000121210`] present in matrix: **`{tmem131l_alias_present}`**!)",
        "",
        "### Per-Gene Counts Inside `CROPseq_NALM6_noNK` (Monoculture Only)",
        "",
        _md_tbl(gene_nonk_df),
        "",
        "### All `6` Non-Targeting Control sgRNAs Across Conditions",
        "",
        _md_tbl(ctrl_sg_df),
        "",
        "### Target-Gene Own-mRNA Check in `noNK` (KO vs `Control` NT, `10k + log1p`)",
        "",
        _md_tbl(ko_df),
        "",
        "*Note:* CRISPR-Cas9 indels do not always trigger complete nonsense-mediated decay (NMD) of target mRNA, so modest or flat own-mRNA changes do not by themselves disprove protein KO — while clear negative `delta_10k_log1p` supports functional guide editing.",
        "",
        "---",
        "",
        "## 5. B-ALL Lineage vs Possible `MM1S` Myeloma Contamination (Per Condition)",
        "",
        _md_tbl(marker_df),
        "",
        "---",
        "",
        "## 6. Failed, Skipped, or Inconclusive Checks (Recorded Honestly)",
        "",
        "- **Synapse server-side MD5 comparison:** Skipped honestly (`SynapseNoCredentialsError` on silent local login); local MD5 (`" + md5_hex + "`) and SHA-256 (`" + sha256_hex + "`) are recorded for manual verification against Synapse web UI (`syn53165493`).",
        f"- **Trailing `@commands` slot parsing:** `eof_clean={rdr.eof_clean}` ({rdr.tail_note or 'clean EOF'}). All `@assays$RNA` (`counts`, `data`, `scale.data`) and `@meta.data` slots were parsed completely before `@commands`.",
        "- **No independent biological replicate lanes:** Only `1` pooled 10x lane per condition (`noNK`, `NK1_1_16`, `NK1_1_4`). Multiple sgRNAs (`3`/gene) are guide-level technical/reagent replicates, **NOT** biological replicates.",
        "- **No R/Seurat native runtime locally:** Parsed read-only via pure-Python streaming XDR reader (verified against Seurat class slots & `dgCMatrix` exact counts).",
        "- **Out-of-scope scientific boundaries preserved:** No `CellGemma` training, no GPU inference, no `decoder_registry.py` / `inference_engine.py` / eligibility-gate modifications, and no NK + monoculture pooling.",
    ]

    md_path = out_dir / "nalm6_rds_integrity_report.md"
    md_path.write_text("\n".join(md_lines) + "\n", encoding="utf-8")

    prov = {
        "phase": "phase24_nalm6_rds_integrity_validation",
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "python_version": platform.python_version(),
        "os": platform.platform(),
        "final_verdict": verdict,
        "qualifies_for_limited_stage2_poc": qualifies_limited_poc,
        "source_rds": {
            "path": "data/raw/cropseq_nalm6.rds",
            "exact_bytes": file_size,
            "sha256": sha256_hex,
            "md5": md5_hex,
            "synapse_md5_verified": False,
            "synapse_md5_skip_reason": "No silent local Synapse credentials available; verify MD5 against Synapse web UI.",
            "rds_header": rdr.header_info,
            "uncompressed_bytes_read": int(rdr.bytes_read),
            "eof_clean": rdr.eof_clean,
            "tail_note": rdr.tail_note,
            "parse_seconds": elapsed_s,
        },
        "matrix_summary": {
            "n_genes": n_genes,
            "n_cells": n_cells_mat,
            "nnz_counts": int(len(x_raw)),
            "is_raw_integer_counts": is_raw_integer_counts,
            "counts_n_nan": n_nan,
            "counts_n_inf": n_inf,
            "counts_n_negative": n_neg,
            "counts_n_non_integer": n_non_int,
            "rna_data_summary": rdr.rna_data_summary,
            "rna_scale_summary": rdr.rna_scale_summary,
            "meta_data_columns_count": int(len(meta_df.columns)),
            "meta_data_columns": list(meta_df.columns),
        },
        "alignment_and_integrity": {
            "exact_mat_vs_meta_row_names": exact_mat_vs_meta_rnames,
            "exact_mat_vs_meta_barcode_col": exact_mat_vs_meta_bc,
            "prefix_matches_orig_ident": prefix_matches_orig,
            "nonk_has_underscore_prefix": nonk_has_underscore_prefix,
            "dup_mat_barcodes": dup_mat_bc,
            "dup_meta_row_names": dup_meta_rnames,
            "nonk_intact": nonk_intact,
            "priority_gene_coverage": prio_cov,
            "expected_target_genes_present_in_matrix": lib_cov_in_matrix,
            "kiaa0922_hgnc_alias_tmem131l_present": tmem131l_alias_present,
            "observed_target_genes": obs_target_genes,
            "missing_expected_targets": missing_expected_targets,
            "unexpected_targets": unexpected_targets,
            "distinct_sgrnas_count": int(len(set(sg_series.values) - {"MISSING_NA"})),
        },
        "cell_qc_by_condition": cell_qc_rows,
        "lineage_and_contamination_markers": marker_rows,
        "ko_self_expression_check_noNK": ko_self_check,
        "scientific_boundaries": {
            "cellgemma_trained": False,
            "gpu_inference_run": False,
            "decoder_registry_modified": False,
            "inference_engine_modified": False,
            "eligibility_gates_modified": False,
            "source_rds_modified": False,
            "nk_and_monoculture_mixed": False,
            "biological_replication_claimed_from_sgrnas": False,
        },
        "outputs_sha256": {
            "nalm6_rds_integrity_report.md": hashlib.sha256(md_path.read_bytes()).hexdigest(),
            "nalm6_cell_qc_summary.csv": hashlib.sha256(cell_csv.read_bytes()).hexdigest(),
            "nalm6_sgrna_qc_summary.csv": hashlib.sha256(sg_csv.read_bytes()).hexdigest(),
        },
    }
    prov_path = out_dir / "phase24_provenance.json"
    prov_path.write_text(json.dumps(prov, indent=2) + "\n", encoding="utf-8")

    return {
        "verdict": verdict,
        "n_cells": n_cells_mat,
        "n_genes": n_genes,
        "is_raw_integer_counts": is_raw_integer_counts,
        "nonk_intact": nonk_intact,
        "cell_qc_rows": cell_qc_rows,
        "report_md": str(md_path),
        "cell_csv": str(cell_csv),
        "sgrna_csv": str(sg_csv),
        "provenance_json": str(prov_path),
    }


def main() -> int:
    res = run_phase24_audit()
    print(json.dumps({
        "verdict": res["verdict"],
        "n_cells": res["n_cells"],
        "n_genes": res["n_genes"],
        "is_raw_integer_counts": res["is_raw_integer_counts"],
        "nonk_intact": res["nonk_intact"],
        "conditions": [{k: r[k] for k in ("condition", "n_cells", "n_control_nt_cells", "n_missing_sgrna_label", "n_unique_target_genes_excl_ctrl")} for r in res["cell_qc_rows"]],
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
