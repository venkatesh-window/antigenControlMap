"""Immutable wet-lab CSV ingestion, schema validation, FK checks, and SHA-256 verification."""

from __future__ import annotations

import hashlib
import re
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import pandas as pd

from .schemas import (
    ALLOWED_PROVENANCE_CLASSES,
    INPUT_FILE_SCHEMAS,
    FileSchema,
    canonical_cell_line,
    normalize_condition_role,
    parse_et_ratio,
)

SHA256_HEX_RE = re.compile(r"^[0-9a-fA-F]{64}$")
TRUE_STRS = frozenset({"true", "1", "yes", "y", "pass"})
FALSE_STRS = frozenset({"false", "0", "no", "n", "fail"})


class IngestionError(ValueError):
    """Raised when strict Phase 37 experimental-data ingestion fails validation."""

    def __init__(self, errors: list[str]) -> None:
        self.errors = list(errors)
        joined = "\n  - ".join(self.errors)
        super().__init__(f"Phase 37 ingestion rejected ({len(self.errors)} error(s)):\n  - {joined}")


@dataclass
class IngestedPackage:
    """Validated immutable package returned by :func:`ingest_experimental_package`."""

    input_dir: str
    data_provenance_class: str
    ingested_utc: str
    status: str  # "VALID" or "REJECTED"
    tables: dict[str, pd.DataFrame] = field(default_factory=dict)
    file_records: list[dict[str, Any]] = field(default_factory=list)
    errors: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
    sha256_verified: bool = False
    cart_available: bool = False

    @property
    def is_valid(self) -> bool:
        return self.status == "VALID" and not self.errors


def compute_file_sha256(path: Path) -> str:
    """Stream-compute lowercase SHA-256 hex digest without modifying ``path``."""
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_sha256sums_file(sha256_file: Path) -> dict[str, str]:
    """Parse standard ``<sha256>  <filename>`` lines into a filename -> digest dict."""
    expected: dict[str, str] = {}
    for lineno, raw_line in enumerate(sha256_file.read_text(encoding="utf-8").splitlines(), start=1):
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split(maxsplit=1)
        if len(parts) != 2:
            raise IngestionError([f"{sha256_file.name}:{lineno}: malformed SHA-256 line '{line}'"])
        digest, fname = parts[0].strip().lower(), parts[1].strip().lstrip("*").replace("\\", "/")
        if not SHA256_HEX_RE.match(digest):
            raise IngestionError([f"{sha256_file.name}:{lineno}: invalid 64-hex SHA-256 '{digest}'"])
        expected[fname] = digest
    return expected


def verify_sha256_manifest(
    input_dir: Path,
    expected_sha256: dict[str, str] | None = None,
    sha256_file: Path | None = None,
) -> tuple[bool, list[str], dict[str, str]]:
    """Verify SHA-256 checksums for files inside ``input_dir`` without altering any file."""
    checks: dict[str, str] = {}
    if sha256_file is not None:
        if not sha256_file.exists():
            return False, [f"SHA-256 manifest file not found: {sha256_file}"], {}
        checks.update(parse_sha256sums_file(sha256_file))
    if expected_sha256:
        for k, v in expected_sha256.items():
            checks[k.replace("\\", "/")] = str(v).strip().lower()

    if not checks:
        return False, [], {}

    errors: list[str] = []
    verified_map: dict[str, str] = {}
    for rel_name, exp_hash in sorted(checks.items()):
        if not SHA256_HEX_RE.match(exp_hash):
            errors.append(f"Expected SHA-256 for '{rel_name}' is not valid 64-hex: '{exp_hash}'")
            continue
        fp = input_dir / rel_name
        if not fp.exists():
            errors.append(f"Hashed file missing from input directory: '{rel_name}'")
            continue
        actual_hash = compute_file_sha256(fp)
        verified_map[rel_name] = actual_hash
        if actual_hash != exp_hash:
            errors.append(
                f"SHA-256 mismatch for '{rel_name}': expected {exp_hash}, observed {actual_hash}"
            )
    return len(errors) == 0, errors, verified_map


def _coerce_bool_series(series: pd.Series, col: str, fname: str, errors: list[str]) -> pd.Series:
    out: list[Any] = []
    for idx, val in series.items():
        if pd.isna(val) or str(val).strip() == "":
            out.append(pd.NA)
            continue
        if isinstance(val, bool):
            out.append(val)
            continue
        low = str(val).strip().lower()
        if low in TRUE_STRS:
            out.append(True)
        elif low in FALSE_STRS:
            out.append(False)
        else:
            errors.append(f"{fname} row {idx + 2} col '{col}': invalid boolean '{val}' (use True/False)")
            out.append(pd.NA)
    return pd.Series(out, index=series.index, dtype="boolean")


def _coerce_numeric_series(
    series: pd.Series,
    col: str,
    fname: str,
    errors: list[str],
    *,
    is_int: bool = False,
) -> pd.Series:
    out: list[float] = []
    for idx, val in series.items():
        if pd.isna(val):
            out.append(float("nan"))
            continue
        s = str(val).strip()
        if s == "" or s.lower() in {"nan", "na", "nd", "none", "undetermined"}:
            out.append(float("nan"))
            continue
        try:
            num = float(s)
        except ValueError:
            errors.append(f"{fname} row {idx + 2} col '{col}': non-numeric value '{val}'")
            out.append(float("nan"))
            continue
        if is_int and not num.is_integer():
            errors.append(f"{fname} row {idx + 2} col '{col}': expected integer, got '{val}'")
        out.append(num)
    return pd.Series(out, index=series.index, dtype="float64")


def _validate_value_ranges(key: str, df: pd.DataFrame, fname: str, errors: list[str], warnings: list[str]) -> None:
    if df.empty:
        warnings.append(f"{fname}: file contains header only (0 data rows).")
        return

    def check_bounds(col: str, lo: float | None, hi: float | None, label: str = "") -> None:
        if col not in df.columns:
            return
        vals = df[col].dropna()
        if vals.empty:
            return
        if lo is not None and (vals < lo).any():
            bad_rows = [int(i) + 2 for i in vals[vals < lo].index[:5]]
            errors.append(f"{fname} col '{col}': value < {lo} {label} at row(s) {bad_rows}")
        if hi is not None and (vals > hi).any():
            bad_rows = [int(i) + 2 for i in vals[vals > hi].index[:5]]
            errors.append(f"{fname} col '{col}': value > {hi} {label} at row(s) {bad_rows}")

    if key == "sample_tracking_log":
        check_bounds("passage", 0, 200, "passage")
        check_bounds("dose_nM", 0, 1e6, "nM")
        check_bounds("time_h", 0, 720, "hours")
        check_bounds("washout_h", 0, 720, "hours")
        check_bounds("dmso_pct", 0, 5.0, "% v/v")
        if (df["dmso_pct"].dropna() > 0.1).any():
            warnings.append(f"{fname}: one or more rows report dmso_pct > 0.1% v/v (exceeds Phase 36 guideline).")

    elif key == "rna_rtqpcr_results":
        for cq_col in ("tech_rep_cq_1", "tech_rep_cq_2", "tech_rep_cq_3", "mean_cq", "ref_geomean_cq"):
            check_bounds(cq_col, 0.0, 60.0, "Cq")
        check_bounds("sd_cq", 0.0, 30.0, "Cq SD")

    elif key == "surface_flow_results":
        check_bounds("live_singlet_events", 0, 1e8, "events")
        check_bounds("pct_positive_fmo", 0.0, 100.0, "%")
        check_bounds("gmfi_raw", 0.0, None, "MFI")
        check_bounds("median_fsc_a", 0.0, None, "FSC-A")
        for idx, digest in df["fcs_sha256"].items():
            if pd.isna(digest) or str(digest).strip() == "":
                warnings.append(f"{fname} row {idx + 2}: missing fcs_sha256.")
            elif not SHA256_HEX_RE.match(str(digest).strip()):
                errors.append(f"{fname} row {idx + 2} col 'fcs_sha256': invalid 64-hex digest '{digest}'")

    elif key == "cell_health_results":
        check_bounds("ctg_pct_vehicle", 0.0, 300.0, "% of vehicle")
        check_bounds("annv_neg_7aad_neg_pct", 0.0, 100.0, "%")
        check_bounds("early_apop_pct", 0.0, 100.0, "%")
        check_bounds("late_apop_pct", 0.0, 100.0, "%")
        check_bounds("live_cells_per_ml", 0.0, None, "cells/mL")
        check_bounds("proliferation_ratio_vs_veh", 0.0, None, "ratio")

    elif key == "cart_cytotoxicity_results":
        check_bounds("car_transduction_pct", 0.0, 100.0, "%")
        check_bounds("coculture_h", 0.0, 240.0, "hours")
        check_bounds("pct_specific_lysis", -50.0, 100.0, "%")
        check_bounds("ifng_pg_ml", 0.0, None, "pg/mL")
        check_bounds("il2_pg_ml", 0.0, None, "pg/mL")
        for idx, raw_et in df["et_ratio"].items():
            parsed = parse_et_ratio(raw_et)
            if parsed is None or parsed < 0:
                errors.append(f"{fname} row {idx + 2} col 'et_ratio': invalid E:T ratio '{raw_et}'")


def _check_primary_keys(schema: FileSchema, df: pd.DataFrame, errors: list[str]) -> None:
    if df.empty or not schema.primary_key:
        return
    dup_mask = df.duplicated(subset=list(schema.primary_key), keep=False)
    if dup_mask.any():
        bad_rows = [int(i) + 2 for i in df[dup_mask].index[:10]]
        errors.append(
            f"{schema.filename}: duplicate record(s) on primary key {schema.primary_key} at row(s) {bad_rows}"
        )


def _check_foreign_keys_and_groups(
    tables: dict[str, pd.DataFrame],
    errors: list[str],
    warnings: list[str],
) -> None:
    track = tables.get("sample_tracking_log")
    if track is None or track.empty:
        return
    valid_sids = set(track["sample_id"].dropna().astype(str).str.strip())
    track_lookup = track.assign(_sid=track["sample_id"].astype(str).str.strip()).set_index("_sid")

    for key, df in tables.items():
        if key == "sample_tracking_log" or df.empty:
            continue
        fname = INPUT_FILE_SCHEMAS[key].filename
        sids = df["sample_id"].fillna("").astype(str).str.strip()
        missing_fk = sorted({s for s in sids if s not in valid_sids})
        if missing_fk:
            errors.append(
                f"{fname}: sample_id(s) not present in sample_tracking_log.csv: {missing_fk[:10]}"
            )
            continue
        # Verify bio_rep_id, cell_line, and pairing_id match master sample tracking log
        for idx, row in df.iterrows():
            sid = str(row["sample_id"]).strip()
            trow = track_lookup.loc[sid]
            if canonical_cell_line(row["cell_line"]) != canonical_cell_line(trow["cell_line"]):
                errors.append(
                    f"{fname} row {idx + 2}: cell_line '{row['cell_line']}' disagrees with tracking log "
                    f"'{trow['cell_line']}' for sample_id '{sid}'"
                )
            if str(row["bio_rep_id"]).strip() != str(trow["bio_rep_id"]).strip():
                errors.append(
                    f"{fname} row {idx + 2}: bio_rep_id '{row['bio_rep_id']}' disagrees with tracking log "
                    f"'{trow['bio_rep_id']}' for sample_id '{sid}'"
                )
            if str(row["pairing_id"]).strip() != str(trow["pairing_id"]).strip():
                errors.append(
                    f"{fname} row {idx + 2}: pairing_id '{row['pairing_id']}' disagrees with tracking log "
                    f"'{trow['pairing_id']}' for sample_id '{sid}'"
                )

        # Backfill condition_role and is_ko_neg_target from master tracking log when absent (e.g., CAR-T Template B)
        if "condition_role" not in df.columns:
            df["condition_role"] = sids.map(lambda s: track_lookup.loc[s, "condition_role"])
        if "condition" not in df.columns:
            df["condition"] = sids.map(lambda s: track_lookup.loc[s, "condition"])
        if "is_ko_neg_target" not in df.columns and "is_ko_neg_target" in track_lookup.columns:
            df["is_ko_neg_target"] = sids.map(lambda s: track_lookup.loc[s, "is_ko_neg_target"])

    # Check non-empty biological replicate IDs and experimental groups per cell line
    empty_br = track["bio_rep_id"].isna() | (track["bio_rep_id"].astype(str).str.strip() == "")
    if empty_br.any():
        bad_rows = [int(i) + 2 for i in track[empty_br].index[:5]]
        errors.append(f"sample_tracking_log.csv: empty bio_rep_id at row(s) {bad_rows}")

    for cl, grp in track.groupby("cell_line_canon"):
        # Skip WT drug-arm group checks for dedicated isogenic KO-NEG specificity control targets
        is_ko_grp = (
            ("KO-NEG" in str(cl).upper() or "KO_NEG" in str(cl).upper())
            or ("is_ko_neg_target" in grp.columns and grp["is_ko_neg_target"].fillna(False).astype(bool).all())
        )
        if is_ko_grp:
            continue
        roles = set(grp["condition_role"].tolist())
        if "VEHICLE" not in roles:
            errors.append(f"sample_tracking_log.csv: cell_line '{cl}' is missing matched VEHICLE control group.")
        if "PANOBINOSTAT" not in roles:
            errors.append(f"sample_tracking_log.csv: cell_line '{cl}' is missing PANOBINOSTAT treatment group.")
        if "UNTREATED" not in roles:
            warnings.append(f"sample_tracking_log.csv: cell_line '{cl}' has no UNTREATED baseline group.")


def ingest_experimental_package(
    input_dir: Path | str,
    *,
    data_provenance_class: str,
    expected_sha256: dict[str, str] | None = None,
    sha256_file: Path | str | None = None,
    strict: bool = True,
) -> IngestedPackage:
    """Read and validate a Phase 36/37 experimental return directory without mutating inputs."""
    ts = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    in_path = Path(input_dir)
    errors: list[str] = []
    warnings: list[str] = []

    if data_provenance_class not in ALLOWED_PROVENANCE_CLASSES:
        raise IngestionError([
            f"Invalid data_provenance_class '{data_provenance_class}'. "
            f"Must be one of {sorted(ALLOWED_PROVENANCE_CLASSES)}."
        ])

    if not in_path.exists() or not in_path.is_dir():
        pkg = IngestedPackage(
            input_dir=str(in_path),
            data_provenance_class=data_provenance_class,
            ingested_utc=ts,
            status="REJECTED",
            errors=[f"Input directory does not exist or is not a directory: {in_path}"],
        )
        if strict:
            raise IngestionError(pkg.errors)
        return pkg

    # Auto-detect sha256sums.txt if caller did not specify one
    resolved_sha_file = Path(sha256_file) if sha256_file is not None else (
        in_path / "sha256sums.txt" if (in_path / "sha256sums.txt").exists() else None
    )
    sha_verified, sha_errors, _ = verify_sha256_manifest(
        in_path,
        expected_sha256=expected_sha256,
        sha256_file=resolved_sha_file,
    )
    errors.extend(sha_errors)
    if not expected_sha256 and resolved_sha_file is None:
        warnings.append("No sha256sums.txt or expected_sha256 map provided; hashes recorded without external comparison.")

    tables: dict[str, pd.DataFrame] = {}
    file_records: list[dict[str, Any]] = []

    for key, schema in INPUT_FILE_SCHEMAS.items():
        fp = in_path / schema.filename
        if not fp.exists():
            rec = {
                "table_key": key,
                "filename": schema.filename,
                "required": schema.required,
                "status": "MISSING_REQUIRED" if schema.required else "ABSENT_OPTIONAL",
                "bytes": 0,
                "sha256": None,
                "rows": 0,
                "ingested_utc": ts,
            }
            file_records.append(rec)
            if schema.required:
                errors.append(f"Missing required experimental input file: {schema.filename}")
            else:
                warnings.append(f"Optional file absent: {schema.filename} (Tier D CAR-T validation unavailable).")
            continue

        digest = compute_file_sha256(fp)
        fsize = fp.stat().st_size
        try:
            df = pd.read_csv(fp, dtype=str, keep_default_na=True)
        except Exception as exc:
            errors.append(f"Failed to parse CSV '{schema.filename}': {exc}")
            file_records.append({
                "table_key": key,
                "filename": schema.filename,
                "required": schema.required,
                "status": "PARSE_ERROR",
                "bytes": fsize,
                "sha256": digest,
                "rows": 0,
                "ingested_utc": ts,
            })
            continue

        # Mandatory column check
        missing_cols = [c for c in schema.mandatory_columns if c not in df.columns]
        if missing_cols:
            errors.append(f"{schema.filename}: missing mandatory column(s): {missing_cols}")
            file_records.append({
                "table_key": key,
                "filename": schema.filename,
                "required": schema.required,
                "status": "SCHEMA_ERROR",
                "bytes": fsize,
                "sha256": digest,
                "rows": int(len(df)),
                "ingested_utc": ts,
            })
            continue

        # Coerce types without modifying raw disk file
        for col in schema.numeric_columns:
            if col in df.columns:
                df[col] = _coerce_numeric_series(df[col], col, schema.filename, errors, is_int=False)
        for col in schema.integer_columns:
            if col in df.columns:
                df[col] = _coerce_numeric_series(df[col], col, schema.filename, errors, is_int=True)
        for col in schema.boolean_columns:
            if col in df.columns:
                df[col] = _coerce_bool_series(df[col], col, schema.filename, errors)

        # Standardize helper columns (keeping raw values intact)
        if "cell_line" in df.columns:
            df["cell_line_canon"] = df["cell_line"].map(canonical_cell_line)
        if "condition" in df.columns:
            df["condition_role"] = df["condition"].map(normalize_condition_role)
        if "gene_symbol" in df.columns:
            df["gene_symbol_canon"] = df["gene_symbol"].astype(str).str.strip().str.upper()
        if "target_antigen" in df.columns:
            df["target_antigen_canon"] = df["target_antigen"].astype(str).str.strip().str.upper()
        if "effector_type" in df.columns:
            df["effector_type_canon"] = df["effector_type"].astype(str).str.strip().str.upper()
        if "et_ratio" in df.columns:
            df["et_ratio_num"] = df["et_ratio"].map(parse_et_ratio)

        # Optional metadata booleans on surface flow / cart
        for opt_b in (
            "viability_dye_gated",
            "singlet_gated",
            "fmo_control_present",
            "isotype_control_present",
            "ab_pos_control_pass",
            "ko_neg_control_pass",
            "compensation_applied",
            "mesf_calibration_performed",
            "is_ko_neg_target",
            "washout_supernatant_safe",
        ):
            if opt_b in df.columns:
                df[opt_b] = _coerce_bool_series(df[opt_b], opt_b, schema.filename, errors)

        _validate_value_ranges(key, df, schema.filename, errors, warnings)
        _check_primary_keys(schema, df, errors)

        tables[key] = df
        file_records.append({
            "table_key": key,
            "filename": schema.filename,
            "required": schema.required,
            "status": "LOADED",
            "bytes": int(fsize),
            "sha256": digest,
            "rows": int(len(df)),
            "ingested_utc": ts,
        })

    if "sample_tracking_log" in tables:
        _check_foreign_keys_and_groups(tables, errors, warnings)

    status = "VALID" if not errors else "REJECTED"
    pkg = IngestedPackage(
        input_dir=str(in_path),
        data_provenance_class=data_provenance_class,
        ingested_utc=ts,
        status=status,
        tables=tables,
        file_records=file_records,
        errors=errors,
        warnings=warnings,
        sha256_verified=sha_verified,
        cart_available="cart_cytotoxicity_results" in tables and not tables["cart_cytotoxicity_results"].empty,
    )
    if strict and not pkg.is_valid:
        raise IngestionError(pkg.errors)
    return pkg
