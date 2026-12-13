"""Centralized application and filesystem settings for CellGemma Antigen Control Map."""

from __future__ import annotations

import os
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import yaml
from dotenv import load_dotenv

PROJECT_ROOT: Path = Path(__file__).resolve().parent.parent
load_dotenv(PROJECT_ROOT / ".env", override=False)


@dataclass(frozen=True)
class AppSettings:
    """Resolved runtime paths and API settings without mandatory paid services."""

    project_root: Path
    config_path: Path
    raw_data_dir: Path
    processed_data_dir: Path
    registry_dir: Path
    reports_dir: Path
    docs_dir: Path
    ncbi_email: str
    ncbi_tool: str
    ncbi_api_key: str | None
    request_timeout_seconds: int
    ncbi_rate_limit_seconds: float
    registry_csv_path: Path
    registry_json_path: Path
    registry_summary_path: Path


def _resolve_dir(env_name: str, default_relative: str) -> Path:
    raw = os.getenv(env_name, "").strip()
    candidate = Path(raw) if raw else PROJECT_ROOT / default_relative
    if not candidate.is_absolute():
        candidate = PROJECT_ROOT / candidate
    return candidate


def load_project_config(config_path: Path | None = None) -> dict[str, Any]:
    """Load and validate the YAML project configuration."""
    target = config_path or (PROJECT_ROOT / "config" / "project_config.yaml")
    if not target.exists():
        raise FileNotFoundError(f"Project configuration file not found: {target}")
    with target.open("r", encoding="utf-8") as handle:
        data = yaml.safe_load(handle)
    if not isinstance(data, dict):
        raise ValueError(f"Invalid YAML root in {target}: expected a mapping.")
    required_keys = {"project", "phases", "pillars", "registry", "cellgemma"}
    missing = required_keys - set(data.keys())
    if missing:
        raise ValueError(f"Missing required keys in project_config.yaml: {sorted(missing)}")
    return data


def get_settings() -> AppSettings:
    """Build resolved AppSettings from environment variables and defaults."""
    raw_dir = _resolve_dir("RAW_DATA_DIR", "data/raw")
    processed_dir = _resolve_dir("PROCESSED_DATA_DIR", "data/processed")
    registry_dir = _resolve_dir("REGISTRY_DIR", "data/registry")
    reports_dir = _resolve_dir("REPORTS_DIR", "reports")
    docs_dir = PROJECT_ROOT / "docs"

    ncbi_api_key = os.getenv("NCBI_API_KEY", "").strip() or None
    rate_limit = 0.15 if ncbi_api_key else 0.40

    return AppSettings(
        project_root=PROJECT_ROOT,
        config_path=PROJECT_ROOT / "config" / "project_config.yaml",
        raw_data_dir=raw_dir,
        processed_data_dir=processed_dir,
        registry_dir=registry_dir,
        reports_dir=reports_dir,
        docs_dir=docs_dir,
        ncbi_email=os.getenv("NCBI_EMAIL", "researcher@example.org").strip(),
        ncbi_tool=os.getenv("NCBI_TOOL", "cellgemma_antigen_control_map").strip(),
        ncbi_api_key=ncbi_api_key,
        request_timeout_seconds=int(os.getenv("REQUEST_TIMEOUT_SECONDS", "20")),
        ncbi_rate_limit_seconds=rate_limit,
        registry_csv_path=registry_dir / "dataset_registry.csv",
        registry_json_path=registry_dir / "dataset_registry.json",
        registry_summary_path=registry_dir / "dataset_summary.md",
    )


def ensure_directories(settings: AppSettings | None = None) -> AppSettings:
    """Create standard local directories if they do not exist."""
    cfg = settings or get_settings()
    for folder in (
        cfg.raw_data_dir,
        cfg.processed_data_dir,
        cfg.registry_dir,
        cfg.reports_dir,
        cfg.docs_dir,
    ):
        folder.mkdir(parents=True, exist_ok=True)
    return cfg
