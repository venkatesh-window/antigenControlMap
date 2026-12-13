"""Tests for configuration loading, zero-budget constraints, and Git hygiene."""


from config.settings import PROJECT_ROOT, get_settings, load_project_config


def test_project_config_structure():
    cfg = load_project_config()
    assert cfg["project"]["name"] == "CellGemma Antigen Control Map"
    assert cfg["project"]["budget_limit"] == 0
    assert cfg["project"]["initial_focus"]["target_antigen"] == "CD19"

    future_symbols = {item["symbol"] for item in cfg["project"]["future_antigens"]}
    assert {"CD22", "CD20", "CD79A"}.issubset(future_symbols)

    assert len(cfg["pillars"]) == 6
    pillar_numbers = [p["number"] for p in cfg["pillars"]]
    assert pillar_numbers == [1, 2, 3, 4, 5, 6]

    assert cfg["registry"]["suitability_levels"] == ["HIGH", "MEDIUM", "LOW", "UNSUITABLE"]
    assert cfg["cellgemma"]["inference_implemented"] is False


def test_settings_paths_resolve_without_paid_keys():
    settings = get_settings()
    assert settings.project_root == PROJECT_ROOT
    assert settings.registry_csv_path.name == "dataset_registry.csv"
    assert settings.registry_json_path.name == "dataset_registry.json"
    assert settings.registry_summary_path.name == "dataset_summary.md"


def test_gitignore_excludes_sensitive_and_large_files():
    gitignore = (PROJECT_ROOT / ".gitignore").read_text(encoding="utf-8")
    required_patterns = [
        ".env",
        ".venv/",
        "__pycache__/",
        ".pytest_cache/",
        "data/raw/",
        "data/processed/",
        "*.safetensors",
        "*.h5ad",
    ]
    for pattern in required_patterns:
        assert pattern in gitignore, f"Expected {pattern!r} in .gitignore"
