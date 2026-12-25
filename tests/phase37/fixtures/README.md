# Phase 37 Synthetic Test Fixtures (`NOT REAL EXPERIMENTAL DATA`)

**CRITICAL NOTICE:** Every file or package generated inside `tests/phase37/fixtures/` or by `tests/phase37/fixture_builder.py` is a **100% synthetic software-testing fixture (`data_provenance_class = SYNTHETIC_TEST_FIXTURE`)**.

- These fixtures contain **zero** real wet-lab measurements, **zero** biological discoveries, and **zero** experimental validation of `Panobinostat -> CD22` or `Panobinostat -> MS4A1`.
- Synthetic outputs must **never** be copied into `data/experimental/` or `reports/phase37/runtime_real_run/`.
- `src/pipeline/phase37/runner.py` explicitly rejects `SYNTHETIC_TEST_FIXTURE` inside the real-data dashboard view (`BLOCKED_NON_REAL_DATA`) and marks all generated figures with the watermark `SYNTHETIC TEST FIXTURE — NOT EXPERIMENTAL DATA`.
