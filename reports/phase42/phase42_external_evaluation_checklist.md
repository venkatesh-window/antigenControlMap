# Phase 42 — External Technical Evaluation Checklist

| # | Evaluation Check | Verification Method | Expected Result |
| ---: | --- | --- | --- |
| `1` | Clean CPU-only install | `python -m venv .venv && pip install -r requirements.txt` | Zero install errors; no GPU/PyTorch required |
| `2` | Full automated regression suite | `pytest -q` | All tests pass (`0` failures; `1` benign pre-existing SciPy warning) |
| `3` | Phase 29 exact invariants | Check `reports/phase29/` CSVs & Explorer KPI strip | `296` total (`285` queue + `11` watchlist), `HIGH=0`, `MODERATE=2`, `LOW=224`, `INSUFFICIENT_EVIDENCE=70`, `w=0.0` |
| `4` | Leading scores & caveats | Filter `Panobinostat` in Tab 1 + inspect Tab 2 | `CD22=0.355` (Welch `0.1760`), `MS4A1=0.355` (Welch `0.0247`), `Dex->CD33=0.120` (`LOW`) |
| `5` | Watchlist isolation | Open Tab 3 | `Malt1-Mi2` (`5` rows), `Dex->CD19/CD22`, `CD276` cautions, `Pano->CD33` quarantined outside queue |
| `6` | Modality separation & safety | Open Tab 2 & Tab 5 | RNA, baseline surface, total lysate, post-tx surface, `GTEx TPM`, `HPA nTPM`, `DepMap CN`, `GSE302493` AbSeq kept separate; `BASELINE ONLY`, `NOT POST-TREATMENT`, `NOT CLINICALLY VALIDATED` |
| `7` | Prospective pipeline & upload firewall | Open Tab 6 & Tab 7; run `tests/phase37/` & `tests/phase38/` | `AWAITING_REAL_*` states; synthetic fixtures blocked; explicit provenance & confirmation required; `.py`/`../`/bad-SHA/fractional counts rejected |
| `8` | Manifest & archive integrity | Verify `14` historical manifests (`221/221`) + `phase42_release_manifest.json` | All SHA-256 hashes match verbatim |
| `9` | Visual browser check *(optional human step)* | `streamlit run app.py` in local Chrome | Confirm desktop layout wrapping, image crispness, and download prompts |
| `10` | No unauthorized claims/releases | Inspect release page & docs | Zero public GitHub Release published without explicit approval; zero biological-validation claims |
