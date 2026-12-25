# Phase 28 — CellGemma Stage 1 Output Quality Control and Analysis Report

**Generated UTC:** `2026-12-25T07:58:33Z`
**Original Input Artifact (Immutable):** `C:\Users\gsven\Downloads\phase27_kaggle_cellgemma_outputs.zip` (`29,457` B, SHA-256 `b14c8b9ac3d90de498984187e21407a135690ac0f2cb9e33a26f1e57ef5d4561`)
**Input Immutable Post-Run:** `True`
**Model / Revision:** `google/cellgemma-e4b` @ `6212145e0131d3744171739ea5232afc6aaa7c76`
**Phase 27 Validator Status:** `EXECUTED_STAGE1_VERIFIED_OUT_OF_CONTEXT_DECODER` (`17/17` records)

> **Scientific Boundary:** All UP/DOWN symbols analyzed in Phase 28 are technical Stage 1 decoder-token emissions from google/cellgemma-e4b with zero B-ALL-matched official ExpressionDecoders (0/13). They are NOT experimentally measured expression changes, NOT validated biological predictions, and NOT evidence of CD19/CD22 surface-antigen restoration.

## 1. Executive QC Summary

- **Manifest & ZIP integrity:** ZIP CRC OK = `True`; internal manifest = `4/4` OK.
- **Prompt-hash verification:** `17/17` targets match local `nalm6_noNK_stage1_prompts.jsonl` on all four hashes (`wrapped_prompt_sha256`, `source_top_k_sha256`, `mean_global_top_k_sha256`, `kg_sentence_sha256`).
- **Metadata safeguards:** `nk_coculture_cells_included == 0` for `17/17`; `condition_used == 'CROPseq_NALM6_noNK'` for `17/17`; `b_all_decoder_matched == False` for `17/17`; `0` NaN/Inf logits for `17/17`.
- **Overall QC tiers:** `{'PASS_WITH_QC_FLAGS': 17}` (generation-limit hits are flagged as `POTENTIALLY_TRUNCATED`, **not** automatically invalid).
- **Potential truncations (`generated_token_count == max_new_tokens`):** **`11/17`** (`1` Gate 1 at `256/256`; `10` Gate 2 at `512/512`). All `6` early-stopping targets emitted `0` DOWN tokens.
- **Duplicate symbols within UP/DOWN lists:** `39` excess UP occurrences and `2` excess DOWN occurrences across `13/17` targets (preserved unedited; raw and unique counts reported separately).
- **Raw-vs-parsed vocabulary discrepancies:** `113` dropped `+`/`-` tokens across `13/17` targets (`112` valid in `tokenizer.json` `added_tokens` but absent from the `21,501`-gene NALM6 matrix; `1` absent from all checked local vocabularies; `0` non-`+`/`-` tokens).
- **Within-target UP/DOWN self-overlap:** `2` gene-target pair(s): `['KLF16:TCL1A', 'ZC3H11A:HLA-DRA']`.
- **Execution provenance note:** `Ran with single_best_gpu / cuda_devices_used=[1] / multi_gpu_sharding_active=False; per-target checkpoint subdir present in ZIP=False (pre-76eabf0 notebook wrapper paired with single_best_gpu bundle).`

## 2. Reference Vocabulary Coverage & Limitations

- `nalm6_21501`: available=`True`, count=`21501`, sha256=`dd3f1bc25f7bad9b8bf1d24c3547cda74462dbb88c4fcb3d3d7edc055634ddec`
- `tokenizer_added`: available=`True`, count=`19881`, sha256=`5a30584f1062c75d8817ebf2abc46f94293ecd38d0ad2de2b6a8fc9df8879bfe`
- `kg_sentences`: available=`True`, count=`19881`, sha256=`789851c4a58e60f2affce93b10bcafddb6b30000aeba1f62714a02afd1e697d3`
- Note: All three local reference vocabularies were loaded; `parse_official_residual_tokens()` during Kaggle execution filtered strictly against the `21,501`-gene NALM6 expression matrix, so valid CellGemma gene tokens outside that matrix were omitted from `parsed_up_genes`/`parsed_down_genes` (preserved in `raw_generated_text` and itemized in `phase28_parsing_audit.csv`).

## 3. Target-Wise QC Table (All 17 Targets)

| Fold | Target | HGNC | Gen/Max | Trunc | Raw UP | Uniq UP | Raw DN | Uniq DN | Dup Ex | Drops | U/D Ov | CD19 | QC Tier | Flags |
|---:|---|---|---:|:---:|---:|---:|---:|---:|---:|---:|---:|:---:|---|---|
| 0 | CASP8 | CASP8 | 23/512 | NO | 10 | 10 | 0 | 0 | 0 | 1 | 0 | NO | `PASS_WITH_QC_FLAGS` | `FLAG_ZERO_DOWN_EARLY_STOP;FLAG_PARSING_VOCAB_DROPS` |
| 1 | CHD7 | CHD7 | 75/512 | NO | 34 | 30 | 0 | 0 | 4 | 3 | 0 | NO | `PASS_WITH_QC_FLAGS` | `FLAG_HAS_DUPLICATES;FLAG_ZERO_DOWN_EARLY_STOP;FLAG_PARSING_VOCAB_DROPS` |
| 2 | CMIP | CMIP | 13/512 | NO | 6 | 6 | 0 | 0 | 0 | 0 | 0 | NO | `PASS_WITH_QC_FLAGS` | `FLAG_ZERO_DOWN_EARLY_STOP` |
| 3 | FADD | FADD | 512/512 | YES | 195 | 191 | 43 | 43 | 4 | 18 | 0 | NO | `PASS_WITH_QC_FLAGS` | `FLAG_POTENTIALLY_TRUNCATED;FLAG_HAS_DUPLICATES;FLAG_PARSING_VOCAB_DROPS` |
| 4 | HMG20A | HMG20A | 19/512 | NO | 9 | 8 | 0 | 0 | 1 | 0 | 0 | NO | `PASS_WITH_QC_FLAGS` | `FLAG_HAS_DUPLICATES;FLAG_ZERO_DOWN_EARLY_STOP` |
| 5 | IFNGR2 | IFNGR2 | 512/512 | YES | 127 | 124 | 128 | 128 | 3 | 1 | 0 | NO | `PASS_WITH_QC_FLAGS` | `FLAG_POTENTIALLY_TRUNCATED;FLAG_HAS_DUPLICATES;FLAG_PARSING_VOCAB_DROPS` |
| 6 | JAK1 | JAK1 | 256/256 | YES | 63 | 63 | 63 | 63 | 0 | 2 | 0 | NO | `PASS_WITH_QC_FLAGS` | `FLAG_POTENTIALLY_TRUNCATED;FLAG_PARSING_VOCAB_DROPS` |
| 7 | JAK2 | JAK2 | 512/512 | YES | 119 | 112 | 126 | 126 | 7 | 11 | 0 | NO | `PASS_WITH_QC_FLAGS` | `FLAG_POTENTIALLY_TRUNCATED;FLAG_HAS_DUPLICATES;FLAG_PARSING_VOCAB_DROPS` |
| 8 | KIAA0922 | TMEM131L | 512/512 | YES | 117 | 115 | 125 | 125 | 2 | 14 | 0 | NO | `PASS_WITH_QC_FLAGS` | `FLAG_POTENTIALLY_TRUNCATED;FLAG_HAS_DUPLICATES;FLAG_PARSING_VOCAB_DROPS` |
| 9 | KLF16 | KLF16 | 512/512 | YES | 123 | 122 | 127 | 125 | 3 | 6 | 1 | NO | `PASS_WITH_QC_FLAGS` | `FLAG_POTENTIALLY_TRUNCATED;FLAG_HAS_DUPLICATES;FLAG_WITHIN_TARGET_UP_DOWN_OVERLAP;FLAG_PARSING_VOCAB_DROPS` |
| 10 | PRKCQ | PRKCQ | 512/512 | YES | 124 | 122 | 126 | 126 | 2 | 6 | 0 | NO | `PASS_WITH_QC_FLAGS` | `FLAG_POTENTIALLY_TRUNCATED;FLAG_HAS_DUPLICATES;FLAG_PARSING_VOCAB_DROPS` |
| 11 | RAPGEF6 | RAPGEF6 | 73/512 | NO | 36 | 32 | 0 | 0 | 4 | 0 | 0 | NO | `PASS_WITH_QC_FLAGS` | `FLAG_HAS_DUPLICATES;FLAG_ZERO_DOWN_EARLY_STOP` |
| 12 | RFXAP | RFXAP | 512/512 | YES | 146 | 141 | 64 | 64 | 5 | 46 | 0 | NO | `PASS_WITH_QC_FLAGS` | `FLAG_POTENTIALLY_TRUNCATED;FLAG_HAS_DUPLICATES;FLAG_PARSING_VOCAB_DROPS` |
| 13 | SPN | SPN | 512/512 | YES | 128 | 127 | 128 | 128 | 1 | 0 | 0 | NO | `PASS_WITH_QC_FLAGS` | `FLAG_POTENTIALLY_TRUNCATED;FLAG_HAS_DUPLICATES` |
| 14 | SPPL3 | SPPL3 | 512/512 | YES | 125 | 123 | 128 | 128 | 2 | 3 | 0 | NO | `PASS_WITH_QC_FLAGS` | `FLAG_POTENTIALLY_TRUNCATED;FLAG_HAS_DUPLICATES;FLAG_PARSING_VOCAB_DROPS` |
| 15 | STAT1 | STAT1 | 29/512 | NO | 13 | 13 | 0 | 0 | 0 | 1 | 0 | NO | `PASS_WITH_QC_FLAGS` | `FLAG_ZERO_DOWN_EARLY_STOP;FLAG_PARSING_VOCAB_DROPS` |
| 16 | ZC3H11A | ZC3H11A | 512/512 | YES | 128 | 125 | 127 | 127 | 3 | 1 | 1 | NO | `PASS_WITH_QC_FLAGS` | `FLAG_POTENTIALLY_TRUNCATED;FLAG_HAS_DUPLICATES;FLAG_WITHIN_TARGET_UP_DOWN_OVERLAP;FLAG_PARSING_VOCAB_DROPS` |

## 4. Truncation / Generation-Limit Audit

Generation-limit hits are treated as **`POTENTIALLY_TRUNCATED`**, not invalid. Original outputs remain intact.

| Target | Gen/Max | Status | Trailing Raw Text (Last 40 Chars) | Elapsed (s) | Tokens/s |
|---|---:|---|---|---:|---:|
| CASP8 | 23/512 | `STOPPED_BEFORE_LIMIT` | `B +GATA3 +JDP2 +CTSK +SLC2A8 +CIPC +DOK2` | 17.40 | 1.32 |
| CHD7 | 75/512 | `STOPPED_BEFORE_LIMIT` | `K4 +ZNF283 +TMEM266 +TRIM32 +USP51 +CTSK` | 21.75 | 3.45 |
| CMIP | 13/512 | `STOPPED_BEFORE_LIMIT` | `SPA1A +ORAI3 +ZNF808 +TCTN1 +RAB5B +MYH3` | 14.94 | 0.87 |
| FADD | 512/512 | `POTENTIALLY_TRUNCATED_GATE2_512` | ` +ADAM28 +BLK +FCRL5 +DENND5A +TNFRSF13C` | 77.14 | 6.64 |
| HMG20A | 19/512 | `STOPPED_BEFORE_LIMIT` | ` +ZNF668 +CASP7 +SPRED3 +SULT1A1 +ZNF668` | 16.22 | 1.17 |
| IFNGR2 | 512/512 | `POTENTIALLY_TRUNCATED_GATE2_512` | `2 -RPLP0 +ZBTB32 -TMEM14B +FCRL5 -MT-CYB` | 76.53 | 6.69 |
| JAK1 | 256/256 | `POTENTIALLY_TRUNCATED_GATE1_256` | `+RPS14 -NME1 +CD3E -CACYBP +CD99 -SSX2IP` | 44.07 | 5.81 |
| JAK2 | 512/512 | `POTENTIALLY_TRUNCATED_GATE2_512` | ` +MLKL -RPL11 +RAET1E -SRP9 +ERN2 -RPL27` | 77.77 | 6.58 |
| KIAA0922 | 512/512 | `POTENTIALLY_TRUNCATED_GATE2_512` | `V2-11 -EEF1G +MNDA -RPL18 +CD244 -RPL10A` | 74.68 | 6.86 |
| KLF16 | 512/512 | `POTENTIALLY_TRUNCATED_GATE2_512` | `PL19 -MCM10 +SCIMP -EIF2S2 +RIN3 -PSMD14` | 75.17 | 6.81 |
| PRKCQ | 512/512 | `POTENTIALLY_TRUNCATED_GATE2_512` | `T +ARPC2 -CEP76 +LTB -IRS1 +MYO1F -PAQR4` | 75.61 | 6.77 |
| RAPGEF6 | 73/512 | `STOPPED_BEFORE_LIMIT` | `42 +SMPD3 +PRUNE1 +DAPK2 +FAM219B +KLHL9` | 20.66 | 3.53 |
| RFXAP | 512/512 | `POTENTIALLY_TRUNCATED_GATE2_512` | `CD5L +TACSTD2 +TROAP +ACP3 +NKPD1 +LIME1` | 73.21 | 6.99 |
| SPN | 512/512 | `POTENTIALLY_TRUNCATED_GATE2_512` | ` -ALYREF +TNFRSF13C -MEX3A +RIN3 -IGFBP2` | 75.39 | 6.79 |
| SPPL3 | 512/512 | `POTENTIALLY_TRUNCATED_GATE2_512` | `CK2 -LSM5 +FCGR2B -KIF18A +GIMAP4 -SF3B3` | 72.98 | 7.02 |
| STAT1 | 29/512 | `STOPPED_BEFORE_LIMIT` | `H1 +CCDC73 +C8ORF88 +ATG4D +MYBL1 +ZMYM1` | 17.23 | 1.68 |
| ZC3H11A | 512/512 | `POTENTIALLY_TRUNCATED_GATE2_512` | `CC -CCT6A +C17ORF99 -GSTP1 +KDM6B -C1QBP` | 76.56 | 6.69 |

## 5. Parsing Discrepancies & Duplicate Symbols

- Total discrepancy rows in `phase28_parsing_audit.csv`: **`113`**. Exact re-parse mismatch targets: `0`.
- Total duplicate-symbol rows in `phase28_duplicate_symbols.csv`: **`39`**.
- Tokens absent from all checked local vocabularies:
  - `KIAA0922` pos `245` (`is_last=False`): `-Y`

## 6. Priority Antigen / Regulator Technical Mentions (NOT Biological Evidence)

Counts below reflect only parsed decoder-token emissions in an out-of-context Stage 1 run (`0/13` B-ALL decoders matched):

| Gene | Targets UP | Targets DOWN | Targets Any | Within-Target U/D Overlap | Cross-Target Pattern |
|---|---:|---:|---:|---:|---|
| CD19 | 0 | 0 | 0 | 0 | `NOT_EMITTED` |
| CD22 | 3 | 0 | 3 | 0 | `UP_ONLY` |
| MS4A1 | 9 | 0 | 9 | 0 | `UP_ONLY` |
| CD33 | 0 | 0 | 0 | 0 | `NOT_EMITTED` |
| CD276 | 0 | 0 | 0 | 0 | `NOT_EMITTED` |
| CD79A | 4 | 1 | 5 | 0 | `BOTH_UP_AND_DOWN_CROSS_TARGET` |
| CD72 | 0 | 0 | 0 | 0 | `NOT_EMITTED` |
| CD81 | 0 | 0 | 0 | 0 | `NOT_EMITTED` |
| PAX5 | 0 | 0 | 0 | 0 | `NOT_EMITTED` |
| EBF1 | 0 | 0 | 0 | 0 | `NOT_EMITTED` |

## 7. Generated Figures (300 DPI, Technical QC Only)

- `figures/fig1_target_up_down_counts.png`
- `figures/fig2_generation_limit_truncation.png`
- `figures/fig3_duplicate_symbol_frequency.png`
- `figures/fig4_top_recurring_up_genes.png`
- `figures/fig5_top_recurring_down_genes.png`
- `figures/fig6_cross_target_signature_heatmap.png`

## 8. Key Limitations

1. `0/13` official CellGemma `ExpressionDecoder` checkpoints match B-ALL; Stage 1 residual tokens cannot be converted into validated B-ALL expression predictions.
2. `11/17` outputs reached `max_new_tokens` (`1` Gate 1 at `256`, `10` Gate 2 at `512`), so downstream genes and trailing tokens may be truncated.
3. `6/17` early-stopping targets (`CASP8`, `CHD7`, `CMIP`, `HMG20A`, `RAPGEF6`, `STAT1`) stopped after UP-only emissions (`0` DOWN tokens); this warrants cautious interpretation rather than assuming absence of DOWN effects.
4. `CD19` ranks outside the official `top_k=1000` `Source:` prompt window (`#1767` `tok_matched`, `#1833` `all_21501`), consistent with `0/17` `CD19` token emissions.
5. Within-target UP/DOWN self-contradictions (`['KLF16:TCL1A', 'ZC3H11A:HLA-DRA']`) and duplicate symbols confirm stochastic sampling artifacts exist in raw Stage 1 emissions.
6. Filtering against the `21,501`-gene NALM6 matrix discarded `112` valid `tokenizer.json` gene tokens (plus `1` token(s) absent from all checked local vocabularies).
