# Phase 23: Synapse Download & Verification Report — `syn53165493` (`cropseq_nalm6.rds`)

> [!IMPORTANT]
> **STATUS: `AUTH_REQUIRED_NOT_DOWNLOADED` — Download NOT executed.**
>
> Free Synapse authentication is not configured in this local environment (`SYNAPSE_AUTH_TOKEN` unset; `C:\Users\gsven\.synapseConfig` absent). In accordance with strict access-control rules, authentication was **not** bypassed, credentials were **not** requested in chat, and **no internal dataset values were fabricated**.
>
> **Final Result:** The actual compiled `cropseq_nalm6.rds` is **NOT YET VERIFIED**, and suitability for a limited Stage 2 proof-of-concept remains **`UNVERIFIED_PENDING_SYNAPSE_AUTH_AND_DOWNLOAD`**.

- **Checked UTC:** `2026-12-20`
- **Synapse Project:** `syn52600685` (`nk-bloodcancer`)
- **Target File ID:** `syn53165493` (`cropseq_nalm6.rds`, `v1`, `dataFileHandleId=131592962`)
- **Target Local Path:** `data/raw/cropseq_nalm6.rds` (currently **does not exist**; nothing overwritten)
- **Official Client Installed:** `synapseclient 4.15.0` (open-source, Python `3.12.10`)

---

## 1. Local Pre-Check Results (Verified)

| Check | Verified Result |
| --- | --- |
| Existing `data/raw/cropseq_nalm6.rds` | **`False`** (`0` bytes; no existing file overwritten) |
| Official `synapseclient` Python package | Installed **`synapseclient 4.15.0`** (`synapse` CLI verified on `PATH`) |
| `SYNAPSE_AUTH_TOKEN` environment variable | **`False`** (not set) |
| `C:\Users\gsven\.synapseConfig` | **`False`** (does not exist) |
| `C:\Users\gsven\.synapseCache` | **`False`** (does not exist) |
| Unauthenticated `synapseclient` metadata call | **`syn53165493 cropseq_nalm6.rds version=1 dataFileHandleId=131592962`** |
| Unauthenticated `synapseclient` `downloadFile=True` | Did **not** download `data/raw/cropseq_nalm6.rds` (anonymous download returns `HTTP 403` per Phase 22 API check) |
| Local RDS inspection tools | `Rscript`: **absent** (`C:\Program Files\R` missing); `rpy2`: **`False`**; `pyreadr`: **`False`**; `rds2py`: **`False`** |

---

## 2. Exact Action Required From You (Keep Credentials Out of Chat!)

Do **not** paste your password or Personal Access Token (PAT) into this chat. Complete these steps directly in your own local PowerShell terminal:

1. **Create / sign in to a free Synapse account:** Visit [https://www.synapse.org/](https://www.synapse.org/) (zero cost; complete Synapse's free Certified User quiz if prompted because `syn53165493` reports `isCertificationRequired=true`).
2. **Create a free Personal Access Token (PAT)** in your Synapse account settings (`Account Settings -> Personal Access Tokens`) with at least **View + Download** scope.
3. **Configure the official client locally (choose one option — never paste the token here):**
   - **Option A (persistent local config file):**
     ```powershell
     synapse config
     ```
     Enter your Synapse username/email and PAT when prompted locally (stores config at `C:\Users\gsven\.synapseConfig`).
   - **Option B (current PowerShell session only):**
     ```powershell
     $sec = Read-Host "Synapse PAT" -AsSecureString
     $bstr = [Runtime.InteropServices.Marshal]::SecureStringToBSTR($sec)
     $env:SYNAPSE_AUTH_TOKEN = [Runtime.InteropServices.Marshal]::PtrToStringAuto($bstr)
     [Runtime.InteropServices.Marshal]::ZeroFreeBSTR($bstr)
     synapse login
     ```
4. **Download `syn53165493` directly using the official client** (or reply `"Synapse login is configured locally"` so I can run `synapseclient` without seeing your token!):
   ```powershell
   synapse get syn53165493 --downloadLocation data/raw
   ```
5. **Confirm whether you want local Python RDS inspection (`rds2py`) or R (e.g., free Google Colab R runtime / local R install)** once `data/raw/cropseq_nalm6.rds` is present, because R/Seurat is **not** installed locally on this Windows machine.

---

## 3. Pending Verification Checklist (Not Yet Executed)

All items below remain **`UNVERIFIED_PENDING_SYNAPSE_AUTH_AND_DOWNLOAD`** (zero values fabricated):
- File existence, exact byte size, SHA-256, and Synapse MD5 comparison.
- Valid RDS header / Seurat object load check.
- Total cells, total genes, `NALM6` `noNK` monoculture cells, and `NK1_1_16` / `NK1_1_4` co-culture cells.
- Perturbation (`17` targets) and non-targeting control (`6` sgRNAs) counts.
- Barcode-to-sgRNA mapping and **check for the `makeobject_nalm6.R` lines `129–131` barcode-prefix underscore mismatch**.
- Expression matrix format and verification of unscaled integer `RNA@counts`.
- B-ALL lineage markers (`CD19`, `PAX5`, `CD79A`, `VPREB1`, `DNTT`) vs possible myeloma contamination markers (`SDC1`, `XBP1`, `MZB1`, `PRDM1`).

---

## 4. Strict Restrictions Observed
- Free resources only; no paid access purchased.
- No authentication bypass; no password/token requested or exposed.
- No unrelated datasets downloaded.
- No CellGemma training, no GPU inference, and no modifications to `decoder_registry.py`, `inference_engine.py`, eligibility gates, or prior phase reports.
- Nothing committed or pushed.
