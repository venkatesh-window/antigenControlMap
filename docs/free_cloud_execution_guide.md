# Free Cloud Execution Guide (Google Colab Free & Kaggle Notebooks Free)

This beginner-friendly guide explains how to execute **Phase 4** of **CellGemma Antigen Control Map** with **zero cost (INR 0 budget)** without relying on local CPU or heavy local storage.

---

## Option A — Primary Environment: Google Colab Free

### Step 1: Open Google Colab
1. Open [https://colab.research.google.com/](https://colab.research.google.com/) in your browser and sign in with a standard free Google account.

### Step 2: Open the Project Notebook
1. Click **File -> Open notebook -> GitHub**.
2. Paste the repository URL:
   `https://github.com/venkatesh-window/antigenControlMap`
3. Select branch `main` and open `notebooks/phase4_colab.ipynb`.

### Step 3: Select a Free GPU Runtime (If Available)
1. In the Colab menu, go to **Runtime -> Change runtime type**.
2. Set **Hardware accelerator** to **T4 GPU** (free tier).
3. *Note:* Free T4 GPUs are dynamically allocated and not guaranteed at all times. If no GPU is available, select **CPU** — Pillars 1–6 and Drug Discovery will still execute cleanly, and CellGemma GPU inference will automatically record `cellgemma_inference_executed = false` without errors.

### Step 4: Clone the Repository (Cells 1 & 2)
1. Run **Cell 1** to configure paths, UTC timestamp, and fixed random seed `42`.
2. Run **Cell 2** to clone `https://github.com/venkatesh-window/antigenControlMap` cleanly into `/content/antigenControlMap`.

### Step 5: Install Required Packages (Cell 3)
1. Set `INSTALL_LLM_DEPS = True` if a GPU was attached and you plan to test 4-bit CellGemma inference (`requirements-cloud.txt`), or `False` for fast CPU execution (`requirements.txt`).
2. Run **Cell 3**.

### Step 6: Verify Available Memory, GPU VRAM, and Disk (Cell 4)
1. Run **Cell 4** to audit CPU, system RAM, free disk space, PyTorch/CUDA, and GPU VRAM.
2. This writes `reports/phase4/runtime_resource_report.json`. Do not attempt model loading before reviewing this output.

### Step 7: Mount Google Drive for Persistent Storage (Cell 5)
1. Run **Cell 5**. Approve the standard Google Drive OAuth prompt inside Colab when requested.
2. Directories are created under `Google Drive/antigenControlMap/phase4/`:
   `data/raw/`, `data/processed/`, `models/`, `checkpoints/`, `logs/`, `reports/`, and `figures/`.
3. *Fallback:* If you skip Drive mounting or Google Drive is nearly full, Colab automatically falls back to temporary `/content/antigenControlMap/phase4/`.

### Step 8: Verify Datasets Without Unnecessary Downloads (Cells 6 & 7)
1. Run **Cell 6** to verify all tracked Phase 3/HPA inputs and check whether any optional processed matrices are missing. Only missing files under the 550 MB limit are fetched (`max_size_mb=550.0`).
2. Run **Cell 7** to confirm CellGemma's live Hugging Face model card specs, verify the 13 pretrained decoders, and confirm `GPU_READY_FOR_4BIT` feasibility before any model download occurs.

### Step 9: Execute Phase 4 Modularly (Cell 8)
1. Run **Cell 8**. The notebook automatically enables CellGemma 4-bit execution only when Cell 4/7 hardware thresholds pass (`>= 11.5 GB` VRAM and `>= 22 GB` free disk). Otherwise, `EXECUTE_CELLGEMMA` defaults to `False` and Pillars 1–6 + Drug Discovery complete reliably on CPU.

### Step 10: Resume Interrupted Execution After Runtime Disconnects (Cell 9)
1. Free Colab runtimes disconnect after inactivity or usage limits. Do **not** run artificial anti-idle scripts.
2. After reconnecting, re-run **Cells 1–5** to re-attach Google Drive.
3. Run **Cell 9** to inspect `phase4_checkpoints.json`: completed stages display `sha256_valid=True` and outputs stored on Google Drive remain intact so you avoid redownloading datasets or weights (`models/`).

### Step 11: Export & Download Results (Cell 10)
1. Run **Cell 10** to copy all updated Phase 4 CSVs, JSON manifests, Markdown reports, and PNG figures to Google Drive and generate `phase4_reports_bundle.zip`.
2. Download the ZIP via the Colab download prompt or Google Drive web interface.

---

## Option B — Secondary Alternative: Kaggle Notebooks Free

### Step 12: Run on Kaggle Notebooks Without Google Drive
1. Open [https://www.kaggle.com/code](https://www.kaggle.com/code) and select **Create -> New Notebook -> File -> Import Notebook**, uploading `notebooks/phase4_kaggle.ipynb` from the GitHub repo.
2. In the right **Notebook Options** sidebar:
   - Turn **Internet: ON** (needed to clone GitHub and query free public DGIdb/PubChem/ChEMBL/Hugging Face APIs).
   - Optionally select **Accelerator: GPU P100** or **GPU T4 x2** (free quota, typically 30 hrs/week).
   - If you previously uploaded processed data as a private/public Kaggle Dataset, attach it under `/kaggle/input` — `kaggle_adapter.py` automatically detects pre-staged files so nothing is downloaded twice.
3. Run **Cells 1–6** sequentially.
4. When finished, open the right-hand **Output** pane (or use **Save & Run All**) and download `/kaggle/working/antigenControlMap/phase4/reports/phase4_reports_bundle.zip`.

---

## Storage & Quota Hygiene Checklist
- Never commit `data/`, `models/`, `checkpoints/`, or `.zip` bundles to GitHub.
- Free Google Drive accounts have 15 GB shared quota — if space is tight, keep `ALLOW_MODEL_DOWNLOAD = False` or store Hugging Face cache temporarily in Colab local `/content` disk (`~70–100 GB` ephemeral SSD) instead of Google Drive.
