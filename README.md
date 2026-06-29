# Code for Hawkes Factorization Paper

This folder contains code for the **real-data analysis** and **simulation baseline comparison** in the paper. All scripts read data via relative paths. Please keep the `code_clean_submit` folder structure intact; do not move or rename subdirectories.

---

## 1. First-time setup

### Software requirements

- R (>= 4.1 recommended; tested with R 4.3.2)
- R packages: `Rcpp`, `RcppArmadillo`
- A C++ compiler (required on the first run to compile files in `shared/`)
  - Windows: [Rtools](https://cran.r-project.org/bin/windows/Rtools/) matching your R version
  - macOS: Xcode Command Line Tools
  - Linux: `g++` and development headers

### Install R packages

In the R or RStudio console:

```r
install.packages(c("Rcpp", "RcppArmadillo"))
```

### Set the working directory

Before each session, set the working directory to this folder (adjust the path as needed):

```r
setwd("/path/to/code_clean_submit")
```

### Check the setup (optional)

```r
source("check_setup.R")
```

If you see `Setup check completed successfully.`, the folder structure and dependencies are fine.

### First run

The first time you run `01_train.R`, `02_predict.R`, or `simulation_predict_compare.R`, R will compile the C++ code in `shared/`. This usually takes a few minutes. Subsequent runs in the same session are much faster.

---

## 2. Folder structure

```
code_clean_submit/
├── data/                  Cleaned IPTV / Last.fm data (RDS)
├── shared/                Shared R utilities and C++ source
├── real_data/
│   ├── 01_train.R         Model training
│   ├── 02_predict.R       Prediction evaluation
│   ├── 03_pred_sd.R       Standard errors and paired tests
│   ├── existing_results/  Paper-ready prediction outputs
│   └── results/           Pre-trained models (for 02_predict.R)
└── simulation/
    └── simulation_predict_compare.R   Simulation baseline comparison
```

| Data file | Description |
|-----------|-------------|
| `data/iptv.rds` | IPTV: 302 users, 16 event types |
| `data/lasftm_pad.rds` | Last.fm: 992 users |
| `data/art_name.rds` | Last.fm artist popularity (used to define J) |

---

## 3. How to run (after setup)

All commands below are run in the R / RStudio console. Set `setwd(...)` to `code_clean_submit` first.

---

### Option A: Use existing results (recommended, fastest)

Use this to reproduce **Hit-rate standard errors** and **paired tests** from the paper. **No training required.**

**Step 1.** Run:

```r
setwd("/path/to/code_clean_submit")
source("real_data/03_pred_sd.R")
```

**Step 2.** The script reads files from `real_data/existing_results/`:

| File | Purpose |
|------|---------|
| `iptv/pred-80-short.RDS` | IPTV: FMEM vs DRPF vs MMHP |
| `lastfm/pred-80-part1-shift.RDS` | Last.fm: 5-day window 1 |
| `lastfm/pred-80-part2-shift.RDS` | Last.fm: 5-day window 2 |
| `lastfm/pred-80-part3-shift.RDS` | Last.fm: 5-day window 3 |

Results are printed to the console.

**Estimated runtime:** **under 10 seconds** (excluding first-time C++ compilation).

---

### Option B: Re-run prediction with bundled trained models

Use this to run the prediction pipeline **without retraining**. Pre-trained models are included in the submission package:

- `real_data/results/iptv/80.RDS`
- `real_data/results/lastfm/80-shift.RDS`
- `real_data/results/lastfm/80-drpf-shift.RDS`

**Step 1.** Open `real_data/02_predict.R` and choose datasets:

```r
datasets_to_run <- c("iptv")              # IPTV only
# datasets_to_run <- c("lastfm")          # Last.fm only
# datasets_to_run <- c("iptv", "lastfm")  # both
```

**Step 2.** Run:

```r
setwd("/path/to/code_clean_submit")
source("real_data/02_predict.R")
```

**Output:**

- `real_data/results/iptv/pred-80-clean.RDS`
- `real_data/results/lastfm/pred-80-clean.RDS`

**Note:** Output from `02_predict.R` has a different format from `existing_results/`. To reproduce paper SE / significance tables, use Option A (`03_pred_sd.R`).

**Estimated runtime (bundled models, no training):**

| Setting | Estimated time |
|---------|----------------|
| IPTV only | ~0.5–2 hours |
| Last.fm only | ~2–6 hours |
| IPTV + Last.fm | ~3–8 hours |

---

### Option C: Full real-data pipeline from scratch

Use this to **retrain models and run prediction**. This is **very slow**, especially for Last.fm with `itermax = 200`.

**Step 1. Training**

Open `real_data/01_train.R` and set:

```r
datasets_to_run <- c("iptv")    # or "lastfm", or c("iptv", "lastfm")
itermax <- 200                  # paper setting; use 10 for a quick test
```

Run:

```r
setwd("/path/to/code_clean_submit")
source("real_data/01_train.R")
```

**Output:**

- IPTV: `real_data/results/iptv/80.RDS` (FMEM, DRPF, MMHP)
- Last.fm: `real_data/results/lastfm/80-shift.RDS` (FMEM), `80-drpf-shift.RDS` (DRPF)

**Step 2. Prediction**

Run `02_predict.R` as in Option B.

**Step 3. Standard errors (optional)**

- To compute SE from **new** predictions: adapt input paths in `03_pred_sd.R`
- To reproduce paper tables: use `existing_results/` with Option A

**Estimated runtime (`itermax = 200`, paper setting):**

| Step | IPTV only | Last.fm only | IPTV + Last.fm |
|------|-----------|--------------|----------------|
| `01_train.R` | ~2–6 hours | ~8–24 hours | ~10–30 hours |
| `02_predict.R` | ~0.5–2 hours | ~2–6 hours | ~3–8 hours |
| **Total** | **~3–8 hours** | **~10–30 hours** | **~13–38 hours** |

For a quick pipeline test only, set `itermax <- 10` in `01_train.R`. IPTV training then typically finishes in **~15–40 minutes** (not suitable for paper reproduction).

---

### Option D: Simulation baseline comparison

Corresponds to the appendix study comparing FMEM, DRPF, and MMHP on simulated data.

**Full run (12 settings × 10 replicates):**

```r
setwd("/path/to/code_clean_submit")
source("simulation/simulation_predict_compare.R")
```

**Quick test (one setting, one replicate):**

```r
setwd("/path/to/code_clean_submit")
Sys.setenv(QUICK_TEST = "true")
source("simulation/simulation_predict_compare.R")
Sys.unsetenv("QUICK_TEST")
```

**Output:** RDS files under `simulation/results/`.

**Estimated runtime:**

| Mode | Setting | Estimated time |
|------|---------|----------------|
| Quick test | `QUICK_TEST = true` (1 setting × 1 replicate) | ~1–5 minutes |
| Full run | 12 `(J, K)` settings × 10 replicates | ~10–30 hours |

Larger settings (e.g. `J = 64`, `K = 24`) are substantially slower per replicate.

---

## 4. Script summary

| Script | Purpose | Training required? |
|--------|---------|-------------------|
| `real_data/01_train.R` | Fit FMEM / DRPF / MMHP on 80% training split | — |
| `real_data/02_predict.R` | Hourly top-h prediction with trained models | Yes (`results/*.RDS`) |
| `real_data/03_pred_sd.R` | Cluster SE and paired tests from saved predictions | No |
| `simulation/simulation_predict_compare.R` | Baseline comparison on simulated data | No (data generated in script) |

---

## 5. Runtime reference

Times below are **rough estimates** on a typical desktop (Windows, R 4.3.2, single-threaded R). Actual runtimes depend on CPU, memory, and whether C++ is compiled for the first time. Allow an extra **2–5 minutes** on the **first run** for compiling `shared/*.cpp`.

### By script

| Script | Main setting | Estimated time |
|--------|--------------|----------------|
| `check_setup.R` | — | < 10 seconds |
| `real_data/03_pred_sd.R` | 4 saved prediction RDS files | < 10 seconds |
| `real_data/01_train.R` | IPTV, `itermax = 200` | ~2–6 hours |
| `real_data/01_train.R` | Last.fm, `itermax = 200` | ~8–24 hours |
| `real_data/01_train.R` | IPTV, `itermax = 10` (test only) | ~15–40 minutes |
| `real_data/02_predict.R` | IPTV only | ~0.5–2 hours |
| `real_data/02_predict.R` | Last.fm only | ~2–6 hours |
| `simulation/simulation_predict_compare.R` | `QUICK_TEST = true` | ~1–5 minutes |
| `simulation/simulation_predict_compare.R` | Full 12×10 design | ~10–30 hours |

### By option

| Option | What you run | Estimated total time |
|--------|--------------|---------------------|
| A | `03_pred_sd.R` (existing predictions) | **< 1 minute** |
| B | `02_predict.R` (bundled trained models) | **~0.5–8 hours** (depends on datasets) |
| C | `01_train.R` + `02_predict.R` (from scratch) | **~3–38 hours** (depends on datasets) |
| D | Full simulation run | **~10–30 hours** |

---

## 6. Datasets

**IPTV**

- 302 users, 16 event types, `K = 24`
- Compares FMEM, DRPF, and MMHP

**Last.fm**

- 992 users, ~284 event types (including a pooled low-frequency category)
- Time is shifted via `DataShift()` before training/prediction
- Compares FMEM and DRPF only (MMHP omitted because J is large)

---

## 7. FAQ

**Q: Error `Cannot find code_clean_submit root`**

Run `setwd("/path/to/code_clean_submit")` first, then `source("real_data/xxx.R")`.

**Q: `sourceCpp` compilation fails**

Install Rtools (Windows) or a C++ compiler, then restart R / RStudio.

**Q: How do I run scripts in RStudio?**

Open the `.R` file and click **Source**, or run `source("real_data/01_train.R")` in the console. Both work.

**Q: IPTV only, not Last.fm**

Set `datasets_to_run <- c("iptv")` in `01_train.R` and `02_predict.R`.

---

## 8. Citation

If you use this code, please cite the corresponding paper.
