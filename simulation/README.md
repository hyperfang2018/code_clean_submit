# Simulation

See the main [README.md](../README.md) for full instructions.

## Script

| File | Purpose |
|------|---------|
| `simulation_predict_compare.R` | Compare FMEM, DRPF, and MMHP on simulated hourly top-h prediction |

Corresponds to *Prediction Comparison on Simulated Data* in the paper appendix.

## Example

```r
setwd("/path/to/code_clean_submit")

# Full run (very slow)
source("simulation/simulation_predict_compare.R")

# Quick test
Sys.setenv(QUICK_TEST = "true")
source("simulation/simulation_predict_compare.R")
Sys.unsetenv("QUICK_TEST")
```

## Output

Results are saved under `simulation/results/`, including one RDS per `(J, K)` setting and the combined file `prediction-compare-sim-all-settings.RDS`.

## Estimated runtime

| Mode | Estimated time |
|------|----------------|
| `QUICK_TEST = true` | ~1–5 minutes |
| Full 12×10 design | ~10–30 hours |
