# Real Data

See the main [README.md](../README.md) for full instructions.

## Scripts

| File | Purpose |
|------|---------|
| `01_train.R` | Train FMEM / DRPF / MMHP (MMHP for IPTV only; Last.fm: FMEM + DRPF) |
| `02_predict.R` | Hourly top-h prediction with trained models |
| `03_pred_sd.R` | Hit-rate SE and paired tests from `existing_results/` |

## Bundled files

**Paper-ready predictions** (for `03_pred_sd.R`):

- `existing_results/iptv/pred-80-short.RDS`
- `existing_results/lastfm/pred-80-part1-shift.RDS`
- `existing_results/lastfm/pred-80-part2-shift.RDS`
- `existing_results/lastfm/pred-80-part3-shift.RDS`

**Pre-trained models** (for `02_predict.R`):

- `results/iptv/80.RDS`
- `results/lastfm/80-shift.RDS`
- `results/lastfm/80-drpf-shift.RDS`

## Example

```r
setwd("/path/to/code_clean_submit")

# Fastest: reproduce SE / paired tests
source("real_data/03_pred_sd.R")

# Re-run prediction with bundled models
source("real_data/02_predict.R")

# Train from scratch (slow; see main README for runtimes)
source("real_data/01_train.R")
```

## Estimated runtime

| Script | Setting | Estimated time |
|--------|---------|----------------|
| `03_pred_sd.R` | — | < 10 seconds |
| `02_predict.R` | IPTV only | ~0.5–2 hours |
| `02_predict.R` | Last.fm only | ~2–6 hours |
| `01_train.R` | IPTV, `itermax = 200` | ~2–6 hours |
| `01_train.R` | Last.fm, `itermax = 200` | ~8–24 hours |
