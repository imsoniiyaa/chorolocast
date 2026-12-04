# Chlorocast

**Chlorophyll-a Forecasting for Falling Creek Reservoir**  
Virginia Tech CMDA Capstone Project | Center for Ecosystem Forecasting (CEF)

[![Dashboard](https://img.shields.io/badge/Dashboard-Live-brightgreen)](https://chorolocast.shinyapps.io/shiny_app/)

---

## Overview

Chlorocast is an ensemble forecasting system for chlorophyll-a (Chla) concentrations in Falling Creek Reservoir, Virginia. Harmful algal blooms driven by high Chla levels pose risks to drinking water quality. This project produces daily probabilistic forecasts up to 35 days ahead, submitted to the **VERA Forecasting Challenge**.

---

## Dashboard

🔗 [https://chorolocast.shinyapps.io/shiny_app/](https://chorolocast.shinyapps.io/shiny_app/)

- Live CRPS model comparison
- Forecast horizon performance (1–35 days)
- Daily ensemble forecast with 90% prediction interval

---

## Models

| Model         | Description                                    | Test CRPS |
| ------------- | ---------------------------------------------- | --------- |
| Persistence   | Baseline: last observed value                  | 9.34      |
| ARIMA         | Statistical time series                        | 8.33      |
| Random Forest | ML with lagged features                        | 9.51      |
| TimesFM       | Google foundation model (zero-shot)            | 7.23      |
| Chronos       | Amazon foundation model (zero-shot)            | 7.84      |
| **ens3**      | **ARIMA + RF + TimesFM ensemble (calibrated)** | **7.26**  |

**ens3** is the best-performing ensemble model, combining classical and foundation model forecasts with post-hoc calibration (coverage95 = 95.3%). TimesFM achieved the lowest individual model CRPS of 7.23.

---

## Methods

### Data

- Source: VERA Forecast — daily in-situ sensor data
- Target: `Chla_ugL_mean` (chlorophyll-a, μg/L)
- Period: 6-years of data, Falling Creek Reservoir
- Features: water temp, DO, fDOM, turbidity, air temp, PAR, wind, rain, inflow

### Evaluation

- Metric: **CRPS** (Continuous Ranked Probability Score) — lower is better
- Train/Val/Test split with stride-3 rolling window
- Calibration via isotonic regression on validation set

### Automation

- GitHub Actions runs daily at midnight UTC
- Fetches latest VERA data → runs ens3 forecast → pushes to GitHub → Shiny app auto-updates

---

## Quickstart

### Prerequisites

**R packages:**

```r
install.packages(c(
  "forecast",  # ARIMA
  "ranger",    # Random Forest
  "torch",     # ens3 (Linux only)
  "reticulate", # Python bridge
  "readr", "dplyr", "tidyr", "lubridate"
))
# ens3 only (Linux recommended):
library(torch); install_torch()
```

**Python packages (ens4 only):**

```bash
pip install timesfm==2.0.2 torch numpy pandas scipy
```

**Dashboard only:**

```r
install.packages(c("shiny", "ggplot2", "dplyr", "readr", "tidyr", "plotly"))
```

### Automated Pipeline (Recommended)

Forecasts update automatically every day via GitHub Actions.
No local setup required — results are in `forecasts/`.

### Run Locally (Optional)

**R models (ARIMA, RF)** — no torch required:

```bash
Rscript R/fm.R forecast --data chla_daily.csv --model arima --out forecasts
Rscript R/fm.R forecast --data chla_daily.csv --model rf --out forecasts
```

**ens3** — requires torch (Linux recommended):

```bash
Rscript R/fm.R forecast --data chla_daily.csv --model ens3 --out forecasts
```

**Python ens4** — requires Python 3.12, timesfm==2.0.2:

```bash
python py/ens4.py forecast --data chla_daily.csv --out forecasts
```

## Results

| Split             | Model    | CRPS      | Coverage95 |
| ----------------- | -------- | --------- | ---------- |
| Val               | ens3     | 5.807     | 90.3%      |
| Test (raw)        | ens3     | 7.782     | 89.7%      |
| Test (calibrated) | **ens3** | **6.383** | **94.4%**  |

---

## References

- [VERA Forecasting Challenge](https://www.ltreb-reservoirs.org/vera4cast/)
- [TimesFM (Google)](https://github.com/google-research/timesfm)
- [Chronos (Amazon)](https://github.com/amazon-science/chronos-forecasting)
- [Center for Ecosystem Forecasting, Virginia Tech](https://www.ltreb-reservoirs.org/)
