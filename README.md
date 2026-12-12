# Forecasting Passenger Traffic at Portland International Airport (PDX)

EC 522 Forecasting Project · Bryce Crawford · December 2026

## Overview
This project forecasts monthly passenger traffic at the Portland International Airport
1, 3, 6 and 12 months ahead. It compares seven forecasting methods (a seasonal naive benchmark,
ARIMA with COVID-19 indicators, ETS, dynamic regressions, lasso and ridge) using expanding-window
time-series cross-validation over April 2022 – July 2026, and produces final forecasts with
80% prediction intervals.

## Data
| Series | Source |
|---|---|
| Monthly domestic passengers departing PDX (Jan 2005 – Jul 2026) | BTS T-100 Domestic Market (All Carriers) |
| U.S. Gulf Coast jet fuel spot price | FRED (DJFUELUSGULF) |
| Portland–Vancouver–Hillsboro unemployment rate | FRED / BLS (PORT941UR) |
| Portland–Vancouver–Hillsboro nonfarm payrolls | FRED / BLS (PORT941NA) |
| Expected change in personal finances ("Relative") | University of Michigan Surveys of Consumers, Table 8 |

All raw files are in `Data/`.

## Repository structure
Data/ raw data files
Data/clean/ cleaned datasets written by the script
clean_data.R full analysis: cleaning, models, cross-validation, final forecast
output/results.rds saved results used by the report
Passenger_Forecast.qmd Quarto source for the final report (PDF)


## How to reproduce
1. Open the project in RStudio (R 4.x). Required packages: `tidyverse`, `fpp3`, `scales`,
   `knitr`, `glmnet` and `forecast` (installed automatically by `pacman` where possible).
2. Run `clean_data.R` from top to bottom. It reads the raw files in `Data/`, fits all models,
   and saves results to `output/results.rds`. The cross-validation takes several minutes.
3. Render `Passenger_Forecast.qmd` with Quarto to produce the PDF report.

## Main findings
- The seasonal naive forecast is a strong benchmark for PDX and was the
  most accurate model at 3 and 6 months.
- ARIMA with COVID dummy indicators matched the best point accuracy at short horizons and produced
  by far the most useful prediction intervals, about a quarter as wide as the benchmark's.
- Lasso was most accurate at 12 months, but no model's improvement over the benchmark was
  statistically significant (Diebold–Mariano tests), and the economic indicators were dropped by lasso. 