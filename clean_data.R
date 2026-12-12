pacman::p_load(tidyverse, fpp3, scales, knitr, glmnet)

# ---- Passenger data --------------------------------------------------------
folder <- "Data"
files  <- list.files(folder, pattern = "^T_T100D.*\\.csv$", full.names = TRUE)

# Loading in passenger data files
read_one <- function(path) {
  read_csv(path, col_types = cols(.default = col_character())) |>
    select(-starts_with("...")) |>
    filter(ORIGIN == "PDX")
}

# Combining files and removing cargo-only service classes
t_100_raw <- map_dfr(files, read_one) |>
  type_convert() |>
  filter(!CLASS %in% c("G", "P"))

# Creating time series dataframe
pdx_monthly <- t_100_raw |>
  mutate(date = yearmonth(make_date(YEAR, MONTH))) |>
  group_by(date) |>
  summarise(PASSENGERS = sum(PASSENGERS, na.rm = TRUE)) |>
  as_tsibble(index = date)

has_gaps(pdx_monthly)

autoplot(pdx_monthly, PASSENGERS) +
  scale_y_continuous(labels = label_number(scale = 1e-3)) +
  labs(title = "Monthly Passengers at PDX Airport",
       subtitle = "(In Thousands)",
       x = "Date",
       y = "Number of Passengers") +
  theme_minimal()

dir.create("Data/clean", showWarnings = FALSE)
write_csv(pdx_monthly, "Data/clean/pdx_monthly.csv")


# ---- Predictor data --------------------------------------------------------

# Portland/Vancouver non-farm payroll, year-over-year % change
port_pay <- read_csv("Data/PORT941NA.csv") |>
  mutate(date = yearmonth(observation_date),
         pay_yoy = 100 * (PORT941NA / lag(PORT941NA, 12) - 1)) |>
  select(date, pay_yoy) |>
  as_tsibble(index = date)

# Gulf Coast Jet Fuel Spot Price per gallon (AVG)
fuel_price <- read_csv("Data/DJFUELUSGULF.csv") |>
  rename(date = observation_date,
         price = DJFUELUSGULF) |>
  mutate(date = yearmonth(date),
         price = log(price)) |>
  as_tsibble(index = date)
has_gaps(fuel_price)
autoplot(fuel_price, price)

# Portland Unemployment rate (not seasonally adjusted)
port_unemp <- read_csv("Data/PORT941UR.csv") |>
  rename(date = observation_date,
         unemp_rate = PORT941UR) |>
  mutate(date = yearmonth(date),
         unemp_rate = log(unemp_rate)) |>
  filter(date >= yearmonth("1991 Jan")) |>
  as_tsibble(index = date)
has_gaps(port_unemp)
sum(is.na(port_unemp$unemp_rate))

# Filling missing unemployment months with ARIMA interpolation
port_unemp <- port_unemp |>
  model(ARIMA(unemp_rate)) |>
  interpolate(port_unemp)
autoplot(port_unemp, unemp_rate)

# University of Michigan Consumer Sentiment Survey Table 8:
# Expected change in financial situation in one year
us_sentiment <- read_csv("Data/sca-table8-on-2026-Nov-28.csv", skip = 1) |>
  mutate(date = yearmonth(make_date(Year, Month))) |>
  select(date, Relative) |>
  filter(date >= yearmonth("1991 Jan")) |>
  as_tsibble(index = date)
has_gaps(us_sentiment)
sum(is.na(us_sentiment$Relative))
autoplot(us_sentiment, Relative)


# ---- Settings used throughout --------------------------------------------
horizons   <- c(1, 3, 6, 12)
pass_delay <- 3   # months before passenger data is published
covid_col  <- c("covid_onset", "covid_collapse", "covid_plateau", "covid_recovery")

predictors <- tibble(
  predictor     = c("price", "unemp_rate", "Relative", "pay_yoy"),
  publish_delay = c(0, 1, 0, 1))


# ---- Joining and lagging ---------------------------------------------------

# Joining predictors to the target. arrange() matters: lag() shifts by row
# position, and full_join appends unmatched months at the bottom.
full_raw <- pdx_monthly |>
  full_join(port_unemp,   by = "date") |>
  full_join(fuel_price,   by = "date") |>
  full_join(us_sentiment, by = "date") |>
  full_join(port_pay,     by = "date") |>
  arrange(date)

# Minimum lag each predictor needs at each horizon, given publication delays
lag_table <- expand_grid(predictors, h = horizons) |>
  mutate(min_lag = pmax(0, h - pass_delay + publish_delay))

# Column name for predictor p at lag k (lag 0 = the original column)
lag_name <- function(p, k) if_else(k == 0, p, paste0(p, "_lag", k))

# Creating the lagged predictor columns used by the dynamic regressions
lags_needed <- lag_table |>
  filter(min_lag > 0) |>
  distinct(predictor, min_lag)
for (i in seq_len(nrow(lags_needed))) {
  pred <- lags_needed$predictor[i]
  k    <- lags_needed$min_lag[i]
  full_raw[[lag_name(pred, k)]] <- lag(full_raw[[pred]], k)
}

# Final modeling dataset: log target and COVID phase dummies
# (onset, collapse, plateau, recovery)
full_clean <- full_raw |>
  mutate(log_pass = log(PASSENGERS)) |>
  filter(date >= yearmonth("2005 Jan")) |>
  mutate(covid_onset    = if_else(date == yearmonth("2020 Mar"), 1, 0),
         covid_collapse = if_else(date >= yearmonth("2020 Apr") & date <= yearmonth("2020 Jun"), 1, 0),
         covid_plateau  = if_else(date >= yearmonth("2020 Jul") & date <= yearmonth("2021 Feb"), 1, 0),
         covid_recovery = if_else(date >= yearmonth("2021 Mar") & date <= yearmonth("2021 Jun"), 1, 0))

write_csv(full_clean, "Data/clean/full_clean.csv")


# ---- Exploratory analysis --------------------------------------------------
gg_season(full_clean, log_pass)
gg_subseries(full_clean, log_pass)

# STL decomposition of logged passengers
stl_comp <- full_clean |>
  filter(!is.na(log_pass)) |>
  model(STL(log_pass, robust = TRUE)) |>
  components()
autoplot(stl_comp)

# STL features for raw vs. logged passengers
features_decomp <- full_clean |>
  filter(!is.na(PASSENGERS)) |>
  features(PASSENGERS, feat_stl)

features_decomp_log <- full_clean |>
  filter(!is.na(log_pass)) |>
  features(log_pass, feat_stl)

remainder_log <- stl_comp |>
  select(date, remainder) |>
  mutate(remainder = round(remainder, 3))
autoplot(remainder_log, remainder)

# Flagging months whose remainder exceeds 3 pre-COVID standard deviations
normal_sd <- remainder_log |>
  as_tibble() |>
  filter(date < yearmonth("2020 Jan")) |>
  summarize(sd = sd(remainder, na.rm = TRUE)) |>
  pull(sd)
cutoff <- 3 * normal_sd

remainder_log |>
  mutate(abnormal = abs(remainder) > cutoff) |>
  filter(abnormal) |>
  print(n = Inf)

# Passengers relative to the same month of 2019 (checks the COVID phase dates)
covid_ratio <- full_clean |>
  as_tibble() |>
  mutate(month = month(date), year = year(date))
covid_ratio <- covid_ratio |>
  left_join(covid_ratio |>
              filter(year == 2019) |>
              select(month, base_pass = PASSENGERS),
            by = "month") |>
  mutate(ratio_2019 = PASSENGERS / base_pass) |>
  filter(year %in% 2020:2022) |>
  select(date, PASSENGERS, ratio_2019)
print(covid_ratio, n = Inf)

full_clean |>
  filter(!is.na(log_pass)) |>
  ACF(log_pass) |>
  autoplot()


# ---- Cross-validation setup ------------------------------------------------

# Removing the ragged edge (months with predictors but no passenger data yet)
pass_data <- full_clean |>
  filter(!is.na(PASSENGERS))

# Initial training sample ends 2022 Mar; window grows one month at a time
n_init  <- pass_data |>
  filter(date <= yearmonth("2022 Mar")) |>
  nrow()
cv_data <- pass_data |>
  stretch_tsibble(.init = n_init, .step = 1)

# Future values of the regressors, joined onto each CV window's forecast months
inputs <- full_clean |>
  as_tibble() |>
  select(date, price, Relative, unemp_rate, pay_yoy, all_of(covid_col), contains("_lag"))
future_12 <- new_data(cv_data, 12) |>
  left_join(inputs, by = "date")

# Adds the forecast step (h) to each CV forecast and restores the fable
label_h <- function(fc) {
  fc |>
    group_by(.id, .model) |>
    mutate(h = row_number()) |>
    ungroup() |>
    as_fable(response = "PASSENGERS", distribution = PASSENGERS)
}

# Builds log(PASSENGERS) ~ term1 + term2 + ... from a character vector
make_fml <- function(terms) {
  as.formula(paste("log(PASSENGERS) ~", paste(terms, collapse = " + ")))
}


# ---- Benchmark models (SNAIVE, MEAN, RW with drift) ------------------------
bench_fc <- cv_data |>
  model(snaive = SNAIVE(log(PASSENGERS)),
        mean   = MEAN(log(PASSENGERS)),
        drift  = RW(log(PASSENGERS) ~ drift())) |>
  forecast(h = 12) |>
  label_h()

bench_acc <- accuracy(bench_fc, pass_data, by = c(".model", "h")) |>
  filter(h %in% horizons)

bench_acc |>
  select(.model, h, RMSE, MAE, MASE, ME) |>
  arrange(h, RMSE) |>
  kable(digits = 3, caption = "Forecast Accuracy of Benchmark Models for PDX Passengers")


# ---- ARIMA with COVID phase dummies -----------------------------------------
arima_full <- pass_data |>
  model(arima = ARIMA(!!make_fml(covid_col)))
report(arima_full)

arima_fc <- cv_data |>
  model(arima = ARIMA(!!make_fml(covid_col))) |>
  forecast(new_data = future_12) |>
  label_h()

arima_acc <- accuracy(arima_fc, pass_data, by = c(".model", "h")) |>
  filter(h %in% horizons)
arima_acc

# ---- ETS ---------------------------------------------------------------------

ets_full <- pass_data |> 
  model(ets = ETS(log(PASSENGERS)))

report(ets_full)
cv_ets_fc <- cv_data |> 
  model(ets = ETS(log(PASSENGERS))) |> 
  forecast(h = 12) |> 
  label_h()

accuracy(cv_ets_fc, pass_data, by = c(".model", "h")) |> 
  filter(h %in% c(1, 3, 6, 12)) |> 
  select(.model, h, RMSE, MAE, ME)

ets_acc <- accuracy(cv_ets_fc, pass_data, by = c(".model", "h")) |> 
  filter(h %in% horizons) |> 
  select(.model, h, RMSE, MAE, ME)

# ---- Dynamic regression ------------------------------------------------------
# One model per horizon. Each predictor enters at the minimum lag from lag_table, so the formulas always match the publication-delay rules.
run_dynreg <- function(hz, vars, name) {
  terms <- lag_table |>
    filter(h == hz, predictor %in% vars) |>
    mutate(term = lag_name(predictor, min_lag)) |>
    pull(term)
  fml <- make_fml(c(covid_col, terms))
  fut <- new_data(cv_data, hz) |> left_join(inputs, by = "date")
  
  cv_data |>
    model(!!name := ARIMA(!!fml)) |>
    forecast(new_data = fut) |>
    label_h() |>
    filter(h == hz)   # keep only the horizon this model is built for
}

# dynreg uses the unemployment rate; dynreg_p swaps in non-farm payroll growth
dyn_sets <- list(dynreg   = c("price", "Relative", "unemp_rate"),
                 dynreg_p = c("price", "Relative", "pay_yoy"))

dyn_runs <- expand_grid(name = names(dyn_sets), hz = horizons)
dyn_fc   <- pmap(dyn_runs, function(name, hz) run_dynreg(hz, dyn_sets[[name]], name)) |>
  set_names(paste0(dyn_runs$name, "_h", dyn_runs$hz))

dyn_acc <- map_dfr(dyn_fc, function(fc) accuracy(fc, pass_data, by = c(".model", "h")))
dyn_acc |> select(.model, h, ME, RMSE, MAE, MAPE)


# ---- Lasso and ridge on year-over-year growth --------------------------------
grid <- 10^seq(4, -4, length.out = 80)

# Design matrix for horizon hz. Target is growth vs. the same month last year.
build_X <- function(hz, n_lags = 12) {
  b <- full_clean |>
    as_tibble() |>
    bind_rows(tibble(date = max(full_clean$date) + 1:12)) |>   # add 12 future months
    arrange(date) |>
    mutate(across(all_of(covid_col), ~ replace_na(.x, 0)),     # future COVID dummies = 0
           growth = log_pass - lag(log_pass, 12),
           base12 = lag(log_pass, 12))
  
  feats <- b |> select(date, growth, base12, all_of(covid_col))
  
  # COVID dummies from 12 months earlier (the "base effect")
  for (cc in covid_col) {
    feats[[paste0(cc, "_l12")]] <- lag(b[[cc]], 12)
  }
  
  # Lagged growth (newest available is hz months back)
  for (k in hz:(hz + n_lags - 1)) {
    feats[[paste0("growth_lag", k)]] <- lag(b$growth, k)
  }
  
  # Predictor lags, starting at the minimum lag for this horizon
  lags_h <- lag_table |> filter(h == .env$hz)
  for (i in seq_len(nrow(lags_h))) {
    p <- lags_h$predictor[i]
    for (k in lags_h$min_lag[i]:(lags_h$min_lag[i] + n_lags - 1)) {
      feats[[paste0(p, "_lag", k)]] <- lag(b[[p]], k)
    }
  }
  
  # Month dummies
  months <- model.matrix(~ factor(month(feats$date)))[, -1]
  colnames(months) <- paste0("m", 2:12)
  feats <- bind_cols(feats, as_tibble(months))
  
  X_all <- feats |> select(-date, -growth, -base12) |> as.matrix()
  keep  <- complete.cases(X_all)
  X     <- X_all[keep, ]
  
  list(X = X, y = feats$growth[keep],
       base12 = feats$base12[keep], dates = feats$date[keep],
       pf = if_else(str_detect(colnames(X), "^covid"), 0, 1))   # don't shrink COVID dummies
}

# Picks lambda by validation RMSE: train before 2017, validate 2017-2019
tune_lambda <- function(d, alpha) {
  has_y <- !is.na(d$y)
  train <- has_y & d$dates <  yearmonth("2017 Jan")
  val   <- has_y & d$dates >= yearmonth("2017 Jan") & d$dates < yearmonth("2020 Jan")
  
  fit  <- glmnet(d$X[train, ], d$y[train], alpha = alpha, lambda = grid, penalty.factor = d$pf)
  pred <- predict(fit, newx = d$X[val, ])                # predictions for every lambda
  rmse <- sqrt(colMeans((pred - d$y[val])^2))            # validation RMSE per lambda
  
  best <- grid[which.min(rmse)]
  if (best %in% range(grid)) warning("Best lambda is at the edge of the grid. Widen it.")
  best
}

# Expanding-window CV: refit at each origin, forecast hz months ahead
cv_glmnet <- function(d, hz, alpha, lambda, origins) {
  map_dfr(origins, function(o) {
    target <- o + hz
    row    <- which(d$dates == target)
    if (length(row) == 0 || is.na(d$y[row])) return(NULL)
    
    train <- !is.na(d$y) & d$dates <= o
    fit   <- glmnet(d$X[train, ], d$y[train], alpha = alpha, lambda = grid, penalty.factor = d$pf)
    pred  <- predict(fit, newx = d$X[row, , drop = FALSE], s = lambda)
    
    tibble(origin = o, date = target, h = hz,
           forecast = exp(d$base12[row] + pred[1]),     # last year's level x predicted growth
           actual   = exp(d$base12[row] + d$y[row]))    # equals actual passengers
  })
}

origins <- yearmonth("2022 Mar") + 0:60   # same origins as the other models; extra ones are skipped

designs <- map(set_names(horizons), build_X)   # each design matrix built once

glm_fc <- expand_grid(method = c("lasso", "ridge"), hz = horizons) |>
  pmap_dfr(function(method, hz) {
    d     <- designs[[as.character(hz)]]
    alpha <- if (method == "lasso") 1 else 0
    cv_glmnet(d, hz, alpha, tune_lambda(d, alpha), origins) |>
      mutate(.model = method)
  })

glm_acc <- glm_fc |>
  group_by(.model, h) |>
  summarise(RMSE = sqrt(mean((actual - forecast)^2)),
            MAE  = mean(abs(actual - forecast)),
            ME   = mean(actual - forecast),
            n    = n(),
            .groups = "drop")
glm_acc

# Tuned penalty for each method and horizon
lambda_tbl <- expand_grid(method = c("lasso", "ridge"), h = horizons) |>
  mutate(lambda = map2_dbl(method, h, function(m, hh)
    tune_lambda(designs[[as.character(hh)]], if (m == "lasso") 1 else 0)))
lambda_tbl

# Features the 12-month lasso keeps, fitted on the full sample
d12   <- designs[["12"]]
ok12  <- !is.na(d12$y)
fit12 <- glmnet(d12$X[ok12, ], d12$y[ok12], alpha = 1, lambda = grid, penalty.factor = d12$pf)
cf12  <- coef(fit12, s = tune_lambda(d12, 1))
lasso_coefs <- tibble(term = rownames(cf12), coef = as.numeric(cf12)) |>
  filter(coef != 0, term != "(Intercept)")
lasso_coefs

# Sensitivity: 12-month lasso at weaker penalties (not used for model selection)
d12  <- designs[["12"]]
lam  <- tune_lambda(d12, 1)
ok12 <- !is.na(d12$y)

lasso_sens <- map_dfr(c(1, 0.5, 0.1, 0.01), function(mult) {
  fit <- glmnet(d12$X[ok12, ], d12$y[ok12], alpha = 1, lambda = grid, penalty.factor = d12$pf)
  cf  <- coef(fit, s = lam * mult)
  n_pred <- sum(cf[-1, 1] != 0 & !str_detect(rownames(cf)[-1], "^covid"))   # nonzero non-COVID features
  
  cv_glmnet(d12, 12, 1, lam * mult, origins) |>
    summarise(lambda_multiple = mult,
              lambda = lam * mult,
              n_features_kept = n_pred,
              RMSE = sqrt(mean((actual - forecast)^2)),
              MAE  = mean(abs(actual - forecast)))
})
lasso_sens

# ---- Interval evaluation (80% intervals, fable models only) -----------------
int_models <- c(list(snaive = bench_fc |> filter(.model == "snaive"),
                     arima  = arima_fc,
                     ets    = cv_ets_fc),
                dyn_fc)

interval_eval <- map_dfr(int_models, function(fc) {
  win <- accuracy(fc, pass_data, by = c(".model", "h"),
                  measures = list(winkler = winkler_score), level = 80)
  cov <- fc |>
    hilo(level = 80) |>
    unpack_hilo(`80%`) |>
    as_tibble() |>
    left_join(pass_data |> as_tibble() |> select(date, actual = PASSENGERS), by = "date") |>
    filter(!is.na(actual)) |>
    group_by(.model, h) |>
    summarise(coverage  = mean(actual >= `80%_lower` & actual <= `80%_upper`),
              avg_width = mean(`80%_upper` - `80%_lower`),
              .groups = "drop")
  left_join(select(win, .model, h, winkler), cov, by = c(".model", "h"))
}) |>
  filter(h %in% horizons)

interval_eval |> arrange(h, winkler)

# ---- Recap of metrics ----------------------------------------------------------
all_acc <- bind_rows(
  bench_acc |> filter(.model == "snaive"),
  arima_acc,
  dyn_acc,
  glm_acc,
  ets_acc
) |>
  select(.model, h, RMSE, MAE, ME)

# RMSE and MAE of SNAIVE, ARIMA, both dynamic regressions, lasso and ridge
all_acc |>
  pivot_wider(id_cols = h, names_from = .model, values_from = c(RMSE, MAE),
              names_glue = "{.model} {.value}") |>
  arrange(h) |>
  kable(digits = 0, format.args = list(big.mark = ","),
        caption = "Cross-validated forecast accuracy by horizon (passengers per month)")

# Accuracy relative to the seasonal naive benchmark (below 1 = better)
all_acc |>
  group_by(h) |>
  mutate(RMSE_rel = RMSE / RMSE[.model == "snaive"],
         MAE_rel  = MAE  / MAE[.model == "snaive"]) |>
  ungroup() |>
  select(.model, h, RMSE_rel, MAE_rel) |>
  pivot_wider(id_cols = h, names_from = .model, values_from = c(RMSE_rel, MAE_rel),
              names_glue = "{.model} {.value}") |>
  arrange(h) |>
  kable(digits = 2, caption = "Accuracy relative to the seasonal naive benchmark (below 1 = better)")

# ---- Plotting Residuals ---------------------------------------------------
glmnet_resid <- function(hz, alpha) {
  d   <- designs[[as.character(hz)]]
  ok  <- !is.na(d$y)
  lam <- tune_lambda(d, alpha)
  fit <- glmnet(d$X[ok, ], d$y[ok], alpha = alpha, lambda = grid, penalty.factor = d$pf)
  
  tibble(date   = d$dates[ok],
         .resid = d$y[ok] - as.numeric(predict(fit, newx = d$X[ok, ], s = lam))) |>
    as_tsibble(index = date)
}

lasso_res <- glmnet_resid(1, alpha = 1)
ridge_res <- glmnet_resid(1, alpha = 0)

lasso_res |>
  gg_tsdisplay(.resid, plot_type = "histogram", lag_max = 24) +
  labs(title = "Lasso residuals (h = 1)")

ridge_res |>
  gg_tsdisplay(.resid, plot_type = "histogram", lag_max = 24) +
  labs(title = "Ridge residuals (h = 1)")

lasso_res |> ACF(.resid, lag_max = 24) |> autoplot()
lasso_res |> features(.resid, ljung_box, lag = 24)

# Forecast errors for one fable model at one horizon
fc_errors <- function(fc, model_name, hz) {
  fc |> 
    as_tibble() |> 
    filter(.model == model_name, h == hz) |> 
    left_join(pass_data |> as_tibble() |> select(date, actual = PASSENGERS), by = "date") |> 
    filter(!is.na(actual)) |> 
    transmute(date, error = actual - .mean)
}

# ---- Ljung-Box tests on full-sample residuals -------------------------------
arima_dof <- tidy(arima_full) |>
  filter(str_detect(term, "^(ar|ma|sar|sma)\\d")) |>
  nrow()

bind_rows(
  arima_full |> augment() |> features(.innov, ljung_box, lag = 24, dof = arima_dof),
  ets_full   |> augment() |> features(.innov, ljung_box, lag = 24)
)

arima_full |> gg_tsresiduals()
ets_full   |> gg_tsresiduals()

# ---- Diebiold Mariano Test ------------------------------------------------
# DM test: model vs. SNAIVE, squared-error loss (matches RMSE)
dm_vs_snaive <- function(e_model, hz) {
  e_bench <- fc_errors(bench_fc, "snaive", hz)
  e <- inner_join(e_model, e_bench, by = "date", suffix = c("_model", "_snaive"))
  test <- forecast::dm.test(e$error_model, e$error_snaive, h = hz, power = 2)
  tibble(h = hz, n = nrow(e), DM = unname(test$statistic), p_value = test$p.value)
}


dm_results <- bind_rows(
  dm_vs_snaive(fc_errors(cv_ets_fc, "ets", 1), 1) |> mutate(model = "ETS"),
  dm_vs_snaive(glm_fc |> 
                 filter(.model == "lasso", h ==12) |> 
                 transmute(date, error = actual - forecast), 12) |> mutate(model = "Lasso")
)

dm_results |> kable(digits = 3, caption = "Diebold-Mariano tests vs. seasonal naive (squared loss)")

# ---- Performing Final Forecast at each horizon ------------------------------------------------
future_final <- new_data(pass_data, 12) |>
  mutate(covid_onset = 0, covid_collapse = 0, covid_plateau = 0, covid_recovery = 0)

final_part1 <- bind_rows(
  arima_full |> forecast(new_data = future_final),
  pass_data |> model(snaive = SNAIVE(log(PASSENGERS))) |> forecast(h = 12)
) |>
  mutate(h = as.integer(date - max(pass_data$date))) |>
  filter((.model == "arima" & h %in% c(1, 3)) | (.model == "snaive" & h == 6)) |>
  hilo(level = 80) |>
  unpack_hilo(`80%`) |>
  as_tibble() |>
  select(date, h, .model, forecast = .mean, lower80 = `80%_lower`, upper80 = `80%_upper`)

final_glmnet <- function(hz, alpha, model_name) {
  d   <- designs[[as.character(hz)]]
  lam <- tune_lambda(d, alpha)
  last_obs <- max(d$dates[!is.na(d$y)])                 # July 2026
  row <- which(d$dates == last_obs + hz)
  if (length(row) == 0) stop("Target month missing: a predictor lag isn't available yet")
  
  ok  <- !is.na(d$y)
  fit <- glmnet(d$X[ok, ], d$y[ok], alpha = alpha, lambda = grid, penalty.factor = d$pf)
  log_fc <- d$base12[row] + predict(fit, newx = d$X[row, , drop = FALSE], s = lam)[1]
  
  # 80% interval: normal approximation from the CV log forecast errors at this horizon
  cv <- glm_fc |> filter(.model == model_name, h == hz)
  sigma <- sqrt(mean((log(cv$actual) - log(cv$forecast))^2))
  
  tibble(date = last_obs + hz, h = hz, .model = model_name,
         forecast = exp(log_fc),
         lower80  = exp(log_fc - 1.28 * sigma),
         upper80  = exp(log_fc + 1.28 * sigma))
}

final_forecast <- bind_rows(final_part1, final_glmnet(12, alpha = 1, model_name = "lasso"))
final_forecast |> 
  kable(digits = 0, format.args = list(big.mark = ","),
        caption = "Final forecasts with 80% intervals")

# ---- Saving results as an RDS -------------------------------------------------------------

dir.create("output", showWarnings = FALSE)

saveRDS(list(
  pdx_monthly    = pdx_monthly,
  full_clean     = full_clean,
  pass_data      = pass_data,
  stl_comp       = stl_comp,
  covid_ratio    = covid_ratio,
  bench_acc      = bench_acc,
  all_acc        = all_acc,
  dm_results     = dm_results,
  arima_full     = arima_full,
  ets_full       = ets_full,
  final_forecast = final_forecast,
  interval_eval  = interval_eval,
  lambda_tbl     = lambda_tbl,
  lasso_coefs    = lasso_coefs
), "output/results.rds")
