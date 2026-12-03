pacman::p_load(tidyverse,fpp3, scales,feasts,stats, lubridate, knitr)

# creating file path to data folder
folder <- "Data"

files <- list.files(folder, pattern = "^T_T100D.*\\.csv$", full.names = TRUE)

# Loading in data files
read_one <- function(path) {
  read_csv(path, col_types = cols(.default = col_character())) |> 
    select(-starts_with("...")) |> 
    filter( ORIGIN == "PDX")
}

# Combining files and removing cargo-only service classes
t_100_raw <- map_dfr(files, read_one) |> 
  type_convert() |> 
  filter(!CLASS %in% c("G","P"))

# Creating time series dataframe 
pdx_monthly <-  t_100_raw |> 
  mutate(date = yearmonth(make_date(YEAR, MONTH))) |> 
  select(date, PASSENGERS) |> 
  group_by(date) |>
  summarise(PASSENGERS = sum(PASSENGERS, na.rm = TRUE)) |>
  as_tsibble(index = date)

# Checking for gaps in data
has_gaps(pdx_monthly)

# Plotting entire series
autoplot(pdx_monthly, PASSENGERS) +
  scale_y_continuous(labels = label_number(scale = 1e-3)) +
  labs(title = "Monthly Passengers at PDX Airport",
       subtitle = "(In Thousands)",
       x = "Date",
       y = "Number of Passengers") +
  theme_minimal()


# Creating data set for forecasting
dir.create("Data/clean", showWarnings = FALSE)
write_csv(pdx_monthly, "Data/clean/pdx_monthly.csv")

#importing data set used as predictors

# Gulf Coast Jet Fuel Spot Price per gallon (AVG)
fuel_price <- read_csv("Data/DJFUELUSGULF.csv") |> 
  rename(date = observation_date,
         price = "DJFUELUSGULF") |> 
  mutate(date = yearmonth(date)) |> 
  as_tsibble(index = date)
has_gaps(fuel_price)

autoplot(fuel_price, price)

# Portland Unemployment rate (not seasonally adjusted)
port_unemp <- read_csv("Data/PORT941UR.csv") |> 
  rename(date = "observation_date",
         unemp_rate = "PORT941UR") |> 
  mutate(date = yearmonth(date)) |> 
  filter(date >= yearmonth("1991 Jan")) |> 
  as_tsibble(index = date) 
has_gaps(port_unemp)
sum(is.na(port_unemp$unemp_rate))

port_unemp <- port_unemp |> 
  model(ARIMA(unemp_rate)) |> 
  interpolate(port_unemp)
autoplot(port_unemp, unemp_rate)

#University of Michigan Consumer Sentiment Survey Table 8: Expected change in financial situation in one year
us_sentiment <- read_csv("Data/sca-table8-on-2026-Nov-28.csv", skip = 1 ) |> 
  mutate( date = yearmonth(make_date(Year, Month))) |> 
  select(date, Relative) |> 
  filter(date >= yearmonth("1991 Jan")) |> 
  tsibble(index = date)

has_gaps(us_sentiment)
sum(is.na(us_sentiment$date))
autoplot(us_sentiment, Relative)

#joining predictor variables to target variable dataset
full_raw <- pdx_monthly |>
  full_join(port_unemp, by = "date") |>
  full_join(fuel_price, by = "date") |>
  full_join(us_sentiment, by = "date")

# Creating a table and formula to display needed lags for each variable
pass_delay <- 3

predictors <- tibble(
  predictor = c("price", "unemp_rate", "Relative"),
  publish_delay = c(0,1,0))

horizons <- c(1,3,6,12)

# Computing minimum lags needed for each predictor variable
lag_table <- expand_grid(predictors, h = horizons)
lag_table <- lag_table |> 
  mutate(min_lag = pmax(0, h - pass_delay + publish_delay))
lag_grid <- lag_table |> 
  select(predictor, h, min_lag) |> 
  pivot_wider(names_from = predictor, values_from = min_lag)
lags_needed <- lag_table |> 
  filter(min_lag > 0) |>            # lag 0 = original column, skip it
  distinct(predictor, min_lag)      # drop repeats
for (i in seq_len(nrow(lags_needed))) {
  pred <- lags_needed$predictor[i]
  k    <- lags_needed$min_lag[i]
  new_name <- paste0(pred, "_lag", k)
  
  full_raw[[new_name]] <- lag(full_raw[[pred]], k)
}

full_clean <- full_raw |> 
  mutate(log_pass = log(PASSENGERS)) |>
  filter(date >= yearmonth("2005 Jan"))

write_csv(full_clean, "Data/clean/full_clean.csv")

# Decomposing time series
gg_season(full_clean, log_pass)
gg_subseries(full_clean, log_pass)
stl_decomp <- full_clean |> 
  filter(!is.na(log_pass))
stl_decomp |> 
  model(STL(log_pass, robust = TRUE)) |> 
  components() |> 
  autoplot()

#Computing stl for non_logged PASSENGERS
features_decomp <- full_clean |> 
  filter(!is.na(PASSENGERS))  |> 
  features(PASSENGERS, feat_stl)

#Computing stl for logged PASSENGERS
features_decomp_log <- full_clean |> 
  filter(!is.na(log_pass))  |> 
  features(log_pass, feat_stl)

remainder_log <- full_clean |> 
  filter(!is.na(log_pass)) |> 
  model(STL(log_pass, robust = TRUE)) |> 
  components() |> 
  select(date, remainder) |> 
  mutate(remainder = round(remainder, 3))
autoplot(remainder_log, remainder)

# Calculating Standard deviation of remainder for logged passengers before COVID
normal_sd <- remainder_log |> 
  as_tibble() |> 
  filter(date < yearmonth("2020 Jan")) |> 
  summarize(sd = sd(remainder, na.rm = TRUE)) |> 
  pull(sd)
cutoff <- 3 * normal_sd

# Calculating Standard deviation of covid months compared to baseline
remainder_log |>         # Decomposition artifact 
  mutate(abnormal = abs(remainder) > cutoff) |> 
  filter(abnormal) |> 
  print(n = Inf)

#Calculating ratio of passengers between 2019 to 2020
full_clean <- full_clean |> 
  mutate(month = month(date), year = year(date)) 
base_2019 <- full_clean |> 
  as_tibble() |> 
  filter( year == 2019) |> 
  select(month, base_pass = PASSENGERS)
full_clean <- full_clean |> 
  left_join(base_2019, by = "month") |> 
  mutate(ratio_2019 = PASSENGERS / base_pass) 

#Creating seasonal dummies for each phase of covid spike (onset, collapse, and recovery)
full_clean <- full_clean |> 
  mutate(covid_onset = if_else(date == yearmonth( "2020 Mar"), 1, 0),
         covid_collapse = if_else(date >= yearmonth("2020 Apr") & date <= yearmonth("2020 Jun"), 1, 0),
         covid_plateau = ifelse(date >= yearmonth("2020 Jul") & date <= yearmonth("2021 Feb"), 1, 0),
         covid_recovery = if_else(date >= yearmonth("2021 Mar") & date <= yearmonth("2021 Jun"), 1, 0))

#ACF
full_clean |> 
  filter(!is.na(log_pass)) |> 
  ACF(log_pass) |> 
  autoplot()

# Removing the ragged edge from data frame
pass_data <- full_clean |> 
  filter(!is.na(PASSENGERS))

#Setting size of training sample
n_init <- pass_data |> 
  filter(date <= yearmonth("2022 March")) |> 
  nrow()

#Creating Cross-Validation Window
cv_data <- pass_data |> 
  stretch_tsibble(.init = n_init, .step = 1)

# Forecasting max 12 months ahead using benchmark models (SNAIVE, MEAN, and RW with drift)
bench_pass <- cv_data |> 
  model(snaive = SNAIVE(log(PASSENGERS)),
        mean = MEAN(log(PASSENGERS)),
        drift = RW(log(PASSENGERS) ~ drift())) |> 
  forecast( h = 12)


bench_pass <- bench_pass |> 
  group_by(.model, .id) |>
  mutate(h = row_number()) |> 
  ungroup() |>
  as_fable(response = "PASSENGERS", distribution = "PASSENGERS")

#Scoring benchmark models
accuracy(bench_pass, pass_data, by = c(".model", "h")) |> 
  filter( h %in% c(1,3,6,12)) |> 
  select(.model, h, RMSE, MAE, MASE) |> 
  arrange(h, RMSE) |> 
  kable(digits = 3, caption = "Forecast Accuracy of Benchmark Models for PDX Passengers")

#Creating a table of inputs for ARIMA model
inputs <- full_clean |> 
  as_tibble() |> 
  select(date, price, Relative, unemp_rate, starts_with("covid"), contains("_lag"))
future_12 <- new_data(cv_data,12) |> 
  left_join(inputs, by = "date")

# Computing ARIMA characteristics
arima_full <- pass_data |> 
  model(arima = ARIMA(log(PASSENGERS) ~ covid_onset + covid_collapse + covid_recovery + covid_plateau))

report(arima_full)

#ARIMA model with covid phase dummies
cv_arima_fc <- cv_data |> 
  model(
    arima = ARIMA(log(PASSENGERS) ~ covid_onset + covid_collapse + covid_recovery + covid_plateau)) 
 
cv_arima_fc <- cv_arima_fc |> 
  forecast(new_data = future_12)

#Scoring ARIMA model
cv_arima_fc <- cv_arima_fc |> 
  group_by(.id, .model) |> 
  mutate(h = row_number()) |> 
  ungroup() |> 
  as_fable(response = "PASSENGERS", distribution = PASSENGERS)

accuracy(cv_arima_fc, pass_data, by = c(".model", "h")) |> 
  filter(h %in% c(1, 3, 6, 12))

#Dynamic regression model 1 month ahead with ARIMA and predictors
future_1 <- new_data(cv_data, 1) |> 
  left_join(inputs, by = "date")

cv_dyn1_fc <- cv_data |> 
  model(dynreg_h1 = ARIMA(log(PASSENGERS) ~ covid_onset + covid_collapse + covid_recovery + covid_plateau + price +
                            unemp_rate + Relative)) |> 
  forecast(new_data = future_1)

#Dynamic regression model 3 months ahead with ARIMA and predictors
future_3 <- new_data(cv_data, 3) |> 
  left_join(inputs, by = "date") 

cv_dyn3_fc <- cv_data |> 
  model(dynreg_h3 = ARIMA(log(PASSENGERS) ~ covid_onset+ covid_collapse + covid_recovery + covid_plateau + price +
                            unemp_rate_lag1 + Relative)) |> 
  forecast(new_data = future_3) 

#Dynamic regression model 6 months ahead with ARIMA and predictors
future_6 <- new_data(cv_data, 6) |> 
  left_join(inputs, by = "date")

cv_dyn6_fc <- cv_data |> 
  model(dynreg_h6 = ARIMA(log(PASSENGERS) ~ covid_onset + covid_collapse + covid_recovery + covid_plateau +
                            price_lag3 + Relative_lag3 + unemp_rate_lag4)) |> 
  forecast(new_data = future_6)

#Dynamic regression model 12 months ahead with ARIMA and predictors
future_12 <- new_data(cv_data, 12) |>
  left_join(inputs, by = "date")

cv_dyn12_fc <- cv_data |> 
  model(dynreg_h12 = ARIMA(log(PASSENGERS) ~ covid_onset + covid_collapse + covid_recovery + covid_plateau +
                             price_lag9 + Relative_lag9 + unemp_rate_lag10)) |> 
  forecast(new_data = future_12)

# Reporting accuracy of dynamic regression models
label_h <- function(fc) {
  fc |> 
    group_by(.id, .model) |> 
    mutate(h = row_number()) |> 
    ungroup() |> 
    as_fable(response = "PASSENGERS", distribution = PASSENGERS)
}
dyn_acc <- bind_rows(
  accuracy(label_h(cv_dyn1_fc),  pass_data, by = c(".model", "h")) |> filter(h == 1),
  accuracy(label_h(cv_dyn3_fc),  pass_data, by = c(".model", "h")) |> filter(h == 3),
  accuracy(label_h(cv_dyn6_fc),  pass_data, by = c(".model", "h")) |> filter(h == 6),
  accuracy(label_h(cv_dyn12_fc), pass_data, by = c(".model", "h")) |> filter(h == 12)
)

dyn_acc |> select(.model, h, ME, RMSE, MAE, MAPE)
