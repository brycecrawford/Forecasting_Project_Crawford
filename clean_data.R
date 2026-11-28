pacman::p_load(tidyverse,fpp3, scales)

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
  select(date, Relative, "Better Off", Worse) |> 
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


  
