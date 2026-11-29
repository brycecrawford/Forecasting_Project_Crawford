pacman::p_load(tidyverse,fpp3, scales)

# Load cleaned monthly data series created by clean_data.R
full_clean <- read_csv("Data/clean/full_clean.csv") |> 
  mutate(date = yearmonth(date)) |> 
  as_tsibble(index = date)
