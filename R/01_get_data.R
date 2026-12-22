# 01_get_data.R -- CDC PLACES (tract) + ACS 5-year, joined by tract GEOID, Georgia only
library(tidyverse)
library(sf)
library(tidycensus)
options(tigris_use_cache = TRUE)

ACS_YEAR <- 2022   # ACS 5-year endpoint; matches the PLACES 2024 release (2022 BRFSS data)

# ---- 1. CDC PLACES -----------------------------------------------------------
# "PLACES: Census Tract Data (GIS Friendly Format)" on data.cdc.gov (Socrata).
# The dataset ID changes with each annual release. Find the current one by searching
# "PLACES Census Tract Data GIS Friendly Format" at https://data.cdc.gov and copy the
# ID from the URL. If the download below errors, this is the first thing to check.
PLACES_ID <- "cwsq-ngmh"
places_url <- URLencode(sprintf(
  paste0("https://data.cdc.gov/resource/%s.csv?$where=stateabbr='GA' AND datavaluetypeid='CrdPrv' ",
         "AND measureid in('DIABETES','OBESITY','BPHIGH','CSMOKING')&$limit=50000"), PLACES_ID))

places_raw <- read_csv(places_url, col_types = cols(.default = "c"), show_col_types = FALSE)
message("PLACES columns:\n", paste(names(places_raw), collapse = ", "))

# Column names are lowercase like diabetes_crudeprev / obesity_crudeprev.
print(count(places_raw, year, datavaluetypeid))
# Long format: one row per tract x measure. Keep crude prevalence, pivot to one row per tract.
places <- places_raw |>
  filter(datavaluetypeid == "CrdPrv",
         measureid %in% c("DIABETES", "OBESITY", "BPHIGH", "CSMOKING")) |>
  arrange(desc(year)) |>   # if a tract-measure appears in several years, keep the latest
  transmute(GEOID = locationid, measureid, value = as.numeric(data_value)) |>
  distinct(GEOID, measureid, .keep_all = TRUE) |>
  pivot_wider(names_from = measureid, values_from = value) |>
  rename(diabetes = DIABETES, obesity = OBESITY, bphigh = BPHIGH, csmoking = CSMOKING)
stopifnot(nrow(places) > 2000)

# ---- 2. ACS covariates ------------------------------------------------------
# B01001: sex by age (65+ = male 020-025, female 044-049)
vars <- c(
  pop_total  = "B01001_001",
  m65_1 = "B01001_020", m65_2 = "B01001_021", m65_3 = "B01001_022",
  m65_4 = "B01001_023", m65_5 = "B01001_024", m65_6 = "B01001_025",
  f65_1 = "B01001_044", f65_2 = "B01001_045", f65_3 = "B01001_046",
  f65_4 = "B01001_047", f65_5 = "B01001_048", f65_6 = "B01001_049",
  med_income = "B19013_001",
  pov_total  = "B17001_001", pov_below = "B17001_002",
  edu_total  = "B15003_001",
  edu_ba = "B15003_022", edu_ma = "B15003_023", edu_pr = "B15003_024", edu_dr = "B15003_025",
  race_total = "B02001_001", race_black = "B02001_003"
)

acs <- get_acs(geography = "tract", state = "GA", variables = vars,
               year = ACS_YEAR, survey = "acs5", geometry = TRUE,
               output = "wide", cache_table = TRUE)

# Percent uninsured comes from subject table S2701 (civilian noninstitutionalized pop.)
unins <- get_acs(geography = "tract", state = "GA",
                 variables = c(pct_uninsured = "S2701_C05_001"),
                 year = ACS_YEAR, survey = "acs5", output = "wide") |>
  select(GEOID, pct_uninsured = pct_uninsuredE)

acs <- acs |>
  mutate(
    pct_65plus   = 100 * rowSums(across(matches("^[mf]65_\\d+E$"))) / pop_totalE,
    med_income_k = med_incomeE / 1000,
    pct_poverty  = 100 * pov_belowE / pov_totalE,
    pct_ba       = 100 * (edu_baE + edu_maE + edu_prE + edu_drE) / edu_totalE,
    pct_black    = 100 * race_blackE / race_totalE
  ) |>
  select(GEOID, pop = pop_totalE, med_income_k, pct_poverty, pct_ba,
         pct_black, pct_65plus) |>
  left_join(unins, by = "GEOID")

# ---- 3. Join + clean ---------------------------------------------------------
ga <- acs |>
  inner_join(places, by = "GEOID") |>
  filter(pop > 0) |>
  drop_na(diabetes, obesity, med_income_k, pct_uninsured, pct_65plus, pct_poverty, pct_ba) |>
  st_transform(5070)    # NAD83 / Conus Albers (projected, good for contiguity + maps)

message(sprintf("Tracts: ACS %d | PLACES %d | joined+complete %d",
                nrow(acs), nrow(places), nrow(ga)))
dir.create("data", showWarnings = FALSE)
saveRDS(ga, "data/ga_tracts.rds")
