################################################################################
# 01_building_full_panel.R 
################################################################################

################################################################################
# loading packages 
################################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(stringr)
  library(janitor)
  library(purrr)
  library(readxl)
  library(ipumsr)
  library(tibble)
  library(here)
})

################################################################################
# paths
################################################################################

RAW_DATA_DIR <- here("..", "Data")

RAND_PATH <- here("Data", "TL-A243-2-v4 State Firearm Law Database 6.0.xlsx")

# Agency-level UCR data are retained only for MSA and coverage.
PATH_UCR_AGENCY <- file.path(RAW_DATA_DIR, "Crime/offenses_known_yearly_1960_2024.csv")

# State-level estimated crime counts and population.
PATH_CRIME_CORGIS <- here("Data", "Crime", "state_crime.csv")
PATH_CRIME_FBI <- here("Data", "Crime", "estimated_crimes_1979_2025.csv")
PATH_LEOKA <- file.path(RAW_DATA_DIR, "102180-V15/leoka_yearly_1960_2024.csv")

PATH_INCAR_37986 <- file.path(RAW_DATA_DIR, "ICPSR_37986/DS0001/37986-0001-Data.rda")

PATH_ETHANOL_TXT <- file.path(RAW_DATA_DIR, "ethanol.txt")
PATH_CPS_DDI     <- file.path(RAW_DATA_DIR, "cps_00001.dat.xml")
FOLDER_LAUS      <- file.path(RAW_DATA_DIR, "Unemployment Rate")

PATH_BEA_PCPI <- file.path(RAW_DATA_DIR, "Income/Nominal Per Capita Personal Income.csv")
PATH_CPI      <- file.path(RAW_DATA_DIR, "Income/cpi_annual.csv")

PATH_DEMO_1970s     <- file.path(RAW_DATA_DIR, "Demographic/Demograpgic_1970-1979.csv")
PATH_DEMO_1980s     <- file.path(RAW_DATA_DIR, "Demographic/Demographic_1980-1990.xls")
PATH_DEMO_2000_2010 <- file.path(RAW_DATA_DIR, "Demographic/Demographic_2000-2010.csv")
PATH_DEMO_2010_2020 <- file.path(RAW_DATA_DIR, "Demographic/Demographic_2010-2020.csv")
PATH_DEMO_2020_2024 <- file.path(RAW_DATA_DIR, "Demographic/Demographic_2020-2024.csv")

YEARS_DEMO_1990s <- 1990:1999
PATHS_DEMO_1990s <- paste0(
  file.path(RAW_DATA_DIR, "Demographic/Demographic_"),
  YEARS_DEMO_1990s,
  ".txt"
)

ORIGIN_TOTAL_CODE <- 0
PANEL_START_YEAR  <- 1970
PANEL_END_YEAR    <- 2024

################################################################################
# output paths
################################################################################

OUT_PANEL_RAW_RDS <- here(
  "Data",
  "panel_full_raw.rds"
)

################################################################################
# global settings
################################################################################

# Minimum reporting months for agency-level UCR (MSA) and LEOKA only.
MIN_MONTHS_REPORTED <- 9

################################################################################
# crosswalks and reference objects 
################################################################################

exclude_states <- c(
  "district of columbia",
  "american samoa",
  "guam",
  "puerto rico",
  "virgin islands",
  "canal zone",
  "98"
)

state_crosswalk <- tibble(
  abb  = tolower(state.abb),
  name = tolower(state.name)
)

fips_map <- tibble(
  state_fips = c(1,2,4,5,6,8,9,10,11,12,13,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,32,33,34,35,36,37,38,39,40,41,42,44,45,46,47,48,49,50,51,53,54,55,56),
  state_abb  = c("AL","AK","AZ","AR","CA","CO","CT","DE","DC","FL","GA","HI","ID","IL","IN","IA","KS","KY","LA","ME","MD","MA","MI","MN","MS","MO",
                 "MT","NE","NV","NH","NJ","NM","NY","NC","ND","OH","OK","OR","PA","RI","SC","SD","TN","TX","UT","VT","VA","WA","WV","WI","WY")
) %>%
  mutate(
    state = tolower(state.name[match(state_abb, state.abb)]),
    state = ifelse(state_abb == "DC", "district of columbia", state)
  ) %>%
  select(state_fips, state)


################################################################################
# RTC adoption years
################################################################################

rtc_years <- tibble::tribble(
  ~state,             ~rtc_year,     ~rtc_year_2,
  "alabama",          1975,          NA_integer_,
  "alaska",           1995,          2003,
  "arizona",          1995,          NA_integer_,
  "arkansas",         1996,          NA_integer_,
  "california",       NA_integer_,   NA_integer_,
  "colorado",         2003,          NA_integer_,
  "connecticut",      1970,          NA_integer_,
  "delaware",         NA_integer_,   NA_integer_,
  "florida",          1988,          NA_integer_,
  "georgia",          1990,          NA_integer_,
  "hawaii",           NA_integer_,   NA_integer_,
  "idaho",            1990,          NA_integer_,
  "illinois",         2014,          NA_integer_,
  "indiana",          1980,          NA_integer_,
  "iowa",             2011,          NA_integer_,
  "kansas",           2007,          NA_integer_,
  "kentucky",         1997,          NA_integer_,
  "louisiana",        1996,          NA_integer_,
  "maine",            1986,          NA_integer_,
  "maryland",         NA_integer_,   NA_integer_,
  "massachusetts",    NA_integer_,   NA_integer_,
  "michigan",         2001,          NA_integer_,
  "minnesota",        2003,          NA_integer_,
  "mississippi",      1990,          NA_integer_,
  "missouri",         2004,          NA_integer_,
  "montana",          1992,          NA_integer_,
  "nebraska",         2007,          NA_integer_,
  "nevada",           1996,          NA_integer_,
  "new hampshire",    1959,          NA_integer_,
  "new jersey",       NA_integer_,   NA_integer_,
  "new mexico",       2004,          NA_integer_,
  "new york",         NA_integer_,   NA_integer_,
  "north carolina",   1996,          NA_integer_,
  "north dakota",     1986,          NA_integer_,
  "ohio",             2004,          NA_integer_,
  "oklahoma",         1996,          NA_integer_,
  "oregon",           1990,          NA_integer_,
  "pennsylvania",     1989,          1995,
  "rhode island",     NA_integer_,   NA_integer_,
  "south carolina",   1997,          NA_integer_,
  "south dakota",     1985,          NA_integer_,
  "tennessee",        1997,          NA_integer_,
  "texas",            1996,          NA_integer_,
  "utah",             1995,          NA_integer_,
  "vermont",          1970,          NA_integer_,
  "virginia",         1995,          NA_integer_,
  "washington",       1961,          NA_integer_,
  "west virginia",    1990,          NA_integer_,
  "wisconsin",        2012,          NA_integer_,
  "wyoming",          1995,          NA_integer_
) %>%
  mutate(
    state = tolower(trimws(state)),
    rtc_year = as.integer(rtc_year),
    rtc_year_2 = as.integer(rtc_year_2)
  )


################################################################################
# RAND firearm law database
################################################################################

rand_data <- read_excel(
  RAND_PATH,
  sheet = "Database"
)

################################################################################
# Constitutional Carry adoption years (RAND)
################################################################################

cc_years <- rand_data %>%
  filter(
    `Law Class` == "carrying a concealed weapon (ccw)",
    `Law Class Subtype` == "shall issue (permit not required)",
    `Effective Date Year` <= 2024
  ) %>%
  transmute(
    state = tolower(trimws(State)),
    constitutional_carry_date = as.Date(sprintf(
      "%04d-%02d-%02d",
      `Effective Date Year`, `Effective Date Month`, `Effective Date Day`
    ))
  ) %>%
  summarise(
    constitutional_carry_date = min(constitutional_carry_date),
    .by = state
  ) %>%
  mutate(
    constitutional_carry_year = as.integer(format(constitutional_carry_date, "%Y")),
    constitutional_carry_year = constitutional_carry_year +
      as.integer(as.integer(format(constitutional_carry_date, "%j")) >
                   as.integer(format(as.Date(paste0(constitutional_carry_year, "-12-31")), "%j")) / 2)
  )


################################################################################
# Additional RTC adoption years (RAND)
################################################################################

rtc_new_adoptions <- rand_data %>%
  filter(
    `Law Class` == "carrying a concealed weapon (ccw)",
    `Law Class Subtype` == "shall issue",
    tolower(trimws(State)) %in% c(
      "california", "hawaii", "maryland",
      "massachusetts", "new jersey", "new york"
    ),
    between(`Effective Date Year`, 2015, 2024)
  ) %>%
  transmute(
    state = tolower(trimws(State)),
    rtc_date = as.Date(sprintf(
      "%04d-%02d-%02d",
      `Effective Date Year`, `Effective Date Month`, `Effective Date Day`
    ))
  ) %>%
  summarise(rtc_date = min(rtc_date), .by = state) %>%
  mutate(rtc_rand_year = as.integer(format(rtc_date, "%Y")))


################################################################################
# Combined treatment years
################################################################################

treatment_years <- rtc_years %>%
  left_join(
    rtc_new_adoptions %>% select(state, rtc_rand_year),
    by = "state"
  ) %>%
  left_join(cc_years, by = "state") %>%
  mutate(rtc_year_extended = coalesce(rtc_year, rtc_rand_year))

################################################################################
# helpers
################################################################################

assert_exists <- function(path, label = NULL) {
  if (is.null(path) || length(path) != 1L || is.na(path)) {
    stop("Missing or invalid input path.")
  }
  if (!file.exists(path)) {
    stop("File not found: ", if (!is.null(label)) paste0("[", label, "] "), path)
  }
  invisible(TRUE)
}

safe_rate <- function(num, denom, scale = 1) {
  dplyr::if_else(!is.na(denom) & denom > 0, num / denom * scale, NA_real_)
}

# Preserve missing totals when every agency observation is missing.
sum_or_na <- function(x) {
  if (all(is.na(x))) return(NA_real_)
  sum(x, na.rm = TRUE)
}

prep_rtc <- function(rtc_tbl, panel_start_year = 1970, panel_end_year = 2024) {
  if (!"rtc_year_2" %in% names(rtc_tbl)) {
    rtc_tbl <- rtc_tbl %>% mutate(rtc_year_2 = NA_integer_)
  }
  
  tidyr::expand_grid(
    state = unique(rtc_tbl$state),
    year  = seq(panel_start_year, panel_end_year)
  ) %>%
    left_join(rtc_tbl, by = "state") %>%
    mutate(
      ever_rtc = if_else(!is.na(rtc_year), 1L, 0L),
      post_rtc = if_else(!is.na(rtc_year) & year >= rtc_year, 1L, 0L),
      treated_this_year = if_else(!is.na(rtc_year) & year == rtc_year, 1L, 0L),
      years_since_rtc = if_else(!is.na(rtc_year), year - rtc_year, NA_integer_),
      ever_rtc_2 = if_else(!is.na(rtc_year_2), 1L, 0L),
      post_rtc_2 = if_else(!is.na(rtc_year_2) & year >= rtc_year_2, 1L, 0L),
      treated_this_year_2 = if_else(!is.na(rtc_year_2) & year == rtc_year_2, 1L, 0L),
      years_since_rtc_2 = if_else(!is.na(rtc_year_2), year - rtc_year_2, NA_integer_)
    ) %>%
    arrange(state, year)
}

################################################################################
# state-level crime estimates (CORGIS and FBI CDE)
################################################################################

prep_crime_state_year <- function(path_corgis, path_fbi) {
  assert_exists(path_corgis, "CORGIS crime CSV")
  assert_exists(path_fbi, "FBI CDE crime file")

  # Historical FBI UCR statistics distributed via CORGIS.
  crime_corgis <- read_csv(path_corgis, show_col_types = FALSE) %>%
    transmute(
      state = tolower(trimws(State)),
      year = as.integer(Year),
      fbi_population = Data.Population,
      violent = Data.Totals.Violent.All,
      property = Data.Totals.Property.All,
      murder = Data.Totals.Violent.Murder,
      crime_source = "CORGIS"
    ) %>%
    filter(state %in% tolower(state.name),
           between(year, PANEL_START_YEAR, 1978))

  # The downloaded CDE file is an Excel workbook despite its .csv suffix.
  crime_fbi <- read_xlsx(path_fbi) %>%
    transmute(
      state = tolower(trimws(state_name)),
      year = as.integer(year),
      fbi_population = population,
      violent = violent_crime,
      property = property_crime,
      murder = homicide,
      crime_source = "FBI CDE"
    ) %>%
    filter(state %in% tolower(state.name),
           between(year, 1979, PANEL_END_YEAR))

  crime_state_year <- bind_rows(crime_corgis, crime_fbi) %>%
    arrange(state, year)

  # Validate the state-year keys and counts before merging.
  expected <- expand_grid(
    state = tolower(state.name),
    year = seq.int(PANEL_START_YEAR, PANEL_END_YEAR)
  )

  stopifnot(
    nrow(crime_state_year) == nrow(expected),
    !anyDuplicated(crime_state_year[c("state", "year")]),
    nrow(anti_join(expected, crime_state_year, by = c("state", "year"))) == 0L,
    all(is.finite(crime_state_year$fbi_population)),
    all(crime_state_year$fbi_population > 0),
    all(is.finite(crime_state_year$violent)),
    all(crime_state_year$violent > 0),
    all(is.finite(crime_state_year$property)),
    all(crime_state_year$property > 0),
    all(is.finite(crime_state_year$murder)),
    all(crime_state_year$murder >= 0)
  )

  crime_state_year
}

################################################################################
# agency-level UCR: metropolitan population share and coverage
################################################################################

prep_ucr_msa_state_year <- function(path_csv) {
  assert_exists(path_csv, "Agency-level UCR CSV")

  rtc_data <- read.csv(path_csv)

  rtc_data_clean <- rtc_data %>%
    mutate(
      state = tolower(trimws(state)),
      year  = as.integer(year)
    ) %>%
    filter(!is.na(state), !state %in% exclude_states)

  rtc_full <- rtc_data_clean %>%
    filter(number_of_months_reported >= MIN_MONTHS_REPORTED) %>%
    mutate(
      ucr_pop  = suppressWarnings(as.numeric(population)),
      in_msa = ifelse(
        !is.na(population_1_msa) |
          !is.na(population_2_msa) |
          !is.na(population_3_msa),
        1, 0
      ),
      msa_pop_ucr = ifelse(in_msa == 1, ucr_pop, 0)
    )

  rtc_full %>%
    group_by(state, year) %>%
    summarise(
      ucr_population     = sum_or_na(ucr_pop),
      msa_population_ucr = sum_or_na(msa_pop_ucr),
      agencies           = n(),
      .groups            = "drop"
    )
}

################################################################################
# LEOKA
################################################################################

prep_leoka_police <- function(path_csv) {
  assert_exists(path_csv, "LEOKA CSV")
  
  read.csv(path_csv) %>%
    mutate(
      state = tolower(trimws(state)),
      year  = as.integer(year)
    ) %>%
    filter(!is.na(state), !state %in% exclude_states) %>%
    filter(number_of_months_reported >= MIN_MONTHS_REPORTED) %>%
    group_by(state, year) %>%
    summarise(
      officers         = sum_or_na(total_employees_officers),
      civilians        = sum_or_na(total_employees_civilians),
      police_employees = sum_or_na(total_employees_total),
      leoka_population = sum_or_na(population),
      .groups = "drop"
    )
}


################################################################################
# incarceration 
################################################################################

prep_incarceration <- function(path_rda) {
  assert_exists(path_rda, "Incarceration RDA")
  
  env <- new.env(parent = emptyenv())
  load(path_rda, envir = env)
  
  objs <- ls(env)
  if (length(objs) == 0) stop("No objects found in RDA: ", path_rda)
  
  incarceration_data <- env[[objs[1]]]
  
  incarceration_data %>%
    transmute(
      state_raw = tolower(trimws(as.character(STATE))),
      year      = as.integer(YEAR),
      jur_tot   = suppressWarnings(as.numeric(JURTOTM)) + suppressWarnings(as.numeric(JURTOTF)),
      cus_tot   = suppressWarnings(as.numeric(CUSTOTT))
    ) %>%
    mutate(
      prisoners = case_when(
        !is.na(jur_tot) ~ jur_tot,
        is.na(jur_tot) & !is.na(cus_tot) ~ cus_tot,
        TRUE ~ NA_real_
      )
    ) %>%
    select(state_raw, year, prisoners) %>%
    left_join(state_crosswalk, by = c("state_raw" = "abb")) %>%
    mutate(state = name) %>%
    select(state, year, prisoners) %>%
    filter(!is.na(state), !state %in% exclude_states)
}


################################################################################
# ethanol 
################################################################################

prep_ethanol <- function(path_txt) {
  assert_exists(path_txt, "Ethanol TXT")
  
  lines <- readLines(path_txt, n = 500)
  data_start <- which(grepl("^\\s*\\d{4}", lines))[1]
  if (is.na(data_start)) stop("Could not detect data start in: ", path_txt)
  
  read_fwf(
    path_txt,
    fwf_positions(
      start = c(1, 6, 9, 43),
      end   = c(4, 7, 10, 47),
      col_names = c("year", "state_fips", "bev_type", "ethanol_pc14_raw")
    ),
    skip = data_start - 1
  ) %>%
    mutate(
      year = as.integer(year),
      state_fips = as.integer(state_fips),
      bev_type = as.integer(bev_type),
      ethanol_pc14 = as.numeric(ethanol_pc14_raw) / 10000
    ) %>%
    filter(bev_type == 4) %>%
    select(state_fips, year, ethanol_pc14) %>%
    left_join(fips_map, by = "state_fips") %>%
    mutate(state = tolower(trimws(state))) %>%
    filter(!is.na(state), !state %in% exclude_states, year >= PANEL_START_YEAR) %>%
    select(state, year, ethanol_pc14)
}

################################################################################
# poverty 
################################################################################

prep_poverty <- function(path_ddi_xml) {
  assert_exists(path_ddi_xml, "CPS DDI XML")
  
  ddi <- read_ipums_ddi(path_ddi_xml)
  data <- read_ipums_micro(ddi)
  
  data %>%
    filter(POVERTY != 0) %>%
    mutate(
      poor = case_when(
        POVERTY == 10 ~ 1,
        POVERTY %in% c(20, 21, 22, 23) ~ 0,
        TRUE ~ NA_real_
      )
    ) %>%
    filter(!is.na(poor)) %>%
    group_by(STATEFIP, YEAR) %>%
    summarise(
      poverty_rate = weighted.mean(poor, ASECWT) * 100,
      .groups = "drop"
    ) %>%
    rename(state_fips = STATEFIP, year = YEAR) %>%
    mutate(
      state_fips = as.integer(state_fips),
      year = as.integer(year)
    ) %>%
    left_join(fips_map, by = "state_fips") %>%
    mutate(state = tolower(trimws(state))) %>%
    filter(!is.na(state), !state %in% exclude_states, year >= PANEL_START_YEAR) %>%
    select(state, year, poverty_rate)
}

################################################################################
# unemployment 
################################################################################

clean_one_laus_excel <- function(file) {
  raw <- read_excel(file, col_names = FALSE)
  
  state_name <- basename(file) |>
    str_remove("\\.xlsx$") |>
    str_squish() |>
    tolower()
  
  state_name <- dplyr::recode(
    state_name,
    "dalaware"   = "delaware",
    "gerogia"    = "georgia",
    "conneticut" = "connecticut"
  )
  
  header_row <- which(tolower(trimws(as.character(raw[[1]]))) == "year")[1]
  if (is.na(header_row)) stop("Header row with 'Year' not found in: ", basename(file))
  
  new_names <- raw[header_row, ] |>
    unlist(use.names = FALSE) |>
    as.character()
  
  dat <- raw[(header_row + 1):nrow(raw), , drop = FALSE]
  names(dat) <- new_names
  dat <- remove_empty(dat, which = c("rows", "cols"))
  
  dat |>
    rename(year = Year) |>
    mutate(
      year  = suppressWarnings(as.integer(as.character(year))),
      state = state_name
    ) |>
    filter(!is.na(year)) |>
    pivot_longer(
      cols = any_of(month.abb),
      names_to = "month",
      values_to = "unemp_rate"
    ) |>
    mutate(
      month = match(month, month.abb),
      unemp_rate = suppressWarnings(as.numeric(unemp_rate))
    ) |>
    filter(!is.na(month), !is.na(unemp_rate)) |>
    select(state, year, month, unemp_rate)
}

prep_unemployment <- function(folder_laus) {
  if (!dir.exists(folder_laus)) stop("Folder not found: ", folder_laus)
  
  files <- list.files(folder_laus, pattern = "\\.xlsx$", full.names = TRUE)
  if (length(files) == 0) stop("No .xlsx files found in: ", folder_laus)
  
  map_dfr(files, clean_one_laus_excel) |>
    group_by(state, year) |>
    summarise(
      unemp_rate = mean(unemp_rate, na.rm = TRUE),
      .groups = "drop"
    ) |>
    filter(
      !state %in% c("district of columbia", "puerto rico"),
      year >= PANEL_START_YEAR,
      year <= PANEL_END_YEAR
    ) |>
    arrange(state, year)
}

################################################################################
# income 
################################################################################

prep_income <- function(path_bea_pcpi, path_cpi) {
  assert_exists(path_bea_pcpi, "BEA nominal PCPI CSV")
  assert_exists(path_cpi, "CPI annual CSV")
  
  bea <- read_csv(
    path_bea_pcpi,
    skip = 3,
    trim_ws = TRUE,
    show_col_types = FALSE
  ) %>%
    mutate(GeoName = str_squish(str_replace_all(GeoName, "\\*", "")))
  
  income_nominal <- bea %>%
    filter(str_length(GeoFIPS) == 5) %>%
    filter(suppressWarnings(as.numeric(GeoFIPS)) < 90000) %>%
    filter(GeoName != "United States") %>%
    pivot_longer(
      cols = matches("^[0-9]{4}$"),
      names_to = "year",
      values_to = "pcpi_nominal"
    ) %>%
    mutate(
      year = as.integer(year),
      state = tolower(trimws(GeoName)),
      pcpi_nominal = suppressWarnings(as.numeric(pcpi_nominal))
    ) %>%
    select(state, year, pcpi_nominal)
  
  cpi_clean <- read_csv(path_cpi, show_col_types = FALSE) %>%
    rename(year = observation_date, cpi = CPIAUCSL) %>%
    mutate(
      year = as.integer(substr(as.character(year), 1, 4)),
      cpi  = suppressWarnings(as.numeric(cpi))
    ) %>%
    select(year, cpi)
  
  income_nominal %>%
    left_join(cpi_clean, by = "year") %>%
    mutate(pcpi_real = pcpi_nominal * 100 / cpi) %>%
    filter(!is.na(state), !is.na(year), !state %in% exclude_states, year >= PANEL_START_YEAR) %>%
    select(state, year, pcpi_nominal, pcpi_real)
}


################################################################################
# Demo6 + total_pop_demo 
################################################################################

prep_demo6 <- function(path_1970s,
                       path_1980s,
                       paths_1990s,
                       path_2000_2010,
                       path_2010_2020,
                       path_2020_2024,
                       origin_total_code = 0,
                       panel_start_year = 1970) {
  
  exclude_state_fips <- c("11", "72", "60", "66", "69", "78")
  
  fips_to_state <- fips_map %>%
    filter(state != "district of columbia") %>%
    transmute(state_name = state, state = sprintf("%02d", state_fips)) %>%
    select(state, state_name)

  assert_exists(path_1970s, "1970s demographics")
  assert_exists(path_1980s, "1980s demographics")
  assert_exists(path_2000_2010, "2000-2010 demographics")
  assert_exists(path_2010_2020, "2010-2020 demographics")
  assert_exists(path_2020_2024, "2020-2024 demographics")
  walk(paths_1990s, assert_exists, label = "1990s demographics txt")
  
  data_1970s_raw <- read_csv(
    path_1970s,
    col_names = c(
      "year","fips","race_sex",
      "under_5","age_5_9","age_10_14","age_15_19","age_20_24",
      "age_25_29","age_30_34","age_35_39","age_40_44","age_45_49",
      "age_50_54","age_55_59","age_60_64","age_65_69",
      "age_70_74","age_75_79","age_80_84","age_85_plus"
    ),
    show_col_types = FALSE
  )
  
  total_1970_1979 <- data_1970s_raw %>%
    pivot_longer(
      cols = under_5:age_85_plus,
      names_to = "age_raw",
      values_to = "population"
    ) %>%
    mutate(
      state = substr(sprintf("%05d", as.numeric(fips)), 1, 2),
      population = as.numeric(population)
    ) %>%
    filter(!state %in% exclude_state_fips) %>%
    group_by(state, year) %>%
    summarise(total_pop_demo = sum(population, na.rm = TRUE), .groups = "drop")
  
  demo_1970_1979 <- data_1970s_raw %>%
    pivot_longer(
      cols = under_5:age_85_plus,
      names_to = "age_group_raw",
      values_to = "population"
    ) %>%
    mutate(
      state = substr(sprintf("%05d", as.numeric(fips)), 1, 2),
      population = as.numeric(population),
      sex = case_when(
        race_sex %in% c(1, 3, 5) ~ 1,
        race_sex %in% c(2, 4, 6) ~ 2,
        TRUE ~ NA_real_
      ),
      race = case_when(
        race_sex %in% c(1, 2) ~ 1,
        race_sex %in% c(3, 4) ~ 2,
        TRUE ~ 3
      ),
      age_group = case_when(
        age_group_raw == "age_15_19" ~ 1,
        age_group_raw %in% c("age_20_24", "age_25_29", "age_30_34", "age_35_39") ~ 2,
        TRUE ~ NA_real_
      )
    ) %>%
    filter(!state %in% exclude_state_fips, sex == 1, !is.na(age_group)) %>%
    group_by(state, year, race, age_group) %>%
    summarise(population = sum(population, na.rm = TRUE), .groups = "drop")
  
  sheets_1980s <- excel_sheets(path_1980s)
  
  raw_1980_1989 <- map_dfr(sheets_1980s, function(sheet_name) {
    read_excel(path_1980s, sheet = sheet_name, skip = 5) %>%
      clean_names() %>%
      filter(!is.na(year_of_estimate)) %>%
      mutate(
        state = substr(as.character(fips_state_and_county_codes), 1, 2),
        year  = as.integer(year_of_estimate)
      ) %>%
      filter(!state %in% exclude_state_fips)
  })
  
  total_1980_1989 <- raw_1980_1989 %>%
    pivot_longer(
      cols = under_5_years:x85_years_and_over,
      names_to = "age_raw",
      values_to = "population"
    ) %>%
    mutate(population = as.numeric(population)) %>%
    group_by(state, year) %>%
    summarise(total_pop_demo = sum(population, na.rm = TRUE), .groups = "drop")
  
  demo_1980_1989 <- raw_1980_1989 %>%
    pivot_longer(
      cols = under_5_years:x85_years_and_over,
      names_to = "age_group_raw",
      values_to = "population"
    ) %>%
    mutate(
      population = as.numeric(population),
      sex = case_when(
        str_detect(race_sex_indicator, "female") ~ 2,
        str_detect(race_sex_indicator, "male") ~ 1,
        TRUE ~ NA_real_
      ),
      race = case_when(
        str_detect(race_sex_indicator, "^White") ~ 1,
        str_detect(race_sex_indicator, "^Black") ~ 2,
        TRUE ~ 3
      ),
      age_group = case_when(
        age_group_raw == "x15_to_19_years" ~ 1,
        age_group_raw %in% c("x20_to_24_years", "x25_to_29_years", "x30_to_34_years", "x35_to_39_years") ~ 2,
        TRUE ~ NA_real_
      )
    ) %>%
    filter(sex == 1, !is.na(age_group)) %>%
    group_by(state, year, race, age_group) %>%
    summarise(population = sum(population, na.rm = TRUE), .groups = "drop")
  
  read_1990s_file <- function(path, exclude_state_fips) {
    read_table(
      path,
      col_names = c("year","fips","agegrp","race_sex","origin","population"),
      col_types = cols(
        year       = col_integer(),
        fips       = col_integer(),
        agegrp     = col_integer(),
        race_sex   = col_integer(),
        origin     = col_integer(),
        population = col_double()
      )
    ) %>%
      mutate(
        year = 1900 + year,
        fips = sprintf("%05d", as.integer(fips)),
        state = substr(fips, 1, 2),
        population = as.numeric(population)
      ) %>%
      filter(!state %in% exclude_state_fips)
  }
  
  raw_1990_1999 <- map_dfr(paths_1990s, read_1990s_file, exclude_state_fips = exclude_state_fips)
  
  total_1990_1999 <- raw_1990_1999 %>%
    group_by(state, year) %>%
    summarise(total_pop_demo = sum(population, na.rm = TRUE), .groups = "drop")
  
  demo_1990_1999 <- raw_1990_1999 %>%
    mutate(
      sex = case_when(
        race_sex %in% c(1, 3, 5, 7) ~ 1,
        race_sex %in% c(2, 4, 6, 8) ~ 2,
        TRUE ~ NA_real_
      ),
      race = case_when(
        race_sex %in% c(1, 2) ~ 1,
        race_sex %in% c(3, 4) ~ 2,
        TRUE ~ 3
      ),
      age_group = case_when(
        agegrp == 4 ~ 1,
        agegrp %in% c(5, 6, 7, 8) ~ 2,
        TRUE ~ NA_real_
      )
    ) %>%
    filter(sex == 1, !is.na(age_group)) %>%
    group_by(state, year, race, age_group) %>%
    summarise(population = sum(population, na.rm = TRUE), .groups = "drop")
  
  data_2000_2010 <- read_csv(path_2000_2010, show_col_types = FALSE)
  
  pop_long_2000_2010 <- data_2000_2010 %>%
    pivot_longer(
      cols = matches("^POPESTIMATE7\\d{4}$"),
      names_to = "year",
      values_to = "population"
    ) %>%
    mutate(
      year = as.integer(str_extract(year, "\\d{4}$")),
      state = sprintf("%02d", as.integer(STATE)),
      sex = SEX,
      race = RACE,
      origin = ORIGIN,
      age = AGE,
      population = as.numeric(population)
    ) %>%
    filter(!state %in% exclude_state_fips)
  
  total_2000_2010 <- pop_long_2000_2010 %>%
    filter(origin == origin_total_code, sex == 0) %>%
    group_by(state, year) %>%
    summarise(total_pop_demo = sum(population, na.rm = TRUE), .groups = "drop")
  
  demo_2000_2010 <- pop_long_2000_2010 %>%
    filter(origin == origin_total_code) %>%
    mutate(
      sex = case_when(sex == 1 ~ 1, sex == 2 ~ 2, TRUE ~ NA_real_),
      race = case_when(
        race == 1 ~ 1,
        race == 2 ~ 2,
        race %in% c(3, 4, 5, 6) ~ 3,
        TRUE ~ NA_real_
      ),
      age_group = case_when(
        age >= 15 & age <= 19 ~ 1,
        age >= 20 & age <= 39 ~ 2,
        TRUE ~ NA_real_
      )
    ) %>%
    filter(sex == 1, !is.na(age_group)) %>%
    group_by(state, year, race, age_group) %>%
    summarise(population = sum(population, na.rm = TRUE), .groups = "drop")
  
  data_2010_2020 <- read_csv(path_2010_2020, show_col_types = FALSE)
  
  pop_long_2010_2020 <- data_2010_2020 %>%
    pivot_longer(
      cols = matches("^(POPESTIMATE|CENSUS)\\d{4}"),
      names_to = "year",
      values_to = "population"
    ) %>%
    mutate(
      year = as.integer(str_extract(year, "\\d{4}$")),
      state = sprintf("%02d", as.integer(STATE)),
      sex = SEX,
      race = RACE,
      origin = ORIGIN,
      age = AGE,
      population = as.numeric(population)
    ) %>%
    filter(!state %in% exclude_state_fips)
  
  total_2010_2020 <- pop_long_2010_2020 %>%
    filter(origin == origin_total_code, sex == 0) %>%
    group_by(state, year) %>%
    summarise(total_pop_demo = sum(population, na.rm = TRUE), .groups = "drop") %>%
    filter(year >= 2011, year <= 2019)
  
  demo_2010_2020 <- pop_long_2010_2020 %>%
    filter(origin == origin_total_code) %>%
    mutate(
      sex = case_when(sex == 1 ~ 1, sex == 2 ~ 2, TRUE ~ NA_real_),
      race = case_when(
        race == 1 ~ 1,
        race == 2 ~ 2,
        race %in% c(3, 4, 5, 6) ~ 3,
        TRUE ~ NA_real_
      ),
      age_group = case_when(
        age >= 15 & age <= 19 ~ 1,
        age >= 20 & age <= 39 ~ 2,
        TRUE ~ NA_real_
      )
    ) %>%
    filter(
      sex == 1,
      !is.na(age_group),
      year >= 2011,
      year <= 2019
    ) %>%
    group_by(state, year, race, age_group) %>%
    summarise(population = sum(population, na.rm = TRUE), .groups = "drop")
  
  data_2020_2024 <- read_csv(path_2020_2024, show_col_types = FALSE)
  
  pop_long_2020_2024 <- data_2020_2024 %>%
    pivot_longer(
      cols = starts_with("POPESTIMATE"),
      names_to = "year",
      values_to = "population"
    ) %>%
    mutate(
      year = as.integer(gsub("POPESTIMATE", "", year)),
      state = sprintf("%02d", as.integer(STATE)),
      sex = SEX,
      race = RACE,
      origin = ORIGIN,
      age = AGE,
      population = as.numeric(population)
    ) %>%
    filter(!state %in% exclude_state_fips)
  
  total_2020_2024 <- pop_long_2020_2024 %>%
    filter(origin == origin_total_code, sex == 0) %>%
    group_by(state, year) %>%
    summarise(total_pop_demo = sum(population, na.rm = TRUE), .groups = "drop") %>%
    filter(year >= 2020)
  
  demo_2020_2024 <- pop_long_2020_2024 %>%
    filter(origin == origin_total_code) %>%
    mutate(
      sex = case_when(sex == 1 ~ 1, sex == 2 ~ 2, TRUE ~ NA_real_),
      race = case_when(
        race == 1 ~ 1,
        race == 2 ~ 2,
        race %in% c(3, 4, 5, 6) ~ 3,
        TRUE ~ NA_real_
      ),
      age_group = case_when(
        age >= 15 & age <= 19 ~ 1,
        age >= 20 & age <= 39 ~ 2,
        TRUE ~ NA_real_
      )
    ) %>%
    filter(
      sex == 1,
      !is.na(age_group),
      year >= 2020
    ) %>%
    group_by(state, year, race, age_group) %>%
    summarise(population = sum(population, na.rm = TRUE), .groups = "drop")
  
  demo_counts_all <- bind_rows(
    demo_1970_1979,
    demo_1980_1989,
    demo_1990_1999,
    demo_2000_2010,
    demo_2010_2020,
    demo_2020_2024
  )
  
  total_pop_all <- bind_rows(
    total_1970_1979,
    total_1980_1989,
    total_1990_1999,
    total_2000_2010,
    total_2010_2020,
    total_2020_2024
  )
  
  dups_total <- total_pop_all %>%
    count(state, year) %>%
    filter(n > 1)
  
  if (nrow(dups_total) > 0) {
    print(dups_total)
    stop("Duplicate state-year rows in total_pop_all.")
  }
  
  demo6_counts <- demo_counts_all %>%
    mutate(
      group = case_when(
        race == 1 & age_group == 1 ~ "white_male_15_19",
        race == 1 & age_group == 2 ~ "white_male_20_39",
        race == 2 & age_group == 1 ~ "black_male_15_19",
        race == 2 & age_group == 2 ~ "black_male_20_39",
        race == 3 & age_group == 1 ~ "other_male_15_19",
        race == 3 & age_group == 2 ~ "other_male_20_39",
        TRUE ~ NA_character_
      )
    ) %>%
    filter(!is.na(group)) %>%
    group_by(state, year, group) %>%
    summarise(population = sum(population, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(
      names_from = group,
      values_from = population,
      values_fill = 0
    )
  
  demo6_counts %>%
    left_join(total_pop_all, by = c("state", "year")) %>%
    mutate(
      white_male_15_19 = white_male_15_19 / total_pop_demo,
      white_male_20_39 = white_male_20_39 / total_pop_demo,
      black_male_15_19 = black_male_15_19 / total_pop_demo,
      black_male_20_39 = black_male_20_39 / total_pop_demo,
      other_male_15_19 = other_male_15_19 / total_pop_demo,
      other_male_20_39 = other_male_20_39 / total_pop_demo
    ) %>%
    left_join(fips_to_state, by = "state") %>%
    mutate(state = state_name) %>%
    select(
      state, year, total_pop_demo,
      white_male_15_19,
      white_male_20_39,
      black_male_15_19,
      black_male_20_39,
      other_male_15_19,
      other_male_20_39
    ) %>%
    filter(year >= panel_start_year) %>%
    arrange(state, year)
}

################################################################################
# run pipeline 
################################################################################

crime_state_year <- prep_crime_state_year(
  path_corgis = PATH_CRIME_CORGIS,
  path_fbi = PATH_CRIME_FBI
)

ucr_msa_state_year <- prep_ucr_msa_state_year(PATH_UCR_AGENCY) %>%
  filter(year >= PANEL_START_YEAR)

demo6_state_year <- prep_demo6(
  path_1970s        = PATH_DEMO_1970s,
  path_1980s        = PATH_DEMO_1980s,
  paths_1990s       = PATHS_DEMO_1990s,
  path_2000_2010    = PATH_DEMO_2000_2010,
  path_2010_2020    = PATH_DEMO_2010_2020,
  path_2020_2024    = PATH_DEMO_2020_2024,
  origin_total_code = ORIGIN_TOTAL_CODE,
  panel_start_year  = PANEL_START_YEAR
)

police_state_year <- prep_leoka_police(PATH_LEOKA) %>%
  filter(year >= PANEL_START_YEAR)

incarceration_state_year <- prep_incarceration(PATH_INCAR_37986) %>%
  filter(year >= PANEL_START_YEAR)

ethanol_state_year <- prep_ethanol(PATH_ETHANOL_TXT)
poverty_state_year <- prep_poverty(PATH_CPS_DDI)
unemp_state_year   <- prep_unemployment(FOLDER_LAUS)
rtc_state_year <- prep_rtc(treatment_years, PANEL_START_YEAR, PANEL_END_YEAR)
income_state_year  <- prep_income(PATH_BEA_PCPI, PATH_CPI)

panel_full_raw <- demo6_state_year %>%
  left_join(crime_state_year, by = c("state", "year"),
            relationship = "one-to-one") %>%
  left_join(ucr_msa_state_year, by = c("state", "year")) %>%
  left_join(police_state_year, by = c("state", "year")) %>%
  left_join(incarceration_state_year, by = c("state", "year")) %>%
  left_join(ethanol_state_year, by = c("state", "year")) %>%
  left_join(poverty_state_year, by = c("state", "year")) %>%
  left_join(unemp_state_year, by = c("state", "year")) %>%
  left_join(income_state_year, by = c("state", "year")) %>%
  left_join(rtc_state_year, by = c("state", "year")) %>%
  mutate(
    # State-level crime data have already been validated.
    # Keep the existing zero-reporting check for LEOKA.
    invalid_police_year = coalesce(police_employees == 0 & officers == 0, FALSE)
  ) %>%
  mutate(
    police_employees = if_else(invalid_police_year, NA_real_, as.numeric(police_employees)),
    officers = if_else(invalid_police_year, NA_real_, as.numeric(officers)),
    civilians = if_else(invalid_police_year, NA_real_, as.numeric(civilians))
  ) %>%
  select(-invalid_police_year) %>%
  mutate(
    violent_rate           = safe_rate(violent, fbi_population, 100000),
    property_rate          = safe_rate(property, fbi_population, 100000),
    murder_rate            = safe_rate(murder, fbi_population, 100000),
    police_per_100k        = safe_rate(police_employees, leoka_population, 100000),
    officers_per_100k      = safe_rate(officers, leoka_population, 100000),
    incarceration_per_100k = safe_rate(prisoners, total_pop_demo, 100000),
    msa_share              = safe_rate(msa_population_ucr, ucr_population, 100)
  ) %>%
  arrange(state, year) %>%
  group_by(state) %>%
  mutate(
    incarceration_per_100k_lag = lag(incarceration_per_100k, 1),
    police_per_100k_lag        = lag(police_per_100k, 1)
  ) %>%
  ungroup()

################################################################################
# save raw panel
################################################################################

# Check that the full panel retains all state-year crime observations.
stopifnot(
  nrow(panel_full_raw) == nrow(crime_state_year),
  !anyDuplicated(panel_full_raw[c("state", "year")]),
  nrow(anti_join(crime_state_year, panel_full_raw,
                 by = c("state", "year"))) == 0L,
  all(is.finite(panel_full_raw$violent_rate)),
  all(is.finite(panel_full_raw$property_rate)),
  all(is.finite(panel_full_raw$murder_rate))
)

saveRDS(panel_full_raw, OUT_PANEL_RAW_RDS)
