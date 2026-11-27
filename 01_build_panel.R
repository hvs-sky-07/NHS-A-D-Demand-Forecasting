# =====================================================================
# build_panel.R
# NHS A&E Trust-Month Panel: reproducible build for the feasibility study
# Runs top to bottom  on a clean session. Outputs the modelling panel
# and the exhibits cited in the proposal.
# =====================================================================

# ---- 0. PACKAGES -----------------------------------------------------
required <- c("here","readr","dplyr","tidyr","stringr","lubridate",
              "readODS","janitor","terra","sf","purrr","ISOweek")
missing  <- required [!required %in% rownames(installed.packages())]
if (length(missing)) install.packages(missing)
invisible(lapply(required, library, character.only = TRUE))

filter   <- dplyr::filter
lag      <- dplyr::lag
interval <- lubridate::interval
options(scipen = 999, dplyr.summarise.inform = FALSE)

# ---- 1. PATHS --------------------------------------------------------
path_raw <- here::here("data", "raw")   # see data/README.md for sources
path_interim   <- here::here("data", "interim")
path_processed <- here::here("data", "processed")
path_outputs   <- here::here("outputs")
for (p in c(path_interim, path_processed, path_outputs))
  dir.create(p, showWarnings = FALSE, recursive = TRUE)
# here::here() resolves paths from the repository root (marked by the .here file)
ae_csv    <- file.path(path_raw, "ae_provider_panel.csv")
ohid_file <- list.files(path_raw, recursive = TRUE,
                        pattern = "catchment.*\\.ods$", full.names = TRUE)[1]
stopifnot("ae_provider_panel.csv missing" = file.exists(ae_csv),
          "OHID .ods missing"             = !is.na(ohid_file))

# ---- 2. A&E SPINE + CONTINUITY MAPPING -------------------------------
ae_raw <- readr::read_csv(ae_csv, show_col_types = FALSE,
                          col_types = cols(code = col_character(),
                                           name = col_character(),
                                           type1 = col_double(),
                                           type2 = col_double(),
                                           type3 = col_double(),
                                           period = col_date()))

# predecessor -> successor map (data-confirmed dates; ODS-verified successors)
continuity_map <- tibble::tribble(
  ~predecessor, ~successor,
  "RW3","R0A","RM2","R0A","RE9","R0B","RLN","R0B","RNL","RNN",
  "RBA","RH5","RA4","RH5","RDZ","R0D","RD3","R0D","RFW","RQM",
  "RQQ","RGN","RGQ","RDE","RR1","RRK","RJF","RTG","RQ6","REM",
  "RQ8","RAJ","RDD","RAJ","RA3","RA7","RC1","RC9","RXH","RYR",
  "RW6","RM3","RBZ","RH8","RVY","RBN","RAP","RAL"
)

specialist_drop <- c("RAN","RBQ","RBV","REN","REP","RET","RGM",
                     "RL1","RP4","RP6","RPC","RPY","RRJ",
                     "RBS","RCU")   # <- added: paediatric specialists, zero 65+ catchment

ae_trust <- ae_raw |>
  filter(str_detect(code, "^R[A-Z0-9]{2}$"), !is.na(type1)) |>
  left_join(continuity_map, by = c("code" = "predecessor")) |>
  mutate(trust_code = coalesce(successor, code)) |>
  group_by(trust_code, period) |>
  summarise(type1 = sum(type1, na.rm = TRUE),
            type2 = sum(type2, na.rm = TRUE),
            type3 = sum(type3, na.rm = TRUE), .groups = "drop")

cat("Part 2 OK | trusts after mapping:", n_distinct(ae_trust$trust_code),
    "| rows:", nrow(ae_trust), "\n")

# ---- 3. OHID BACKBONE + COHORT JOIN ----------------------------------
# Reads the OHID workbook (header sits below title rows, so detect it),
# builds the emergency-catchment offset + modifiers, and inner-joins onto
# the continuity-corrected spine. Inner join = cohort filter to acute trusts.

YEAR <- 2024   # single held-constant catchment vintage (2023/2024 available)

# find the real header row (the one containing "Trustcode", letters only)
read_ohid_sheet <- function(file, sheet) {
  raw  <- readODS::read_ods(file, sheet = sheet, col_names = FALSE)
  norm <- function(x) gsub("[^a-z]", "", tolower(as.character(x)))
  hdr  <- which(apply(raw, 1, function(r) any(norm(r) == "trustcode")))[1]
  if (is.na(hdr)) stop(sheet, ": Trustcode header not found")
  readODS::read_ods(file, sheet = sheet, skip = hdr - 1) |> janitor::clean_names()
}

ohid_pop_raw    <- read_ohid_sheet(ohid_file, "Trust_analysis")
ohid_imd_raw    <- read_ohid_sheet(ohid_file, "Deprivation")
ohid_lookup_raw <- read_ohid_sheet(ohid_file, "Trust_area_lookup")

# offset + full age structure: emergency catchment population per trust.
# OHID provides 19 five-year bands; we aggregate to 7 policy-relevant bands
# and express each as a share of catchment population (comparable across trusts).
# Shares sum to 1, so one band is held as reference in any model (collinearity).

# map each OHID five-year band to a coarser band
band_map <- function(ag) {
  lo <- readr::parse_number(ag)          # lower edge: "00 to 04" -> 0, "90+" -> 90
  dplyr::case_when(
    lo <  5  ~ "age_0_4",
    lo < 15  ~ "age_5_14",
    lo < 25  ~ "age_15_24",
    lo < 45  ~ "age_25_44",
    lo < 65  ~ "age_45_64",
    lo < 75  ~ "age_65_74",
    TRUE     ~ "age_75_plus"
  )
}

ohid_offset <- ohid_pop_raw |>
  filter(admission_type == "Emergency", catchment_year == YEAR) |>
  mutate(catchment_population = as.numeric(catchment_population),
         band = band_map(age_group)) |>
  group_by(trust_code) |>
  mutate(catchment_pop = sum(catchment_population, na.rm = TRUE)) |>  # total per trust
  group_by(trust_code, band, catchment_pop) |>
  summarise(band_pop = sum(catchment_population, na.rm = TRUE), .groups = "drop") |>
  mutate(share = band_pop / catchment_pop) |>
  select(trust_code, catchment_pop, band, share) |>
  tidyr::pivot_wider(names_from = band, values_from = share, values_fill = 0) |>
  # keep the original 65+ share too, so existing code/exhibits still work
  mutate(share_65_plus = age_65_74 + age_75_plus,
         pop_65_plus   = share_65_plus * catchment_pop)

cat("age bands built | trusts:", nrow(ohid_offset),
    "| band cols:", paste(grep("^age_", names(ohid_offset), value = TRUE), collapse = ", "), "\n")


# the seven shares must sum to ~1 for every trust
ohid_offset |>
  transmute(trust_code,
            band_sum = age_0_4 + age_5_14 + age_15_24 + age_25_44 +
              age_45_64 + age_65_74 + age_75_plus) |>
  summarise(min = min(band_sum), max = max(band_sum)) |> print()

# the new 65+ share must match your old single-band figure (median ~0.196)
cat("median share_65_plus:", round(median(ohid_offset$share_65_plus), 3), "\n")

# catchment IMD (emergency, same vintage)
ohid_imd <- ohid_imd_raw |>
  filter(admission_type == "Emergency", catchment_year == YEAR) |>
  transmute(trust_code, imd_score = as.numeric(imd_score))

# region + trust type (note OHID's single-s spelling of "commisioning")
ohid_geo <- ohid_lookup_raw |>
  transmute(trust_code, region = commisioning_region, trust_type)

# assemble backbone, drop specialist (no Type 1 A&E) trusts
ohid_backbone <- ohid_offset |>
  left_join(ohid_imd, by = "trust_code") |>
  left_join(ohid_geo, by = "trust_code") |>
  filter(!trust_code %in% specialist_drop)

# JOIN onto the spine (inner join = acute cohort filter)
panel <- ae_trust |>
  inner_join(ohid_backbone, by = "trust_code")

cat("Part 3 OK | cohort trusts:", n_distinct(panel$trust_code),
    "| rows:", nrow(panel),
    "| catchment median:", round(median(ohid_backbone$catchment_pop)),
    "| missing offset:", sum(is.na(panel$catchment_pop)), "\n")


# ---- 4. CALENDAR + COVID FEATURES ------------------------------------
# Now that the spine has its trusts and offset, We add the time-based
# features. Two groups here: normal calendar terms, and the COVID regime.
# We are dating COVID from what the national A&E series actually showed, not
# just guessing month boundaries.

panel <- panel |>
  arrange(trust_code, period) |>
  mutate(
    # --- basic calendar features ---
    month_num     = month(period),
    month_fac     = factor(month_num, levels = 1:12),  # seasonal dummies for the models later
    year          = year(period),
    days_in_month = days_in_month(period),             # needed for the per-day fix below
    
    # A&E attendances look seasonal but part of that is just month length
    # (Feb has 28 days). Dividing by days strips out that calendar artefact
    # so the models see real demand, not a 28-vs-31 effect.
    type1_per_day = type1 / days_in_month,
    
    # --- COVID as a structured regime, not a single on/off flag ---
    # pre: normal. acute: the collapse Mar-2020 to Feb-2021 (Type 1 fell to ~52%).
    # recovery: from Mar-2021, when demand climbed back above pre-COVID levels.
    covid_phase = case_when(
      period <  as.Date("2020-03-01") ~ "pre",
      period <= as.Date("2021-02-01") ~ "acute",
      TRUE                            ~ "recovery"
    ) |> factor(levels = c("pre", "acute", "recovery")),
    
    # a recovery trend: 0 during pre/acute, then counts months since reopening,
    # so the model can pick up the post-COVID overshoot rather than a flat return
    months_post_covid = pmax(0, lubridate::interval(as.Date("2021-03-01"), period) %/% months(1))
  )

# quick sanity checks so we know the feature block behaved
cat("Part 4 OK | phase counts:",
    paste(names(table(panel$covid_phase)), table(panel$covid_phase),
          sep = "=", collapse = "  "), "\n")
cat("  NAs in new features:",
    sum(is.na(panel$type1_per_day)) + sum(is.na(panel$covid_phase)),
    "| months_post_covid range:", paste(range(panel$months_post_covid), collapse = "-"), "\n")


# ---- 5. CLIMATE: HadUK-Grid 1km -> trust points ----------------------
# Temperature and rainfall come as yearly netCDF grids (12 monthly layers).
# We extract each trust's value at its representative LSOA centroid (already
# in EPSG:27700, matching the grids). The grid read is slow, so we cache the
# extracted result: after the first run this loads from disk in an instant.

climate_cache <- file.path(path_interim, "climate_extracted.csv")

if (file.exists(climate_cache)) {
  # fast path: reuse the saved extraction
  climate <- readr::read_csv(climate_cache, show_col_types = FALSE)
  
} else {
  # slow path: read the netCDF grids once, then save
  nc <- list.files(path_raw, pattern = "\\.nc$", recursive = TRUE, full.names = TRUE)
  centroid_csv <- list.files(path_raw, pattern = "PopCentroids.*2021.*\\.csv$",
                             recursive = TRUE, full.names = TRUE)[1]
  stopifnot("netCDF grids missing"   = length(nc) > 0,
            "LSOA centroids missing" = !is.na(centroid_csv))
  
  centroids <- readr::read_csv(centroid_csv, show_col_types = FALSE) |>
    dplyr::select(lsoa21cd = LSOA21CD, x, y)
  
  trust_pts_df <- ohid_lookup_raw |>
    filter(trust_code %in% unique(panel$trust_code)) |>
    transmute(trust_code, lsoa21cd = lower_super_output_area_code_lsoa21cd) |>
    left_join(centroids, by = "lsoa21cd") |>
    filter(!is.na(x), !is.na(y))
  
  pts <- terra::vect(trust_pts_df, geom = c("x", "y"), crs = "EPSG:27700")
  
  extract_var <- function(files, varname) {
    purrr::map_dfr(files, function(f) {
      r  <- terra::rast(f)
      yr <- substr(stringr::str_extract(basename(f), "\\d{6}"), 1, 4)
      v  <- terra::extract(r, pts, ID = FALSE)
      v |>
        mutate(trust_code = trust_pts_df$trust_code) |>
        tidyr::pivot_longer(-trust_code, names_to = "layer", values_to = varname) |>
        group_by(trust_code) |>
        mutate(month = as.Date(sprintf("%s-%02d-01", yr, row_number()))) |>
        ungroup() |>
        select(trust_code, month, all_of(varname))
    })
  }
  
  tas_files  <- sort(nc[grepl("tas",      basename(nc))])
  rain_files <- sort(nc[grepl("rainfall", basename(nc))])
  
  climate <- full_join(
    extract_var(tas_files,  "mean_temp"),
    extract_var(rain_files, "rainfall"),
    by = c("trust_code", "month")
  )
  
  readr::write_csv(climate, climate_cache)   # save so next run is fast
}

# --- join climate onto the panel (runs on either path) ---
panel <- panel |>
  left_join(climate, by = c("trust_code", "period" = "month"))

# --- sense-check ---
jan_check <- climate |>
  filter(trust_code %in% c("RA9","R0B","RNN"), month(month) == 1) |>
  group_by(trust_code) |>
  summarise(jan_temp = round(mean(mean_temp), 1), .groups = "drop")

cat("Part 5 OK | climate rows:", nrow(climate),
    "| missing temp in panel:", sum(is.na(panel$mean_temp)), "\n")
cat("  Jan temps (RA9 south / R0B NE / RNN Cumbria):",
    paste(jan_check$trust_code, jan_check$jan_temp, sep = "=", collapse = "  "), "\n")


# ---- 6. FLU: national monthly ILI index ------------------------------
# Flu is national (England-only in the source), so it joins on month alone
# and every trust in a given month gets the same value. We pull the RCGP ILI
# consultation rate from Figure_21 of the UKHSA weekly workbook. This file
# holds several seasons as columns; we currently have 6 seasons, so flu is
# present for those months and NA elsewhere (a known gap, filled later if
# the extra seasons are fetched).

flu_file <- list.files(path_raw, pattern = "influenza.*\\.ods$",
                       recursive = TRUE, full.names = TRUE)[1]

if (!is.na(flu_file)) {
  # Figure_21 header sits on row 5 (title/notes above it)
  f21 <- readODS::read_ods(flu_file, sheet = "Figure_21", skip = 4)
  names(f21)[1] <- "week_number"
  
  flu_monthly <- f21 |>
    # force season columns to character first: the current season has "[z]"
    # markers that make its column text, which would clash on pivot otherwise
    mutate(across(-week_number, as.character)) |>
    pivot_longer(-week_number, names_to = "season", values_to = "ili") |>
    mutate(ili = suppressWarnings(as.numeric(ili))) |>   # "[z]" -> NA
    filter(!is.na(ili)) |>
    mutate(
      # a surveillance season runs week 27 -> week 26 of the next year, so
      # weeks 27-52 belong to the first year, weeks 1-26 to the second
      yr_start = as.integer(str_extract(season, "^\\d{4}")),
      yr_end   = as.integer(str_extract(season, "\\d{4}$")),
      iso_year = if_else(week_number >= 27, yr_start, yr_end),
      # ISO week number -> the Monday of that week -> its calendar month
      month = floor_date(
        ISOweek::ISOweek2date(sprintf("%d-W%02d-1", iso_year, week_number)), "month")
    ) |>
    group_by(month) |>
    summarise(ili_rate = mean(ili, na.rm = TRUE), .groups = "drop")
  
  panel <- panel |>
    left_join(flu_monthly, by = c("period" = "month"))
} else {
  # if the flu file is not present, keep the column so downstream code is stable
  panel$ili_rate <- NA_real_
  warning("flu file not found; ili_rate set to NA")
}

cat("Part 6 OK | months with flu:", sum(!is.na(unique(panel$ili_rate))),
    "| panel rows with flu:", sum(!is.na(panel$ili_rate)),
    "| without:", sum(is.na(panel$ili_rate)), "\n")


# ---- 7. FINALISE THE MODELLING PANEL ---------------------------------
# Three things here: trim to the window where all features exist, mark the
# genuine data gaps as missing (so they don't masquerade as real values),
# and make the panel structurally complete so lag features line up later.


# --- 7a. feature-bounded analysis window ---
# The A&E data runs to May-2026 but climate stops Dec-2025, so the modelling
# window ends there. We keep the panel object at this window.
WINDOW_START <- as.Date("2015-06-01")
WINDOW_END   <- as.Date("2025-12-01")

model_df <- panel |>
  filter(period >= WINDOW_START, period <= WINDOW_END) |>
  arrange(trust_code, period)

# --- 7b. handle the genuine data-quality issues we found ---
# One spurious zero (RFR, Nov-2016) is implausible for an acute trust, so we
# treat it as missing rather than a real zero-attendance month. Two trusts
# (RHQ, RWH) have short reporting gaps; we mark those as missing too.
model_df <- model_df |>
  mutate(type1 = if_else(trust_code == "RFR" & period == as.Date("2016-11-01"),
                         NA_real_, type1))

# --- 7c. make the panel structurally complete ---
# Insert an explicit row for every trust x every month in its own span, with
# NA where the outcome is genuinely unobserved. This keeps each series
# continuous in month order, which the lag-12 features will need.
model_df <- model_df |>
  group_by(trust_code) |>
  complete(period = seq(min(period), max(period), by = "month")) |>
  ungroup()

# --- 7d. save the completed panel ---
readr::write_csv(model_df, file.path(path_processed, "ae_modelling_panel.csv"))

cat("Part 7 OK | rows:", nrow(model_df),
    "| trusts:", n_distinct(model_df$trust_code),
    "| months:", n_distinct(model_df$period),
    "| type1 missing:", sum(is.na(model_df$type1)), "\n")
cat("  saved: data/processed/ae_modelling_panel.csv\n")


# ---- 7.5 FEATURE ENGINEERING (leakage-safe) --------------------------
# Temporal predictors for the ML models (LightGBM, XGBoost, LSTM).
# CRITICAL: every feature at month t uses ONLY data from t-1 or earlier.
# Built per trust, in month order, on the structurally-complete panel so
# lags align to real calendar gaps. Lags use the raw type1 count (the
# forecast target scale). NAs at each series start are expected and kept.
# ARIMAX does NOT use these; it models autoregression internally.

if (!"slider" %in% rownames(installed.packages())) install.packages("slider")
library(slider)   # leakage-safe sliding windows; install if missing
model_df <- model_df |>
  arrange(trust_code, period) |>
  group_by(trust_code) |>
  mutate(
    # --- simple lags of the count ---
    lag_1  = lag(type1, 1),
    lag_2  = lag(type1, 2),
    lag_3  = lag(type1, 3),
    lag_6  = lag(type1, 6),
    lag_12 = lag(type1, 12),
    lag_13 = lag(type1, 13),          # needed for YoY growth + seasonal diff
    
    # --- lagged rolling means (PREVIOUS n months, excluding current) ---
    # .before = n, .after = -1 makes the window end at t-1, never touching t
    roll_mean_3  = slider::slide_dbl(type1, mean, na.rm = TRUE,
                                     .before = 3,  .after = -1, .complete = TRUE),
    roll_mean_12 = slider::slide_dbl(type1, mean, na.rm = TRUE,
                                     .before = 12, .after = -1, .complete = TRUE),
    
    # --- EWMA over recent months, leakage-safe (weights recent months more) ---
    # computed on lagged series so it never includes the current month
    ewma_3 = slider::slide_dbl(
      lag(type1, 1), .before = 5, .after = 0, .complete = FALSE,
      .f = function(x) {
        x <- x[!is.na(x)]
        if (length(x) == 0) return(NA_real_)
        w <- 0.5 ^ (rev(seq_along(x)) - 1)   # most recent gets highest weight
        sum(w * x) / sum(w)
      }),
    
    # --- growth features, from PAST values only ---
    mom_growth = (lag_1 - lag_2) / lag_2,          # month-on-month
    yoy_growth = (lag_1 - lag_13) / lag_13,         # year-on-year
    seasonal_diff = lag_1 - lag_13,                 # change vs same period last year
    
    # --- one normalised momentum feature (size-comparable) ---
    momentum = (lag_1 - roll_mean_3) / roll_mean_3,
    
    # --- cyclical month encoding (Dec and Jan sit adjacent) ---
    month_sin = sin(2 * pi * month_num / 12),
    month_cos = cos(2 * pi * month_num / 12),
    
    # --- cheap calendar extras ---
    quarter   = ceiling(month_num / 3),
    is_winter = as.integer(month_num %in% c(12, 1, 2))
  ) |>
  ungroup()

cat("Part 7.5 OK | new feature columns added\n")
cat("  rows:", nrow(model_df), "| cols:", ncol(model_df), "\n")


# 1. structural check: lag_12 must equal type1 from exactly 12 months earlier
leak_test <- model_df |>
  arrange(trust_code, period) |>
  group_by(trust_code) |>
  mutate(manual_lag12 = lag(type1, 12)) |>
  ungroup() |>
  filter(!is.na(lag_12), !is.na(manual_lag12)) |>
  summarise(max_mismatch = max(abs(lag_12 - manual_lag12)))
cat("lag_12 integrity (should be 0):", leak_test$max_mismatch, "\n")

# 2. leakage smell test: no engineered feature should have |r| ~ 1 with current type1
feat_cols <- c("lag_1","lag_2","lag_3","lag_6","lag_12","roll_mean_3",
               "roll_mean_12","ewma_3","mom_growth","yoy_growth",
               "seasonal_diff","momentum")
cors <- sapply(feat_cols, function(f)
  cor(model_df[[f]], model_df$type1, use = "complete.obs"))
cat("\nfeature vs current type1 correlations (none should be ~1.0):\n")
print(round(sort(cors, decreasing = TRUE), 3))

# 3. NA pattern: lag_12 should be NA for the first 12 months of each trust
na_check <- model_df |>
  group_by(trust_code) |>
  summarise(first_lag12_na = sum(is.na(lag_12[1:12])), .groups = "drop")
cat("\ntrusts where first 12 months of lag_12 are NA (should be all 119):",
    sum(na_check$first_lag12_na == 12), "\n")

roll_check <- model_df |>
  mutate(manual_roll3 = (lag_1 + lag_2 + lag_3) / 3) |>
  filter(!is.na(roll_mean_3), !is.na(manual_roll3)) |>
  summarise(max_diff = max(abs(roll_mean_3 - manual_roll3)))
cat("roll_mean_3 excludes current month (should be ~0):", roll_check$max_diff, "\n")


readr::write_csv(model_df, file.path(path_processed, "ae_modelling_panel_features.csv"))
cat("frozen feature panel saved |", nrow(model_df), "rows,",
    ncol(model_df), "cols,", n_distinct(model_df$trust_code), "trusts\n")



# =====================================================================
# ---- 8. REPORT EXHIBITS ----------------------------------------------
# Everything below reads only the completed panel and writes figures/tables
# to /outputs. Build (parts 1-7) and reporting (part 8) are kept separate:
# construct the data first, then report from it.
# =====================================================================
library(ggplot2); library(scales)

# a clean, consistent house style for every figure (professional look)
theme_report <- theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        plot.title    = element_text(face = "bold", size = 13),
        plot.subtitle = element_text(colour = "grey30"),
        axis.title    = element_text(colour = "grey20"))
ggsave2 <- function(name, plot, w = 9, h = 5)
  ggsave(file.path(path_outputs, name), plot, width = w, height = h, dpi = 300)

# analysis frame: drop the structural-NA rows for plotting real observations
plot_df <- model_df |> filter(!is.na(type1))

# ---- GROUP A: NATIONAL DEMAND STORY ---------------------------------
# ---- A0. Outcome distribution
pOUT <- ggplot(filter(model_df, !is.na(type1)), aes(type1 / 1000)) +
  geom_histogram(bins = 40, fill = "#2e75b6", colour = "white") +
  labs(title = "Distribution of monthly Type 1 attendances",
       subtitle = "119 acute Trusts, June 2015 to December 2025",
       x = "Monthly Type 1 attendances (thousands)", y = "Count of Trust-months") +
  theme_report
ggsave2("A0_outcome_distribution.png", pOUT)
print(pOUT)
cat("mean:", round(mean(model_df$type1, na.rm = TRUE)),
    " median:", round(median(model_df$type1, na.rm = TRUE)), "\n")


# A1. National monthly Type 1 attendances: growth, COVID collapse, recovery
national <- plot_df |>
  group_by(period) |>
  summarise(total_type1 = sum(type1), .groups = "drop")

pA1 <- ggplot(national, aes(period, total_type1 / 1e6)) +
  annotate("rect", xmin = as.Date("2020-03-01"), xmax = as.Date("2021-02-01"),
           ymin = -Inf, ymax = Inf, fill = "grey85", alpha = 0.5) +
  annotate("text", x = as.Date("2020-08-15"), y = 0.85,
           label = "COVID\nacute phase", size = 3, colour = "grey30") +
  geom_line(colour = "#1f4e79", linewidth = 0.9) +
  scale_y_continuous(labels = comma) +
  labs(title = "National Type 1 A&E attendances, 119 acute trusts",
       subtitle = "Monthly totals, June 2015 to December 2025",
       x = NULL, y = "Attendances (millions)") +
  theme_report
print(pA1)
ggsave2("A1_national_demand.png", pA1)

# A2. Seasonality: average attendances by calendar month (per-day, pre-COVID)
# uses the days-in-month correction, so this is real seasonality not month length
season <- plot_df |>
  filter(period < as.Date("2020-03-01")) |>
  group_by(month_num) |>
  summarise(mean_per_day = mean(type1_per_day), .groups = "drop")

pA2 <- ggplot(season, aes(factor(month_num), mean_per_day)) +
  geom_col(fill = "#2e75b6") +
  scale_x_discrete(labels = month.abb) +
  coord_cartesian(ylim = c(330, 370)) +          # zoom to where the variation lives
  labs(title = "A&E demand seasonality (pre-COVID)",
       subtitle = "Mean attendances per day by month. Note: y-axis zoomed to show the pattern",
       x = NULL, y = "Attendances per day") +
  theme_report
print(pA2)
ggsave2("A2_seasonality_zoom.png", pA2)

cat("Group A OK | national demand + seasonality written to /outputs\n")
cat("  peak month total:", round(max(national$total_type1)),
    "| COVID trough:", round(min(national$total_type1)), "\n")



# ---- GROUP B: CROSS-SECTIONAL VARIATION & RELATIONSHIPS -------------
# One row per trust: its average monthly demand and its fixed characteristics.
# These motivate the research questions (deprivation -> RQ2, weather -> RQ1).
trust_summary <- plot_df |>
  group_by(trust_code) |>
  summarise(mean_type1  = mean(type1),
            catchment_pop = first(catchment_pop),
            imd_score   = first(imd_score),
            region      = first(region), .groups = "drop") |>
  mutate(attend_per_1000 = mean_type1 / catchment_pop * 1000)

# B1. How much does demand vary between trusts? (size distribution)
pB1 <- ggplot(trust_summary, aes(mean_type1 / 1000)) +
  geom_histogram(bins = 25, fill = "#2e75b6", colour = "white") +
  labs(title = "Trust size varies widely",
       subtitle = "Distribution of mean monthly Type 1 attendances across 119 trusts",
       x = "Mean monthly attendances (thousands)", y = "Number of trusts") +
  theme_report
print(pB1)
ggsave2("B1_trust_size_dist.png", pB1)

# B2. Demand vs deprivation (attendance rate per 1,000 vs catchment IMD)
pB2 <- ggplot(trust_summary, aes(imd_score, attend_per_1000)) +
  geom_point(colour = "#1f4e79", alpha = 0.7, size = 2) +
  geom_smooth(method = "lm", se = TRUE, colour = "#c00000", fill = "grey80") +
  labs(title = "A&E attendance rate rises with deprivation",
       subtitle = "Each point is a trust: attendance per 1,000 catchment vs catchment IMD",
       x = "Catchment IMD score (higher = more deprived)",
       y = "Attendances per 1,000 population") +
  theme_report
print(pB2)
ggsave2("B2_demand_vs_imd.png", pB2)

# B3 & B4. Demand vs weather, at monthly national level (the RQ1 relationships)
weather_nat <- plot_df |>
  group_by(period) |>
  summarise(per_day  = sum(type1) / mean(days_in_month),
            mean_temp = mean(mean_temp, na.rm = TRUE),
            rainfall  = mean(rainfall, na.rm = TRUE), .groups = "drop") |>
  filter(!is.na(mean_temp))

pB3 <- ggplot(weather_nat, aes(mean_temp, per_day / 1000)) +
  geom_point(colour = "#1f4e79", alpha = 0.6) +
  geom_smooth(method = "loess", se = TRUE, colour = "#c00000", fill = "grey80") +
  labs(title = "A&E demand vs temperature",
       subtitle = "Monthly national attendances per day vs mean temperature",
       x = "Mean temperature (\u00B0C)", y = "Attendances per day (thousands)") +
  theme_report
print(pB3)
ggsave2("B3_demand_vs_temp.png", pB3)

pB4 <- ggplot(weather_nat, aes(rainfall, per_day / 1000)) +
  geom_point(colour = "#1f4e79", alpha = 0.6) +
  geom_smooth(method = "loess", se = TRUE, colour = "#c00000", fill = "grey80") +
  labs(title = "A&E demand vs rainfall",
       subtitle = "Monthly national attendances per day vs total rainfall",
       x = "Monthly rainfall (mm)", y = "Attendances per day (thousands)") +
  theme_report
print(pB4)
ggsave2("B4_demand_vs_rain.png", pB4)

cat("Group B OK | 4 figures written\n")
cat("  IMD-demand correlation:",
    round(cor(trust_summary$imd_score, trust_summary$attend_per_1000), 3), "\n")


# ---- GROUP C: DATA-QUALITY & ASSOCIATION TABLES --------------------
library(readr)

# C1. Summary statistics table (mean, median, SD, min, max) for numeric vars
num_vars <- plot_df |>
  select(type1, catchment_pop, share_65_plus, imd_score,
         mean_temp, rainfall, ili_rate)

summary_tbl <- num_vars |>
  tidyr::pivot_longer(everything(), names_to = "variable", values_to = "value") |>
  filter(!is.na(value)) |>
  group_by(variable) |>
  summarise(n = n(),
            mean   = round(mean(value), 2),
            median = round(median(value), 2),
            sd     = round(sd(value), 2),
            min    = round(min(value), 2),
            max    = round(max(value), 2), .groups = "drop")
write_csv(summary_tbl, file.path(path_outputs, "C1_summary_statistics.csv"))
print(summary_tbl)

# C2. Correlation matrix of numeric features (rubric requires association analysis)
cor_mat <- num_vars |> filter(if_all(everything(), ~ !is.na(.))) |> cor()
cor_long <- as.data.frame(as.table(round(cor_mat, 2)))

pC2 <- ggplot(cor_long, aes(Var1, Var2, fill = Freq)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = Freq), size = 3) +
  scale_fill_gradient2(low = "#c00000", mid = "white", high = "#1f4e79",
                       midpoint = 0, limits = c(-1, 1), name = "r") +
  labs(title = "Correlation matrix of numeric features",
       x = NULL, y = NULL) +
  theme_report +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave2("C2_correlation_matrix.png", pC2, w = 8, h = 7)
print(pC2)

# C3. Missing-data summary per column (rubric: data-quality assessment)
missing_tbl <- model_df |>
  summarise(across(everything(), ~ sum(is.na(.)))) |>
  tidyr::pivot_longer(everything(), names_to = "variable", values_to = "n_missing") |>
  mutate(pct_missing = round(100 * n_missing / nrow(model_df), 1)) |>
  arrange(desc(n_missing))
write_csv(missing_tbl, file.path(path_outputs, "C3_missing_summary.csv"))
print(missing_tbl)

# C4. Reconciliation: our panel Type 1 vs the published national totals
national_control <- tibble::tribble(
  ~fy, ~national_type1,
  "2016/17",15262758,"2017/18",15372467,"2018/19",15679999,"2019/20",15810686,
  "2020/21",12287284,"2021/22",16137559,"2022/23",16202978,"2023/24",16525835,
  "2024/25",16763266
)
recon <- plot_df |>
  mutate(fy_start = if_else(month(period) >= 4, year(period), year(period) - 1L),
         fy = paste0(fy_start, "/", substr(fy_start + 1, 3, 4))) |>
  group_by(fy) |> summarise(panel_type1 = sum(type1), .groups = "drop") |>
  inner_join(national_control, by = "fy") |>
  mutate(diff_pct = round(100 * (panel_type1 - national_type1) / national_type1, 3))
write_csv(recon, file.path(path_outputs, "C4_reconciliation.csv"))
print(recon)

cat("\nGroup C OK | summary stats, correlation matrix, missing summary, reconciliation written\n")



# =====================================================================
# ---- 9. PRELIMINARY REGRESSION (PROOF-OF-CONCEPT, NOT A FORECAST) ----
# An exploratory multiple linear regression to check that the assembled
# predictors carry explanatory information and the data support modelling.
# This is an association check ONLY. The dissertation uses forecasting
# models with rolling-origin temporal validation (see methodology).
# Outcome: monthly Type 1 attendances. Catchment population is a size
# control (logged, as it is highly skewed). ili_rate is omitted here
# (48.8% missing) and noted as a limitation for the full study.
# =====================================================================
library(broom)   # tidy coefficient table

reg_df <- model_df |>
  filter(!is.na(type1)) |>
  transmute(
    type1,
    log_catchment = log(catchment_pop),   # size control on a sensible scale
    share_65_plus,
    imd_score,
    mean_temp,
    rainfall,
    covid_phase,                          # the structured regime
    month_fac                             # seasonal terms
  ) |>
  filter(if_all(everything(), ~ !is.na(.)))

poc_model <- lm(type1 ~ ., data = reg_df)

# --- headline fit statistics ---
poc_glance <- broom::glance(poc_model)
pred  <- predict(poc_model)
rmse  <- sqrt(mean((reg_df$type1 - pred)^2))
mae   <- mean(abs(reg_df$type1 - pred))

cat("Part 9 | proof-of-concept regression\n")
cat("  observations:      ", nrow(reg_df), "\n")
cat("  Adjusted R-squared:", round(poc_glance$adj.r.squared, 4), "\n")
cat("  F-statistic:       ", round(poc_glance$statistic, 1),
    " on p-value", format.pval(poc_glance$p.value), "\n")
cat("  RMSE:              ", round(rmse, 1), "\n")
cat("  MAE:               ", round(mae, 1), "\n")

# --- coefficient table (estimates, SE, t, p) written for the report ---
poc_coefs <- broom::tidy(poc_model) |>
  mutate(across(where(is.numeric), ~ round(., 4)))
readr::write_csv(poc_coefs, file.path(path_outputs, "D1_regression_coefficients.csv"))
print(poc_coefs, n = 30)


# --- predicted vs observed (feasibility, not forecast accuracy) ---
pD2 <- tibble::tibble(observed = reg_df$type1, predicted = pred) |>
  ggplot(aes(observed / 1000, predicted / 1000)) +
  geom_point(colour = "#1f4e79", alpha = 0.15, size = 0.8) +
  geom_abline(slope = 1, intercept = 0, colour = "#c00000", linewidth = 0.8) +
  labs(title = "Preliminary regression: predicted vs observed",
       subtitle = "In-sample fit of the proof-of-concept model (not a forecast evaluation)",
       x = "Observed attendances (thousands)",
       y = "Predicted attendances (thousands)") +
  theme_report
ggsave2("D2_pred_vs_observed.png", pD2)
print(pD2)



# reconcile the FULL continuity-corrected spine (before cohort filter)
# this validates data ingestion; the 119-trust cohort is a separate modelling choice
recon_spine <- ae_trust |>
  filter(!is.na(type1)) |>
  mutate(fy_start = if_else(month(period) >= 4, year(period), year(period) - 1L),
         fy = paste0(fy_start, "/", substr(fy_start + 1, 3, 4))) |>
  group_by(fy) |> summarise(spine_type1 = sum(type1), .groups = "drop") |>
  inner_join(national_control, by = "fy") |>
  mutate(diff_pct = round(100 * (spine_type1 - national_type1) / national_type1, 3))
print(recon_spine)

readr::write_csv(recon_spine, file.path(path_outputs, "C4a_reconciliation_spine.csv"))
# recon (the cohort one at -0.75%) is already saved as C4_reconciliation.csv
