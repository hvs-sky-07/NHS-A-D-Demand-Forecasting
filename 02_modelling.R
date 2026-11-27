# =====================================================================
# 02_Modelling.R
# NHS A&E Type 1 forecasting: full model ladder + evaluation + diagnostics.

# FULL MODEL LADDER
#   M1  seasonal-naive        benchmark
#   M2  ARIMAX                per-trust, log-scale, refined xreg
#   M3  LightGBM              pooled; three documented variants
#         3a base       log-target, admissible features
#         3b +trust     adds trust baseline + seasonal-index features
#         3c deviation  target = log(type1) - trust_log_base  [FINAL LGB]
#   M4  XGBoost              deviation target; robustness check
#   M5  Ensemble            ARIMAX + LightGBM-dev, simple average [BEST]
#   M6  Prophet             per-trust, univariate; proposal-completeness
#   M7  Hierarchical        MinT + bottom-up over Trust/Region/England
# =====================================================================


# =====================================================================
# ---- 0. SETUP -------------------------------------------------------
# dplyr verbs are pinned AFTER the fable/tsibble stack, because those
# packages mask select/filter/lag/etc. Pinning once here keeps every
# downstream verb pointing at dplyr.
# =====================================================================
library(here); library(readr); library(dplyr); library(tidyr)
library(lubridate); library(purrr)
library(forecast); library(lightgbm); library(xgboost)
library(tsibble); library(fabletools); library(fable); library(feasts)
library(prophet)

select    <- dplyr::select
filter    <- dplyr::filter
mutate    <- dplyr::mutate
transmute <- dplyr::transmute
lag       <- dplyr::lag
`%||%`    <- function(a, b) if (is.null(a)) b else a
options(scipen = 999, dplyr.summarise.inform = FALSE)

path_interim   <- here::here("data", "interim")
path_processed <- here::here("data", "processed")
path_outputs   <- here::here("outputs")
for (p in c(path_interim, path_processed, path_outputs))
  dir.create(p, showWarnings = FALSE, recursive = TRUE)


# =====================================================================
# ---- 1. PARAMETERS & SHARED HELPERS ---------------------------------
# =====================================================================
HORIZONS     <- c(1, 3, 6)
FIRST_ORIGIN <- as.Date("2019-12-01")
LAST_ORIGIN  <- as.Date("2025-06-01")
WINDOW_START <- as.Date("2015-06-01")
origins      <- seq(FIRST_ORIGIN, LAST_ORIGIN, by = "month")

KEY          <- c("trust_code", "origin", "horizon", "target")
PHASE_LEVELS <- c("pre", "acute", "recovery")
CAT_FEATURES <- c("covid_phase", "quarter", "is_winter")

# boosting hyperparameters (fixed a priori; not tuned per origin)
MAX_ROUNDS  <- 1000
STOP_ROUNDS <- 50
VAL_MONTHS  <- 6

# COVID regime of a target month (calendar-deterministic)
covid_phase_of <- function(d) dplyr::case_when(
  d <  as.Date("2020-03-01") ~ "pre",
  d <= as.Date("2021-02-01") ~ "acute",
  TRUE                       ~ "recovery"
)

# Direct-forecasting admissible feature set for horizon h.
# A lag_k feature for target t+h needs month t+h-k, known at origin t
# only if k >= h. lag_1-derived features are admissible at h = 1 only.
admissible_features <- function(h) {
  lag_ok    <- c("lag_1","lag_2","lag_3","lag_6","lag_12")[c(1,2,3,6,12) >= h]
  recent_ok <- if (h == 1)
    c("roll_mean_3","roll_mean_12","ewma_3","mom_growth",
      "yoy_growth","seasonal_diff","momentum") else character(0)
  always_ok <- c("month_sin","month_cos","quarter","is_winter",
                 "imd_score","share_65_plus",
                 "age_0_4","age_5_14","age_15_24","age_25_44",
                 "age_45_64","age_65_74","age_75_plus",
                 "log_catchment","covid_phase","months_post_covid",
                 "mean_temp","rainfall")   # weather = known future input
  c(lag_ok, recent_ok, always_ok)
}

# metrics on a stacked results frame, by model x horizon
metrics_by_horizon <- function(df) df |>
  mutate(err = y_pred - y_true) |>
  group_by(model, horizon) |>
  summarise(n = n(), rmse = round(sqrt(mean(err^2)),1),
            mae = round(mean(abs(err)),1), bias = round(mean(err),1),
            .groups = "drop") |>
  arrange(horizon, mae)

metrics_by_regime <- function(df) df |>
  mutate(err = y_pred - y_true) |>
  group_by(model, horizon, test_phase) |>
  summarise(n = n(), mae = round(mean(abs(err))), bias = round(mean(err)),
            .groups = "drop") |>
  arrange(horizon, test_phase, mae)

# restrict a stack of models to the (trust,origin,horizon,target) set
# that ALL of them produced -> fair like-for-like comparison
common_set <- function(...) {
  frames <- list(...)
  Reduce(function(a, b) inner_join(a, b, by = KEY),
         lapply(frames, \(f) distinct(select(f, all_of(KEY)))))
}


# =====================================================================
# ---- 2. FROZEN FEATURE PANEL ----------------------------------------
# =====================================================================
panel <- read_csv(file.path(path_processed, "ae_modelling_panel_features.csv"),
                  show_col_types = FALSE) |>
  arrange(trust_code, period)

# ARIMAX view: add calendar-deterministic COVID dummies
panel_ax <- panel |>
  mutate(covid_acute    = as.integer(covid_phase == "acute"),
         covid_recovery = as.integer(covid_phase == "recovery"))

# per-trust historical max (for the ARIMAX safeguard cap)
trust_max <- panel |>
  filter(!is.na(type1)) |>
  group_by(trust_code) |>
  summarise(hist_max = max(type1), .groups = "drop")

# region_hier: each trust -> single dominant (non-NA) region. Resolves the
# two trusts with isolated NA-region months. Used ONLY by the hierarchical
# model. Verified: 7 balanced regions, zero reconciliation discrepancy.
region_hier_map <- panel |>
  filter(!is.na(region)) |>
  count(trust_code, region) |>
  group_by(trust_code) |>
  slice_max(n, n = 1, with_ties = FALSE) |>
  ungroup() |>
  select(trust_code, region_hier = region)
panel <- panel |> left_join(region_hier_map, by = "trust_code")

cat("panel:", nrow(panel), "rows |", n_distinct(panel$trust_code),
    "trusts |", n_distinct(panel$period), "months |",
    length(origins), "origins\n")
cat("region_hier NAs:", sum(is.na(panel$region_hier)), "(should be 0)\n\n")


# =====================================================================
# ---- 3. MODEL FITTERS (cache-backed; refit only if cache missing) ---
# Each returns a tidy forecast frame with columns:
#   trust_code, origin, horizon, target, y_true, y_pred, test_phase, model
# =====================================================================

# ---- 3.1 SEASONAL-NAIVE ---------------------------------------------
# Forecast = same calendar month one year earlier. Benchmark.
get_seasonal_naive <- function() {
  f <- file.path(path_processed, "results_seasonal_naive.csv")
  if (file.exists(f))
    return(read_csv(f, show_col_types = FALSE) |>
             transmute(trust_code, origin, horizon, target, y_true, y_pred,
                       test_phase, model = "seasonal_naive"))
  res <- map_dfr(origins, function(orig) map_dfr(HORIZONS, function(h) {
    tgt <- orig %m+% months(h)
    actual <- panel |> filter(period == tgt) |> select(trust_code, y_true = type1)
    pred   <- panel |> filter(period == tgt %m-% months(12)) |>
      select(trust_code, y_pred = type1)
    actual |> inner_join(pred, by = "trust_code") |>
      filter(!is.na(y_true), !is.na(y_pred)) |>
      mutate(origin = orig, horizon = h, target = tgt,
             test_phase = covid_phase_of(tgt), model = "seasonal_naive")
  }))
  write_csv(res, f)
  res
}

# ---- 3.2 ARIMAX (per-trust, refined xreg, cached per origin) --------
# refined set: bounded COVID dummies, NO months_post_covid trend.
ARIMAX_XREG <- c("mean_temp","rainfall","month_sin","month_cos",
                 "covid_acute","covid_recovery")

arimax_fit_origin <- function(g_data, orig, horizons) {
  orig <- as.Date(orig); g_data <- arrange(g_data, period)
  tr <- g_data |> filter(period <= orig, !is.na(type1), type1 > 0)
  if (nrow(tr) < 30) return(NULL)
  y   <- log(tr$type1)
  xtr <- as.matrix(tr[, ARIMAX_XREG])
  keep <- apply(xtr, 2, \(c) sd(c, na.rm = TRUE) > 0)   # drop constant cols
  xtr  <- xtr[, keep, drop = FALSE]; if (ncol(xtr) == 0) return(NULL)
  fit <- tryCatch(auto.arima(y, xreg = xtr, seasonal = TRUE,
                             stepwise = TRUE, approximation = TRUE),
                  error = \(e) NULL)
  if (is.null(fit)) return(NULL)
  
  fm  <- orig %m+% months(1:max(horizons))
  fut <- tibble(period = fm) |> left_join(g_data, by = "period")
  ok  <- complete.cases(fut[, ARIMAX_XREG])
  if (!all(ok)) { fut <- fut[seq_len(max(which(ok),0)), , drop = FALSE]
  if (nrow(fut) == 0) return(NULL) }
  xfut <- as.matrix(fut[, ARIMAX_XREG])[, keep, drop = FALSE]
  fc <- tryCatch(forecast(fit, xreg = xfut, h = nrow(xfut)), error = \(e) NULL)
  if (is.null(fc)) return(NULL)
  
  map_dfr(horizons, function(h) {
    if (h > nrow(fut)) return(NULL)
    tgt <- fm[h]; row <- g_data |> filter(period == tgt)
    if (nrow(row) == 0 || is.na(row$type1)) return(NULL)
    tibble(trust_code = row$trust_code, origin = orig, horizon = h,
           target = tgt, y_true = row$type1,
           y_pred = exp(as.numeric(fc$mean[h])))   # plain back-transform
  })
}

get_arimax <- function() {
  f <- file.path(path_processed, "results_arimax.csv")
  if (file.exists(f))
    return(read_csv(f, show_col_types = FALSE) |>
             select(trust_code, origin, horizon, target, y_true, y_pred,
                    test_phase, model))
  cache <- file.path(path_interim, "arimax_cache")
  dir.create(cache, showWarnings = FALSE, recursive = TRUE)
  trusts <- split(panel_ax, panel_ax$trust_code)
  for (i in seq_along(origins)) {
    orig <- as.Date(origins[i])
    cf <- file.path(cache, paste0("origin_", format(orig, "%Y%m"), ".csv"))
    if (file.exists(cf)) next
    res <- map_dfr(trusts, arimax_fit_origin, orig = orig, horizons = HORIZONS)
    write_csv(res, cf)
    cat("  arimax origin", format(orig), "|", nrow(res), "forecasts\n")
  }
  raw <- map_dfr(list.files(cache, "^origin_.*\\.csv$", full.names = TRUE),
                 read_csv, show_col_types = FALSE)
  out <- raw |>
    left_join(trust_max, by = "trust_code") |>
    mutate(y_pred = pmin(y_pred, 1.5 * hist_max),          # dormant safeguard
           test_phase = covid_phase_of(target), model = "arimax") |>
    select(trust_code, origin, horizon, target, y_true, y_pred,
           test_phase, model)
  write_csv(out, f); out
}

# ---- 3.3 BOOSTING SHARED PIECES -------------------------------------
# trust baseline + seasonal index, built ONLY from history <= origin.
trust_feats_for_origin <- function(orig) {
  hist <- panel |> filter(period <= orig, !is.na(type1), type1 > 0)
  base <- hist |> group_by(trust_code) |>
    summarise(trust_log_base = mean(log(type1)), .groups = "drop")
  seas <- hist |> mutate(m = month(period)) |>
    group_by(trust_code, m) |>
    summarise(month_mean = mean(log(type1)), .groups = "drop") |>
    left_join(base, by = "trust_code") |>
    mutate(trust_seasonal_idx = month_mean - trust_log_base) |>
    select(trust_code, m, trust_seasonal_idx)
  list(base = base, seas = seas)
}

encode_x <- function(d, feats) {
  x <- d |> select(all_of(feats))
  if ("covid_phase" %in% names(x))
    x$covid_phase <- as.integer(factor(x$covid_phase, levels = PHASE_LEVELS))
  if ("quarter"   %in% names(x)) x$quarter   <- as.integer(x$quarter)
  if ("is_winter" %in% names(x)) x$is_winter <- as.integer(x$is_winter)
  as.matrix(x)
}

LGB_PARAMS <- list(objective = "regression", metric = "l2",
                   learning_rate = 0.05, num_leaves = 31, max_depth = 6,
                   feature_fraction = 0.8, bagging_fraction = 0.8,
                   bagging_freq = 1, verbose = -1)
XGB_PARAMS <- list(objective = "reg:squarederror", eta = 0.05, max_depth = 6,
                   subsample = 0.8, colsample_bytree = 0.8, min_child_weight = 1)

# generic boosting fitter for ONE origin-horizon.
#   variant: "base" | "ts" | "dev"
#   engine : "lgb"  | "xgb"
boost_fit_one <- function(orig, h, variant, engine) {
  orig <- as.Date(orig)
  base_feats <- intersect(admissible_features(h), names(panel))
  
  use_trust <- variant %in% c("ts", "dev")
  use_offset <- variant == "dev"
  extra <- if (variant == "ts") c("trust_log_base","trust_seasonal_idx")
  else if (variant == "dev") "trust_seasonal_idx" else character(0)
  feats <- c(base_feats, extra)
  
  attach_tf <- function(d, tf) {
    if (!use_trust) return(d)
    d |> mutate(m = month(period)) |>
      left_join(tf$base, by = "trust_code") |>
      left_join(tf$seas, by = c("trust_code","m")) |> select(-m)
  }
  tf <- if (use_trust) trust_feats_for_origin(orig) else NULL
  
  tr_all <- panel |>
    filter(period <= orig, !is.na(type1), type1 > 0) |>
    filter(if_all(all_of(setdiff(base_feats, CAT_FEATURES)), ~ !is.na(.))) |>
    attach_tf(tf)
  if (use_trust) tr_all <- filter(tr_all, !is.na(trust_log_base),
                                  !is.na(trust_seasonal_idx))
  if (nrow(tr_all) < 500) return(NULL)
  
  val_start <- max(tr_all$period) %m-% months(VAL_MONTHS - 1)
  tr  <- filter(tr_all, period <  val_start)
  val <- filter(tr_all, period >= val_start)
  if (nrow(tr) < 300 || nrow(val) < 50) return(NULL)
  
  lab <- function(d) if (use_offset) log(d$type1) - d$trust_log_base
  else log(d$type1)
  Xtr <- encode_x(tr, feats); Xval <- encode_x(val, feats); Xall <- encode_x(tr_all, feats)
  
  if (engine == "lgb") {
    es <- lgb.train(LGB_PARAMS, lgb.Dataset(Xtr, label = lab(tr)),
                    nrounds = MAX_ROUNDS,
                    valids = list(v = lgb.Dataset(Xval, label = lab(val))),
                    early_stopping_rounds = STOP_ROUNDS, verbose = -1)
    best <- es$best_iter; if (is.na(best) || best < 1) best <- 100
    final <- lgb.train(LGB_PARAMS, lgb.Dataset(Xall, label = lab(tr_all)),
                       nrounds = best, verbose = -1)
    predict_fn <- \(m, x) predict(m, x)
  } else {
    es <- xgb.train(XGB_PARAMS, xgb.DMatrix(Xtr, label = lab(tr)),
                    nrounds = MAX_ROUNDS,
                    watchlist = list(v = xgb.DMatrix(Xval, label = lab(val))),
                    early_stopping_rounds = STOP_ROUNDS, verbose = 0)
    best <- es$best_iteration; if (is.null(best) || is.na(best) || best < 1) best <- 100
    final <- xgb.train(XGB_PARAMS, xgb.DMatrix(Xall, label = lab(tr_all)),
                       nrounds = best, verbose = 0)
    predict_fn <- \(m, x) predict(m, x)
  }
  
  tgt <- orig %m+% months(h)
  te <- panel |>
    filter(period == tgt, !is.na(type1)) |>
    filter(if_all(all_of(setdiff(base_feats, CAT_FEATURES)), ~ !is.na(.))) |>
    attach_tf(tf)
  if (use_trust) te <- filter(te, !is.na(trust_log_base),
                              !is.na(trust_seasonal_idx))
  if (nrow(te) == 0) return(NULL)
  
  pred <- predict_fn(final, encode_x(te, feats))
  y_pred <- if (use_offset) exp(pred + te$trust_log_base) else exp(pred)
  tibble(trust_code = te$trust_code, origin = orig, horizon = h,
         target = tgt, y_true = te$type1, y_pred = y_pred, best_iter = best)
}

# run a boosting variant across all origin-horizons, cached per cell
get_boost <- function(variant, engine, model_name, cache_name, result_file) {
  f <- file.path(path_processed, result_file)
  if (file.exists(f))
    return(read_csv(f, show_col_types = FALSE) |>
             transmute(trust_code, origin, horizon, target, y_true, y_pred,
                       test_phase, model = model_name))
  cache <- file.path(path_interim, cache_name)
  dir.create(cache, showWarnings = FALSE, recursive = TRUE)
  for (orig in origins) for (h in HORIZONS) {
    cf <- file.path(cache, paste0("o", format(as.Date(orig), "%Y%m"), "_h", h, ".csv"))
    if (file.exists(cf)) next
    write_csv(boost_fit_one(orig, h, variant, engine) %||% tibble(), cf)
  }
  raw <- map_dfr(list.files(cache, "\\.csv$", full.names = TRUE),
                 read_csv, show_col_types = FALSE)
  out <- raw |>
    transmute(trust_code, origin, horizon, target, y_true, y_pred,
              test_phase = covid_phase_of(target), model = model_name)
  write_csv(out, f); out
}

# ---- 3.4 PROPHET (per-trust, univariate, yearly seasonality) --------
# Decomposable trend + yearly seasonality on log(type1). Univariate:
# date + attendance only (no regressors, fixed a priori). Same expanding
# window, origins, horizons and targets as every other model. Cached per
# origin; Stan console output suppressed.
prophet_fit_origin <- function(g_data, orig, horizons) {
  orig <- as.Date(orig); g_data <- arrange(g_data, period)
  tr <- g_data |> filter(period <= orig, !is.na(type1), type1 > 0)
  if (nrow(tr) < 30) return(NULL)
  df <- tibble(ds = tr$period, y = log(tr$type1))
  
  m <- tryCatch({
    invisible(utils::capture.output(
      mod <- prophet::prophet(df, yearly.seasonality = TRUE,
                              weekly.seasonality = FALSE,
                              daily.seasonality  = FALSE)))
    mod
  }, error = function(e) NULL)
  if (is.null(m)) return(NULL)
  
  fm  <- orig %m+% months(1:max(horizons))
  fc  <- tryCatch(predict(m, tibble(ds = fm)), error = function(e) NULL)
  if (is.null(fc)) return(NULL)
  
  map_dfr(horizons, function(h) {
    if (h > length(fm)) return(NULL)
    tgt <- fm[h]; row <- g_data |> filter(period == tgt)
    if (nrow(row) == 0 || is.na(row$type1)) return(NULL)
    yhat <- fc$yhat[fc$ds == tgt]
    if (length(yhat) == 0) return(NULL)
    tibble(trust_code = row$trust_code, origin = orig, horizon = h,
           target = tgt, y_true = row$type1, y_pred = exp(yhat))
  })
}

get_prophet <- function() {
  f <- file.path(path_processed, "results_prophet.csv")
  if (file.exists(f))
    return(read_csv(f, show_col_types = FALSE) |>
             transmute(trust_code, origin, horizon, target, y_true, y_pred,
                       test_phase, model = "prophet"))
  cache <- file.path(path_interim, "prophet_cache")
  dir.create(cache, showWarnings = FALSE, recursive = TRUE)
  trusts <- split(panel, panel$trust_code)
  for (orig in origins) {
    orig <- as.Date(orig)
    cf <- file.path(cache, paste0("origin_", format(orig, "%Y%m"), ".csv"))
    if (file.exists(cf)) next
    res <- map_dfr(trusts, prophet_fit_origin, orig = orig, horizons = HORIZONS)
    write_csv(res, cf)
    cat("  prophet origin", format(orig), "|", nrow(res), "forecasts\n")
  }
  out <- map_dfr(list.files(cache, "^origin_.*\\.csv$", full.names = TRUE),
                 read_csv, show_col_types = FALSE) |>
    mutate(test_phase = covid_phase_of(target), model = "prophet")
  write_csv(out, f); out
}

# ---- 3.5 HIERARCHICAL RECONCILIATION (MinT + bottom-up) -------------
# Base ARIMA at every node of Trust -> Region -> England, forecast
# recursively (matches ARIMAX's multi-step path), reconciled with BOTH
# MinT-shrinkage and bottom-up. Only reconciled BOTTOM-level (trust)
# forecasts are kept and evaluated on the trust-level common targets.
# fill_gaps() makes missing months explicit for the unbalanced panel.
# dplyr verbs qualified throughout to survive fable/tsibble masking.
hier_fit_origin <- function(panel, orig, horizons) {
  orig <- as.Date(orig)
  hx <- panel |>
    dplyr::filter(period <= orig, !is.na(type1), type1 > 0) |>
    dplyr::transmute(trust_code, region_hier, period = yearmonth(period), type1)
  if (nrow(hx) < 1000) return(NULL)
  
  ts <- hx |>
    as_tsibble(key = c(region_hier, trust_code), index = period) |>
    tsibble::fill_gaps() |>
    aggregate_key(region_hier / trust_code, type1 = sum(type1))
  
  fit <- tryCatch(
    ts |> model(base = ARIMA(log(type1))) |>
      reconcile(mint = min_trace(base, method = "mint_shrink"),
                bu   = bottom_up(base)),
    error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  
  fc <- tryCatch(fit |> forecast(h = max(horizons)), error = function(e) NULL)
  if (is.null(fc)) return(NULL)
  
  fc_tbl <- fc |>
    tibble::as_tibble() |>
    dplyr::filter(.model %in% c("mint","bu"), !is_aggregated(trust_code)) |>
    dplyr::mutate(trust_code = as.character(trust_code),
                  target = as.Date(period), y_pred = .mean) |>
    dplyr::select(.model, trust_code, target, y_pred)
  
  purrr::map_dfr(horizons, function(h) {
    tgt <- orig %m+% months(h)
    preds <- fc_tbl |> dplyr::filter(target == tgt)
    if (nrow(preds) == 0) return(NULL)
    actual <- panel |> dplyr::filter(period == tgt, !is.na(type1)) |>
      dplyr::select(trust_code, y_true = type1)
    preds |> dplyr::inner_join(actual, by = "trust_code") |>
      dplyr::mutate(origin = orig, horizon = h, target = tgt)
  })
}

get_hierarchical <- function() {
  f <- file.path(path_processed, "results_hierarchical_bu.csv")
  if (file.exists(f)) return(read_csv(f, show_col_types = FALSE))
  cache <- file.path(path_interim, "hier_bu_cache")
  dir.create(cache, showWarnings = FALSE, recursive = TRUE)
  for (orig in origins) {
    orig <- as.Date(orig)
    cf <- file.path(cache, paste0("origin_", format(orig, "%Y%m"), ".csv"))
    if (file.exists(cf)) next
    res <- hier_fit_origin(panel, orig, HORIZONS)
    write_csv(res %||% tibble(), cf)
    cat("  hier origin", format(orig), "|",
        if (is.null(res)) 0 else nrow(res), "forecasts\n")
  }
  out <- map_dfr(list.files(cache, "^origin_.*\\.csv$", full.names = TRUE),
                 read_csv, show_col_types = FALSE) |>
    mutate(test_phase = covid_phase_of(target))
  write_csv(out, f); out
}


# =====================================================================
# ---- 4. FIT / LOAD ALL MODELS (from cache; fits only if absent) -----
# =====================================================================
cat("fitting / loading model results (cached where available)...\n")
sn_final      <- get_seasonal_naive()
ax_final      <- get_arimax()
lgb_base      <- get_boost("base", "lgb", "lightgbm_base",
                           "lgb_cache",     "results_lightgbm_base.csv")
lgb_ts_final  <- get_boost("ts",   "lgb", "lightgbm_ts",
                           "lgb_ts_cache",  "results_lightgbm_ts.csv")
lgb_dev_final <- get_boost("dev",  "lgb", "lightgbm_dev",
                           "lgb_dev_cache", "results_lightgbm.csv")
xgb_dev_final <- get_boost("dev",  "xgb", "xgboost_dev",
                           "xgb_dev_cache", "results_xgboost.csv")
prophet_final <- get_prophet()
hier_raw      <- get_hierarchical()
hier_mint <- hier_raw |> filter(.model == "mint") |>
  transmute(trust_code, origin, horizon, target, y_true, y_pred,
            test_phase, model = "hier_mint")
hier_bu   <- hier_raw |> filter(.model == "bu") |>
  transmute(trust_code, origin, horizon, target, y_true, y_pred,
            test_phase, model = "hier_bu")

cat("  seasonal-naive:", nrow(sn_final),      "forecasts\n")
cat("  arimax        :", nrow(ax_final),      "forecasts\n")
cat("  lightgbm_base :", nrow(lgb_base),      "forecasts\n")
cat("  lightgbm_ts   :", nrow(lgb_ts_final),  "forecasts\n")
cat("  lightgbm_dev  :", nrow(lgb_dev_final), "forecasts\n")
cat("  xgboost_dev   :", nrow(xgb_dev_final), "forecasts\n")
cat("  prophet       :", nrow(prophet_final), "forecasts\n")
cat("  hierarchical  :", nrow(hier_mint), "(mint) +", nrow(hier_bu), "(bu)\n\n")


# =====================================================================
# ---- 5. ENSEMBLE (ARIMAX + LightGBM-dev) ----------------------------
# Simple average of ARIMAX and LightGBM-dev. Weights fixed a priori
# (not tuned on test). Regime + weighted variants kept for the appendix.
# =====================================================================
ens_base <- ax_final |>
  select(all_of(KEY), y_true, ax_pred = y_pred, test_phase) |>
  inner_join(lgb_dev_final |> select(all_of(KEY), lgb_pred = y_pred), by = KEY) |>
  mutate(ens_mean   = (ax_pred + lgb_pred) / 2,
         ens_w60    = 0.6 * ax_pred + 0.4 * lgb_pred,
         ens_regime = if_else(test_phase == "acute", ax_pred,
                              (ax_pred + lgb_pred) / 2))

to_long <- function(df, col, name) df |>
  transmute(trust_code, origin, horizon, target, y_true,
            y_pred = .data[[col]], test_phase, model = name)

ens_final <- to_long(ens_base, "ens_mean", "ensemble_avg")   # FINAL best model
write_csv(ens_final, file.path(path_processed, "results_ensemble.csv"))


# =====================================================================
# ---- 6. EVALUATION TABLES (all on shared common target sets) --------
# =====================================================================

# 6.1 core ladder: naive / arimax / lgb-dev / xgb-dev
core_key <- common_set(sn_final, ax_final, lgb_dev_final, xgb_dev_final)
core <- bind_rows(sn_final, ax_final, lgb_dev_final, xgb_dev_final) |>
  semi_join(core_key, by = KEY)

comp_core        <- metrics_by_horizon(core)
comp_core_regime <- metrics_by_regime(core)
cat("=== CORE LADDER (naive / ARIMAX / LightGBM-dev / XGBoost-dev) ===\n")
print(comp_core, n = 30)
write_csv(comp_core,        file.path(path_outputs, "M_core_horizon.csv"))
write_csv(comp_core_regime, file.path(path_outputs, "M_core_regime.csv"))

# 6.2 LightGBM variant progression (base -> +trust -> deviation)
lgb_key <- common_set(lgb_base, lgb_ts_final, lgb_dev_final, ax_final)
lgb_prog <- bind_rows(lgb_base, lgb_ts_final, lgb_dev_final, ax_final) |>
  semi_join(lgb_key, by = KEY)
comp_lgb_prog <- metrics_by_horizon(lgb_prog)
cat("\n=== LIGHTGBM VARIANTS vs ARIMAX (documentation) ===\n")
print(comp_lgb_prog, n = 30)
write_csv(comp_lgb_prog, file.path(path_outputs, "M_lightgbm_variants.csv"))

# 6.3 ensembles vs their components
ens_stack <- bind_rows(
  to_long(ens_base, "ax_pred",    "arimax"),
  to_long(ens_base, "lgb_pred",   "lightgbm_dev"),
  to_long(ens_base, "ens_mean",   "ens_average"),
  to_long(ens_base, "ens_w60",    "ens_weighted60"),
  to_long(ens_base, "ens_regime", "ens_regime"))
comp_ens        <- metrics_by_horizon(ens_stack)
comp_ens_regime <- metrics_by_regime(ens_stack)
cat("\n=== ENSEMBLES vs COMPONENTS (sorted by MAE) ===\n")
print(comp_ens, n = 30)
write_csv(comp_ens,        file.path(path_outputs, "M_ensemble_horizon.csv"))
write_csv(comp_ens_regime, file.path(path_outputs, "M_ensemble_regime.csv"))

# 6.4 Prophet vs ARIMAX vs seasonal-naive
prophet_cmp <- bind_rows(sn_final, ax_final, prophet_final) |>
  semi_join(common_set(sn_final, ax_final, prophet_final), by = KEY) |>
  metrics_by_horizon()
cat("\n=== PROPHET vs ARIMAX vs seasonal-naive ===\n"); print(prophet_cmp)
write_csv(prophet_cmp, file.path(path_outputs, "M_prophet_comparison.csv"))

# 6.5 hierarchical: ARIMAX vs MinT vs bottom-up
hb_key <- common_set(ax_final, hier_mint, hier_bu)
hb_tbl <- bind_rows(ax_final, hier_mint, hier_bu) |>
  semi_join(hb_key, by = KEY) |> metrics_by_horizon()
cat("\n=== ARIMAX vs hierarchical-MinT vs hierarchical-BU ===\n"); print(hb_tbl)
write_csv(hb_tbl, file.path(path_outputs, "M_hierarchical_reconciliation.csv"))


# =====================================================================
# ---- 7. DIAGNOSTICS -------------------------------------------------
# =====================================================================

# shared per-trust characteristics (used by several diagnostics + RQ2)
trust_chars <- panel |>
  filter(!is.na(type1), type1 > 0) |>
  group_by(trust_code) |>
  summarise(log_size = log(mean(type1)),
            volatility = sd(log(type1)),
            seas_strength = { mm <- tapply(log(type1), month(period), mean)
            var(mm) / var(log(type1)) },
            acf1 = acf(log(type1), plot = FALSE, lag.max = 1)$acf[2],
            imd_score = first(imd_score),
            share_65_plus = first(share_65_plus), .groups = "drop")

# 7.1 trust-level heterogeneity: what predicts ARIMAX's H6 advantage?
h6_key <- common_set(ax_final, lgb_dev_final) |> filter(horizon == 6)
per_trust <- bind_rows(ax_final, lgb_dev_final) |>
  semi_join(h6_key, by = KEY) |> filter(horizon == 6) |>
  mutate(abs_err = abs(y_true - y_pred)) |>
  group_by(trust_code, model) |>
  summarise(mae = mean(abs_err), .groups = "drop") |>
  pivot_wider(names_from = model, values_from = mae) |>
  mutate(arimax_advantage = lightgbm_dev - arimax)

trust_analysis <- per_trust |> left_join(trust_chars, by = "trust_code")
cat("\n=== TRUST HETEROGENEITY: correlation with ARIMAX H6 advantage ===\n")
print(t(trust_analysis |>
          summarise(across(c(log_size, volatility, seas_strength, acf1,
                             imd_score, share_65_plus),
                           ~ round(cor(., arimax_advantage, use = "complete.obs"), 3)))))
cat("ARIMAX wins:", sum(trust_analysis$arimax_advantage > 0),
    "| LightGBM wins:", sum(trust_analysis$arimax_advantage < 0), "\n")
write_csv(trust_analysis, file.path(path_outputs, "D_trust_heterogeneity.csv"))

# 7.2 regime bias: who handles the structural break?
regime_bias <- bind_rows(ax_final, lgb_dev_final, xgb_dev_final) |>
  semi_join(core_key, by = KEY) |>
  mutate(err = y_pred - y_true) |>
  group_by(model, horizon, test_phase) |>
  summarise(mae = round(mean(abs(err))), bias = round(mean(err)),
            n = n(), .groups = "drop") |>
  arrange(horizon, test_phase, model)
cat("\n=== REGIME BIAS (structural-break behaviour) ===\n")
print(regime_bias, n = 30)
write_csv(regime_bias, file.path(path_outputs, "D_regime_bias.csv"))

# 7.3 hierarchical heterogeneity: what predicts hierarchical advantage?
hier_trust <- bind_rows(ax_final, hier_mint) |>
  semi_join(hb_key, by = KEY) |>
  mutate(abs_err = abs(y_pred - y_true)) |>
  group_by(trust_code, horizon, model) |>
  summarise(mae = mean(abs_err), .groups = "drop") |>
  pivot_wider(names_from = model, values_from = mae) |>
  mutate(hier_advantage = arimax - hier_mint)
cat("\n=== per-trust: hierarchical vs ARIMAX (h3/h6) ===\n")
hier_trust |> filter(horizon %in% c(3, 6)) |>
  group_by(horizon) |>
  summarise(trusts = n(),
            hierarchical_better = sum(hier_advantage > 0, na.rm = TRUE),
            arimax_better = sum(hier_advantage < 0, na.rm = TRUE),
            .groups = "drop") |> print()

hier_analysis <- hier_trust |> left_join(trust_chars, by = "trust_code")
for (hh in c(3, 6)) {
  cat("\n--- hierarchical advantage vs trust characteristics, H", hh, "---\n")
  d <- hier_analysis |> filter(horizon == hh)
  print(t(d |> summarise(across(
    c(log_size, volatility, seas_strength, acf1, imd_score, share_65_plus),
    ~ round(cor(., hier_advantage, use = "complete.obs"), 3)))))
}
write_csv(hier_analysis, file.path(path_outputs, "D_hier_heterogeneity.csv"))

cat("\nDONE. Full model ladder fitted/loaded, evaluated, and diagnosed.\n")
cat("All forecasts cached to data/processed/ and data/interim/.\n")
cat("Result tables written to outputs/.\n")