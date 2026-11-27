# =====================================================================
# 04_MASE_and_DM_test.R
# NHS A&E Type 1 forecasting: scale-free accuracy + significance testing.

# COMPARISONS COVERED
#   ARIMAX   vs seasonal_naive     (is the statistical model worth it?)
#   ARIMAX   vs LightGBM-dev       (statistical vs pooled ML)
#   ARIMAX   vs Prophet            (vs the other univariate model)
#   ARIMAX   vs hierarchical MinT  (vs reconciliation)
#   ensemble vs ARIMAX             (does combining help? -- headline)
#   ensemble vs hierarchical MinT  (champion vs reconciliation)
# =====================================================================


# =====================================================================
# ---- 0. SETUP -------------------------------------------------------
# =====================================================================
library(here); library(readr); library(dplyr); library(tidyr)
library(lubridate); library(purrr)
library(forecast)   # dm.test

select    <- dplyr::select
filter    <- dplyr::filter
mutate    <- dplyr::mutate
transmute <- dplyr::transmute
lag       <- dplyr::lag
options(scipen = 999, dplyr.summarise.inform = FALSE)

path_interim   <- here::here("data", "interim")
path_processed <- here::here("data", "processed")
path_outputs   <- here::here("outputs")
for (p in c(path_interim, path_processed, path_outputs))
  dir.create(p, showWarnings = FALSE, recursive = TRUE)


# =====================================================================
# ---- 1. PARAMETERS (match 02_Modelling.R exactly) -------------------
# =====================================================================
HORIZONS     <- c(1, 3, 6)
FIRST_ORIGIN <- as.Date("2019-12-01")
LAST_ORIGIN  <- as.Date("2025-06-01")
origins      <- seq(FIRST_ORIGIN, LAST_ORIGIN, by = "month")
KEY          <- c("trust_code", "origin", "horizon", "target")

# restrict a stack of models to the (trust,origin,horizon,target) set
# that ALL of them produced -> fair like-for-like comparison
common_set <- function(...) {
  frames <- list(...)
  Reduce(function(a, b) inner_join(a, b, by = KEY),
         lapply(frames, \(f) distinct(select(f, all_of(KEY)))))
}


# =====================================================================
# ---- 2. LOAD PANEL + ALL MODEL RESULTS (produced by 02) -------------
# The panel supplies the leakage-safe MASE denominator; the results
# CSVs supply each model's forecasts. Nothing refits here.
# =====================================================================
panel <- read_csv(file.path(path_processed, "ae_modelling_panel_features.csv"),
                  show_col_types = FALSE) |>
  arrange(trust_code, period)

load_result <- function(file, model_name) {
  read_csv(file.path(path_processed, file), show_col_types = FALSE) |>
    transmute(trust_code, origin, horizon, target, y_true, y_pred,
              test_phase, model = model_name)
}
sn_final      <- load_result("results_seasonal_naive.csv", "seasonal_naive")
ax_final      <- load_result("results_arimax.csv",         "arimax")
lgb_dev_final <- load_result("results_lightgbm.csv",       "lightgbm_dev")
xgb_dev_final <- load_result("results_xgboost.csv",        "xgboost_dev")
ens_final     <- load_result("results_ensemble.csv",       "ensemble_avg")
prophet_final <- load_result("results_prophet.csv",        "prophet")

# hierarchical results carry BOTH mint and bu in one file (.model column)
hier_raw  <- read_csv(file.path(path_processed, "results_hierarchical_bu.csv"),
                      show_col_types = FALSE)
hier_mint <- hier_raw |> filter(.model == "mint") |>
  transmute(trust_code, origin, horizon, target, y_true, y_pred,
            test_phase, model = "hier_mint")
hier_bu   <- hier_raw |> filter(.model == "bu") |>
  transmute(trust_code, origin, horizon, target, y_true, y_pred,
            test_phase, model = "hier_bu")

cat("loaded model results:\n")
cat("  seasonal-naive:", nrow(sn_final),      "\n")
cat("  arimax        :", nrow(ax_final),      "\n")
cat("  lightgbm_dev  :", nrow(lgb_dev_final), "\n")
cat("  xgboost_dev   :", nrow(xgb_dev_final), "\n")
cat("  ensemble      :", nrow(ens_final),     "\n")
cat("  prophet       :", nrow(prophet_final), "\n")
cat("  hier_mint     :", nrow(hier_mint),     "\n")
cat("  hier_bu       :", nrow(hier_bu),       "\n\n")


# =====================================================================
# ---- 3. MASE (leakage-safe, origin-specific denominator) ------------
# For each (trust, origin) the scale is the mean |y_t - y_{t-12}| over
# the trust's history with period <= origin: the in-sample one-step
# seasonal-naive MAE, computed from TRAINING DATA ONLY. Scaling each
# absolute error by this makes errors comparable across trust sizes and
# gives MASE (< 1 beats the in-sample naive; > 1 does not).
# =====================================================================
mase_denominator <- function(orig) {
  panel |>
    filter(period <= orig, !is.na(type1)) |>
    arrange(trust_code, period) |>
    group_by(trust_code) |>
    mutate(snaive_err = abs(type1 - lag(type1, 12))) |>
    summarise(scale = mean(snaive_err, na.rm = TRUE), .groups = "drop") |>
    filter(is.finite(scale), scale > 0) |>
    mutate(origin = orig)
}

# build the denominator for every origin once, then join to forecasts
mase_scale <- map_dfr(origins, mase_denominator)

add_mase <- function(df) df |>
  left_join(mase_scale, by = c("trust_code", "origin")) |>
  mutate(ase = abs(y_true - y_pred) / scale)   # absolute scaled error

# attach MASE to every model's forecasts on their shared common set
models_all <- bind_rows(sn_final, ax_final, lgb_dev_final, xgb_dev_final,
                        ens_final, prophet_final, hier_mint, hier_bu) |>
  semi_join(common_set(sn_final, ax_final, lgb_dev_final, xgb_dev_final,
                       ens_final, prophet_final, hier_mint, hier_bu), by = KEY) |>
  add_mase()

mase_tbl <- models_all |>
  filter(is.finite(ase)) |>
  group_by(model, horizon) |>
  summarise(n = n(), mase = round(mean(ase), 3), .groups = "drop") |>
  arrange(horizon, mase)
cat("=== MASE by model x horizon (leakage-safe, origin-specific denom) ===\n")
print(mase_tbl, n = 40)
write_csv(mase_tbl, file.path(path_outputs, "M_mase.csv"))


# =====================================================================
# ---- 4. COMPARISON PAIRS (shared by DM and Wilcoxon) ----------------
# Ordered so the FIRST model is the one whose advantage we are testing.
# =====================================================================
dm_pairs <- list(
  list(ax_final,  sn_final,       "ARIMAX",   "seasonal_naive"),
  list(ax_final,  lgb_dev_final,  "ARIMAX",   "lightgbm_dev"),
  list(ax_final,  prophet_final,  "ARIMAX",   "prophet"),
  list(ax_final,  hier_mint,      "ARIMAX",   "hier_mint"),
  list(ens_final, ax_final,       "ensemble", "ARIMAX"),
  list(ens_final, hier_mint,      "ensemble", "hier_mint"))


# =====================================================================
# ---- 5. PER-TRUST DIEBOLD-MARIANO (headline) ------------------------
# For each trust x horizon, DM-test the two models' error series over
# origins (absolute-error loss, power = 1; h passed so DM accounts for
# multi-step autocorrelation). Report the DISTRIBUTION across trusts.
# =====================================================================
dm_per_trust <- function(mod_a, mod_b, h, name_a, name_b) {
  a <- mod_a |> filter(horizon == h) |>
    transmute(trust_code, origin, e_a = y_true - y_pred)
  b <- mod_b |> filter(horizon == h) |>
    transmute(trust_code, origin, e_b = y_true - y_pred)
  d <- inner_join(a, b, by = c("trust_code","origin")) |>
    arrange(trust_code, origin)
  
  res <- d |> group_by(trust_code) |> group_modify(~{
    if (nrow(.x) < 8) return(tibble(dm = NA_real_, p = NA_real_))  # need enough points
    out <- tryCatch(
      forecast::dm.test(.x$e_a, .x$e_b, alternative = "two.sided",
                        h = h, power = 1),      # power=1 -> absolute-error loss
      error = function(e) NULL)
    if (is.null(out)) tibble(dm = NA_real_, p = NA_real_)
    else tibble(dm = unname(out$statistic), p = out$p.value)
  }) |> ungroup()
  
  sig <- res |> filter(!is.na(p))
  # DM statistic sign: positive means e_a > e_b in loss -> model A worse
  tibble(
    comparison   = paste(name_a, "vs", name_b),
    horizon      = h,
    n_trusts     = nrow(sig),
    a_better_sig = sum(sig$p < 0.05 & sig$dm < 0),   # A lower loss, significant
    b_better_sig = sum(sig$p < 0.05 & sig$dm > 0),   # B lower loss, significant
    not_sig      = sum(sig$p >= 0.05),
    median_dm    = round(median(sig$dm), 2),
    mean_dm      = round(mean(sig$dm), 2))
}

dm_summary <- map_dfr(dm_pairs, function(pr)
  map_dfr(HORIZONS, function(h)
    dm_per_trust(pr[[1]], pr[[2]], h, pr[[3]], pr[[4]])))
cat("\n=== PER-TRUST DIEBOLD-MARIANO (distribution across trusts) ===\n")
cat("a_better_sig = trusts where FIRST model significantly wins (p<0.05)\n")
print(dm_summary, n = 40)
write_csv(dm_summary, file.path(path_outputs, "M_dm_pertrust.csv"))


# =====================================================================
# ---- 6. PAIRED WILCOXON across trust-level MAEs (robustness) --------
# One paired observation per trust: its mean |error| under each model.
# Independent across trusts -> a clean paired signed-rank test. This is
# the headline significance statement (well-powered; complements the
# per-trust DM, which is power-limited by few forecasts per trust).
# =====================================================================
wilcox_pair <- function(mod_a, mod_b, h, name_a, name_b) {
  a <- mod_a |> filter(horizon == h) |> mutate(e = abs(y_true - y_pred)) |>
    group_by(trust_code) |> summarise(mae_a = mean(e), .groups = "drop")
  b <- mod_b |> filter(horizon == h) |> mutate(e = abs(y_true - y_pred)) |>
    group_by(trust_code) |> summarise(mae_b = mean(e), .groups = "drop")
  d <- inner_join(a, b, by = "trust_code") |> mutate(diff = mae_a - mae_b)
  w <- wilcox.test(d$mae_a, d$mae_b, paired = TRUE)
  tibble(comparison = paste(name_a, "vs", name_b), horizon = h,
         n_trusts = nrow(d),
         median_diff = round(median(d$diff), 1),   # A minus B; <0 means A better
         a_wins = sum(d$diff < 0), b_wins = sum(d$diff > 0),
         W = unname(w$statistic), p = signif(w$p.value, 3))
}

wilcox_summary <- map_dfr(dm_pairs, function(pr)
  map_dfr(HORIZONS, function(h)
    wilcox_pair(pr[[1]], pr[[2]], h, pr[[3]], pr[[4]])))
cat("\n=== PAIRED WILCOXON across trust MAEs (robustness) ===\n")
cat("median_diff < 0 means the FIRST model has lower MAE\n")
print(wilcox_summary, n = 40)
write_csv(wilcox_summary, file.path(path_outputs, "M_wilcoxon.csv"))

cat("\nDONE. MASE, per-trust DM, and paired Wilcoxon complete.\n")
cat("Tables written to outputs/ (M_mase, M_dm_pertrust, M_wilcoxon).\n")