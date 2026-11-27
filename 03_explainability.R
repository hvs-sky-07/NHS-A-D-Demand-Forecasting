# =====================================================================
# 03_Explainability.R
# NHS A&E Type 1 forecasting: RQ2 interpretable machine learning.
#
# RQ2: "Which trust characteristics explain the largest residual
#       forecasting errors, and what drives the model's predictions?"
# =====================================================================


# =====================================================================
# ---- 0. SETUP -------------------------------------------------------
# =====================================================================
library(here); library(readr); library(dplyr); library(tidyr)
library(lubridate); library(purrr)
library(lightgbm)
library(lime); library(ggplot2)

# pin dplyr verbs (lime masks explain(); dplyr/tidyr are what we want)
select    <- dplyr::select
filter    <- dplyr::filter
mutate    <- dplyr::mutate
transmute <- dplyr::transmute
options(scipen = 999, dplyr.summarise.inform = FALSE)

path_interim   <- here::here("data", "interim")
path_processed <- here::here("data", "processed")
path_outputs   <- here::here("outputs")
for (p in c(path_interim, path_processed, path_outputs))
  dir.create(p, showWarnings = FALSE, recursive = TRUE)


# =====================================================================
# ---- 1. SHARED PARAMETERS & HELPERS (match 02_Modelling.R exactly) --
# Redefined here so this file runs standalone. These MUST mirror 02.
# =====================================================================
PHASE_LEVELS <- c("pre", "acute", "recovery")
CAT_FEATURES <- c("covid_phase", "quarter", "is_winter")

# Direct-forecasting admissible feature set for horizon h.
# A lag_k feature for target t+h is known at origin t only if k >= h.
# lag_1-derived features are admissible at h = 1 only.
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

# fixed-level categorical encoding into a numeric matrix for LightGBM
encode_x <- function(d, feats) {
  x <- d |> select(all_of(feats))
  if ("covid_phase" %in% names(x))
    x$covid_phase <- as.integer(factor(x$covid_phase, levels = PHASE_LEVELS))
  if ("quarter"   %in% names(x)) x$quarter   <- as.integer(x$quarter)
  if ("is_winter" %in% names(x)) x$is_winter <- as.integer(x$is_winter)
  as.matrix(x)
}


# =====================================================================
# ---- 2. LOAD INPUTS (produced by 02_Modelling.R) --------------------
# The panel is the frozen feature table; the ensemble is the champion
# forecast set used to measure per-trust forecast difficulty.
# =====================================================================
panel <- read_csv(file.path(path_processed, "ae_modelling_panel_features.csv"),
                  show_col_types = FALSE) |>
  arrange(trust_code, period)

ens_final <- read_csv(file.path(path_processed, "results_ensemble.csv"),
                      show_col_types = FALSE)

# shared per-trust characteristics (same definition as 02's diagnostics):
# size, volatility, seasonal strength, autocorrelation, deprivation, age.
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

cat("panel:", nrow(panel), "rows |", n_distinct(panel$trust_code), "trusts\n")
cat("ensemble forecasts:", nrow(ens_final), "\n\n")


# =====================================================================
# ---- 3. EXPLANATION MODELS (base LightGBM at h1 and h6) -------------
# =====================================================================
EXPLAIN_ORIGIN <- as.Date("2025-06-01")   # latest origin = fullest model

# fit one base LightGBM on all admissible features for horizon h,
# returning the model plus the training matrix/features for SHAP.
fit_base_lgb <- function(h) {
  feats <- intersect(admissible_features(h), names(panel))
  tr <- panel |>
    filter(period <= EXPLAIN_ORIGIN, !is.na(type1), type1 > 0) |>
    filter(if_all(all_of(setdiff(feats, CAT_FEATURES)), ~ !is.na(.)))
  X <- encode_x(tr, feats)
  set.seed(42)
  mdl <- lgb.train(
    params = list(objective = "regression", metric = "l2",
                  learning_rate = 0.05, num_leaves = 31, max_depth = 6,
                  feature_fraction = 0.8, bagging_fraction = 0.8,
                  bagging_freq = 1, verbose = -1),
    data = lgb.Dataset(X, label = log(tr$type1)), nrounds = 300)
  list(model = mdl, X = X, feats = feats, tr = tr)
}

# global SHAP: mean absolute contribution per feature (TreeSHAP, exact).
shap_importance_of <- function(fit) {
  raw <- predict(fit$model, fit$X, type = "contrib")
  mat <- raw[, -ncol(raw)]; colnames(mat) <- fit$feats
  list(mat = mat,
       imp = tibble(feature = fit$feats, mean_abs_shap = colMeans(abs(mat))) |>
         arrange(desc(mean_abs_shap)),
       baseline = raw[1, ncol(raw)])
}


# =====================================================================
# ---- 4. SHAP GLOBAL at h1 (recent-demand dominance) [SUPPORTING] ----
# =====================================================================
h1    <- fit_base_lgb(1)
shap1 <- shap_importance_of(h1)
cat("=== SHAP global importance, h1 (top 15) ===\n")
print(shap1$imp, n = 15)
write_csv(shap1$imp, file.path(path_outputs, "RQ2_shap_importance.csv"))

# direction: sign of correlation between a feature's value and its SHAP.
# dir_cor > 0 means higher feature value pushes the prediction UP.
top_feats <- shap1$imp$feature[1:10]
shap_direction <- map_dfr(top_feats, function(f)
  tibble(feature = f,
         mean_abs_shap = mean(abs(shap1$mat[, f])),
         dir_cor = cor(h1$X[, f], shap1$mat[, f], use = "complete.obs")))
cat("\n=== SHAP direction, h1 (dir_cor > 0: higher value RAISES demand) ===\n")
print(shap_direction |> arrange(desc(mean_abs_shap)))
write_csv(shap_direction, file.path(path_outputs, "RQ2_shap_direction.csv"))

# beeswarm figure (the standard SHAP global visual): sampled trust-months,
# coloured by scaled feature value, positioned by SHAP impact.
set.seed(42)
idx <- sample(nrow(shap1$mat), min(2000, nrow(shap1$mat)))
beeswarm_df <- map_dfr(top_feats, function(f)
  tibble(feature = f, shap = shap1$mat[idx, f], fval = h1$X[idx, f])) |>
  group_by(feature) |>
  mutate(fval_scaled = (fval - min(fval)) / (max(fval) - min(fval) + 1e-9)) |>
  ungroup() |>
  mutate(feature = factor(feature, levels = rev(top_feats)))
p_bee <- ggplot(beeswarm_df, aes(x = shap, y = feature, colour = fval_scaled)) +
  geom_jitter(height = 0.2, alpha = 0.4, size = 0.8) +
  scale_colour_gradient(low = "#3b4cc0", high = "#b40426",
                        name = "feature value\n(low -> high)") +
  labs(x = "SHAP value (impact on log predicted attendance)", y = NULL,
       title = "SHAP global feature effects (h1 base LightGBM)") +
  theme_minimal(base_size = 11)
ggsave(file.path(path_outputs, "RQ2_shap_beeswarm.png"), p_bee,
       width = 8, height = 5, dpi = 150)


# =====================================================================
# ---- 5. SHAP GLOBAL at h6 (structural features surface) [PRIMARY] ---
# =====================================================================
h6    <- fit_base_lgb(6)
shap6 <- shap_importance_of(h6)
cat("\n=== SHAP global importance, h6 (structural drivers) ===\n")
print(shap6$imp, n = 20)
write_csv(shap6$imp, file.path(path_outputs, "RQ2_shap_h6.csv"))


# =====================================================================
# ---- 6. RESIDUAL / HETEROGENEITY REGRESSION [PRIMARY RQ2] -----------
# =====================================================================
trust_error <- ens_final |>
  mutate(pct_err = abs(y_true - y_pred) / y_true) |>
  group_by(trust_code, horizon) |>
  summarise(mape = mean(pct_err), .groups = "drop")
rq2_resid <- trust_error |> left_join(trust_chars, by = "trust_code")

for (hh in c(1, 3, 6)) {
  cat("\n--- RQ2: what predicts forecast difficulty (MAPE), H", hh, "---\n")
  d <- rq2_resid |> filter(horizon == hh)
  print(t(d |> summarise(across(
    c(log_size, volatility, seas_strength, acf1, imd_score, share_65_plus),
    ~ round(cor(., mape, use = "complete.obs"), 3)))))
}

rq2_model    <- lm(mape ~ log_size + volatility + seas_strength + acf1 +
                     imd_score + share_65_plus,
                   data = rq2_resid |> filter(horizon == 6))
rq2_model_nv <- lm(mape ~ log_size + seas_strength + acf1 +
                     imd_score + share_65_plus,
                   data = rq2_resid |> filter(horizon == 6))
cat("\n=== RQ2 regression WITH volatility (h6) ===\n");    print(summary(rq2_model))
cat("\n=== RQ2 regression WITHOUT volatility (h6) ===\n"); print(summary(rq2_model_nv))
write_csv(rq2_resid, file.path(path_outputs, "RQ2_residual_analysis.csv"))
sink(file.path(path_outputs, "RQ2_regression_summary.txt"))
cat("=== RQ2 regression WITH volatility ===\n");    print(summary(rq2_model))
cat("\n=== RQ2 regression WITHOUT volatility ===\n"); print(summary(rq2_model_nv))
sink()

# =====================================================================
# ---- 6b. H3: DOES DEPRIVATION MODERATE POST-COVID RECOVERY? [PRE-SPEC]
# One pre-specified test, fixed before viewing the result. H3 (original):
# more deprived catchments show STRONGER post-COVID demand growth.
# The H3 term is the interaction months_post_covid : imd_c.
#   b > 0  more deprived recover FASTER   (supports H3)
#   b < 0  more deprived recover SLOWER    (opposes H3)
#   b ~ 0  no moderation                   (H3 not supported)
# Reuses the `panel` already loaded in Section 2. Needs sandwich + lmtest
# for cluster-robust (by-trust) SEs; add both to the Section 0 library block.
# =====================================================================
h3_df <- panel |>
  filter(!is.na(type1), type1 > 0, !is.na(imd_score)) |>
  mutate(log_type1 = log(type1),
         imd_c     = imd_score - mean(imd_score, na.rm = TRUE))  # centre

# trust FE absorb size + time-invariant IMD level, so the interaction
# isolates whether the RECOVERY SLOPE differs by deprivation.
h3 <- lm(log_type1 ~ months_post_covid * imd_c + factor(trust_code),
         data = h3_df)
V  <- sandwich::vcovCL(h3, cluster = ~ trust_code)     # cluster-robust by trust
ct <- lmtest::coeftest(h3, vcov. = V)

terms <- c("months_post_covid", "imd_c", "months_post_covid:imd_c")
cat("\n=== H3 pre-specified interaction (cluster-robust SE by trust) ===\n")
print(round(ct[terms, ], 6))

b  <- ct["months_post_covid:imd_c", "Estimate"]
p  <- ct["months_post_covid:imd_c", "Pr(>|t|)"]
ci <- b + c(-1.96, 1.96) * ct["months_post_covid:imd_c", "Std. Error"]
sd_imd <- sd(h3_df$imd_score, na.rm = TRUE)

cat("\nb =", round(b, 6), "| 95% CI [", round(ci[1], 6), ",", round(ci[2], 6),
    "] | cluster-robust p =", round(p, 4), "\n")
cat("Estimated association: a +1 SD (", round(sd_imd, 1),
    "-point) more deprived trust's demand is associated with about ",
    round(b * sd_imd * 12 * 100, 2), "% ",
    ifelse(b < 0, "LESS", "MORE"),
    " growth over 12 months, relative to its own baseline.\n", sep = "")
cat("VERDICT:",
    if (p < 0.05 && b > 0) "significant & POSITIVE -> H3 supported"
    else if (p < 0.05 && b < 0) "significant but NEGATIVE -> H3 NOT supported (opposite direction)"
    else "not significant -> H3 NOT supported", "\n")

# persist the H3 coefficient table for the write-up
h3_out <- as.data.frame(ct[terms, ]) |>
  tibble::rownames_to_column("term")
write_csv(h3_out, file.path(path_outputs, "H3_imd_recovery_interaction.csv"))


# =====================================================================
# ---- 7. LOCAL SHAP: two contrasting trusts (high fidelity) [LOCAL] --
# =====================================================================
sel <- trust_error |> filter(horizon == 1) |>
  left_join(trust_chars, by = "trust_code")
hard_trust <- sel |> arrange(desc(volatility)) |> slice(1) |> pull(trust_code)
easy_trust <- sel |> arrange(volatility)       |> slice(1) |> pull(trust_code)
cat("\nhard (volatile) trust:", hard_trust,
    "| easy (stable) trust:", easy_trust, "\n")

feats <- h1$feats
case_rows <- panel |>
  filter(trust_code %in% c(hard_trust, easy_trust),
         period == EXPLAIN_ORIGIN %m+% months(1), !is.na(type1)) |>
  filter(if_all(all_of(setdiff(feats, CAT_FEATURES)), ~ !is.na(.)))
case_df <- as.data.frame(encode_x(case_rows, feats))
rownames(case_df) <- case_rows$trust_code

case_shap <- predict(h1$model, as.matrix(case_df), type = "contrib")
case_shap_mat <- case_shap[, -ncol(case_shap)]; colnames(case_shap_mat) <- feats
local_shap <- imap_dfr(
  setNames(seq_len(nrow(case_df)), rownames(case_df)),
  function(i, trust) tibble(trust = trust, feature = feats,
                            shap = case_shap_mat[i, ]) |>
    arrange(desc(abs(shap))) |> slice(1:8))
cat("\n=== local SHAP: top drivers per case (baseline",
    round(case_shap[1, ncol(case_shap)], 3), ") ===\n")
print(local_shap, n = 16)
write_csv(local_shap, file.path(path_outputs, "RQ2_local_shap_cases.csv"))


# =====================================================================
# ---- 8. LIME: model-agnostic comparison + validation [COMPARISON] ---
# =====================================================================
# S3 methods so LIME can call the lightgbm booster
model_type.lgb.Booster    <- function(x, ...) "regression"
predict_model.lgb.Booster <- function(x, newdata, ...)
  data.frame(Response = predict(x, as.matrix(newdata)))

train_df  <- as.data.frame(h1$X)
explainer <- lime(train_df, model = h1$model, bin_continuous = TRUE, n_bins = 5)

# final LIME run: all features, no selection (strongest fidelity test)
set.seed(42)
lime_all <- explain(case_df, explainer,
                    n_features = length(feats), n_permutations = 5000,
                    feature_select = "none", kernel_width = 3)
cat("\n=== LIME local fidelity (all features, no selection) ===\n")
lime_all |> distinct(case, model_r2, model_prediction) |> print()
write_csv(lime_all, file.path(path_outputs, "RQ2_lime_all_features.csv"))

# validation: LIME explains the model's ACTUAL prediction, correct scale/matrix
direct_pred  <- predict(h1$model, as.matrix(case_df))
wrapper_pred <- predict_model.lgb.Booster(h1$model, newdata = case_df)$Response
lime_pred    <- lime_all |> distinct(case, model_prediction) |> arrange(case)
cat("\n=== LIME validation ===\n")
cat("A. prediction agreement (LIME vs LightGBM), max abs diff:",
    max(abs(direct_pred - lime_pred$model_prediction)), "\n")
cat("B. scale: exp(pred) =", round(exp(direct_pred)),
    "| actual =", case_rows$type1, "\n")
cat("C. feature matrix identical names:",
    identical(colnames(case_df), feats), "\n")
cat("D. wrapper == raw predict, max abs diff:",
    max(abs(wrapper_pred - direct_pred)), "\n")

cat("\nDONE. RQ2 interpretable ML complete.\n")
cat("SHAP (global h1/h6 + direction + beeswarm), residual regression,\n")
cat("local SHAP, and validated LIME all written to outputs/.\n")