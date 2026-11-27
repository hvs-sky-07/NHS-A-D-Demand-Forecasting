# =====================================================================
# NHS A&E Type 1 forecasting: GGplots
# =====================================================================

library(ggplot2); library(dplyr); library(tidyr); library(readr)
library(lubridate); library(here); library(forcats)
path_outputs   <- here::here("outputs")
path_processed <- here::here("data", "processed")

# one theme for the whole dissertation; greyscale-safe, print-ready
theme_diss <- function(base = 12) {
  theme_minimal(base_size = base, base_family = "sans") +
    theme(panel.grid.minor = element_blank(),
          plot.title = element_text(face = "bold", size = base + 2,
                                    margin = margin(b = 4)),
          plot.subtitle = element_text(colour = "grey30", size = base - 1,
                                       margin = margin(b = 10)),
          plot.caption = element_text(colour = "grey45", size = base - 3,
                                      hjust = 0, margin = margin(t = 10)),
          legend.position = "top", legend.title = element_blank(),
          axis.title = element_text(colour = "grey20"))
}
# consistent model colours across every figure (dark->light, greyscale-safe)
model_pal <- c("ARIMAX" = "#1a1a1a", "Ensemble" = "#8e44ad",
               "LightGBM" = "#c0392b", "XGBoost" = "#e67e22",
               "Prophet" = "#16a085", "Hierarchical MinT" = "#2980b9",
               "Seasonal-naive" = "#95a5a6")

#-----------------------------------------------------------------------------
#does hierarchical reconciliation help or hurt, and does the answer depend on horizon?
#-----------------------------------------------------------------------------  
path_outputs <- here::here("outputs")

# a clean, print-friendly theme reused across all figures
theme_diss <- function(base = 12) {
  theme_minimal(base_size = base, base_family = "sans") +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major.x = element_blank(),
          plot.title = element_text(face = "bold", size = base + 2),
          plot.subtitle = element_text(colour = "grey30", size = base - 1),
          plot.caption = element_text(colour = "grey45", size = base - 3, hjust = 0),
          legend.position = "top", legend.title = element_blank(),
          axis.title = element_text(colour = "grey20"))
}
# greyscale-safe palette (distinguishable when printed B&W)
pal <- c(arimax = "#1a1a1a", "hier_mint" = "#c0392b", "hier_bu" = "#2980b9")

hb <- read_csv(file.path(path_outputs, "M_hierarchical_reconciliation.csv"),
               show_col_types = FALSE) |>
  mutate(model = recode(model, arimax = "ARIMAX (per-trust)",
                        hier_mint = "Hierarchical MinT",
                        hier_bu = "Hierarchical bottom-up"))

fig1 <- ggplot(hb, aes(horizon, mae, colour = model, group = model)) +
  # shade the region where hierarchical wins vs loses
  annotate("rect", xmin = 0.8, xmax = 2, ymin = -Inf, ymax = Inf,
           fill = "#2ecc71", alpha = 0.05) +
  annotate("text", x = 1, y = max(hb$mae), label = "hierarchical wins",
           hjust = 0, size = 3, colour = "#27ae60", fontface = "italic") +
  annotate("text", x = 4.5, y = max(hb$mae), label = "ARIMAX wins",
           hjust = 1, size = 3, colour = "grey40", fontface = "italic") +
  geom_line(linewidth = 1.1) +
  geom_point(size = 3) +
  scale_colour_manual(values = c("ARIMAX (per-trust)" = "#1a1a1a",
                                 "Hierarchical MinT" = "#c0392b",
                                 "Hierarchical bottom-up" = "#2980b9")) +
  scale_x_continuous(breaks = c(1, 3, 6),
                     labels = c("1 month", "3 months", "6 months")) +
  labs(title = "Hierarchical reconciliation helps at short horizons, hurts at long ones",
       subtitle = "Trust-level forecast error (MAE) by horizon; lower is better",
       x = "Forecast horizon", y = "Mean absolute error (attendances)",
       caption = "MinT and bottom-up reconciliation are near-identical, so the crossover is a property of hierarchical\nforecasting, not the reconciliation method. Evaluated on the common target set (n = 7,948 per horizon).") +
  theme_diss()
print(fig1)
ggsave(file.path(path_outputs, "FIG1_horizon_crossover.png"), fig1,
       width = 8, height = 5.2, dpi = 300)  

#-----------------------------------------------------------------------------
#what mechanism drives the crossover?  
#-----------------------------------------------------------------------------  
library(readr); library(dplyr); library(ggplot2); library(here)
filter <- dplyr::filter                     # guard against masking
path_outputs <- here::here("outputs")

hier_het <- read_csv(file.path(path_outputs, "D_hier_heterogeneity.csv"),
                     show_col_types = FALSE) |>
  filter(horizon == 6)
print(head(hier_het))
  
library(readr); library(dplyr); library(here)
path_outputs <- here::here("outputs")

hb <- read_csv(file.path(path_outputs, "M_hierarchical_reconciliation.csv"),
               show_col_types = FALSE) |>
  mutate(model = recode(model, arimax = "ARIMAX (per-trust)",
                        hier_mint = "Hierarchical MinT",
                        hier_bu = "Hierarchical bottom-up"))

bias_df <- hb |> select(model, horizon, bias)
print(bias_df)
# uses M_hierarchical_reconciliation.csv already has bias; but regime detail
# is richer, so rebuild from the regime split if you saved it, else use hb
bias_df <- hb |> select(model, horizon, bias)

fig2 <- ggplot(bias_df, aes(horizon, bias, colour = model, group = model)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_line(linewidth = 1.1) + geom_point(size = 3) +
  scale_colour_manual(values = c("ARIMAX (per-trust)" = "#1a1a1a",
                                 "Hierarchical MinT" = "#c0392b",
                                 "Hierarchical bottom-up" = "#2980b9")) +
  scale_x_continuous(breaks = c(1,3,6), labels = c("1 mo","3 mo","6 mo")) +
  annotate("text", x = 6, y = -420, label = "systematic\nunder-prediction",
           size = 3, colour = "#c0392b", hjust = 1, fontface = "italic") +
  labs(title = "Hierarchical forecasts drift toward under-prediction as the horizon grows",
       subtitle = "Forecast bias (predicted minus actual); zero is unbiased",
       x = "Forecast horizon", y = "Bias (attendances)",
       caption = "ARIMAX stays near-unbiased across horizons; MinT's downward bias reaches roughly -500 by six months,\nexplaining the error crossover in Figure 1.") +
  theme_diss()
print(fig2)
ggsave(file.path(path_outputs, "FIG2_bias_drift.png"), fig2,
       width = 8, height = 5, dpi = 300)

#-----------------------------------------------------------------------------
#does the hierarchical disadvantage fall evenly, or on particular trusts?
#-----------------------------------------------------------------------------  
hier_het <- read_csv(file.path(path_outputs, "D_hier_heterogeneity.csv"),
                       show_col_types = FALSE) |>
filter(horizon == 6)

fig3 <- ggplot(hier_het, aes(log_size, hier_advantage)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_point(aes(size = volatility), alpha = 0.5, colour = "#c0392b") +
  geom_smooth(method = "lm", se = TRUE, colour = "#1a1a1a", linewidth = 0.8) +
  scale_size_continuous(name = "demand\nvolatility", range = c(1, 5)) +
  annotate("text", x = max(hier_het$log_size), y = max(hier_het$hier_advantage),
           label = "r = -0.39", hjust = 1, fontface = "bold", size = 4) +
  labs(title = "Large trusts gain nothing from hierarchical pooling",
       subtitle = "Each point a trust; positive = hierarchical beats ARIMAX at 6 months",
       x = "Trust size (log mean monthly attendances)",
       y = "Hierarchical advantage (ARIMAX MAE - MinT MAE)",
       caption = "Small trusts (left) benefit from borrowing strength from their region; large trusts (right), with strong\nsignals of their own, are only dragged toward the aggregate. Point size shows demand volatility.") +
  theme_diss() +
  theme(panel.grid.major.x = element_line(colour = "grey92"))
print(fig3)
ggsave(file.path(path_outputs, "FIG3_large_trust_penalty.png"), fig3,
       width = 8, height = 5.2, dpi = 300)

#-----------------------------------------------------------------------------
#the demand problem (why forecasting this is hard)
#-----------------------------------------------------------------------------
panel <- read_csv(file.path(path_processed, "ae_modelling_panel_features.csv"),
                    show_col_types = FALSE)

# national median trajectory + faint individual trusts
demand <- panel |> filter(!is.na(type1))
national <- demand |> group_by(period) |>
  summarise(median_att = median(type1), .groups = "drop")

fig_demand <- ggplot() +
  # faint individual trusts (spaghetti, deliberately muted)
  geom_line(data = demand, aes(period, type1, group = trust_code),
            colour = "grey80", alpha = 0.25, linewidth = 0.2) +
  # regime bands
  annotate("rect", xmin = as.Date("2020-03-01"), xmax = as.Date("2021-02-01"),
           ymin = -Inf, ymax = Inf, fill = "#c0392b", alpha = 0.07) +
  annotate("text", x = as.Date("2020-08-01"), y = max(demand$type1)*0.97,
           label = "Acute COVID", colour = "#c0392b", size = 3.2, fontface = "italic") +
  annotate("text", x = as.Date("2018-06-01"), y = max(demand$type1)*0.97,
           label = "Pre-pandemic", colour = "grey45", size = 3.2, fontface = "italic") +
  annotate("text", x = as.Date("2023-06-01"), y = max(demand$type1)*0.97,
           label = "Recovery", colour = "grey45", size = 3.2, fontface = "italic") +
  # strong median line
  geom_line(data = national, aes(period, median_att),
            colour = "#1a1a1a", linewidth = 1.2) +
  labs(title = "A&E demand was stable, then disrupted, then unevenly recovered",
       subtitle = "Monthly Type 1 attendances: 119 trusts (grey) and the national median (black)",
       x = NULL, y = "Type 1 A&E attendances",
       caption = "The acute COVID period broke the historical pattern; trusts recovered heterogeneously, which is what\nmakes trust-level forecasting across this span difficult. n = 119 acute NHS trusts, 2015-2025.") +
  theme_diss()
  print(fig_demand)
ggsave(file.path(path_outputs, "FIG_demand_problem.png"), fig_demand,
       width = 9, height = 5, dpi = 300)

#-----------------------------------------------------------------------------
#the model frontier (does the winner change with horizon?)
#-----------------------------------------------------------------------------
# pull each model's MAE by horizon from the saved comparison tables
  core <- read_csv(file.path(path_outputs, "M_core_horizon.csv"), show_col_types = FALSE)
ens  <- read_csv(file.path(path_outputs, "M_ensemble_horizon.csv"), show_col_types = FALSE) |>
  filter(model == "ens_average") |> mutate(model = "ensemble_avg")
proph <- read_csv(file.path(path_outputs, "M_prophet_comparison.csv"), show_col_types = FALSE) |>
  filter(model == "prophet")
hier <- read_csv(file.path(path_outputs, "M_hierarchical_reconciliation.csv"),
                 show_col_types = FALSE) |> filter(model == "hier_mint")

frontier <- bind_rows(core, ens, proph, hier) |>
  mutate(model = recode(model,
                        seasonal_naive = "Seasonal-naive", arimax = "ARIMAX",
                        lightgbm_dev = "LightGBM", xgboost_dev = "XGBoost",
                        ens_average = "Ensemble", ensemble_avg = "Ensemble",
                        prophet = "Prophet", hier_mint = "Hierarchical MinT")) |>
  filter(model %in% names(model_pal))

# drop XGBoost (redundant with LightGBM), push muted models fainter
frontier2 <- frontier |> filter(model != "XGBoost")
emph <- c("ARIMAX","Ensemble","LightGBM","Hierarchical MinT")

fig_frontier <- ggplot(frontier2, aes(horizon, mae, colour = model, group = model)) +
  geom_line(aes(linewidth = model %in% emph, alpha = model %in% emph)) +
  geom_point(aes(alpha = model %in% emph), size = 2.5) +
  scale_colour_manual(values = model_pal) +
  scale_linewidth_manual(values = c(`TRUE` = 1.3, `FALSE` = 0.4), guide = "none") +
  scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.3), guide = "none") +
  scale_x_continuous(breaks = c(1,3,6), labels = c("1 month","3 months","6 months")) +
  labs(title = "The ensemble leads at every horizon; the naive benchmark and Prophet trail",
       subtitle = "Trust-level forecast error (MAE) by horizon; lower is better",
       x = "Forecast horizon", y = "Mean absolute error (attendances)",
       caption = "Four headline models shown boldly; Prophet and seasonal-naive shown faint for reference.\nXGBoost omitted (near-identical to LightGBM). Common target set per horizon.") +
  theme_diss()
  print(fig_frontier)
ggsave(file.path(path_outputs, "FIG_model_frontier.png"), fig_frontier,
       width = 9, height = 5.5, dpi = 300)

#-----------------------------------------------------------------------------
#the trust-winner distribution (does the winner depend on the trust?)
#-----------------------------------------------------------------------------
  hier_het <- read_csv(file.path(path_outputs, "D_hier_heterogeneity.csv"),
                       show_col_types = FALSE) |>
  filter(horizon %in% c(3, 6)) |>
  mutate(horizon_lab = paste0(horizon, "-month horizon"),
         winner = if_else(hier_advantage > 0, "Hierarchical better", "ARIMAX better"))

fig_winner <- hier_het |>
  group_by(horizon_lab) |>
  arrange(hier_advantage) |>
  mutate(rank = row_number()) |>
  ungroup() |>
  ggplot(aes(rank, hier_advantage, fill = winner)) +
  geom_col(width = 1) +
  geom_hline(yintercept = 0, colour = "grey30", linewidth = 0.4) +
  scale_fill_manual(values = c("ARIMAX better" = "#1a1a1a",
                               "Hierarchical better" = "#2980b9")) +
  facet_wrap(~ horizon_lab) +
  labs(title = "MAE difference (ARIMAX \u2212 Hierarchical)",
       subtitle = "Each bar a trust, ranked by advantage; below zero = ARIMAX better",
       x = "Trusts (ranked)", y = "ARIMAX MAE - Hierarchical MAE",
       caption = "At both horizons the large majority of the 119 trusts fall below zero, where ARIMAX is more accurate.") +
  theme_diss() +
  theme(axis.text.x = element_blank(), panel.grid.major.x = element_blank(),
        plot.margin = margin(5, 5, 5, 15))
  print(fig_winner)
ggsave(file.path(path_outputs, "FIG_trust_winner.png"), fig_winner,
       width = 9, height = 5, dpi = 300)

#-----------------------------------------------------------------------------
#where the hierarchy fails (regime bias)
#-----------------------------------------------------------------------------
# rebuild regime bias for arimax vs hier_mint from your saved results
ax  <- read_csv(file.path(path_processed, "results_arimax.csv"), show_col_types = FALSE)
hraw<- read_csv(file.path(path_processed, "results_hierarchical_bu.csv"), show_col_types = FALSE)
hm  <- hraw |> filter(.model == "mint")

regime <- bind_rows(
  ax  |> transmute(horizon, test_phase, err = y_pred - y_true, model = "ARIMAX"),
  hm  |> transmute(horizon, test_phase, err = y_pred - y_true, model = "Hierarchical MinT")) |>
  group_by(model, horizon, test_phase) |>
  summarise(bias = mean(err), .groups = "drop") |>
  mutate(test_phase = factor(test_phase, levels = c("pre","acute","recovery"),
                             labels = c("Pre","Acute","Recovery")),
         horizon_lab = paste0(horizon, "-month"))

fig_regime <- ggplot(regime, aes(test_phase, bias, fill = model)) +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.4) +
  geom_col(position = position_dodge(0.7), width = 0.6) +
  facet_wrap(~ horizon_lab) +
  scale_fill_manual(values = c("ARIMAX" = "#1a1a1a", "Hierarchical MinT" = "#2980b9")) +
  labs(title = "Hierarchical forecasts fail through systematic bias, not random error",
       subtitle = "Forecast bias by COVID regime and horizon; zero is unbiased",
       x = NULL, y = "Bias (attendances)",
       caption = "The hierarchical model over-predicts sharply in the acute phase and under-predicts in recovery at longer\nhorizons, while ARIMAX stays close to zero throughout.") +
  theme_diss() +
  theme(panel.grid.major.x = element_blank())
print(fig_regime)
ggsave(file.path(path_outputs, "FIG_regime_bias.png"), fig_regime,
       width = 9.5, height = 5, dpi = 300)


#-----------------------------------------------------------------------------
#why some trusts are harder (volatility scatter)
#-----------------------------------------------------------------------------
rq2 <- read_csv(file.path(path_outputs, "RQ2_residual_analysis.csv"), show_col_types = FALSE) |>
filter(horizon == 6)

fig_vol <- ggplot(rq2, aes(volatility, mape)) +
  geom_point(alpha = 0.5, colour = "#c0392b", size = 2.2) +
  geom_smooth(method = "lm", colour = "#1a1a1a", fill = "grey80", linewidth = 0.8) +
  annotate("text", x = min(rq2$volatility), y = max(rq2$mape),
           label = "r = 0.60", hjust = 0, fontface = "bold", size = 4.5) +
  scale_y_continuous(labels = scales::percent) +
  labs(title = "More volatile trusts are systematically harder to forecast",
       subtitle = "Each point a trust; forecast difficulty (6-month MAPE) against demand volatility",
       x = "Demand volatility (SD of log attendances)",
       y = "Forecast difficulty (mean absolute % error)",
       caption = "Volatility is the dominant predictor of forecast difficulty across the 119 trusts (see Figure 6).") +
  theme_diss() + theme(panel.grid.major.x = element_line(colour = "grey92"))
  print(fig_vol)
ggsave(file.path(path_outputs, "FIG_volatility_difficulty.png"), fig_vol,
       width = 8, height = 5.2, dpi = 300)


#-----------------------------------------------------------------------------
#why some trusts are harder (volatility scatter)
#-----------------------------------------------------------------------------
contrast <- rq2 |>
select(trust_code, mape, volatility, imd_score) |>
pivot_longer(c(volatility, imd_score), names_to = "driver", values_to = "value") |>
mutate(driver = recode(driver,
                         volatility = "Demand volatility (strong)",
                         imd_score = "Deprivation / IMD (negligible)"))

fig_contrast <- ggplot(contrast, aes(value, mape)) +
  geom_point(alpha = 0.45, colour = "#c0392b", size = 2) +
  geom_smooth(method = "lm", colour = "#1a1a1a", fill = "grey80", linewidth = 0.8) +
  facet_wrap(~ driver, scales = "free_x") +
  scale_y_continuous(labels = scales::percent) +
  labs(title = "Volatility explains forecast difficulty; deprivation does not",
       subtitle = "Forecast difficulty (6-month MAPE) against two candidate trust characteristics",
       x = NULL, y = "Forecast difficulty (mean absolute % error)",
       caption = "Deprivation shapes the level of demand but shows no association with how hard a trust is to forecast\u2014\na null result robust to model specification.") +
  theme_diss() + theme(panel.grid.major.x = element_line(colour = "grey92"))
  print(fig_contrast)
ggsave(file.path(path_outputs, "FIG_volatility_vs_deprivation.png"), fig_contrast,
       width = 9.5, height = 5, dpi = 300)


#-----------------------------------------------------------------------------
#the h1 beeswarm (what the model actually uses)
#-----------------------------------------------------------------------------
  # reuse the beeswarm_df you built earlier, or rebuild from the saved SHAP
  # (assumes shap1$mat and h1$X still in memory; if not, re-run fit_base_lgb(1))
  fig_shap_h1 <- ggplot(beeswarm_df, aes(shap, feature, colour = fval_scaled)) +
  geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_jitter(height = 0.22, alpha = 0.4, size = 0.7) +
  scale_colour_gradient(low = "#2980b9", high = "#c0392b",
                        name = "feature value", breaks = c(0, 1),
                        labels = c("low", "high")) +
  labs(title = "Short-horizon forecasts are dominated by recent demand",
       subtitle = "SHAP contributions per trust-month, one-month horizon; top 10 features",
       x = "SHAP value (impact on log predicted attendance)", y = NULL,
       caption = "lag_1 (last month's attendance) dwarfs all other features; higher recent demand (red) pushes the\nforecast up. Structural and weather features contribute little at this horizon.") +
  theme_diss() +
  theme(legend.position = "right", panel.grid.major.y = element_line(colour = "grey93"))
  print(fig_shap_h1)
ggsave(file.path(path_outputs, "FIG_shap_h1.png"), fig_shap_h1,
       width = 8.5, height = 5, dpi = 300)


#-----------------------------------------------------------------------------
#h1 vs h6 (the horizon-shift story, your key RQ2 figure)
#-----------------------------------------------------------------------------
imp1 <- read_csv(file.path(path_outputs, "RQ2_shap_importance.csv"), show_col_types = FALSE) |>
mutate(horizon = "1 month")
imp6 <- read_csv(file.path(path_outputs, "RQ2_shap_h6.csv"), show_col_types = FALSE) |>
  mutate(horizon = "6 months")

# features present at both horizons; focus on the structural/contextual ones
# to show them RISING, plus the lags to show them present
show <- c("lag_6","lag_12","covid_phase","months_post_covid","age_15_24",
          "share_65_plus","age_75_plus","imd_score","mean_temp","month_sin")
shift <- bind_rows(imp1, imp6) |>
  filter(feature %in% show) |>
  mutate(feature = fct_reorder(feature, mean_abs_shap, .fun = max))

fig_shift <- ggplot(shift, aes(mean_abs_shap, feature)) +
  geom_line(aes(group = feature), colour = "grey70", linewidth = 0.8) +
  geom_point(aes(colour = horizon), size = 3) +
  scale_colour_manual(values = c("1 month" = "#95a5a6", "6 months" = "#c0392b")) +
  labs(title = "Structural and contextual features matter more as the horizon extends",
       subtitle = "SHAP importance of selected features at 1-month vs 6-month horizons",
       x = "Mean absolute SHAP value", y = NULL,
       caption = "When recent-month lags become unavailable at longer horizons, the model leans more on age structure,\nCOVID phase and deprivation\u2014though recent-available lags (lag_6, lag_12) still lead.") +
  theme_diss() +
  theme(panel.grid.major.y = element_line(colour = "grey93"))
  print(fig_shift)
ggsave(file.path(path_outputs, "FIG_shap_h1_vs_h6.png"), fig_shift,
       width = 8.5, height = 5.5, dpi = 300)


#-----------------------------------------------------------------------------
#local SHAP contrast (why one trust is harder)
#-----------------------------------------------------------------------------
#install.packages("tidytext")
library(tidytext)
local <- read_csv(file.path(path_outputs, "RQ2_local_shap_cases.csv"), show_col_types = FALSE) |>
mutate(trust_lab = if_else(trust == "RHQ", "Stable trust (RHQ)", "Volatile trust (RXN)"),
         direction = if_else(shap > 0, "raises forecast", "lowers forecast"))

fig_local <- local |>
  group_by(trust) |> slice_max(abs(shap), n = 8) |> ungroup() |>
  mutate(feature = reorder_within(feature, shap, trust)) |>
  ggplot(aes(shap, feature, fill = direction)) +
  geom_col() +
  geom_vline(xintercept = 0, colour = "grey40", linewidth = 0.3) +
  facet_wrap(~ trust_lab, scales = "free_y") +
  scale_fill_manual(values = c("raises forecast" = "#c0392b",
                               "lowers forecast" = "#2980b9")) +
  tidytext::scale_y_reordered() +
  labs(title = "Stable trusts rest on recent demand; volatile trusts on scattered weak signals",
       subtitle = "Local SHAP contributions for two contrasting trusts (one-month forecast)",
       x = "SHAP value (impact on log predicted attendance)", y = NULL,
       caption = "For the stable trust, lag_1 provides a single strong anchor; for the volatile trust, no feature dominates\nand recent demand contributes weakly\u2014the mechanism behind its higher forecast difficulty.") +
  theme_diss() +
  theme(panel.grid.major.y = element_blank())
  print(fig_local)
ggsave(file.path(path_outputs, "FIG_local_shap.png"), fig_local,
       width = 9.5, height = 5, dpi = 300)

#--------------------------------------------------------------------------
# Actual vs Predicted Forecast
#--------------------------------------------------------------------------
library(readr); library(dplyr); library(tidyr); library(ggplot2)
library(lubridate); library(here); library(forcats)
filter <- dplyr::filter; select <- dplyr::select
path_outputs   <- here::here("outputs")
path_processed <- here::here("data", "processed")

# --- pick three trusts by volatility: stable, median, volatile ---
# trust_chars must be in memory; if not, rebuild from the panel
if (!exists("trust_chars")) {
  panel <- read_csv(file.path(path_processed, "ae_modelling_panel_features.csv"),
                    show_col_types = FALSE)
  trust_chars <- panel |> filter(!is.na(type1), type1 > 0) |>
    group_by(trust_code) |>
    summarise(volatility = sd(log(type1)), .groups = "drop")
}

vol_ranked <- trust_chars |> arrange(volatility)
stable_trust   <- vol_ranked$trust_code[1]
median_trust   <- vol_ranked$trust_code[round(nrow(vol_ranked)/2)]
volatile_trust <- vol_ranked$trust_code[nrow(vol_ranked)]
picks <- c(stable_trust, median_trust, volatile_trust)
cat("stable:", stable_trust, "| median:", median_trust,
    "| volatile:", volatile_trust, "\n")

# --- ensemble forecasts at h3 for those three trusts ---
ens <- read_csv(file.path(path_processed, "results_ensemble.csv"),
                show_col_types = FALSE) |>
  filter(trust_code %in% picks, horizon == 3) |>
  select(trust_code, target, y_true, y_pred)

# tidy for plotting: actual and forecast as two series
plot_df <- ens |>
  pivot_longer(c(y_true, y_pred), names_to = "series", values_to = "value") |>
  mutate(series = recode(series, y_true = "Actual", y_pred = "Forecast"),
         trust_lab = factor(trust_code, levels = picks,
                            labels = c(paste0("Stable trust (", stable_trust, ")"),
                                       paste0("Typical trust (", median_trust, ")"),
                                       paste0("Volatile trust (", volatile_trust, ")"))))

fig_actual_pred <- ggplot(plot_df, aes(target, value, colour = series,
                                       linetype = series)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.3, alpha = 0.7) +
  facet_wrap(~ trust_lab, ncol = 1, scales = "free_y") +
  scale_colour_manual(values = c("Actual" = "#1a1a1a", "Forecast" = "#c0392b")) +
  scale_linetype_manual(values = c("Actual" = "solid", "Forecast" = "22")) +
  labs(title = "The model tracks stable trusts closely but struggles with volatile ones",
       subtitle = "Actual vs 3-month-ahead ensemble forecast, by trust (evaluation period)",
       x = NULL, y = "Type 1 A&E attendances",
       caption = "Trusts selected by demand volatility (lowest, median, highest). The forecast (red, dashed) follows the\nactual (black) tightly for the stable trust and diverges increasingly for the volatile trust.") +
  theme_diss() +
  theme(panel.grid.major.x = element_line(colour = "grey93"),
        strip.text = element_text(face = "bold", size = 11))
  print(fig_actual_pred)
ggsave(file.path(path_outputs, "FIG_actual_vs_predicted.png"), fig_actual_pred,
       width = 8.5, height = 8, dpi = 300)