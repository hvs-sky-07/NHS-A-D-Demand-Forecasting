# NHS Emergency Department Demand Forecasting

Forecasting monthly Type 1 A&E attendances for 119 NHS acute trusts in England, 1, 3 and 6 months ahead, to support capacity planning and resource allocation. Built in R, comparing statistical, machine learning, hierarchical and ensemble models, with SHAP and LIME to explain the forecasts.

![Model performance by horizon](images/model_frontier.png)

## Results at a glance

| Measure | Result |
|---|---|
| Scope | 119 acute trusts, monthly data from June 2015 to December 2025 |
| Evaluation | 67 rolling forecast origins (December 2019 to June 2025) at 1, 3 and 6 months ahead |
| Best model | Ensemble of ARIMAX and LightGBM, the most accurate at every horizon |
| Accuracy | MASE 0.712 one month ahead, about 29% lower error than the seasonal-naive benchmark |
| Average error | MAE of about 694 attendances per trust-month, one month ahead |

## Business problem

Emergency departments plan staff, beds and capacity months in advance, but demand was disrupted by COVID-19 and has recovered unevenly across trusts. This project asks how far ahead trust-level demand can be forecast reliably, which methods work best at each horizon, and what makes some trusts harder to forecast than others.

## Data

A trust-month panel built from public sources: NHS England A&E attendances, OHID catchment populations (age structure and deprivation), Met Office HadUK-Grid temperature and rainfall, and ONS population centroids. Predecessor trusts are mapped to their successors, and panel totals reconcile to published national figures within 1%. The data is not included; see [`data/README.md`](data/README.md) for sources.

## Approach

- **Feature engineering:** leakage-safe lags, rolling means, growth and momentum features, cyclical month encoding, COVID regime (pre, acute, recovery), weather, age structure and deprivation. Automated checks confirm that no feature uses information from the forecast month.
- **Model ladder:**
  - seasonal-naive benchmark
  - ARIMAX per trust, with weather and COVID terms
  - pooled LightGBM and XGBoost, including a deviation-from-trust-baseline target
  - Prophet
  - hierarchical forecasts (Trust, Region, England) reconciled with MinT and bottom-up
  - an equal-weight ensemble of ARIMAX and LightGBM
- **Validation:** expanding-window, rolling-origin evaluation with direct multi-horizon forecasting, where every model is compared on the same set of forecast targets.
- **Evaluation:** MAE, RMSE, bias, and MASE with a leakage-safe scale for each origin. Significance is tested with per-trust Diebold-Mariano tests and paired Wilcoxon tests across trusts.
- **Explainability:** global and local SHAP at the 1-month and 6-month horizons, LIME with fidelity checks, and a regression of forecast difficulty on trust characteristics.

## Key findings

![Actual vs forecast for stable, typical and volatile trusts](images/actual_vs_predicted.png)

- **Combining models works:** the ARIMAX and LightGBM ensemble beats each model alone at every horizon. Prophet and the seasonal-naive benchmark trail.
- **Hierarchical forecasting depends on the horizon:** compared with per-trust ARIMAX, it helps at one month but hurts at longer horizons, because it drifts into systematic under-prediction, with bias of about -500 attendances by six months. Large trusts gain nothing from regional pooling (r = -0.39).
- **Volatility drives difficulty:** demand volatility is the strongest predictor of how hard a trust is to forecast (r = 0.60 with error), while deprivation shows no association.
- **What the model uses:** last month's demand dominates one-month forecasts. At six months, structural features such as age profile, COVID phase and deprivation carry more weight.

## Tools

R · forecast · fable / fabletools · tsibble · LightGBM · XGBoost · Prophet · lime · SHAP (TreeSHAP) · terra · tidyverse · ggplot2

## Repository structure

```
├── R/
│   ├── 01_build_panel.R          # data assembly, feature engineering, leakage checks, EDA
│   ├── 02_modelling.R            # full model ladder, ensemble, evaluation, diagnostics
│   ├── 03_explainability.R       # SHAP, LIME, forecast-difficulty regression, deprivation test
│   ├── 04_mase_and_dm_test.R     # MASE, Diebold-Mariano and Wilcoxon significance tests
│   └── 05_figures.R              # final figures
├── data/README.md                # data sources and expected file layout
├── images/                       # figures used in this README
└── .here                         # marks the project root for here::here()
```

## How to run

1. Download the source data into `data/raw/` (see [`data/README.md`](data/README.md)).
2. Run the scripts in order, from `01` to `05`, from the repository root. Model forecasts are cached in `data/interim/` and `data/processed/`, so later runs skip refitting.
3. Tables and figures are written to `outputs/`.

Fitting every model across 67 origins and 119 trusts takes several hours on a laptop the first time.

## About this project

This is my MSc Business Analytics dissertation (Distinction) at Queen's Business School, Queen's University Belfast (2026), supervised by Dr Byron Graham. The full write-up is being developed into a journal paper, so the report isn't posted here yet.

By [Harsh Vikram Singh](https://www.linkedin.com/in/harsh-vikram-singh-20b455241/).
