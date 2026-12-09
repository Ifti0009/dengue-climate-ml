# Dengue × Climate in Dhaka: association analysis and ML/DL forecasting

R code for the analysis of NS1-positive dengue admissions at Dhaka Medical College Hospital (DMCH), 2021–2026, linked with daily weather from the Bangladesh Meteorological Department (BMD) Dhaka station.

The code covers:

- Line-list cleaning and QC (district/thana spelling harmonisation, de-duplication, confirmed-death definition)
- Descriptive epidemiology: annual morbidity and case-fatality, age–sex structure, CFR by age/sex/residence, thana maps
- Climate–dengue association: lagged Spearman correlation, pre-whitened cross-correlation, negative-binomial GLM (temperature × diurnal temperature range), DLNM
- Forecasting at 1-, 2- and 4-week horizons with an expanding-window, 52-week hold-out: Persistence, ARIMAX (dynamic harmonic regression), NB-GLM, Elastic Net, Random Forest, XGBoost, SVR, ANN (MLP), LSTM, GRU and an ensemble
- Evaluation: RMSE/MAE/R²/MASE, Diebold–Mariano tests, outbreak-alert skill, feature-set ablation, SHAP, ALE
- Reviewer-requested sensitivity analyses (bootstrap CIs, prediction intervals/WIS, model variants)

## Repository structure

```
R/
  01_Dengue_descriptive_v4.R              # descriptive figures and tables (D1–D7)
  02_Dengue_Climate_ML_DL_Analysis_v4.R   # main pipeline: panel, association, forecasting, maps
  03_Dengue_revision_addon_v4.R           # revision sensitivity analyses (R1–R9)
```

## How to run

1. Put the input files in one folder (see *Data* below) and set `WORK_DIR` at the top of each script to that folder.
2. Run `01_Dengue_descriptive_v4.R`.
3. Run `02_Dengue_Climate_ML_DL_Analysis_v4.R`.
   `RUN_FORECAST = TRUE` runs the full forecasting pipeline (slow; deep-learning models use the `torch` R package). `FALSE` re-makes only the descriptive, association and map outputs.
4. Run `03_Dengue_revision_addon_v4.R` in a fresh R session. It reads the forecast tables saved by the full run (`outputs_v3/tables`).

Outputs (CSV tables, 600-dpi PNG figures, run log) are written to `outputs_v4*/` folders inside `WORK_DIR`.

## Requirements

R ≥ 4.2. Packages are installed automatically on first run. Main ones: `dplyr`, `tidyr`, `ggplot2`, `patchwork`, `mgcv`, `MASS`, `forecast`, `glmnet`, `ranger`, `xgboost`, `e1071`, `dlnm`, `torch`, `sf`, `terra`, `geodata`, `nasapower`, `stringdist`.

Optional internet access is used for NASA POWER humidity/wind/temperature and GADM boundaries.

## Data

The data are **not** included in this repository.

- `dengue_clean.csv` – DMCH dengue line list. Contains personal identifiers and cannot be shared publicly; available from the authors on reasonable request, subject to approval by the data custodian.
- `Weather_data.xlsx` – BMD Dhaka daily Tmax, Tmin, Tavg and rainfall (obtainable from BMD).
- Administrative boundaries: GADM v4.1 (downloaded by the script).

## Citation

If you use this code, please cite the associated article (details to be added on publication).

## License

<!-- choose one, e.g. MIT -->
