###############################################################################
#  DENGUE x CLIMATE  -  REVISION ADD-ON (v4)
#  Answers the reviewer / co-author comments that need new numbers.
#
#  HOW TO RUN
#   1. You need the outputs_v3 tables (from the full v3 run). Run the v4 main
#      script too (RUN_FORECAST = FALSE) for the revised figures and new tables.
#   2. Open THIS script, edit WORK_DIR below, and run it top-to-bottom in a
#      FRESH R session. It does NOT re-run the slow deep-learning models: it
#      reads the saved CSV files from outputs_v3/tables.
#   3. New tables/figures go to  outputs_v4_revision/tables and /figures.
#
#  WHAT EACH SECTION ANSWERS (comment numbers = Dr. Ashraf's inline comments)
#   R1  Number audit: correct rounding of RMSE (7.11 not 7.12), % vs persistence,
#       Pearson r, training weeks per horizon                (c82, c92, c102)
#   R2  Block-bootstrap 95% CI of RMSE ratio vs persistence; DM tests with
#       Holm adjustment; performance by epidemic phase       (c54, c81, Major 5)
#   R3  Alert skill with exact 95% CIs and TP/FP/FN/TN       (c90, Major 6)
#   R4  Elastic net prediction intervals (coverage, WIS) and bias-corrected
#       back-transformation                                   (c46)
#   R5  ARIMAX re-estimated every 4 weeks                     (c49)
#   R6  NB-GLM sensitivity: no AR term, 2 harmonics, imputed weeks excluded,
#       NASA DTR, rainy days; theta, AIC, residual Ljung-Box;
#       (Fig 9 restricted to observed data is made by the v4 main script)  (c35, c38, c71, c74, c75)
#   R7  Pre-whitening: ARIMA orders, residual checks, seasonally adjusted
#       sensitivity (Fig 7 without p-stars: v4 main script)    (c37)
#   R8  DLNM sensitivity: + season, no AR, single exposures, QAIC, residual
#       ACF, CIs for all RRs                                  (c43-c45, c77, c78)
#   R9  ALE plots for XGBoost (replace partial dependence)    (c94)
###############################################################################

## ============================================================================
## 0  SETTINGS - EDIT THESE ONLY
## ============================================================================
WORK_DIR      <- "path/to/your/project_folder"   # EDIT: folder holding the data files
V3_TABLES  <- "outputs_v3/tables"          # where the v3 CSVs are (inside WORK_DIR)
OUT_NAME   <- "outputs_v4_revision"

USE_NASA_TEMP <- TRUE     # download NASA POWER Tmax/Tmin for the DTR sensitivity (needs internet)
RUN_DLNM_SENS <- TRUE     # needs package 'dlnm'
RUN_ALE       <- TRUE     # needs package 'xgboost'

N_TEST_WEEKS <- 52; REFIT_EVERY <- 4; HORIZONS <- c(1, 2, 4)
LAG_BINS <- list(L0_1 = 0:1, L2_3 = 2:3, L4_7 = 4:7, L8_11 = 8:11)
MAX_LAG  <- 12
N_BOOT   <- 2000          # bootstrap replicates
BLOCK    <- 4             # bootstrap block length (weeks)
BMD_LONLAT <- c(90.3792, 23.7780)
SEED <- 123
BASE_FONT <- "Times New Roman"; BASE_SIZE <- 18; FIG_DPI <- 600

## ============================================================================
## 1  PACKAGES AND HELPERS
## ============================================================================
pk <- c("dplyr", "tidyr", "readr", "purrr", "tibble", "stringr", "lubridate",
        "ggplot2", "MASS", "splines", "forecast", "glmnet")
need <- pk[!pk %in% rownames(installed.packages())]
if (length(need)) install.packages(need)
for (p in pk) suppressPackageStartupMessages(library(p, character.only = TRUE))
select <- dplyr::select; filter <- dplyr::filter; lag <- dplyr::lag
has_pkg <- function(p) requireNamespace(p, quietly = TRUE)
set.seed(SEED)

setwd(WORK_DIR)
OUT <- file.path(WORK_DIR, OUT_NAME); TAB <- file.path(OUT, "tables"); FIG <- file.path(OUT, "figures")
for (d in c(OUT, TAB, FIG)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
rd <- function(f) read_csv(file.path(WORK_DIR, V3_TABLES, f), show_col_types = FALSE)
save_tab <- function(df, name) { write_excel_csv(df, file.path(TAB, paste0(name, ".csv"))); message("saved table : ", name) }
save_png <- function(p, name, w = 11, h = 7) {
  dev <- if (has_pkg("ragg")) ragg::agg_png else "png"
  ggsave(file.path(FIG, paste0(name, ".png")), p, width = w, height = h, dpi = FIG_DPI,
         device = dev, bg = "white", limitsize = FALSE); message("saved figure: ", name)
}
theme_set(theme_bw(base_size = BASE_SIZE, base_family = BASE_FONT) +
            theme(text = element_text(face = "bold", colour = "black"),
                  axis.text = element_text(face = "bold", colour = "black"),
                  legend.position = "bottom", panel.grid.minor = element_blank(),
                  strip.text = element_text(face = "bold")))
rmse <- function(a, p) sqrt(mean((a - p)^2, na.rm = TRUE))
lagmean <- function(x, lags) rowMeans(matrix(sapply(lags, function(L) lag(x, L)), nrow = length(x)))
r2 <- function(x) sprintf("%.2f", x)

## ============================================================================
## 2  INPUTS (saved by the v3 script)
## ============================================================================
panel <- rd("weekly_panel_full.csv") %>% mutate(week = as.Date(week), in_window = as.logical(in_window)) %>% arrange(week)
panel$idx <- seq_len(nrow(panel))
res   <- rd("forecasts_all_models_all_horizons.csv") %>% mutate(week = as.Date(week))
abl   <- rd("forecasts_feature_set_ablation.csv") %>% mutate(week = as.Date(week))
alert <- rd("Table8_outbreak_alert_skill.csv")
HAS_RH <- "rh" %in% names(panel) && mean(!is.na(panel$rh)) > 0.9
HAS_WS <- "ws" %in% names(panel) && mean(!is.na(panel$ws)) > 0.9
pw <- panel %>% filter(in_window)
message("Window: ", min(pw$week), " to ", max(pw$week) + 6, " | weeks = ", nrow(pw), " | cases = ", sum(pw$cases))

# Rebuild the forecasting design exactly as in v3 section 7
clim_vars_ml <- c("tavg", "dtr", "rain", "rain_days", if (HAS_RH) "rh", if (HAS_WS) "ws")
feat <- panel %>% select(week, idx, in_window, cases, lcases, isoweek, all_of(clim_vars_ml))
for (v in clim_vars_ml) for (b in names(LAG_BINS)) feat[[paste0(v, "_", b)]] <- lagmean(feat[[v]], LAG_BINS[[b]])
feat <- feat %>% mutate(ar_l0 = lcases, ar_l1 = lag(lcases, 1), ar_l2 = lag(lcases, 2),
                        ar_mean4 = lagmean(lcases, 0:3), ar_growth = lcases - lag(lcases, 1))
clim_feats <- as.vector(outer(clim_vars_ml, names(LAG_BINS), paste, sep = "_"))
ar_feats   <- c("ar_l0", "ar_l1", "ar_l2", "ar_mean4", "ar_growth")
seas_feats <- c("t_sin1", "t_cos1", "t_sin2", "t_cos2")
all_feats  <- c(clim_feats, ar_feats, seas_feats)
make_h <- function(h) {
  feat %>% mutate(target_week = lead(week, h), y = lead(lcases, h), y_cases = lead(cases, h),
                  target_in_window = lead(in_window, h), tw = isoweek(target_week),
                  t_sin1 = sin(2 * pi * tw / 52.18), t_cos1 = cos(2 * pi * tw / 52.18),
                  t_sin2 = sin(4 * pi * tw / 52.18), t_cos2 = cos(4 * pi * tw / 52.18)) %>%
    filter(in_window, target_in_window %in% TRUE) %>%
    drop_na(all_of(c(all_feats, "y")))
}
data_h <- setNames(lapply(HORIZONS, make_h), HORIZONS)

## ============================================================================
## R1  NUMBER AUDIT - corrected Table 7 values (2 decimals from UNROUNDED data)
## ============================================================================
message("==== R1 Number audit ====")
tab7 <- res %>% filter(!is.na(pred)) %>% group_by(h, model) %>%
  summarise(n_test_weeks = n(), RMSE = rmse(obs, pred), MAE = mean(abs(obs - pred)),
            R2 = 1 - sum((obs - pred)^2) / sum((obs - mean(obs))^2),
            Pearson_r = cor(obs, pred), Bias = mean(pred - obs), .groups = "drop") %>%
  group_by(h) %>%
  mutate(RMSE_pct_vs_persistence = 100 * (1 - RMSE / RMSE[model == "Persistence"])) %>%
  ungroup() %>% arrange(h, RMSE)
save_tab(tab7 %>% mutate(across(c(RMSE, MAE, Bias), ~ round(.x, 2)),
                         across(c(R2, Pearson_r), ~ round(.x, 3)),
                         RMSE_pct_vs_persistence = round(RMSE_pct_vs_persistence, 1)),
         "R1_Table7_corrected_rounding")
train_n <- map_dfr(HORIZONS, function(h) {
  d <- data_h[[as.character(h)]]; s0 <- nrow(d) - N_TEST_WEEKS + 1
  tibble(h = h, rows_total = nrow(d), initial_training_rows = s0 - h,
         training_first_target = min(d$target_week), training_last_target = d$target_week[s0 - h],
         test_first_target = d$target_week[s0], test_last_target = max(d$target_week),
         test_admissions = sum(d$y_cases[s0:nrow(d)]))
})
save_tab(train_n, "R1_training_test_sizes_per_horizon")
abl_check <- abl %>% filter(feature_set == "Full", model == "Elastic Net") %>% group_by(h) %>%
  summarise(RMSE_ablation_full = rmse(obs, pred), .groups = "drop") %>%
  left_join(tab7 %>% filter(model == "Elastic Net") %>% select(h, RMSE_main = RMSE), by = "h") %>%
  mutate(across(starts_with("RMSE"), ~ round(.x, 4)))
save_tab(abl_check, "R1_check_EN_main_vs_ablation")   # identical -> use 7.11 / 8.41 / 9.67 everywhere

## ============================================================================
## R2  BOOTSTRAP CIs, HOLM-ADJUSTED DM TESTS, PERFORMANCE BY PHASE
## ============================================================================
message("==== R2 Bootstrap & DM ====")
block_idx <- function(n, L) {   # moving-block bootstrap index
  starts <- sample.int(n - L + 1, ceiling(n / L), replace = TRUE)
  as.vector(sapply(starts, function(s) s:(s + L - 1)))[1:n]
}
boot_ratio <- function(e1, e2, B = N_BOOT, L = BLOCK) {
  r <- replicate(B, { i <- block_idx(length(e1), L); sqrt(mean(e1[i]^2)) / sqrt(mean(e2[i]^2)) })
  c(ratio = sqrt(mean(e1^2)) / sqrt(mean(e2^2)), lo = unname(quantile(r, 0.025)), hi = unname(quantile(r, 0.975)))
}
set.seed(SEED)
boot_tab <- map_dfr(HORIZONS, function(hh) {
  r <- res %>% filter(h == hh, !is.na(pred))
  pers <- r %>% filter(model == "Persistence") %>% select(week, e_ref = pred, obs)
  map_dfr(setdiff(unique(r$model), "Persistence"), function(m) {
    x <- r %>% filter(model == m) %>% select(week, pred) %>% inner_join(pers, by = "week") %>% arrange(week)
    b <- boot_ratio(x$obs - x$pred, x$obs - x$e_ref)
    tibble(h = hh, model = m, RMSE_ratio_vs_persistence = b["ratio"], lo95 = b["lo"], hi95 = b["hi"],
           pct_change = 100 * (b["ratio"] - 1), pct_lo = 100 * (b["lo"] - 1), pct_hi = 100 * (b["hi"] - 1))
  })
}) %>% mutate(across(where(is.numeric) & !h, ~ round(.x, 3)))
save_tab(boot_tab, "R2_bootstrap_RMSE_ratio_vs_persistence")

dm_tab <- map_dfr(HORIZONS, function(hh) {
  r <- res %>% filter(h == hh, !is.na(pred))
  best <- tab7 %>% filter(h == hh) %>% slice_min(RMSE, n = 1) %>% pull(model)
  eb <- r %>% filter(model == best) %>% select(week, obs, pb = pred)
  map_dfr(setdiff(unique(r$model), best), function(m) {
    x <- r %>% filter(model == m) %>% select(week, pm = pred) %>% inner_join(eb, by = "week") %>% arrange(week)
    t <- tryCatch(dm.test(x$obs - x$pm, x$obs - x$pb, h = hh, power = 2), error = function(e) NULL)
    tibble(h = hh, best_model = best, compared = m, DM_stat = if (is.null(t)) NA else unname(t$statistic),
           p_value = if (is.null(t)) NA else t$p.value)
  }) %>% mutate(p_Holm = p.adjust(p_value, "holm"))
}) %>% mutate(across(c(DM_stat, p_value, p_Holm), ~ round(.x, 4)))
save_tab(dm_tab, "R2_Diebold_Mariano_with_Holm")

# Phase: low (<10/week), rising (>=10, up to the observed peak), declining (>=10, after peak)
peak_week <- res %>% filter(h == 1, model == "Persistence") %>% slice_max(obs, n = 1, with_ties = FALSE) %>% pull(week)
phase_tab <- res %>% filter(!is.na(pred)) %>%
  mutate(phase = case_when(obs < 10 ~ "Low (<10/week)",
                           week <= peak_week ~ "Rising (to peak)",
                           TRUE ~ "Declining (after peak)")) %>%
  group_by(h, phase, model) %>%
  summarise(n_weeks = n(), RMSE = rmse(obs, pred), Bias = mean(pred - obs), .groups = "drop") %>%
  mutate(across(c(RMSE, Bias), ~ round(.x, 2))) %>% arrange(h, phase, RMSE)
save_tab(phase_tab, "R2_performance_by_epidemic_phase")
pk_tab <- res %>% filter(!is.na(pred)) %>% group_by(h, model) %>%
  summarise(observed_peak = max(obs), observed_peak_week = week[which.max(obs)],
            predicted_peak = round(max(pred), 1), predicted_peak_week = week[which.max(pred)],
            zero_weeks_observed = sum(obs == 0), .groups = "drop")
save_tab(pk_tab, "R2_observed_vs_predicted_peak")

## ============================================================================
## R3  ALERT SKILL WITH EXACT 95% CIs
## ============================================================================
message("==== R3 Alert CIs ====")
cp_ci <- function(x, n) if (n == 0) c(NA, NA) else binom.test(x, n)$conf.int[1:2]
alert_ci <- alert %>% rowwise() %>%
  mutate(Sens_lo = cp_ci(TP, TP + FN)[1], Sens_hi = cp_ci(TP, TP + FN)[2],
         Spec_lo = cp_ci(TN, TN + FP)[1], Spec_hi = cp_ci(TN, TN + FP)[2],
         PPV_lo  = cp_ci(TP, TP + FP)[1], PPV_hi  = cp_ci(TP, TP + FP)[2],
         False_alarms = FP) %>% ungroup() %>%
  mutate(across(where(is.double), ~ round(.x, 3))) %>% arrange(threshold, h, desc(F1))
save_tab(alert_ci, "R3_alert_skill_with_exact_CI")

## ============================================================================
## R4  ELASTIC NET: REPLICATION, PREDICTION INTERVALS, BIAS-CORRECTED BACK-TRANSFORM
## ============================================================================
message("==== R4 Elastic net prediction intervals ====")
ts_folds <- function(n, k = 4, min_frac = 0.6) {
  start <- floor(n * min_frac); size <- floor((n - start) / k)
  lapply(seq_len(k), function(i) list(tr = 1:(start + (i - 1) * size),
                                      va = (start + (i - 1) * size + 1):min(n, start + i * size)))
}
tune_en <- function(dtr) {   # identical to v3 tune_models() elastic-net part
  X <- as.matrix(dtr[, all_feats]); y <- dtr$y; folds <- ts_folds(nrow(dtr))
  en <- map_dfr(c(0.1, 0.5, 0.9), function(a) {
    lam <- glmnet(X, y, alpha = a, nlambda = 60)$lambda
    errs <- sapply(folds, function(f) {
      m <- glmnet(X[f$tr, , drop = FALSE], y[f$tr], alpha = a, lambda = lam)
      apply(predict(m, X[f$va, , drop = FALSE], s = lam), 2, function(pp) rmse(y[f$va], pp)) })
    tibble(alpha = a, lambda = lam, cv = rowMeans(errs)) })
  en[which.min(en$cv), ]
}
fit_en <- function(dtr, dte, hp) {
  m <- glmnet(as.matrix(dtr[, all_feats]), dtr$y, alpha = hp$alpha, nlambda = 100)
  as.numeric(predict(m, as.matrix(dte[, all_feats]), s = hp$lambda))
}
q_levels <- c(0.025, 0.1, 0.25, 0.5, 0.75, 0.9, 0.975)
wis <- function(y, q) {   # q: named quantiles on count scale; central intervals 50/80/95 + median
  al <- c(0.05, 0.2, 0.5); lo <- q[c("0.025", "0.1", "0.25")]; hi <- q[c("0.975", "0.9", "0.75")]
  is <- (hi - lo) + 2 / al * (lo - y) * (y < lo) + 2 / al * (y - hi) * (y > hi)
  (0.5 * abs(y - q["0.5"]) + sum(al / 2 * is)) / (length(al) + 0.5)
}
pi_res <- list(); en_hp <- list()
for (hh in HORIZONS) {
  d <- data_h[[as.character(hh)]]; n <- nrow(d); s0 <- n - N_TEST_WEEKS + 1
  hp <- tune_en(d[1:(s0 - hh), ]); en_hp[[as.character(hh)]] <- hp
  pred <- rep(NA_real_, n)
  # calibration forecasts in the training period (same refit scheme), then the test period
  s_cal <- floor(0.6 * (s0 - hh))
  for (s in seq(s_cal, n, by = REFIT_EVERY)) {
    rows <- s:min(n, s + REFIT_EVERY - 1); pred[rows] <- fit_en(d[1:(s - hh), ], d[rows, ], hp)
  }
  # v3 test blocks start at s0: recompute test predictions on exactly that grid
  for (s in seq(s0, n, by = REFIT_EVERY)) {
    rows <- s:min(n, s + REFIT_EVERY - 1); pred[rows] <- fit_en(d[1:(s - hh), ], d[rows, ], hp)
  }
  resid <- d$y - pred                                       # log scale
  out <- map_dfr(s0:n, function(i) {
    blk_start <- s0 + floor((i - s0) / REFIT_EVERY) * REFIT_EVERY
    pool  <- resid[s_cal:(blk_start - hh)]; pool <- pool[!is.na(pool)]   # only errors known at the origin
    p_res <- (d$y - d$ar_l0)[1:(blk_start - hh)]                         # persistence errors known at origin
    q_en  <- pmax(expm1(pred[i] + quantile(pool, q_levels)), 0)
    q_pe  <- pmax(expm1(d$ar_l0[i] + quantile(p_res, q_levels, na.rm = TRUE)), 0)
    names(q_en) <- names(q_pe) <- as.character(q_levels)
    tibble(h = hh, week = d$target_week[i], obs = d$y_cases[i],
           pred_naive = pmax(expm1(pred[i]), 0),
           pred_smear = pmax(exp(pred[i]) * mean(exp(pool)) - 1, 0),      # Duan smearing
           lo95 = q_en["0.025"], hi95 = q_en["0.975"], lo80 = q_en["0.1"], hi80 = q_en["0.9"],
           lo50 = q_en["0.25"], hi50 = q_en["0.75"], median_pi = q_en["0.5"],
           WIS_EN = wis(d$y_cases[i], q_en), WIS_persistence = wis(d$y_cases[i], q_pe),
           n_resid_pool = length(pool))
  })
  pi_res[[as.character(hh)]] <- out
}
pi_res <- bind_rows(pi_res)
save_tab(pi_res %>% mutate(across(where(is.double), ~ round(.x, 3))), "R4_EN_prediction_intervals_by_week")
rep_check <- pi_res %>% select(h, week, pred_naive) %>%
  inner_join(res %>% filter(model == "Elastic Net") %>% select(h, week, pred_v3 = pred), by = c("h", "week")) %>%
  group_by(h) %>% summarise(max_abs_diff_vs_v3 = max(abs(pred_naive - pred_v3)), .groups = "drop")
save_tab(rep_check, "R4_check_replication_vs_v3")   # should be ~0
pi_sum <- pi_res %>% group_by(h) %>%
  summarise(RMSE_naive_backtransform = rmse(obs, pred_naive), RMSE_smearing = rmse(obs, pred_smear),
            Bias_naive = mean(pred_naive - obs), Bias_smearing = mean(pred_smear - obs),
            Coverage_50 = mean(obs >= lo50 & obs <= hi50), Coverage_80 = mean(obs >= lo80 & obs <= hi80),
            Coverage_95 = mean(obs >= lo95 & obs <= hi95),
            Mean_width_95 = mean(hi95 - lo95), WIS_EN = mean(WIS_EN), WIS_persistence = mean(WIS_persistence),
            .groups = "drop") %>% mutate(across(where(is.double), ~ round(.x, 3)))
save_tab(pi_sum, "R4_EN_interval_coverage_WIS_and_smearing")
save_tab(bind_rows(en_hp, .id = "h") %>% select(h, alpha, lambda, cv), "R4_EN_tuned_hyperparameters")
p_pi <- ggplot(pi_res, aes(week)) +
  geom_ribbon(aes(ymin = lo95, ymax = hi95), fill = "#56B4E9", alpha = 0.3) +
  geom_ribbon(aes(ymin = lo80, ymax = hi80), fill = "#0072B2", alpha = 0.3) +
  geom_col(aes(y = obs), fill = "grey80", colour = "grey50", linewidth = 0.2) +
  geom_line(aes(y = pred_naive), colour = "#009E73", linewidth = 1.2) +
  facet_wrap(~ paste0(h, "-week ahead"), ncol = 1, scales = "free_y") +
  scale_x_date(date_breaks = "2 months", date_labels = "%b\n%Y") +
  labs(x = NULL, y = "Weekly admissions")
save_png(p_pi, "R4_FigS_EN_forecast_with_80_95_intervals", w = 14, h = 15)

## ============================================================================
## R5  ARIMAX RE-ESTIMATED AT EVERY 4-WEEK REFIT
## ============================================================================
message("==== R5 ARIMAX refit ====")
arimax_refit <- function(d, s0, h) {
  xr <- intersect(c("tavg_L2_3", "tavg_L4_7", "rain_L2_3", "rain_L4_7", "dtr_L2_3",
                    if (HAS_RH) "rh_L2_3", "t_sin1", "t_cos1"), names(d))
  n <- nrow(d); pred <- rep(NA_real_, n)
  for (s in seq(s0, n, by = REFIT_EVERY)) {
    tr <- 1:(s - h); mu <- colMeans(d[tr, xr]); sdv <- pmax(apply(d[tr, xr], 2, sd), 1e-8)
    X <- sweep(sweep(as.matrix(d[, xr]), 2, mu, "-"), 2, sdv, "/")
    fit <- tryCatch(auto.arima(d$y[tr], xreg = X[tr, ], seasonal = FALSE), error = function(e) NULL)
    if (is.null(fit)) next
    for (i in s:min(n, s + REFIT_EVERY - 1)) {
      known <- i - h
      upd <- tryCatch(Arima(d$y[1:known], xreg = X[1:known, , drop = FALSE], model = fit), error = function(e) NULL)
      if (!is.null(upd)) pred[i] <- as.numeric(forecast(upd, h = h, xreg = X[(known + 1):(known + h), , drop = FALSE])$mean[h])
    }
  }
  pred
}
ar_tab <- map_dfr(HORIZONS, function(hh) {
  d <- data_h[[as.character(hh)]]; n <- nrow(d); s0 <- n - N_TEST_WEEKS + 1
  p <- pmax(expm1(arimax_refit(d, s0, hh)[s0:n]), 0); o <- d$y_cases[s0:n]
  tibble(h = hh, RMSE_refit_every4wk = rmse(o, p), MAE = mean(abs(o - p)),
         R2 = 1 - sum((o - p)^2) / sum((o - mean(o))^2),
         RMSE_v3_no_reestimation = tab7$RMSE[tab7$h == hh & tab7$model == "ARIMAX (DHR)"])
}) %>% mutate(across(where(is.double), ~ round(.x, 3)))
save_tab(ar_tab, "R5_ARIMAX_refit_every_4_weeks")

## ============================================================================
## R6  NB-GLM (Tavg x DTR) SENSITIVITY
## ============================================================================
message("==== R6 NB-GLM sensitivity ====")
# Optional: NASA POWER daily Tmax/Tmin -> independent weekly DTR
nasa_file <- file.path(OUT, "nasa_power_T2M_max_min_daily.csv")
if (USE_NASA_TEMP && !file.exists(nasa_file) && has_pkg("nasapower")) {
  z <- tryCatch(nasapower::get_power(community = "ag", lonlat = BMD_LONLAT, pars = c("T2M_MAX", "T2M_MIN"),
                                     temporal_api = "daily",
                                     dates = c(as.character(min(panel$week)), as.character(max(panel$week) + 6))),
                error = function(e) { message("NASA POWER download failed: ", conditionMessage(e)); NULL })
  if (!is.null(z)) write_csv(z %>% transmute(date = as.Date(YYYYMMDD), tmax_n = T2M_MAX, tmin_n = T2M_MIN), nasa_file)
}
if (file.exists(nasa_file)) {
  nz <- read_csv(nasa_file, show_col_types = FALSE) %>%
    mutate(across(c(tmax_n, tmin_n), ~ if_else(.x < -900, NA_real_, .x)),
           week = floor_date(date, "week", week_start = 1)) %>%
    group_by(week) %>% summarise(dtr_nasa = mean(tmax_n - tmin_n, na.rm = TRUE), .groups = "drop")
  panel <- panel %>% left_join(nz, by = "week")
  ok <- panel$imputed_days == 0 & !is.na(panel$dtr_nasa)
  save_tab(tibble(weeks_compared = sum(ok), r_BMD_vs_NASA_DTR = cor(panel$dtr[ok], panel$dtr_nasa[ok]),
                  mean_BMD = mean(panel$dtr[ok]), mean_NASA = mean(panel$dtr_nasa[ok])),
           "R6_BMD_vs_NASA_weekly_DTR_agreement")
}
HAS_NASA <- "dtr_nasa" %in% names(panel)

panel <- panel %>% mutate(
  tavg_L2_5 = lagmean(tavg, 2:5), dtr_L2_5 = lagmean(dtr, 2:5),
  rain_L2_5 = lagmean(rain, 2:5), rain_L6_9 = lagmean(rain, 6:9),
  rdays_L2_5 = lagmean(rain_days, 2:5), imp_L2_5 = lagmean(imputed_days, 2:5),
  dtrN_L2_5 = if (HAS_NASA) lagmean(dtr_nasa, 2:5) else NA_real_,
  lcases_l1 = lag(lcases, 1), time_idx = idx)
nb_base <- panel %>% filter(in_window) %>% drop_na(tavg_L2_5, dtr_L2_5, rain_L2_5, lcases_l1)

fit_nb_variant <- function(label, dat, dtr_var = "dtr_L2_5", rhs_extra = "", ar = TRUE, harm = 1) {
  dat <- dat %>% mutate(tavg_c = tavg_L2_5 - mean(tavg_L2_5), dtr_c = .data[[dtr_var]] - mean(.data[[dtr_var]]),
                        rain10 = rain_L2_5 / 10, rain10b = rain_L6_9 / 10)
  rhs <- paste("tavg_c * dtr_c + rain10 + rain10b + sin1 + cos1",
               if (harm == 2) "+ sin2 + cos2", if (ar) "+ lcases_l1", "+ ns(time_idx, df = 3)", rhs_extra)
  m1 <- glm.nb(as.formula(paste("cases ~", rhs)), data = dat, control = glm.control(maxit = 100))
  m0 <- update(m1, . ~ . - tavg_c:dtr_c)
  b <- coef(m1)["tavg_c:dtr_c"]; se <- sqrt(vcov(m1)["tavg_c:dtr_c", "tavg_c:dtr_c"])
  pr <- residuals(m1, type = "pearson")
  list(row = tibble(model = label, n_weeks = nrow(dat),
                    IRR_interaction = exp(b), lo95 = exp(b - 1.96 * se), hi95 = exp(b + 1.96 * se),
                    p_Wald = 2 * pnorm(-abs(b / se)), p_LRT = anova(m0, m1)$`Pr(Chi)`[2],
                    IRR_Tavg = exp(coef(m1)["tavg_c"]), IRR_DTR = exp(coef(m1)["dtr_c"]),
                    theta = m1$theta, AIC = AIC(m1),
                    LjungBox_p_lag8 = Box.test(pr, lag = 8, type = "Ljung-Box")$p.value,
                    LjungBox_p_lag26 = Box.test(pr, lag = 26, type = "Ljung-Box")$p.value),
       model = m1, data = dat)
}
nb_runs <- list(
  fit_nb_variant("Main (as Table 5)", nb_base),
  fit_nb_variant("No lag-1 admissions term", nb_base, ar = FALSE),
  fit_nb_variant("Two harmonic pairs", nb_base, harm = 2),
  fit_nb_variant("Weeks with imputed DTR in lags 2-5 excluded", nb_base %>% filter(imp_L2_5 == 0)),
  fit_nb_variant("Plus rainy days (lag 2-5)", nb_base, rhs_extra = "+ rdays_L2_5"))
if (HAS_NASA) nb_runs <- c(nb_runs, list(
  fit_nb_variant("DTR from NASA POWER", nb_base %>% filter(!is.na(dtrN_L2_5)), dtr_var = "dtrN_L2_5")))
nb_tab <- bind_rows(lapply(nb_runs, `[[`, "row")) %>% mutate(across(where(is.double), ~ signif(.x, 4)))
save_tab(nb_tab, "R6_NBGLM_interaction_sensitivity")

# residual ACF of the main model (supplementary figure)
acf_main <- acf(residuals(nb_runs[[1]]$model, type = "pearson"), lag.max = 26, plot = FALSE)
p_acf <- ggplot(tibble(lag = acf_main$lag[-1], acf = acf_main$acf[-1]), aes(lag, acf)) +
  geom_hline(yintercept = c(-1, 1) * 1.96 / sqrt(nrow(nb_base)), linetype = "dashed", colour = "#D55E00") +
  geom_col(fill = "grey60", colour = "black", width = 0.6) + geom_hline(yintercept = 0) +
  labs(x = "Lag (weeks)", y = "Residual ACF (NB-GLM)")
save_png(p_acf, "R6_FigS_NBGLM_residual_ACF", w = 10, h = 6)

## ============================================================================
## R7  PRE-WHITENING DIAGNOSTICS AND SEASONALLY ADJUSTED SENSITIVITY
## ============================================================================
message("==== R7 Pre-whitening ====")
clim_all <- c("tavg", "tmax", "tmin", "dtr", "rain", "rain_days", if (HAS_RH) "rh", if (HAS_WS) "ws")
if (HAS_RH) {   # absolute humidity (g/m3) from weekly mean temperature and RH (sensitivity, c11)
  panel <- panel %>% mutate(ah = 6.112 * exp(17.67 * tavg / (tavg + 243.5)) * rh * 2.1674 / (273.15 + tavg))
  clim_all <- c(clim_all, "ah")
}
pwi <- which(panel$in_window)
prewhite <- function(x, y, deseason = FALSE, s1 = NULL, c1 = NULL, s2 = NULL, c2 = NULL) {
  if (deseason) { x <- residuals(lm(x ~ s1 + c1 + s2 + c2)); y <- residuals(lm(y ~ s1 + c1 + s2 + c2)) }
  fit <- auto.arima(x, seasonal = FALSE); xw <- residuals(fit); yw <- residuals(Arima(y, model = fit))
  cc <- ccf(xw, yw, lag.max = MAX_LAG, plot = FALSE)
  list(ccf = tibble(lag = -cc$lag[, 1, 1], ccf = cc$acf[, 1, 1], bound = 1.96 / sqrt(length(xw))) %>% filter(lag >= 0),
       order = paste0("ARIMA(", paste(arimaorder(fit), collapse = ","), ")"),
       lb_x = Box.test(xw, lag = 12, type = "Ljung-Box", fitdf = sum(arimaorder(fit)[c(1, 3)]))$p.value,
       lb_x_52 = if (length(xw) > 60) Box.test(xw, lag = 52, type = "Ljung-Box")$p.value else NA)
}
pre_runs <- map_dfr(clim_all, function(v) map_dfr(c(FALSE, TRUE), function(ds) {
  r <- prewhite(panel[[v]][pwi], panel$lcases[pwi], ds, panel$sin1[pwi], panel$cos1[pwi], panel$sin2[pwi], panel$cos2[pwi])
  r$ccf %>% mutate(var = v, version = if (ds) "Seasonally adjusted (2 harmonics) then pre-whitened" else "Pre-whitened (as v3)",
                   arima = r$order, LjungBox_p_whitened_x_lag12 = r$lb_x, LjungBox_p_lag52 = r$lb_x_52)
}))
pre_sum <- pre_runs %>% group_by(var, version, arima, LjungBox_p_whitened_x_lag12, LjungBox_p_lag52) %>%
  summarise(significant_lags = { L <- sort(lag[abs(ccf) > bound]); if (length(L)) paste(L, collapse = ", ") else "none" },
            strongest_lag = lag[which.max(abs(ccf))], strongest_ccf = round(ccf[which.max(abs(ccf))], 3),
            bound = round(first(bound), 3), .groups = "drop") %>%
  mutate(across(starts_with("LjungBox"), ~ round(.x, 3)))
save_tab(pre_sum, "R7_prewhitening_orders_diagnostics_sensitivity")
save_tab(pre_runs %>% mutate(ccf = round(ccf, 3)), "R7_prewhitened_ccf_all_lags_both_versions")

## ============================================================================
## R8  DLNM SENSITIVITY (needs package 'dlnm')
## ============================================================================
if (RUN_DLNM_SENS && has_pkg("dlnm")) {
  message("==== R8 DLNM sensitivity ====")
  library(dlnm)
  rng <- (min(pwi) - MAX_LAG):max(pwi); dd <- panel[rng, ]
  dd$lcases_l1 <- lag(dd$lcases, 1); dd$use <- dd$in_window & !is.na(dd$lcases_l1)
  df_trend <- max(2, round(sum(dd$in_window) / 52))
  mk_cb <- function(x, kn) crossbasis(x, lag = MAX_LAG, argvar = list(fun = "ns", knots = kn),
                                      arglag = list(fun = "ns", knots = logknots(MAX_LAG, 2)))
  vars_dl <- c("tavg", "rain", if (HAS_RH) "rh")
  # KNOTS: v3 used tertiles of POSITIVE values for every variable (= ordinary tertiles for
  # temperature and RH, which are always positive). Reported here per variable (c43).
  kn_v3 <- lapply(setNames(vars_dl, vars_dl), function(v) quantile(dd[[v]][dd[[v]] > 0], c(1, 2) / 3, na.rm = TRUE))
  save_tab(imap_dfr(kn_v3, ~ tibble(variable = .y, knot1 = round(.x[1], 2), knot2 = round(.x[2], 2))), "R8_DLNM_exposure_knots")
  cbs <- lapply(setNames(vars_dl, vars_dl), function(v) mk_cb(dd[[v]], kn_v3[[v]]))
  if (HAS_RH) cbs$ah <- mk_cb(dd$ah, quantile(dd$ah, c(1, 2) / 3, na.rm = TRUE))
  for (v in names(cbs)) assign(paste0("cb_", v), cbs[[v]])

  run_dlnm <- function(label, cb_used, season = FALSE, ar = TRUE) {
    rhs <- paste(c(paste0("cb_", cb_used), "ns(idx, df = df_trend)", if (ar) "lcases_l1", if (season) c("sin1", "cos1")), collapse = " + ")
    f <- as.formula(paste("cases ~", rhs))
    mq <- glm(f, data = dd, family = quasipoisson(), subset = use, na.action = na.exclude)
    mp <- glm(f, data = dd, family = poisson(), subset = use, na.action = na.exclude)
    phi <- summary(mq)$dispersion; k <- length(coef(mq))
    rr <- map_dfr(cb_used, function(v) {
      x <- dd[[v]][dd$in_window]; cen <- if (v == "rain") 0 else median(x)
      probs <- if (v == "rain") c(0.5, 0.9) else c(0.1, 0.9)
      ix <- grep(paste0("^cb_", v, "v"), names(coef(mq)))
      cpr <- function(at) crosspred(cbs[[v]], coef = coef(mq)[ix], vcov = vcov(mq)[ix, ix],
                                    model.link = "log", cen = cen, at = at)
      q1 <- cpr(unname(quantile(x, probs[1]))); q2 <- cpr(unname(quantile(x, probs[2])))
      cp <- cpr(seq(quantile(x, 0.02), quantile(x, 0.98), length.out = 60))
      mx <- which.max(cp$allRRfit)
      tibble(model = label, variable = v, reference = round(cen, 2),
             low_pct = paste0(100 * probs[1], "th"), RR_low = q1$allRRfit, RR_low_lo = q1$allRRlow, RR_low_hi = q1$allRRhigh,
             RR_P90 = q2$allRRfit, RR_P90_lo = q2$allRRlow, RR_P90_hi = q2$allRRhigh,
             value_at_max = cp$predvar[mx], RR_max = cp$allRRfit[mx], RR_max_lo = cp$allRRlow[mx], RR_max_hi = cp$allRRhigh[mx],
             range_sig_above_1 = { s <- cp$predvar[cp$allRRlow > 1]; if (length(s)) sprintf("%.1f-%.1f", min(s), max(s)) else "none" },
             range_sig_below_1 = { s <- cp$predvar[cp$allRRhigh < 1]; if (length(s)) sprintf("%.1f-%.1f", min(s), max(s)) else "none" })
    })
    rr %>% mutate(dispersion = phi, QAIC = -2 * as.numeric(logLik(mp)) / phi + 2 * k, n_coef = k,
                  LjungBox_p_lag8 = Box.test(na.omit(residuals(mq, type = "pearson")), lag = 8, type = "Ljung-Box")$p.value)
  }
  dl_tab <- bind_rows(
    run_dlnm("Main (as v3)", vars_dl),
    run_dlnm("Main + annual harmonics", vars_dl, season = TRUE),
    run_dlnm("Main without lag-1 admissions", vars_dl, ar = FALSE),
    bind_rows(lapply(vars_dl, function(v) run_dlnm(paste0("Single exposure: ", v), v))),
    bind_rows(lapply(vars_dl, function(v) run_dlnm(paste0("Single exposure + harmonics: ", v), v, season = TRUE))),
    if (HAS_RH) run_dlnm("Single exposure: absolute humidity", "ah"))
  save_tab(dl_tab %>% mutate(across(where(is.double), ~ signif(.x, 4))), "R8_DLNM_sensitivity_cumulative_RR")
} else message("R8 skipped (install package 'dlnm' or set RUN_DLNM_SENS = TRUE)")

## ============================================================================
## R9  ALE PLOTS FOR XGBOOST h = 1 (replaces partial dependence; needs 'xgboost')
## ============================================================================
if (RUN_ALE && has_pkg("xgboost")) {
  message("==== R9 ALE ====")
  library(xgboost)
  tun <- rd("TableS_tuning_xgb_h1.csv"); bx <- tun[which.min(tun$cv), ]
  d1 <- data_h[["1"]]; tr1 <- d1[1:(nrow(d1) - N_TEST_WEEKS), ]
  prm <- list(objective = "reg:squarederror", max_depth = bx$max_depth, eta = bx$eta,
              min_child_weight = bx$min_child_weight, subsample = 0.8, colsample_bytree = 0.8, nthread = 2)
  set.seed(SEED)
  xm <- xgb.train(params = prm, data = xgb.DMatrix(as.matrix(tr1[, all_feats]), label = tr1$y), nrounds = bx$nrounds, verbose = 0)
  X <- as.matrix(d1[, all_feats])
  ale_1d <- function(f, K = 10) {   # first-order ALE (Apley & Zhu 2020), centred
    z <- unique(quantile(X[, f], seq(0, 1, length.out = K + 1), type = 1))
    bin <- pmax(1, findInterval(X[, f], z, rightmost.closed = TRUE, all.inside = TRUE))
    lo <- X; hi <- X; lo[, f] <- z[bin]; hi[, f] <- z[bin + 1]
    dlt <- predict(xm, hi) - predict(xm, lo)
    eff <- c(0, cumsum(tapply(dlt, factor(bin, levels = seq_len(length(z) - 1)), mean, default = 0)))
    nb <- tabulate(bin, length(z) - 1); mid <- (eff[-1] + eff[-length(eff)]) / 2
    tibble(feature = f, x = z, ale = eff - sum(mid * nb) / sum(nb))
  }
  shap_imp <- rd("Table11_SHAP_importance_XGBoost_h1.csv")
  top_clim <- shap_imp %>% filter(group == "Climate") %>% head(6) %>% pull(feature)
  ale <- map_dfr(top_clim, ale_1d) %>% mutate(rel_change = exp(ale))
  nice <- c(tavg = "Mean temperature (\u00B0C)", dtr = "DTR (\u00B0C)", rain = "Rainfall (mm/week)",
            rain_days = "Rainy days", rh = "Relative humidity (%)", ws = "Wind speed (m/s)")
  lab_feat <- function(f) { v <- sub("_L.*$", "", f); b <- sub("^.*_L(\\d+)_(\\d+)$", "\\1\u2013\\2", f)
    paste0(nice[v], ", lag ", b, " wk") }
  ale <- ale %>% mutate(label = factor(lab_feat(feature), levels = lab_feat(top_clim)))
  save_tab(ale %>% mutate(across(where(is.double), ~ round(.x, 4))), "R9_ALE_top_climate_features_XGBoost_h1")
  p_ale <- ggplot(ale, aes(x, rel_change)) + geom_hline(yintercept = 1, linetype = "dashed") +
    geom_line(linewidth = 1.4, colour = "#D55E00") + geom_point(size = 2) +
    facet_wrap(~ label, scales = "free_x", ncol = 3) +
    labs(x = "Feature value (weekly mean)", y = "Relative change in forecast (ALE)")
  save_png(p_ale, "R9_FigS_ALE_climate_XGBoost_h1", w = 16, h = 10)
} else message("R9 skipped (install package 'xgboost' or set RUN_ALE = TRUE)")

sink(file.path(OUT, "session_info_revision.txt")); print(sessionInfo()); sink()
message("DONE. Outputs in: ", OUT)
