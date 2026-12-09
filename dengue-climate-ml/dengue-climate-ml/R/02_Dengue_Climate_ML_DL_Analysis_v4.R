###############################################################################
#  DENGUE x CLIMATE  -  ML / DL FORECASTING & ASSOCIATION ANALYSIS (v4)
#  Hospital line list: Dhaka Medical College Hospital (DMCH), 2021-2026
#  Climate: BMD Dhaka station daily Tmax / Tmin / Tavg / Rainfall
#
#  v4 changes relative to v3 (manuscript revision, Dec 2026)
#   - RUN_FORECAST switch: FALSE skips sections 7-10 (slow ML/DL models) so the
#     descriptive / association / map outputs can be re-made in ~3 min while the
#     v3 forecasts stay exactly as they are. Forecast-only packages load only
#     when RUN_FORECAST = TRUE.
#   - Maps use the SAME end date as the time series (fixes 6,066 vs 6,050)
#   - Better thana matching for the map (newer DMP thanas -> parent GADM thana,
#     "Ashulia, Savar" style entries split), same dictionary as the descriptive script
#   - GADM boundaries can be read from local *_pk.rds files (GADM_RDS_DIR)
#   - New tables: weather date coverage; CFR range + CFR by sex; Dhaka share of
#     all DMCH admissions by year/season; NB-GLM fit statistics (theta, AIC,
#     residual Ljung-Box); DLNM RRs with 95% CI at the low/90th percentiles
#   - Fig 5 (raw correlation) without p-value stars (not valid under shared
#     seasonality/autocorrelation); Fig 7 surface restricted to observed weeks
#   - Table 7: RMSE / MAE / bias rounded to 2 decimals ONCE (avoids 7.115 -> 7.12)
#   - Use together with Dengue_revision_addon_v4.R for the reviewer sensitivity analyses
#
#  v3 changes relative to v2
#   - Case definition = NS1-positive admission. The records whose DISCHARGE
#     outcome is "Unconfirmed" (outcome not recorded; all NS1-positive) are now
#     INCLUDED in the case counts (they were excluded in v2).
#   - Deaths = CONFIRMED deaths only (a recorded date of death).
#   - New: Diebold-Mariano tests of "with weather" vs "without weather"
#     (feature-set ablation) for every model and horizon, over all test weeks
#     and over epidemic-season weeks (Jul-Dec) only  -> Table 10b
#   - New: forecast metrics for epidemic-season weeks only -> Table 7b
#   - Times New Roman throughout; outputs in "outputs_v3"
#
#  Author workflow (run top-to-bottom; every section is self-contained):
#   0  Settings  (EDIT HERE ONLY)
#   1  Packages, theme, helpers
#   2  Dengue line list: cleaning + QC log
#   3  Climate: cleaning, Tmax/Tmin gap imputation, optional humidity
#   4  Weekly analysis panel (continuous-surveillance window only)
#   5  Descriptive tables & figures
#   6  Climate-dengue association: lagged correlation, pre-whitened CCF,
#      NB-GLM (Tavg x DTR interaction), DLNM exposure-lag-response
#   7  Forecasting data sets (horizons h = 1, 2, 4 weeks)
#   8  Models: Persistence, ARIMAX(DHR), NB-GLM, Elastic Net, Random Forest,
#      XGBoost, SVR, ANN(MLP), LSTM, GRU, Ensemble
#      -> expanding-window refit evaluation on a 52-week hold-out
#   9  Metrics (all weeks + epidemic season), Diebold-Mariano tests,
#      outbreak-threshold alert skill
#  10  Forecast figures, feature-set ablation (+ DM tests), SHAP & PDP
#  11  Maps (study area, DMCH catchment, Dhaka thana case map)
#  12  Run log + session info
#
#  OUTPUT: PNG only (600 dpi, bold large fonts), CSV tables, a run log.
###############################################################################

t_script_start <- Sys.time()

## ============================================================================
## 0  SETTINGS  -  EDIT THESE ONLY
## ============================================================================
WORK_DIR      <- "path/to/your/project_folder"   # EDIT: folder holding the data files
DENGUE_FILE  <- "dengue_clean.csv"        # line list (put inside WORK_DIR)
WEATHER_FILE <- "Weather_data.xlsx"       # BMD daily climate (inside WORK_DIR)
OUT_DIR_NAME <- "outputs_v4"
RUN_FORECAST <- FALSE          # FALSE = skip sections 7-10 (forecast tables stay as in outputs_v3)

# Study population
#  "dhaka_district" = residents of Dhaka district  (PRIMARY analysis)
#  "dhaka_city"     = residents of Dhaka city thanas only (sensitivity)
#  "all_dmch"       = every DMCH admission regardless of residence (sensitivity)
STUDY_AREA          <- "dhaka_district"
# All admissions are NS1-positive. outcome == "Unconfirmed" means the DISCHARGE
# outcome was not recorded, not that dengue was unconfirmed -> keep them (TRUE).
# FALSE reproduces the v2 analysis (220 cases in Mar-Jul 2023 dropped).
INCLUDE_UNCONFIRMED <- TRUE

# Continuous-surveillance window (2021 and 2022 have large reporting gaps;
# zero-filling those gaps would create FALSE zero-case weeks)
START_DATE <- as.Date("2023-01-01")
END_DATE   <- NA               # NA = last complete week covered by weather data

# Forecasting design
HORIZONS      <- c(1, 2, 4)    # weeks ahead (1 = nowcast/short-term; 4 = early warning)
N_TEST_WEEKS  <- 52            # hold-out = last 52 target weeks (covers 2025 season)
REFIT_EVERY   <- 4             # expanding-window refit every 4 weeks (~monthly)
LAG_BINS      <- list(L0_1 = 0:1, L2_3 = 2:3, L4_7 = 4:7, L8_11 = 8:11)  # weeks before origin
MAX_LAG_ASSOC <- 12            # weeks, for correlation / DLNM
SEQ_LEN       <- 8             # look-back window (weeks) for LSTM / GRU
SEASON_MONTHS <- 7:12          # epidemic-season target weeks for season-only metrics

# Optional modules
RUN_DL          <- TRUE        # ANN / LSTM / GRU via 'torch' (no Python needed)
DL_SEEDS        <- 3           # ensemble of seeds per DL model (variance reduction)
DL_MAX_EPOCHS   <- 300
RUN_DLNM        <- TRUE
RUN_MAPS        <- TRUE
USE_NASA_POWER  <- TRUE        # download daily RH2M & WS2M for Dhaka (needs internet)
HUMIDITY_FILE   <- NA          # or path to own BMD humidity CSV with columns: date, rh
NASA_CACHE      <- "outputs_v3/nasa_power_dhaka_daily.csv"   # saved NASA POWER file (relative to WORK_DIR)
GADM_LOCAL_GPKG <- NA          # or path to a local gadm41_BGD.gpkg if download fails
GADM_RDS_DIR    <- "outputs_v3/gadm"   # folder holding gadm41_BGD_2_pk.rds / gadm41_BGD_3_pk.rds (relative to WORK_DIR)

# Figure style
BASE_FONT   <- "Times New Roman"
BASE_SIZE   <- 18
FIG_DPI     <- 600
SHOW_TITLES <- FALSE           # Q1 journals put titles in captions, not on figures

# Coordinates (for maps and NASA POWER)
DMCH_LONLAT <- c(90.3976, 23.7257)   # Dhaka Medical College Hospital
BMD_LONLAT  <- c(90.3792, 23.7780)   # BMD Dhaka (Agargaon) station
SEED <- 123

## ============================================================================
## 1  PACKAGES, THEME, HELPERS
## ============================================================================
core_pkgs <- c("dplyr", "tidyr", "readr", "readxl", "lubridate", "stringr",
               "purrr", "tibble", "ggplot2", "patchwork", "scales", "ragg",
               "zoo", "mgcv", "MASS", "splines", "forecast", "ggrepel", "viridis",
               if (RUN_FORECAST) c("glmnet", "ranger", "xgboost", "e1071"))
opt_pkgs  <- c("dlnm", "torch", "sf", "stringdist", "geodata", "ggspatial",
               "nasapower")
need <- core_pkgs[!core_pkgs %in% rownames(installed.packages())]
if (length(need)) install.packages(need, dependencies = TRUE)
for (p in core_pkgs) suppressPackageStartupMessages(library(p, character.only = TRUE))
has_pkg <- function(p) requireNamespace(p, quietly = TRUE)
select <- dplyr::select; filter <- dplyr::filter; lag <- dplyr::lag

set.seed(SEED)
setwd(WORK_DIR)
OUT <- file.path(WORK_DIR, OUT_DIR_NAME)
FIG <- file.path(OUT, "figures"); TAB <- file.path(OUT, "tables")
for (d in c(OUT, FIG, TAB)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

log_file <- file.path(OUT, "run_log.txt")
cat("Run started:", format(t_script_start), "\n", file = log_file)
logmsg <- function(...) {
  m <- paste0("[", format(Sys.time(), "%H:%M:%S"), "] ", paste0(..., collapse = ""))
  message(m); cat(m, "\n", file = log_file, append = TRUE)
}
section_timer <- function(label) { logmsg("==== ", label, " ===="); Sys.time() }

pal <- c(blue = "#0072B2", orange = "#E69F00", green = "#009E73",
         red = "#D55E00", sky = "#56B4E9", purple = "#CC79A7",
         yellow = "#F0E442", grey = "#7F7F7F", black = "#000000")

theme_q1 <- function(base = BASE_SIZE) {
  theme_bw(base_size = base, base_family = BASE_FONT) +
    theme(text        = element_text(face = "bold", colour = "black"),
          axis.title  = element_text(face = "bold", size = base),
          axis.text   = element_text(face = "bold", size = base * 0.80, colour = "black"),
          plot.title  = element_text(face = "bold", size = base * 1.05),
          plot.tag    = element_text(face = "bold", size = base * 1.2),
          legend.title= element_text(face = "bold", size = base * 0.85),
          legend.text = element_text(face = "bold", size = base * 0.78),
          legend.position = "bottom",
          strip.text  = element_text(face = "bold", size = base * 0.82),
          strip.background = element_rect(fill = "grey92", colour = "black"),
          panel.border = element_rect(colour = "black", fill = NA, linewidth = 1.1),
          panel.grid.minor = element_blank(),
          panel.grid.major = element_line(colour = "grey88", linewidth = 0.4),
          axis.ticks = element_line(colour = "black", linewidth = 0.8))
}
theme_set(theme_q1())
ttl <- function(x) if (SHOW_TITLES) ggtitle(x) else NULL

save_png <- function(p, name, w = 11, h = 7, dpi = FIG_DPI) {
  f <- file.path(FIG, paste0(name, ".png"))
  ggsave(f, p, width = w, height = h, dpi = dpi, device = ragg::agg_png,
         bg = "white", limitsize = FALSE)
  logmsg("  saved figure: ", basename(f))
}
save_tab <- function(df, name) {
  write_excel_csv(df, file.path(TAB, paste0(name, ".csv")))   # UTF-8 BOM: opens cleanly in Excel
  logmsg("  saved table : ", name, ".csv")
}
norm_key <- function(x) str_replace_all(str_to_lower(x), "[^a-z]", "")

## ============================================================================
## 2  DENGUE LINE LIST - CLEANING & QC
## ============================================================================
t0 <- section_timer("2 Dengue line list")
raw <- read_csv(file.path(WORK_DIR, DENGUE_FILE), show_col_types = FALSE,
                col_types = cols(.default = col_character()))
qc <- tibble(step = "Raw records", n = nrow(raw))

# dates: the current clean file is ISO (yyyy-mm-dd); older exports were m/d/yyyy
parse_d <- function(x) {
  x <- str_trim(x); x[x %in% c("", "NA")] <- NA
  iso <- mean(str_detect(x[!is.na(x)], "^\\d{4}-\\d{1,2}-\\d{1,2}")) > 0.9
  suppressWarnings(as.Date(parse_date_time(x, orders = if (iso) "ymd" else c("mdy", "dmy"))))
}

# ---- District harmonisation (spelling variants -> official district) -------
district_dict <- c(
  bagerhat="Bagerhat", bagethat="Bagerhat", baghaihat="Bagerhat", bagherhat="Bagerhat",
  bahgerhat="Bagerhat", bhagerhat="Bagerhat", bagura="Bogura", bogra="Bogura", bogura="Bogura",
  bandarbane="Bandarban", barguna="Barguna", borguna="Barguna", barishal="Barishal",
  birishal="Barishal", borishal="Barishal", bbaria="Brahmanbaria", brahmanbaria="Brahmanbaria",
  bhola="Bhola", bhula="Bhola", vhola="Bhola", vhula="Bhola", bicrompur="Munshiganj",
  bikrampur="Munshiganj", bikrompur="Munshiganj", chadpur="Chandpur", chandpur="Chandpur",
  chnadpur="Chandpur", faridpganj="Chandpur", chapainawabganj="Chapai Nawabganj",
  chapainawaganj="Chapai Nawabganj", chattagram="Chattogram", chattogram="Chattogram",
  chittagong="Chattogram", chawadanga="Chuadanga", chuadanga="Chuadanga", chudanga="Chuadanga",
  shuadanga="Chuadanga", comilla="Cumilla", comillah="Cumilla", cumilla="Cumilla",
  coxbazar="Cox's Bazar", coxsbazar="Cox's Bazar", dhaka="Dhaka", savar="Dhaka", saver="Dhaka",
  dohar="Dhaka", dinajpur="Dinajpur", fani="Feni", feni="Feni", faridpur="Faridpur",
  foridpur="Faridpur", gabindogonj="Gaibandha", gobindaganj="Gaibandha", gaibanda="Gaibandha",
  gaibandha="Gaibandha", sundorgonj="Gaibandha", gazipur="Gazipur", joydebpur="Gazipur",
  gopalganj="Gopalganj", habiganj="Habiganj", habigonj="Habiganj", hobegonj="Habiganj",
  hobigabj="Habiganj", hobiganj="Habiganj", hobigonj="Habiganj", jalokati="Jhalokati",
  jalukathi="Jhalokati", jhalakathi="Jhalokati", jhalokathi="Jhalokati", jhalokati="Jhalokati",
  jamalpur="Jamalpur", tarakandi="Jamalpur", jashore="Jashore", jasore="Jashore",
  jessore="Jashore", josser="Jashore", jossore="Jashore", jhenaida="Jhenaidah",
  jhenaidah="Jhenaidah", jhinaidah="Jhenaidah", joypurhat="Joypurhat", kaukhali="Pirojpur",
  khagrachari="Khagrachhari", khagrachori="Khagrachhari", khulna="Khulna",
  kishergonj="Kishoreganj", kishorgonj="Kishoreganj", voirob="Kishoreganj",
  kurigram="Kurigram", kushtia="Kushtia", kustia="Kushtia", laksmipur="Lakshmipur",
  laxmipur="Lakshmipur", lalmonirhat="Lalmonirhat", madaripur="Madaripur",
  madarpur="Madaripur", magura="Magura", maherpur="Meherpur", meherpur="Meherpur",
  merpur="Meherpur", manikganj="Manikganj", maymonsing="Mymensingh", mymansingh="Mymensingh",
  mymenshing="Mymensingh", mymensingh="Mymensingh", muktagasa="Mymensingh",
  nandail="Mymensingh", eshongonj="Mymensingh", molvibazar="Moulvibazar",
  moulovibazar="Moulvibazar", moulvibazar="Moulvibazar", munshiganj="Munshiganj",
  narail="Narail", norail="Narail", narashindi="Narsingdi", narsingdi="Narsingdi",
  norshindi="Narsingdi", narayangonj="Narayanganj", nareyangonj="Narayanganj",
  rupganj="Narayanganj", shiddikgonj="Narayanganj", sanorga="Narayanganj",
  nator="Natore", natore="Natore", natrokuna="Netrokona", netrokona="Netrokona",
  netrokuna="Netrokona", nauga="Naogaon", nouga="Naogaon", nowga="Naogaon", nowgaon="Naogaon",
  nilphamari="Nilphamari", noakhali="Noakhali", sonaimuri="Noakhali", pabna="Pabna",
  pachoghor="Panchagarh", panchagarh="Panchagarh", panchoghor="Panchagarh",
  panchogur="Panchagarh", patuakhali="Patuakhali", patukhali="Patuakhali",
  potuakhali="Patuakhali", pirojpur="Pirojpur", ferojpur="Pirojpur", rajbari="Rajbari",
  rajshahi="Rajshahi", rajshi="Rajshahi", rangamati="Rangamati", rangpur="Rangpur",
  rongpur="Rangpur", sariatpur="Shariatpur", shariatpur="Shariatpur",
  shariyatpur="Shariatpur", shoriyatpur="Shariatpur", satkhira="Satkhira",
  shatkhira="Satkhira", serajgonj="Sirajganj", sherajganj="Sirajganj", shirajgonj="Sirajganj",
  sirajganj="Sirajganj", sirajgonj="Sirajganj", serpur="Sherpur", sherpur="Sherpur",
  sonamganj="Sunamganj", sonamgonj="Sunamganj", sunamganj="Sunamganj", sunamgonj="Sunamganj",
  sylhet="Sylhet", tangail="Tangail", tangile="Tangail", thakurgaon="Thakurgaon",
  thakurgawn="Thakurgaon", thakurgram="Thakurgaon")
# not assignable (hospital name, "sadar", ambiguous upazila, person name): -> NA
# dmch, sador, tanzila, kaligonj

# Dhaka district upazilas OUTSIDE the city corporations (DNCC/DSCC)
outer_dhaka_regex <- "keran|karan|zinz|jinj|sav|sab|ashul|asul|dohar|nobab|nabab|nawab|dham|damr"

dengue <- raw %>%
  mutate(
    adm_date   = parse_d(d_adm), entry_date = parse_d(d_entry),
    disch_date = parse_d(d_disch), death_date = parse_d(dod),
    # Admission date is closest to symptom onset; register-entry date as fallback
    case_date  = coalesce(adm_date, entry_date),
    age        = suppressWarnings(as.numeric(age)),
    sex        = factor(str_to_upper(str_trim(sex)), levels = c("M", "F"),
                        labels = c("Male", "Female")),
    # age group recomputed from age (0-4 = under 5 years)
    age_group  = cut(age, c(-Inf, 5, 15, 25, 50, Inf), right = FALSE,
                     labels = c("0-4", "5-14", "15-24", "25-49", "50+")),
    district_clean = unname(district_dict[norm_key(district)]),
    upazila_clean  = str_to_title(str_trim(upazila)),
    residence_zone = case_when(
      district_clean != "Dhaka" | is.na(district_clean) ~ "Outside Dhaka district",
      str_detect(norm_key(upazila), outer_dhaka_regex)   ~ "Dhaka district (outside city)",
      is.na(upazila) | norm_key(upazila) %in% c("no", "dmch", "dhaka", "sador", "sadar", "") ~
        "Dhaka district (thana unknown)",
      TRUE ~ "Dhaka city"),
    outcome_raw = str_trim(outcome),
    # CONFIRMED deaths only: a recorded date of death
    outcome    = case_when(
      !is.na(death_date)                          ~ "Died",
      outcome_raw == "Died" & !is.na(disch_date)  ~ "Recovered/Discharged",
      outcome_raw == "Died"                       ~ "Unconfirmed",
      outcome_raw == "Unconfirmed"                ~ "Unconfirmed",
      TRUE                                        ~ "Recovered/Discharged"),
    died       = as.integer(outcome == "Died"),
    los_days   = as.numeric(disch_date - adm_date),
    los_days   = if_else(los_days < 0 | los_days > 60, NA_real_, los_days)
  )

qc <- bind_rows(qc, tibble(step = "Unparseable case date", n = sum(is.na(dengue$case_date))))
dengue <- dengue %>% filter(!is.na(case_date))
n_before <- nrow(dengue)
dengue <- dengue %>% distinct(name, age, sex, case_date, district, .keep_all = TRUE)
qc <- bind_rows(qc, tibble(step = "Duplicate records removed", n = n_before - nrow(dengue)))
qc <- bind_rows(qc,
                tibble(step = "Negative/implausible LOS set to NA (>60 d or <0)",
                       n = sum(!is.na(dengue$disch_date) & !is.na(dengue$adm_date) & is.na(dengue$los_days))),
                tibble(step = "District not assignable", n = sum(is.na(dengue$district_clean))),
                tibble(step = "Labelled 'Died' without a date of death (not counted as deaths)",
                       n = sum(dengue$outcome_raw == "Died" & is.na(dengue$death_date))),
                tibble(step = "Confirmed deaths (date of death recorded)", n = sum(dengue$died)),
                tibble(step = "Discharge outcome not recorded ('Unconfirmed'; NS1-positive)",
                       n = sum(dengue$outcome == "Unconfirmed")))

# names are personal identifiers: drop immediately after de-duplication
dengue <- dengue %>% select(-name, -font_rgb)

unmatched_districts <- dengue %>% filter(is.na(district_clean)) %>% count(district, sort = TRUE)
save_tab(unmatched_districts, "QC_unmatched_district_names")
save_tab(dengue %>% count(residence_zone), "QC_residence_zone_counts")

# ---- monthly record coverage (justifies the analysis window) ----------------
coverage <- dengue %>% count(month = floor_date(case_date, "month")) %>%
  right_join(tibble(month = seq(floor_date(min(dengue$case_date), "month"),
                                floor_date(max(dengue$case_date), "month"), "month")),
             by = "month") %>%
  mutate(n = replace_na(n, 0L), in_window = month >= floor_date(START_DATE, "month"))
p_cov <- ggplot(coverage, aes(month, n, fill = in_window)) +
  geom_col(colour = "black", linewidth = 0.2) +
  geom_vline(xintercept = START_DATE, linetype = "dashed", linewidth = 1, colour = pal["red"]) +
  scale_fill_manual(values = c(`TRUE` = unname(pal["blue"]), `FALSE` = "grey70"),
                    labels = c(`TRUE` = "Used (continuous surveillance)",
                               `FALSE` = "Excluded (incomplete reporting)"), name = NULL) +
  scale_x_date(date_breaks = "6 months", date_labels = "%b\n%Y", expand = c(0.01, 0)) +
  labs(x = NULL, y = "DMCH dengue admissions per month") + ttl("Data coverage")
save_png(p_cov, "FigS1_data_coverage_monthly", w = 13, h = 6.5)

# ---- apply study population ----------------------------------------------------
dengue_all <- dengue
if (!INCLUDE_UNCONFIRMED) dengue <- dengue %>% filter(outcome != "Unconfirmed")
dengue <- switch(STUDY_AREA,
                 dhaka_district = dengue %>% filter(district_clean == "Dhaka"),
                 dhaka_city     = dengue %>% filter(residence_zone == "Dhaka city"),
                 all_dmch       = dengue,
                 stop("Unknown STUDY_AREA"))
qc <- bind_rows(qc, tibble(step = paste0("Records in study population (", STUDY_AREA,
                                         ", all years, unconfirmed outcome ",
                                         if (INCLUDE_UNCONFIRMED) "included" else "excluded", ")"),
                           n = nrow(dengue)))
logmsg("Study population '", STUDY_AREA, "': ", nrow(dengue), " records (unconfirmed-outcome ",
       if (INCLUDE_UNCONFIRMED) "included" else "excluded", ")")

## ============================================================================
## 3  CLIMATE - CLEANING, IMPUTATION, OPTIONAL HUMIDITY
## ============================================================================
t0 <- section_timer("3 Climate data")
wx_raw <- read_excel(file.path(WORK_DIR, WEATHER_FILE), col_names = FALSE,
                     col_types = "text", .name_repair = "minimal")
hdr_row <- which(str_to_lower(str_trim(wx_raw[[1]])) == "station")[1]
names(wx_raw) <- c("station", "year", "month", "day", "tmax", "tmin", "tavg", "rain")[seq_len(ncol(wx_raw))]
wx_raw <- wx_raw[(hdr_row + 1):nrow(wx_raw), ] %>% filter(!is.na(year))

wx <- wx_raw %>%
  mutate(across(c(year, month, day), ~ as.integer(as.numeric(.x))),
         date = make_date(year, month, day),
         tmax = as.numeric(tmax), tmin = as.numeric(tmin), tavg = as.numeric(tavg),
         rain_trace = str_detect(str_to_lower(rain), "^tr"),
         rain = suppressWarnings(as.numeric(rain)),
         rain = if_else(rain_trace, 0.05, rain))       # trace (<0.1 mm) coded 0.05 mm
qc_wx <- tibble(
  item = c("Rows in file", "Invalid calendar dates removed (e.g. 29-Feb in non-leap year)",
           "Duplicated dates removed", "Trace rainfall ('Tr') recoded 0.05 mm",
           "Missing Tmax/Tmin (imputed)", "Missing rainfall"),
  n = c(nrow(wx), sum(is.na(wx$date)), NA, sum(wx$rain_trace, na.rm = TRUE),
        sum(is.na(wx$tmax) | is.na(wx$tmin)), sum(is.na(wx$rain))))
wx <- wx %>% filter(!is.na(date))
qc_wx$n[3] <- sum(duplicated(wx$date)); wx <- wx %>% distinct(date, .keep_all = TRUE) %>% arrange(date)
wx <- tibble(date = seq(min(wx$date), max(wx$date), "day")) %>% left_join(wx, by = "date")

# ---- DTR imputation (Tmax/Tmin missing Aug-Dec 2024; Tavg = (Tmax+Tmin)/2 is
#      complete) ; DTR ~ seasonal cycle + same-day & previous-day rainfall -------
wx <- wx %>% mutate(rain = replace_na(rain, 0), dtr = tmax - tmin,
                    doy = yday(date), lrain = log1p(rain), lrain1 = lag(lrain, default = 0))
obs <- wx %>% filter(!is.na(dtr))
dtr_gam <- gam(dtr ~ s(doy, bs = "cc", k = 12) + s(lrain, k = 5) + s(lrain1, k = 5),
               data = obs, knots = list(doy = c(0.5, 366.5)))
# honest validation: hide Aug-Dec 2023, refit, predict
val_mask <- obs$date >= as.Date("2023-08-01") & obs$date <= as.Date("2023-12-31")
dtr_val  <- gam(formula(dtr_gam), data = obs[!val_mask, ], knots = list(doy = c(0.5, 366.5)))
val_pred <- predict(dtr_val, obs[val_mask, ])
dtr_val_stats <- tibble(
  metric = c("RMSE_DTR", "MAE_DTR", "RMSE_Tmax", "Bias_DTR", "R2_model"),
  value  = c(sqrt(mean((obs$dtr[val_mask] - val_pred)^2)),
             mean(abs(obs$dtr[val_mask] - val_pred)),
             sqrt(mean(((obs$dtr[val_mask] - val_pred) / 2)^2)),
             mean(val_pred - obs$dtr[val_mask]), summary(dtr_gam)$r.sq))
save_tab(dtr_val_stats, "QC_DTR_imputation_validation_AugDec2023")
wx <- wx %>% mutate(imputed = is.na(dtr),
                    dtr  = if_else(imputed, as.numeric(predict(dtr_gam, wx)), dtr),
                    tmax = if_else(imputed, tavg + dtr / 2, tmax),
                    tmin = if_else(imputed, tavg - dtr / 2, tmin))
save_tab(qc_wx, "QC_weather")
save_tab(tibble(first_date = min(wx$date), last_date = max(wx$date),
                rows_in_file = qc_wx$n[1], invalid_dates_removed = qc_wx$n[2],
                daily_rows_after_cleaning = nrow(wx),
                last_complete_ISO_week_ends = floor_date(max(wx$date) + 1, "week", week_start = 1) - 1,
                days_after_last_complete_week = as.numeric(max(wx$date) - (floor_date(max(wx$date) + 1, "week", week_start = 1) - 1))),
         "QC_weather_date_coverage")

# ---- optional humidity / wind -------------------------------------------------
wx$rh <- NA_real_; wx$ws <- NA_real_
if (!is.na(HUMIDITY_FILE) && file.exists(HUMIDITY_FILE)) {
  h <- read_csv(HUMIDITY_FILE, show_col_types = FALSE) %>% mutate(date = as.Date(date))
  wx <- wx %>% select(-rh) %>% left_join(h %>% select(date, rh), by = "date")
  logmsg("Humidity loaded from HUMIDITY_FILE")
} else if (USE_NASA_POWER && (file.exists(file.path(WORK_DIR, NASA_CACHE)) || has_pkg("nasapower"))) {
  cache <- file.path(WORK_DIR, NASA_CACHE)   # re-use the v3 download -> identical humidity/wind
  np <- tryCatch({
    if (file.exists(cache)) read_csv(cache, show_col_types = FALSE) else {
      z <- nasapower::get_power(community = "ag", lonlat = BMD_LONLAT,
                                pars = c("RH2M", "WS2M"), temporal_api = "daily",
                                dates = c(as.character(min(wx$date)), as.character(max(wx$date))))
      z <- z %>% transmute(date = as.Date(YYYYMMDD), rh = RH2M, ws = WS2M)
      write_csv(z, cache); z }
  }, error = function(e) { logmsg("NASA POWER unavailable: ", conditionMessage(e)); NULL })
  if (!is.null(np)) {
    np <- np %>% mutate(across(c(rh, ws), ~ if_else(.x < -900, NA_real_, .x)))
    wx <- wx %>% select(-rh, -ws) %>% left_join(np, by = "date")
    logmsg("NASA POWER RH2M / WS2M merged")
  }
}
HAS_RH <- sum(!is.na(wx$rh)) > 0.9 * nrow(wx)
HAS_WS <- sum(!is.na(wx$ws)) > 0.9 * nrow(wx)
if (HAS_RH) wx$rh <- zoo::na.approx(wx$rh, na.rm = FALSE, rule = 2)
if (HAS_WS) wx$ws <- zoo::na.approx(wx$ws, na.rm = FALSE, rule = 2)

p_imp <- ggplot(wx %>% filter(date >= as.Date("2024-01-01"), date <= as.Date("2025-03-31")),
                aes(date)) +
  geom_line(aes(y = tmax, colour = "Tmax"), linewidth = 0.7) +
  geom_line(aes(y = tmin, colour = "Tmin"), linewidth = 0.7) +
  geom_line(aes(y = tavg, colour = "Tavg"), linewidth = 0.7) +
  annotate("rect", xmin = as.Date("2024-08-01"), xmax = as.Date("2024-12-31"),
           ymin = -Inf, ymax = Inf, alpha = 0.12, fill = pal["red"]) +
  annotate("text", x = as.Date("2024-10-15"), y = 39, label = "Tmax/Tmin reconstructed",
           fontface = "bold", size = 5.5, family = BASE_FONT) +
  scale_colour_manual(values = c(Tmax = unname(pal["red"]), Tavg = "black", Tmin = unname(pal["blue"])),
                      name = NULL) +
  labs(x = NULL, y = "Temperature (\u00B0C)") + ttl("Temperature gap reconstruction")
save_png(p_imp, "FigS2_temperature_gap_imputation", w = 13, h = 6.5)

## ============================================================================
## 4  WEEKLY ANALYSIS PANEL
## ============================================================================
t0 <- section_timer("4 Weekly panel")
wx_week <- wx %>%
  mutate(week = floor_date(date, "week", week_start = 1)) %>%
  group_by(week) %>%
  summarise(n_days = n(),
            tavg = mean(tavg), tmax = mean(tmax), tmin = mean(tmin), dtr = mean(dtr),
            rain = sum(rain), rain_days = sum(rain >= 1),
            rh = if (HAS_RH) mean(rh) else NA_real_,
            ws = if (HAS_WS) mean(ws) else NA_real_,
            imputed_days = sum(imputed), .groups = "drop") %>%
  filter(n_days == 7)

if (is.na(END_DATE)) END_DATE <- max(wx_week$week) + 6
win_start <- floor_date(START_DATE, "week", week_start = 1)
if (win_start < START_DATE) win_start <- win_start + 7
win_end_week <- floor_date(END_DATE, "week", week_start = 1)
if (win_end_week + 6 > END_DATE) win_end_week <- win_end_week - 7

case_week <- dengue %>%
  mutate(week = floor_date(case_date, "week", week_start = 1)) %>%
  count(week, name = "cases")
death_week <- dengue %>% mutate(week = floor_date(case_date, "week", week_start = 1)) %>%
  group_by(week) %>% summarise(deaths = sum(died), .groups = "drop")

panel <- wx_week %>%
  left_join(case_week, by = "week") %>% left_join(death_week, by = "week") %>%
  mutate(in_window = week >= win_start & week <= win_end_week,
         # zero-fill ONLY inside the continuous-surveillance window
         cases  = if_else(in_window, replace_na(cases, 0L), NA_integer_),
         deaths = if_else(in_window, replace_na(deaths, 0L), NA_integer_),
         year = isoyear(week), isoweek = isoweek(week),
         sin1 = sin(2 * pi * isoweek / 52.18), cos1 = cos(2 * pi * isoweek / 52.18),
         sin2 = sin(4 * pi * isoweek / 52.18), cos2 = cos(4 * pi * isoweek / 52.18),
         lcases = log1p(cases)) %>%
  arrange(week)
panel$idx <- seq_len(nrow(panel))
pw <- panel %>% filter(in_window)
save_tab(panel, "weekly_panel_full")
logmsg("Analysis window: ", win_start, " to ", win_end_week + 6, " | ", nrow(pw),
       " weeks | cases = ", sum(pw$cases))

clim_vars_all <- c("tavg", "tmax", "tmin", "dtr", "rain", "rain_days",
                   if (HAS_RH) "rh", if (HAS_WS) "ws")
clim_vars_ml  <- c("tavg", "dtr", "rain", "rain_days", if (HAS_RH) "rh", if (HAS_WS) "ws")
var_labels <- c(tavg = "Mean temperature (\u00B0C)", tmax = "Max temperature (\u00B0C)",
                tmin = "Min temperature (\u00B0C)", dtr = "Diurnal temp. range (\u00B0C)",
                rain = "Weekly rainfall (mm)", rain_days = "Rainy days (\u22651 mm)",
                rh = "Relative humidity (%)", ws = "Wind speed (m/s)")

## ============================================================================
## 5  DESCRIPTIVE TABLES & FIGURES
## ============================================================================
t0 <- section_timer("5 Descriptive")
dwin <- dengue %>% filter(case_date >= win_start, case_date <= win_end_week + 6)
qc <- bind_rows(qc, tibble(step = "Records used in time-series models (window)", n = nrow(dwin)),
                tibble(step = "  of which discharge outcome 'Unconfirmed'",
                       n = sum(dwin$outcome == "Unconfirmed")))
save_tab(qc, "QC_line_list_flow")

pct <- function(x, tot) sprintf("%d (%.1f%%)", x, 100 * x / tot)
tab1 <- function(d) {
  N <- nrow(d)
  bind_rows(
    tibble(Characteristic = "Admissions, n", Value = as.character(N)),
    tibble(Characteristic = "Age, median (IQR), years",
           Value = sprintf("%.0f (%.0f\u2013%.0f)", median(d$age, na.rm = TRUE),
                           quantile(d$age, .25, na.rm = TRUE), quantile(d$age, .75, na.rm = TRUE))),
    d %>% count(age_group) %>% transmute(Characteristic = paste0("Age group: ", age_group), Value = pct(n, N)),
    d %>% count(sex) %>% transmute(Characteristic = paste0("Sex: ", sex), Value = pct(n, N)),
    d %>% count(Characteristic = paste0("Residence: ", residence_zone)) %>% transmute(Characteristic, Value = pct(n, N)),
    d %>% count(Characteristic = paste0("Discharge outcome: ", outcome)) %>% transmute(Characteristic, Value = pct(n, N)),
    tibble(Characteristic = "Confirmed deaths (case-fatality)", Value = pct(sum(d$died), N)),
    tibble(Characteristic = "Length of stay, median (IQR), days",
           Value = sprintf("%.0f (%.0f\u2013%.0f)", median(d$los_days, na.rm = TRUE),
                           quantile(d$los_days, .25, na.rm = TRUE), quantile(d$los_days, .75, na.rm = TRUE))))
}
T1 <- tab1(dwin) %>% rename(Overall = Value)
for (yy in sort(unique(year(dwin$case_date)))) {
  T1 <- T1 %>% left_join(tab1(filter(dwin, year(case_date) == yy)) %>%
                           rename(!!as.character(yy) := Value), by = "Characteristic")
}
save_tab(T1, "Table1_patient_characteristics")

# ---- CFR range and CFR by sex (exact 95% CI) - reviewer comments c32, c59, c62 ----
ci_txt <- function(x, n) { b <- binom.test(x, n)$conf.int
  sprintf("%d/%d = %.2f%% (95%% CI %.2f-%.2f)", x, n, 100 * x / n, 100 * b[1], 100 * b[2]) }
N_w <- nrow(dwin); D_w <- sum(dwin$died)
n_undated <- sum(dwin$outcome_raw == "Died" & is.na(dwin$death_date))
n_unknown <- sum(dwin$outcome == "Unconfirmed")
save_tab(tibble(
  measure = c("Admissions in window", "Confirmed deaths (date of death recorded)",
              "Labelled 'Died' without a date of death", "Discharge outcome not recorded",
              "CFR: confirmed deaths / all admissions (lower bound)",
              "CFR: confirmed deaths / admissions with known outcome",
              "CFR: confirmed + undated 'Died' / all admissions (upper bound)",
              "CFR: women", "CFR: men"),
  value = c(N_w, D_w, n_undated, n_unknown, ci_txt(D_w, N_w), ci_txt(D_w, N_w - n_unknown),
            ci_txt(D_w + n_undated, N_w),
            ci_txt(sum(dwin$died[dwin$sex %in% "Female"]), sum(dwin$sex %in% "Female")),
            ci_txt(sum(dwin$died[dwin$sex %in% "Male"]), sum(dwin$sex %in% "Male")))),
  "TableS_CFR_range_and_by_sex")

# ---- Dhaka-resident share of ALL DMCH admissions (reviewer comment c23) ----------
share <- dengue_all %>% filter(case_date >= win_start, case_date <= win_end_week + 6) %>%
  mutate(year = year(case_date),
         period = if_else(month(case_date) %in% SEASON_MONTHS, "Jul-Dec (epidemic season)", "Jan-Jun")) %>%
  group_by(year, period) %>%
  summarise(all_DMCH = n(), dhaka_district = sum(district_clean %in% "Dhaka"), .groups = "drop") %>%
  mutate(share_pct = round(100 * dhaka_district / all_DMCH, 1))
save_tab(share, "TableS_Dhaka_share_of_DMCH_admissions")
wk_share <- dengue_all %>% filter(case_date >= win_start, case_date <= win_end_week + 6) %>%
  mutate(week = floor_date(case_date, "week", week_start = 1)) %>%
  group_by(week) %>% summarise(all_DMCH = n(), dhaka = sum(district_clean %in% "Dhaka"), .groups = "drop")
logmsg("Weekly Dhaka vs all-DMCH admissions: Spearman r = ",
       round(cor(wk_share$dhaka, wk_share$all_DMCH, method = "spearman"), 3),
       " | overall Dhaka share = ", round(100 * sum(wk_share$dhaka) / sum(wk_share$all_DMCH), 1), "%")

T2 <- pw %>% select(cases, all_of(clim_vars_all)) %>%
  pivot_longer(everything()) %>% group_by(Variable = name) %>%
  summarise(Mean = mean(value, na.rm = TRUE), SD = sd(value, na.rm = TRUE),
            Min = min(value, na.rm = TRUE), P25 = quantile(value, .25, na.rm = TRUE),
            Median = median(value, na.rm = TRUE), P75 = quantile(value, .75, na.rm = TRUE),
            Max = max(value, na.rm = TRUE), .groups = "drop") %>%
  mutate(across(where(is.numeric), ~ round(.x, 2)))
save_tab(T2, "Table2_weekly_cases_climate_summary")

# ---- Fig 2: epidemic curve + climate (stacked panels) ------------------------
xs <- scale_x_date(date_breaks = "3 months", date_labels = "%b\n%Y", expand = c(0.01, 0))
pA <- ggplot(pw, aes(week, cases)) + geom_col(fill = pal["red"], colour = "black", linewidth = 0.15) +
  labs(x = NULL, y = "Weekly\nadmissions", tag = "A") + xs +
  theme(axis.text.x = element_blank())
pB <- ggplot(pw, aes(week)) +
  geom_ribbon(aes(ymin = tmin, ymax = tmax), fill = pal["orange"], alpha = 0.35) +
  geom_line(aes(y = tavg), linewidth = 1, colour = pal["red"]) +
  labs(x = NULL, y = "Temperature\n(\u00B0C)", tag = "B") + xs + theme(axis.text.x = element_blank())
pC <- ggplot(pw, aes(week, rain)) + geom_col(fill = pal["blue"], colour = NA) +
  labs(x = NULL, y = "Rainfall\n(mm/week)", tag = "C") + xs
fig2 <- if (HAS_RH) {
  pC2 <- ggplot(pw, aes(week, rh)) + geom_line(colour = pal["green"], linewidth = 1) +
    labs(x = NULL, y = "RH (%)", tag = "D") + xs
  (pA / pB / (pC + theme(axis.text.x = element_blank())) / pC2)
} else (pA / pB / pC)
save_png(fig2, "Fig2_weekly_cases_and_climate", w = 14, h = if (HAS_RH) 13 else 11)

# ---- Fig 3: seasonality ---------------------------------------------------------
mon <- dwin %>% count(year = year(case_date), month = month(case_date, label = TRUE))
p3a <- ggplot(mon, aes(month, n, group = factor(year), colour = factor(year))) +
  geom_line(linewidth = 1.3) + geom_point(size = 3) +
  scale_colour_viridis_d(end = 0.9, name = "Year") +
  labs(x = NULL, y = "Monthly admissions", tag = "A")
wxm <- wx %>% filter(date >= win_start, date <= win_end_week + 6) %>%
  group_by(month = month(date, label = TRUE)) %>%
  summarise(tavg = mean(tavg), rain = sum(rain) / n_distinct(year(date)), .groups = "drop")
sf_ <- max(wxm$rain) / max(wxm$tavg)
p3b <- ggplot(wxm, aes(month)) +
  geom_col(aes(y = rain), fill = pal["sky"], colour = "black") +
  geom_line(aes(y = tavg * sf_, group = 1), colour = pal["red"], linewidth = 1.4) +
  geom_point(aes(y = tavg * sf_), colour = pal["red"], size = 3) +
  scale_y_continuous("Mean monthly rainfall (mm)",
                     sec.axis = sec_axis(~ . / sf_, name = "Mean temperature (\u00B0C)")) +
  labs(x = NULL, tag = "B")
save_png(p3a / p3b, "Fig3_seasonality_cases_climate", w = 12, h = 11)

# ---- Fig 4: demographics (confirmed deaths) ----------------------------------------
p4a <- dwin %>% filter(!is.na(age_group), !is.na(sex)) %>% count(age_group, sex) %>%
  mutate(n = if_else(sex == "Male", -n, n)) %>%
  ggplot(aes(age_group, n, fill = sex)) + geom_col(colour = "black", width = 0.75) +
  coord_flip() + scale_y_continuous(labels = function(x) comma(abs(x))) +
  scale_fill_manual(values = c(Male = unname(pal["blue"]), Female = unname(pal["red"])), name = NULL) +
  labs(x = "Age group (years)", y = "Admissions", tag = "A")
p4b <- dwin %>% filter(!is.na(age_group)) %>% group_by(age_group) %>%
  summarise(cfr = 100 * mean(died), n = n(),
            lo = 100 * binom.test(sum(died), n())$conf.int[1],
            hi = 100 * binom.test(sum(died), n())$conf.int[2], .groups = "drop") %>%
  ggplot(aes(age_group, cfr)) + geom_col(fill = pal["purple"], colour = "black", width = 0.7) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.25, linewidth = 0.9) +
  labs(x = "Age group (years)", y = "Case-fatality (%)", tag = "B")
save_png(p4a | p4b, "Fig4_age_sex_and_case_fatality", w = 15, h = 7)

## ============================================================================
## 6  CLIMATE-DENGUE ASSOCIATION
## ============================================================================
t0 <- section_timer("6 Association analyses")
# ---- 6.1 lag-specific Spearman correlation heatmap (lag 0..12 weeks) --------
lagcor <- expand_grid(var = clim_vars_all, lag = 0:MAX_LAG_ASSOC) %>%
  mutate(res = map2(var, lag, function(v, L) {
    x <- lag(panel[[v]], L)[panel$in_window]; y <- panel$cases[panel$in_window]
    ct <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
    tibble(rho = unname(ct$estimate), p = ct$p.value)
  })) %>% unnest(res) %>%
  mutate(sig = case_when(p < 0.001 ~ "***", p < 0.01 ~ "**", p < 0.05 ~ "*", TRUE ~ ""),
         # p-values kept in the table but NOT shown on the figure: they are not valid
         # under shared seasonality and autocorrelation (reviewer comment c69)
         label = sprintf("%.2f", rho), var_lab = factor(var_labels[var], levels = rev(var_labels[clim_vars_all])))
save_tab(lagcor, "Table3_lagged_spearman_correlation")
p5 <- ggplot(lagcor, aes(factor(lag), var_lab, fill = rho)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = label), fontface = "bold", size = 4.3, family = BASE_FONT) +
  scale_fill_gradient2(low = pal["blue"], mid = "white", high = pal["red"], midpoint = 0,
                       limits = c(-1, 1), name = expression(bold(Spearman ~ rho))) +
  labs(x = "Lag (weeks)", y = NULL) +
  theme(legend.key.width = unit(2.5, "cm")) + ttl("Lagged correlation")
save_png(p5, "Fig5_lagged_correlation_heatmap", w = 15, h = 7.5)

# ---- 6.2 pre-whitened cross-correlation (removes shared seasonality/AR) ---------
prewhite_ccf <- function(x, y, lag.max = MAX_LAG_ASSOC) {
  ok <- complete.cases(x, y); x <- x[ok]; y <- y[ok]
  fit <- auto.arima(x, seasonal = FALSE)
  xw <- residuals(fit)
  yw <- residuals(Arima(y, model = fit))  # filter y with the x-model
  cc <- ccf(xw, yw, lag.max = lag.max, plot = FALSE, na.action = na.pass)
  # R's ccf(x,y) at lag k estimates cor(x[t+k], y[t]); negative k = x leads y
  tibble(lag = -cc$lag[, 1, 1], ccf = cc$acf[, 1, 1], ci = 1.96 / sqrt(length(xw)))
}
pw_idx <- which(panel$in_window)
pre <- map_dfr(clim_vars_all, function(v) {
  x <- panel[[v]][pw_idx]; y <- panel$lcases[pw_idx]
  prewhite_ccf(x, y) %>% mutate(var = v)
}) %>% filter(lag >= 0) %>% mutate(var_lab = factor(var_labels[var], levels = var_labels[clim_vars_all]),
                                   sig = abs(ccf) > ci)
save_tab(pre, "TableS_prewhitened_ccf")
p6 <- ggplot(pre, aes(lag, ccf, fill = sig)) +
  geom_hline(yintercept = 0) +
  geom_hline(aes(yintercept = ci), linetype = "dashed", colour = pal["blue"], linewidth = 0.8) +
  geom_hline(aes(yintercept = -ci), linetype = "dashed", colour = pal["blue"], linewidth = 0.8) +
  geom_col(colour = "black", width = 0.7) +
  facet_wrap(~ var_lab, ncol = 2) +
  scale_fill_manual(values = c(`TRUE` = unname(pal["red"]), `FALSE` = "grey75"),
                    labels = c(`TRUE` = "Significant (95%)", `FALSE` = "Not significant"), name = NULL) +
  scale_x_continuous(breaks = 0:MAX_LAG_ASSOC) +
  labs(x = "Lag (weeks; climate leads dengue)", y = "Pre-whitened CCF")
save_png(p6, "Fig6_prewhitened_cross_correlation", w = 14, h = 4 * ceiling(length(clim_vars_all) / 2))

# ---- 6.3 NB-GLM: Tavg x DTR interaction (Sharmin et al. 2015 design) ---------
lagmean <- function(x, lags) rowMeans(matrix(sapply(lags, function(L) lag(x, L)), nrow = length(x)))
panel <- panel %>% mutate(
  tavg_L2_5 = lagmean(tavg, 2:5), dtr_L2_5 = lagmean(dtr, 2:5),
  rain_L2_5 = lagmean(rain, 2:5), rain_L6_9 = lagmean(rain, 6:9),
  lcases_l1 = lag(lcases, 1), time_idx = idx)
nbdat <- panel %>% filter(in_window) %>% drop_na(tavg_L2_5, dtr_L2_5, rain_L2_5, lcases_l1)
nbdat <- nbdat %>% mutate(tavg_c = tavg_L2_5 - mean(tavg_L2_5), dtr_c = dtr_L2_5 - mean(dtr_L2_5),
                          rain10 = rain_L2_5 / 10, rain10b = rain_L6_9 / 10)
nb_int <- glm.nb(cases ~ tavg_c * dtr_c + rain10 + rain10b + sin1 + cos1 + lcases_l1 +
                   ns(time_idx, df = 3), data = nbdat)
nb_noint <- update(nb_int, . ~ . - tavg_c:dtr_c)
lrt <- anova(nb_noint, nb_int)
irr <- tibble(term = names(coef(nb_int)), est = coef(nb_int),
              se = sqrt(diag(vcov(nb_int)))) %>%
  mutate(IRR = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se),
         p = 2 * pnorm(-abs(est / se))) %>% filter(!str_detect(term, "ns\\(|Intercept"))
irr <- irr %>% mutate(across(c(IRR, lo, hi), ~ round(.x, 3)), p = signif(p, 3))
save_tab(bind_rows(irr, tibble(term = "LRT interaction p-value",
                               p = signif(lrt$`Pr(Chi)`[2], 3))), "Table4_NBGLM_Tavg_DTR_interaction_IRR")
nb_pr <- residuals(nb_int, type = "pearson")
save_tab(tibble(weeks_analysed = nrow(nbdat), theta = round(nb_int$theta, 3), theta_se = round(nb_int$SE.theta, 3),
                AIC = round(AIC(nb_int), 1), AIC_without_interaction = round(AIC(nb_noint), 1),
                residual_LjungBox_p_lag8 = signif(Box.test(nb_pr, lag = 8, type = "Ljung-Box")$p.value, 3),
                residual_LjungBox_p_lag26 = signif(Box.test(nb_pr, lag = 26, type = "Ljung-Box")$p.value, 3)),
         "Table4b_NBGLM_fit_statistics")
grid <- expand_grid(tavg_c = seq(min(nbdat$tavg_c), max(nbdat$tavg_c), length = 120),
                    dtr_c  = seq(min(nbdat$dtr_c),  max(nbdat$dtr_c),  length = 120))
b <- coef(nb_int)
grid <- grid %>% mutate(logRR = b["tavg_c"] * tavg_c + b["dtr_c"] * dtr_c + b["tavg_c:dtr_c"] * tavg_c * dtr_c,
                        RR = exp(logRR), tavg = tavg_c + mean(nbdat$tavg_L2_5), dtr = dtr_c + mean(nbdat$dtr_L2_5))
# show the surface only inside the convex hull of observed weeks (reviewer comment c73)
in_hull <- function(px, py, vx, vy) {          # ray-casting point-in-polygon
  inside <- rep(FALSE, length(px)); j <- length(vx)
  for (i in seq_along(vx)) {
    inside <- xor(inside, ((vy[i] > py) != (vy[j] > py)) &
                    (px < (vx[j] - vx[i]) * (py - vy[i]) / (vy[j] - vy[i]) + vx[i])); j <- i
  }
  inside
}
hull <- chull(nbdat$tavg_L2_5, nbdat$dtr_L2_5)
grid <- grid %>% filter(in_hull(tavg, dtr, nbdat$tavg_L2_5[hull], nbdat$dtr_L2_5[hull]))
p7 <- ggplot(grid, aes(tavg, dtr)) + geom_raster(aes(fill = log2(RR)), interpolate = TRUE) +
  geom_contour(aes(tavg, dtr, z = RR), inherit.aes = FALSE, colour = "black", linewidth = 0.4,
               breaks = c(0.5, 0.75, 1, 1.5, 2, 3)) +
  geom_point(data = nbdat, aes(tavg_L2_5, dtr_L2_5), inherit.aes = FALSE, size = 1.8, shape = 21, fill = "white") +
  scale_fill_gradient2(low = pal["blue"], mid = "white", high = pal["red"], midpoint = 0,
                       breaks = log2(c(0.25, 0.5, 0.75, 1, 1.5, 2, 4)),
                       labels = function(b) signif(2^b, 2), name = "Relative risk") +
  labs(x = "Mean temperature, lag 2\u20135 weeks (\u00B0C)", y = "Mean DTR, lag 2\u20135 weeks (\u00B0C)") +
  theme(legend.key.width = unit(2.5, "cm"))
save_png(p7, "Fig7_NBGLM_temperature_DTR_interaction_surface", w = 11, h = 9)

# ---- 6.4 DLNM exposure-lag-response ------------------------------------------
dlnm_ok <- FALSE
if (RUN_DLNM && has_pkg("dlnm")) {
  library(dlnm)
  dres <- tryCatch({
    rng  <- (min(pw_idx) - MAX_LAG_ASSOC):max(pw_idx)
    dd   <- panel[rng, ]
    # knots at quantiles of the exposure (for rainfall: of rainy weeks, as many weeks are dry)
    mk_cb <- function(x) crossbasis(x, lag = MAX_LAG_ASSOC,
                                    argvar = list(fun = "ns", knots = quantile(x[x > 0], c(1, 2) / 3, na.rm = TRUE)),
                                    arglag = list(fun = "ns", knots = logknots(MAX_LAG_ASSOC, 2)))
    cb_t <- mk_cb(dd$tavg); cb_r <- mk_cb(dd$rain)
    cb_h <- if (HAS_RH) mk_cb(dd$rh) else NULL
    keep <- dd$in_window
    dd$use <- keep & !is.na(lag(dd$lcases, 1))
    # Seasonality is carried by the climate cross-bases themselves; adding Fourier
    # terms made the temperature basis nearly collinear with season (unstable,
    # implausible RR) in model checks. Long-term trend: ns(time, ~1 df / year);
    # residual autocorrelation: log(cases, t-1) (as in Sharmin et al. 2015).
    df_trend <- max(2, round(sum(keep) / 52))
    fml <- if (HAS_RH) cases ~ cb_t + cb_r + cb_h + ns(idx, df = df_trend) + lcases_l1
    else        cases ~ cb_t + cb_r + ns(idx, df = df_trend) + lcases_l1
    dd$lcases_l1 <- lag(dd$lcases, 1)
    mod <- glm(fml, data = dd, family = quasipoisson(), subset = use, na.action = na.exclude)
    list(mod = mod, cb = list(tavg = cb_t, rain = cb_r, rh = cb_h),
         cbname = c(tavg = "cb_t", rain = "cb_r", rh = "cb_h"), dd = dd)
  }, error = function(e) { logmsg("DLNM failed: ", conditionMessage(e)); NULL })
  if (!is.null(dres)) {
    dlnm_ok <- TRUE
    dl_vars <- c("tavg", "rain", if (HAS_RH) "rh")
    dl_tab <- list(); er_list <- list(); lr_list <- list(); ct_list <- list()
    cpred <- function(v, ...) {   # explicit coef/vcov so crosspred matches the right basis
      ix <- grep(paste0("^", dres$cbname[[v]]), names(coef(dres$mod)))
      crosspred(dres$cb[[v]], coef = coef(dres$mod)[ix], vcov = vcov(dres$mod)[ix, ix],
                model.link = "log", ...)
    }
    for (v in dl_vars) {
      x   <- dres$dd[[v]][dres$dd$in_window]
      cen <- if (v == "rain") 0 else median(x)       # rainfall reference = dry week
      at  <- seq(quantile(x, 0.02), quantile(x, 0.98), length.out = 60)
      cp  <- cpred(v, cen = cen, at = at, bylag = 0.2, cumul = TRUE)
      er_list[[v]] <- tibble(var = v, x = cp$predvar, RR = cp$allRRfit, lo = cp$allRRlow, hi = cp$allRRhigh)
      probs <- if (v == "rain") c(0.50, 0.90) else c(0.10, 0.90)   # rain: reference is a dry week
      q <- quantile(x, probs); plab <- paste0(100 * probs, "th percentile")
      cpq <- cpred(v, cen = cen, at = q, bylag = 0.2)
      lr_list[[v]] <- bind_rows(
        tibble(var = v, pct = plab[1], lag = as.numeric(str_remove(colnames(cpq$matRRfit), "lag")),
               RR = cpq$matRRfit[1, ], lo = cpq$matRRlow[1, ], hi = cpq$matRRhigh[1, ]),
        tibble(var = v, pct = plab[2], lag = as.numeric(str_remove(colnames(cpq$matRRfit), "lag")),
               RR = cpq$matRRfit[2, ], lo = cpq$matRRlow[2, ], hi = cpq$matRRhigh[2, ]))
      ct_list[[v]] <- as.data.frame(as.table(cp$matRRfit)) %>%
        transmute(var = v, x = as.numeric(as.character(Var1)),
                  lag = as.numeric(str_remove(as.character(Var2), "lag")), RR = Freq)
      mx <- which.max(cp$allRRfit)
      dl_tab[[v]] <- tibble(variable = var_labels[v], reference_value = round(cen, 2),
                            value_at_max_RR = round(cp$predvar[mx], 2), max_cumRR = round(cp$allRRfit[mx], 3),
                            max_cumRR_lo = round(cp$allRRlow[mx], 3), max_cumRR_hi = round(cp$allRRhigh[mx], 3),
                            RR_P90 = round(cpred(v, cen = cen, at = q[2])$allRRfit, 3),
                            RR_P90_lo = round(cpred(v, cen = cen, at = q[2])$allRRlow, 3),
                            RR_P90_hi = round(cpred(v, cen = cen, at = q[2])$allRRhigh, 3),
                            RR_low_pct = round(cpred(v, cen = cen, at = q[1])$allRRfit, 3),
                            RR_low_pct_lo = round(cpred(v, cen = cen, at = q[1])$allRRlow, 3),
                            RR_low_pct_hi = round(cpred(v, cen = cen, at = q[1])$allRRhigh, 3), low_pct = plab[1],
                            exposure_range_RR_sig_above_1 = {
                              s <- cp$predvar[cp$allRRlow > 1]
                              if (length(s)) sprintf("%.1f to %.1f", min(s), max(s)) else "none" },
                            exposure_range_RR_sig_below_1 = {
                              s <- cp$predvar[cp$allRRhigh < 1]
                              if (length(s)) sprintf("%.1f to %.1f", min(s), max(s)) else "none" },
                            knots = paste(round(attr(dres$cb[[v]], "argvar")$knots, 2), collapse = ", "))
    }
    save_tab(bind_rows(dl_tab), "Table5_DLNM_cumulative_RR_thresholds")
    er <- bind_rows(er_list) %>% mutate(var_lab = var_labels[var])
    p8a <- ggplot(er, aes(x, RR)) +
      geom_ribbon(aes(ymin = lo, ymax = hi), fill = pal["sky"], alpha = 0.4) +
      geom_line(linewidth = 1.3, colour = pal["blue"]) + geom_hline(yintercept = 1, linetype = "dashed") +
      facet_wrap(~ var_lab, scales = "free", nrow = 1) + scale_y_log10() +
      labs(x = "Exposure", y = paste0("Cumulative RR (lag 0\u2013", MAX_LAG_ASSOC, " wk)"), tag = "A")
    lr <- bind_rows(lr_list) %>% mutate(var_lab = var_labels[var])
    p8b <- ggplot(lr, aes(lag, RR, colour = pct, fill = pct)) +
      geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.18, colour = NA) +
      geom_line(linewidth = 1.3) + geom_hline(yintercept = 1, linetype = "dashed") +
      facet_wrap(~ var_lab, nrow = 1, scales = "free_y") + scale_y_log10() +
      scale_colour_manual(values = c(`10th percentile` = unname(pal["blue"]), `50th percentile` = unname(pal["green"]),
                                     `90th percentile` = unname(pal["red"])), name = "Exposure (vs reference):") +
      scale_fill_manual(values = c(`10th percentile` = unname(pal["blue"]), `50th percentile` = unname(pal["green"]),
                                   `90th percentile` = unname(pal["red"])), name = "Exposure (vs reference):") +
      labs(x = "Lag (weeks)", y = "Lag-specific RR", tag = "B")
    save_png(p8a / p8b, "Fig8_DLNM_exposure_and_lag_response", w = 6 * length(dl_vars) + 3, h = 11)
    ct <- bind_rows(ct_list) %>% mutate(var_lab = var_labels[var])
    p9 <- ggplot(ct, aes(x, lag, fill = log2(RR))) + geom_tile() +
      geom_contour(aes(x, lag, z = RR), inherit.aes = FALSE, colour = "black", linewidth = 0.3,
                   breaks = c(0.8, 1, 1.2, 1.5)) +
      facet_wrap(~ var_lab, scales = "free_x", nrow = 1) +
      scale_fill_gradient2(low = pal["blue"], mid = "white", high = pal["red"], midpoint = 0,
                           labels = function(b) signif(2^b, 2), name = "RR") +
      labs(x = "Exposure", y = "Lag (weeks)") + theme(legend.key.width = unit(2.5, "cm"))
    save_png(p9, "Fig9_DLNM_exposure_lag_contour", w = 6 * length(dl_vars) + 3, h = 7.5)
  }
} else logmsg("DLNM skipped (package 'dlnm' not installed or RUN_DLNM = FALSE)")

if (RUN_FORECAST) {   # ---- sections 7-10 run only when RUN_FORECAST = TRUE ----
## ============================================================================
## 7  FORECASTING DATA SETS
## ============================================================================
t0 <- section_timer("7 Forecasting features")
# Features are computed at FORECAST ORIGIN week t (information available at the
# end of week t). Target = log1p(cases) in week t + h. Climate "bins" are means
# over lagged weeks relative to the origin, so effective lag to target = bin + h.
feat <- panel %>% select(week, idx, in_window, cases, lcases, isoweek, all_of(clim_vars_ml))
for (v in clim_vars_ml) for (b in names(LAG_BINS))
  feat[[paste0(v, "_", b)]] <- lagmean(feat[[v]], LAG_BINS[[b]])
feat <- feat %>% mutate(
  ar_l0 = lcases, ar_l1 = lag(lcases, 1), ar_l2 = lag(lcases, 2),
  ar_mean4 = lagmean(lcases, 0:3), ar_growth = lcases - lag(lcases, 1))
clim_feats <- as.vector(outer(clim_vars_ml, names(LAG_BINS), paste, sep = "_"))
ar_feats   <- c("ar_l0", "ar_l1", "ar_l2", "ar_mean4", "ar_growth")
seas_feats <- c("t_sin1", "t_cos1", "t_sin2", "t_cos2")   # of TARGET week (known in advance)

make_h <- function(h) {
  d <- feat %>% mutate(
    target_week = lead(week, h), y = lead(lcases, h), y_cases = lead(cases, h),
    target_in_window = lead(in_window, h),
    tw = isoweek(target_week),
    t_sin1 = sin(2 * pi * tw / 52.18), t_cos1 = cos(2 * pi * tw / 52.18),
    t_sin2 = sin(4 * pi * tw / 52.18), t_cos2 = cos(4 * pi * tw / 52.18))
  d %>% filter(in_window, target_in_window %in% TRUE) %>%
    drop_na(all_of(c(clim_feats, ar_feats, seas_feats, "y")))
}
all_feats <- c(clim_feats, ar_feats, seas_feats)
feature_sets <- list(Full = all_feats,
                     `Season + AR (no climate)` = c(ar_feats, seas_feats),
                     `Climate + Season (no AR)` = c(clim_feats, seas_feats))

## ============================================================================
## 8  MODELS
## ============================================================================
t0 <- section_timer("8 Models")
# ---- helpers -------------------------------------------------------------------
ts_folds <- function(n, k = 4, min_frac = 0.6) {
  start <- floor(n * min_frac); size <- floor((n - start) / k)
  lapply(seq_len(k), function(i) list(tr = 1:(start + (i - 1) * size),
                                      va = (start + (i - 1) * size + 1):min(n, start + i * size)))
}
rmse <- function(a, p) sqrt(mean((a - p)^2, na.rm = TRUE))
std_fit <- function(X) {
  m <- colMeans(X, na.rm = TRUE); s <- apply(X, 2, sd, na.rm = TRUE)
  m[!is.finite(m)] <- 0; s[!is.finite(s)] <- 1          # NA-safe: never return NA moments
  list(m = m, s = pmax(s, 1e-8))
}
std_app <- function(X, st) sweep(sweep(X, 2, st$m, "-"), 2, st$s, "/")

# ---- tuning (once per horizon, on initial training rows only) ------------------
tune_models <- function(dtr, feats) {
  X <- as.matrix(dtr[, feats]); y <- dtr$y; folds <- ts_folds(nrow(dtr))
  # Random forest
  p <- length(feats)
  rf_grid <- expand_grid(mtry = unique(pmax(1, round(c(sqrt(p), p / 3, p / 2)))),
                         min.node.size = c(3, 5, 10))
  rf_grid$cv <- map_dbl(seq_len(nrow(rf_grid)), function(i) mean(map_dbl(folds, function(f) {
    m <- ranger(x = X[f$tr, , drop = FALSE], y = y[f$tr], num.trees = 500, mtry = rf_grid$mtry[i],
                min.node.size = rf_grid$min.node.size[i], seed = SEED)
    rmse(y[f$va], predict(m, X[f$va, , drop = FALSE])$predictions) })))
  # XGBoost (version-robust: no watchlist; evaluate iteration grid)
  xg_grid <- expand_grid(max_depth = c(2, 3, 4), eta = c(0.03, 0.1), min_child_weight = c(1, 3))
  nr_grid <- seq(50, 600, by = 50)
  xg_res <- map_dfr(seq_len(nrow(xg_grid)), function(i) {
    prm <- list(objective = "reg:squarederror", max_depth = xg_grid$max_depth[i], eta = xg_grid$eta[i],
                min_child_weight = xg_grid$min_child_weight[i], subsample = 0.8,
                colsample_bytree = 0.8, nthread = 2)
    errs <- sapply(folds, function(f) {
      set.seed(SEED)
      m <- xgb.train(params = prm, data = xgb.DMatrix(X[f$tr, , drop = FALSE], label = y[f$tr]),
                     nrounds = max(nr_grid), verbose = 0)
      # iterationrange is 1-based and INCLUSIVE in the R interface: c(1, nr) = first nr trees
      sapply(nr_grid, function(nr) rmse(y[f$va], predict(m, X[f$va, , drop = FALSE],
                                                         iterationrange = c(1, nr))))
    })
    tibble(i = i, nrounds = nr_grid, cv = rowMeans(errs))
  })
  bx <- xg_res[which.min(xg_res$cv), ]
  # SVR
  sv_grid <- expand_grid(cost = c(1, 4, 16), gamma = c(0.5, 1, 2) / p, epsilon = c(0.05, 0.1))
  sv_grid$cv <- map_dbl(seq_len(nrow(sv_grid)), function(i) mean(map_dbl(folds, function(f) {
    m <- svm(X[f$tr, , drop = FALSE], y[f$tr], kernel = "radial", cost = sv_grid$cost[i],
             gamma = sv_grid$gamma[i], epsilon = sv_grid$epsilon[i])
    rmse(y[f$va], predict(m, X[f$va, , drop = FALSE])) })))
  # Elastic net: alpha x lambda (fixed lambda path from the full training fit)
  en_best <- map_dfr(c(0.1, 0.5, 0.9), function(a) {
    lam <- glmnet(X, y, alpha = a, nlambda = 60)$lambda
    errs <- sapply(folds, function(f) {
      m <- glmnet(X[f$tr, , drop = FALSE], y[f$tr], alpha = a, lambda = lam)
      pr <- predict(m, X[f$va, , drop = FALSE], s = lam)
      apply(pr, 2, function(pp) rmse(y[f$va], pp))
    })
    tibble(alpha = a, lambda = lam, cv = rowMeans(errs))
  })
  eb <- en_best[which.min(en_best$cv), ]
  list(rf = rf_grid[which.min(rf_grid$cv), ],
       xgb = c(as.list(xg_grid[bx$i, ]), nrounds = bx$nrounds),
       svr = sv_grid[which.min(sv_grid$cv), ],
       en  = eb,
       tables = list(rf = rf_grid, xgb = xg_res %>% left_join(xg_grid %>% mutate(i = row_number()), by = "i"),
                     svr = sv_grid, en = en_best))
}

# ---- individual model fit/predict functions (return log1p-scale predictions) ----
fit_persist <- function(dtr, dte, feats, hp, h) dte$ar_l0
fit_nb <- function(dtr, dte, feats, hp, h) {
  # parsimonious count model: AR + season + climate bins (standardised)
  cf <- intersect(feats, clim_feats); st <- std_fit(as.matrix(dtr[, cf]))
  mk <- function(d) { z <- as.data.frame(std_app(as.matrix(d[, cf]), st)); names(z) <- cf
  bind_cols(z, d[, intersect(feats, c(ar_feats[1:2], seas_feats[1:2]))]) }
  tr <- mk(dtr); tr$yc <- dtr$y_cases; te <- mk(dte)
  m <- tryCatch(glm.nb(yc ~ ., data = tr, control = glm.control(maxit = 100)),
                error = function(e) glm(yc ~ ., data = tr, family = quasipoisson()))
  log1p(predict(m, te, type = "response"))
}
fit_en <- function(dtr, dte, feats, hp, h) {
  X <- as.matrix(dtr[, feats]); m <- glmnet(X, dtr$y, alpha = hp$en$alpha, nlambda = 100)
  as.numeric(predict(m, as.matrix(dte[, feats]), s = hp$en$lambda))
}
fit_rf <- function(dtr, dte, feats, hp, h) {
  m <- ranger(x = as.matrix(dtr[, feats]), y = dtr$y, num.trees = 1000,
              mtry = min(hp$rf$mtry, length(feats)), min.node.size = hp$rf$min.node.size, seed = SEED)
  predict(m, as.matrix(dte[, feats]))$predictions
}
fit_xgb <- function(dtr, dte, feats, hp, h, return_model = FALSE) {
  prm <- list(objective = "reg:squarederror", max_depth = hp$xgb$max_depth, eta = hp$xgb$eta,
              min_child_weight = hp$xgb$min_child_weight, subsample = 0.8, colsample_bytree = 0.8, nthread = 2)
  set.seed(SEED)
  m <- xgb.train(params = prm, data = xgb.DMatrix(as.matrix(dtr[, feats]), label = dtr$y),
                 nrounds = hp$xgb$nrounds, verbose = 0)
  if (return_model) return(m)
  predict(m, as.matrix(dte[, feats]))
}
fit_svr <- function(dtr, dte, feats, hp, h) {
  m <- svm(as.matrix(dtr[, feats]), dtr$y, kernel = "radial", cost = hp$svr$cost,
           gamma = hp$svr$gamma * length(all_feats) / length(feats), epsilon = hp$svr$epsilon)
  as.numeric(predict(m, as.matrix(dte[, feats])))
}
fit_arimax <- function(d, s0, h) {
  # Dynamic harmonic regression: ARIMA errors + Fourier terms + key climate bins.
  # Fitted once on training targets, then its state is updated with the data
  # available at every forecast origin (no re-estimation, no look-ahead).
  xr_cols <- intersect(c("tavg_L2_3", "tavg_L4_7", "rain_L2_3", "rain_L4_7", "dtr_L2_3",
                         if (HAS_RH) "rh_L2_3", "t_sin1", "t_cos1"), names(d))
  tr <- 1:(s0 - h); st <- std_fit(as.matrix(d[tr, xr_cols]))
  X  <- std_app(as.matrix(d[, xr_cols]), st); y <- d$y
  fit <- tryCatch(auto.arima(y[tr], xreg = X[tr, ], seasonal = FALSE, stepwise = TRUE),
                  error = function(e) NULL)
  if (is.null(fit)) return(rep(NA_real_, nrow(d) - s0 + 1))
  sapply(s0:nrow(d), function(i) {
    known <- i - h                      # last target observed at the forecast origin
    upd <- tryCatch(Arima(y[1:known], xreg = X[1:known, , drop = FALSE], model = fit), error = function(e) NULL)
    if (is.null(upd)) return(NA_real_)
    fc <- forecast(upd, h = h, xreg = X[(known + 1):(known + h), , drop = FALSE])
    as.numeric(fc$mean[h])
  })
}

# ---- torch deep-learning models -------------------------------------------------
DL_READY <- FALSE
if (RUN_DL) {
  DL_READY <- tryCatch({
    if (!has_pkg("torch")) install.packages("torch")
    library(torch)
    if (!torch_is_installed()) install_torch()
    torch_manual_seed(SEED); TRUE
  }, error = function(e) { logmsg("torch unavailable, DL skipped: ", conditionMessage(e)); FALSE })
}
if (DL_READY) {
  mlp_net <- nn_module(
    initialize = function(p, h1 = 64, h2 = 32, drop = 0.2) {
      self$net <- nn_sequential(nn_linear(p, h1), nn_relu(), nn_dropout(drop),
                                nn_linear(h1, h2), nn_relu(), nn_dropout(drop), nn_linear(h2, 1))
    },
    forward = function(x) self$net(x))
  rnn_net <- nn_module(
    initialize = function(p, hidden = 32, type = "lstm", drop = 0.2) {
      self$rnn <- if (type == "lstm") nn_lstm(p, hidden, batch_first = TRUE)
      else nn_gru(p, hidden, batch_first = TRUE)
      self$drop <- nn_dropout(drop); self$fc <- nn_linear(hidden, 1)
    },
    forward = function(x) {
      out <- self$rnn(x)[[1]]
      self$fc(self$drop(out[, out$size(2), ]))
    })
  train_net <- function(net, Xtr, ytr, seed, lr = 1e-3, wd = 1e-4, batch = 16,
                        epochs = DL_MAX_EPOCHS, patience = 30) {
    n <- dim(Xtr)[1]; nva <- max(8, floor(0.15 * n)); itr <- 1:(n - nva); iva <- (n - nva + 1):n
    sl <- function(A, i) if (length(dim(A)) == 2) A[i, , drop = FALSE] else A[i, , , drop = FALSE]
    xt <- torch_tensor(sl(Xtr, itr), dtype = torch_float()); yt <- torch_tensor(ytr[itr], dtype = torch_float())
    xv <- torch_tensor(sl(Xtr, iva), dtype = torch_float()); yv <- torch_tensor(ytr[iva], dtype = torch_float())
    opt <- optim_adam(net$parameters, lr = lr, weight_decay = wd)
    best <- Inf; best_state <- NULL; wait <- 0; hist <- NULL
    for (ep in seq_len(epochs)) {
      net$train(); perm <- sample(length(itr)); tl <- 0
      batches <- unname(split(perm, ceiling(seq_along(perm) / batch)))
      # avoid a final batch of size 1 (torch would drop the batch dimension)
      if (length(batches) > 1 && length(batches[[length(batches)]]) == 1) {
        batches[[length(batches) - 1]] <- c(batches[[length(batches) - 1]], batches[[length(batches)]])
        batches[[length(batches)]] <- NULL
      }
      for (bb in batches) {
        opt$zero_grad()
        # drop = FALSE keeps the batch dimension (x: [batch, seq, p]; y: [batch])
        loss <- nnf_mse_loss(net(xt[bb, .., drop = FALSE])$view(-1), yt[bb, drop = FALSE])
        loss$backward(); opt$step(); tl <- tl + loss$item() * length(bb)
      }
      net$eval()
      vl <- with_no_grad(nnf_mse_loss(net(xv)$view(-1), yv)$item())
      hist <- rbind(hist, c(ep, tl / length(itr), vl))
      if (vl < best - 1e-5) { best <- vl; wait <- 0
      best_state <- lapply(net$state_dict(), function(t) t$clone())
      } else { wait <- wait + 1; if (wait >= patience) break }
    }
    net$load_state_dict(best_state)
    list(net = net, hist = as_tibble(setNames(as.data.frame(hist), c("epoch", "train", "val"))))
  }
  predict_net <- function(net, X) {
    net$eval()
    as.numeric(as_array(with_no_grad(net(torch_tensor(X, dtype = torch_float()))$view(-1))))
  }
  dl_hist_store <- list()
  fit_mlp <- function(dtr, dte, feats, hp, h, tag = NULL) {
    st <- std_fit(as.matrix(dtr[, feats]))
    Xtr <- std_app(as.matrix(dtr[, feats]), st); Xte <- std_app(as.matrix(dte[, feats]), st)
    preds <- sapply(seq_len(DL_SEEDS), function(s) {
      set.seed(SEED + s); torch_manual_seed(SEED + s)
      tr <- train_net(mlp_net(ncol(Xtr)), Xtr, dtr$y, SEED + s)
      if (!is.null(tag) && s == 1) dl_hist_store[[paste0("ANN_", tag)]] <<- tr$hist
      predict_net(tr$net, Xte) })
    rowMeans(matrix(preds, ncol = DL_SEEDS))
  }
  seq_feats <- c("lcases", clim_vars_ml)
  make_seq <- function(d, st) {
    # window of SEQ_LEN weeks ending at the origin week (panel index d$idx)
    A <- array(NA_real_, dim = c(nrow(d), SEQ_LEN, length(seq_feats) + 2))
    P <- as.matrix(panel[, seq_feats]); P <- sweep(sweep(P, 2, st$m, "-"), 2, st$s, "/")
    for (i in seq_len(nrow(d))) {
      rows <- (d$idx[i] - SEQ_LEN + 1):d$idx[i]
      rows <- pmin(pmax(rows, 1), nrow(P))                # clamp windows that start before week 1
      A[i, , seq_along(seq_feats)] <- P[rows, ]
      A[i, , length(seq_feats) + 1] <- d$t_sin1[i]; A[i, , length(seq_feats) + 2] <- d$t_cos1[i]
    }
    A
  }
  fit_rnn <- function(type) function(dtr, dte, feats, hp, h, tag = NULL) {
    tr_rows <- unique(pmax(unlist(lapply(dtr$idx, function(k) (k - SEQ_LEN + 1):k)), 1))
    st <- std_fit(as.matrix(panel[tr_rows, seq_feats]))
    Xtr <- make_seq(dtr, st); Xte <- make_seq(dte, st)
    # Impute any remaining NA (e.g. gaps in the raw weekly panel) with 0 = the
    # training mean after standardisation, instead of dropping whole rows.
    Xtr[is.na(Xtr)] <- 0
    ok <- !is.na(dtr$y)
    if (sum(ok) < 30) stop("fit_rnn: only ", sum(ok), " usable training sequences")
    preds <- sapply(seq_len(DL_SEEDS), function(s) {
      set.seed(SEED + s); torch_manual_seed(SEED + s)
      tr <- train_net(rnn_net(dim(Xtr)[3], type = type), Xtr[ok, , , drop = FALSE], dtr$y[ok], SEED + s)
      if (!is.null(tag) && s == 1) dl_hist_store[[paste0(toupper(type), "_", tag)]] <<- tr$hist
      Xte2 <- Xte; Xte2[is.na(Xte2)] <- 0
      predict_net(tr$net, Xte2) })
    rowMeans(matrix(preds, ncol = DL_SEEDS))
  }
}

model_list <- list(`Persistence` = fit_persist, `ARIMAX (DHR)` = "special",
                   `NB-GLM` = fit_nb, `Elastic Net` = fit_en, `Random Forest` = fit_rf,
                   `XGBoost` = fit_xgb, `SVR` = fit_svr)
if (DL_READY) model_list <- c(model_list, list(`ANN (MLP)` = fit_mlp,
                                               LSTM = fit_rnn("lstm"), GRU = fit_rnn("gru")))

# ---- expanding-window evaluation ---------------------------------------------------
run_eval <- function(d, feats, models, hp, h, tag = NULL) {
  n <- nrow(d); s0 <- n - N_TEST_WEEKS + 1
  starts <- seq(s0, n, by = REFIT_EVERY)
  out <- list()
  for (nm in names(models)) {
    tm <- Sys.time(); pred <- rep(NA_real_, n)
    if (nm == "ARIMAX (DHR)") {
      pred[s0:n] <- fit_arimax(d, s0, h)
    } else for (s in starts) {
      te_rows <- s:min(n, s + REFIT_EVERY - 1)
      tr_rows <- 1:(s - h)        # only targets already observed at the first origin of the block
      args <- list(d[tr_rows, ], d[te_rows, ], feats, hp, h)
      if (!is.null(tag) && s == s0 && nm %in% c("ANN (MLP)", "LSTM", "GRU")) args$tag <- tag
      pred[te_rows] <- do.call(models[[nm]], args)
    }
    out[[nm]] <- tibble(model = nm, week = d$target_week, obs = d$y_cases, pred_log = pred,
                        test = seq_len(n) >= s0) %>% filter(test)
    logmsg(sprintf("    h=%d  %-14s done in %5.1f s", h, nm, as.numeric(difftime(Sys.time(), tm, units = "secs"))))
  }
  bind_rows(out) %>% mutate(pred = pmax(expm1(pred_log), 0))
}

results <- list(); hp_store <- list(); data_h <- list()
for (h in HORIZONS) {
  logmsg("Horizon h = ", h, " week(s)")
  d <- make_h(h); data_h[[as.character(h)]] <- d
  s0 <- nrow(d) - N_TEST_WEEKS + 1
  hp <- tune_models(d[1:(s0 - h), ], all_feats); hp_store[[as.character(h)]] <- hp
  save_tab(hp$tables$xgb, paste0("TableS_tuning_xgb_h", h))
  save_tab(hp$tables$rf,  paste0("TableS_tuning_rf_h", h))
  save_tab(hp$tables$svr, paste0("TableS_tuning_svr_h", h))
  mdl <- model_list
  if (nrow(d) - N_TEST_WEEKS < 40) logmsg("WARNING: fewer than 40 training weeks - interpret with care")
  ev <- run_eval(d, all_feats, mdl, hp, h, tag = paste0("h", h))
  # Ensemble = mean (log scale) of the ML/DL learners
  ens_members <- intersect(c("Random Forest", "XGBoost", "Elastic Net", "SVR", "ANN (MLP)", "LSTM", "GRU"),
                           unique(ev$model))
  ens <- ev %>% filter(model %in% ens_members) %>% group_by(week, obs) %>%
    summarise(pred_log = mean(pred_log, na.rm = TRUE), .groups = "drop") %>%
    mutate(model = "Ensemble (mean)", test = TRUE, pred = pmax(expm1(pred_log), 0))
  results[[as.character(h)]] <- bind_rows(ev, ens) %>% mutate(h = h)
}
res <- bind_rows(results)
save_tab(res, "forecasts_all_models_all_horizons")

## ============================================================================
## 9  METRICS, DM TESTS, OUTBREAK-THRESHOLD SKILL
## ============================================================================
t0 <- section_timer("9 Metrics")
train_counts <- data_h[[1]]$y_cases[1:(nrow(data_h[[1]]) - N_TEST_WEEKS)]
thr_alert    <- as.numeric(quantile(train_counts, 0.75))
thr_outbreak <- mean(train_counts) + 2 * sd(train_counts)
save_tab(tibble(threshold = c("Alert (P75 of training weeks)", "Outbreak (mean + 2SD of training weeks)"),
                weekly_cases = round(c(thr_alert, thr_outbreak), 1)) %>%
           add_row(threshold = "Rolling alert (P75 of preceding 104 weeks; varies weekly)", weekly_cases = NA),
         "Table6_outbreak_thresholds")

mase_scale <- map_dbl(HORIZONS, function(h) {
  d <- data_h[[as.character(h)]]; tr <- 1:(nrow(d) - N_TEST_WEEKS)
  mean(abs(d$y_cases[tr] - expm1(d$ar_l0[tr])))
}) %>% setNames(HORIZONS)

metrics <- res %>% filter(!is.na(pred)) %>% group_by(h, model) %>%
  summarise(RMSE = rmse(obs, pred), MAE = mean(abs(obs - pred)),
            sMAPE = 100 * mean(2 * abs(obs - pred) / (abs(obs) + abs(pred) + 1e-9)),
            R2 = 1 - sum((obs - pred)^2) / sum((obs - mean(obs))^2),
            r  = cor(obs, pred), Bias = mean(pred - obs),
            peak_obs_week = week[which.max(obs)], peak_pred_week = week[which.max(pred)],
            Peak_timing_err_wk = as.numeric(peak_pred_week - peak_obs_week) / 7,
            Peak_mag_err_pct = 100 * (max(pred) - max(obs)) / max(obs),
            .groups = "drop") %>%
  mutate(MASE = MAE / mase_scale[as.character(h)]) %>%
  select(-peak_obs_week, -peak_pred_week) %>% arrange(h, RMSE)

# Rolling alert threshold: P75 of the preceding 104 weeks (adapts to the
# declining epidemic size after 2023; uses only past data, so no leakage)
roll_thr <- panel %>% filter(in_window) %>% arrange(week) %>%
  mutate(thr = sapply(seq_along(cases), function(i) {
    past <- cases[max(1, i - 104):(i - 1)]
    if (i < 27) NA_real_ else as.numeric(quantile(past, 0.75)) })) %>%
  select(week, thr_roll = thr)
alert_skill <- res %>% filter(!is.na(pred)) %>% left_join(roll_thr, by = "week") %>%
  crossing(tibble(threshold = c("Alert", "Outbreak", "Rolling alert"),
                  thr_fix = c(thr_alert, thr_outbreak, NA))) %>%
  mutate(thr = if_else(threshold == "Rolling alert", thr_roll, thr_fix)) %>%
  filter(!is.na(thr)) %>%
  group_by(h, model, threshold) %>%
  summarise(TP = sum(obs >= thr & pred >= thr), FP = sum(obs < thr & pred >= thr),
            FN = sum(obs >= thr & pred < thr), TN = sum(obs < thr & pred < thr), .groups = "drop") %>%
  mutate(Sensitivity = TP / pmax(TP + FN, 1), Specificity = TN / pmax(TN + FP, 1),
         PPV = TP / pmax(TP + FP, 1), F1 = 2 * TP / pmax(2 * TP + FP + FN, 1))
metrics <- metrics %>% left_join(alert_skill %>% filter(threshold == "Rolling alert") %>%
                                   select(h, model, Alert_Sens = Sensitivity, Alert_Spec = Specificity, Alert_F1 = F1),
                                 by = c("h", "model")) %>%
  mutate(across(c(RMSE, MAE, Bias), ~ round(.x, 2)),          # round ONCE to 2 d.p. (no 7.115 -> 7.12)
         across(where(is.numeric) & !c(RMSE, MAE, Bias), ~ round(.x, 3)))
save_tab(metrics, "Table7_forecast_performance_by_horizon")
save_tab(alert_skill %>% mutate(across(where(is.numeric), ~ round(.x, 3))), "Table8_outbreak_alert_skill")

# Epidemic-season metrics (target weeks in SEASON_MONTHS). Full-year R2 is
# inflated by near-zero off-season weeks; this is the operationally relevant skill.
season_metrics <- res %>% filter(!is.na(pred), month(week) %in% SEASON_MONTHS) %>%
  group_by(h, model) %>%
  summarise(n_weeks = n(), RMSE = rmse(obs, pred), MAE = mean(abs(obs - pred)),
            R2 = 1 - sum((obs - pred)^2) / sum((obs - mean(obs))^2),
            r = cor(obs, pred), Bias = mean(pred - obs), .groups = "drop") %>%
  mutate(MASE = MAE / mase_scale[as.character(h)]) %>%
  arrange(h, RMSE) %>% mutate(across(where(is.numeric), ~ round(.x, 3)))
save_tab(season_metrics, paste0("Table7b_forecast_performance_epidemic_season_",
                                paste(month.abb[range(SEASON_MONTHS)], collapse = "-")))

# Diebold-Mariano: each model vs best model (squared error on counts)
dm_tab <- map_dfr(HORIZONS, function(hh) {
  r <- res %>% filter(h == hh, !is.na(pred))
  best <- metrics %>% filter(h == hh) %>% slice_min(RMSE, n = 1) %>% pull(model)
  eb <- r %>% filter(model == best) %>% arrange(week)
  map_dfr(setdiff(unique(r$model), best), function(m) {
    em <- r %>% filter(model == m) %>% arrange(week) %>% inner_join(eb, by = "week", suffix = c("", "_b"))
    t <- tryCatch(dm.test(em$obs - em$pred, em$obs_b - em$pred_b, h = hh, power = 2, alternative = "two.sided"),
                  error = function(e) NULL)
    tibble(h = hh, best_model = best, compared = m,
           DM_stat = if (is.null(t)) NA else unname(t$statistic), p_value = if (is.null(t)) NA else t$p.value)
  })
}) %>% mutate(across(where(is.numeric), ~ round(.x, 4)))
save_tab(dm_tab, "Table9_Diebold_Mariano_vs_best")

## ============================================================================
## 10  FORECAST FIGURES, ABLATION, EXPLAINABILITY
## ============================================================================
t0 <- section_timer("10 Figures & explainability")
model_cols <- c(`Persistence` = "grey55", `ARIMAX (DHR)` = "#8C564B", `NB-GLM` = "#BCBD22",
                `Elastic Net` = unname(pal["green"]), `Random Forest` = unname(pal["blue"]),
                `XGBoost` = unname(pal["red"]), `SVR` = unname(pal["purple"]),
                `ANN (MLP)` = unname(pal["orange"]), LSTM = unname(pal["sky"]), GRU = "#17BECF",
                `Ensemble (mean)` = "black")
hlab <- function(h) paste0(h, "-week ahead")

# Fig 10: metric heatmap (models x horizons)
mh <- metrics %>% select(h, model, RMSE, MAE, R2, MASE) %>%
  pivot_longer(c(RMSE, MAE, R2, MASE), names_to = "metric") %>%
  group_by(metric, h) %>% mutate(rank = if (first(metric) == "R2") rank(-value) else rank(value)) %>% ungroup() %>%
  mutate(hl = factor(hlab(h), levels = hlab(HORIZONS)),
         model = factor(model, levels = metrics %>% filter(h == HORIZONS[1]) %>% arrange(RMSE) %>% pull(model) %>% rev()))
p10 <- ggplot(mh, aes(hl, model, fill = rank)) + geom_tile(colour = "white", linewidth = 1) +
  geom_text(aes(label = ifelse(metric %in% c("R2", "MASE"), sprintf("%.2f", value), sprintf("%.1f", value))),
            fontface = "bold", size = 4.6, family = BASE_FONT) +
  facet_wrap(~ metric, nrow = 1) +
  scale_fill_gradient(low = "#1A9850", high = "#F7F7F7", name = "Rank (1 = best)") +
  labs(x = NULL, y = NULL) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_png(p10, "Fig10_model_performance_heatmap", w = 17, h = 8.5)

# Fig 11: observed vs predicted time series (top models + benchmarks), per horizon
top_models <- function(hh, k = 3) metrics %>% filter(h == hh, !model %in% c("Persistence")) %>%
  slice_min(RMSE, n = k) %>% pull(model)
p11 <- map(HORIZONS, function(hh) {
  sel <- unique(c(top_models(hh), "Persistence"))
  r <- res %>% filter(h == hh, model %in% sel)
  ggplot(r, aes(week)) +
    geom_hline(yintercept = thr_alert, linetype = "dotted", colour = pal["red"], linewidth = 0.9) +
    geom_col(data = distinct(r, week, obs), aes(y = obs), fill = "grey80", colour = "grey50", linewidth = 0.2) +
    geom_line(aes(y = pred, colour = model), linewidth = 1.2) +
    scale_colour_manual(values = model_cols, name = NULL) +
    scale_x_date(date_breaks = "2 months", date_labels = "%b\n%Y") +
    labs(x = NULL, y = "Weekly admissions", subtitle = hlab(hh)) +
    theme(plot.subtitle = element_text(face = "bold", size = BASE_SIZE))
})
save_png(wrap_plots(p11, ncol = 1) + plot_annotation(tag_levels = "A"),
         "Fig11_observed_vs_forecast_holdout", w = 14, h = 5.5 * length(HORIZONS))

# Fig 12: scatter observed vs predicted (best model per horizon)
best_per_h <- metrics %>% group_by(h) %>% slice_min(RMSE, n = 1) %>% ungroup()
sc <- res %>% inner_join(best_per_h %>% select(h, model, R2), by = c("h", "model")) %>%
  mutate(lab = paste0(hlab(h), ": ", model))
p12 <- ggplot(sc, aes(obs, pred)) + geom_abline(linetype = "dashed", linewidth = 1) +
  geom_point(size = 3, alpha = 0.75, colour = pal["blue"]) +
  geom_smooth(method = "lm", se = TRUE, colour = pal["red"], linewidth = 1.1, formula = y ~ x) +
  geom_text(data = distinct(sc, lab, R2), aes(x = -Inf, y = Inf, label = sprintf("R\u00B2 = %.2f", R2)),
            hjust = -0.2, vjust = 1.5, fontface = "bold", size = 6, inherit.aes = FALSE, family = BASE_FONT) +
  facet_wrap(~ lab, nrow = 1) + labs(x = "Observed weekly admissions", y = "Forecast weekly admissions")
save_png(p12, "Fig12_scatter_best_model_per_horizon", w = 6 * length(HORIZONS) + 1, h = 7)

# Fig 13: feature-set ablation (does climate add skill beyond AR + season?)
abl_models <- list(`Random Forest` = fit_rf, XGBoost = fit_xgb, `Elastic Net` = fit_en)
abl_pred <- map_dfr(HORIZONS, function(hh) {
  d <- data_h[[as.character(hh)]]; hp <- hp_store[[as.character(hh)]]
  map_dfr(names(feature_sets), function(fs) {
    run_eval(d, feature_sets[[fs]], abl_models, hp, hh) %>% mutate(h = hh, feature_set = fs)
  })
})
save_tab(abl_pred, "forecasts_feature_set_ablation")
abl <- abl_pred %>% group_by(h, feature_set, model) %>%
  summarise(RMSE = rmse(obs, pred), MAE = mean(abs(obs - pred)),
            R2 = 1 - sum((obs - pred)^2) / sum((obs - mean(obs))^2), .groups = "drop")
save_tab(abl %>% mutate(across(where(is.numeric), ~ round(.x, 3))), "Table10_feature_set_ablation")

# Table 10b: is the gain from weather significant? DM test, Full vs Season + AR
# (no climate), squared error on counts. One-sided H1: Full is more accurate.
NOCLIM <- "Season + AR (no climate)"
dm_one <- function(obs, p_full, p_nocl, hh) {
  e1 <- obs - p_full; e2 <- obs - p_nocl
  t1 <- tryCatch(dm.test(e1, e2, h = hh, power = 2, alternative = "less"), error = function(e) NULL)
  t2 <- tryCatch(dm.test(e1, e2, h = hh, power = 2, alternative = "two.sided"), error = function(e) NULL)
  tibble(n_weeks = length(obs),
         RMSE_with_weather = rmse(obs, p_full), RMSE_without_weather = rmse(obs, p_nocl),
         RMSE_change_pct = 100 * (rmse(obs, p_full) / rmse(obs, p_nocl) - 1),
         DM_stat = if (is.null(t1)) NA_real_ else unname(t1$statistic),
         p_one_sided_weather_better = if (is.null(t1)) NA_real_ else t1$p.value,
         p_two_sided = if (is.null(t2)) NA_real_ else t2$p.value)
}
abl_wide <- abl_pred %>% filter(feature_set %in% c("Full", NOCLIM)) %>%
  select(h, model, week, obs, feature_set, pred) %>%
  pivot_wider(names_from = feature_set, values_from = pred)
abl_dm <- bind_rows(
  abl_wide %>% mutate(period = "All test weeks"),
  abl_wide %>% filter(month(week) %in% SEASON_MONTHS) %>%
    mutate(period = paste0("Epidemic season (", paste(month.abb[range(SEASON_MONTHS)], collapse = "-"), ")"))) %>%
  group_by(period, h, model) %>%
  group_modify(~ dm_one(.x$obs, .x$Full, .x[[NOCLIM]], .y$h)) %>% ungroup() %>%
  arrange(period, h, model) %>% mutate(across(where(is.numeric), ~ round(.x, 4)))
save_tab(abl_dm, "Table10b_DM_test_weather_vs_no_weather")

p13 <- ggplot(abl, aes(model, RMSE, fill = feature_set)) +
  geom_col(position = position_dodge(0.8), width = 0.75, colour = "black") +
  facet_wrap(~ factor(hlab(h), levels = hlab(HORIZONS)), nrow = 1) +
  scale_fill_manual(values = c(unname(pal["blue"]), unname(pal["orange"]), unname(pal["green"])), name = NULL) +
  labs(x = NULL, y = "Hold-out RMSE (weekly admissions)") +
  theme(axis.text.x = element_text(angle = 25, hjust = 1)) + guides(fill = guide_legend(nrow = 1))
save_png(p13, "Fig13_feature_set_ablation", w = 16, h = 8)

# Fig 14: SHAP (XGBoost, h = 1, fitted on all rows up to end of training)
d1 <- data_h[[1]]; hp1 <- hp_store[[1]]
tr1 <- d1[1:(nrow(d1) - N_TEST_WEEKS), ]
xgb_final <- fit_xgb(tr1, tr1, all_feats, hp1, HORIZONS[1], return_model = TRUE)
shap <- predict(xgb_final, as.matrix(d1[, all_feats]), predcontrib = TRUE)
shap <- as.data.frame(shap[, colnames(shap) %in% all_feats, drop = FALSE])
pretty_feat <- function(f) {
  f <- str_replace(f, "^ar_l0$", "Cases, current week (log)") %>%
    str_replace("^ar_l1$", "Cases, lag 1 wk (log)") %>% str_replace("^ar_l2$", "Cases, lag 2 wk (log)") %>%
    str_replace("^ar_mean4$", "Cases, 4-wk mean (log)") %>% str_replace("^ar_growth$", "Case growth (log)") %>%
    str_replace("^t_(sin|cos)(\\d)$", "Season \\1\\2")
  for (v in clim_vars_ml) f <- str_replace(f, paste0("^", v, "_L(\\d+)_(\\d+)$"),
                                           paste0(str_remove(var_labels[v], " \\(.*"), " (lag \\1\u2013\\2 wk)"))
  f
}
feat_group <- function(f) case_when(f %in% ar_feats ~ "Autoregressive (cases)",
                                    f %in% seas_feats ~ "Seasonal", TRUE ~ "Climate")
imp <- tibble(feature = names(shap), mean_abs = colMeans(abs(shap))) %>%
  mutate(group = feat_group(feature), label = pretty_feat(feature), share = 100 * mean_abs / sum(mean_abs)) %>%
  arrange(desc(mean_abs))
save_tab(imp, "Table11_SHAP_importance_XGBoost_h1")
top15 <- head(imp, 15)
long <- shap[, top15$feature] %>% mutate(row = row_number()) %>%
  pivot_longer(-row, names_to = "feature", values_to = "shap") %>%
  left_join(as.data.frame(d1[, top15$feature]) %>% mutate(row = row_number()) %>%
              pivot_longer(-row, names_to = "feature", values_to = "value"), by = c("row", "feature")) %>%
  group_by(feature) %>% mutate(value_s = (value - min(value)) / (max(value) - min(value) + 1e-9)) %>% ungroup() %>%
  mutate(label = factor(pretty_feat(feature), levels = rev(pretty_feat(top15$feature))))
p14a <- ggplot(long, aes(shap, label, colour = value_s)) + geom_vline(xintercept = 0) +
  geom_jitter(height = 0.18, size = 2.2, alpha = 0.8) +
  scale_colour_gradient(low = pal["blue"], high = pal["red"], breaks = c(0, 1), labels = c("Low", "High"),
                        name = "Feature value") +
  labs(x = "SHAP value (impact on log forecast)", y = NULL, tag = "A") + theme(legend.key.width = unit(2, "cm"))
grp <- imp %>% group_by(group) %>% summarise(share = sum(share), .groups = "drop")
p14b <- ggplot(grp, aes(reorder(group, share), share, fill = group)) +
  geom_col(colour = "black", width = 0.6, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%.1f%%", share)), hjust = -0.1, fontface = "bold", size = 6, family = BASE_FONT) +
  coord_flip() + scale_y_continuous(limits = c(0, max(grp$share) * 1.25)) +
  scale_fill_manual(values = c(`Autoregressive (cases)` = unname(pal["grey"]), Climate = unname(pal["blue"]),
                               Seasonal = unname(pal["orange"]))) +
  labs(x = NULL, y = "Share of mean |SHAP| (%)", tag = "B")
save_png((p14a | p14b) + plot_layout(widths = c(2, 1)), "Fig14_SHAP_XGBoost_h1", w = 18, h = 9)

# Fig 15: partial dependence of top climate features (XGBoost, h = 1)
top_clim <- imp %>% filter(group == "Climate") %>% head(6) %>% pull(feature)
Xall <- as.matrix(d1[, all_feats])
pdp <- map_dfr(top_clim, function(f) {
  g <- seq(quantile(Xall[, f], 0.05), quantile(Xall[, f], 0.95), length.out = 40)
  base <- mean(predict(xgb_final, Xall))
  tibble(feature = f, x = g, effect = sapply(g, function(v) {
    Xm <- Xall; Xm[, f] <- v; mean(predict(xgb_final, Xm)) }) - base)
}) %>% mutate(RR = exp(effect), label = pretty_feat(feature))
p15 <- ggplot(pdp, aes(x, RR)) + geom_hline(yintercept = 1, linetype = "dashed") +
  geom_line(linewidth = 1.4, colour = pal["red"]) +
  geom_rug(data = map_dfr(top_clim, ~ tibble(feature = .x, x = Xall[, .x], label = pretty_feat(.x))),
           aes(x = x), inherit.aes = FALSE, alpha = 0.4, sides = "b") +
  facet_wrap(~ label, scales = "free_x", ncol = 3) +
  labs(x = "Feature value", y = "Relative change in forecast")
save_png(p15, "Fig15_partial_dependence_climate_XGBoost", w = 16, h = 10)

# Fig S3: residual diagnostics of the best h=1 model
b1 <- best_per_h %>% filter(h == HORIZONS[1]) %>% pull(model)
rr <- res %>% filter(h == HORIZONS[1], model == b1) %>% mutate(resid = obs - pred)
acf_r <- acf(rr$resid, plot = FALSE, lag.max = 12)
pS3a <- ggplot(rr, aes(week, resid)) + geom_hline(yintercept = 0) + geom_line(linewidth = 1, colour = pal["blue"]) +
  geom_point(size = 2) + labs(x = NULL, y = "Residual (obs \u2212 pred)", tag = "A")
pS3b <- ggplot(tibble(lag = acf_r$lag[-1], acf = acf_r$acf[-1]), aes(lag, acf)) +
  geom_hline(yintercept = c(-1, 1) * 1.96 / sqrt(nrow(rr)), linetype = "dashed", colour = pal["red"]) +
  geom_col(fill = pal["grey"], colour = "black", width = 0.6) + geom_hline(yintercept = 0) +
  labs(x = "Lag (weeks)", y = "Residual ACF", tag = "B")
save_png(pS3a | pS3b, paste0("FigS3_residual_diagnostics_", str_replace_all(b1, "[^A-Za-z]", "")), w = 16, h = 6.5)

# Fig S4: DL learning curves (first refit block, seed 1)
if (DL_READY && length(dl_hist_store)) {
  lc <- imap_dfr(dl_hist_store, ~ .x %>% mutate(model = .y)) %>%
    pivot_longer(c(train, val), names_to = "set", values_to = "loss")
  pS4 <- ggplot(lc, aes(epoch, loss, colour = set)) + geom_line(linewidth = 1.1) +
    facet_wrap(~ model, scales = "free") + scale_y_log10() +
    scale_colour_manual(values = c(train = unname(pal["blue"]), val = unname(pal["red"])),
                        labels = c("Training", "Validation"), name = NULL) +
    labs(x = "Epoch", y = "MSE loss (log scale)")
  save_png(pS4, "FigS4_DL_learning_curves", w = 16, h = 4.5 * ceiling(length(dl_hist_store) / 3))
}

} else logmsg("Sections 7-10 skipped (RUN_FORECAST = FALSE): forecast tables not re-made")

## ============================================================================
## 11  MAPS
## ============================================================================
if (RUN_MAPS && has_pkg("sf")) {
  t0 <- section_timer("11 Maps")
  library(sf); sf_use_s2(FALSE)
  get_gadm <- function(level) {
    rds <- file.path(WORK_DIR, GADM_RDS_DIR, paste0("gadm41_BGD_", level, "_pk.rds"))
    if (!is.na(GADM_RDS_DIR) && file.exists(rds) && has_pkg("terra")) {
      g <- readRDS(rds); if (inherits(g, "PackedSpatVector")) g <- terra::unwrap(g)
      return(st_as_sf(g))
    }
    if (has_pkg("geodata")) {
      g <- tryCatch(geodata::gadm("BGD", level = level, path = OUT), error = function(e) NULL)
      if (!is.null(g)) return(st_as_sf(g))
    }
    gp <- if (!is.na(GADM_LOCAL_GPKG)) GADM_LOCAL_GPKG else file.path(OUT, "gadm41_BGD.gpkg")
    if (!file.exists(gp)) tryCatch(download.file("https://geodata.ucdavis.edu/gadm/gadm4.1/gpkg/gadm41_BGD.gpkg",
                                                 gp, mode = "wb", quiet = TRUE), error = function(e) NULL)
    if (!file.exists(gp)) return(NULL)
    lay <- st_layers(gp)$name; lay <- lay[str_detect(lay, paste0(level, "$"))][1]
    st_read(gp, layer = lay, quiet = TRUE)
  }
  bgd2 <- tryCatch(get_gadm(2), error = function(e) NULL)
  bgd3 <- tryCatch(get_gadm(3), error = function(e) NULL)
  if (is.null(bgd2)) logmsg("GADM boundaries unavailable: maps skipped. Set GADM_LOCAL_GPKG.") else {
    gadm_alias <- c(brahmanbaria = "brahamanbaria", barishal = "barisal", bogura = "bogra",
                    chattogram = "chittagong", cumilla = "comilla", jashore = "jessore",
                    chapainawabganj = "nawabganj", moulvibazar = "maulvibazar", netrokona = "netrakona",
                    khagrachhari = "khagrachhari", lakshmipur = "lakshmipur", coxsbazar = "coxsbazar")
    key2 <- norm_key(bgd2$NAME_2)
    to_gadm <- function(x) {
      k <- norm_key(x); k <- ifelse(k %in% names(gadm_alias), gadm_alias[k], k)
      m <- match(k, key2)
      if (has_pkg("stringdist") && any(is.na(m) & !is.na(k)))
        m[is.na(m) & !is.na(k)] <- stringdist::amatch(k[is.na(m) & !is.na(k)], key2, method = "jw", maxDist = 0.12)
      bgd2$NAME_2[m]
    }
    catch <- dengue_all %>% filter(case_date >= win_start, case_date <= win_end_week + 6, !is.na(district_clean)) %>%
      count(district_clean) %>% mutate(NAME_2 = to_gadm(district_clean))
    save_tab(catch, "TableS_DMCH_catchment_by_district")
    m2 <- bgd2 %>% left_join(catch %>% group_by(NAME_2) %>% summarise(n = sum(n)), by = "NAME_2")
    dhaka2 <- m2 %>% filter(NAME_2 == "Dhaka")
    pts <- st_as_sf(tibble(name = c("DMCH", "BMD Dhaka station"),
                           lon = c(DMCH_LONLAT[1], BMD_LONLAT[1]), lat = c(DMCH_LONLAT[2], BMD_LONLAT[2])),
                    coords = c("lon", "lat"), crs = 4326)
    add_arrow <- function(p, ext = NULL) {
      if (has_pkg("ggspatial")) return(p +
        ggspatial::annotation_scale(location = "bl", text_face = "bold", text_cex = 1.1,
                                    text_family = BASE_FONT) +
        ggspatial::annotation_north_arrow(location = "tr", style = ggspatial::north_arrow_fancy_orienteering(text_family = BASE_FONT)))
      if (is.null(ext)) return(p)
      # fallback without ggspatial: simple north arrow + 10 km scale bar (as in the descriptive script)
      bb <- st_bbox(ext); dx <- bb["xmax"] - bb["xmin"]; dy <- bb["ymax"] - bb["ymin"]
      km10 <- 10 / (111.32 * cos(mean(bb[c("ymin", "ymax")]) * pi / 180))
      x0 <- bb["xmin"] + 0.03 * dx; y0 <- bb["ymin"] + 0.03 * dy; h <- 0.012 * dy
      ax <- bb["xmax"] - 0.05 * dx; ay <- bb["ymax"] - 0.10 * dy
      p + annotate("rect", xmin = x0 + c(0, km10 / 2), xmax = x0 + c(km10 / 2, km10), ymin = y0, ymax = y0 + h,
                   fill = c("black", "white"), colour = "black", linewidth = 0.5) +
        annotate("text", x = x0 + km10 / 2, y = y0 + 3.2 * h, label = "10 km", family = BASE_FONT,
                 fontface = "bold", size = 5.5) +
        annotate("polygon", x = c(ax - 0.02 * dx, ax, ax + 0.02 * dx), y = c(ay, ay + 0.07 * dy, ay), fill = "black") +
        annotate("text", x = ax, y = ay + 0.095 * dy, label = "N", family = BASE_FONT, fontface = "bold", size = 7)
    }
    deg_x <- scale_x_continuous(name = NULL, labels = function(x) sprintf("%.1f\u00B0E", x))
    deg_y <- scale_y_continuous(name = NULL, labels = function(x) sprintf("%.1f\u00B0N", x))
    # Map 1: study area
    pm1a <- ggplot() + geom_sf(data = bgd2, fill = "grey95", colour = "grey60", linewidth = 0.2) +
      geom_sf(data = dhaka2, fill = pal["red"], colour = "black", linewidth = 0.6) +
      labs(tag = "A") + theme(axis.text = element_text(size = BASE_SIZE * 0.6))
    pm1a <- add_arrow(pm1a, bgd2)
    dh3 <- if (!is.null(bgd3)) bgd3 %>% filter(NAME_2 == "Dhaka") else dhaka2
    pm1b <- ggplot() + geom_sf(data = dh3, fill = "#FDF2E9", colour = "grey40", linewidth = 0.3) +
      geom_sf(data = dhaka2, fill = NA, colour = "black", linewidth = 1) +
      geom_sf(data = pts, aes(shape = name, fill = name), size = 5.5, stroke = 1.2) +
      scale_shape_manual(values = c(21, 24), name = NULL) +
      scale_fill_manual(values = c(unname(pal["red"]), unname(pal["blue"])), name = NULL) +
      labs(tag = "B") + theme(axis.text = element_text(size = BASE_SIZE * 0.6))
    pm1b <- add_arrow(pm1b, dh3)
    save_png(pm1a | pm1b, "Fig1_study_area_map", w = 16, h = 9)
    # Map 2: DMCH catchment (all admissions since window start)
    pm2 <- ggplot(m2) + geom_sf(aes(fill = n), colour = "grey40", linewidth = 0.2) +
      scale_fill_viridis_c(option = "magma", direction = -1, trans = "log10", na.value = "grey92",
                           labels = comma, name = "DMCH dengue admissions") +
      geom_sf(data = pts[1, ], shape = 21, fill = pal["sky"], size = 5, stroke = 1.2) +
      theme(legend.key.width = unit(2.8, "cm"), axis.text = element_text(size = BASE_SIZE * 0.6))
    save_png(add_arrow(pm2, m2), "FigS5_DMCH_catchment_district_map", w = 10, h = 12)
    # Map 3: Dhaka district thana / upazila cases (fuzzy matched)
    if (!is.null(bgd3)) {
      # Same matching rules as the descriptive script (D7): spelling variants ->
      # GADM key; newer DMP thanas / neighbourhoods -> parent GADM thana; comma- or
      # slash-separated entries tried part by part; then Jaro-Winkler (<= 0.10).
      map_alias <- c(
        lalbag = "lalbagh", azimpur = "lalbagh", azimpurlalbag = "lalbagh",
        kamrangichor = "kamrangirchar", kamrangirchor = "kamrangirchar",
        kadomtoli = "kadamtali", kodomtoli = "kadamtali", kadomtali = "kadamtali",
        kodomtali = "kadamtali", bonshal = "bangshal", banshal = "bangshal", bongshal = "bangshal",
        shahbag = "shahbagh", shahabag = "shahbagh", dmchshahbag = "shahbagh",
        sobujbag = "sabujbagh", sabujbag = "sabujbagh", motijhil = "motijheel",
        palton = "paltan", polton = "paltan", shampur = "shyampur", sampur = "shyampur",
        sonirakhrajatrabari = "jatrabari", southjatrabari = "jatrabari",
        gandaria = "gendaria", gendaria = "gendaria",
        keranigonj = "keraniganj", karanigonj = "keraniganj",
        saver = "savar", sabar = "savar", ashulia = "savar", ashuliasabar = "savar",
        asuliasaver = "savar", ashuliasaver = "savar",
        nobabgonj = "nawabganj", nobabganj = "nawabganj", nababganj = "nawabganj",
        nababgonj = "nawabganj", damrai = "dhamrai", dhamrail = "dhamrai",
        khilgaw = "khilgaon", khilgaoun = "khilgaon", chokbazar = "chakbazar",
        chawkbazar = "chakbazar", kotawali = "kotwali", uttora = "uttara",
        kolabagan = "kalabagan", hazaribag = "hazaribagh",
        wari = "sutrapur", shajahanpur = "motijheel", shahjahanpur = "motijheel",
        mugda = "sabujbagh", banani = "gulshan", rayerbag = "kadamtali", rayarbag = "kadamtali",
        rayerbagkadomtoli = "kadamtali", najimuddinroad = "chakbazar",
        nazimuddinroad = "chakbazar", islambag = "chakbazar", islambagh = "chakbazar",
        framgat = "tejgaon", farmgate = "tejgaon", farmgat = "tejgaon",
        agargaon = "sherebanglanagar", gabtoli = "darussalam",
        zinzira = "keraniganj", jinjira = "keraniganj", zinzirakeranigonj = "keraniganj",
        zinjira = "keraniganj", jurain = "shyampur", juraine = "shyampur",
        sonirakhra = "jatrabari", shonirakhra = "jatrabari", asulia = "savar",
        uttarbadda = "badda", moddobadda = "badda", madhyabadda = "badda", batara = "badda",
        hatirjheel = "ramna", hatirjhil = "ramna", mirpur1 = "mirpur", mirpur2 = "mirpur",
        mirpur10 = "mirpur", mirpur11 = "pallabi", mirpur14 = "kafrul",
        dhakauniversity = "shahbagh", dhakaunivercity = "shahbagh", fazlerabbihall = "shahbagh")
      d3 <- bgd3 %>% filter(NAME_2 == "Dhaka"); key3 <- norm_key(d3$NAME_3)
      match_thana <- function(x) {
        k  <- norm_key(x); k <- if_else(k %in% names(map_alias), unname(map_alias[k]), k)
        mm <- match(k, key3)
        for (i in which(is.na(mm) & str_detect(x, "[,/]"))) {
          parts <- norm_key(str_split(x[i], "[,/]")[[1]])
          parts <- if_else(parts %in% names(map_alias), unname(map_alias[parts]), parts)
          hit <- match(parts, key3); hit <- hit[!is.na(hit)]
          if (length(hit)) mm[i] <- hit[1]
        }
        if (has_pkg("stringdist")) {
          miss <- is.na(mm) & !is.na(k) & nchar(k) >= 4
          mm[miss] <- stringdist::amatch(k[miss], key3, method = "jw", maxDist = 0.10)
        }
        d3$NAME_3[mm]
      }
      th <- dengue %>% filter(case_date >= win_start, case_date <= win_end_week + 6, district_clean == "Dhaka") %>%
        mutate(NAME_3 = match_thana(upazila))
      save_tab(th %>% filter(is.na(NAME_3)) %>% count(upazila, sort = TRUE), "QC_unmatched_thana_names_for_map")
      th_n <- th %>% filter(!is.na(NAME_3)) %>% count(NAME_3)
      m3 <- d3 %>% left_join(th_n, by = "NAME_3")
      pm3 <- ggplot(m3) + geom_sf(aes(fill = n), colour = "grey30", linewidth = 0.25) +
        scale_fill_viridis_c(option = "rocket", direction = -1, na.value = "grey92", name = "Admissions") +
        geom_sf(data = pts, aes(shape = name), size = 4.5, fill = "white", stroke = 1.2) +
        scale_shape_manual(values = c(21, 24), name = NULL) +
        guides(fill = guide_colourbar(order = 1), shape = guide_legend(order = 2)) +
        theme(legend.key.width = unit(2.5, "cm"), axis.text = element_text(size = BASE_SIZE * 0.6),
              legend.box = "vertical", legend.spacing.y = unit(0.2, "cm"))   # two legend rows: nothing cut off
      save_png(add_arrow(pm3 + deg_x + deg_y, m3), "Fig16_Dhaka_thana_dengue_map", w = 11, h = 12.5)
      logmsg("Thana matching: ", sum(!is.na(th$NAME_3)), " of ", nrow(th), " records (",
             round(100 * mean(!is.na(th$NAME_3)), 1), "%) matched to GADM level-3 units")
    }
  }
}

## ============================================================================
## 12  RUN LOG & SESSION INFO
## ============================================================================
sink(file.path(OUT, "session_info.txt")); print(sessionInfo()); sink()
logmsg("TOTAL RUN TIME: ", round(as.numeric(difftime(Sys.time(), t_script_start, units = "mins")), 1), " minutes")
logmsg("Outputs in: ", OUT)
###############################################################################