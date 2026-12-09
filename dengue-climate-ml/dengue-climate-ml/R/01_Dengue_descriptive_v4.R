###############################################################################
#  DENGUE (DMCH) - DESCRIPTIVE FIGURES & TABLES  (v4)
#  Annual morbidity / case-fatality, age-sex structure, CFR by age & sex,
#  district & upazila caseload, age by outcome, Dhaka thana maps by year.
#
#  v4 changes (manuscript revision, Dec 2026)
#   - 2022 excluded by default as well (register has gaps in several months of
#     2022, only 153 records), consistent with the time-series window
#   - Titles off by default (journals put titles in captions)
#   - GADM3_FILE path typo fixed ("gadmgadm41..." -> ".../gadm/gadm41...")
#   - New tables: CFR range by year (lower bound / known-outcome / upper bound
#     incl. undated "Died"), CFR by sex with 95% CI, CFR by residence (Dhaka
#     district vs referred from outside) by year  -> reviewer comments c32, c59, c62, c63
#
#  v3 changes
#   - Partial years excluded (default 2021 and 2026)
#   - Deaths = CONFIRMED deaths only (a recorded date of death). Records
#     labelled "Died" without a date of death are reclassified:
#       discharge date present -> Recovered/Discharged, otherwise -> Unconfirmed
#   - All patients are NS1-positive admissions; "Unconfirmed" = discharge
#     outcome not recorded (dengue itself is confirmed)
#   - Age groups recomputed from age (0-4 = under 5 years, etc.)
#   - District and upazila spellings harmonised
#   - D7: year-wise Dhaka district thana map of NS1-positive admissions
#   - Times New Roman throughout; PNG only (600 dpi)
###############################################################################

## ============================================================================
## 0  SETTINGS  -  EDIT THESE ONLY
## ============================================================================
WORK_DIR      <- "path/to/your/project_folder"   # EDIT: folder holding the data files
DENGUE_FILE   <- "dengue_clean.csv"          # put inside WORK_DIR
OUT_DIR_NAME  <- "outputs_v4_descriptive"   # separate from the main script's outputs_v4

EXCLUDE_YEARS <- c(2021, 2022, 2026)         # partial/incomplete years (Aug-Dec 2021; gaps in 2022; Jan-Jun 2026)
                                             # set c(2021, 2026) to reproduce the v3 figures

BASE_FONT   <- "Times New Roman"
BASE_SIZE   <- 18
FIG_DPI     <- 600
SHOW_TITLES <- FALSE                         # TRUE to print titles on the figures

## ============================================================================
## 1  PACKAGES, THEME, HELPERS
## ============================================================================
pkgs <- c("dplyr", "tidyr", "readr", "lubridate", "stringr", "ggplot2",
          "scales", "ragg", "tibble")
need <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(need)) install.packages(need, dependencies = TRUE)
for (p in pkgs) suppressPackageStartupMessages(library(p, character.only = TRUE))
select <- dplyr::select; filter <- dplyr::filter

OUT <- file.path(WORK_DIR, OUT_DIR_NAME)
FIG <- file.path(OUT, "figures"); TAB <- file.path(OUT, "tables")
for (d in c(OUT, FIG, TAB)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

pal <- c(blue = "#0072B2", orange = "#E69F00", green = "#009E73", red = "#D55E00",
         purple = "#CC79A7", sky = "#56B4E9", yellow = "#E8B02A")

theme_desc <- function(base = BASE_SIZE) {
  theme_classic(base_size = base, base_family = BASE_FONT) +
    theme(text         = element_text(family = BASE_FONT, colour = "black"),
          plot.title   = element_text(face = "bold", size = base * 1.1, hjust = 0.5),
          axis.title   = element_text(face = "bold", size = base * 1.05),
          axis.text    = element_text(face = "bold", size = base * 0.85, colour = "black"),
          axis.line    = element_line(linewidth = 1, colour = "black"),
          axis.ticks   = element_line(linewidth = 0.8, colour = "black"),
          legend.title = element_text(face = "bold", size = base * 0.85),
          legend.text  = element_text(size = base * 0.8),
          panel.grid.major = element_line(colour = "grey88", linewidth = 0.5))
}
theme_set(theme_desc())
ttl <- function(x) if (SHOW_TITLES) ggtitle(x) else NULL
txt <- function(...) geom_text(family = BASE_FONT, fontface = "bold", ...)

save_png <- function(p, name, w = 10, h = 6.67) {
  f <- file.path(FIG, paste0(name, ".png"))
  ggsave(f, p, width = w, height = h, dpi = FIG_DPI, device = ragg::agg_png, bg = "white")
  message("saved: ", basename(f))
}
save_tab <- function(df, name) write_excel_csv(df, file.path(TAB, paste0(name, ".csv")))
norm_key <- function(x) str_replace_all(str_to_lower(x), "[^a-z]", "")

# dates: the clean file is ISO (yyyy-mm-dd); older exports were m/d/yyyy
parse_d <- function(x) {
  x <- str_trim(x); x[x %in% c("", "NA")] <- NA
  iso <- mean(str_detect(x[!is.na(x)], "^\\d{4}-\\d{1,2}-\\d{1,2}")) > 0.9
  suppressWarnings(as.Date(parse_date_time(x, orders = if (iso) "ymd" else c("mdy", "dmy"))))
}

wilson <- function(x, n, z = 1.96) {
  p <- x / n; den <- 1 + z^2 / n
  ctr <- (p + z^2 / (2 * n)) / den
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / den
  tibble(lo = pmax(0, ctr - half), hi = pmin(1, ctr + half))
}

## ============================================================================
## 2  DATA
## ============================================================================
raw <- read_csv(file.path(WORK_DIR, DENGUE_FILE), show_col_types = FALSE,
                col_types = cols(.default = col_character()))
qc <- tibble(step = "Raw records", n = nrow(raw))

district_dict <- c(
  bagerhat="Bagerhat", bagethat="Bagerhat", baghaihat="Bagerhat", bagherhat="Bagerhat",
  bahgerhat="Bagerhat", bhagerhat="Bagerhat", bagura="Bogura", bogra="Bogura", bogura="Bogura",
  bandarbane="Bandarban", bandarban="Bandarban", barguna="Barguna", borguna="Barguna",
  barishal="Barishal", birishal="Barishal", borishal="Barishal", bbaria="Brahmanbaria",
  brahmanbaria="Brahmanbaria", bhola="Bhola", bhula="Bhola", vhola="Bhola", vhula="Bhola",
  bicrompur="Munshiganj", bikrampur="Munshiganj", bikrompur="Munshiganj", chadpur="Chandpur",
  chandpur="Chandpur", chnadpur="Chandpur", faridpganj="Chandpur",
  chapainawabganj="Chapai Nawabganj", chapainawaganj="Chapai Nawabganj",
  chattagram="Chattogram", chattogram="Chattogram", chittagong="Chattogram",
  chawadanga="Chuadanga", chuadanga="Chuadanga", chudanga="Chuadanga", shuadanga="Chuadanga",
  comilla="Cumilla", comillah="Cumilla", cumilla="Cumilla", coxbazar="Cox's Bazar",
  coxsbazar="Cox's Bazar", dhaka="Dhaka", savar="Dhaka", saver="Dhaka", dohar="Dhaka",
  dinajpur="Dinajpur", fani="Feni", feni="Feni", faridpur="Faridpur", foridpur="Faridpur",
  gabindogonj="Gaibandha", gobindaganj="Gaibandha", gaibanda="Gaibandha",
  gaibandha="Gaibandha", sundorgonj="Gaibandha", gazipur="Gazipur", joydebpur="Gazipur",
  gopalganj="Gopalganj", gopalgonj="Gopalganj", habiganj="Habiganj", habigonj="Habiganj",
  hobegonj="Habiganj", hobigabj="Habiganj", hobiganj="Habiganj", hobigonj="Habiganj",
  jalokati="Jhalokati", jalukathi="Jhalokati", jhalakathi="Jhalokati",
  jhalokathi="Jhalokati", jhalokati="Jhalokati", jamalpur="Jamalpur", tarakandi="Jamalpur",
  jashore="Jashore", jasore="Jashore", jessore="Jashore", josser="Jashore", jossore="Jashore",
  jhenaida="Jhenaidah", jhenaidah="Jhenaidah", jhinaidah="Jhenaidah", joypurhat="Joypurhat",
  kaukhali="Pirojpur", khagrachari="Khagrachhari", khagrachori="Khagrachhari",
  khulna="Khulna", kishergonj="Kishoreganj", kishorgonj="Kishoreganj",
  kishoreganj="Kishoreganj", voirob="Kishoreganj", kurigram="Kurigram", kushtia="Kushtia",
  kustia="Kushtia", laksmipur="Lakshmipur", laxmipur="Lakshmipur", lakshmipur="Lakshmipur",
  lalmonirhat="Lalmonirhat", madaripur="Madaripur", madarpur="Madaripur", magura="Magura",
  maherpur="Meherpur", meherpur="Meherpur", merpur="Meherpur", manikganj="Manikganj",
  manikgonj="Manikganj", maymonsing="Mymensingh", mymansingh="Mymensingh",
  mymenshing="Mymensingh", mymensingh="Mymensingh", muktagasa="Mymensingh",
  nandail="Mymensingh", eshongonj="Mymensingh", molvibazar="Moulvibazar",
  moulovibazar="Moulvibazar", moulvibazar="Moulvibazar", munshiganj="Munshiganj",
  munshigonj="Munshiganj", narail="Narail", norail="Narail", narashindi="Narsingdi",
  narsingdi="Narsingdi", norshindi="Narsingdi", narayangonj="Narayanganj",
  narayanganj="Narayanganj", nareyangonj="Narayanganj", rupganj="Narayanganj",
  shiddikgonj="Narayanganj", sanorga="Narayanganj", nator="Natore", natore="Natore",
  natrokuna="Netrokona", netrokona="Netrokona", netrokuna="Netrokona", nauga="Naogaon",
  nouga="Naogaon", nowga="Naogaon", nowgaon="Naogaon", naogaon="Naogaon",
  nilphamari="Nilphamari", noakhali="Noakhali", sonaimuri="Noakhali", pabna="Pabna",
  pachoghor="Panchagarh", panchagarh="Panchagarh", panchoghor="Panchagarh",
  panchogur="Panchagarh", patuakhali="Patuakhali", patukhali="Patuakhali",
  potuakhali="Patuakhali", pirojpur="Pirojpur", ferojpur="Pirojpur", rajbari="Rajbari",
  rajshahi="Rajshahi", rajshi="Rajshahi", rangamati="Rangamati", rangpur="Rangpur",
  rongpur="Rangpur", sariatpur="Shariatpur", shariatpur="Shariatpur",
  shariyatpur="Shariatpur", shoriyatpur="Shariatpur", satkhira="Satkhira",
  shatkhira="Satkhira", serajgonj="Sirajganj", sherajganj="Sirajganj",
  shirajgonj="Sirajganj", sirajganj="Sirajganj", sirajgonj="Sirajganj", serpur="Sherpur",
  sherpur="Sherpur", sonamganj="Sunamganj", sonamgonj="Sunamganj", sunamganj="Sunamganj",
  sunamgonj="Sunamganj", sylhet="Sylhet", tangail="Tangail", tangile="Tangail",
  thakurgaon="Thakurgaon", thakurgawn="Thakurgaon", thakurgram="Thakurgaon")

# upazila / thana spelling variants -> canonical key
thana_alias <- c(
  lalbag = "lalbagh", azimpur = "lalbagh", azimpurlalbag = "lalbagh",
  kamrangichor = "kamrangirchar", kamrangirchor = "kamrangirchar",
  kadomtoli = "kadamtali", kodomtoli = "kadamtali", kadomtali = "kadamtali",
  kodomtali = "kadamtali", bonshal = "bangshal", banshal = "bangshal",
  bongshal = "bangshal", shahbag = "shahbagh", shahabag = "shahbagh",
  dmchshahbag = "shahbagh", sobujbag = "sabujbagh", sabujbag = "sabujbagh",
  motijhil = "motijheel", palton = "paltan", polton = "paltan", shampur = "shyampur",
  sampur = "shyampur", sonirakhrajatrabari = "jatrabari", southjatrabari = "jatrabari",
  gendaria = "gandaria", keranigonj = "keraniganj", karanigonj = "keraniganj",
  saver = "savar", sabar = "savar", ashuliasabar = "savar", asuliasaver = "savar",
  ashuliasaver = "savar", nobabgonj = "nawabganj", nobabganj = "nawabganj",
  nababganj = "nawabganj", damrai = "dhamrai", dhamrail = "dhamrai",
  khilgaw = "khilgaon", khilgaoun = "khilgaon", chokbazar = "chakbazar",
  kotawali = "kotwali", uttora = "uttara", kolabagan = "kalabagan",
  fotulla = "fatulla", fotullah = "fatulla", fatullah = "fatulla",
  siddirgonj = "siddirganj", shiddirganj = "siddirganj", shiddirgonj = "siddirganj",
  sonargaw = "sonargaon", sonargao = "sonargaon", hazaribag = "hazaribagh",
  sador = "sadar", sodor = "sadar", sadar = "sadar")
not_a_place <- c("", "na", "no", "dmch", "dhaka", "nil", "none")

dengue <- raw %>%
  mutate(adm_date   = parse_d(d_adm), entry_date = parse_d(d_entry),
         disch_date = parse_d(d_disch), death_date = parse_d(dod),
         case_date  = coalesce(adm_date, entry_date),
         year       = year(case_date),
         age        = suppressWarnings(as.numeric(age)),
         sex        = factor(str_to_upper(str_trim(sex)), levels = c("M", "F"),
                             labels = c("Male", "Female")),
         age_group  = cut(age, c(-Inf, 5, 15, 25, 50, Inf), right = FALSE,
                          labels = c("0-4", "5-14", "15-24", "25-49", "50+")),
         district_clean = unname(district_dict[norm_key(district)]),
         outcome_raw = str_trim(outcome))

qc <- bind_rows(qc, tibble(step = "Unparseable admission/entry date", n = sum(is.na(dengue$case_date))))
dengue <- dengue %>% filter(!is.na(case_date))
n0 <- nrow(dengue)
dengue <- dengue %>% distinct(name, age, sex, case_date, district, .keep_all = TRUE)
qc <- bind_rows(qc, tibble(step = "Duplicate records removed", n = n0 - nrow(dengue)))

# ---- confirmed-death outcome ------------------------------------------------
dengue <- dengue %>%
  mutate(outcome3 = case_when(
    !is.na(death_date)                                ~ "Died",
    outcome_raw == "Died" & !is.na(disch_date)        ~ "Recovered/Discharged",
    outcome_raw == "Died"                             ~ "Unconfirmed",
    outcome_raw == "Unconfirmed"                      ~ "Unconfirmed",
    TRUE                                              ~ "Recovered/Discharged"),
    outcome3 = factor(outcome3, levels = c("Recovered/Discharged", "Unconfirmed", "Died")),
    died = as.integer(outcome3 == "Died"))
qc <- bind_rows(qc,
                tibble(step = "Labelled 'Died' but no date of death -> Recovered/Discharged (discharge date present)",
                       n = sum(dengue$outcome_raw == "Died" & is.na(dengue$death_date) & !is.na(dengue$disch_date))),
                tibble(step = "Labelled 'Died' but no date of death -> Unconfirmed (no discharge date)",
                       n = sum(dengue$outcome_raw == "Died" & is.na(dengue$death_date) & is.na(dengue$disch_date))))
save_tab(dengue %>% count(year, outcome_label_original = outcome_raw, outcome_v3 = outcome3),
         "QC_outcome_reclassification_by_year")

# ---- drop partial years ----------------------------------------------------------
qc <- bind_rows(qc, tibble(step = paste0("Records in excluded partial years (",
                                         paste(EXCLUDE_YEARS, collapse = ", "), ")"),
                           n = sum(dengue$year %in% EXCLUDE_YEARS)))
d <- dengue %>% filter(!year %in% EXCLUDE_YEARS)
qc <- bind_rows(qc, tibble(step = "Records analysed", n = nrow(d)),
                tibble(step = "Confirmed deaths analysed", n = sum(d$died)))
save_tab(qc, "QC_record_flow")
YR_LAB <- paste0(min(d$year), "\u2013", max(d$year))
message("Analysing ", nrow(d), " admissions, ", sum(d$died), " confirmed deaths, years ", YR_LAB)

## ============================================================================
## 3  FIGURES
## ============================================================================
# ---- D1  Annual morbidity and case-fatality -------------------------------------
yr <- d %>% group_by(year) %>%
  summarise(cases = n(), deaths = sum(died), .groups = "drop") %>%
  mutate(cfr = 100 * deaths / cases,
         lo = 100 * wilson(deaths, cases)$lo, hi = 100 * wilson(deaths, cases)$hi)
save_tab(yr %>% mutate(across(c(cfr, lo, hi), ~ round(.x, 2))), "Table_yearly_morbidity_mortality_confirmed_deaths")

# ---- CFR sensitivity to the death definition (reviewer comments c32, c59) --------
exact_ci <- function(x, n) { b <- binom.test(x, n)$conf.int; sprintf("%.2f (%.2f-%.2f)", 100 * x / n, 100 * b[1], 100 * b[2]) }
cfr_range <- d %>% group_by(year) %>%
  summarise(admissions = n(), confirmed_deaths = sum(died),
            died_label_no_date = sum(outcome_raw %in% "Died" & is.na(death_date)),
            outcome_not_recorded = sum(outcome3 == "Unconfirmed"), .groups = "drop") %>%
  bind_rows(summarise(., year = NA, across(-year, sum))) %>%
  rowwise() %>%
  mutate(CFR_lower_pct = exact_ci(confirmed_deaths, admissions),
         CFR_known_outcome_pct = exact_ci(confirmed_deaths, admissions - outcome_not_recorded),
         CFR_upper_pct = exact_ci(confirmed_deaths + died_label_no_date, admissions)) %>%
  ungroup() %>% mutate(year = if_else(is.na(year), "All years", as.character(year)))
save_tab(cfr_range, "TableS_CFR_range_by_year_death_definition")

# ---- CFR by sex and by residence (referral severity, reviewer comment c63) --------
cfr_grp <- function(dat, grp) dat %>% filter(!is.na({{ grp }})) %>% group_by(group = as.character({{ grp }})) %>%
  summarise(admissions = n(), deaths = sum(died), .groups = "drop") %>%
  rowwise() %>% mutate(CFR_pct_95CI = exact_ci(deaths, admissions)) %>% ungroup()
save_tab(bind_rows(cfr_grp(d, sex) %>% mutate(by = "Sex", year = "All years"),
                   d %>% mutate(residence = if_else(district_clean %in% "Dhaka", "Dhaka district resident",
                                                    "Outside Dhaka district (referred)")) %>%
                     { bind_rows(cfr_grp(., residence) %>% mutate(year = "All years"),
                                 bind_rows(lapply(sort(unique(.$year)), function(y)
                                   cfr_grp(filter(., year == y), residence) %>% mutate(year = as.character(y))))) } %>%
                     mutate(by = "Residence")) %>% select(by, year, group, admissions, deaths, CFR_pct_95CI),
         "TableS_CFR_by_sex_and_residence")
cfr_lim <- max(5, ceiling(max(yr$cfr) + 1))
y_top   <- max(yr$cases) * 1.12               # head-room for the bar labels
sc      <- y_top / cfr_lim                     # CFR (%) -> left-axis scale
pD1 <- ggplot(yr, aes(factor(year))) +
  geom_col(aes(y = cases), fill = pal["blue"], colour = "black", linewidth = 0.9, width = 0.62) +
  txt(aes(y = cases, label = comma(cases)), vjust = -0.6, size = 6) +
  geom_line(aes(y = cfr * sc, group = 1), colour = pal["red"], linewidth = 1.6) +
  geom_point(aes(y = cfr * sc), colour = pal["red"], size = 4.5) +
  geom_label(aes(y = cfr * sc, label = sprintf("%.2f%%", cfr)), family = BASE_FONT,
             fontface = "bold", colour = pal["red"], size = 5.5, nudge_y = y_top * 0.05,
             label.size = 0, fill = "white", label.padding = unit(0.12, "lines")) +
  scale_y_continuous("Annual dengue cases (n)", labels = comma,
                     limits = c(0, y_top), expand = c(0, 0),
                     sec.axis = sec_axis(~ . / sc, name = "Case-fatality rate (%)",
                                         breaks = pretty(c(0, cfr_lim)))) +
  labs(x = "Year") + ttl(paste0("Annual Dengue Morbidity and Case-Fatality, ", YR_LAB)) +
  theme(axis.title.y.right = element_text(colour = pal["red"], face = "bold"),
        axis.text.y.right  = element_text(colour = pal["red"], face = "bold"),
        axis.line.y.right  = element_line(colour = "black", linewidth = 1))
save_png(pD1, "D1_annual_morbidity_case_fatality")

# ---- D2  Age-sex pyramid --------------------------------------------------------
pyr <- d %>% filter(!is.na(age_group), !is.na(sex)) %>% count(age_group, sex)
sex_n <- d %>% filter(!is.na(age_group), !is.na(sex)) %>% count(sex)
sex_lab <- setNames(paste0(sex_n$sex, " (n=", comma(sex_n$n), ")"), sex_n$sex)
lim <- max(pyr$n) * 1.18
pD2 <- ggplot(pyr, aes(x = age_group, y = if_else(sex == "Male", -n, n), fill = sex)) +
  geom_col(colour = "black", linewidth = 0.9, width = 0.8) +
  txt(aes(label = comma(n), hjust = if_else(sex == "Male", 1.08, -0.08)), size = 5.2) +
  coord_flip() +
  scale_y_continuous(labels = function(x) comma(abs(x)), limits = c(-lim, lim),
                     breaks = pretty(c(-lim, lim))) +
  scale_fill_manual(values = c(Male = unname(pal["blue"]), Female = unname(pal["orange"])),
                    labels = sex_lab, breaks = c("Female", "Male"), name = NULL) +
  labs(x = "Age group (years)", y = "Number of patients (n)") +
  ttl("Age-Sex Distribution of Dengue Patients") +
  theme(legend.position = c(0.86, 0.13), legend.background = element_blank(),
        legend.key.size = unit(0.9, "cm"))
save_png(pD2, "D2_age_sex_pyramid")

# ---- D3  CFR by age group and sex (Wilson 95% CI) ---------------------------------
cfr_as <- d %>% filter(!is.na(age_group), !is.na(sex)) %>%
  group_by(age_group, sex) %>% summarise(n = n(), deaths = sum(died), .groups = "drop") %>%
  mutate(cfr = 100 * deaths / n, lo = 100 * wilson(deaths, n)$lo, hi = 100 * wilson(deaths, n)$hi,
         sex = factor(sex, levels = c("Female", "Male")))
save_tab(cfr_as %>% mutate(across(c(cfr, lo, hi), ~ round(.x, 2))), "Table_CFR_by_age_sex_confirmed_deaths")
dodge <- position_dodge(width = 0.8)
pD3 <- ggplot(cfr_as, aes(age_group, cfr, fill = sex)) +
  geom_col(position = dodge, colour = "black", linewidth = 0.9, width = 0.75) +
  geom_errorbar(aes(ymin = lo, ymax = hi), position = dodge, width = 0.25, linewidth = 0.9) +
  geom_text(aes(y = hi, label = sprintf("%.1f", cfr)), position = dodge, vjust = -0.6,
            family = BASE_FONT, fontface = "bold", size = 5) +
  scale_fill_manual(values = c(Female = unname(pal["orange"]), Male = unname(pal["blue"])),
                    breaks = c("Female", "Male"), name = "Sex") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  labs(x = "Age group (years)", y = "Case-fatality rate (%)") +
  ttl("Case-Fatality Rate by Age Group and Sex (95% Wilson CI)")
save_png(pD3, "D3_CFR_by_age_sex", w = 10.5)

# ---- D4  Top 15 districts -------------------------------------------------------
dist_n <- d %>% filter(!is.na(district_clean)) %>% count(district_clean, sort = TRUE)
save_tab(dist_n, "Table_cases_by_district")
save_tab(d %>% filter(is.na(district_clean)) %>% count(district, sort = TRUE), "QC_unmatched_district_names")
top_d <- head(dist_n, 15)
pD4 <- ggplot(top_d, aes(reorder(district_clean, n), n)) +
  geom_col(fill = pal["green"], colour = "black", linewidth = 0.9, width = 0.78) +
  txt(aes(label = comma(n)), hjust = -0.12, size = 5.2) +
  coord_flip() +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0, 0.12))) +
  labs(x = "District / City", y = "Number of patients (n)") +
  ttl("Top 15 Districts by Dengue Caseload")
save_png(pD4, "D4_top15_districts", w = 10, h = 7.4)

# ---- D5  Age distribution by outcome (violin + box) ----------------------------------
out_n <- d %>% filter(!is.na(age)) %>% count(outcome3)
out_lab <- setNames(paste0(out_n$outcome3, "\n(n=", comma(out_n$n), ")"), out_n$outcome3)
pD5 <- ggplot(d %>% filter(!is.na(age)), aes(outcome3, age, fill = outcome3)) +
  geom_violin(colour = "black", linewidth = 1.1, trim = TRUE, scale = "width", alpha = 0.9) +
  geom_boxplot(width = 0.12, fill = "black", colour = "black", outlier.shape = NA,
               coef = 1.5, linewidth = 0.6) +
  stat_summary(fun = median, geom = "crossbar", width = 0.11, colour = "white",
               linewidth = 0.5) +
  scale_fill_manual(values = c(`Recovered/Discharged` = unname(pal["blue"]),
                               Unconfirmed = unname(pal["yellow"]),
                               Died = unname(pal["red"])), guide = "none") +
  scale_x_discrete(labels = out_lab) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.04))) +
  labs(x = "Patient outcome", y = "Age (years)") +
  ttl("Age Distribution by Patient Outcome")
save_png(pD5, "D5_age_by_outcome")
save_tab(d %>% filter(!is.na(age)) %>% group_by(outcome3) %>%
           summarise(n = n(), median = median(age), q1 = quantile(age, .25),
                     q3 = quantile(age, .75), .groups = "drop"), "Table_age_by_outcome")

# ---- D6  Top 15 upazilas / thanas (harmonised) ---------------------------------------
up <- d %>%
  mutate(k = norm_key(upazila),
         k = if_else(k %in% names(thana_alias), unname(thana_alias[k]), k)) %>%
  filter(!is.na(k), !k %in% not_a_place) %>%
  mutate(label = case_when(
    k == "sadar" & !is.na(district_clean) ~ paste0("Sadar (", district_clean, ")"),
    k == "sadar"                          ~ "Sadar (district unknown)",
    TRUE                                  ~ str_to_title(k)))
up_n <- up %>% count(label, sort = TRUE)
save_tab(up_n, "Table_cases_by_upazila_harmonised")
save_tab(d %>% mutate(k = norm_key(upazila)) %>% filter(is.na(k) | k %in% not_a_place) %>%
           count(upazila, sort = TRUE), "QC_upazila_not_a_place")
pD6 <- ggplot(head(up_n, 15), aes(reorder(label, n), n)) +
  geom_col(fill = pal["purple"], colour = "black", linewidth = 0.9, width = 0.78) +
  txt(aes(label = comma(n)), hjust = -0.12, size = 5.2) +
  coord_flip() +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0, 0.12))) +
  labs(x = "Upazila / Thana", y = "Number of patients (n)") +
  ttl("Top 15 Upazilas/Thanas by Dengue Caseload")
save_png(pD6, "D6_top15_upazilas", w = 10, h = 7.4)

# ---- D7  Dhaka district map: NS1-positive admissions by thana, year-wise ------------
#  One panel per analysed year (same colour classes in every panel, so years are
#  directly comparable). Patients = NS1-positive DMCH admissions whose residence
#  district is Dhaka; residence thana matched to GADM v4.1 level-3 units.
#  Needs: sf + terra (GADM file is a packed terra SpatVector); stringdist optional.
GADM3_FILE <- file.path(WORK_DIR, "outputs_v3/gadm/gadm41_BGD_3_pk.rds")   # edit if stored elsewhere

for (p in c("sf", "terra")) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
suppressPackageStartupMessages(library(sf))
sf::sf_use_s2(FALSE)

if (!file.exists(GADM3_FILE)) {                       # download once if missing
  if (!requireNamespace("geodata", quietly = TRUE)) install.packages("geodata")
  dir.create(dirname(GADM3_FILE), showWarnings = FALSE, recursive = TRUE)
  geodata::gadm("BGD", level = 3, path = dirname(GADM3_FILE))
  GADM3_FILE <- list.files(dirname(GADM3_FILE), "BGD_3.*\\.rds$", full.names = TRUE,
                           recursive = TRUE)[1]
}
g3 <- readRDS(GADM3_FILE)
if (inherits(g3, "PackedSpatVector")) g3 <- terra::unwrap(g3)
if (!inherits(g3, "sf")) g3 <- sf::st_as_sf(g3)
dh3 <- g3 %>% filter(NAME_2 == "Dhaka") %>% select(NAME_3)
dh_outline <- dh3 %>% summarise()                      # district boundary (dissolved)

# --- thana name matching --------------------------------------------------------------
# 1) spelling variants -> GADM key; 2) neighbourhoods/newer thanas -> parent GADM thana
#    (GADM v4.1 pre-dates the newer DMP thanas, e.g. Wari was split from Sutrapur);
# 3) Jaro-Winkler fuzzy match (max distance 0.10). Everything unmatched -> QC table.
gadm_key   <- norm_key(dh3$NAME_3)
map_alias  <- c(
  # spelling variants
  lalbag = "lalbagh", azimpur = "lalbagh", azimpurlalbag = "lalbagh",
  kamrangichor = "kamrangirchar", kamrangirchor = "kamrangirchar",
  kadomtoli = "kadamtali", kodomtoli = "kadamtali", kadomtali = "kadamtali",
  kodomtali = "kadamtali", bonshal = "bangshal", banshal = "bangshal", bongshal = "bangshal",
  shahbag = "shahbagh", shahabag = "shahbagh", dmchshahbag = "shahbagh",
  sobujbag = "sabujbagh", sabujbag = "sabujbagh", motijhil = "motijheel",
  palton = "paltan", polton = "paltan", shampur = "shyampur", sampur = "shyampur",
  sonirakhrajatrabari = "jatrabari", southjatrabari = "jatrabari",
  gandaria = "gendaria", gendaria = "gendaria",        # GADM spells it "Gendaria"
  keranigonj = "keraniganj", karanigonj = "keraniganj",
  saver = "savar", sabar = "savar", ashulia = "savar", ashuliasabar = "savar",
  asuliasaver = "savar", ashuliasaver = "savar",
  nobabgonj = "nawabganj", nobabganj = "nawabganj", nababganj = "nawabganj",
  nababgonj = "nawabganj", damrai = "dhamrai", dhamrail = "dhamrai",
  khilgaw = "khilgaon", khilgaoun = "khilgaon", chokbazar = "chakbazar",
  chawkbazar = "chakbazar", kotawali = "kotwali", uttora = "uttara",
  kolabagan = "kalabagan", hazaribag = "hazaribagh", darussalam = "darussalam",
  sherebanglanagar = "sherebanglanagar",
  # neighbourhoods / newer thanas -> parent GADM thana
  wari = "sutrapur", shajahanpur = "motijheel", shahjahanpur = "motijheel",
  mugda = "sabujbagh", banani = "gulshan", rayerbag = "kadamtali", rayarbag = "kadamtali",
  rayerbagkadomtoli = "kadamtali", najimuddinroad = "chakbazar",
  nazimuddinroad = "chakbazar", islambag = "chakbazar", islambagh = "chakbazar",
  framgat = "tejgaon", farmgate = "tejgaon", farmgat = "tejgaon",
  agargaon = "sherebanglanagar", gabtoli = "darussalam",
  zinzira = "keraniganj", jinjira = "keraniganj", zinzirakeranigonj = "keraniganj",
  zinjira = "keraniganj", jurain = "shyampur", juraine = "shyampur",
  sonirakhra = "jatrabari", shonirakhra = "jatrabari", asulia = "savar",
  uttarbadda = "badda", moddobadda = "badda", madhyabadda = "badda",
  dhakauniversity = "shahbagh", dhakaunivercity = "shahbagh", fazlerabbihall = "shahbagh")

match_thana <- function(x) {
  k  <- norm_key(x)
  k  <- if_else(k %in% names(map_alias), unname(map_alias[k]), k)
  mm <- match(k, gadm_key)
  # comma/slash-separated entries ("Ashulia, Savar"): try each part
  miss <- which(is.na(mm) & str_detect(x, "[,/]"))
  for (i in miss) {
    parts <- norm_key(str_split(x[i], "[,/]")[[1]])
    parts <- if_else(parts %in% names(map_alias), unname(map_alias[parts]), parts)
    hit   <- match(parts, gadm_key); hit <- hit[!is.na(hit)]
    if (length(hit)) mm[i] <- hit[1]
  }
  if (requireNamespace("stringdist", quietly = TRUE)) {
    miss <- is.na(mm) & !is.na(k) & nchar(k) >= 4
    mm[miss] <- stringdist::amatch(k[miss], gadm_key, method = "jw", maxDist = 0.10)
  }
  dh3$NAME_3[mm]
}

th <- d %>% filter(district_clean == "Dhaka") %>%
  mutate(NAME_3 = match_thana(upazila))
save_tab(th %>% filter(is.na(NAME_3)) %>% count(upazila, sort = TRUE),
         "QC_unmatched_thana_names_D7_map")
th_match <- th %>% count(year, matched = !is.na(NAME_3)) %>%
  tidyr::pivot_wider(names_from = matched, values_from = n, values_fill = 0) %>%
  transmute(year, dhaka_district_admissions = `TRUE` + `FALSE`,
            matched_to_thana = `TRUE`, pct_matched = round(100 * `TRUE` / (`TRUE` + `FALSE`), 1))
save_tab(th_match, "QC_thana_matching_by_year_D7_map")
message("D7 thana matching: ", sum(!is.na(th$NAME_3)), " of ", nrow(th),
        " Dhaka-district admissions matched")

yrs  <- sort(unique(d$year))
cnt  <- th %>% filter(!is.na(NAME_3)) %>% count(year, NAME_3)
save_tab(cnt %>% tidyr::pivot_wider(names_from = year, values_from = n, values_fill = 0) %>%
           arrange(NAME_3), "Table_Dhaka_thana_admissions_by_year")

# every thana x every year (so zero-case thanas are drawn, not left blank)
yr_lab <- th_match %>% mutate(lab = paste0(year, "  (n = ", comma(matched_to_thana), ")"))
yr_lab <- setNames(yr_lab$lab, yr_lab$year)
m7 <- tidyr::crossing(year = yrs, NAME_3 = dh3$NAME_3) %>%
  left_join(cnt, by = c("year", "NAME_3")) %>%
  mutate(n = replace_na(n, 0L)) %>%
  left_join(dh3, by = "NAME_3") %>% st_as_sf() %>%
  mutate(panel = factor(yr_lab[as.character(year)], levels = yr_lab[as.character(yrs)]))

# fixed classes shared by all years
brk  <- c(-Inf, 0, 5, 20, 50, 100, 200, Inf)
clab <- c("0", "1–5", "6–20", "21–50", "51–100", "101–200", ">200")
m7$cls <- cut(m7$n, brk, labels = clab, right = TRUE)
cls_col <- c("#F2F2F2", "#FDE0C5", "#FBB97F", "#F4845F", "#D7473C", "#9E1E3C", "#4A0D2F")
names(cls_col) <- clab

# north arrow + 10 km scale bar, drawn on the first panel only (no extra packages)
bb    <- st_bbox(dh3)
km10  <- 10 / (111.32 * cos(mean(bb[c("ymin", "ymax")]) * pi / 180))
x0    <- bb["xmin"] + 0.01; y0 <- bb["ymin"] + 0.008
p1    <- factor(levels(m7$panel)[1], levels = levels(m7$panel))
sbar  <- tibble(panel = p1, x = x0 + c(0, km10 / 2), xend = x0 + c(km10 / 2, km10),
                fill = c("black", "white"))
ax    <- bb["xmax"] - 0.035; ay <- bb["ymax"] - 0.07
arrow_df <- tibble(panel = p1, x = c(ax - 0.014, ax, ax + 0.014), y = c(ay, ay + 0.055, ay))

pD7 <- ggplot(m7) +
  geom_sf(aes(fill = cls), colour = "grey35", linewidth = 0.25) +
  geom_sf(data = dh_outline, fill = NA, colour = "black", linewidth = 0.9, inherit.aes = FALSE) +
  facet_wrap(~ panel, ncol = 2) +
  scale_fill_manual(values = cls_col, drop = FALSE,
                    name = "NS1-positive admissions per thana") +
  geom_rect(data = sbar, aes(xmin = x, xmax = xend, ymin = y0, ymax = y0 + 0.007, fill = NULL),
            fill = sbar$fill, colour = "black", linewidth = 0.5, inherit.aes = FALSE) +
  geom_text(data = sbar[1, ], aes(x = x0 + km10 / 2, y = y0 + 0.022), label = "10 km",
            family = BASE_FONT, fontface = "bold", size = 6, colour = "black",
            inherit.aes = FALSE) +
  geom_polygon(data = arrow_df, aes(x, y), fill = "black", inherit.aes = FALSE) +
  geom_text(data = arrow_df[2, ], aes(x, y + 0.02), label = "N", family = BASE_FONT,
            fontface = "bold", size = 7.5, colour = "black", inherit.aes = FALSE) +
  # plain-text degree labels (sf's default labels ignore bold)
  scale_x_continuous(breaks = c(90.0, 90.2, 90.4),
                     labels = function(x) sprintf("%.1f\u00B0E", x)) +
  scale_y_continuous(breaks = c(23.6, 23.8, 24.0),
                     labels = function(x) sprintf("%.1f\u00B0N", x)) +
  coord_sf(xlim = bb[c("xmin", "xmax")] + c(-0.005, 0.005),
           ylim = bb[c("ymin", "ymax")] + c(-0.005, 0.03), expand = FALSE) +
  labs(x = NULL, y = NULL) +
  ttl(paste0("NS1-Positive Dengue Admissions by Thana, Dhaka District, ", YR_LAB)) +
  guides(fill = guide_legend(nrow = 1, title.position = "top", title.hjust = 0.5,
                             label.position = "bottom", keywidth = unit(2.4, "cm"),
                             keyheight = unit(0.9, "cm"),
                             override.aes = list(colour = "black", linewidth = 0.5))) +
  theme_desc(BASE_SIZE + 4) +
  theme(panel.border     = element_rect(colour = "black", fill = NA, linewidth = 1),
        axis.line        = element_blank(),
        axis.text        = element_text(face = "bold", colour = "black", size = BASE_SIZE * 0.95),
        strip.background = element_rect(fill = "grey90", colour = "black", linewidth = 1),
        strip.text       = element_text(face = "bold", colour = "black", size = BASE_SIZE * 1.3,
                                        margin = margin(8, 0, 8, 0)),
        panel.spacing    = unit(1.4, "lines"),
        panel.grid.major = element_line(colour = "grey88", linewidth = 0.4),
        legend.position  = "bottom",
        legend.title     = element_text(face = "bold", colour = "black", size = BASE_SIZE * 1.2),
        legend.text      = element_text(face = "bold", colour = "black", size = BASE_SIZE * 1.05),
        legend.margin    = margin(10, 10, 10, 10),
        plot.margin      = margin(15, 25, 15, 15))

n_row <- ceiling(length(yrs) / 2)
save_png(pD7, "D7_Dhaka_thana_NS1_admissions_by_year", w = 16, h = 8.6 * n_row + 3)

sink(file.path(OUT, "session_info.txt")); print(sessionInfo()); sink()
message("Done. Outputs in: ", OUT)
###############################################################################