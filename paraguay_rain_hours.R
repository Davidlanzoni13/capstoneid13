# =============================================================================
# Project : Rainfall Shocks and Hours of Work in Paraguay
# File    : paraguay_rain_hours.R
# Purpose : Build the analysis dataset (EPH / EPHC harmonised panel + rainfall
#           panel), run the exploratory analysis and estimate / compare several
#           machine-learning models for weekly hours of work.
#
# How to run:
#   Place this script in the repository root (the folder that contains the
#   eph*.sav / ephc_*.SAV files, the R01_* / REG01_* household files and
#   "paraguay_rainfall_panel_district_updated.csv") and run
#       Rscript paraguay_rain_hours.R
#   All file paths are relative to that folder, so there is no absolute path
#   anywhere in the code.
#
# Outputs (created automatically):
#   data/base_eph.csv               harmonised person-level panel (2002-2025)
#   data/paraguay_rain_hours.csv    final modelling dataset
#   output/table_*.csv              tables reported in the paper
#   output/fig_*.pdf                figures reported in the paper
# =============================================================================


# =============================================================================
# 0. PACKAGES
# =============================================================================
# Every package is installed automatically the first time it is needed.
required_packages <- c(
  "haven",      # read SPSS .sav files
  "janitor",    # clean variable names
  "dplyr",      # data manipulation
  "tidyr",      # reshaping
  "stringr",    # string handling
  "purrr",      # functional programming helpers
  "readr",      # read / write csv
  "ggplot2",    # plots
  "scales",     # axis formatting for plots
  "caret",      # train / test split, cross-validation, model wrappers
  "ranger",     # fast random forest
  "glmnet",     # lasso / ridge regularised regression
  "xgboost",    # gradient boosting
  "knitr",      # tables
  "patchwork",  # combine plots
  "sandwich",   # cluster-robust standard errors
  "lmtest",     # coefficient tests
  "broom"       # tidy model output
)

for (pkg in required_packages) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
    library(pkg, character.only = TRUE)
  }
}

# Reproducibility
set.seed(1234)

# Output folders (relative paths only)
for (dir in c("data", "output")) {
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
}


# =============================================================================
# 1. HELPER FUNCTIONS
# =============================================================================
# All helpers below are small utilities that make the harmonisation of 27
# different survey files manageable.  Survey variable names and codes change
# almost every year, so the code looks for the first variable that exists among
# a list of alternative names.

# Clean and lower-case the variable names of a data frame
clean_names_df <- function(df) {
  df <- janitor::clean_names(df)
  names(df) <- tolower(names(df))
  df
}

# Return the first name of `alternatives` that is present in `names_available`
first_present <- function(names_available, alternatives) {
  hit <- alternatives[alternatives %in% names_available]
  if (length(hit) == 0) return(NA_character_)
  hit[1]
}

# Convert a labelled SPSS variable to a plain numeric vector
as_num <- function(x) {
  if (is.null(x)) return(NULL)
  suppressWarnings(as.numeric(haven::zap_labels(x)))
}

# Normalise text: remove accents, lower-case, keep only alphanumeric words
normalise_text <- function(x) {
  x <- iconv(as.character(x), from = "", to = "ASCII//TRANSLIT")
  x <- tolower(x)
  x <- gsub("[^a-z0-9]+", " ", x)
  trimws(x)
}

# Variable label of an SPSS variable ("" when there is no label)
variable_label <- function(x) {
  lab <- attr(x, "label")
  if (is.null(lab)) "" else as.character(lab)
}

# Find the first variable whose *label* matches one of the patterns
first_by_label <- function(df, patterns, prefix = NULL) {
  for (nm in names(df)) {
    if (!is.null(prefix) && !startsWith(nm, prefix)) next
    lab <- normalise_text(variable_label(df[[nm]]))
    if (nzchar(lab) && any(grepl(paste(patterns, collapse = "|"), lab))) return(nm)
  }
  NA_character_
}

# Official department codes of Paraguay (INE) -> normalised department names
# (identical to the names used in the rainfall panel once normalised)
DEPARTMENT_MAP <- c(
  "0"  = "asuncion",          "1"  = "concepcion",   "2"  = "san_pedro",
  "3"  = "cordillera",        "4"  = "guaira",       "5"  = "caaguazu",
  "6"  = "caazapa",           "7"  = "itapua",       "8"  = "misiones",
  "9"  = "paraguari",         "10" = "alto_parana",  "11" = "central",
  "12" = "neembucu",          "13" = "amambay",      "14" = "canindeyu",
  "15" = "presidente_hayes",  "16" = "boqueron",     "17" = "alto_paraguay"
)


# =============================================================================
# 2. MERGE PERSON AND HOUSEHOLD FILES OF ONE SURVEY YEAR
# =============================================================================
# The person file of the EPH/EPHC has no department code in most years, so the
# department (and the district) is taken from the household ("vivienda") file of
# the same survey and merged on the household identifiers upm / nvivi / nhoga.

merge_year_files <- function(person_file, household_file, path = ".", verbose = TRUE) {

  persons <- clean_names_df(haven::read_sav(file.path(path, person_file)))
  houses  <- clean_names_df(haven::read_sav(file.path(path, household_file)))

  # Household key: "upm" in most years, "ncontrol" in the oldest ones
  person_key    <- first_present(names(persons), c("upm", "ncontrol"))
  household_key <- first_present(names(houses),  c("upm", "ncontrol"))
  if (is.na(person_key) || is.na(household_key))
    stop("Household key (upm / ncontrol) not found")

  if (household_key != person_key) {
    names(houses)[names(houses) == household_key] <- person_key
  }

  keys <- c(person_key, "nvivi", "nhoga")
  missing_keys <- setdiff(keys, names(houses))
  if (length(missing_keys))
    stop("Missing keys in household file: ", paste(missing_keys, collapse = ", "))

  # Geography: department, district and urban/rural area
  geo_candidates <- c("depdis", "dptorep", "dpto", "departamento",
                      "distrito", "distri", "area")
  geo_present <- intersect(geo_candidates, names(houses))
  if (verbose) message("   geography in household file: ", paste(geo_present, collapse = ", "))

  houses_geo <- houses %>%
    select(any_of(c(keys, geo_present))) %>%
    distinct(!!!rlang::syms(keys), .keep_all = TRUE)

  # Strict renames so that the geography columns are identical across years
  if ("depdis" %in% names(houses_geo))    names(houses_geo)[names(houses_geo) == "depdis"]    <- "dist_code2"
  if ("dptorep" %in% names(houses_geo))   names(houses_geo)[names(houses_geo) == "dptorep"]   <- "dept_house"
  if ("dpto" %in% names(houses_geo))      names(houses_geo)[names(houses_geo) == "dpto"]      <- "dept_house"
  if ("distrito" %in% names(houses_geo))  names(houses_geo)[names(houses_geo) == "distrito"]  <- "district_house"
  if ("area" %in% names(houses_geo))      names(houses_geo)[names(houses_geo) == "area"]      <- "area_house"

  merged <- dplyr::left_join(persons, houses_geo, by = keys)

  if (verbose) {
    match_rate <- mean(!is.na(merged$dist_code2)) * 100
    message(sprintf("   rows = %d | district matched = %.1f%%", nrow(merged), match_rate))
  }
  merged
}


# =============================================================================
# 3. HARMONISE THE VARIABLES OF ONE SURVEY YEAR
# =============================================================================
# This function turns the raw survey file of one year into a tidy data frame
# with a fixed set of variables.  It implements the harmonisation rules of the
# thesis code (BASE_TESIS_2.R) translated to English.

harmonise_year <- function(year, df) {
  nms <- names(df)
  n   <- nrow(df)

  # --- 3.1 WEEKLY HOURS OF WORK ---------------------------------------------
  # Direct question on weekly hours first; if it is missing we add up the hours
  # worked on each day of the week (Monday to Sunday).
  hours <- rep(NA_real_, n)
  for (v in intersect(c("horabco", "horabc", "horab", "b06"), nms)) {
    x <- as_num(df[[v]])
    if (is.null(x)) next
    fill <- is.na(hours) & !is.na(x) & x > 0
    hours[fill] <- x[fill]
  }
  daily_vars <- intersect(c("b03lu", "b03ma", "b03mi", "b03ju", "b03vi", "b03sa", "b03do"), nms)
  if (length(daily_vars)) {
    m <- sapply(df[daily_vars], as_num)
    if (is.null(dim(m))) m <- matrix(m, ncol = length(daily_vars))
    daily_sum <- rowSums(m, na.rm = TRUE)
    daily_sum[apply(is.na(m), 1, all)] <- NA
    fill <- is.na(hours) & !is.na(daily_sum) & daily_sum > 0
    hours[fill] <- daily_sum[fill]
  }
  df$hours     <- hours
  df$log_hours <- log1p(df$hours)

  # --- 3.2 AGRICULTURAL EXPOSURE --------------------------------------------
  # Branch of activity and occupation, used to flag agricultural workers
  # (the group most exposed to rainfall shocks).
  branch_var <- first_present(nms, c("rama_pea", "a14rec", "a14", "p27"))
  ocup_var   <- first_present(nms, c("ocup_pea", "a13rec", "a13", "p26"))

  agro_codes <- function(x, patterns) {
    lab <- attr(x, "labels")
    if (is.null(lab)) return(integer(0))
    as.integer(lab[grepl(paste(patterns, collapse = "|"), names(lab), ignore.case = TRUE)])
  }
  branch_chr <- if (!is.na(branch_var)) as.character(as_num(df[[branch_var]])) else rep(NA_character_, n)
  ocup_chr   <- if (!is.na(ocup_var))   as.character(as_num(df[[ocup_var]]))   else rep(NA_character_, n)

  branch_agro_codes <- if (!is.na(branch_var)) agro_codes(df[[branch_var]], "agricultura") else integer(0)
  ocup_agro_codes   <- if (!is.na(ocup_var))   agro_codes(df[[ocup_var]], c("agropec", "agricult")) else integer(0)

  is_branch_agro <- if (length(branch_agro_codes))
    branch_chr %in% as.character(branch_agro_codes) else (!is.na(branch_chr) & startsWith(branch_chr, "1"))
  is_ocup_agro <- if (length(ocup_agro_codes))
    ocup_chr %in% as.character(ocup_agro_codes) else (!is.na(ocup_chr) & startsWith(ocup_chr, "6"))

  df$agro       <- as.integer(is_branch_agro | is_ocup_agro)
  df$branch_agro <- as.integer(is_branch_agro)

  # --- 3.3 GEOGRAPHY ---------------------------------------------------------
  # Department code: first two digits of the district code (dist_code2), or the
  # department code reported in the household file.
  dept_code <- rep(NA_integer_, n)
  if ("dist_code2" %in% nms) {
    dept_code <- as.integer(floor(as_num(df$dist_code2) / 100))
  }
  if ("dept_house" %in% nms) {
    alt <- as.integer(as_num(df$dept_house))
    dept_code[is.na(dept_code)] <- alt[is.na(dept_code)]
  }
  df$dept_code <- dept_code
  df$dept_norm <- unname(DEPARTMENT_MAP[as.character(dept_code)])

  # --- 3.4 INDIVIDUAL CONTROLS ----------------------------------------------
  age_var <- first_present(nms, c("p02", "edad", "p03"))
  df$age <- if (!is.na(age_var)) as_num(df[[age_var]]) else NA_real_

  # Sex: 6 = woman in every EPH/EPHC questionnaire
  female <- rep(NA_integer_, n)
  for (v in intersect(c("p06", "p05"), nms)) {
    x <- as_num(df[[v]])
    if (is.null(x)) next
    fill <- is.na(female) & !is.na(x)
    female[fill] <- as.integer(x[fill] == 6)
  }
  df$female <- female

  # Marital status: 1 = married, 2 = consensual union
  married <- rep(NA_integer_, n)
  for (v in intersect(c("p09", "p08"), nms)) {
    x <- as_num(df[[v]])
    if (is.null(x)) next
    fill <- is.na(married) & !is.na(x)
    married[fill] <- as.integer(x[fill] %in% c(1, 2))
  }
  df$married <- married

  education_var <- first_present(nms, c("anoest", "anioest", "ed0504"))
  df$years_education <- if (!is.na(education_var)) as_num(df[[education_var]]) else NA_real_
  # 99 is the "not reported" code; more than 25 years of education is not credible
  df$years_education[!is.na(df$years_education) &
                       (df$years_education < 0 | df$years_education > 25)] <- NA_real_

  # --- 3.5 URBAN / RURAL AREA -----------------------------------------------
  area_raw <- rep(NA_real_, n)
  for (v in intersect(c("area_house", "area"), nms)) {
    x <- as_num(df[[v]])
    if (is.null(x)) next
    fill <- is.na(area_raw) & !is.na(x)
    area_raw[fill] <- x[fill]
  }
  df$rural  <- as.integer(area_raw == 6)
  df$urban  <- as.integer(area_raw == 1)
  df$rural[is.na(area_raw)]  <- NA_integer_
  df$urban[is.na(area_raw)]  <- NA_integer_

  # --- 3.6 SAMPLING WEIGHT --------------------------------------------------
  weight_var <- first_present(nms, c("fex", "fexajustado", "fex_2025", "fex_2024",
                                     "fex_2023", "fex_2022", "factor"))
  df$weight <- if (!is.na(weight_var)) as_num(df[[weight_var]]) else NA_real_

  # --- 3.7 EMPLOYMENT STATUS ------------------------------------------------
  employed <- rep(NA_integer_, n)
  if ("peaa" %in% nms) employed <- as.integer(as_num(df$peaa) == 1)
  else if ("pead" %in% nms) employed <- as.integer(as_num(df$pead) == 1)
  df$employed <- employed

  # --- 3.8 INFORMALITY ------------------------------------------------------
  # Following the INE / ILO definition: dependent workers without social
  # security contributions and independent workers who do not issue invoices
  # are informal.  Family workers without pay are always informal.
  cate_var <- first_present(nms, c("cate_pea"))
  cate_codes <- if (!is.na(cate_var)) as_num(df[[cate_var]]) else rep(NA_real_, n)

  worker_group <- rep(NA_character_, n)
  cat_labels <- if (!is.na(cate_var)) attr(df[[cate_var]], "labels") else NULL
  if (!is.null(cat_labels)) {
    labels_norm <- normalise_text(names(cat_labels))
    for (i in seq_along(cat_labels)) {
      g <- dplyr::case_when(
        grepl("empleador|patron|cuenta propia", labels_norm[i]) ~ "self_employed",
        grepl("famil|no remunerad",             labels_norm[i]) ~ "unpaid_family",
        grepl("empleado|obrero|domest",         labels_norm[i]) ~ "employee",
        TRUE ~ NA_character_
      )
      if (!is.na(g)) worker_group[cate_codes == as.numeric(cat_labels[i])] <- g
    }
  }
  # Fallback when the value labels are not available: use the code layout
  if (all(is.na(worker_group)) && !is.na(cate_var)) {
    max_code <- suppressWarnings(max(cate_codes, na.rm = TRUE))
    if (is.finite(max_code) && max_code >= 7) {
      worker_group[cate_codes %in% c(1, 2, 3, 4, 8)] <- "employee"
      worker_group[cate_codes %in% c(5, 6)]          <- "self_employed"
      worker_group[cate_codes == 7]                  <- "unpaid_family"
    } else {
      worker_group[cate_codes %in% c(1, 2, 6)]       <- "employee"
      worker_group[cate_codes %in% c(3, 4)]          <- "self_employed"
      worker_group[cate_codes == 5]                  <- "unpaid_family"
    }
  }

  contributes_var <- first_by_label(df, c("aporta a una caja", "sistema de jubilaci", "asoc.*jubilaci"), prefix = "b")
  invoice_var     <- first_by_label(df, c("emite factura"), prefix = "b")
  ruc_var         <- first_by_label(df, c("tiene ruc"),    prefix = "b")
  contributes <- if (!is.na(contributes_var)) as_num(df[[contributes_var]]) else rep(NA_real_, n)
  invoice     <- if (!is.na(invoice_var))     as_num(df[[invoice_var]])     else rep(NA_real_, n)
  ruc         <- if (!is.na(ruc_var))         as_num(df[[ruc_var]])         else rep(NA_real_, n)

  # "Issues invoice" is completed with the RUC (tax id) question when missing
  invoice_ok <- invoice
  fill <- is.na(invoice_ok) & !is.na(ruc)
  invoice_ok[fill] <- ruc[fill]

  informal_num <- rep(NA_real_, n)
  is_employee   <- !is.na(worker_group) & worker_group == "employee"
  is_self       <- !is.na(worker_group) & worker_group == "self_employed"
  is_family     <- !is.na(worker_group) & worker_group == "unpaid_family"

  informal_num[is_employee & contributes == 6] <- 1   # no contribution -> informal
  informal_num[is_employee & contributes == 1] <- 2   # contributes -> formal
  informal_num[is_self & invoice_ok == 6]      <- 1
  informal_num[is_self & invoice_ok == 1]      <- 2

  # Self-employed workers without information: use firm size
  size_var <- first_present(nms, c("tama_pea"))
  if (!is.na(size_var)) {
    size <- as_num(df[[size_var]])
    missing_info <- is_self & is.na(informal_num)
    size_labels <- attr(df[[size_var]], "labels")
    alone_codes <- several_codes <- numeric(0)
    if (!is.null(size_labels)) {
      labels_size <- normalise_text(names(size_labels))
      alone_codes   <- as.numeric(size_labels[grepl("\\bsolo\\b", labels_size)])
      several_codes <- as.numeric(size_labels[grepl("personas", labels_size)])
    }
    if (length(alone_codes) || length(several_codes)) {
      informal_num[missing_info & size %in% alone_codes]   <- 1
      informal_num[missing_info & size %in% several_codes] <- 2
    } else {
      informal_num[missing_info & size == 1]     <- 1
      informal_num[missing_info & size %in% 2:9] <- 2
    }
  }
  informal_num[is_family] <- 1
  # The INE does not compute informality for the agricultural sector
  if ("branch_agro" %in% names(df)) {
    informal_num[!is.na(df$branch_agro) & df$branch_agro == 1] <- NA
  }
  df$informal <- dplyr::case_when(informal_num == 1 ~ 1L,
                                  informal_num == 2 ~ 0L,
                                  TRUE ~ NA_integer_)

  # Logical imputation for the agricultural sector: the survey does not compute
  # informality there, so ILO criteria are applied manually.
  df$informal <- dplyr::case_when(
    !is.na(df$informal) ~ df$informal,                                   # keep INE value
    worker_group == "unpaid_family" ~ 1L,                                # unpaid family = informal
    df$branch_agro == 1 & worker_group == "self_employed" &
      (invoice_ok == 6 | is.na(invoice_ok)) ~ 1L,                        # self-employed, no invoice
    df$branch_agro == 1 & is.na(df$informal) ~ 1L,                       # remaining farm workers
    TRUE ~ NA_integer_
  )

  df$worker_group <- worker_group
  df$branch       <- branch_chr

  # --- 3.9 INCOME -----------------------------------------------------------
  # Sum of all personal income components (main job and secondary jobs)
  income_components <- c("e01aimde", "e01bimde", "e01cimde", "e01dde", "e01ede",
                         "e01fde", "e01gde", "e01hde", "e01ide", "e01jde",
                         "e01kde", "e01lde", "e01mde", "e01kjde", "e02bde",
                         "e02tde", "e02l1bde", "e02l2bde", "ingrevasode",
                         "ingrealmuerzode")
  components_present <- intersect(income_components, nms)
  personal_income <- rep(NA_real_, n)
  if (length(components_present)) {
    m_income <- sapply(df[components_present], as_num)
    if (is.null(dim(m_income))) m_income <- matrix(m_income, ncol = length(components_present))
    all_missing <- apply(is.na(m_income), 1, all)
    personal_income <- rowSums(m_income, na.rm = TRUE)
    personal_income[all_missing] <- NA_real_
  }
  df$personal_income <- personal_income

  household_key <- first_present(nms, c("upm", "ncontrol"))
  household_income <- rep(NA_real_, n)
  household_size   <- rep(NA_integer_, n)
  income_pc        <- rep(NA_real_, n)
  if (!is.na(household_key) && all(c("nvivi", "nhoga") %in% nms)) {
    household_id <- interaction(df[[household_key]], df$nvivi, df$nhoga, drop = TRUE)
    household_income <- ave(personal_income, household_id,
                            FUN = function(x) if (all(is.na(x))) NA_real_ else sum(x, na.rm = TRUE))
    household_size   <- as.integer(ave(rep(1L, n), household_id, FUN = length))
    income_pc        <- household_income / household_size
  }
  df$household_income    <- household_income
  df$household_income_pc <- income_pc

  # --- 3.10 FINAL SELECTION AND SAMPLE FILTER ------------------------------
  out <- df %>%
    transmute(
      year              = as.integer(year),
      district_code     = as_num(dist_code2),
      dept_norm         = dept_norm,
      dept_code         = dept_code,
      rural             = rural,
      urban             = urban,
      hours             = hours,
      log_hours         = log_hours,
      agro              = agro,
      informal          = informal,
      worker_group      = worker_group,
      branch            = branch,
      personal_income   = personal_income,
      household_income_pc = household_income_pc,
      log_income        = log1p(personal_income),
      log_income_pc     = log1p(household_income_pc),
      age               = age,
      female            = female,
      married           = married,
      years_education   = years_education,
      weight            = weight,
      employed          = employed
    ) %>%
    filter(
      employed == 1,                    # employed people only
      !is.na(age), age >= 15, age <= 65,  # working-age population
      !is.na(hours), hours > 0, hours <= 168,  # valid weekly hours
      !is.na(dept_norm),                # known department
      !is.na(weight), weight > 0        # valid sampling weight
    )

  out
}


# =============================================================================
# 4. BUILD THE PANEL: LOOP OVER ALL SURVEY YEARS
# =============================================================================
# Person file and household file of each survey year.  Note that the survey was
# annual from 1997 to 2016 and annual again from 2022 onwards (EPHC), while
# 2017-2021 files are also available; 2001 has no file.
SURVEY_FILES <- list(
  list(year = 1998, persons = "eph1997_1998.sav",  households = "R01_EIH 1997-1998.sav"),
  list(year = 1999, persons = "eph1999.sav",       households = "R01_EPH1999.sav"),
  list(year = 2000, persons = "eph2000_2001.sav",  households = "R01_EIH2000-2001.sav"),
  list(year = 2002, persons = "eph2002.sav",       households = "R01_EPH2002.sav"),
  list(year = 2003, persons = "eph2003.sav",       households = "R01_EPH2003.sav"),
  list(year = 2004, persons = "eph2004.sav",       households = "R01_EPH2004.sav"),
  list(year = 2005, persons = "eph2005.sav",       households = "R01_EPH2005.SAV"),
  list(year = 2006, persons = "eph2006.sav",       households = "R01_EPH2006.sav"),
  list(year = 2007, persons = "eph2007.sav",       households = "R01_EPH2007.sav"),
  list(year = 2008, persons = "eph2008.sav",       households = "R01_EPH2008.SAV"),
  list(year = 2009, persons = "eph2009.sav",       households = "R01_EPH2009.SAV"),
  list(year = 2010, persons = "eph2010.sav",       households = "R01_EPH2010.sav"),
  list(year = 2011, persons = "eph2011.sav",       households = "R01_EPH2011.Sav"),
  list(year = 2012, persons = "eph2012.sav",       households = "R01_EPH2012.SAV"),
  list(year = 2013, persons = "eph2013.sav",       households = "R01_EPH2013.SAV"),
  list(year = 2014, persons = "eph2014.sav",       households = "R01_EPH2014.SAV"),
  list(year = 2015, persons = "eph2015.sav",       households = "R01_EPH2015.SAV"),
  list(year = 2016, persons = "eph2016.sav",       households = "R01_EPH2016.sav"),
  list(year = 2017, persons = "eph2017.sav",       households = "REG01_EPHC2017.SAV"),
  list(year = 2018, persons = "eph2018.sav",       households = "REG01_EPHC2018.SAV"),
  list(year = 2019, persons = "eph2019.sav",       households = "REG01_EPHC2019.SAV"),
  list(year = 2020, persons = "eph2020.sav",       households = "REG01_EPHC2020.SAV"),
  list(year = 2021, persons = "eph2021.sav",       households = "REG01_EPHC2021.SAV"),
  list(year = 2022, persons = "eph2022.SAV",       households = "REG01_EPHC_ANUAL_2022.SAV"),
  list(year = 2023, persons = "ephc_2023.SAV",     households = "REG01_EPHC_ANUAL_2023.SAV"),
  list(year = 2024, persons = "ephc_2024.SAV",     households = "REG01_EPHC_ANUAL_2024.SAV"),
  list(year = 2025, persons = "ephc_2025.SAV",     households = "REG01_EPHC_ANUAL_2025.SAV")
)

build_panel <- function(files = SURVEY_FILES, path = ".", years = NULL) {
  if (!is.null(years)) files <- Filter(function(f) f$year %in% years, files)
  results <- vector("list", length(files))
  for (i in seq_along(files)) {
    cfg <- files[[i]]
    message("\n--- Processing year ", cfg$year, " (", cfg$persons, ") ---")
    results[[i]] <- tryCatch({
      merged  <- merge_year_files(cfg$persons, cfg$households, path = path)
      panel   <- harmonise_year(cfg$year, merged)
      message("   final observations: ", nrow(panel))
      panel
    }, error = function(e) {
      message("   [ERROR] year ", cfg$year, ": ", conditionMessage(e))
      NULL
    })
  }
  dplyr::bind_rows(results)
}

message("\n>>> BUILDING THE HARMONISED EPH / EPHC PANEL")
base_eph <- build_panel()

utils::write.csv(base_eph, file.path("data", "base_eph.csv"), row.names = FALSE)
message(">> data/base_eph.csv saved (", nrow(base_eph), " rows)")


# =============================================================================
# 5. RAINFALL DATA: FROM MONTHLY SPI3 TO ANNUAL DEPARTMENT-LEVEL SHOCKS
# =============================================================================
# The rainfall file contains monthly precipitation and the 3-month Standardised
# Precipitation Index (SPI3) for every district of Paraguay since 1981.  SPI3 is
# a standardised drought index: 0 means "normal" rainfall, negative values mean
# drier than normal and values below -1 are usually classified as a drought.

rainfall <- readr::read_csv("paraguay_rainfall_panel_district_updated.csv",
                            show_col_types = FALSE)

# 5.1 Restrict to the period covered by the harmonised panel
rainfall_0225 <- rainfall %>% filter(between(year, 2002, 2025))

# 5.2 Data-quality check: every district-year must have 12 months of SPI3
incomplete <- rainfall_0225 %>%
  group_by(district = dist_code2, year) %>%
  summarise(months = n_distinct(month), spi3 = sum(!is.na(SPI3)), .groups = "drop") %>%
  filter(months != 12 | spi3 != 12)
message("   district-years with incomplete SPI3: ", nrow(incomplete))

# 5.3 District-level annual aggregates of the monthly index:
#     - mean SPI3 of the 12 months (overall wetness of the year)
#     - minimum monthly SPI3 (intensity of the worst drought month)
#     - number of dry months (SPI3 <= -1, i.e. months classified as drought)
spi3_district_year <- rainfall_0225 %>%
  group_by(dept_code = dept_code2, district = dist_code2, year) %>%
  summarise(spi3_annual = mean(SPI3),
            spi3_min    = min(SPI3),
            dry_months  = sum(SPI3 <= -1),
            .groups = "drop")

# 5.4 Department-level shocks (simple mean of the districts of the department).
#     District identifiers are not comparable across survey years, so the
#     analysis is carried out at the department level.
spi3_dept_year <- spi3_district_year %>%
  group_by(dept_code, year) %>%
  summarise(spi3_annual_dept = mean(spi3_annual),
            spi3_min_dept    = mean(spi3_min),
            dry_months_dept  = mean(dry_months),
            .groups = "drop")

# 5.5 Normalised department names (same normalisation as in the survey data)
dept_lookup <- rainfall %>%
  distinct(dept_code2, dept_name) %>%
  mutate(dept_norm = dept_name %>%
           tolower() %>%
           iconv(from = "", to = "ASCII//TRANSLIT") %>%
           str_replace_all("[^a-z0-9]+", "_") %>%
           str_replace_all("^_+|_+$", "")) %>%
  select(dept_code = dept_code2, dept_norm)

# 5.6 Coverage check: every department in the survey panel must exist in the
#     rainfall file (the join key is the official department code)
missing_depts <- setdiff(unique(base_eph$dept_code), dept_lookup$dept_code)
if (length(missing_depts))
  warning("Departments without rainfall data: ", paste(missing_depts, collapse = ", "))
message("   departments in the survey panel: ", length(unique(base_eph$dept_code)),
        " | matched to rainfall: ", length(setdiff(unique(base_eph$dept_code), missing_depts)))


# =============================================================================
# 6. MERGE THE SURVEY PANEL WITH THE RAINFALL SHOCKS
# =============================================================================
data_final <- base_eph %>%
  left_join(spi3_dept_year, by = c("dept_code", "year"))

cat("Share of observations without SPI3 after the merge:",
    round(mean(is.na(data_final$spi3_annual_dept)) * 100, 2), "%\n")

# Modelling dataset: only the variables used in the analysis
data_model <- data_final %>%
  filter(year >= 2002) %>%
  select(
    year, dept_code, dept_norm, district_code,
    hours, log_hours,
    spi3_annual_dept, spi3_min_dept, dry_months_dept,
    agro, informal, worker_group, branch,
    personal_income, household_income_pc, log_income, log_income_pc,
    age, female, married, years_education,
    rural, urban, employed, weight
  )

cat("Observations in the modelling dataset:", nrow(data_model), "\n")
cat("Missing SPI3:", round(mean(is.na(data_model$spi3_annual_dept)) * 100, 1), "%\n")

write.csv(data_model, file.path("data", "paraguay_rain_hours.csv"), row.names = FALSE)
message(">> data/paraguay_rain_hours.csv saved")


# =============================================================================
# 7. ANALYSIS SAMPLE AND FEATURES
# =============================================================================
# The unit of analysis is a person aged 15-65 who works positive hours in the
# reference week.  The outcome is the natural log of weekly hours (log_hours),
# which is approximately symmetric and makes the rainfall coefficients easy to
# read as percentage changes.
#
# Explanatory variables
#   spi3_annual_dept : annual mean of the monthly SPI3 index of the department
#                      (the rainfall shock; negative = drier than normal)
#   year             : survey year (captures national trends, e.g. COVID-19)
#   age, age_sq      : age in years and its square
#   years_education  : years of schooling
#   female, married  : sex and marital status
#   rural            : lives in a rural area
#   agro             : works in agriculture (the most weather-exposed sector)
#   informal         : works in the informal sector
#   worker_group     : employee / self-employed / unpaid family worker
#   dept_norm        : department fixed effects (16 departments)
#
# Income is deliberately excluded from the predictors: it is a mediator of the
# hours decision (a drought changes hours partly *through* earnings) and would
# absorb part of the effect we want to measure.  This is discussed in the report.

model_data <- readr::read_csv(file.path("data", "paraguay_rain_hours.csv"),
                              show_col_types = FALSE)

analysis <- model_data %>%
  mutate(
    female       = factor(female, levels = c(0, 1), labels = c("male", "female")),
    married      = factor(married, levels = c(0, 1), labels = c("not_married", "married")),
    rural        = factor(rural, levels = c(0, 1), labels = c("urban", "rural")),
    agro         = factor(agro, levels = c(0, 1), labels = c("non_agricultural", "agricultural")),
    informal     = factor(informal, levels = c(0, 1), labels = c("formal", "informal")),
    worker_group = factor(worker_group,
                          levels = c("employee", "self_employed", "unpaid_family")),
    dept_norm    = factor(dept_norm),
    age_sq       = age^2
  )

predictors <- c("spi3_annual_dept", "year", "age", "age_sq", "years_education",
                "female", "married", "rural", "agro", "informal",
                "worker_group", "dept_norm")

# Complete cases on the variables used by the models (missingness is < 0.3%)
analysis <- analysis %>%
  filter(complete.cases(across(all_of(c("log_hours", predictors)))))

cat("Analysis sample:", nrow(analysis), "observations |",
    n_distinct(analysis$dept_norm), "departments |",
    min(analysis$year), "-", max(analysis$year), "\n")

# Design matrix with dummy variables: required by glmnet and xgboost, and it
# makes all four models see exactly the same information.
design_matrix <- model.matrix(~ ., data = analysis[, predictors])[, -1]
model_frame   <- as.data.frame(design_matrix)
model_frame$log_hours <- analysis$log_hours


# =============================================================================
# 8. DESCRIPTIVE STATISTICS AND EXPLORATORY FIGURES
# =============================================================================
# Table 1: descriptive statistics of the analysis sample, overall and by
# agricultural status (weighted by the sampling weights).
# Weighted share of a 0/1 variable, overall and by sector
share_row <- function(label, flag) {
  agro_flag <- analysis$agro == "agricultural"
  tibble(variable     = label,
         overall_mean = weighted_mean(flag, analysis$weight),
         overall_sd   = NA_real_,
         agro_mean    = weighted_mean(flag[agro_flag], analysis$weight[agro_flag]),
         nonagro_mean = weighted_mean(flag[!agro_flag], analysis$weight[!agro_flag]))
}

desc_vars <- c("hours", "log_hours", "spi3_annual_dept", "spi3_min_dept",
               "dry_months_dept", "age", "years_education")

weighted_mean <- function(x, w) sum(x * w, na.rm = TRUE) / sum(w[!is.na(x)])
weighted_sd   <- function(x, w) {
  mu <- weighted_mean(x, w)
  sqrt(sum(w[!is.na(x)] * (x[!is.na(x)] - mu)^2) / sum(w[!is.na(x)]))
}

descriptives <- purrr::map_dfr(desc_vars, function(v) {
  agro_flag <- analysis$agro == "agricultural"
  tibble(
    variable     = v,
    overall_mean = weighted_mean(analysis[[v]], analysis$weight),
    overall_sd   = weighted_sd(analysis[[v]], analysis$weight),
    agro_mean    = weighted_mean(analysis[[v]][agro_flag], analysis$weight[agro_flag]),
    nonagro_mean = weighted_mean(analysis[[v]][!agro_flag], analysis$weight[!agro_flag])
  )
}) %>%
  bind_rows(
    share_row("female_share",   as.numeric(analysis$female == "female")),
    share_row("informal_share", as.numeric(analysis$informal == "informal")),
    share_row("rural_share",    as.numeric(analysis$rural == "rural"))
  )

print(descriptives)
write.csv(descriptives, file.path("output", "table_descriptives.csv"), row.names = FALSE)

# Figure 1: distribution of weekly hours
fig1 <- ggplot(analysis, aes(x = hours)) +
  geom_histogram(binwidth = 2, fill = "#2c7fb8", colour = NA) +
  labs(x = "Weekly hours of work", y = "Number of workers",
       title = "Distribution of weekly hours of work",
       subtitle = "Employed population aged 15-65, Paraguay 2002-2025") +
  theme_minimal()
ggsave(file.path("output", "fig1_hours_distribution.pdf"), fig1, width = 7, height = 4)

# Figure 2: average hours by rainfall-shock decile, agriculture vs the rest
#           (survey-weighted means with 95% confidence intervals)
spi3_deciles <- analysis %>%
  mutate(spi3_decile = ntile(spi3_annual_dept, 10)) %>%
  group_by(spi3_decile, agro) %>%
  summarise(mean_hours = weighted_mean(hours, weight),
            se = sqrt(weighted_sd(hours, weight)^2 / n()),
            mean_spi3 = mean(spi3_annual_dept),
            .groups = "drop")

fig2 <- ggplot(spi3_deciles, aes(x = mean_spi3, y = mean_hours, colour = agro)) +
  geom_point(size = 2.5) +
  geom_errorbar(aes(ymin = mean_hours - 1.96 * se, ymax = mean_hours + 1.96 * se), width = 0.02) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.8) +
  labs(x = "Annual mean SPI3 of the department (deciles)", y = "Average weekly hours",
       colour = "Sector",
       title = "Hours of work and rainfall shocks",
       subtitle = "Survey-weighted means by decile of the annual SPI3 index") +
  theme_minimal()
ggsave(file.path("output", "fig2_hours_vs_spi3.pdf"), fig2, width = 7, height = 4.5)

# Figure 3: evolution of the two key variables over time
yearly <- analysis %>%
  group_by(year) %>%
  summarise(mean_hours = weighted_mean(hours, weight),
            mean_spi3  = mean(spi3_annual_dept), .groups = "drop")

fig3a <- ggplot(yearly, aes(year, mean_hours)) +
  geom_line(colour = "#2c7fb8", linewidth = 0.9) + geom_point(size = 1.6) +
  labs(x = NULL, y = "Average weekly hours", title = "Average hours worked per year") +
  theme_minimal()
fig3b <- ggplot(yearly, aes(year, mean_spi3)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_line(colour = "#d95f0e", linewidth = 0.9) + geom_point(size = 1.6) +
  labs(x = NULL, y = "Mean SPI3", title = "Average rainfall index per year") +
  theme_minimal()
ggsave(file.path("output", "fig3_time_series.pdf"),
       fig3a / fig3b, width = 7, height = 6)


# =============================================================================
# 9. TRAIN / TEST SPLIT AND CROSS-VALIDATION SET-UP
# =============================================================================
# A 70/30 split is used: with almost 290,000 observations, 30% (about 87,000
# workers) gives very precise out-of-sample error estimates, while 70% leaves
# enough data for the flexible models (random forest and boosting) to be fitted
# without running into memory or time constraints.  The split is stratified on
# the outcome so that both samples have the same distribution of hours.
set.seed(1234)
train_index <- createDataPartition(model_frame$log_hours, p = 0.70, list = FALSE)
train_set <- model_frame[train_index, ]
test_set  <- model_frame[-train_index, ]

cat("Training rows:", nrow(train_set), "| Test rows:", nrow(test_set), "\n")

# 3-fold cross-validation inside the training set.  Five or ten folds would give
# a slightly less noisy estimate, but every extra fold costs a full refit of the
# random forest and of the boosted trees on ~200,000 rows; three folds keep the
# script within a reasonable running time while still protecting against
# over-fitting the tuning parameters.
control <- trainControl(method = "cv", number = 3, savePredictions = "final")


# =============================================================================
# 10. MODEL ESTIMATION
# =============================================================================
# Four algorithms are compared, from the simplest to the most flexible:
#   1. Linear regression (OLS)     - benchmark and interpretable model
#   2. Elastic net (glmnet)        - linear with regularisation and variable
#                                    selection, useful with many dummies
#   3. Random forest (ranger)      - non-linear, captures interactions
#   4. Gradient boosting (XGBoost) - sequential trees, usually the strongest
#                                    off-the-shelf learner for tabular data

train_x <- train_set[, setdiff(names(train_set), "log_hours")]
train_y <- train_set$log_hours

# --- 10.1 Models fitted with caret ------------------------------------------
# Extra arguments are passed to the underlying package (ranger); they are kept
# out of the tuning grid so that every model sees exactly the same data.
caret_models <- list(
  ols = list(method = "lm", tune_grid = NULL, extra = list()),
  elastic_net = list(method = "glmnet",
                     tune_grid = expand.grid(alpha = c(0, 0.5, 1),
                                             lambda = c(0.001, 0.01, 0.1)),
                     extra = list()),
  random_forest = list(method = "ranger",
                       tune_grid = expand.grid(mtry = c(5, 10),
                                               splitrule = "variance",
                                               min.node.size = 20),
                       extra = list(num.trees = 300, num.threads = 4,
                                    importance = "impurity"))
)

fitted_models <- list()
cv_rmse       <- c()
timings       <- c()

for (model_name in names(caret_models)) {
  spec <- caret_models[[model_name]]
  message("\n>>> Fitting ", model_name)
  start_time <- Sys.time()

  set.seed(1234)
  fitted_models[[model_name]] <- do.call(train, c(
    list(x = train_x, y = train_y, method = spec$method,
         tuneGrid = spec$tune_grid, trControl = control, metric = "RMSE"),
    spec$extra
  ))

  timings[model_name] <- as.numeric(difftime(Sys.time(), start_time, units = "mins"))
  cv_rmse[model_name] <- min(fitted_models[[model_name]]$results$RMSE)
  message("    best tuning: ",
          paste(names(fitted_models[[model_name]]$bestTune),
                fitted_models[[model_name]]$bestTune, sep = "=", collapse = ", "))
  message("    CV RMSE: ", round(cv_rmse[model_name], 4),
          " | time: ", round(timings[model_name], 1), " min")
}

# --- 10.2 Gradient boosting with the native XGBoost API ---------------------
# caret's xgbTree wrapper is not compatible with xgboost >= 3.0, so the native
# API is used instead.  xgb.cv() performs the same 3-fold cross-validation and
# adds early stopping: the number of boosting rounds is not fixed in advance but
# chosen as the iteration with the lowest out-of-fold RMSE.
xgb_params <- list(
  objective        = "reg:squarederror",
  eta              = 0.05,    # learning rate
  max_depth        = 6,       # depth of each tree
  subsample        = 0.8,     # row subsampling, controls over-fitting
  colsample_bytree = 0.8,     # column subsampling
  min_child_weight = 5,
  nthread          = 4
)

fit_xgboost <- function(x, y, params = xgb_params, nrounds = 800, nfold = 3) {
  dtrain <- xgboost::xgb.DMatrix(as.matrix(x), label = y)
  set.seed(1234)
  cv <- xgboost::xgb.cv(params = params, data = dtrain, nrounds = nrounds,
                        nfold = nfold, early_stopping_rounds = 50,
                        verbose = 0, metrics = "rmse")
  best_rounds <- cv$early_stop$best_iteration
  booster <- xgboost::xgb.train(params = params, data = dtrain,
                                nrounds = best_rounds, verbose = 0)
  list(model = booster,
       cv_rmse = min(cv$evaluation_log$test_rmse_mean),
       best_rounds = best_rounds)
}

message("\n>>> Fitting xgboost")
start_time <- Sys.time()
xgb_result <- fit_xgboost(train_x, train_y)
fitted_models$xgboost <- xgb_result$model
cv_rmse["xgboost"]     <- xgb_result$cv_rmse
timings["xgboost"]     <- as.numeric(difftime(Sys.time(), start_time, units = "mins"))
message("    best number of rounds: ", xgb_result$best_rounds)
message("    CV RMSE: ", round(cv_rmse["xgboost"], 4),
        " | time: ", round(timings["xgboost"], 1), " min")

# Uniform prediction interface for caret models and for the XGBoost booster
predict_model <- function(model, newdata) {
  # The outcome is dropped so that the same data frame can be passed to every
  # model (XGBoost is strict about the number of columns).
  newdata <- newdata[, setdiff(names(newdata), "log_hours"), drop = FALSE]
  if (inherits(model, "xgb.Booster")) {
    predict(model, newdata = as.matrix(newdata))
  } else {
    predict(model, newdata)
  }
}


# =============================================================================
# 11. OUT-OF-SAMPLE PERFORMANCE
# =============================================================================
# The test set is used only here, once, after all tuning has been completed.
model_results <- purrr::map_dfr(names(fitted_models), function(model_name) {
  predictions <- predict_model(fitted_models[[model_name]], test_set)
  tibble(
    model          = model_name,
    cv_rmse        = cv_rmse[model_name],
    test_rmse      = RMSE(predictions, test_set$log_hours),
    test_mae_log   = MAE(predictions, test_set$log_hours),
    test_mae_hours = mean(abs(expm1(predictions) - expm1(test_set$log_hours))),
    test_r2        = cor(predictions, test_set$log_hours)^2,
    minutes        = timings[model_name]
  )
}) %>%
  arrange(test_rmse)

print(model_results)
write.csv(model_results, file.path("output", "table_model_comparison.csv"), row.names = FALSE)

# Figure 4: comparison of the out-of-sample error
fig4 <- ggplot(model_results, aes(x = reorder(model, -test_rmse), y = test_rmse)) +
  geom_col(fill = "#2c7fb8", width = 0.6) +
  geom_text(aes(label = round(test_rmse, 4)), vjust = -0.4, size = 3.4) +
  labs(x = NULL, y = "Test RMSE (log hours)",
       title = "Out-of-sample error by model") +
  theme_minimal()
ggsave(file.path("output", "fig4_model_comparison.pdf"), fig4, width = 6.5, height = 4)

# Errors by sector: the flexible models should gain most where the relationship
# between hours and the environment is non-linear (agriculture).
best_model_name  <- model_results$model[1]
best_model       <- fitted_models[[best_model_name]]
test_predictions <- predict_model(best_model, test_set)

error_by_group <- tibble(
  log_hours  = test_set$log_hours,
  prediction = test_predictions,
  agro       = analysis$agro[-train_index]
) %>%
  group_by(agro) %>%
  summarise(rmse = RMSE(prediction, log_hours),
            r2 = cor(prediction, log_hours)^2, .groups = "drop")
print(error_by_group)
write.csv(error_by_group, file.path("output", "table_error_by_sector.csv"), row.names = FALSE)


# =============================================================================
# 12. INTERPRETATION: WHAT DO THE MODELS SAY ABOUT RAINFALL?
# =============================================================================
# 12.1 Linear model with department and year fixed effects, with standard errors
#      clustered at the department level.  This is the specification used to read
#      the rainfall coefficient: identification comes from deviations of the
#      department's rainfall from its own average and from the national average
#      of the same year.
fe_model <- lm(log_hours ~ spi3_annual_dept + age + age_sq + years_education +
                 female + married + rural + agro + informal + worker_group +
                 factor(dept_norm) + factor(year),
               data = analysis, weights = weight)

cluster_vcov <- sandwich::vcovCL(fe_model, cluster = ~ dept_norm, type = "HC1")
fe_results   <- lmtest::coeftest(fe_model, vcov = cluster_vcov)

fe_table <- tibble(
  term      = rownames(fe_results),
  estimate  = fe_results[, 1],
  std_error = fe_results[, 2],
  statistic = fe_results[, 3],
  p_value   = fe_results[, 4]
) %>%
  filter(term %in% c("spi3_annual_dept", "age", "age_sq", "years_education",
                     "femalefemale", "marriedmarried", "ruralrural",
                     "agroagricultural", "informalinformal",
                     "worker_groupself_employed", "worker_groupunpaid_family"))

print(fe_table, n = 20)
write.csv(fe_table, file.path("output", "table_ols_fixed_effects.csv"), row.names = FALSE)

spi3_sd <- sd(analysis$spi3_annual_dept)
cat("\nEffect of a one-standard-deviation fall in SPI3 (", round(spi3_sd, 3),
    ") on hours:", round(100 * (1 - exp(-spi3_sd * fe_table$estimate[1])), 2), "%\n")

# 12.2 Heterogeneity: does the rainfall shock hit agricultural and rural workers
#      differently?  Interaction terms in the fixed-effects model.
interaction_model <- lm(log_hours ~ spi3_annual_dept * agro +
                          spi3_annual_dept * rural +
                          age + age_sq + years_education + female + married +
                          informal + worker_group + factor(dept_norm) + factor(year),
                        data = analysis, weights = weight)
interaction_vcov  <- sandwich::vcovCL(interaction_model, cluster = ~ dept_norm, type = "HC1")
interaction_table <- broom::tidy(lmtest::coeftest(interaction_model, vcov = interaction_vcov)) %>%
  filter(grepl("spi3_annual_dept", term))
print(interaction_table)
write.csv(interaction_table, file.path("output", "table_ols_interactions.csv"), row.names = FALSE)

# 12.3 Variable importance of the two tree-based models, rescaled to 0-100 so
#      that the two algorithms can be compared in the same plot.
importance_table <- bind_rows(
  varImp(fitted_models$random_forest)$importance %>%
    tibble::rownames_to_column("variable") %>%
    transmute(variable, raw_importance = Overall, model = "random_forest"),
  xgboost::xgb.importance(model = fitted_models$xgboost) %>%
    as_tibble() %>%
    transmute(variable = Feature, raw_importance = Gain, model = "xgboost")
) %>%
  group_by(model) %>%
  mutate(importance = 100 * raw_importance / max(raw_importance)) %>%
  ungroup()

write.csv(importance_table, file.path("output", "table_variable_importance.csv"), row.names = FALSE)

top_importance <- importance_table %>%
  group_by(model) %>%
  slice_max(importance, n = 12) %>%
  ungroup()

fig5 <- ggplot(top_importance, aes(x = reorder(variable, importance), y = importance)) +
  geom_col(fill = "#2c7fb8") +
  coord_flip() +
  facet_wrap(~ model, scales = "free") +
  labs(x = NULL, y = "Variable importance (0-100)",
       title = "Variable importance of the tree-based models") +
  theme_minimal()
ggsave(file.path("output", "fig5_variable_importance.pdf"), fig5, width = 8, height = 5)

# 12.4 Partial dependence of the rainfall index: how do the fitted models expect
#      hours to change when the drought index moves, holding the rest of the
#      variables at their observed distribution?
partial_dependence <- function(model, data, variable, grid, n_sample = 5000, seed = 99) {
  set.seed(seed)
  sample_rows <- data[sample(nrow(data), n_sample), ]
  values <- vapply(grid, function(g) {
    sample_rows[[variable]] <- g
    mean(predict_model(model, sample_rows))
  }, numeric(1))
  tibble(value = grid, prediction = values)
}

spi3_grid <- seq(quantile(analysis$spi3_annual_dept, 0.02),
                 quantile(analysis$spi3_annual_dept, 0.98), length.out = 25)

pd_data <- bind_rows(
  partial_dependence(fitted_models$random_forest, train_set, "spi3_annual_dept", spi3_grid) %>%
    mutate(model = "random_forest"),
  partial_dependence(fitted_models$xgboost, train_set, "spi3_annual_dept", spi3_grid) %>%
    mutate(model = "xgboost")
)
write.csv(pd_data, file.path("output", "table_partial_dependence.csv"), row.names = FALSE)

fig6 <- ggplot(pd_data, aes(x = value, y = expm1(prediction), colour = model)) +
  geom_line(linewidth = 1) +
  labs(x = "Annual mean SPI3 of the department", y = "Predicted weekly hours",
       colour = "Model",
       title = "Partial dependence of hours of work on the rainfall index") +
  theme_minimal()
ggsave(file.path("output", "fig6_partial_dependence.pdf"), fig6, width = 7, height = 4.5)

# 12.5 Descriptive check: average hours in dry years vs normal years
drought_check <- analysis %>%
  mutate(regime = ifelse(dry_months_dept >= 4, "dry year (>= 4 dry months)",
                         "normal / wet year")) %>%
  group_by(regime, agro) %>%
  summarise(mean_hours = weighted_mean(hours, weight), n = n(), .groups = "drop")
print(drought_check)
write.csv(drought_check, file.path("output", "table_drought_regimes.csv"), row.names = FALSE)


# 12.6 Robustness of the rainfall effect to the definition of the shock.
#      The annual mean of SPI3 may hide the effect of short but intense droughts,
#      so the fixed-effects model is re-estimated with two alternative measures:
#      the driest month of the year and the number of drought months.
alt_shocks <- c("spi3_annual_dept", "spi3_min_dept", "dry_months_dept")

alt_table <- purrr::map_dfr(alt_shocks, function(shock) {
  f <- as.formula(paste0("log_hours ~ ", shock, " + age + age_sq + years_education +
                         female + married + rural + agro + informal + worker_group +
                         factor(dept_norm) + factor(year)"))
  m  <- lm(f, data = analysis, weights = weight)
  ct <- lmtest::coeftest(m, vcov = sandwich::vcovCL(m, cluster = ~ dept_norm, type = "HC1"))
  tibble(shock         = shock,
         estimate      = ct[2, 1],
         std_error     = ct[2, 2],
         p_value       = ct[2, 4],
         sd            = sd(analysis[[shock]]),
         effect_1sd_pct = 100 * (exp(-sd(analysis[[shock]]) * ct[2, 1]) - 1))
})
print(alt_table)
write.csv(alt_table, file.path("output", "table_alternative_shocks.csv"), row.names = FALSE)


# =============================================================================
# 13. ROBUSTNESS: TRAIN IN THE PAST, TEST IN THE FUTURE
# =============================================================================
# A random split can be optimistic because the same years appear in the training
# and in the test set.  As a check, the best model is re-fitted on 2002-2018 and
# evaluated on 2019-2025, which mimics the real use of the model: predicting
# hours for years that were not observed when the model was estimated.  The
# hyper-parameters found above are kept, so that only the data change.
past   <- model_frame[analysis$year <= 2018, ]
future <- model_frame[analysis$year >= 2019, ]
past_x <- past[, setdiff(names(past), "log_hours")]
future_x <- future[, setdiff(names(future), "log_hours")]

if (best_model_name == "xgboost") {
  temporal_model <- fit_xgboost(past_x, past$log_hours)$model
} else {
  set.seed(1234)
  temporal_model <- do.call(train, c(
    list(x = past_x, y = past$log_hours,
         method = caret_models[[best_model_name]]$method,
         tuneGrid = fitted_models[[best_model_name]]$bestTune,
         trControl = control, metric = "RMSE"),
    caret_models[[best_model_name]]$extra
  ))
}

temporal_rmse <- RMSE(predict_model(temporal_model, future_x), future$log_hours)
cat("Temporal validation (train 2002-2018, test 2019-2025):",
    best_model_name, "RMSE =", round(temporal_rmse, 4), "\n")
write.csv(tibble(model = best_model_name, train = "2002-2018", test = "2019-2025",
                 rmse = temporal_rmse),
          file.path("output", "table_temporal_validation.csv"), row.names = FALSE)


# =============================================================================
# 14. END OF SCRIPT
# =============================================================================
message("\n>>> All outputs written to data/ and output/")
