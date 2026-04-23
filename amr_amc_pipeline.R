# =============================================================================
# AMR–AMC dynamic panel
# -----------------------------------------------------------------------------
# Pipeline:
#   1. Missing-data audit per variable (% missing + N countries)
#   2. Handling of missing values: within-country linear interpolation
#      and extrapolation for short gaps
#   3. Within-country demeaning, then LASSO variable selection with
#      k-fold cross-validation
#   4. Arellano–Bond dynamic panel GMM on selected covariates,
#      with three specifications per bacterium–antibiotic pair:
#        M1-BASE : average short-term effect of AMC
#        M2-ASYM : asymmetric response to increases vs decreases in AMC
#        M3-INIT : interaction with baseline AMR level
#   5. Results tables with coefficients, 95% CIs, significance stars,
#      AR(1), AR(2) and Sargan diagnostics, exported to CSV.
# =============================================================================

# ---------------------------- Dependencies -----------------------------------
library(dplyr)
library(tidyr)
library(zoo)       # na.approx for interpolation/extrapolation
library(glmnet)    # LASSO with CV
library(plm)       # pgmm for Arellano-Bond
library(car)       # for vif test
library(purrr)

# ---------------------------- 0. Inputs --------------------------------------
# Expected data frame `data` with at least:
#   - country (character or factor)
#   - Year    (integer)
#   - Pathogen, AMClass (factors, e.g. ESCCOL/CAMCOL/CAMJEJ and AMP/CEPH/FQ/TET)
#   - perc : AMR resistance rate (0-100)
#   - DDD_hum : human antibiotic consumption (DDD/1000 inhabitants/day)
#   - all candidate covariates (numeric)
#
# The vector `candidate_covariates` below lists all variables that LASSO may
# choose from. Adapt it to your own dataset.

id_vars        <- c("country", "Year", "Pathogen", "AMClass")
outcome        <- "perc"
key_exposure   <- "DDD_hum"
# All other numeric variables considered by LASSO (adapt to your dataset)
candidate_covariates <- setdiff(
  names(data)[sapply(data, is.numeric)],
  c(id_vars, outcome, key_exposure)
)

# Bacterium-antibiotic pairs studied
pairs <- expand.grid(
  Pathogen   = unique(data$Pathogen),
  AMClass    = unique(data$AMClass),
  stringsAsFactors = FALSE
) %>%
  semi_join(distinct(data, Pathogen, AMClass), by = c("Pathogen","AMClass"))

# =============================================================================
# 1. MISSING-DATA AUDIT
# =============================================================================
missing_audit <- function(df, vars) {
  out <- tibble(
    Variable     = vars,
    Pct_missing  = sapply(vars, function(v) round(100 * mean(is.na(df[[v]])), 2)),
    N_countries  = sapply(vars, function(v) length(unique(df$country[!is.na(df[[v]])])))
  )
  out %>% arrange(desc(Pct_missing))
}

audit_all <- missing_audit(data, c(outcome, key_exposure, candidate_covariates))
write.csv(audit_all, "missing_data_audit.csv", row.names = FALSE)

# =============================================================================
# 2. IMPUTATION: within-country linear interpolation + extrapolation
# =============================================================================
# We do NOT impute the dependent variable (AMR): country-years with missing
# AMR are dropped from the relevant model. Only covariates are interpolated.

interpolate_within <- function(df, vars) {
  df %>%
    arrange(country, Year) %>%
    group_by(country) %>%
    mutate(across(all_of(vars),
                  ~ tryCatch(
                    as.numeric(na.approx(.x, x = Year, rule = 2, na.rm = FALSE)),
                    error = function(e) .x
                  ))) %>%
    ungroup()
}

data_imputed <- interpolate_within(data, c(key_exposure, candidate_covariates))

# =============================================================================
# 3. LASSO VARIABLE SELECTION
# -----------------------------------------------------------------------------
# With panel data, LASSO cannot be applied directly: country fixed effects
# must be purged first. We within-country-demean all variables (AMR, AMC and
# candidate covariates) and then run LASSO with k-fold cross-validation,
# retaining the set of covariates at lambda.1se.
# =============================================================================

within_demean <- function(df, vars) {
  df %>%
    group_by(country) %>%
    mutate(across(all_of(vars), ~ .x - mean(.x, na.rm = TRUE))) %>%
    ungroup()
}

run_lasso <- function(df_pair, candidates, outcome, key_exposure) {
  
  all_vars <- c(outcome, key_exposure, candidates)
  df_dm    <- within_demean(df_pair, all_vars)
  
  df_model <- df_dm %>%
    select(all_of(all_vars)) %>%
    filter(complete.cases(.))
  
  if (nrow(df_model) < 30) return(character(0))
  
  y <- df_model[[outcome]]
  X <- as.matrix(df_model[, c(key_exposure, candidates)])
  
  # k-fold CV (default k = 10)
  cvfit <- cv.glmnet(X, y, alpha = 1, standardize = TRUE)
  
  # Coefficients at lambda.1se (more parsimonious than lambda.min)
  co <- coef(cvfit, s = "lambda.1se")
  selected <- rownames(co)[which(co[,1] != 0)]
  selected <- setdiff(selected, c("(Intercept)", key_exposure))
  selected
}

# Run LASSO per bacterium (not per antibiotic) for stability
selected_vars_by_bact <- list()
for (bact in unique(pairs$Pathogen)) {
  df_bact <- data_imputed %>% filter(Pathogen == bact)
  selected_vars_by_bact[[bact]] <-
    run_lasso(df_bact, candidate_covariates, outcome, key_exposure)
}

# =============================================================================
# 4. DYNAMIC PANEL GMM (Arellano-Bond) — three specifications
# -----------------------------------------------------------------------------
# Instrument structure kept standard and identical across specifications
# for reproducibility. Three model specifications per pair:
#   M1-BASE : level of AMC
#   M2-ASYM : decomposition of AMC into increases and decreases
#   M3-INIT : interaction of AMC with a high-initial-AMR dummy
# =============================================================================

# Helper: create incr/decr and initial dummy
prepare_panel_vars <- function(df) {
  df %>%
    arrange(country, Year) %>%
    group_by(country) %>%
    mutate(
      delta_amc  = .data[[key_exposure]] - lag(.data[[key_exposure]]),
      amc_incr   = pmax(delta_amc, 0),
      amc_decr   = pmin(delta_amc, 0),
      amr_init   = first(.data[[outcome]][!is.na(.data[[outcome]])])
    ) %>%
    ungroup() %>%
    group_by(Pathogen, AMClass) %>%
    mutate(high_init_amr = as.integer(amr_init > median(amr_init, na.rm = TRUE))) %>%
    ungroup()
}

# Build log-transformed formula string
log_terms <- function(vars) {
  paste(sprintf("log(%s + 1)", vars), collapse = " + ")
}

run_pgmm_trio <- function(df_pair, selected_vars) {
  
  if (length(selected_vars) == 0) return(NULL)
  
  covs_str <- log_terms(selected_vars)
  
  # Base specification
  f_m1 <- as.formula(paste0(
    "perc ~ lag(perc, 1) + log(", key_exposure, " + 1) + ", covs_str,
    " | lag(perc, 2:3)"
  ))
  # Asymmetric specification
  f_m2 <- as.formula(paste0(
    "perc ~ lag(perc, 1) + log(amc_incr + 1) + log(-amc_decr + 1) + ", covs_str,
    " | lag(perc, 2:3)"
  ))
  # Initial-AMR interaction specification
  f_m3 <- as.formula(paste0(
    "perc ~ lag(perc, 1) + log(", key_exposure, " + 1) + ",
    "log(", key_exposure, " + 1):high_init_amr + ", covs_str,
    " | lag(perc, 2:3)"
  ))
  
  fit <- function(f) {
    tryCatch(
      pgmm(f, data = df_pair, index = c("country","Year"),
           model = "onestep", effect = "twoways", transformation = "ld"),
      error = function(e) NULL
    )
  }
  
  list(M1_BASE = fit(f_m1), M2_ASYM = fit(f_m2), M3_INIT = fit(f_m3))
}

# =============================================================================
# 5. EXTRACTION + FORMATTED OUTPUT
# =============================================================================

extract_formatted <- function(model) {
  if (is.null(model)) return(NULL)
  s <- summary(model)
  cm <- s$coefficients
  coefs <- apply(cm, 1, function(x) {
    est  <- as.numeric(x["Estimate"])
    se   <- as.numeric(x["Std. Error"])
    pval <- as.numeric(x["Pr(>|z|)"])
    lo   <- est - 1.96 * se
    hi   <- est + 1.96 * se
    stars <- ifelse(pval < 0.01, "***",
             ifelse(pval < 0.05, "**",
             ifelse(pval < 0.10, "*", "")))
    sprintf("%.3f%s [%.3f, %.3f]", est, stars, lo, hi)
  })
  
  get_p <- function(x) if (!is.null(x)) sprintf("p=%.3f", x$p.value) else ""
  
  stats <- c(
    N       = nobs(model),
    AR1     = get_p(s$m1),
    AR2     = get_p(s$m2),
    Sargan  = get_p(s$sargan)
  )
  c(coefs, stats)
}

compile_pair_results <- function(df_imputed, pathogen, amclass, selected_vars) {
  
  df_pair <- df_imputed %>%
    filter(Pathogen == pathogen, AMClass == amclass) %>%
    prepare_panel_vars()
  
  models <- run_pgmm_trio(df_pair, selected_vars)
  
  cols <- list()
  for (m_name in names(models)) {
    info <- extract_formatted(models[[m_name]])
    if (!is.null(info)) {
      cols[[paste(pathogen, amclass, m_name, sep = "_")]] <- info
    }
  }
  
  if (length(cols) == 0) return(NULL)
  
  all_rows <- unique(unlist(lapply(cols, names)))
  stat_rows <- c("N", "AR1", "AR2", "Sargan")
  coef_rows <- setdiff(all_rows, stat_rows)
  final_rows <- c(coef_rows, stat_rows)
  
  result_df <- data.frame(Variable = final_rows, stringsAsFactors = FALSE)
  for (cn in names(cols)) {
    v <- cols[[cn]]
    result_df[[cn]] <- sapply(final_rows, function(r) if (r %in% names(v)) v[[r]] else "")
  }
  result_df
}

# =============================================================================
# 6. MULTICOLLINEARITY CHECK (VIF on auxiliary OLS)
# =============================================================================

vif_check <- function(df_pair, selected_vars) {
  if (length(selected_vars) == 0) return(NULL)
  df_clean <- df_pair %>%
    select(all_of(c(outcome, key_exposure, selected_vars))) %>%
    filter(complete.cases(.))
  if (nrow(df_clean) < length(selected_vars) + 3) return(NULL)
  
  f <- as.formula(paste0(outcome, " ~ ", key_exposure, " + ",
                         paste(selected_vars, collapse = " + ")))
  ols <- lm(f, data = df_clean)
  tibble(Variable = names(vif(ols)), VIF = round(as.numeric(vif(ols)), 2))
}

# =============================================================================
# 7. RUN FOR EACH PATHOGEN AND EXPORT
# =============================================================================

all_results <- list()
all_vifs    <- list()

for (bact in unique(pairs$Pathogen)) {
  
  sel <- selected_vars_by_bact[[bact]]
  amclasses <- unique(pairs$AMClass[pairs$Pathogen == bact])
  
  # Results per pair
  pair_results <- lapply(amclasses, function(ac) {
    compile_pair_results(data_imputed, bact, ac, sel)
  })
  pair_results <- Filter(Negate(is.null), pair_results)
  
  if (length(pair_results) > 0) {
    merged <- Reduce(function(x, y) full_join(x, y, by = "Variable"), pair_results)
    all_results[[bact]] <- merged
    write.csv(merged,
              file = paste0("results_", bact, ".csv"),
              row.names = FALSE, na = "")
  }
  
  # VIF (shared across antibiotics of a bacterium, as covariates are identical)
  df_bact_pair <- data_imputed %>%
    filter(Pathogen == bact, AMClass == amclasses[1]) %>%
    prepare_panel_vars()
  all_vifs[[bact]] <- vif_check(df_bact_pair, sel)
}

# Export VIFs in a single file
if (length(all_vifs) > 0) {
  vif_df <- bind_rows(lapply(names(all_vifs), function(b) {
    v <- all_vifs[[b]]
    if (is.null(v)) return(NULL)
    v$Pathogen <- b
    v
  }))
  write.csv(vif_df, "vif_check.csv", row.names = FALSE)
}

# =============================================================================
# END — Output files:
#   missing_data_audit.csv  : missing-data audit
#   results_ESCCOL.csv      : results table for E. coli
#   results_CAMCOL.csv      : results table for C. coli
#   results_CAMJEJ.csv      : results table for C. jejuni
#   vif_check.csv           : multicollinearity diagnostic
# =============================================================================
