Antioxidant activity ABTS/DPPH in *Ilex guayusa*
================
Gabriela Salazar, Thomas Garzón
2025-08-19

- [Introduction](#introduction)
- [Objective](#objective)
- [Package installation and loading](#package-installation-and-loading)
- [Definition of pipeline functions](#definition-of-pipeline-functions)
  - [Percent inhibition (%PI)](#percent-inhibition-pi)
  - [IC50](#ic50)
  - [TEAC](#teac)
  - [ANOVA](#anova)
  - [Plots](#plots)
  - [Run the pipeline](#run-the-pipeline)
- [Data reading from Excel](#data-reading-from-excel)
  - [Data preparation for the ABTS/DPPH
    pipeline](#data-preparation-for-the-abtsdpph-pipeline)
  - [Pipeline execution](#pipeline-execution)
  - [IC50 results](#ic50-results)
  - [TEAC index](#teac-index)
  - [ANOVA and assumption checks](#anova-and-assumption-checks)
  - [Multiple comparisons (Tukey)](#multiple-comparisons-tukey)
  - [Plots](#plots-1)
    - [(Optional) Save figures to disk](#optional-save-figures-to-disk)

## Introduction

This work focuses on evaluating the antioxidant capacity of *Ilex
guayusa* samples.

In addition, the code compiles a variety of forms and functions to
compute different metrics that will help display a Tukey plot to reveal
differences between samples.

## Objective

Process antioxidant activity data to: %PI → IC50 → TEAC, then ANOVA
(location × age) and Tukey, with diagnostic plots.

**Expected input.** An Excel file with columns: type (“Trolox” or
“Muestra”), ID (→ sample_id), ubicacion, edad, “conc” (concentration \>
0), A0 (blank ABTS/DPPH+water), Aprime (sample/trolox+water), A1, A2, A3
(replicate absorbances of sample/trolox+ABTS/DPPH). If your names
differ, adjust the **Data reading** section.

**Output.** Tables for IC50, TEAC, ANOVA/assumptions, Tukey results, and
figures.

## Package installation and loading

Check and install libraries, then load them.

``` r
# List of packages required for the analysis. If any are not
# installed in your environment, they will be installed automatically.
# Packages unused in this simplified pipeline version (e.g., `drc` and `ggpubr`)
# have been removed.
required_packages <- c(
  "tidyverse",
  "minpack.lm",
  "car",
  "emmeans",
  "multcomp",
  "multcompView",
  "broom",
  "ggplot2",
  "readxl"
)
to_install <- setdiff(required_packages, rownames(installed.packages()))
if (length(to_install) > 0) {
  install.packages(to_install)
}
lapply(required_packages, require, character.only = TRUE)
```

    ## [[1]]
    ## [1] TRUE
    ## 
    ## [[2]]
    ## [1] TRUE
    ## 
    ## [[3]]
    ## [1] TRUE
    ## 
    ## [[4]]
    ## [1] TRUE
    ## 
    ## [[5]]
    ## [1] TRUE
    ## 
    ## [[6]]
    ## [1] TRUE
    ## 
    ## [[7]]
    ## [1] TRUE
    ## 
    ## [[8]]
    ## [1] TRUE
    ## 
    ## [[9]]
    ## [1] TRUE

## Definition of pipeline functions

**Purpose.** Formulas are implemented within the same Rmd script to
avoid missing information.

**Tip.** If the curve does not fit, check that “conc” has enough levels
(\>4) and that intermediate responses (0–100%) exist.

### Percent inhibition (%PI)

Compute %PI only for valid cases, using the formula:

      %PI = (1 - ((A - A′) / A0)) * 100
      where:
         A  = sample + radical
         A′ = sample + water
         A0 = radical + water (blank)

``` r
# Function to compute percent inhibition (%PI) in antioxidant assays
calc_percent_inhibition <- function(A, Aprime, A0) {
  
  # 1. Create a logical filter for valid cases:
  #    - No missing values (NA)
  #    - A0 greater than zero (avoid division by 0)
  valid <- !is.na(A) & !is.na(Aprime) & !is.na(A0) & A0 > 0
  
  # 2. Initialize an empty (NA) vector with the same length as A
  percent_raw <- rep(NA_real_, length(A))
  
  # 3. Compute %PI only for valid cases, using the formula:
  #    %PI = (1 - ((A - A′) / A0)) * 100
  #    where:
  #       A  = sample + radical
  #       A′ = sample + water
  #       A0 = radical + water (blank)
  percent_raw[valid] <- (1 - ((A[valid] - Aprime[valid]) / A0[valid])) * 100
  
  # 4. Truncate results to the valid range (0–100 %)
  #    - pmax(..., 0) ensures values < 0 are set to 0
  #    - pmin(..., 100) ensures values > 100 are set to 100
  percent_trunc <- pmin(pmax(percent_raw, 0), 100)
  
  # 5. Return a tibble with column "percent"
  tibble(percent = percent_trunc)
}
```

### IC50

**Purpose:** Fit a four-parameter logistic dose–response with asymptotes
fixed at 0 and 100 (TOP = 100, BOTTOM = 0) to estimate IC50.

**Model (log-logistic form):** y(x) = 100 / (1 + exp( b \* (log(x) -
log(e)) )) where: - y = average % inhibition (mean_pi), expected in \[0,
100\] - x = positive concentration (conc \> 0) - b = slope (positive:
decreasing curve; negative: increasing) - e = IC50 (concentration at
which y = 50)

**Expected inputs:** - data_subset: data.frame/tibble with columns: \*
mean_pi : numeric (0–100 ideally), may contain NA \* conc : numeric \>
0, with at least 5 unique values for robust fit

**Dependencies:** - dplyr (for filter(), n_distinct()) - minpack.lm (for
nlsLM())

**Output:** - list with elements: ic50, ic50_lower, ic50_upper
(numerics; NA if not estimated) method = “nlsLM” status ∈ {“ok”,
“pocos_puntos”, “fallo_ajuste”}

``` r
fit_ic50_one <- function(data_subset) {
  # 1) Minimal cleaning: remove NA in mean_pi and discard conc <= 0
  data <- data_subset %>%
    dplyr::filter(!is.na(mean_pi), conc > 0)

  # 2) Information check: require ≥ 5 unique concentrations
  #    (rule of thumb to stabilize nonlinear fit)
  if (dplyr::n_distinct(data$conc) < 5) {
    return(list(
      ic50 = NA_real_, ic50_lower = NA_real_, ic50_upper = NA_real_,
      method = "nlsLM", status = "pocos_puntos"
    ))
  }

  # 3) Logistic function (TOP=100, BOTTOM=0):
  #    Note: we work on log(x) to partially linearize the term.
  logistic_fun <- function(x, b, e) {
    100 / (1 + exp(b * (log(x) - log(e))))
  }

  # 4) Initial values:
  #    - b: moderate initial slope
  #    - e: median concentration as a reasonable IC50 start
  start_vals <- list(
    b = 1,
    e = stats::median(data$conc, na.rm = TRUE)
  )

  # 5) Robust nonlinear fit with nlsLM:
  #    - lower/upper: e > 0, b unbounded in sign
  #    - maxiter: give reasonable chances to converge
  fit <- try(
    minpack.lm::nlsLM(
      mean_pi ~ logistic_fun(conc, b, e),
      data    = data,
      start   = start_vals,
      lower   = c(-Inf, 0),   # b ∈ (-Inf, Inf), e ∈ (0, Inf)
      upper   = c( Inf, Inf),
      control = minpack.lm::nls.lm.control(maxiter = 200)
    ),
    silent = TRUE
  )

  # 6) If fitting fails (no convergence or numeric error), return NA
  if (inherits(fit, "try-error")) {
    return(list(
      ic50 = NA_real_, ic50_lower = NA_real_, ic50_upper = NA_real_,
      method = "nlsLM", status = "fallo_ajuste"
    ))
  }

  # 7) Extract point estimate of IC50 (parameter e)
  ic50_est <- stats::coef(fit)["e"]

  # 8) Confidence intervals (asymptotic approximation):
  #    confint() may fail if the variance–covariance matrix is unstable;
  #    in that case, return NA for the limits.
  ci <- try(suppressMessages(stats::confint(fit)), silent = TRUE)
  ic50_lower <- ic50_upper <- NA_real_
  if (!inherits(ci, "try-error") && "e" %in% rownames(ci)) {
    ic50_lower <- ci["e", 1]
    ic50_upper <- ci["e", 2]
  }

  # 9) Package results
  list(
    ic50 = ic50_est,
    ic50_lower = ic50_lower,
    ic50_upper = ic50_upper,
    method = "nlsLM",
    status = "ok"
  )
}
```

### TEAC

**Purpose:** Compute the TEAC (Trolox Equivalent Antioxidant Capacity)
index for each sample from a table with pre-estimated IC50 values.
Trolox is used as reference:

                    TEAC = mean_IC50_Trolox / IC50_sample.

**Definition:** - TEAC \> 1 → the sample appears more potent than Trolox
(smaller IC50). - TEAC = 1 → potency equivalent to Trolox. - TEAC \< 1 →
the sample is less potent than Trolox (higher IC50).

**Expected inputs (ic50_tbl: data.frame/tibble):** Minimum columns: \*
type : factor/char (e.g., “Trolox” or sample type) \* sample_id : sample
identifier (char/factor) \* ubicacion : factor/char (if applicable) \*
edad : factor/char (if applicable) \* replicate : replicate (num/char)
\* ic50 : numeric IC50 (\> 0 ideally) \* status : fit status (“ok” when
successful)

**Output:** - list with two elements: trolox_stats : list with mean, sd
and n of valid Trolox IC50s teac : tibble with columns (type, sample_id,
ubicacion, edad, replicate, ic50, teac)

**Notes:** - Only curves with status == “ok” and non-NA ic50 are
considered. - Trolox IC50 is averaged when multiple valid Trolox curves
exist. - Ensure IC50 units are coherent beforehand.

``` r
compute_teac <- function(ic50_tbl) {

  # 1) Filter only valid Trolox curves:
  #    - type == "Trolox"
  #    - status == "ok" (successful fit)
  #    - ic50 not NA
  trolox_tbl <- ic50_tbl %>%
    dplyr::filter(type == "Trolox", status == "ok", !is.na(ic50))

  # 2) Validation: require at least one valid Trolox curve
  if (nrow(trolox_tbl) == 0) {
    stop("No valid Trolox curves were found to compute TEAC.")
  }

  # 3) Trolox statistics (for documentation and/or uncertainty propagation):
  ic50_trolox_mean <- mean(trolox_tbl$ic50, na.rm = TRUE)  # Trolox IC50 mean
  ic50_trolox_sd   <- stats::sd(trolox_tbl$ic50, na.rm = TRUE)   # Trolox IC50 sd
  ic50_trolox_n    <- nrow(trolox_tbl)                            # number of curves
  trolox_stats <- list(mean = ic50_trolox_mean,
                       sd   = ic50_trolox_sd,
                       n    = ic50_trolox_n)

  # 4) Compute TEAC for all samples != Trolox with valid fits:
  #    TEAC = mean_IC50_Trolox / IC50_sample
  teac_tbl <- ic50_tbl %>%
    dplyr::filter(type != "Trolox", status == "ok", !is.na(ic50)) %>%
    dplyr::mutate(teac = ic50_trolox_mean / ic50) %>%
    dplyr::select(type, sample_id, ubicacion, edad, replicate, ic50, teac)

  # 5) Return list with pattern stats and per-sample TEAC table
  list(
    trolox_stats = trolox_stats,
    teac         = teac_tbl
  )
}
```

### ANOVA

**Purpose:** Run a 3×2 factorial ANOVA on the TEAC index with
interaction (ubicacion \* edad), evaluate assumptions (residual
normality and variance homogeneity), and, as appropriate, perform Tukey
multiple comparisons via emmeans. Returns a list with: - anova: ANOVA
table (Type III) - supuestos: p-values of Shapiro–Wilk and Levene -
tukey: pairwise contrasts and compact letters (CLD) - model: fitted lm
object

**Requirements:** - Columns in df_teac: teac (numeric), ubicacion
(factor/char), edad (factor/char) - Packages: dplyr, car, broom,
emmeans, multcomp

**Methodological notes:** - Type III is used (car::Anova type=3) due to
the interaction. - Shapiro–Wilk on LM residuals (normality). - Levene
with median center (robust) on residuals ~ interaction. - If the
interaction is significant (p \< 0.05): compare ubicacion:edad cells.
Otherwise, compare main effects separately (ubicacion and edad).

``` r
run_anova_teac <- function(df_teac) {
  results <- list()

  # 1) Factor structure (ensures correct encoding in the factorial design)
  df_teac <- df_teac %>%
    dplyr::mutate(
      ubicacion = factor(ubicacion),
      edad      = factor(edad)
    )

  # 2) Linear model with interaction (3×2 factorial ANOVA)
  lm_model <- stats::lm(teac ~ ubicacion * edad, data = df_teac)

  # 3) Type III ANOVA (suitable with interaction and/or imbalance)
  anova_res <- car::Anova(lm_model, type = 3) %>%
    broom::tidy()

  # 4) Assumptions
  #    4.1) Residual normality (Shapiro–Wilk). tryCatch in case of failure (large n/NA)
  shapiro_p <- tryCatch(
    stats::shapiro.test(stats::resid(lm_model))$p.value,
    error = function(e) NA_real_
  )

  #    4.2) Homogeneity of variances (Levene): residuals ~ combination of factors
  #         Use center = median for robustness.
  levene_p <- tryCatch(
    car::leveneTest(
      stats::resid(lm_model) ~ interaction(df_teac$ubicacion, df_teac$edad),
      center = median
    )$`Pr(>F)`[1],
    error = function(e) NA_real_
  )

  # 5) Multiple comparisons (Tukey) via emmeans.
  #    Logic:
  #      - If interaction is significant → contrasts on ubicacion*edad cells.
  #      - Otherwise → contrasts for main effects separately (ubicacion and edad).
  get_tukey <- function(model) {
    aov_table <- car::Anova(model, type = 3) %>% broom::tidy()
    interaction_row <- aov_table %>% dplyr::filter(term == "ubicacion:edad")
    p_int <- ifelse(nrow(interaction_row) > 0, interaction_row$p.value, NA_real_)

    if (!is.na(p_int) && p_int < 0.05) {
      # Significant interaction: compare all ubicacion*edad combinations
      emm <- emmeans::emmeans(model, ~ ubicacion * edad)
      contrasts <- emmeans::contrast(emm, method = "pairwise", adjust = "tukey") %>%
        as.data.frame()
      # Compact letters (CLD) for graphical/tabular summary
      cld <- multcomp::cld(emm, Letters = letters, adjust = "tukey") %>%
        as.data.frame()

      list(
        comparison_type = "ubicacion:edad",
        contrasts = contrasts,
        cld = cld
      )

    } else {
      # No interaction: compare main effects separately

      # Location
      emm_ub <- emmeans::emmeans(model, ~ ubicacion)
      contrasts_ub <- emmeans::contrast(emm_ub, method = "pairwise", adjust = "tukey") %>%
        as.data.frame()
      cld_ub <- multcomp::cld(emm_ub, Letters = letters, adjust = "tukey") %>%
        as.data.frame()

      # Age
      emm_ed <- emmeans::emmeans(model, ~ edad)
      contrasts_ed <- emmeans::contrast(emm_ed, method = "pairwise", adjust = "tukey") %>%
        as.data.frame()
      cld_ed <- multcomp::cld(emm_ed, Letters = letters, adjust = "tukey") %>%
        as.data.frame()

      list(
        comparison_type   = "main_effects",
        contrasts_ubicacion = contrasts_ub, cld_ubicacion = cld_ub,
        contrasts_edad      = contrasts_ed, cld_edad      = cld_ed
      )
    }
  }

  tukey_res <- get_tukey(lm_model)

  # 6) Package results
  results$anova <- anova_res
  results$supuestos <- tibble::tibble(
    test    = c("Shapiro-Wilk (residual normality)", "Levene (variance homogeneity)"),
    p.value = c(shapiro_p, levene_p)
  )
  results$tukey <- tukey_res
  results$model <- lm_model

  results
}
```

### Plots

**Purpose:** Generate a set of plots to illustrate and diagnose the
analyses: 1) Fitted dose–response curves per sample. 2) Diagnostic plots
for the ANOVA LM (residuals vs fitted, QQ-plot). 3) Tukey
multiple-comparison plots (interaction or main effects).

**Inputs:** - raw_data : table with raw % inhibition data (columns:
type, sample_id, ubicacion, edad, replicate, conc, percent). - ic50_tbl
: IC50 table (not used directly here but included for pipeline
consistency). - anova_results: list of results from run_anova_teac(),
containing: \$model (fitted lm) \$tukey (emmeans contrasts and CLD)

**Output:** - list `plots` with ggplot objects: \$dose_response : fitted
dose–response curves \$residuals_vs_fitted : residuals vs fitted
\$qq_plot : residuals QQ-plot \$tukey : multiple-comparisons plot (per
interaction or not)

**Packages used:** dplyr, ggplot2, minpack.lm, emmeans, multcomp

``` r
make_plots <- function(raw_data, ic50_tbl, anova_results) {
  plots <- list()

  # --------------------------------------------------------------------
  # 1) Compute means per concentration and curve (aggregate % inhibition)
  agg_data <- raw_data %>%
    dplyr::group_by(type, sample_id, ubicacion, edad, replicate, conc) %>%
    dplyr::summarise(mean_pi = mean(percent, na.rm = TRUE), .groups = "drop")

  # --------------------------------------------------------------------
  # 2) Predictions of fitted curves
  #    Identify each curve (type + sample_id + location + age + replicate)
  unique_curves <- agg_data %>%
    dplyr::select(type, sample_id, ubicacion, edad, replicate) %>%
    dplyr::distinct()

  curve_predictions <- list()
  for (i in seq_len(nrow(unique_curves))) {
    # Subset data for that curve
    curve_id <- unique_curves[i, ]
    subset_i <- agg_data %>%
      dplyr::semi_join(curve_id, by = c("type", "sample_id", "ubicacion", "edad", "replicate"))

    # Concentration sequence for predictions (continuous log10 scale)
    conc_seq <- seq(min(subset_i$conc, na.rm = TRUE),
                    max(subset_i$conc, na.rm = TRUE),
                    length.out = 100)

    # Preliminary fit with fit_ic50_one() to check validity
    fit <- fit_ic50_one(subset_i)
    pred_pi <- rep(NA_real_, length(conc_seq))

    if (!is.na(fit$ic50) && fit$status == "ok") {
      # Four-parameter logistic (TOP=100, BOTTOM=0)
      logistic_fun <- function(x, b, e) { 100 / (1 + exp(b * (log(x) - log(e)))) }

      # Valid data for the fit
      data_nls <- subset_i %>%
        dplyr::filter(!is.na(mean_pi), conc > 0)

      # Initial values
      start_vals <- list(b = 1, e = median(data_nls$conc, na.rm = TRUE))

      # Fit with nlsLM
      fit_nls <- try(
        minpack.lm::nlsLM(mean_pi ~ logistic_fun(conc, b, e),
                          data = data_nls,
                          start = start_vals,
                          lower = c(-Inf, 0), upper = c(Inf, Inf),
                          control = minpack.lm::nls.lm.control(maxiter = 200)),
        silent = TRUE
      )

      # Extract coefficients and predict if fit was successful
      if (!inherits(fit_nls, "try-error")) {
        coef_nls <- stats::coef(fit_nls)
        pred_pi <- logistic_fun(conc_seq, coef_nls["b"], coef_nls["e"])
      }
    }

    # Save predictions in a tibble
    curve_predictions[[i]] <- tibble::tibble(
      type = curve_id$type,
      sample_id = curve_id$sample_id,
      ubicacion = curve_id$ubicacion,
      edad = curve_id$edad,
      replicate = curve_id$replicate,
      conc = conc_seq,
      pred_pi = pred_pi
    )
  }

  curve_pred_df <- dplyr::bind_rows(curve_predictions)

  # --------------------------------------------------------------------
  # 3) Dose–response curves plot
  p_curves <- ggplot2::ggplot() +
    ggplot2::geom_point(data = agg_data,
                        ggplot2::aes(x = conc, y = mean_pi,
                                     colour = sample_id, shape = type),
                        alpha = 0.6) +
    ggplot2::geom_line(data = curve_pred_df,
                       ggplot2::aes(x = conc, y = pred_pi,
                                    colour = sample_id, linetype = type)) +
    ggplot2::scale_y_continuous("% Inhibición", limits = c(0, 100)) +
    ggplot2::scale_x_continuous("Concentración", trans = "log10") +
    ggplot2::labs(title = "Curvas dosis–respuesta ABTS/DPPH",
                  colour = "Muestra", shape = "Tipo", linetype = "Tipo") +
    ggplot2::theme_minimal() +
    ggplot2::facet_wrap(~ sample_id, scales = "free_x")
  plots$dose_response <- p_curves

  # --------------------------------------------------------------------
  # 4) Diagnostic plots for the ANOVA model
  lm_model <- anova_results$model
  df_res <- tibble::tibble(fitted = stats::fitted(lm_model),
                           resid  = stats::resid(lm_model))

  # Residuals vs fitted
  p_res_fitted <- ggplot2::ggplot(df_res, ggplot2::aes(x = fitted, y = resid)) +
    ggplot2::geom_point() +
    ggplot2::geom_hline(yintercept = 0, linetype = 2) +
    ggplot2::labs(title = "Residuos vs Ajustados (TEAC)",
                  x = "Valores ajustados", y = "Residuos") +
    ggplot2::theme_minimal()

  # Residuals QQ-plot
  p_qq <- ggplot2::ggplot(df_res, ggplot2::aes(sample = resid)) +
    ggplot2::stat_qq() +
    ggplot2::stat_qq_line() +
    ggplot2::labs(title = "QQ-plot de residuos (TEAC)",
                  x = "Cuantiles teóricos", y = "Cuantiles de residuos") +
    ggplot2::theme_minimal()

  plots$residuals_vs_fitted <- p_res_fitted
  plots$qq_plot <- p_qq

  # --------------------------------------------------------------------
  # 5) Tukey multiple-comparisons plot
  tukey_res <- anova_results$tukey

  if (tukey_res$comparison_type == "ubicacion:edad") {
    # Case: significant interaction
    cld_df <- tukey_res$cld %>%
      dplyr::mutate(group = paste(ubicacion, edad, sep = ":"))

    p_tukey <- ggplot2::ggplot(cld_df,
                               ggplot2::aes(x = group, y = emmean,
                                            ymin = lower.CL, ymax = upper.CL)) +
      ggplot2::geom_pointrange() +
      ggplot2::geom_text(ggplot2::aes(label = .group), vjust = -0.5) +
      ggplot2::labs(title = "Comparaciones Tukey (ubicación:edad)",
                    x = "Grupo", y = "Media estimada de TEAC") +
      ggplot2::theme_minimal()

    plots$tukey <- p_tukey

  } else {
    # Case: only main effects
    cld_ub <- tukey_res$cld_ubicacion %>%
      dplyr::mutate(factor = "ubicacion")
    cld_ed <- tukey_res$cld_edad %>%
      dplyr::mutate(factor = "edad")

    cld_all <- dplyr::bind_rows(cld_ub, cld_ed) %>%
      dplyr::mutate(group = ifelse(factor == "ubicacion",
                                   as.character(ubicacion),
                                   as.character(edad)))

    p_tukey <- ggplot2::ggplot(cld_all,
                               ggplot2::aes(x = group, y = emmean,
                                            ymin = lower.CL, ymax = upper.CL)) +
      ggplot2::geom_pointrange() +
      ggplot2::geom_text(ggplot2::aes(label = .group), vjust = -0.5) +
      ggplot2::facet_wrap(~ factor, scales = "free_x") +
      ggplot2::labs(title = "Comparaciones Tukey (efectos principales)",
                    x = "Nivel", y = "Media estimada de TEAC") +
      ggplot2::theme_minimal()

    plots$tukey <- p_tukey
  }

  # --------------------------------------------------------------------
  plots
}
```

### Run the pipeline

**Purpose:** Simplified pipeline for the antioxidant activity assay: (1)
Read raw data from CSV (long format). (2) Compute %PI per record. (3)
Aggregate by curve (concentration) to obtain mean_pi. (4) Fit
log-logistic curves and estimate IC50 per curve. (5) Estimate reference
IC50 (Trolox) and compute TEAC per sample. (6) Run 3×2 factorial ANOVA
(location × age) on TEAC. (7) Generate diagnostic and comparison plots.

**Inputs:** - path_to_csv: path to CSV file with minimum columns: type,
sample_id, ubicacion, edad, conc, A, Aprime, A0, replicate

**Upstream dependencies:** - calc_percent_inhibition(), fit_ic50_one(),
compute_teac(), run_anova_teac(), make_plots() - Packages: readr, dplyr,
tibble, broom, car, emmeans, multcomp, ggplot2, minpack.lm

**Output:** - list with: \$ic50_series : IC50 table per curve (with fit
status) \$ic50_trolox : summary (mean, sd, n) of Trolox IC50
\$teac_table : TEAC table per sample (non-Trolox) \$anova : ANOVA table
(Type III) \$supuestos : p-values of Shapiro and Levene \$tukey : object
with contrasts/CLD per interaction or main effects \$plots : list of
plots (curves, diagnostics, Tukey)

``` r
run_abts_pipeline <- function(path_to_csv) {
  set.seed(123)  # Fix seed for reproducibility in randomized processes (if any)

  # 1) Safe CSV read (col_types = cols() keeps controlled inference)
  raw_df <- readr::read_csv(path_to_csv, col_types = readr::cols())

  # 2) Validation of required columns
  required_cols <- c("type", "sample_id", "ubicacion", "edad", "conc",
                     "A", "Aprime", "A0", "replicate")
  missing_cols <- setdiff(required_cols, names(raw_df))
  if (length(missing_cols) > 0) {
    stop(paste("Missing columns:", paste(missing_cols, collapse = ", ")))
  }

  # 3) Defensive type coercion to avoid surprises from reading step
  df <- raw_df %>%
    dplyr::mutate(
      type      = as.character(type),
      sample_id = as.character(sample_id),
      ubicacion = as.character(ubicacion),
      edad      = as.character(edad),
      conc      = as.numeric(conc),
      A         = as.numeric(A),
      Aprime    = as.numeric(Aprime),
      A0        = as.numeric(A0),
      replicate = as.integer(replicate)
    )

  # 4) Basic quality filter: remove records with invalid A0 (NA or ≤ 0)
  df <- df %>% dplyr::filter(!is.na(A0) & A0 > 0)

  # 5) Compute %PI per record and append to data frame
  #    %PI = (1 - ((A - A')/A0)) * 100, truncated to [0, 100]
  pi_tbl <- calc_percent_inhibition(df$A, df$Aprime, df$A0)
  df <- dplyr::bind_cols(df, pi_tbl)

  # 6) Aggregate by curve and concentration:
  #    mean_pi = average %PI by (type, sample_id, ubicacion, edad, replicate, conc)
  summary_df <- df %>%
    dplyr::group_by(type, sample_id, ubicacion, edad, replicate, conc) %>%
    dplyr::summarise(mean_pi = mean(percent, na.rm = TRUE), .groups = "drop")

  # 7) Fit curves and IC50 per curve
  #    Identify curves (unique combination without 'conc')
  curve_ids <- summary_df %>%
    dplyr::select(type, sample_id, ubicacion, edad, replicate) %>%
    dplyr::distinct()

  ic50_list <- list()
  for (i in seq_len(nrow(curve_ids))) {
    # Subset of a specific curve ordered by concentration
    cid <- curve_ids[i, ]
    subset_i <- summary_df %>%
      dplyr::semi_join(cid, by = c("type", "sample_id", "ubicacion", "edad", "replicate")) %>%
      dplyr::arrange(conc)

    # Log-logistic fit with nlsLM (TOP=100, BOTTOM=0) via fit_ic50_one()
    fit_res <- fit_ic50_one(subset_i)

    # Package results (includes point IC50 and CIs if available)
    ic50_list[[i]] <- cid %>%
      dplyr::mutate(
        ic50     = fit_res$ic50,
        ic50_low = fit_res$ic50_lower,
        ic50_up  = fit_res$ic50_upper,
        method   = fit_res$method,
        status   = fit_res$status
      )
  }
  ic50_tbl <- dplyr::bind_rows(ic50_list)

  # 8) TEAC computation (Trolox Equivalent Antioxidant Capacity)
  #    - average valid Trolox IC50 and compute TEAC = IC50_Trolox / IC50_sample
  teac_res <- compute_teac(ic50_tbl)
  ic50_trolox_mean <- teac_res$trolox_stats$mean
  df_teac <- teac_res$teac

  # 9) 3×2 factorial ANOVA on TEAC and multiple comparisons
  anova_results <- run_anova_teac(df_teac)

  # 10) Plots: curves, LM diagnostics, and Tukey (interaction/main effects)
  plots <- make_plots(df, ic50_tbl, anova_results)

  # 11) Final pipeline output
  list(
    ic50_series   = ic50_tbl,  # IC50 per curve with fit status
    ic50_trolox   = tibble::tibble(
      ic50_trolox_mean = ic50_trolox_mean,
      ic50_trolox_sd   = teac_res$trolox_stats$sd,
      ic50_trolox_n    = teac_res$trolox_stats$n
    ),
    teac_table    = df_teac,            # TEAC per sample (excludes Trolox)
    anova         = anova_results$anova,
    supuestos     = anova_results$supuestos,
    tukey         = anova_results$tukey,
    plots         = plots               # list of ggplots
  )
}
```

# Data reading from Excel

## Data preparation for the ABTS/DPPH pipeline

**Purpose:** - Verify the existence of the source Excel file. - Read the
main sheet and transform the data to long (tidy) format, producing one
row per replicate (A1, A2, A3 → rows). - Standardize column names and
types as expected by the pipeline. - Save a temporary CSV ready to be
consumed by `run_abts_pipeline()`.

**Requirements:** - Packages: readxl, dplyr, tidyr, readr - Minimum
Excel structure: \* ID (sample identifier) → renamed to sample_id \*
type, ubicacion, edad \* conc (concentration) \* A0, Aprime (controls
per concentration) \* A1, A2, A3 (replicate absorbances)

``` r
# 1) Path to the Excel file. Adjust path/name if necessary.
ppath <- "../ANOVA"
path_excel <- "../Data/Antioxidante_gaby_tidy.xlsx"

# 2) Defensive check: file existence
if (!file.exists(path_excel)) {
  stop(paste("File not found:", path_excel))
}

# 3) Read Excel
#    - If there are multiple sheets, specify via read_excel(sheet = "sheet_name" or index)
raw_data <- readxl::read_excel(path_excel)
#   Suggestion: validate column names here if the source varies across files.

# 4) Transform to long (tidy) format
#    - In the original file, A1, A2, and A3 are replicate absorbances (A).
#    - Aprime and A0 are unique per concentration.
#    - Pivot A1:A3 to rows and extract replicate index with names_pattern.
raw_long <- raw_data %>%
  dplyr::rename(sample_id = ID) %>%            # Estándar esperado por el pipeline
  tidyr::pivot_longer(
    cols = c("A1", "A2", "A3"),                # Columnas de réplicas
    names_to = "replicate",                    # Nueva columna: índice de réplica
    values_to = "A",                           # Nueva columna: absorbancia
    names_pattern = "A(\\d)"                   # Extrae 1, 2, 3 desde "A1", "A2", "A3"
  ) %>%
  dplyr::mutate(
    replicate = as.integer(replicate),         # Índice de réplica como entero
    type      = as.character(type),
    ubicacion = as.character(ubicacion),
    edad      = as.character(edad)
  ) %>%
  # 5) Seleccionar y ordenar columnas según la interfaz del pipeline
  #    (usar dplyr::select para evitar choques con select() de otros paquetes)
  dplyr::select(type, sample_id, ubicacion, edad, conc, A0, Aprime, A, replicate)

# 6) Quality filter: remove rows without replicate absorbance
raw_long <- raw_long %>%
  dplyr::filter(!is.na(A))

# 7) Persist to a temporary CSV for consumption by run_abts_pipeline()
#    - Reason: the pipeline reads from CSV and this step guarantees structure/types.
temp_csv <- tempfile(fileext = ".csv")
readr::write_csv(raw_long, temp_csv)

# 8) (Optional) Informative message for the user
message("Transformed data saved to: ", temp_csv)
# You can now run: resultados <- run_abts_pipeline(temp_csv)
```

## Pipeline execution

Once the data have been converted to a temporary CSV file, call the
`run_abts_pipeline()` function defined in this same notebook. This
function assembles the entire workflow: computes percent inhibition,
fits dose–response curves, estimates IC50s, calculates the TEAC index,
runs a factorial ANOVA, and generates the diagnostic and comparison
plots. If you wish to modify any component of the analysis (e.g., fit
only certain samples or change the statistical model), edit the
definition of `run_abts_pipeline()` in the functions section and rerun
the relevant cells.

``` r
# Run the pipeline with the temporary CSV file. The result is
# a list with tables, statistical results, and plots.
resultados <- run_abts_pipeline(temp_csv)
```

## IC50 results

``` r
# Detailed IC50 table per curve
dplyr::glimpse(resultados$ic50_series)
```

    ## Rows: 21
    ## Columns: 10
    ## $ type      <chr> "Muestra", "Muestra", "Muestra", "Muestra", "Muestra", "Mues…
    ## $ sample_id <chr> "A-0", "A-0", "A-0", "A-2", "A-2", "A-2", "B-0", "B-0", "B-0…
    ## $ ubicacion <chr> "Talag", "Talag", "Talag", "Talag", "Talag", "Talag", "Alto …
    ## $ edad      <chr> "0", "0", "0", "1", "1", "1", "0", "0", "0", "1", "1", "1", …
    ## $ replicate <int> 1, 2, 3, 1, 2, 3, 1, 2, 3, 1, 2, 3, 1, 2, 3, 1, 2, 3, 1, 2, 3
    ## $ ic50      <dbl> 1.454950e+01, 1.789868e+01, 1.612296e+01, 4.926494e+01, 4.98…
    ## $ ic50_low  <dbl> 11.752737, NA, 10.546729, 13.135928, 13.362635, 16.120779, 1…
    ## $ ic50_up   <dbl> 16.998266, NA, 20.595941, 73.264438, 74.578584, 77.026189, 2…
    ## $ method    <chr> "nlsLM", "nlsLM", "nlsLM", "nlsLM", "nlsLM", "nlsLM", "nlsLM…
    ## $ status    <chr> "ok", "ok", "ok", "ok", "ok", "ok", "ok", "ok", "ok", "ok", …

``` r
# Statistics for the average Trolox IC50
resultados$ic50_trolox
```

    ## # A tibble: 1 × 3
    ##   ic50_trolox_mean ic50_trolox_sd ic50_trolox_n
    ##              <dbl>          <dbl>         <int>
    ## 1             4.88          0.290             3

## TEAC index

``` r
# TEAC table for each sample
resultados$teac_table
```

    ## # A tibble: 18 × 7
    ##    type    sample_id ubicacion edad  replicate    ic50     teac
    ##    <chr>   <chr>     <chr>     <chr>     <int>   <dbl>    <dbl>
    ##  1 Muestra A-0       Talag     0             1 1.45e 1 3.35e- 1
    ##  2 Muestra A-0       Talag     0             2 1.79e 1 2.72e- 1
    ##  3 Muestra A-0       Talag     0             3 1.61e 1 3.02e- 1
    ##  4 Muestra A-2       Talag     1             1 4.93e 1 9.90e- 2
    ##  5 Muestra A-2       Talag     1             2 4.99e 1 9.77e- 2
    ##  6 Muestra A-2       Talag     1             3 5.19e 1 9.39e- 2
    ##  7 Muestra B-0       Alto Pano 0             1 1.91e 1 2.56e- 1
    ##  8 Muestra B-0       Alto Pano 0             2 5.00e18 9.76e-19
    ##  9 Muestra B-0       Alto Pano 0             3 3.56e18 1.37e-18
    ## 10 Muestra B-2       Alto Pano 1             1 2.20e 1 2.22e- 1
    ## 11 Muestra B-2       Alto Pano 1             2 2.16e 1 2.26e- 1
    ## 12 Muestra B-2       Alto Pano 1             3 2.11e 1 2.32e- 1
    ## 13 Muestra C-0       Alto Tena 0             1 9.97e 1 4.89e- 2
    ## 14 Muestra C-0       Alto Tena 0             2 9.56e 1 5.10e- 2
    ## 15 Muestra C-0       Alto Tena 0             3 7.45e 1 6.54e- 2
    ## 16 Muestra C-2       Alto Tena 1             1 2.64e 1 1.85e- 1
    ## 17 Muestra C-2       Alto Tena 1             2 2.70e 1 1.80e- 1
    ## 18 Muestra C-2       Alto Tena 1             3 2.57e 1 1.90e- 1

## ANOVA and assumption checks

``` r
# ANOVA summary (original model and, if applicable, transformed)
resultados$anova
```

    ## # A tibble: 5 × 5
    ##   term            sumsq    df statistic   p.value
    ##   <chr>           <dbl> <dbl>     <dbl>     <dbl>
    ## 1 (Intercept)    0.0218     1      5.71  0.0342  
    ## 2 ubicacion      0.110      2     14.4   0.000641
    ## 3 edad           0.0299     1      7.84  0.0160  
    ## 4 ubicacion:edad 0.117      2     15.3   0.000493
    ## 5 Residuals      0.0458    12     NA    NA

``` r
# Normality and homoscedasticity tests
resultados$supuestos
```

    ## # A tibble: 2 × 2
    ##   test                                p.value
    ##   <chr>                                 <dbl>
    ## 1 Shapiro-Wilk (residual normality) 0.0000738
    ## 2 Levene (variance homogeneity)     0.529

## Multiple comparisons (Tukey)

``` r
# Multiple-comparison results according to the presence of interaction
resultados$tukey
```

    ## $comparison_type
    ## [1] "ubicacion:edad"
    ## 
    ## $contrasts
    ##  contrast                             estimate         SE df t.ratio p.value
    ##  Alto Pano edad0 - Alto Tena edad0  0.03008023 0.05043411 12   0.596  0.9893
    ##  Alto Pano edad0 - Talag edad0     -0.21818897 0.05043411 12  -4.326  0.0098
    ##  Alto Pano edad0 - Alto Pano edad1 -0.14122655 0.05043411 12  -2.800  0.1249
    ##  Alto Pano edad0 - Alto Tena edad1 -0.09985696 0.05043411 12  -1.980  0.4054
    ##  Alto Pano edad0 - Talag edad1     -0.01168661 0.05043411 12  -0.232  0.9999
    ##  Alto Tena edad0 - Talag edad0     -0.24826919 0.05043411 12  -4.923  0.0037
    ##  Alto Tena edad0 - Alto Pano edad1 -0.17130678 0.05043411 12  -3.397  0.0469
    ##  Alto Tena edad0 - Alto Tena edad1 -0.12993718 0.05043411 12  -2.576  0.1769
    ##  Alto Tena edad0 - Talag edad1     -0.04176684 0.05043411 12  -0.828  0.9564
    ##  Talag edad0 - Alto Pano edad1      0.07696241 0.05043411 12   1.526  0.6559
    ##  Talag edad0 - Alto Tena edad1      0.11833201 0.05043411 12   2.346  0.2485
    ##  Talag edad0 - Talag edad1          0.20650236 0.05043411 12   4.094  0.0145
    ##  Alto Pano edad1 - Alto Tena edad1  0.04136959 0.05043411 12   0.820  0.9580
    ##  Alto Pano edad1 - Talag edad1      0.12953994 0.05043411 12   2.568  0.1790
    ##  Alto Tena edad1 - Talag edad1      0.08817035 0.05043411 12   1.748  0.5289
    ## 
    ## P value adjustment: tukey method for comparing a family of 6 estimates 
    ## 
    ## $cld
    ##  ubicacion edad     emmean        SE df    lower.CL  upper.CL .group
    ##  Alto Tena 0    0.05511364 0.0356623 12 -0.05690984 0.1671371  a    
    ##  Alto Pano 0    0.08519387 0.0356623 12 -0.02682962 0.1972174  ab   
    ##  Talag     1    0.09688048 0.0356623 12 -0.01514301 0.2089040  ab   
    ##  Alto Tena 1    0.18505083 0.0356623 12  0.07302734 0.2970743  abc  
    ##  Alto Pano 1    0.22642042 0.0356623 12  0.11439694 0.3384439   bc  
    ##  Talag     0    0.30338284 0.0356623 12  0.19135935 0.4154063    c  
    ## 
    ## Confidence level used: 0.95 
    ## Conf-level adjustment: sidak method for 6 estimates 
    ## P value adjustment: tukey method for comparing a family of 6 estimates 
    ## significance level used: alpha = 0.05 
    ## NOTE: If two or more means share the same grouping symbol,
    ##       then we cannot show them to be different.
    ##       But we also did not show them to be the same.

## Plots

``` r
# Dose–response curves with fits
print(resultados$plots$dose_response)
```

![](ABTS_DPPH_Ilex_guayusa_files/figure-gfm/plots-1.png)<!-- -->

``` r
# Model diagnostics: residuals vs fitted
print(resultados$plots$residuals_vs_fitted)
```

![](ABTS_DPPH_Ilex_guayusa_files/figure-gfm/plots-2.png)<!-- -->

``` r
# Model diagnostics: residuals QQ-plot
print(resultados$plots$qq_plot)
```

![](ABTS_DPPH_Ilex_guayusa_files/figure-gfm/plots-3.png)<!-- -->

``` r
# Tukey-type comparisons with grouping letters
print(resultados$plots$tukey)
```

![](ABTS_DPPH_Ilex_guayusa_files/figure-gfm/plots-4.png)<!-- -->

### (Optional) Save figures to disk

To export publication-quality figures:

``` r
# Example save calls (modify names and sizes as needed)
#ggplot2::ggsave("01_dose_response_curves.pdf", resultados$plots$dose_response,
#                width = 10, height = 7, units = "in", dpi = 300)
#ggplot2::ggsave("02_residuals_vs_fitted.png", resultados$plots$residuals_vs_fitted,
#                width = 7, height = 5, units = "in", dpi = 300)
#ggplot2::ggsave("03_residuals_qqplot.png", resultados$plots$qq_plot,
#                width = 7, height = 5, units = "in", dpi = 300)
#ggplot2::ggsave("04_tukey_cld.pdf", resultados$plots$tukey,
#                width = 8, height = 6, units = "in", dpi = 300)
```
