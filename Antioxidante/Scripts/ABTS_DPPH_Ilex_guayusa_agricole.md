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

Additionally, the code compiles a variety of procedures and functions to
compute different metrics that will help visualize a Tukey plot
highlighting differences among samples.

## Objective

Process antioxidant activity data to: %PI → IC50 → TEAC, then ANOVA
(location × age) and Tukey, with diagnostic plots.

**Expected input.** An Excel file with columns: type (“Trolox” or
“Muestra”), ID (→ sample_id), ubicacion, edad, “conc” (concentration \>
0), A0 (blank ABTS/DPPH + water), Aprime (sample/trolox + water), A1,
A2, A3 (replicate absorbances of sample/trolox + ABTS/DPPH). If your
names differ, adjust the **Data reading** section.

**Output.** Tables for IC50, TEAC, ANOVA/assumptions, Tukey results, and
figures.

## Package installation and loading

Verify and install libraries, then load them.

``` r
# List of packages required for the analysis. If any are not
# installed in your environment, they will be installed automatically.
# Packages not used in this simplified pipeline (e.g., `drc` and `ggpubr`)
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
  "agricolae",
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
    ## 
    ## [[10]]
    ## [1] TRUE

## Definition of pipeline functions

**Purpose.** Formulas are implemented in the same Rmd script to avoid
missing information.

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
# Function to compute percentage inhibition (%PI) in antioxidant assays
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
  
  # 5. Return a tibble with the column "percent"
  tibble(percent = percent_trunc)
}
```

### IC50

**Purpose:** Fit a four-parameter logistic dose–response curve with
asymptotes fixed at 0 and 100 (TOP = 100, BOTTOM = 0) to estimate IC50.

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
  # 1) Cleaning
  data <- data_subset %>%
    dplyr::filter(!is.na(mean_pi), conc > 0) %>%
    dplyr::arrange(conc)

  if (dplyr::n_distinct(data$conc) < 5) {
    return(list(ic50 = NA_real_, ic50_lower = NA_real_, ic50_upper = NA_real_,
                method = "nlsLM", status = "pocos_puntos"))
  }

  # 2) Monotonicity (allows ↑ or ↓)
  diffs <- diff(data$mean_pi)
  es_monotona <- all(diffs >= 0, na.rm = TRUE) || all(diffs <= 0, na.rm = TRUE)
  if (!es_monotona) {
    return(list(ic50 = NA_real_, ic50_lower = NA_real_, ic50_upper = NA_real_,
                method = "nlsLM", status = "no_monotona"))
  }

  # 3) 50% coverage within the observed range (avoid extrapolation)
  rango <- range(data$mean_pi, na.rm = TRUE)
  cubre50 <- (min(rango) <= 50) && (50 <= max(rango))
  if (!cubre50) {
    return(list(ic50 = NA_real_, ic50_lower = NA_real_, ic50_upper = NA_real_,
                method = "nlsLM", status = "sin_cobertura"))
  }

  # 4) Log-logistic model with TOP=100, BOTTOM=0
  logistic_fun <- function(x, b, e) 100 / (1 + exp(b * (log(x) - log(e))))

  # 5) Starts and bounds: e>0; bounded b (avoid numeric blow-ups)
  start_vals <- list(b = if (diffs[1] < 0)  1 else -1,  # sign by trend
                     e = stats::median(data$conc, na.rm = TRUE))

  # b in [-10, 10] (adjust if curves are steeper); e in (0, Inf)
  fit <- try(
    minpack.lm::nlsLM(mean_pi ~ logistic_fun(conc, b, e),
                      data = data,
                      start = start_vals,
                      lower = c(-10, 0),
                      upper = c( 10, Inf),
                      control = minpack.lm::nls.lm.control(maxiter = 200)),
    silent = TRUE
  )

  if (inherits(fit, "try-error")) {
    return(list(ic50 = NA_real_, ic50_lower = NA_real_, ic50_upper = NA_real_,
                method = "nlsLM", status = "fallo_ajuste"))
  }

  ic50_est <- unname(stats::coef(fit)["e"])

  # 6) Confidence intervals (if stable)
  ci <- try(suppressMessages(stats::confint(fit)), silent = TRUE)
  ic50_lower <- ic50_upper <- NA_real_
  if (!inherits(ci, "try-error") && "e" %in% rownames(ci)) {
    ic50_lower <- ci["e", 1]; ic50_upper <- ci["e", 2]
  }

  list(ic50 = ic50_est, ic50_lower = ic50_lower, ic50_upper = ic50_upper,
       method = "nlsLM", status = "ok")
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

  # 4) Compute TEAC for all samples != Trolox with valid fit:
  #    TEAC = mean_IC50_Trolox / IC50_sample
  teac_tbl <- ic50_tbl %>%
    dplyr::filter(type != "Trolox", status == "ok", !is.na(ic50)) %>%
    dplyr::mutate(teac = ic50_trolox_mean / ic50) %>%
    dplyr::select(type, sample_id, ubicacion, edad, replicate, ic50, teac)

  # 5) Return list with reference stats and per-sample TEAC table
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

  # Explicit factors
  df_teac <- df_teac %>%
    dplyr::mutate(
      ubicacion = factor(ubicacion),
      edad      = factor(edad)
    )

  # Linear model (for Type III ANOVA and assumptions)
  lm_model <- stats::lm(teac ~ ubicacion * edad, data = df_teac)

  # Type III ANOVA (informative)
  anova_res <- car::Anova(lm_model, type = 3) %>% broom::tidy()

  # Assumptions
  shapiro_p <- tryCatch(stats::shapiro.test(stats::resid(lm_model))$p.value,
                        error = function(e) NA_real_)
  levene_p  <- tryCatch(
    car::leveneTest(stats::resid(lm_model) ~ interaction(df_teac$ubicacion, df_teac$edad),
                    center = median)$`Pr(>F)`[1],
    error = function(e) NA_real_
  )

  # --- Tukey with agricolae ----------------------------------------------------
  # For contrasts with significant interaction, create the combined factor:
  # "Age:Location" in that order, as requested in the plot title.
  df_teac <- df_teac %>%
    dplyr::mutate(group_AL = interaction(edad, ubicacion, sep = ":"))  # Age:Location

  # Interaction p-value from the Type III
  p_int <- anova_res %>%
    dplyr::filter(term == "ubicacion:edad") %>%
    dplyr::pull(p.value)
  p_int <- ifelse(length(p_int) == 0, NA_real_, p_int)

  # Output structure for Tukey (agricolae)
  if (!is.na(p_int) && p_int < 0.05) {
    # Significant interaction: one-way ANOVA on the combined factor
    aov_int <- stats::aov(teac ~ group_AL, data = df_teac)
    hsdi    <- agricolae::HSD.test(aov_int, "group_AL", group = TRUE)

    tukey_res <- list(
      comparison_type = "interaction_AL",
      # Elements from agricolae used for plotting:
      groups  = hsdi$groups,   # compact letters per group
      means   = hsdi$means,    # means and n per group
      HSDtest = hsdi           # full object in case you want to inspect
    )

  } else {
    # No interaction: main effects separately
    # (use a model with both factors for coherence with agricolae)
    aov_main <- stats::aov(teac ~ ubicacion + edad, data = df_teac)
    hsd_ub   <- agricolae::HSD.test(aov_main, "ubicacion", group = TRUE)
    hsd_ed   <- agricolae::HSD.test(aov_main, "edad",      group = TRUE)

    tukey_res <- list(
      comparison_type = "main_effects",
      ubicacion = list(groups = hsd_ub$groups, means = hsd_ub$means, HSDtest = hsd_ub),
      edad      = list(groups = hsd_ed$groups, means = hsd_ed$means, HSDtest = hsd_ed)
    )
  }

  # Package results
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
  # 2) Predictions of the fitted curves
  #    Identify each curve (type + sample_id + location + age + replicate)
  unique_curves <- agg_data %>%
    dplyr::select(type, sample_id, ubicacion, edad, replicate) %>%
    dplyr::distinct()

  curve_predictions <- list()
  for (i in seq_len(nrow(unique_curves))) {
    # Subset of data for that curve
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

      # Extract coefficients and predict if the fit was successful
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
  # 4) Diagnostic plots of the ANOVA model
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

  # QQ-plot of residuals
  p_qq <- ggplot2::ggplot(df_res, ggplot2::aes(sample = resid)) +
    ggplot2::stat_qq() +
    ggplot2::stat_qq_line() +
    ggplot2::labs(title = "QQ-plot de residuos (TEAC)",
                  x = "Cuantiles teóricos", y = "Cuantiles de residuos") +
    ggplot2::theme_minimal()

  plots$residuals_vs_fitted <- p_res_fitted
  plots$qq_plot <- p_qq

  # --------------------------------------------------------------------
  # 5) Tukey multiple-comparisons plot (agricolae::HSD.test)
  tukey_res <- anova_results$tukey

  # Location -> code mapping (for A/B/C labels)
  ub_map <- c("Talag" = "A", "Alto Pano" = "B", "Alto Tena" = "C")

  # Helper to relabel "Age:Location" -> "X-Y" (X=A/B/C, Y=0/1)
  recode_interaction_label <- function(x) {
    # x comes as "edad:ubicacion" (e.g., "0:Talag")
    age <- sub("^([^:]+):.*$", "\\1", x)
    loc <- sub("^.*:([^:]+)$", "\\1", x)
    loc_code <- dplyr::recode(loc, !!!ub_map)
    paste0(loc_code, "-", age)
  }

  if (tukey_res$comparison_type == "interaction_AL") {
    # ---- Case: significant interaction (Age:Location) ----
    # 'groups' = compact letters per level
    cld_tbl <- tukey_res$groups %>%
      tibble::rownames_to_column("group_AL") %>%
      dplyr::select(group_AL, groups) %>%
      dplyr::mutate(label = recode_interaction_label(group_AL))

    # 'means' = per-level stats (includes 'means', 'std', 'r', etc. depending on version)
    means_tbl <- tukey_res$means %>%
      tibble::rownames_to_column("group_AL")

    # Robustly detect mean and sd columns
    if ("means" %in% names(means_tbl)) {
      means_tbl <- dplyr::rename(means_tbl, mean_teac = means)
    } else if ("teac" %in% names(means_tbl)) {
      means_tbl <- dplyr::rename(means_tbl, mean_teac = teac)
    } else {
      cand <- setdiff(names(means_tbl), c("group_AL", "r", "Min", "Max", "Q25", "Q50", "Q75"))
      means_tbl$mean_teac <- means_tbl[[cand[1]]]
    }
    if (!("std" %in% names(means_tbl))) {
      means_tbl$std <- NA_real_   # if not available, keep NA (no error bars)
    }

    df_plot <- cld_tbl %>%
      dplyr::left_join(means_tbl, by = "group_AL") %>%
      dplyr::mutate(
        ymin = mean_teac - std,
        ymax = mean_teac + std,
        # if std is NA, avoid error in error bars
        ymin = ifelse(is.na(std), NA_real_, ymin),
        ymax = ifelse(is.na(std), NA_real_, ymax)
      )

    p_tukey <- ggplot2::ggplot(df_plot, ggplot2::aes(x = label, y = mean_teac)) +
      # Error bars ±SD (if available)
      ggplot2::geom_errorbar(ggplot2::aes(ymin = ymin, ymax = ymax), width = 0.25, alpha = 0.8, na.rm = TRUE) +
      # Mean point (colored by compact letter)
      ggplot2::geom_point(ggplot2::aes(color = groups), size = 2) +
      # Compact letter on top of the point (same color)
      ggplot2::geom_text(ggplot2::aes(label = groups, color = groups), vjust = -0.6, fontface = "bold") +
      ggplot2::labs(
        title = "Tukey DPPH Comparison (Age:Location)",
        x = "Groups",
        y = "Estimated TEAC average"
      ) +
      ggplot2::theme_minimal() +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = 0, vjust = 0.8),
        legend.position = "none"  # hide legend: color directly encodes the letter
      )

    plots$tukey <- p_tukey

  } else {
    # ---- Case: no interaction -> separate main effects ----
    # LOCATION
    g1 <- tukey_res$ubicacion$groups %>%
      tibble::rownames_to_column("level") %>%
      dplyr::select(level, groups) %>%
      dplyr::mutate(label = dplyr::recode(level, !!!ub_map))
    m1 <- tukey_res$ubicacion$means %>% tibble::rownames_to_column("level")

    if ("means" %in% names(m1)) {
      m1 <- dplyr::rename(m1, mean_teac = means)
    } else if ("teac" %in% names(m1)) {
      m1 <- dplyr::rename(m1, mean_teac = teac)
    } else {
      cand <- setdiff(names(m1), c("level", "r", "Min", "Max", "Q25", "Q50", "Q75"))
      m1$mean_teac <- m1[[cand[1]]]
    }
    if (!("std" %in% names(m1))) m1$std <- NA_real_

    df_ub <- g1 %>% dplyr::left_join(m1, by = "level") %>%
      dplyr::mutate(
        ymin = mean_teac - std,
        ymax = mean_teac + std,
        ymin = ifelse(is.na(std), NA_real_, ymin),
        ymax = ifelse(is.na(std), NA_real_, ymax),
        factor = "ubicacion"
      )

    # AGE
    g2 <- tukey_res$edad$groups %>%
      tibble::rownames_to_column("level") %>%
      dplyr::select(level, groups) %>%
      dplyr::mutate(label = level)  # edad already 0/1
    m2 <- tukey_res$edad$means %>% tibble::rownames_to_column("level")

    if ("means" %in% names(m2)) {
      m2 <- dplyr::rename(m2, mean_teac = means)
    } else if ("teac" %in% names(m2)) {
      m2 <- dplyr::rename(m2, mean_teac = teac)
    } else {
      cand <- setdiff(names(m2), c("level", "r", "Min", "Max", "Q25", "Q50", "Q75"))
      m2$mean_teac <- m2[[cand[1]]]
    }
    if (!("std" %in% names(m2))) m2$std <- NA_real_

    df_ed <- g2 %>% dplyr::left_join(m2, by = "level") %>%
      dplyr::mutate(
        ymin = mean_teac - std,
        ymax = mean_teac + std,
        ymin = ifelse(is.na(std), NA_real_, ymin),
        ymax = ifelse(is.na(std), NA_real_, ymax),
        factor = "edad"
      )

    df_all <- dplyr::bind_rows(df_ub, df_ed)

    p_tukey <- ggplot2::ggplot(df_all, ggplot2::aes(x = label, y = mean_teac)) +
      ggplot2::geom_errorbar(ggplot2::aes(ymin = ymin, ymax = ymax), width = 0.25, alpha = 0.8, na.rm = TRUE) +
      ggplot2::geom_point(ggplot2::aes(color = groups), size = 2) +
      ggplot2::geom_text(ggplot2::aes(label = groups, color = groups), vjust = -0.6, fontface = "bold") +
      ggplot2::facet_wrap(~ factor, scales = "free_x") +
      ggplot2::labs(
        title = "Tukey DPPH Comparison (Age:Location)",
        x = "Groups",
        y = "Estimated TEAC average"
      ) +
      ggplot2::theme_minimal() +
      ggplot2::theme(legend.position = "none")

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

**Inputs:** - path_to_csv: path to the CSV file with minimum columns:
type, sample_id, ubicacion, edad, conc, A, Aprime, A0, replicate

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

  # 3) Defensive type coercion to avoid surprises from reading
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

  # 5) Compute %PI per record and append to the data frame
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
main sheet and transform the data to long (tidy) format, generating one
row per replicate (A1, A2, A3 → rows). - Standardize column names and
types as expected by the pipeline. - Save a temporary CSV ready to be
consumed by run_abts_pipeline().

**Requirements:** - Packages: readxl, dplyr, tidyr, readr - Minimum
Excel structure: \* ID (sample identifier) → renamed to sample_id \*
type, ubicacion, edad \* conc (concentration) \* A0, Aprime (controls
per concentration) \* A1, A2, A3 (replicate absorbances)

``` r
# 1) Path to the Excel file. Adjust path/name if necessary.
ppath <- "../ANOVA"
path_excel <- "../Data/Antioxidante_gaby_tidy-ABTS.xlsx"

# 2) Defensive check: file existence
if (!file.exists(path_excel)) {
  stop(paste("File not found:", path_excel))
}

# 3) Read Excel
#    - If there are multiple sheets, specify in read_excel(sheet = "sheet_name" or index)
raw_data <- readxl::read_excel(path_excel)
#   Suggestion: validate column names here if the source varies across files.

# 4) Transform to long (tidy) format
#    - In the original file, A1, A2, and A3 are replicate absorbances (A).
#    - Aprime and A0 are unique per concentration.
#    - Pivot A1:A3 to rows and extract the replicate index with names_pattern.
raw_long <- raw_data %>%
  dplyr::rename(sample_id = ID) %>%            # Standard expected by the pipeline
  tidyr::pivot_longer(
    cols = c("A1", "A2", "A3"),                # Replicate columns
    names_to = "replicate",                    # New column: replicate index
    values_to = "A",                           # New column: absorbance
    names_pattern = "A(\\d)"                 # Extract 1, 2, 3 from "A1", "A2", "A3"
  ) %>%
  dplyr::mutate(
    replicate = as.integer(replicate),         # Replicate index as integer
    type      = as.character(type),
    ubicacion = as.character(ubicacion),
    edad      = as.character(edad)
  ) %>%
  # 5) Select and order columns according to the pipeline interface
  #    (use dplyr::select to avoid clashes with select() from other packages)
  dplyr::select(type, sample_id, ubicacion, edad, conc, A0, Aprime, A, replicate)

# 6) Quality filter: remove rows without replicate absorbance
raw_long <- raw_long %>%
  dplyr::filter(!is.na(A))

# 7) Persist to a CSV ready for the pipeline in the Outputs folder (next to the .Rmd)
temp_csv <- file.path(OUTPUTS_DIR, "abts_input_long.csv")
readr::write_csv(raw_long, temp_csv)

message("Transformed data saved to: ", temp_csv)
```

## Pipeline execution

Once the data have been converted to a temporary CSV file, the
`run_abts_pipeline()` function defined in this same notebook is invoked.
This function assembles the entire workflow: computes percent
inhibition, fits dose–response curves, estimates IC50s, calculates the
TEAC index, performs a factorial ANOVA, and generates the diagnostic and
comparison plots. If you wish to modify any component of the analysis
(e.g., adjust only certain samples or change the statistical model),
edit the definition of `run_abts_pipeline()` in the functions section
and rerun the relevant cells.

``` r
# Run the pipeline with the temporary CSV file. The result is
# a list with tables, statistical results, and plots.
resultados <- run_abts_pipeline(temp_csv)
```

``` r
if (!exists("resultados") || !is.list(resultados)) {
  stop("The object 'resultados' was not found. Make sure to run the 'run-pipeline' chunk without errors.")
}

# 1) IC50 per curve
readr::write_csv(resultados$ic50_series, file.path(OUTPUTS_DIR, "IC50_series.csv"))

# 2) Trolox statistics
readr::write_csv(resultados$ic50_trolox, file.path(OUTPUTS_DIR, "IC50_Trolox_summary.csv"))

# 3) TEAC table
readr::write_csv(resultados$teac_table, file.path(OUTPUTS_DIR, "TEAC_table.csv"))

# 4) ANOVA and assumptions
readr::write_csv(resultados$anova,     file.path(OUTPUTS_DIR, "ANOVA_TypeIII.csv"))
readr::write_csv(resultados$supuestos, file.path(OUTPUTS_DIR, "ANOVA_assumptions.csv"))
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
    ## $ edad      <chr> "0", "0", "0", "2", "2", "2", "0", "0", "0", "2", "2", "2", …
    ## $ replicate <int> 1, 2, 3, 1, 2, 3, 1, 2, 3, 1, 2, 3, 1, 2, 3, 1, 2, 3, 1, 2, 3
    ## $ ic50      <dbl> 135.53846, 135.79169, 135.87382, 146.45064, 153.67060, 146.2…
    ## $ ic50_low  <dbl> 108.36441, 108.05657, 108.17058, 88.26647, 91.60743, 90.0691…
    ## $ ic50_up   <dbl> 165.98546, 166.94127, 167.00014, 219.11847, 239.44941, 216.5…
    ## $ method    <chr> "nlsLM", "nlsLM", "nlsLM", "nlsLM", "nlsLM", "nlsLM", "nlsLM…
    ## $ status    <chr> "ok", "ok", "ok", "ok", "ok", "ok", "ok", "ok", "ok", "ok", …

``` r
# Statistics of the average Trolox IC50
resultados$ic50_trolox
```

    ## # A tibble: 1 × 3
    ##   ic50_trolox_mean ic50_trolox_sd ic50_trolox_n
    ##              <dbl>          <dbl>         <int>
    ## 1             43.2         0.0216             3

## TEAC index

``` r
# TEAC table for each sample
resultados$teac_table
```

    ## # A tibble: 17 × 7
    ##    type    sample_id ubicacion edad  replicate  ic50  teac
    ##    <chr>   <chr>     <chr>     <chr>     <int> <dbl> <dbl>
    ##  1 Muestra A-0       Talag     0             1  136. 0.319
    ##  2 Muestra A-0       Talag     0             2  136. 0.318
    ##  3 Muestra A-0       Talag     0             3  136. 0.318
    ##  4 Muestra A-2       Talag     2             1  146. 0.295
    ##  5 Muestra A-2       Talag     2             2  154. 0.281
    ##  6 Muestra A-2       Talag     2             3  146. 0.296
    ##  7 Muestra B-0       Alto Pano 0             1  120. 0.361
    ##  8 Muestra B-0       Alto Pano 0             2  122. 0.355
    ##  9 Muestra B-0       Alto Pano 0             3  121. 0.357
    ## 10 Muestra B-2       Alto Pano 2             1  104. 0.416
    ## 11 Muestra B-2       Alto Pano 2             2  104. 0.415
    ## 12 Muestra C-0       Alto Tena 0             1  129. 0.336
    ## 13 Muestra C-0       Alto Tena 0             2  125. 0.345
    ## 14 Muestra C-0       Alto Tena 0             3  130. 0.332
    ## 15 Muestra C-2       Alto Tena 2             1  141. 0.306
    ## 16 Muestra C-2       Alto Tena 2             2  139. 0.310
    ## 17 Muestra C-2       Alto Tena 2             3  141. 0.307

## ANOVA and assumption checks

``` r
# ANOVA summary (original model and, if applicable, transformed)
resultados$anova
```

    ## # A tibble: 5 × 5
    ##   term              sumsq    df statistic   p.value
    ##   <chr>             <dbl> <dbl>     <dbl>     <dbl>
    ## 1 (Intercept)    0.384        1   16853.   7.09e-19
    ## 2 ubicacion      0.00232      2      50.9  2.76e- 6
    ## 3 edad           0.00394      1     173.   4.53e- 8
    ## 4 ubicacion:edad 0.00637      2     140.   1.52e- 8
    ## 5 Residuals      0.000251    11      NA   NA

``` r
# Normality and homoscedasticity tests
resultados$supuestos
```

    ## # A tibble: 2 × 2
    ##   test                              p.value
    ##   <chr>                               <dbl>
    ## 1 Shapiro-Wilk (residual normality)   0.595
    ## 2 Levene (variance homogeneity)       0.698

## Multiple comparisons (Tukey)

``` r
# Multiple-comparison results depending on the presence of interaction
resultados$tukey
```

    ## $comparison_type
    ## [1] "interaction_AL"
    ## 
    ## $groups
    ##                  teac groups
    ## 2:Alto Pano 0.4150365      a
    ## 0:Alto Pano 0.3577509      b
    ## 0:Alto Tena 0.3377351      c
    ## 0:Talag     0.3184384      d
    ## 2:Alto Tena 0.3077770      d
    ## 2:Talag     0.2906494      e
    ## 
    ## $means
    ##                  teac          std r          se       Min       Max       Q25
    ## 0:Alto Pano 0.3577509 0.0028561116 3 0.002755776 0.3554783 0.3609569 0.3561478
    ## 0:Alto Tena 0.3377351 0.0067666492 3 0.002755776 0.3323619 0.3453343 0.3339355
    ## 0:Talag     0.3184384 0.0004103243 3 0.002755776 0.3181119 0.3188990 0.3182081
    ## 2:Alto Pano 0.4150365 0.0007113428 2 0.003375123 0.4145335 0.4155395 0.4147850
    ## 2:Alto Tena 0.3077770 0.0022212038 3 0.002755776 0.3062149 0.3103197 0.3065056
    ## 2:Talag     0.2906494 0.0081244048 3 0.002755776 0.2812710 0.2955396 0.2882043
    ##                   Q50       Q75
    ## 0:Alto Pano 0.3568174 0.3588871
    ## 0:Alto Tena 0.3355091 0.3404217
    ## 0:Talag     0.3183043 0.3186017
    ## 2:Alto Pano 0.4150365 0.4152880
    ## 2:Alto Tena 0.3067964 0.3085580
    ## 2:Talag     0.2951376 0.2953386
    ## 
    ## $HSDtest
    ## $statistics
    ##        MSerror Df      Mean       CV
    ##   2.278291e-05 11 0.3333603 1.431827
    ## 
    ## $parameters
    ##    test   name.t ntr StudentizedRange alpha
    ##   Tukey group_AL   6         4.822972  0.05
    ## 
    ## $means
    ##                  teac          std r          se       Min       Max       Q25
    ## 0:Alto Pano 0.3577509 0.0028561116 3 0.002755776 0.3554783 0.3609569 0.3561478
    ## 0:Alto Tena 0.3377351 0.0067666492 3 0.002755776 0.3323619 0.3453343 0.3339355
    ## 0:Talag     0.3184384 0.0004103243 3 0.002755776 0.3181119 0.3188990 0.3182081
    ## 2:Alto Pano 0.4150365 0.0007113428 2 0.003375123 0.4145335 0.4155395 0.4147850
    ## 2:Alto Tena 0.3077770 0.0022212038 3 0.002755776 0.3062149 0.3103197 0.3065056
    ## 2:Talag     0.2906494 0.0081244048 3 0.002755776 0.2812710 0.2955396 0.2882043
    ##                   Q50       Q75
    ## 0:Alto Pano 0.3568174 0.3588871
    ## 0:Alto Tena 0.3355091 0.3404217
    ## 0:Talag     0.3183043 0.3186017
    ## 2:Alto Pano 0.4150365 0.4152880
    ## 2:Alto Tena 0.3067964 0.3085580
    ## 2:Talag     0.2951376 0.2953386
    ## 
    ## $comparison
    ## NULL
    ## 
    ## $groups
    ##                  teac groups
    ## 2:Alto Pano 0.4150365      a
    ## 0:Alto Pano 0.3577509      b
    ## 0:Alto Tena 0.3377351      c
    ## 0:Talag     0.3184384      d
    ## 2:Alto Tena 0.3077770      d
    ## 2:Talag     0.2906494      e
    ## 
    ## attr(,"class")
    ## [1] "group"

## Plots

``` r
# Dose–response curves with fits
print(resultados$plots$dose_response)
```

![](ABTS_DPPH_Ilex_guayusa_agricole_files/figure-gfm/plots-1.png)<!-- -->

``` r
# Model diagnostics: residuals vs fitted
print(resultados$plots$residuals_vs_fitted)
```

![](ABTS_DPPH_Ilex_guayusa_agricole_files/figure-gfm/plots-2.png)<!-- -->

``` r
# Model diagnostics: residuals QQ-plot
print(resultados$plots$qq_plot)
```

![](ABTS_DPPH_Ilex_guayusa_agricole_files/figure-gfm/plots-3.png)<!-- -->

``` r
# Tukey-type comparisons with grouping letters
print(resultados$plots$tukey)
```

![](ABTS_DPPH_Ilex_guayusa_agricole_files/figure-gfm/plots-4.png)<!-- -->

### (Optional) Save figures to disk

To export publication-quality figures:

``` r
# Example save calls (modify names and sizes as needed)
ggplot2::ggsave("01_dose_response_curves.pdf", resultados$plots$dose_response,
                width = 10, height = 7, units = "in", dpi = 300)
ggplot2::ggsave("02_residuals_vs_fitted.png", resultados$plots$residuals_vs_fitted,
                width = 7, height = 5, units = "in", dpi = 300)
ggplot2::ggsave("03_residuals_qqplot.png", resultados$plots$qq_plot,
                width = 7, height = 5, units = "in", dpi = 300)
ggplot2::ggsave("04_tukey_cld.pdf", resultados$plots$tukey,
                width = 8, height = 6, units = "in", dpi = 300)
```
