# Global variables to avoid R CMD check NOTEs
utils::globalVariables(c(
 "term", "estimate", "std.error", "p.value", "conf.low", "conf.high",
 "Effect", "Estimate", "CI_lower", "CI_upper", "pval", "Proportion",
 "lhs", "op", "rhs", "est", "se", "pvalue", "ci.lower", "ci.upper",
 "y.level", "RRR", ".", "outcome", "variable", "value", "RRR_CI",
 "Path", "SE", "CI", "PR", "lower", "upper", "Variables", "PR_CI",
 "e_value", "e_value_ci", "RERI", "AP", "S_index"
))

# =============================================================================
# MEDIATION ANALYSIS FUNCTIONS
# =============================================================================

#' Mediation Analysis (Baron & Kenny with Sobel Test)
#'
#' Performs mediation analysis to examine whether the effect of X on Y is
#' mediated through M. Uses the Baron & Kenny approach with Sobel test for
#' significance of the indirect effect.
#'
#' @param data A data frame containing the variables.
#' @param X Character string specifying the independent variable name.
#' @param M Character string specifying the mediator variable name.
#' @param Y Character string specifying the outcome variable name.
#' @param covars Character vector of covariate names to adjust for. Default is NULL.
#' @param family Family for Y model: "binomial" or "gaussian". Default is "gaussian".
#'
#' @return A list containing:
#'   - total_effect: Total effect of X on Y
#'   - direct_effect: Direct effect of X on Y controlling for M
#'   - indirect_effect: Indirect effect (mediated through M)
#'   - proportion_mediated: Proportion of total effect that is mediated
#'   - sobel_test: Sobel test results for indirect effect
#'   - models: List of fitted models
#'
#' @import dplyr broom
#' @export
#'
#' @examples
#' \dontrun{
#' # Mediation: shift_work -> sleep_disorder -> depression
#' result <- medf(
#'   data = df,
#'   X = "shift_work",
#'   M = "sleep_disorder",
#'   Y = "depression",
#'   covars = c("age", "sex"),
#'   family = "binomial"
#' )
#' }
medf <- function(data, X, M, Y, covars = NULL, family = "gaussian") {
  suppressWarnings({
    # Build formulas
    if (!is.null(covars) && length(covars) > 0) {
      covar_str <- paste(covars, collapse = " + ")
      formula_total <- stats::as.formula(paste(Y, "~", X, "+", covar_str))
      formula_m <- stats::as.formula(paste(M, "~", X, "+", covar_str))
      formula_direct <- stats::as.formula(paste(Y, "~", X, "+", M, "+", covar_str))
    } else {
      formula_total <- stats::as.formula(paste(Y, "~", X))
      formula_m <- stats::as.formula(paste(M, "~", X))
      formula_direct <- stats::as.formula(paste(Y, "~", X, "+", M))
    }

    # Step 1: Total effect (c path) - X -> Y
    if (family == "binomial") {
      mod_total <- stats::glm(formula_total, data = data, family = stats::binomial())
    } else {
      mod_total <- stats::lm(formula_total, data = data)
    }

    # Step 2: X -> M (a path)
    mod_m <- stats::lm(formula_m, data = data)

    # Step 3: Direct effect (c' path) - X -> Y controlling for M
    if (family == "binomial") {
      mod_direct <- stats::glm(formula_direct, data = data, family = stats::binomial())
    } else {
      mod_direct <- stats::lm(formula_direct, data = data)
    }

    # Extract coefficients
    tidy_total <- broom::tidy(mod_total)
    tidy_m <- broom::tidy(mod_m)
    tidy_direct <- broom::tidy(mod_direct)

    c_total <- tidy_total %>% dplyr::filter(term == X) %>% dplyr::pull(estimate)
    c_total_se <- tidy_total %>% dplyr::filter(term == X) %>% dplyr::pull(std.error)
    c_total_p <- tidy_total %>% dplyr::filter(term == X) %>% dplyr::pull(p.value)

    a_path <- tidy_m %>% dplyr::filter(term == X) %>% dplyr::pull(estimate)
    a_se <- tidy_m %>% dplyr::filter(term == X) %>% dplyr::pull(std.error)
    a_p <- tidy_m %>% dplyr::filter(term == X) %>% dplyr::pull(p.value)

    c_prime <- tidy_direct %>% dplyr::filter(term == X) %>% dplyr::pull(estimate)
    c_prime_se <- tidy_direct %>% dplyr::filter(term == X) %>% dplyr::pull(std.error)
    c_prime_p <- tidy_direct %>% dplyr::filter(term == X) %>% dplyr::pull(p.value)

    b_path <- tidy_direct %>% dplyr::filter(term == M) %>% dplyr::pull(estimate)
    b_se <- tidy_direct %>% dplyr::filter(term == M) %>% dplyr::pull(std.error)
    b_p <- tidy_direct %>% dplyr::filter(term == M) %>% dplyr::pull(p.value)

    # Indirect effect = a * b
    indirect <- a_path * b_path

    # Sobel test for indirect effect
    sobel_se <- sqrt(b_path^2 * a_se^2 + a_path^2 * b_se^2)
    sobel_z <- indirect / sobel_se
    sobel_p <- 2 * (1 - stats::pnorm(abs(sobel_z)))

    # Proportion mediated
    if (c_total != 0) {
      prop_mediated <- (indirect / c_total) * 100
    } else {
      prop_mediated <- NA
    }

    # Create result object
    result <- list(
      total_effect = list(
        estimate = c_total,
        se = c_total_se,
        p.value = c_total_p,
        description = "Total effect of X on Y (c path)"
      ),
      a_path = list(
        estimate = a_path,
        se = a_se,
        p.value = a_p,
        description = "Effect of X on M (a path)"
      ),
      b_path = list(
        estimate = b_path,
        se = b_se,
        p.value = b_p,
        description = "Effect of M on Y controlling for X (b path)"
      ),
      direct_effect = list(
        estimate = c_prime,
        se = c_prime_se,
        p.value = c_prime_p,
        description = "Direct effect of X on Y controlling for M (c' path)"
      ),
      indirect_effect = list(
        estimate = indirect,
        se = sobel_se,
        z = sobel_z,
        p.value = sobel_p,
        description = "Indirect effect (a * b)"
      ),
      proportion_mediated = prop_mediated,
      sobel_test = list(
        z = sobel_z,
        p.value = sobel_p
      ),
      models = list(
        total = mod_total,
        mediator = mod_m,
        direct = mod_direct
      ),
      variables = list(X = X, M = M, Y = Y),
      family = family
    )

    class(result) <- c("medf_result", class(result))
    return(result)
  })
}

#' Mediation Analysis Results Table
#'
#' Creates an HTML table summarizing the mediation analysis results.
#'
#' @param result An object returned by `medf()`.
#' @param digits Number of decimal places. Default is 3.
#'
#' @return An htmlTable object.
#' @import dplyr htmlTable
#' @export
#'
#' @examples
#' \dontrun{
#' result <- medf(df, "X", "M", "Y")
#' medTabf(result)
#' }
medTabf <- function(result, digits = 3) {
  suppressWarnings({
    X <- result$variables$X
    M <- result$variables$M
    Y <- result$variables$Y

    # Format p-values
    fmt_p <- function(p) {
      if (is.na(p)) return("-")
      if (p < 0.001) return("<0.001")
      sprintf(paste0("%.", digits, "f"), p)
    }

    # Build summary table
    summary_df <- data.frame(
      Effect = c(
        paste0("Total Effect (", X, " -> ", Y, ")"),
        paste0("Path a (", X, " -> ", M, ")"),
        paste0("Path b (", M, " -> ", Y, ")"),
        paste0("Direct Effect (", X, " -> ", Y, " | ", M, ")"),
        paste0("Indirect Effect (via ", M, ")")
      ),
      Estimate = c(
        sprintf(paste0("%.", digits, "f"), result$total_effect$estimate),
        sprintf(paste0("%.", digits, "f"), result$a_path$estimate),
        sprintf(paste0("%.", digits, "f"), result$b_path$estimate),
        sprintf(paste0("%.", digits, "f"), result$direct_effect$estimate),
        sprintf(paste0("%.", digits, "f"), result$indirect_effect$estimate)
      ),
      SE = c(
        sprintf(paste0("%.", digits, "f"), result$total_effect$se),
        sprintf(paste0("%.", digits, "f"), result$a_path$se),
        sprintf(paste0("%.", digits, "f"), result$b_path$se),
        sprintf(paste0("%.", digits, "f"), result$direct_effect$se),
        sprintf(paste0("%.", digits, "f"), result$indirect_effect$se)
      ),
      p.value = c(
        fmt_p(result$total_effect$p.value),
        fmt_p(result$a_path$p.value),
        fmt_p(result$b_path$p.value),
        fmt_p(result$direct_effect$p.value),
        fmt_p(result$indirect_effect$p.value)
      ),
      stringsAsFactors = FALSE
    )

    # Add proportion mediated
    prop_text <- ifelse(is.na(result$proportion_mediated),
                       "-",
                       sprintf("%.1f%%", result$proportion_mediated))

    summary_df %>%
      htmlTable::addHtmlTableStyle(align = "lccc") %>%
      htmlTable::htmlTable(
        rnames = FALSE,
        caption = sprintf("Mediation Analysis: %s -> %s -> %s<br>Proportion Mediated: %s",
                         X, M, Y, prop_text)
      )
  })
}

# =============================================================================
# PATH ANALYSIS FUNCTIONS (SEM with lavaan)
# =============================================================================

#' Path Analysis using Structural Equation Modeling
#'
#' Performs path analysis using lavaan for more complex mediation models
#' with multiple mediators or paths.
#'
#' @param data A data frame containing the variables.
#' @param model A lavaan model syntax string.
#' @param ... Additional arguments passed to lavaan::sem().
#'
#' @return A lavaan fit object with additional class "pathf_result".
#' @export
#'
#' @examples
#' \dontrun{
#' model <- '
#'   # Direct effect
#'   depression ~ c*shift_work + b*sleep_disorder
#'   # Mediator
#'   sleep_disorder ~ a*shift_work
#'   # Indirect and total effects
#'   indirect := a*b
#'   total := c + a*b
#' '
#' result <- pathf(df, model)
#' pathTabf(result)
#' }
pathf <- function(data, model, ...) {
  if (!requireNamespace("lavaan", quietly = TRUE)) {
    stop("Package 'lavaan' is required for path analysis. Install with: install.packages('lavaan')")
  }

  fit <- lavaan::sem(model, data = data, ...)
  class(fit) <- c("pathf_result", class(fit))
  return(fit)
}

#' Path Analysis Results Table
#'
#' Creates an HTML table summarizing path analysis results from lavaan.
#'
#' @param fit A lavaan fit object (from `pathf()` or `lavaan::sem()`).
#' @param digits Number of decimal places. Default is 3.
#'
#' @return An htmlTable object.
#' @import dplyr htmlTable
#' @export
#'
#' @examples
#' \dontrun{
#' fit <- pathf(df, model)
#' pathTabf(fit)
#' }
pathTabf <- function(fit, digits = 3) {
  if (!requireNamespace("lavaan", quietly = TRUE)) {
    stop("Package 'lavaan' is required.")
  }

  suppressWarnings({
    # Extract parameter estimates
    params <- lavaan::parameterEstimates(fit, ci = TRUE)

    # Format table
    result_df <- params %>%
      dplyr::filter(op %in% c("~", ":=")) %>%
      dplyr::mutate(
        Path = dplyr::case_when(
          op == "~" ~ paste(lhs, "<-", rhs),
          op == ":=" ~ paste(lhs, "(defined)")
        ),
        Estimate = sprintf(paste0("%.", digits, "f"), est),
        SE = sprintf(paste0("%.", digits, "f"), se),
        CI = sprintf("(%.2f, %.2f)", ci.lower, ci.upper),
        p.value = ifelse(pvalue < 0.001, "<0.001", sprintf("%.3f", pvalue))
      ) %>%
      dplyr::select(Path, Estimate, SE, CI, p.value)

    result_df %>%
      htmlTable::addHtmlTableStyle(align = "lcccc") %>%
      htmlTable::htmlTable(
        rnames = FALSE,
        caption = "Path Analysis Results (SEM)"
      )
  })
}

# =============================================================================
# MULTINOMIAL LOGISTIC REGRESSION FUNCTIONS
# =============================================================================

#' Multinomial Logistic Regression
#'
#' Fits a multinomial logistic regression model for outcomes with more than
#' two categories using the nnet package.
#'
#' @param data A data frame containing the variables.
#' @param formula A formula specifying the model (e.g., outcome ~ x1 + x2).
#' @param ref Reference category for the outcome. Default is NULL (uses first level).
#' @param ... Additional arguments passed to nnet::multinom().
#'
#' @return A multinom model object with additional class "multinomf_result".
#' @export
#'
#' @examples
#' \dontrun{
#' # Predict job strain category (4 levels) from work factors
#' mod <- multinomf(
#'   data = df,
#'   formula = jdc_group ~ age + sex + work_hours,
#'   ref = "low_strain"
#' )
#' multinomTabf(mod)
#' }
multinomf <- function(data, formula, ref = NULL, ...) {
  if (!requireNamespace("nnet", quietly = TRUE)) {
    stop("Package 'nnet' is required. Install with: install.packages('nnet')")
  }

  # Get outcome variable name
  outcome_var <- as.character(formula[[2]])

  # Set reference level if specified
  if (!is.null(ref)) {
    data[[outcome_var]] <- stats::relevel(factor(data[[outcome_var]]), ref = ref)
  }

  # Fit model (suppress iteration output)
  mod <- nnet::multinom(formula, data = data, trace = FALSE, ...)

  class(mod) <- c("multinomf_result", class(mod))
  attr(mod, "ref_level") <- ref
  return(mod)
}

#' Multinomial Logistic Regression Results Table
#'
#' Creates an HTML table showing Relative Risk Ratios (RRR) and 95% CI
#' for multinomial logistic regression.
#'
#' @param model A multinomial model object from `multinomf()` or `nnet::multinom()`.
#' @param digits Number of decimal places. Default is 2.
#'
#' @return An htmlTable object.
#' @import dplyr tidyr htmlTable
#' @export
#'
#' @examples
#' \dontrun{
#' mod <- multinomf(df, jdc_group ~ age + sex)
#' multinomTabf(mod)
#' }
multinomTabf <- function(model, digits = 2) {
  suppressWarnings({
    # Get coefficients and standard errors
    coefs <- stats::coef(model)
    se <- summary(model)$standard.errors

    # Handle single outcome level case
    if (is.null(dim(coefs))) {
      coefs <- matrix(coefs, nrow = 1)
      se <- matrix(se, nrow = 1)
      rownames(coefs) <- rownames(se) <- levels(model$model[[1]])[2]
    }

    # Calculate RRR and CI
    rrr <- exp(coefs)
    ci_lower <- exp(coefs - 1.96 * se)
    ci_upper <- exp(coefs + 1.96 * se)

    # Calculate p-values
    z <- coefs / se
    pvals <- 2 * (1 - stats::pnorm(abs(z)))

    # Build result data frame
    outcomes <- rownames(coefs)
    variables <- colnames(coefs)

    result_list <- list()

    for (i in seq_along(outcomes)) {
      for (j in seq_along(variables)) {
        rrr_val <- rrr[i, j]
        ci_l <- ci_lower[i, j]
        ci_u <- ci_upper[i, j]
        p_val <- pvals[i, j]

        rrr_ci <- sprintf(paste0("%.", digits, "f (%.", digits, "f-%.", digits, "f)"),
                         rrr_val, ci_l, ci_u)

        # Bold if significant
        if (p_val < 0.05 && variables[j] != "(Intercept)") {
          rrr_ci <- paste0("<b>", rrr_ci, "</b>")
        }

        result_list[[length(result_list) + 1]] <- data.frame(
          outcome = outcomes[i],
          variable = variables[j],
          RRR_CI = rrr_ci,
          stringsAsFactors = FALSE
        )
      }
    }

    result_df <- dplyr::bind_rows(result_list) %>%
      dplyr::filter(variable != "(Intercept)") %>%
      tidyr::pivot_wider(names_from = outcome, values_from = RRR_CI)

    result_df %>%
      htmlTable::addHtmlTableStyle(align = paste0("l", paste(rep("c", ncol(result_df)-1), collapse = ""))) %>%
      htmlTable::htmlTable(
        rnames = FALSE,
        caption = "Multinomial Logistic Regression: RRR (95% CI)"
      )
  })
}

#' Multinomial Forest Plot
#'
#' Creates a forest plot for multinomial logistic regression results.
#'
#' @param model A multinomial model object.
#' @param title Plot title. Default is "Relative Risk Ratios".
#'
#' @return A ggplot object.
#' @import ggplot2 dplyr
#' @export
#'
#' @examples
#' \dontrun{
#' mod <- multinomf(df, jdc_group ~ age + sex)
#' multinomPlotf(mod)
#' }
multinomPlotf <- function(model, title = "Relative Risk Ratios") {
  suppressWarnings({
    # Get coefficients and standard errors
    coefs <- stats::coef(model)
    se <- summary(model)$standard.errors

    # Handle single outcome level case
    if (is.null(dim(coefs))) {
      coefs <- matrix(coefs, nrow = 1)
      se <- matrix(se, nrow = 1)
      rownames(coefs) <- rownames(se) <- levels(model$model[[1]])[2]
    }

    # Calculate RRR and CI
    rrr <- exp(coefs)
    ci_lower <- exp(coefs - 1.96 * se)
    ci_upper <- exp(coefs + 1.96 * se)

    # Build plot data
    outcomes <- rownames(coefs)
    variables <- colnames(coefs)

    plot_data <- expand.grid(
      outcome = outcomes,
      variable = variables,
      stringsAsFactors = FALSE
    ) %>%
      dplyr::filter(variable != "(Intercept)") %>%
      dplyr::rowwise() %>%
      dplyr::mutate(
        RRR = rrr[outcome, variable],
        ci_lower = ci_lower[outcome, variable],
        ci_upper = ci_upper[outcome, variable]
      ) %>%
      dplyr::ungroup()

    p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = RRR, y = variable,
                                                  xmin = ci_lower, xmax = ci_upper,
                                                  color = outcome)) +
      ggplot2::geom_pointrange(position = ggplot2::position_dodge(width = 0.5), size = 0.7) +
      ggplot2::geom_vline(xintercept = 1, linetype = "dashed", color = "gray50") +
      ggplot2::scale_x_log10() +
      ggplot2::labs(
        title = title,
        x = "Relative Risk Ratio (log scale)",
        y = "Variables",
        color = "Outcome"
      ) +
      ggplot2::theme_minimal() +
      ggplot2::theme(
        panel.grid.minor = ggplot2::element_blank(),
        legend.position = "bottom"
      )

    return(p)
  })
}

# =============================================================================
# MODIFIED POISSON REGRESSION (Prevalence Ratio)
# =============================================================================

#' Modified Poisson Regression for Prevalence Ratio
#'
#' Fits a Poisson regression model with robust (sandwich) standard errors
#' to estimate Prevalence Ratios (PR) directly. Recommended when outcome
#' prevalence > 10% where OR overestimates PR.
#'
#' @param data A data frame containing the variables.
#' @param formula A formula specifying the model.
#' @param ... Additional arguments passed to glm().
#'
#' @return A list containing model, robust results, and PR estimates.
#' @export
#'
#' @references
#' Zou (2004) A Modified Poisson Regression Approach to Prospective Studies
#' with Binary Data. American Journal of Epidemiology.
#'
#' @examples
#' \dontrun{
#' result <- prf(df, msd ~ shift_work + age + sex)
#' prTabf(result)
#' }
prf <- function(data, formula, ...) {
  if (!requireNamespace("sandwich", quietly = TRUE)) {
    stop("Package 'sandwich' is required. Install with: install.packages('sandwich')")
  }
  if (!requireNamespace("lmtest", quietly = TRUE)) {
    stop("Package 'lmtest' is required. Install with: install.packages('lmtest')")
  }

  # Fit Poisson model

  model <- stats::glm(formula, data = data, family = stats::poisson(link = "log"), ...)

  # Calculate robust (sandwich) standard errors
  robust_vcov <- sandwich::vcovHC(model, type = "HC1")
  robust_test <- lmtest::coeftest(model, vcov = robust_vcov)

  # Extract results
  coef_names <- rownames(robust_test)
  estimates <- robust_test[, 1]
  robust_se <- robust_test[, 2]
  z_values <- robust_test[, 3]
  p_values <- robust_test[, 4]

  # Calculate PR and CI
  pr <- exp(estimates)
  ci_lower <- exp(estimates - 1.96 * robust_se)
  ci_upper <- exp(estimates + 1.96 * robust_se)

  # Create result data frame
  result_df <- data.frame(
    term = coef_names,
    estimate = estimates,
    robust_se = robust_se,
    PR = pr,
    lower = ci_lower,
    upper = ci_upper,
    z = z_values,
    p.value = p_values,
    stringsAsFactors = FALSE,
    row.names = NULL
  )

  result <- list(
    model = model,
    robust_vcov = robust_vcov,
    robust_test = robust_test,
    pr_table = result_df
  )

  class(result) <- c("prf_result", class(result))
  return(result)
}

#' Modified Poisson Results Table
#'
#' Creates an HTML table showing Prevalence Ratios (PR) and 95% CI
#' from modified Poisson regression.
#'
#' @param result A result object from `prf()`.
#' @param digits Number of decimal places. Default is 2.
#'
#' @return An htmlTable object.
#' @import dplyr htmlTable
#' @export
#'
#' @examples
#' \dontrun{
#' result <- prf(df, msd ~ shift_work + age + sex)
#' prTabf(result)
#' }
prTabf <- function(result, digits = 2) {
  suppressWarnings({
    df <- result$pr_table %>%
      dplyr::filter(term != "(Intercept)") %>%
      dplyr::mutate(
        PR_CI = sprintf(paste0("%.", digits, "f (%.", digits, "f-%.", digits, "f)"),
                       PR, lower, upper),
        PR_CI = ifelse(p.value < 0.05, paste0("<b>", PR_CI, "</b>"), PR_CI),
        p.value = ifelse(p.value < 0.001, "<0.001", sprintf("%.3f", p.value))
      ) %>%
      dplyr::select(Variables = term, `PR (95% CI)` = PR_CI, `p-value` = p.value)

    df %>%
      htmlTable::addHtmlTableStyle(align = "lcc") %>%
      htmlTable::htmlTable(
        rnames = FALSE,
        caption = "Modified Poisson Regression: Prevalence Ratio (Robust SE)"
      )
  })
}

# =============================================================================
# E-VALUE (Sensitivity Analysis for Unmeasured Confounding)
# =============================================================================

#' E-value Calculator for Unmeasured Confounding
#'
#' Calculates the E-value, which quantifies the minimum strength of association
#' that an unmeasured confounder would need to have with both the exposure and
#' outcome to fully explain away the observed association.
#'
#' @param RR Point estimate (Risk Ratio, Prevalence Ratio, or OR approximating RR).
#' @param ci_lower Lower bound of 95% CI.
#' @param ci_upper Upper bound of 95% CI.
#' @param type Type of estimate: "RR" (default) or "OR".
#'
#' @return A list with E-values for point estimate and CI.
#' @export
#'
#' @references
#' VanderWeele TJ, Ding P. (2017) Sensitivity Analysis in Observational Research:
#' Introducing the E-Value. Annals of Internal Medicine.
#'
#' @examples
#' \dontrun{
#' # For PR = 1.5 (95% CI: 1.2-1.8)
#' evalf(RR = 1.5, ci_lower = 1.2, ci_upper = 1.8)
#' }
evalf <- function(RR, ci_lower = NULL, ci_upper = NULL, type = "RR") {
  # Convert OR to RR approximation if needed (for rare outcomes)
  if (type == "OR" && RR > 1) {
    # Square root transformation for OR -> RR approximation
    RR <- sqrt(RR)
    if (!is.null(ci_lower)) ci_lower <- sqrt(ci_lower)
    if (!is.null(ci_upper)) ci_upper <- sqrt(ci_upper)
    warning("OR converted to approximate RR using square root transformation.")
  }

  # E-value formula: E = RR + sqrt(RR * (RR - 1))
  calc_evalue <- function(rr) {
    if (is.na(rr) || rr < 1) {
      # For protective effects (RR < 1), use reciprocal
      if (!is.na(rr) && rr > 0 && rr < 1) {
        rr <- 1 / rr
      } else {
        return(NA)
      }
    }
    rr + sqrt(rr * (rr - 1))
  }

  e_point <- calc_evalue(RR)

  # E-value for CI (use the bound closer to null)
  e_ci <- NA
  if (!is.null(ci_lower) && !is.null(ci_upper)) {
    if (RR >= 1) {
      # For harmful effect, use lower CI
      if (ci_lower >= 1) {
        e_ci <- calc_evalue(ci_lower)
      } else {
        e_ci <- 1  # CI includes null
      }
    } else {
      # For protective effect, use upper CI
      if (ci_upper <= 1) {
        e_ci <- calc_evalue(1/ci_upper)
      } else {
        e_ci <- 1  # CI includes null
      }
    }
  }

  result <- list(
    RR = RR,
    ci_lower = ci_lower,
    ci_upper = ci_upper,
    e_value = e_point,
    e_value_ci = e_ci
  )

  class(result) <- c("evalf_result", class(result))

  # Print interpretation
  cat("=== E-value Analysis ===\n")
  cat(sprintf("Point Estimate (RR/PR): %.2f\n", RR))
  if (!is.null(ci_lower) && !is.null(ci_upper)) {
    cat(sprintf("95%% CI: %.2f - %.2f\n", ci_lower, ci_upper))
  }
  cat("\n")
  cat(sprintf("E-value (point estimate): %.2f\n", e_point))
  if (!is.na(e_ci)) {
    cat(sprintf("E-value (CI limit): %.2f\n", e_ci))
  }
  cat("\n")
  cat("Interpretation:\n")
  cat(sprintf("  An unmeasured confounder would need to be associated with\n"))
  cat(sprintf("  both exposure and outcome by RR >= %.2f to explain away\n", e_point))
  cat(sprintf("  the observed effect.\n"))
  if (!is.na(e_ci) && e_ci > 1) {
    cat(sprintf("  To move the CI to include the null, RR >= %.2f would be needed.\n", e_ci))
  }

  invisible(result)
}

# =============================================================================
# ADDITIVE INTERACTION (RERI, AP, S)
# =============================================================================

#' Additive Interaction Analysis
#'
#' Calculates measures of additive interaction (biological interaction):
#' RERI (Relative Excess Risk due to Interaction), AP (Attributable Proportion),
#' and S (Synergy Index). These are preferred over multiplicative interaction
#' for public health interpretation.
#'
#' @param data A data frame containing the variables.
#' @param Y Outcome variable name (binary: 0/1).
#' @param X1 First exposure variable name (binary: 0/1).
#' @param X2 Second exposure variable name (binary: 0/1).
#' @param covars Character vector of covariate names. Default is NULL.
#'
#' @return A list with RERI, AP, S estimates and confidence intervals.
#' @export
#'
#' @references
#' Rothman KJ. (1976) The estimation of synergy or antagonism.
#' American Journal of Epidemiology.
#'
#' @examples
#' \dontrun{
#' # Test additive interaction between shift_work and low_support
#' result <- interAdditivef(df, "depression", "shift_work", "low_support",
#'                          covars = c("age", "sex"))
#' }
interAdditivef <- function(data, Y, X1, X2, covars = NULL) {

  # Create joint exposure variable
  data$.X1 <- as.numeric(data[[X1]])
  data$.X2 <- as.numeric(data[[X2]])

  # Create 4 exposure categories
  # 00 = reference, 01 = X2 only, 10 = X1 only, 11 = both
  data$.joint <- factor(
    paste0(data$.X1, data$.X2),
    levels = c("00", "01", "10", "11")
  )

  # Build formula
  if (!is.null(covars) && length(covars) > 0) {
    covar_str <- paste(covars, collapse = " + ")
    formula <- stats::as.formula(paste(Y, "~ .joint +", covar_str))
  } else {
    formula <- stats::as.formula(paste(Y, "~ .joint"))
  }

  # Fit logistic model
  model <- stats::glm(formula, data = data, family = stats::binomial())

  # Extract ORs
  coefs <- stats::coef(model)
  vcov_mat <- stats::vcov(model)

  # Get indices for joint exposure terms
  idx_01 <- which(names(coefs) == ".joint01")
  idx_10 <- which(names(coefs) == ".joint10")
  idx_11 <- which(names(coefs) == ".joint11")

  # ORs
  OR_01 <- exp(coefs[idx_01])  # X2 only
  OR_10 <- exp(coefs[idx_10])  # X1 only
  OR_11 <- exp(coefs[idx_11])  # Both

  # RERI = OR_11 - OR_10 - OR_01 + 1
  RERI <- OR_11 - OR_10 - OR_01 + 1

  # AP = RERI / OR_11
  AP <- RERI / OR_11

  # S = (OR_11 - 1) / ((OR_10 - 1) + (OR_01 - 1))
  S <- (OR_11 - 1) / ((OR_10 - 1) + (OR_01 - 1))

  # Delta method for CI (simplified)
  # Using bootstrap or delta method is complex; provide point estimates
  # For rigorous CI, consider using interactionR package

  # Standard errors via delta method (approximate)
  se_01 <- sqrt(vcov_mat[idx_01, idx_01])
  se_10 <- sqrt(vcov_mat[idx_10, idx_10])
  se_11 <- sqrt(vcov_mat[idx_11, idx_11])

  # Approximate SE for RERI using delta method
  # d(RERI)/d(beta_11) = OR_11, d(RERI)/d(beta_10) = -OR_10, etc.
  grad_reri <- c(
    -OR_01,  # d/d(beta_01)
    -OR_10,  # d/d(beta_10)
    OR_11    # d/d(beta_11)
  )
  vcov_sub <- vcov_mat[c(idx_01, idx_10, idx_11), c(idx_01, idx_10, idx_11)]
  var_reri <- t(grad_reri) %*% vcov_sub %*% grad_reri
  se_reri <- sqrt(as.numeric(var_reri))

  RERI_lower <- RERI - 1.96 * se_reri
  RERI_upper <- RERI + 1.96 * se_reri

  # AP CI (approximate)
  AP_lower <- AP - 1.96 * (se_reri / OR_11)
  AP_upper <- AP + 1.96 * (se_reri / OR_11)

  # Test for RERI = 0
  z_reri <- RERI / se_reri
  p_reri <- 2 * (1 - stats::pnorm(abs(z_reri)))

  result <- list(
    OR_X1_only = OR_10,
    OR_X2_only = OR_01,
    OR_both = OR_11,
    RERI = RERI,
    RERI_lower = RERI_lower,
    RERI_upper = RERI_upper,
    RERI_p = p_reri,
    AP = AP,
    AP_lower = AP_lower,
    AP_upper = AP_upper,
    S = S,
    model = model,
    exposure_vars = c(X1, X2)
  )

  class(result) <- c("interAdditive_result", class(result))

  # Print results
  cat("=== Additive Interaction Analysis ===\n\n")
  cat("Exposure variables:\n")
  cat(sprintf("  X1: %s\n", X1))
  cat(sprintf("  X2: %s\n", X2))
  cat("\n")
  cat("Odds Ratios (reference: neither exposure):\n")
  cat(sprintf("  OR (X1 only): %.2f\n", OR_10))
  cat(sprintf("  OR (X2 only): %.2f\n", OR_01))
  cat(sprintf("  OR (both):    %.2f\n", OR_11))
  cat("\n")
  cat("Additive Interaction Measures:\n")
  cat(sprintf("  RERI: %.2f (95%% CI: %.2f to %.2f), p = %.4f\n",
              RERI, RERI_lower, RERI_upper, p_reri))
  cat(sprintf("  AP:   %.2f (95%% CI: %.2f to %.2f)\n",
              AP, AP_lower, AP_upper))
  cat(sprintf("  S:    %.2f\n", S))
  cat("\n")
  cat("Interpretation:\n")
  cat("  RERI > 0: Positive additive interaction (synergy)\n")
  cat("  RERI = 0: No additive interaction\n")
  cat("  RERI < 0: Negative additive interaction (antagonism)\n")
  cat("  AP: Proportion of disease among doubly exposed attributable to interaction\n")
  cat("  S > 1: Synergy, S = 1: No interaction, S < 1: Antagonism\n")

  invisible(result)
}

#' Additive Interaction Results Table
#'
#' Creates an HTML table summarizing additive interaction results.
#'
#' @param result A result object from `interAdditivef()`.
#' @param digits Number of decimal places. Default is 2.
#'
#' @return An htmlTable object.
#' @import htmlTable
#' @export
interAdditiveTabf <- function(result, digits = 2) {
  summary_df <- data.frame(
    Measure = c("OR (X1 only)", "OR (X2 only)", "OR (both)", "RERI", "AP", "S"),
    Estimate = c(
      sprintf(paste0("%.", digits, "f"), result$OR_X1_only),
      sprintf(paste0("%.", digits, "f"), result$OR_X2_only),
      sprintf(paste0("%.", digits, "f"), result$OR_both),
      sprintf(paste0("%.", digits, "f"), result$RERI),
      sprintf(paste0("%.", digits, "f"), result$AP),
      sprintf(paste0("%.", digits, "f"), result$S)
    ),
    `95% CI` = c(
      "-", "-", "-",
      sprintf("%.2f to %.2f", result$RERI_lower, result$RERI_upper),
      sprintf("%.2f to %.2f", result$AP_lower, result$AP_upper),
      "-"
    ),
    `p-value` = c(
      "-", "-", "-",
      ifelse(result$RERI_p < 0.001, "<0.001", sprintf("%.3f", result$RERI_p)),
      "-", "-"
    ),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  summary_df %>%
    htmlTable::addHtmlTableStyle(align = "lccc") %>%
    htmlTable::htmlTable(
      rnames = FALSE,
      caption = sprintf("Additive Interaction: %s x %s",
                       result$exposure_vars[1], result$exposure_vars[2])
    )
}
