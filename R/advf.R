# Global variables to avoid R CMD check NOTEs
utils::globalVariables(c(
 "term", "estimate", "std.error", "p.value", "conf.low", "conf.high",
 "Effect", "Estimate", "CI_lower", "CI_upper", "pval", "Proportion",
 "lhs", "op", "rhs", "est", "se", "pvalue", "ci.lower", "ci.upper",
 "y.level", "RRR", ".", "outcome", "variable", "value", "RRR_CI",
 "Path", "SE", "CI"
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
