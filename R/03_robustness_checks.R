tables$g1_backlash <- mnl_results |>
  dplyr::filter(model %in% names(full_specs), term %in% bb) |>
  dplyr::mutate(rrr = exp(estimate), rrr_low = exp(conf.low), rrr_high = exp(conf.high))
tables$g1_distribution <- d_es_model |>
  dplyr::group_by(typ_galtan) |>
  dplyr::summarise(n = dplyr::n(), weighted_n = sum(gew), .groups = "drop") |>
  dplyr::mutate(pct = 100 * n / sum(n), weighted_pct = 100 * weighted_n / sum(weighted_n))

model_pairs <- list(M0_M1 = c("M0", "M1"), M0_M2 = c("M0", "M2"),
                    M0_M3 = c("M0", "M3"), M1_M3 = c("M1", "M3"),
                    M2_M3 = c("M2", "M3"))
tables$g1_comparison <- dplyr::bind_rows(lapply(model_pairs, function(pair) {
  reduced <- stats::logLik(mnl_models[[pair[[1]]]])
  full <- stats::logLik(mnl_models[[pair[[2]]]])
  lr_statistic <- 2 * as.numeric(full - reduced)
  df_delta <- attr(full, "df") - attr(reduced, "df")
  data.frame(reduced = pair[[1]], full = pair[[2]], statistic = lr_statistic,
             df = df_delta, p_nominal = if (lr_statistic >= 0) {
               stats::pchisq(lr_statistic, df = df_delta, lower.tail = FALSE)
             } else NA_real_)
}))

d_contrast <- dplyr::mutate(d_es_model, Vox_minus_PP = Vox - PP,
                            Vox_minus_PSOE = Vox - PSOE, PP_minus_PSOE = PP - PSOE)
contrast_names <- c("Vox_minus_PP", "Vox_minus_PSOE", "PP_minus_PSOE")
contrast_models <- fit_grid(contrast_names, full_specs, d_contrast)
tables$g2_results <- collect_models(contrast_models, tidy_ci, outer = "contrast")
tables$g2_backlash <- backlash_holm(tables$g2_results)

d_nonlinear <- d_es_model |>
  dplyr::mutate(lr_c = left_right - stats::weighted.mean(left_right, gew),
                lr_sq = lr_c^2, lr_factor = factor(left_right))
nonlinear_specs <- list(Linear = specifications$M3, Quadratic = c(demo, "lr_c", "lr_sq", bb),
                        Categorical = c(demo, "lr_factor", bb))
nonlinear_models <- fit_grid(outcomes, nonlinear_specs, d_nonlinear)
tables$g3_fit <- collect_models(nonlinear_models, broom::glance, inner = "specification")
tables$g3_results <- collect_models(nonlinear_models, tidy_ci, inner = "specification")
tables$g3_backlash <- dplyr::filter(tables$g3_results, term %in% bb)
tables$g3_lr_means <- d_es_model |>
  dplyr::group_by(left_right) |>
  dplyr::summarise(n = dplyr::n(), dplyr::across(dplyr::all_of(outcomes),
                       ~ stats::weighted.mean(.x, gew)), .groups = "drop")

vcov_hc3 <- function(fit) {
  estimable <- names(stats::coef(fit))[!is.na(stats::coef(fit))]
  design <- stats::model.matrix(fit)[, estimable, drop = FALSE]
  weights <- stats::weights(fit)
  leverage <- stats::hatvalues(fit)
  if (any(1 - leverage <= sqrt(.Machine$double.eps))) {
    warning("HC3 unavailable for a fit with leverage effectively equal to one.")
    return(matrix(NA_real_, length(estimable), length(estimable),
                  dimnames = list(estimable, estimable)))
  }
  inverse <- summary(fit)$cov.unscaled[estimable, estimable, drop = FALSE]
  score <- weights * stats::residuals(fit) / (1 - leverage)
  inverse %*% crossprod(design * score) %*% inverse
}

tidy_hc3 <- function(fit) {
  terms <- broom::tidy(fit)
  standard_errors <- sqrt(diag(vcov_hc3(fit)))
  degrees <- stats::df.residual(fit)
  critical <- stats::qt(0.975, df = degrees)
  dplyr::mutate(terms, std.error = unname(standard_errors[term]),
                statistic = estimate / std.error,
                p.value = 2 * stats::pt(abs(statistic), df = degrees, lower.tail = FALSE),
                conf.low = estimate - critical * std.error,
                conf.high = estimate + critical * std.error)
}

tables$g6_ols <- collect_models(ols_models, tidy_hc3)
tables$g6_contrasts <- collect_models(contrast_models, tidy_hc3, outer = "contrast")
tables$g6_contrast_backlash <- backlash_holm(tables$g6_contrasts)
tables$g6_nonlinear <- collect_models(nonlinear_models, tidy_hc3, inner = "specification")
tables$g6_comparison <- ols_results |>
  dplyr::select(outcome, model, term, estimate, se_original = std.error, p_original = p.value) |>
  dplyr::left_join(
    dplyr::select(tables$g6_ols, outcome, model, term, se_hc3 = std.error, p_hc3 = p.value),
    by = c("outcome", "model", "term")
  ) |>
  dplyr::mutate(se_ratio = se_hc3 / se_original,
                significance_changed = (p_original < 0.05) != (p_hc3 < 0.05))
