if (length(unique(d_es_model$gender)) < 2L) {
  stop("Both configured gender categories must be present in the common sample.")
}
if (any(table(d_es_model$typ_galtan) == 0L)) {
  stop("GAL, Centre and TAN must all be present for the reference multinomial fits.")
}

ols_models <- fit_grid(outcomes, specifications, d_es_model)
ols_results <- collect_models(ols_models, tidy_ci)
ols_fit <- collect_models(ols_models, broom::glance)
tables$ols_results <- ols_results
tables$ols_fit <- ols_fit
tables$ols_nested <- collect_models(ols_models, function(fit) {
  data.frame(r_squared = summary(fit)$r.squared, n = stats::nobs(fit))
}) |>
  dplyr::group_by(outcome) |>
  dplyr::summarise(
    delta_backlash = r_squared[model == "M3"] - r_squared[model == "M1"],
    delta_left_right = r_squared[model == "M3"] - r_squared[model == "M2"],
    .groups = "drop"
  )

mnl_models <- lapply(specifications, function(terms) {
  nnet::multinom(stats::reformulate(terms, response = "typ_galtan", env = baseenv()),
                 data = d_es_model, weights = gew, na.action = stats::na.fail,
                 trace = FALSE, maxit = 1000, Hess = TRUE, model = TRUE)
})
mnl_results <- dplyr::bind_rows(lapply(mnl_models, tidy_ci), .id = "model")
mnl_fit <- dplyr::bind_rows(lapply(mnl_models, function(fit) {
  data.frame(n = nrow(d_es_model), weighted_n = sum(d_es_model$gew),
             logLik = as.numeric(stats::logLik(fit)), df = fit$edf,
             AIC = stats::AIC(fit), convergence = fit$convergence)
}), .id = "model")
if (any(mnl_fit$convergence != 0L)) warning("At least one multinomial fit did not converge.")
tables$mnl_results <- mnl_results
tables$mnl_fit <- mnl_fit
