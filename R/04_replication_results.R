ratings <- as.matrix(d_es_model[all_parties])
ranks <- t(apply(ratings, 1, function(rating) rank(-rating, ties.method = "average")))
top <- ratings == apply(ratings, 1, max)
first_place <- top / rowSums(top)
rank_data <- d_es_model[c(specifications$M3, "gew")]
rank_data[outcomes] <- as.data.frame(ranks[, outcomes, drop = FALSE])
rank_models <- fit_grid(outcomes, specifications, rank_data)
tables$party_rank_hc3 <- collect_models(rank_models, tidy_hc3)
tables$party_rank_fit <- collect_models(rank_models, broom::glance)
tables$party_descriptives <- data.frame(
  party = all_parties,
  n = nrow(d_es_model),
  rating_mean = unname(vapply(d_es_model[all_parties], stats::weighted.mean, numeric(1),
                             w = d_es_model$gew)),
  mean_rank = unname(apply(ranks, 2, stats::weighted.mean, w = d_es_model$gew)),
  first_place_pct = 100 * unname(apply(first_place, 2, stats::weighted.mean, w = d_es_model$gew))
)

psoe_fit <- ols_models$PSOE$M3
joint_terms <- bb[1:2]
joint_estimate <- sum(stats::coef(psoe_fit)[joint_terms])
joint_se <- sqrt(sum(vcov_hc3(psoe_fit)[joint_terms, joint_terms, drop = FALSE]))
joint_df <- stats::df.residual(psoe_fit)
critical <- stats::qt(0.975, df = joint_df)
tables$psoe_joint_contrast <- data.frame(
  contrast = "High on political deprivation and retrograde aspirations versus low on both",
  n = stats::nobs(psoe_fit), estimate = joint_estimate, std.error = joint_se,
  p.value = 2 * stats::pt(-abs(joint_estimate / joint_se), df = joint_df),
  conf.low = joint_estimate - critical * joint_se,
  conf.high = joint_estimate + critical * joint_se
)

category_weights <- tables$g1_distribution$weighted_n
null_log_likelihood <- sum(category_weights * log(category_weights / sum(category_weights)))
tables$galtan_model_fit <- dplyr::mutate(
  mnl_fit, null_log_likelihood = null_log_likelihood,
  mcfadden_pseudo_r_squared = 1 - logLik / null_log_likelihood
)
galtan_fit <- mnl_models$M3
tables$galtan_probabilities <- dplyr::bind_rows(lapply(bb, function(term) {
  average <- function(level) {
    scenario <- d_es_model
    scenario[[term]] <- level
    probabilities <- stats::predict(galtan_fit, newdata = scenario, type = "probs")
    100 * apply(probabilities, 2, stats::weighted.mean, w = scenario$gew)
  }
  low <- average(0L)
  high <- average(1L)
  data.frame(term = term, category = names(low), low_pct = unname(low),
             high_pct = unname(high), difference_pp = unname(high - low))
}))
