attribute_text <- function(values, attribute) {
  labels <- attr(values, attribute)
  if (is.null(labels)) return("")
  if (is.null(names(labels))) return(paste(labels, collapse = " | "))
  paste(paste(names(labels), labels, sep = "="), collapse = " | ")
}

dictionary <- data.frame(
  variable = names(raw),
  label = vapply(raw, attribute_text, character(1), attribute = "label"),
  value_labels = vapply(raw, attribute_text, character(1), attribute = "labels"),
  row.names = NULL
)
tables$g4_dictionary <- dplyr::filter(
  dictionary, grepl("bl4_et|fac4_et|ext_tac", variable, ignore.case = TRUE) |
    grepl("extraordinary tactics|political violence|overthrown|hatred in politics",
          label, ignore.case = TRUE)
)
tables$g5c_participation_dictionary <- dplyr::filter(
  dictionary, grepl("^q0?8", variable, ignore.case = TRUE) |
    grepl("voted|election|gewählt|Wahl|votado|elecci", label, ignore.case = TRUE)
)
tables$check_status <- data.frame(
  check = c("G4", "G5c"),
  status = c("Item analysis pending metadata confirmation",
             "Metadata discovery only. Participation, eligibility and coding pending.")
)

if (isTRUE(et_confirmed)) {
  if (!is.character(et_items) || length(et_items) != 5L || anyNA(et_items) ||
      anyDuplicated(et_items)) {
    stop("Set five distinct, verified extraordinary-tactics fields in et_items.")
  }
  require_fields(d_es_model, et_items)
  et_long <- d_es_model[c(et_items, outcomes, "gew")]
  et_long[et_items] <- lapply(et_long[et_items], function(values) valid_codes(num(values), 1:5))
  et_long <- et_long |>
    tidyr::pivot_longer(dplyr::all_of(et_items), names_to = "item", values_to = "response") |>
    dplyr::filter(!is.na(response)) |>
    dplyr::mutate(high_agreement = as.integer(response >= 4))

  tables$g4_prevalence <- et_long |>
    dplyr::group_by(item) |>
    dplyr::summarise(n = dplyr::n(), mean = stats::weighted.mean(response, gew),
                     pct_agree = 100 * stats::weighted.mean(high_agreement, gew),
                     .groups = "drop")
  tables$g4_party_means <- et_long |>
    dplyr::group_by(item, high_agreement) |>
    dplyr::summarise(n = dplyr::n(), dplyr::across(dplyr::all_of(outcomes),
                       ~ stats::weighted.mean(.x, gew)), .groups = "drop")
  tables$g4_adjusted <- dplyr::bind_rows(lapply(et_items, function(item) {
    data <- d_es_model
    data$et_high <- as.integer(valid_codes(num(data[[item]]), 1:5) >= 4)
    data <- data[!is.na(data$et_high), , drop = FALSE]
    dplyr::bind_rows(lapply(outcomes, function(outcome) {
      if (length(unique(data$et_high)) < 2L || length(unique(data$gender)) < 2L) {
        return(data.frame(outcome = outcome, item = item, n = nrow(data),
                          status = "Insufficient item or gender variation", p.value = NA_real_))
      }
      terms <- c(demo, lr, setdiff(bb, "fac4_et_hi"), "et_high")
      fit <- fit_weighted(outcome, terms, data)
      dplyr::filter(tidy_ci(fit), term == "et_high") |>
        dplyr::mutate(outcome = outcome, item = item, n = stats::nobs(fit),
                      status = ifelse(is.na(estimate), "Aliased", "Estimated"), .before = 1)
    }))
  })) |>
    dplyr::mutate(p_holm = stats::p.adjust(p.value, method = "holm", n = 15L))
  tables$check_status$status[1] <- "Item analysis run with configured 1–5 coding"
}

all_party_models <- fit_grid(all_parties, full_specs, d_es_model)
tables$g5a_results <- collect_models(all_party_models, tidy_ci)
tables$g5a_m3 <- tables$g5a_results |>
  dplyr::filter(model == "M3", term %in% bb) |>
  dplyr::select(term, outcome, estimate) |>
  tidyr::pivot_wider(names_from = outcome, values_from = estimate)

rejection_cases <- complete_case(c(all_parties, specifications$M3))
d_rejection <- d_es[rejection_cases, , drop = FALSE]
max_propensity <- do.call(pmax, unname(as.list(d_rejection[all_parties])))
d_rejection$reject_all <- as.integer(max_propensity == 0)
d_rejection$no_strong_affinity <- as.integer(max_propensity <= 3)
rejection_outcomes <- c("reject_all", "no_strong_affinity")
tables$g5b_prevalence <- dplyr::bind_rows(lapply(rejection_outcomes, function(outcome) {
  data.frame(outcome = outcome, n = nrow(d_rejection), events = sum(d_rejection[[outcome]]),
             weighted_pct = 100 * stats::weighted.mean(d_rejection[[outcome]], d_rejection$gew))
}))
varying <- rejection_outcomes[vapply(d_rejection[rejection_outcomes], function(values) {
  length(unique(values)) == 2L
}, logical(1))]
tables$g5b_prevalence$model_status <- ifelse(
  rejection_outcomes %in% varying, "Estimated", "Outcome has no variation"
)
rejection_models <- fit_grid(varying, full_specs, d_rejection, function(outcome, terms, data) {
  stats::glm(stats::reformulate(terms, response = outcome, env = baseenv()),
             data = data, weights = gew, family = stats::quasibinomial(),
             na.action = stats::na.fail)
})
if (length(varying)) {
  tables$g5b_odds_ratios <- collect_models(rejection_models, function(fit) {
    if (!fit$converged || fit$boundary) warning("Review G5b for sparse cells or separation.")
    broom::tidy(fit) |>
      dplyr::mutate(
        critical = stats::qt(0.975, df = stats::df.residual(fit)),
        odds_ratio = exp(estimate),
        conf.low = exp(estimate - critical * std.error),
        conf.high = exp(estimate + critical * std.error),
        converged = fit$converged, boundary = fit$boundary
      ) |>
      dplyr::select(-critical)
  })
}

weighted_available <- function(values, weights) {
  keep <- !is.na(values) & is.finite(weights) & weights > 0
  if (!any(keep)) return(NA_real_)
  stats::weighted.mean(values[keep], weights[keep])
}
tables$g7_selection <- d_es |>
  dplyr::mutate(included = included) |>
  dplyr::group_by(included) |>
  dplyr::summarise(n = dplyr::n(), n_valid_weight = sum(is.finite(gew) & gew > 0),
                   weighted_n = sum(gew[is.finite(gew) & gew > 0]),
                   mean_age = weighted_available(q01, gew),
                   pct_gender_2 = 100 * weighted_available(gender == "2", gew),
                   mean_education = weighted_available(education, gew),
                   mean_lr = weighted_available(left_right, gew),
                   dplyr::across(dplyr::all_of(bb), ~ 100 * weighted_available(.x, gew),
                                 .names = "pct_{.col}"), .groups = "drop")
audited_fields <- unique(c(required_vars, all_parties))
tables$g7_missingness <- data.frame(
  field = audited_fields,
  missing_n = vapply(d_es[audited_fields], function(values) sum(is.na(values)), integer(1))
)
tables$g7_missingness$missing_pct <- 100 * tables$g7_missingness$missing_n / nrow(d_es)
tables$g7_index_audit <- data.frame(
  n_spain_young = nrow(d_es), incomplete_party_fields = sum(!complete_parties),
  all_8_zero = sum(complete_parties & denominator == 0),
  invalid_weight = sum(!valid_weight), n_common = sum(included)
)
tables$g7_party_sample <- dplyr::bind_rows(lapply(outcomes, function(outcome) {
  available <- complete_case(c(outcome, specifications$M3))
  fit <- fit_weighted(outcome, specifications$M3, d_es[available, , drop = FALSE])
  common <- dplyr::filter(ols_results, .data$outcome == .env$outcome, model == "M3")
  dplyr::filter(tidy_ci(fit), term %in% bb) |>
    dplyr::left_join(dplyr::select(common, term, common_estimate = estimate), by = "term") |>
    dplyr::mutate(outcome = outcome, available_n = sum(available), common_n = sum(included),
                  delta_estimate = estimate - common_estimate, .before = 1)
}))
