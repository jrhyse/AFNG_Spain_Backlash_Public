if (!file.exists(input_path)) {
  stop("Restricted survey input required. See inputs/restricted/README.md.",
       call. = FALSE)
}
raw <- haven::read_sav(input_path)
if (is.null(left_right_field)) {
  candidates <- names(raw)[tolower(names(raw)) == "q27_r1"]
  if (length(candidates) != 1L) {
    stop("Set left_right_field in config.local.R after checking the left–right item in the codebook.",
         call. = FALSE)
  }
  left_right_field <- candidates[[1]]
}
require_fields(raw, c("qcountry", "filter_young", "gew", "q01", "qsex_natrep",
                      "qeducation", bb, left_right_field, unname(party_fields)))

country <- num(raw$qcountry)
spain <- !is.na(country) & country == 2
young <- spain & num(raw$filter_young) %in% 1
d_es <- raw[young, , drop = FALSE]
d_es$gew <- num(d_es$gew)
d_es$q01 <- num(d_es$q01)
d_es$gender <- factor(valid_codes(num(d_es$qsex_natrep), 1:2), levels = 1:2)
d_es$education <- valid_codes(num(d_es$qeducation), 1:3)
d_es$left_right <- valid_codes(num(d_es[[left_right_field]]), 0:10)
d_es[bb] <- lapply(d_es[bb], function(values) valid_codes(num(values), 0:1))
d_es[all_parties] <- lapply(d_es[unname(party_fields)], function(values) {
  valid_codes(num(values), 0:10)
})

propensities <- as.matrix(d_es[all_parties])
complete_parties <- stats::complete.cases(propensities)
denominator <- rowSums(propensities)
has_index <- complete_parties & denominator > 0
d_es$galtan_index <- NA_real_
d_es$galtan_index[which(has_index)] <-
  as.vector(propensities[which(has_index), , drop = FALSE] %*% galtan_scores) /
  denominator[which(has_index)]
d_es$typ_galtan <- factor(
  cut(d_es$galtan_index, breaks = c(-Inf, 3, 6, Inf),
      labels = c("GAL", "Centre", "TAN"), right = TRUE),
  levels = c("Centre", "GAL", "TAN")
)

required_vars <- unique(c(outcomes, "typ_galtan", specifications$M3, "gew"))
valid_weight <- is.finite(d_es$gew) & d_es$gew > 0
complete_case <- function(fields) {
  valid_weight & stats::complete.cases(d_es[unique(fields)])
}
included <- complete_case(required_vars)
d_es_model <- d_es[included, , drop = FALSE]
if (!nrow(d_es_model)) stop("The Spain complete-case sample is empty.", call. = FALSE)
if (nrow(d_es_model) != 1435L) {
  warning("Current common sample is N = ", nrow(d_es_model),
          ". The conversation reference is N = 1435. Check input version and recodes.")
}

flow_counts <- c(nrow(raw), sum(spain), sum(young), sum(valid_weight),
                 sum(valid_weight & !is.na(d_es$gender)),
                 sum(valid_weight & stats::complete.cases(d_es[demo[c(2, 3)]])),
                 sum(included))
tables$sample_flow <- data.frame(
  stage = c("Input", "Spain", "Youth filter", "Positive finite weight",
            "Gender codes 1 or 2", "Education codes 1 to 3", "Common complete cases"),
  remaining = flow_counts, excluded = c(NA_integer_, -diff(flow_counts))
)
tables$run_inputs <- data.frame(
  file = basename(input_path), fingerprint_md5 = unname(tools::md5sum(input_path)),
  left_right_field = left_right_field, common_n = nrow(d_es_model)
)
