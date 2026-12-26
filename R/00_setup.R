packages <- c("haven", "dplyr", "tidyr", "broom", "nnet", "ggplot2", "writexl")
missing_packages <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) {
  stop("Install required R packages: ", paste(missing_packages, collapse = ", "),
       call. = FALSE)
}

input_path <- file.path("inputs", "restricted",
                        "Allianz 25 Gesamt Datensatz 0815_analysis_postcode_enriched.sav")
left_right_field <- NULL
et_items <- NULL
et_confirmed <- FALSE
save_model_objects <- FALSE
if (file.exists("config.local.R")) sys.source("config.local.R", envir = environment())

outcomes <- c("PSOE", "PP", "Vox")
demo <- c("q01", "gender", "education")
lr <- "left_right"
bb <- c("fac1_pd_hi", "fac2_ra_hi", "fac3_rv_hi", "fac4_et_hi")
specifications <- list(M0 = demo, M1 = c(demo, lr), M2 = c(demo, bb),
                       M3 = c(demo, lr, bb))
full_specs <- specifications[c("M2", "M3")]
galtan_scores <- c(PSOE = 2.94, PP = 7.00, Vox = 9.50, Sumar = 1.20,
                   ERC = 2.57, Junts = 5.93, EAJPNV = 6.20, Podemos = 1.44)
all_parties <- names(galtan_scores)
party_fields <- setNames(paste0("q30es_r", seq_along(all_parties)), all_parties)

num <- function(values) {
  if (!is.numeric(values)) stop("Expected a numeric survey field.", call. = FALSE)
  as.numeric(haven::zap_labels(haven::zap_missing(values)))
}

valid_codes <- function(values, codes) {
  values[!values %in% codes] <- NA_real_
  values
}

require_fields <- function(data, fields) {
  absent <- setdiff(fields, names(data))
  if (length(absent)) stop("Input is missing fields: ", paste(absent, collapse = ", "),
                           call. = FALSE)
}

fit_weighted <- function(outcome, terms, data) {
  stats::lm(stats::reformulate(terms, response = outcome, env = baseenv()), data = data,
            weights = gew, na.action = stats::na.fail)
}

fit_grid <- function(outcomes, specs, data, fitter = fit_weighted) {
  setNames(lapply(outcomes, function(outcome) {
    lapply(specs, function(terms) fitter(outcome, terms, data))
  }), outcomes)
}

collect_models <- function(models, summarise_fit, outer = "outcome", inner = "model") {
  dplyr::bind_rows(lapply(models, function(fits) {
    dplyr::bind_rows(lapply(fits, summarise_fit), .id = inner)
  }), .id = outer)
}

tidy_ci <- function(fit) broom::tidy(fit, conf.int = TRUE)

backlash_holm <- function(results) {
  dplyr::ungroup(dplyr::mutate(
    dplyr::group_by(dplyr::filter(results, term %in% bb), model),
    p_holm = stats::p.adjust(p.value, method = "holm")
  ))
}

tables <- list()
