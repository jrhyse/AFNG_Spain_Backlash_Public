if (!file.exists("AFNG_Spain_Backlash.Rproj")) {
  stop("Start R in the AFNG_Spain_Backlash project directory.", call. = FALSE)
}

run_spain_analysis <- function() {
  for (script in c("00_setup.R", "01_data_preparation.R", "02_regression_models.R",
                   "03_robustness_checks.R", "04_extended_analysis.R",
                   "04_replication_results.R", "05_visualisation.R", "06_export.R")) {
    sys.source(file.path("R", script), envir = environment())
  }
  invisible(output_dir)
}

run_spain_analysis()
