output_dir <- tempfile(paste0("run-", format(Sys.time(), "%Y%m%d-%H%M%S"), "-"),
                       tmpdir = "outputs")
figure_dir <- file.path("figures", basename(output_dir))
dir.create(output_dir, recursive = TRUE)
dir.create(figure_dir, recursive = TRUE)

for (table_name in names(tables)) {
  utils::write.csv(tables[[table_name]], file.path(output_dir, paste0(table_name, ".csv")),
                   row.names = FALSE, na = "")
}
writexl::write_xlsx(tables, file.path(output_dir, "spain_backlash.xlsx"))
if (isTRUE(save_model_objects)) {
  private_dir <- file.path(output_dir, "restricted")
  dir.create(private_dir)
  saveRDS(list(ols = ols_models, multinomial = mnl_models, contrasts = contrast_models,
               nonlinear = nonlinear_models, all_parties = all_party_models,
               party_rejection = rejection_models),
          file.path(private_dir, "fitted_models.rds"))
}
writeLines(capture.output(utils::sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
ggplot2::ggsave(file.path(figure_dir, "left_right_party_means.png"), lr_plot,
                width = 7, height = 4, dpi = 300)
if (nrow(coefficient_plot_data)) {
  ggplot2::ggsave(file.path(figure_dir, "backlash_coefficients_hc3.png"), coefficient_plot,
                  width = 9, height = 4.5, dpi = 300)
}
writeLines("All exports completed.", file.path(output_dir, "complete.txt"))
message("Spain analysis exported to ", output_dir, " and ", figure_dir, ".")
