party_colours <- c(PSOE = "#E30613", PP = "#0056A6", Vox = "#63BE21")
lr_plot_data <- tidyr::pivot_longer(tables$g3_lr_means, dplyr::all_of(outcomes),
                                    names_to = "party", values_to = "propensity")
lr_plot <- ggplot2::ggplot(lr_plot_data, ggplot2::aes(left_right, propensity, colour = party)) +
  ggplot2::geom_line() +
  ggplot2::geom_point() +
  ggplot2::scale_colour_manual(values = party_colours) +
  ggplot2::scale_x_continuous(breaks = 0:10) +
  ggplot2::scale_y_continuous(limits = c(0, 10)) +
  ggplot2::labs(x = "Left–right self-placement", y = "Weighted mean voting propensity",
                colour = "Party", caption = paste("Common sample, N =", nrow(d_es_model))) +
  ggplot2::theme_minimal()

dimension_labels <- c("Political deprivation", "Retrograde aspirations",
                      "Regressive values", "Extraordinary tactics")
coefficient_plot_data <- tables$g6_ols |>
  dplyr::filter(model %in% names(full_specs), term %in% bb, is.finite(conf.low),
                is.finite(conf.high)) |>
  dplyr::mutate(dimension = factor(term, levels = rev(bb), labels = rev(dimension_labels)),
                nominal_p_below_05 = p.value < 0.05)
coefficient_plot <- ggplot2::ggplot(
  coefficient_plot_data, ggplot2::aes(estimate, dimension, colour = outcome)
) +
  ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey55") +
  ggplot2::geom_errorbar(ggplot2::aes(xmin = conf.low, xmax = conf.high),
                         orientation = "y", width = 0.18,
                         position = ggplot2::position_dodge(width = 0.65)) +
  ggplot2::geom_point(ggplot2::aes(shape = nominal_p_below_05),
                       position = ggplot2::position_dodge(width = 0.65)) +
  ggplot2::facet_wrap(~model) +
  ggplot2::scale_colour_manual(values = party_colours) +
  ggplot2::scale_shape_manual(values = c(`FALSE` = 1, `TRUE` = 16), guide = "none") +
  ggplot2::labs(x = "Change in voting propensity (0–10 points)", y = NULL, colour = "Party",
                caption = "95% HC3 intervals. Filled markers denote nominal p < .05.") +
  ggplot2::theme_minimal()
