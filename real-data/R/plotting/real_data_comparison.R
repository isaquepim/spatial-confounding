# Plotting functions used for the three published figures.

spconf_figure_methods <- function() {
  data.frame(
    method_id = c("ns_areal", "ns_point", "bym", "sp_gam", "spde", "moran_ef",
                  "hh", "bsf", "spock", "rsr_gam",
                  "spatial_plus_areal", "spatial_plus_point", "gsem", "dsr", "spectral_ecar"),
    label = c("NS", "NS", "BYM", "Spatial GAM", "SPDE", "MEF", "HH", "BSF",
              "SPOCK", "RSR (GAM)", "Spatial+", "Spatial+",
              "gSEM", "DSR", "eCAR"),
    order = seq_len(15L),
    group = c(rep("Baseline", 2), rep("Spatial dependence", 3),
              rep("Filtering / restriction", 5), rep("Residualization", 4), "Spectral adjustment"),
    stringsAsFactors = FALSE
  )
}

spconf_spectral_display_points <- function(path) {
  out <- list()
  cells <- split(path, interaction(path$dataset_id, path$term, drop = TRUE))
  for (cell in cells) {
    cell <- cell[order(cell$frequency_fraction), , drop = FALSE]
    fractions <- c(0.25, 0.50, 0.75)
    # Retain the old low/medium/high indices: 250, 500, 750 for a 1000-row path.
    indices <- pmax(1L, as.integer(round(fractions * nrow(cell))))
    sampled <- cell[indices, , drop = FALSE]
    sampled$display_label <- c("eCAR: low", "eCAR: medium", "eCAR: high")
    sampled$variant_order <- seq_len(3)
    sampled$display_frequency_requested <- fractions
    out[[length(out) + 1L]] <- sampled
  }
  dplyr::bind_rows(out)
}

spconf_figure_panel_title <- function(dataset, term) {
  names <- c(scotland = "Scotland: lip cancer", slovenia = "Slovenia: stomach cancer",
             pennsylvania = "Pennsylvania: lung cancer", dowry = "Uttar Pradesh: dowry deaths",
             forestry = "Forestry", gambia = "The Gambia")
  exposures <- c(age = "Tree age", tmin_may_yl0 = "May temperature",
                 green = "Greenness", netuse = "Mosquito-net use")
  if (term == "X") unname(names[dataset]) else paste0(names[dataset], ": ", exposures[term])
}

spconf_plot_forest_panel <- function(data, dataset, term, legend = TRUE) {
  data <- data[data$dataset_id == dataset & data$term == term, , drop = FALSE]
  data$display_label <- factor(data$display_label, levels = rev(unique(data$display_label)))
  failed <- data[data$status == "failed", , drop = FALSE]
  usable <- data[data$status %in% c("ok", "warning"), , drop = FALSE]
  colors <- c(Baseline = "#59697b", `Spatial dependence` = "#2f66ac",
              `Filtering / restriction` = "#8055a5", Residualization = "#c9661a",
              `Spectral adjustment` = "#998220")
  # DSR and MEF have distinct colors, matching the revised manuscript template.
  usable$colour <- unname(colors[usable$group])
  usable$colour[usable$method_id == "dsr"] <- "#108594"
  usable$colour[usable$method_id == "moran_ef"] <- "#31856d"
  range <- range(c(0, usable$lower, usable$upper), finite = TRUE)
  failed$display_x <- rep(mean(range), nrow(failed))
  p <- ggplot2::ggplot(usable, ggplot2::aes(y = display_label, x = estimate)) +
    ggplot2::geom_vline(xintercept = 0, colour = "#9da6b2", linewidth = 0.4) +
    ggplot2::geom_segment(ggplot2::aes(x = lower, xend = upper, yend = display_label,
                                      colour = colour), linewidth = 0.55) +
    ggplot2::geom_point(ggplot2::aes(colour = colour, shape = interval_label),
                       size = 2.5, stroke = 0.4) +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_shape_manual(values = c("95% CI" = 16, "95% CrI" = 15), drop = FALSE) +
    ggplot2::scale_y_discrete(drop = FALSE) +
    ggplot2::labs(title = spconf_figure_panel_title(dataset, term),
                   x = "Coefficient per exposure SD", y = NULL, shape = NULL) +
    ggplot2::theme_classic(base_size = 10) +
    ggplot2::theme(panel.grid.major.x = ggplot2::element_line(colour = "grey92", linewidth = 0.3),
      axis.line.y = ggplot2::element_line(linewidth = 0.4),
      axis.ticks.y = ggplot2::element_blank(), axis.text.y = ggplot2::element_text(size = 8.5),
      plot.title = ggplot2::element_text(face = "bold", size = 11),
      legend.position = if (legend) "bottom" else "none",
      plot.margin = ggplot2::margin(7, 10, 7, 7))
  if (nrow(failed)) p <- p + ggplot2::geom_text(data = failed,
    ggplot2::aes(x = display_x, y = display_label), label = "Failed", inherit.aes = FALSE,
    colour = "grey45", fontface = "italic", size = 2.8)
  p
}

spconf_plot_spectral_panel <- function(path, dataset) {
  data <- path[path$dataset_id == dataset, , drop = FALSE]
  data <- data[order(data$frequency_fraction), , drop = FALSE]
  ggplot2::ggplot(data, ggplot2::aes(frequency_fraction, estimate)) +
    ggplot2::geom_hline(yintercept = 0, colour = "#9da6b2", linewidth = 0.4) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper), fill = "#2f66ac", alpha = 0.18) +
    ggplot2::geom_line(colour = "#2f66ac", linewidth = 0.65) +
    ggplot2::scale_x_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1),
      labels = c("0", "Low", "Medium", "High", "1")) +
    ggplot2::labs(title = spconf_figure_panel_title(dataset, "X"),
      x = "Spatial-frequency grid position", y = "Coefficient per exposure SD") +
    ggplot2::theme_classic(base_size = 10) +
    ggplot2::theme(panel.grid.major = ggplot2::element_line(colour = "grey92", linewidth = 0.3),
      plot.title = ggplot2::element_text(face = "bold", size = 11),
      plot.margin = ggplot2::margin(7, 10, 7, 7))
}
