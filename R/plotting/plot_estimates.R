# R/plotting/plot_estimates.R ----------------------------------------------
# Generic plotting helpers for model coefficient estimates.
# ------------------------------------------------------------------------- #

if (!requireNamespace("ggplot2", quietly = TRUE)) {
  stop("Package 'ggplot2' is required for plotting.")
}

# 1) Areal (discrete) datasets ---------------------------------------------

# Internal helper to add color & style ---------------------------------------
style_estimates <- function(df) {
  # keep original order of models on the x-axis
  if (!is.factor(df$model)) {
    df$model <- factor(df$model, levels = unique(df$model))
  }
  
  # color coding: 1st blue, 2nd green, rest gray
  df$.col <- "gray60"
  if (nrow(df) >= 1) df$.col[1] <- "#1f77b4"   # blue
  if (nrow(df) >= 2) df$.col[2] <- "#2ca02c"   # green
  
  df
}


plot_areal_estimates <- function(estimates,
                                 dataset_name,
                                 width  = 6,
                                 height = 4,
                                 out_dir = "images/results/discrete",
                                 units  = "in",
                                 dpi    = 300) {
  
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  
  est <- style_estimates(estimates)
  
  p <- ggplot2::ggplot(est, ggplot2::aes(x = model, y = beta, colour = .col)) +
    # prettier error bars
    ggplot2::geom_linerange(
      ggplot2::aes(ymin = q025, ymax = q975),
      linewidth = 1
    ) +
    # nicer points
    ggplot2::geom_point(
      size   = 3.5,
      shape  = 21,
      fill   = "white",
      stroke = 1.2
    ) +
    ggplot2::scale_colour_identity() +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
    ggplot2::labs(
      title = dataset_name,
      x     = NULL,
      y     = expression(beta)
    ) +
    ggplot2::theme_bw(base_size = 18) +
    ggplot2::theme(
      axis.text.x        = ggplot2::element_text(size = 13, angle = 45, hjust = 1),
      panel.grid.major.y = ggplot2::element_line(colour = "grey85", linetype = "dotted"),
      panel.grid.minor   = ggplot2::element_blank()
    )
  
  filename <- file.path(out_dir, paste0(dataset_name, "_beta.png"))
  ggplot2::ggsave(filename, p, width = width, height = height, units = units, dpi = dpi)
  
  invisible(p)
}

plot_spatial_estimates <- function(est_tbl,
                                   dataset,
                                   covariate,
                                   width  = 6,
                                   height = 4,
                                   out_dir = "images/results/continuous",
                                   units  = "in",
                                   dpi    = 300) {
  
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  
  est <- style_estimates(est_tbl)
  
  p <- ggplot2::ggplot(est, ggplot2::aes(x = model, y = beta, colour = .col)) +
    ggplot2::geom_linerange(
      ggplot2::aes(ymin = q025, ymax = q975),
      linewidth = 1
    ) +
    ggplot2::geom_point(
      size   = 3.5,
      shape  = 21,
      fill   = "white",
      stroke = 1.2
    ) +
    ggplot2::scale_colour_identity() +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
    ggplot2::labs(
      title = paste0(dataset, " — ", covariate),
      x     = NULL,
      y     = expression(beta)
    ) +
    ggplot2::theme_bw(base_size = 18) +
    ggplot2::theme(
      axis.text.x        = ggplot2::element_text(size = 13, angle = 45, hjust = 1),
      panel.grid.major.y = ggplot2::element_line(colour = "grey85", linetype = "dotted"),
      panel.grid.minor   = ggplot2::element_blank()
    )
  
  filename <- file.path(out_dir, sprintf("%s_%s_beta.png", dataset, covariate))
  ggplot2::ggsave(filename, p, width = width, height = height, units = units, dpi = dpi)
  
  invisible(p)
}

