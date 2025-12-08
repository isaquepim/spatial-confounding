# R/plotting/plot_estimates.R ----------------------------------------------
# Generic plotting helpers for model coefficient estimates.
# ------------------------------------------------------------------------- #

if (!requireNamespace("ggplot2", quietly = TRUE)) {
  stop("Package 'ggplot2' is required for plotting.")
}

# 1) Areal (discrete) datasets ---------------------------------------------

plot_areal_estimates <- function(estimates,
                                 dataset_name,
                                 width  = 6,
                                 height = 4,
                                 out_dir = "images/results/discrete",
                                 units  = "in",
                                 dpi    = 300) {
  
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  
  p <- ggplot2::ggplot(estimates, ggplot2::aes(x = model, y = beta)) +
    ggplot2::geom_errorbar(
      ggplot2::aes(ymin = q025, ymax = q975),
      width   = 0.2,
      linewidth = 1.2
    ) +
    ggplot2::geom_point(
      size   = 2,
      shape  = 21,
      fill   = "lightblue",
      colour = "blue",
      stroke = 1.2
    ) +
    ggplot2::geom_hline(
      yintercept = 0,
      linetype   = "dashed",
      colour     = "red"
    ) +
    ggplot2::labs(
      title = dataset_name,
      x     = NULL,
      y     = expression(beta * " estimate")
    ) +
    ggplot2::theme_bw(base_size = 20) +
    ggplot2::theme(
      axis.text.x        = ggplot2::element_text(size = 14, angle = 45, hjust = 1),
      panel.grid.major.y = ggplot2::element_line(colour = "grey80", linetype = "dashed"),
      panel.grid.minor   = ggplot2::element_blank()
    )
  
  filename <- file.path(out_dir, paste0(dataset_name, "_beta.png"))
  ggplot2::ggsave(
    filename = filename,
    plot     = p,
    width    = width,
    height   = height,
    units    = units,
    dpi      = dpi
  )
  
  invisible(p)
}

# 2) Continuous datasets (per covariate) -----------------------------------

plot_spatial_estimates <- function(est_tbl,
                                   dataset,
                                   covariate,
                                   width  = 6,
                                   height = 4,
                                   out_dir = "images/results/continuous",
                                   units  = "in",
                                   dpi    = 300) {
  
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  
  p <- ggplot2::ggplot(est_tbl, ggplot2::aes(x = model, y = beta)) +
    ggplot2::geom_errorbar(
      ggplot2::aes(ymin = q025, ymax = q975),
      width   = 0.2,
      linewidth = 1.2
    ) +
    ggplot2::geom_point(
      size   = 2,
      shape  = 21,
      fill   = "lightblue",
      colour = "blue",
      stroke = 1.2
    ) +
    ggplot2::geom_hline(
      yintercept = 0,
      linetype   = "dashed",
      colour     = "red"
    ) +
    ggplot2::labs(
      title = paste0(dataset, " — ", covariate),
      x     = NULL,
      y     = expression(beta * " estimate")
    ) +
    ggplot2::theme_bw(base_size = 20) +
    ggplot2::theme(
      axis.text.x        = ggplot2::element_text(size = 14, angle = 45, hjust = 1),
      panel.grid.major.y = ggplot2::element_line(colour = "grey80", linetype = "dashed"),
      panel.grid.minor   = ggplot2::element_blank()
    )
  
  filename <- file.path(out_dir, sprintf("%s_%s_beta.png", dataset, covariate))
  ggplot2::ggsave(
    filename = filename,
    plot     = p,
    width    = width,
    height   = height,
    units    = units,
    dpi      = dpi
  )
  
  invisible(p)
}
