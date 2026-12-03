# Run from real-data/ with Rscript reproduce_figures.R.
library(ggplot2)
library(patchwork)
source("R/plotting/real_data_comparison.R")
source("published_estimates.R")

compose <- function(panels, ncol = 2) {
  wrap_plots(panels, ncol = ncol, guides = "collect") +
    plot_annotation(theme = theme(plot.margin = margin(7, 10, 9, 10))) &
    theme(legend.position = "bottom")
}
forest <- function(dataset, term) {
  spconf_plot_forest_panel(published_estimates, dataset, term)
}
spectral <- function(dataset) {
  spconf_plot_spectral_panel(published_spectral, dataset)
}
dir.create("output", showWarnings = FALSE)
save_figure <- function(plot, name, width, height) {
  ggsave(file.path("output", name), plot, width = width, height = height,
         device = cairo_pdf, bg = "white")
}

save_figure(compose(lapply(c("scotland", "slovenia"), spectral)),
            "figure_spectral_paths.pdf", 9.5, 4.1)
save_figure(compose(lapply(c("scotland", "slovenia", "pennsylvania", "dowry"),
                          forest, term = "X")),
            "figure_areal_targets.pdf", 10.5, 9)
save_figure(compose(Map(forest, c("forestry", "forestry", "gambia", "gambia"),
                       c("age", "tmin_may_yl0", "green", "netuse"))),
            "figure_point_targets.pdf", 10.5, 9)
