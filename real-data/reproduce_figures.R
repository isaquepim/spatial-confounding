# Run from real-data/ with Rscript reproduce_figures.R.
library(ggplot2)
library(patchwork)
source("R/plotting/real_data_comparison.R")
source("R/revision_config.R")
source("R/real_data_orchestrator.R")
source("analysis/03_fit_hh_bsf.R")
source("R/paper_analysis.R")
spconf_load_real_analysis_code()

# Read the estimates and intervals written by refit.R.
config <- spconf_config(run_id = "paper", workers = 1L)
fits <- read_paper_fit_rows(config, "revision-artifacts/hh-bsf")
figures <- paper_figure_rows(fits)

compose <- function(panels, ncol = 2) {
  wrap_plots(panels, ncol = ncol, guides = "collect") +
    plot_annotation(theme = theme(plot.margin = margin(7, 10, 9, 10))) &
    theme(legend.position = "bottom")
}
forest <- function(dataset, term) {
  spconf_plot_forest_panel(figures$main, dataset, term)
}
spectral <- function(dataset) {
  spconf_plot_spectral_panel(figures$spectral, dataset)
}
dir.create("output", showWarnings = FALSE)
# Write the plotting rows next to the PDFs for comparison with the fit records.
write.csv(figures$main, "output/figure_estimates.csv", row.names = FALSE)
write.csv(figures$spectral, "output/spectral_paths.csv", row.names = FALSE)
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
