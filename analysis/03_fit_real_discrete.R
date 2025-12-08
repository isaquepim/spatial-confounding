# analysis/03_fit_real_discrete.R ------------------------------------------
# Fit Poisson areal models on multiple real datasets:
#   - Scotland lip cancer
#   - Slovenia stomach cancer
#   - Pennsylvania lung cancer
#   - Dowry deaths (India)
#   - SIDS
# ------------------------------------------------------------------------- #

library(sf)
library(dplyr)

source("R/data_prepare.R")              # for compute_centroid_coords()
source("R/models/discrete_models.R")    # run_poisson_models()
source("R/plotting/plot_estimates.R")   # plot_areal_estimates()

# Small helper to add centroid coords (x, y) to an sf object ----------------

add_centroid_xy <- function(df_sf) {
  coords <- compute_centroid_coords(df_sf)
  df_sf$x <- coords[, 1]
  df_sf$y <- coords[, 2]
  df_sf
}

all_estimates <- list()

# 1) Scotland lip cancer ----------------------------------------------------

load("data/lip_cancer_data.RData")  # -> lip_cancer_data: list(df_data, W)
df_data <- lip_cancer_data$df_data
W       <- unname(lip_cancer_data$W)
E       <- df_data$E

df_data <- add_centroid_xy(df_data)

estimates_lipcancer <- run_poisson_models(
  df_data = df_data,
  E       = E,
  W       = W,
  coords  = c("x", "y")
)

all_estimates$lipcancer <- estimates_lipcancer

# 2) Slovenia stomach cancer -----------------------------------------------

load("data/slovenia_data.RData")  # -> slovenia_data: list(df_data, W)
df_data <- slovenia_data$df_data
W       <- unname(slovenia_data$W)
E       <- df_data$E

df_data <- add_centroid_xy(df_data)

estimates_slovenia <- run_poisson_models(
  df_data = df_data,
  E       = E,
  W       = W,
  coords  = c("x", "y")
)

all_estimates$slovenia <- estimates_slovenia

# 3) Pennsylvania lung cancer ----------------------------------------------

load("data/pennLC_data.RData")  # -> pennLC_data: list(df_data, W)
df_data <- pennLC_data$df_data
W       <- unname(pennLC_data$W)
E       <- df_data$E

df_data <- add_centroid_xy(df_data)

estimates_pennLC <- run_poisson_models(
  df_data = df_data,
  E       = E,
  W       = W,
  coords  = c("x", "y")
)

all_estimates$pennLC <- estimates_pennLC

# 4) Dowry deaths -----------------------------------------------------------

load("data/dowry_data.RData")  # -> dowry_data: list(df_data, W)
df_data <- dowry_data$df_data
W       <- unname(dowry_data$W)
E       <- df_data$E

df_data <- add_centroid_xy(df_data)

estimates_dowry <- run_poisson_models(
  df_data = df_data,
  E       = E,
  W       = W,
  coords  = c("x", "y")
)

all_estimates$dowry <- estimates_dowry

# 5) SIDS -------------------------------------------------------------------

load("data/sids_data.RData")  # -> sids_data: list(df_data, W)
df_data <- sids_data$df_data
W       <- unname(sids_data$W)
E       <- df_data$E

df_data <- add_centroid_xy(df_data)

estimates_sids <- run_poisson_models(
  df_data = df_data,
  E       = E,
  W       = W,
  coords  = c("x", "y")
)

all_estimates$sids <- estimates_sids

# 6) Plot all ---------------------------------------------------------------

for (dataset_name in names(all_estimates)) {
  est <- all_estimates[[dataset_name]]
  plot_areal_estimates(est, dataset_name = dataset_name)
}

message("Discrete analyses finished. Plots saved to images/results/discrete.")
