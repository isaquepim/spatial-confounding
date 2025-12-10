# analysis/02_fit_real_continuous.R ----------------------------------------
# Fit continuous-response spatial confounding models on real datasets:
#   - Forestry defoliation data (defol_2013)
#   - Malaria in Gambia (aggregated to village level)
# ------------------------------------------------------------------------- #

library(tidyverse)
library(scales)

source("R/models/continuous_models.R")
source("R/plotting/plot_estimates.R")

# 1) Forestry dataset -------------------------------------------------------

# Assumes data/defol_2013.Rdata exists and contains object 'dat'
load("data-raw/defol_2013.Rdata")  # -> dat

# Rescale coordinates to [0,1] for numerical stability
dat <- dat %>%
  mutate(
    x = scales::rescale(x),
    y = scales::rescale(y)
  )

res_forestry <- fit_spatial_models(
  dat        = dat,
  response   = "ratio",
  covariates = c("age", "tmin_may_yl0"),
  coords     = c("x", "y"),
  family     = gaussian(),
  rsr_engine = "gam"
)

# 2) Gambia malaria (aggregated) -------------------------------------------

# Built by data-raw/fetch_datasets.R as df_data
load("data/gambia_data.RData")  # -> df_data

df_data <- df_data %>%
  mutate(
    x = scales::rescale(x),
    y = scales::rescale(y)
  )

res_gambia <- fit_spatial_models(
  dat          = df_data,
  response     = "prev",
  covariates   = c("netuse", "green"),
  coords       = c("x", "y"),
  family       = binomial(),
  # total = number of trials (binomial)
  weights.trial = df_data$total,
  k_sp         = 20,
  rsr_engine = "gam"
)

# Gambia individual data

load("data/gambia_individual_data.RData")

# 3) Plot and save estimates for all covariates -----------------------------

all_results <- list(
  forestry = res_forestry,
  gambia   = res_gambia
)

for (ds_name in names(all_results)) {
  res_obj <- all_results[[ds_name]]
  
  for (cov in names(res_obj$estimates)) {
    est_tbl <- res_obj$estimates[[cov]] %>% tidyr::drop_na()
    plot_spatial_estimates(
      est_tbl,
      dataset   = ds_name,
      covariate = cov
    )
  }
}

message("Continuous analyses finished. Plots saved to images/results/continuous.")
