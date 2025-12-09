# data-raw/fetch_datasets.R -----------------------------------------------
# Script to build and save all datasets used in the project.
#
# Assumes the working directory is the project root, i.e. you run:
#   source("data-raw/fetch_datasets.R")
#
# Uses helper functions defined in:
#   - R/data_fetch.R
#   - R/data_prepare.R
# ------------------------------------------------------------------------- #

# Source helpers -----------------------------------------------------------

source("R/data_fetch.R")
source("R/data_prepare.R")

# Ensure data/ directory exists --------------------------------------------

if (!dir.exists("data")) dir.create("data")

# 1) Scotland lip cancer ---------------------------------------------------

lip_cancer_data <- build_scotland_lip_cancer()
save(lip_cancer_data, file = "data/lip_cancer_data.RData")

# 2) Slovenia stomach cancer -----------------------------------------------

slovenia_data <- build_slovenia_stomach_cancer()
save(slovenia_data, file = "data/slovenia_data.RData")

# 3) US infant mortality ----------------------------------------------------

infant_data <- build_infant_mortality()
save(infant_data, file = "data/infant_data.RData")

# 4) Malaria in Gambia ------------------------------------------------------
# Aggregated (village-level) dataset

df_data <- build_gambia_aggregated()
save(df_data, file = "data/gambia_data.RData")

# Individual-level dataset

df_data <- build_gambia_individual()
save(df_data, file = "data/gambia_individual_data.RData")

# 5) Pennsylvania lung cancer ----------------------------------------------

pennLC_data <- build_pennLC()
save(pennLC_data, file = "data/pennLC_data.RData")

# 6) SIDS -------------------------------------------------------------------

sids_data <- build_sids()
save(sids_data, file = "data/sids_data.RData")

# 7) Dowry deaths -----------------------------------------------------------

dowry_data <- build_dowry(path = "data-raw/Dowry_death_2001.Rdata")
save(dowry_data, file = "data/dowry_data.RData")

# loaloa <- build_loaloa()
# save(loaloa, file = "data/loaloa.RData")

# 9) COVID US data (Guan 2022) ---------------------------------------------

covid_us_data <- build_covid_us(
  adj_path  = "data-raw/county_neighborhood_matrix.txt",
  data_path = "data-raw/covid_data2.txt"
)
save(covid_us_data, file = "data/covid_us_data.RData")


# ------------------------------------------------------------------------- #
# End of dataset building script.
# After running this once, you can load the prepared objects in analysis via:
#   load("data/pennLC_data.RData")   # gives 'pennLC_data'
#   load("data/sids_data.RData")     # gives 'sids_data'
#   load("data/gambia_data.RData")   # gives 'df_data' (aggregated)
# etc.
# ------------------------------------------------------------------------- #
