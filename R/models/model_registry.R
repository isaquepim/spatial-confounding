# model_registry.R ----------------------------------------------------------
# Simple registries listing which models are currently implemented.
# You can use these in simulations to loop over models by name, if desired.
# --------------------------------------------------------------------------- #

continuous_model_registry <- c(
  "NS",       # non-spatial GLM
  "SP",       # spatial GAM
  "SP+",      # Spatial+
  "SPDE",     # INLA SPDE
  "GSEM",     # GSEM (Gaussian only)
  "RSR"       # Stan GP–GLMM
)

discrete_model_registry <- c(
  "NS",          # non-spatial GLM
  "BYM",         # ICAR/BYM
  "ME",          # Moran eigenvector filtering
  "HH",          # Hughes–Haran RSR
  "BSF",         # BSF model
  "SPOCK",       # SPOCK + Besag
  "SpatPlus",    # Spatial+ Poisson
  "Spectral25",
  "Spectral50",
  "Spectral75",
  "Spectral100"
)
