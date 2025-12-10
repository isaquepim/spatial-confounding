// rsr_gp_glmm_opt.stan
functions {
  // Matérn covariance (ν = 1/2, 3/2, 5/2)
  real matern_cov(real d, real sigma, real rho, int nu) {
    if (nu == 1) {                    // ν = 1/2 (exponential)
      return square(sigma) * exp(-d / rho);
    } else if (nu == 3) {             // ν = 3/2
      real x = sqrt(3.0) * d / rho;
      return square(sigma) * (1 + x) * exp(-x);
    } else if (nu == 5) {             // ν = 5/2
      real x = sqrt(5.0) * d / rho;
      return square(sigma) * (1 + x + 0.3333333333 * x * x) * exp(-x);
    } else {
      reject("Only nu in {1 (1/2), 3 (3/2), 5 (5/2)}.");
    }
  }
}
data {
  int<lower=1> N;                 // observations
  int<lower=1> p;                 // covariates
  matrix[N, p] X;                 // design
  vector[N] y;                    // used if family==1 (Gaussian)
  array[N] int<lower=0> y_int;    // used if family in {2,3}
  int<lower=1> family;            // 1=Gaussian, 2=Binomial, 3=Poisson
  array[N] int<lower=0> trials;   // for Binomial
  matrix[N, 2] coords;            // spatial coords
  int<lower=1> nu;                // 1→ν=1/2, 3→3/2, 5→5/2
}

transformed data {
  matrix[p, p] XtX = crossprod(X);       // X'X
  // Precompute pairwise distances
  //[N, N] D;
  //for (i in 1:N) {
  //  D[i, i] = 0.0;
  //  for (j in (i + 1):N) {
  //    real dx = coords[i,1] - coords[j,1];
  //    real dy = coords[i,2] - coords[j,2];
  //    real dij = sqrt(dx * dx + dy * dy);
  //    D[i, j] = dij;
  //    D[j, i] = dij;
  //  }
  // Convert coords (matrix) -> array of 2D vectors for GP functions
  array[N] vector[2] x;
  for (n in 1:N) {
    // coords[n] is a row_vector[2]; to_vector gives vector[2]
    x[n] = to_vector(coords[n]);

  }
}
parameters {
  vector[p] beta;
  //real log_sigma_eps;             // only used if Gaussian
  //real log_sigma_gp;              // GP marginal sd on log scale
  //real log_rho;                  // range on log scale
  real<lower=1e-6> sigma_eps;          // error sd
  real<lower=1e-6> sigma_gp;           // GP marginal sd
  real<lower=1e-6> rho;                // range
  vector[N] z;                    // std normal for non-centered GP
}
transformed parameters {
  // real sigma_eps = exp(log_sigma_eps);
  // real sigma_gp  = exp(log_sigma_gp);
  // real rho       = exp(log_rho);

  // Covariance K and its Cholesky
  matrix[N, N] K;
  
    if (nu == 1) {
    // Matérn ν = 1/2 → exponential kernel
    K = gp_exponential_cov(x, sigma_gp, rho);
  } else if (nu == 3) {
    // Matérn 3/2
    K = gp_matern32_cov(x, sigma_gp, rho);
  } else if (nu == 5) {
    // Matérn 5/2
    K = gp_matern52_cov(x, sigma_gp, rho);
  } else {
    reject("Only nu in {1 (1/2), 3 (3/2), 5 (5/2)}.");
  }
  // small jitter for numerical stability
  for (i in 1:N) K[i, i] = K[i, i] + 1e-9;

  matrix[N, N] L_K = cholesky_decompose(K);

  // Non-centered draw from GP
  vector[N] v = L_K * z;

  // RSR projection via residualization (avoid forming P = X(X'X)^{-1}X')
  // m = (X'X)^{-1} X' v
  vector[p] m = mdivide_left_spd(XtX, X' * v);

  // w = v - X m is orthogonal to col(X)
  vector[N] w = v - X * m;

  // Linear predictor
  vector[N] eta = X * beta + w;
}

model {
  // Weakly informative priors (improve geometry vs N(0,100))
  beta          ~ normal(0, 2.5);
  
  //log_sigma_gp  ~ normal(0, 1);        // sigma_gp ~ lognormal(0,1)
  //log_rho       ~ normal(0, 1);        // rho ~ lognormal
  
  // New prior folloqing PC from Dan Simpson
  
  sigma_gp ~ exponential(-log(0.05)/5);
  rho      ~ frechet(1, -log(0.05)*sqrt(0.05));
  
  sigma_eps ~ normal(0, 1);        // half-normal via <lower=0>

  z ~ std_normal();

  if (family == 1) {
    y      ~ normal(eta, sigma_eps);
  } else if (family == 2) {
    y_int  ~ binomial_logit(trials, eta);
  } else if (family == 3) {
    y_int  ~ poisson_log(eta);
  } else {
    reject("Unknown family");
  }
}

generated quantities {
  vector[N] y_rep;
  vector[N] log_lik;
  // Save w & eta for diagnostics/RSR check
  vector[N] w_gq = w;
  vector[N] eta_gq = eta;

  if (family == 1) {
    for (n in 1:N) {
      y_rep[n] = normal_rng(eta[n], sigma_eps);
      log_lik[n] = normal_lpdf(y[n] | eta[n], sigma_eps);
    }
  } else if (family == 2) {
    for (n in 1:N) {
      y_rep[n] = binomial_rng(trials[n], inv_logit(eta[n]));
      log_lik[n] = binomial_logit_lpmf(y_int[n] | trials[n], eta[n]);
    }
  } else if (family == 3) {
    for (n in 1:N) {
      y_rep[n] = poisson_log_rng(eta[n]);
      log_lik[n] = poisson_log_lpmf(y_int[n] | eta[n]);
    }
  }
}
