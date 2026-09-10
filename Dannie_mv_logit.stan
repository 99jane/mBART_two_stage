data {
  int<lower=1> N;
  int<lower=1> P;
  matrix[N, P] X;
  int<lower=0, upper=1> T[N];
  int<lower=0, upper=1> Y[N, 2];
  // Known clinical orientation of each observed outcome.
  // Use -1 when Y = 1 is unfavorable and +1 when Y = 1 is favorable.
  // For the current D/Y coding, pass c(-1L, 1L) from R.
  int<lower=-1, upper=1> outcome_sign[2];
}
transformed data {
  for (k in 1:2) {
    if (outcome_sign[k] == 0) {
      reject("Each outcome_sign must be either -1 or +1.");
    }
  }
}
parameters {
  // Outcome-specific intercepts, tau^(k).
  vector[2] tau;
  // Outcome-specific prognostic main effects, m^(k).
  matrix[2, P] m;
  // Hierarchical benefit-oriented treatment-effect parameters for j = 0, ..., P.
  // j = 0 is the treatment main effect; j = 1, ..., P are
  // treatment-by-covariate interactions. Positive values represent benefit
  // for both outcomes after accounting for outcome_sign.
  vector[P + 1] beta_star;
  vector<lower=0>[P + 1] sigma_beta;
  matrix[2, P + 1] z_beta;
}
transformed parameters {
  // Coefficients on the common clinical-benefit scale.
  matrix[2, P + 1] beta_benefit;
  // Coefficients on each outcome's original observed-event scale.
  // This object is retained as beta for compatibility with downstream code.
  matrix[2, P + 1] beta;
  for (k in 1:2) {
    for (j in 1:(P + 1)) {
      beta_benefit[k, j] =
        beta_star[j] + sigma_beta[j] * z_beta[k, j];
      beta[k, j] = outcome_sign[k] * beta_benefit[k, j];
    }
  }
}
model {
  // Priors used in the multivariate hierarchical model.
  tau ~ student_t(3, 0, 8);
  to_vector(m) ~ normal(0, 2.5);
  beta_star ~ normal(0, 2.5);
  sigma_beta ~ exponential(1);
  to_vector(z_beta) ~ normal(0, 1);
  // Two outcome-specific Bernoulli-logit likelihoods on the original
  // observed-outcome scales. The hierarchical prior above operates on the
  // direction-aligned clinical-benefit scale.
  // This implements
  //   logit P(Y_i^(k) = 1 | X_i, T_i)
  //     = tau^(k) + X_i' m^(k)
  //       + T_i * s_k { theta_0^(k) + X_i' theta^(k) },
  // where s_k = outcome_sign[k] and theta = beta_benefit.
  for (i in 1:N) {
    row_vector[P] xi = row(X, i);
    for (k in 1:2) {
      real treatment_effect =
        beta[k, 1]
        + dot_product(xi, beta[k, 2:(P + 1)]);
      real eta =
        tau[k]
        + dot_product(xi, row(m, k))
        + T[i] * treatment_effect;
      Y[i, k] ~ bernoulli_logit(eta);
    }
  }
}
