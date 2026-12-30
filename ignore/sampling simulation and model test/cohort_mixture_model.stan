// cohort_mixture_model.stan
functions {
  real vb_growth(real t, real Linf, real r, real t0) {
    return Linf * (1 - exp(-r * (t - t0)));
  }
}

data {
  int<lower=1> N;                  // number of observations
  int<lower=1> K;                  // number of cohorts (recommended ≤ 3)
  vector[N] y;                     // observed mass
  vector[N] t;                     // observation day
  real M_max;                      // max observed mass
  real t_max;                      // max sampling time
  real fallback_mu;               // fallback mean for early samples
}

parameters {
  simplex[K] pi;                        // cohort probabilities
  vector<lower=0>[K] Linf;              // asymptotic mass
  vector[K] log_r_raw;                  // unconstrained growth rate
  vector[K] t0_raw;                     // unconstrained cohort start
  vector<lower=0>[K] sigma;             // cohort-level noise
}

transformed parameters {
  vector<lower=0>[K] r;
  vector<lower=0, upper=t_max>[K] t0;

  r = exp(log_r_raw);
  for (k in 1:K)
    t0[k] = fmin(t_max, 75 * k + 10 * t0_raw[k]);
}

model {
  // Priors
  Linf ~ lognormal(log(M_max), 3);
  log_r_raw ~ normal(log(0.05), 0.3);
  t0_raw ~ normal(0, 1);
  sigma ~ exponential(5);
  pi ~ dirichlet(rep_vector(0.1, K));

  for (i in 1:N) {
    vector[K] log_lik_k;
    for (k in 1:K) {
      real mu_k = (t[i] > t0[k]) ? vb_growth(t[i], Linf[k], r[k], t0[k]) : fallback_mu;
      log_lik_k[k] = log(pi[k]) + normal_lpdf(y[i] | mu_k, sigma[k]);
    }
    target += log_sum_exp(log_lik_k);
  }
}

generated quantities {
  vector[N] log_lik;
  matrix[N, K] z_prob;
  int<lower=1, upper=K> z_map[N];

  for (i in 1:N) {
    vector[K] lp;
    real norm_const;
    for (k in 1:K) {
      real mu_k = (t[i] > t0[k]) ? vb_growth(t[i], Linf[k], r[k], t0[k]) : fallback_mu;
      lp[k] = log(pi[k]) + normal_lpdf(y[i] | mu_k, sigma[k]);
    }
    norm_const = log_sum_exp(lp);
    for (k in 1:K) {
      z_prob[i, k] = exp(lp[k] - norm_const);
    }
    z_map[i] = categorical_rng(to_vector(z_prob[i]));
    log_lik[i] = norm_const;
  }
}
