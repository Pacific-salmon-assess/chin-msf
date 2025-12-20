// Based on models originally developed in chin-survival repo
// Includes: relative to base model allows psi to increase across time bins

// Note HMM required to model exits stochastically; as is undetected exits will bias survival
// and exit rate downward if these are undetected; likely not an issue given time scales of interest 

// === MULTISTATE DETECTION WITH PPCs ===
// Observation: 0 = none, 1 = system, 2 = terminal (exit or known mortality)
// Latent states used implicitly (no HMM): 1 = alive in system, 2 = exited

// Extends from 3 to include injury effects via Dirichlet

functions {
  int first_capture(array[] int y_i) {
    for (k in 1:size(y_i))
      if (y_i[k] == 1 || y_i[k] == 2)
        return k;
    return 0;
  }
  int last_capture(array[] int y_i) {
    for (k_rev in 0:(size(y_i) - 1)) {
      int k = size(y_i) - k_rev;
      if (y_i[k] == 1 || y_i[k] == 2)
        return k;
    }
    return 0;
  }
}

data {
  int<lower=0> nind;
  int<lower=2> n_occasions;
  array[nind, n_occasions] int<lower=-1,upper=2> y;
  int<lower=1> nyear;
  array[nind] int<lower=1,upper=nyear> year;
  int<lower=1> nstock;
  array[nind] int<lower=1,upper=nstock> stock;
  vector[nind] tag_date_z;
  int<lower=2> n_injury;                          // Number of injury levels
  array[nind] int<lower=1,upper=n_injury> injury;      
  vector[n_injury - 1] alpha_injury;              // Initial values for dirichlet on injury
}

transformed data {
  int n_occ_minus_1 = n_occasions - 1;
  array[nind] int<lower=0,upper=n_occasions> first;
  array[nind] int<lower=0,upper=n_occasions> last;
  vector[n_occ_minus_1] t_index;

  for (i in 1:nind)
    first[i] = first_capture(y[i]);
  for (i in 1:nind)
    last[i] = last_capture(y[i]);

  // centered time index for psi trend
  for (t in 1:n_occ_minus_1)
    t_index[t] = t - (n_occ_minus_1 + 1) / 2.0;
}

parameters {
  // survival
  real alpha_phi;
  vector[n_occ_minus_1] alpha_t_phi_z;
  real<lower=0> sigma_alpha_t_phi;
  vector[nstock] alpha_stk_phi_z;
  real<lower=0> sigma_alpha_stk_phi;
  vector[nyear] alpha_yr_phi_z;
  real<lower=0> sigma_alpha_yr_phi;
  real beta_date_phi;
  real beta_injury_phi;
  simplex[n_injury - 1] delta; // for calculating categorical injury effects

  // detection probability
  real alpha_p;
  vector[n_occasions] alpha_t_p_z;
  real<lower=0> sigma_alpha_t_p;
  vector[nyear] alpha_yr_p_z;
  real<lower=0> sigma_alpha_yr_p;

  // exit probability
  real alpha_psi;
  vector[n_occ_minus_1] alpha_t_psi_z;
  real<lower=0> sigma_alpha_t_psi; 
  real beta_date_psi;
  real beta_t_psi;  // slope on time step for exit probability
}

transformed parameters {
  vector[nyear]           alpha_yr_phi = alpha_yr_phi_z * sigma_alpha_yr_phi;
  vector[nstock]          alpha_stk_phi = alpha_stk_phi_z * sigma_alpha_stk_phi;
  vector[n_occ_minus_1]   alpha_t_phi  = alpha_t_phi_z  * sigma_alpha_t_phi;
  

  vector[n_injury] delta_inj;
  delta_inj = append_row(0, delta);

  vector[nyear]           alpha_yr_p   = alpha_yr_p_z   * sigma_alpha_yr_p;
  vector[n_occasions]     alpha_t_p    = alpha_t_p_z    * sigma_alpha_t_p;

  vector[n_occ_minus_1]   alpha_t_psi  = alpha_t_psi_z  * sigma_alpha_t_psi;

  matrix<lower=0,upper=1>[nind, n_occ_minus_1] phi;
  matrix<lower=0,upper=1>[nind, n_occ_minus_1] psi;
  matrix<lower=0,upper=1>[nind, n_occasions]   p;

  for (i in 1:nind) {

    // If never detected at all, set row to zeros and skip risky ranges
    if (first[i] == 0) {
      for (t in 1:n_occ_minus_1) {
        phi[i, t] = 0;
        psi[i, t] = 0;
      }
      for (t in 1:n_occasions)
        p[i, t] = 0;
      continue;
    }

    // Pre-first-occasion elements
    for (t in 1:(first[i] - 1)) {
      if (t <= n_occ_minus_1) {
        phi[i, t] = 0;
        psi[i, t] = 0;
      }
      p[i, t] = 0;
    }

    // Detection at release fixed to 1 for conditioning
    p[i, 1] = 1;

    // Detection for subsequent occasions
    for (t in 2:n_occasions) {
      p[i, t] = inv_logit(alpha_p + alpha_t_p[t] + alpha_yr_p[year[i]]);
    }

    // Survival / exit from first[i] through n_occ_minus_1
    for (t in first[i]:n_occ_minus_1) {
      phi[i, t] = inv_logit(alpha_phi + alpha_stk_phi[stock[i]] +
                            alpha_yr_phi[year[i]] + alpha_t_phi[t] +
                            beta_date_phi * tag_date_z[i] +
                            beta_injury_phi * sum(delta_inj[1:injury[i]]));

      psi[i, t] = inv_logit(alpha_psi + alpha_t_psi[t] +
                            beta_t_psi * t_index[t] +
                            beta_date_psi * tag_date_z[i]);
    }
  }
}

model {
  // Priors
  // NOTE ADJUST BASED ON INPUT DATA
  alpha_phi ~ normal(1.5, 1);
  to_vector(alpha_yr_phi_z) ~ normal(0, 1);
  to_vector(alpha_stk_phi_z) ~ normal(0, 1);
  to_vector(alpha_t_phi_z) ~ normal(0, 1);
  sigma_alpha_stk_phi ~ exponential(1);
  sigma_alpha_t_phi ~ exponential(1);
  sigma_alpha_yr_phi ~ exponential(1);
  beta_date_phi ~ normal(0.25, 0.5);
  beta_injury_phi ~ normal(-0.25, 0.5);
  delta ~ dirichlet(alpha_injury);

  alpha_p ~ normal(0, 1);
  to_vector(alpha_t_p_z) ~ normal(0, 1);
  to_vector(alpha_yr_p_z) ~ normal(0, 1);
  sigma_alpha_t_p ~ exponential(1);
  sigma_alpha_yr_p ~ exponential(1);

  alpha_psi ~ normal(-1.5, 1);
  beta_date_psi ~ normal(0.25, 0.5);
  beta_t_psi ~ normal(0.25, 0.5);
  to_vector(alpha_t_psi_z) ~ normal(0, 1);
  sigma_alpha_t_psi ~ exponential(1);

  // Likelihood
  for (i in 1:nind) {
    // Skip individuals never detected
    if (first[i] == 0) continue;

    real lp_alive = 0;

    // define bounds robustly
    int t_start    = first[i] + 1;             // first post-release occasion
    int t_exit     = n_occasions;              // will be updated if we see y==2
    // find first observed exit (up to end of study)
    for (t in t_start:n_occasions) {
      if (y[i, t] == 2) { t_exit = t; break; }
    }

    // survival transitions: t_start..min(t_exit-1, n_occ_minus_1)
    int t_surv_end  = t_exit - 1;
    if (t_start <= t_surv_end && t_start <= n_occ_minus_1) {
      int t_surv_last = t_surv_end <= n_occ_minus_1 ? t_surv_end : n_occ_minus_1;
      for (t in t_start:t_surv_last) {
        // survival contribution corresponds to transition (t-1 -> t)
        lp_alive += bernoulli_lpmf(1 | phi[i, t - 1]);
      }
    }

    // observation contributions: all observed occasions up to exit
    int t_obs_end = t_exit;
    if (t_start <= t_obs_end) {
      for (t in t_start:t_obs_end) {
        if (y[i, t] != -1) {
          // alive-in-system observation model pre-exit
          real p_nd  = 1 - p[i, t];
          real p_sys = p[i, t];
          if      (y[i, t] == 1) lp_alive += log(p_sys);
          else if (y[i, t] == 0) lp_alive += log(p_nd);
          else if (y[i, t] == 2) lp_alive += log(1e-9); // unexpected under current assumption
        }
      }
    }

    target += lp_alive;
  }
}

generated quantities {
  array[nind, n_occasions] int y_rep;

  for (i in 1:nind) {
    int z = 1; // alive-in-system
    for (t in 1:n_occasions) {
      if (t > 1 && z == 1) {
        int survive = bernoulli_rng(phi[i, t - 1]);
        if (survive == 1) {
          int exit = bernoulli_rng(psi[i, t - 1]);
          if (exit == 1) z = 2;
        } else {
          z = 2;
        }
      }

      if (y[i, t] == -1) {
        y_rep[i, t] = -1;
      } else {
        if (z == 1) {
          y_rep[i, t] = bernoulli_rng(p[i, t]);
        } else {
          y_rep[i, t] = 0;
        }
      }
    }
  }
}
