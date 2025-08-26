// Based on models originally developed in chin-survival repo
// Includes: stock RI, date covariate, year/stage specific survival and det prob

// Note HMM required to model exits stochastically; as is undetected exits will bias survival and exit rate downward if these are undetected; likely not an issue given time scales of interest 

// === MODIFIED STAN MODEL FOR MULTISTATE DETECTION WITH POSTERIOR PREDICTIVE CHECKS ===
  // Observation states: 0 = none, 1 = system, 2 = terminal (exit or known mortality)
  // Latent states: 1 = alive in system, 2 = exited (including known death)
  // Modified relative to v2 to include time varying psi (exit probability 
  // increases with time) and intercept switches to hierarchical
  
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
}

transformed data {
  int n_occ_minus_1 = n_occasions - 1;
  array[nind] int<lower=0,upper=n_occasions> first;
  array[nind] int<lower=0,upper=n_occasions> last;

  for (i in 1:nind)
    first[i] = first_capture(y[i]);
  for (i in 1:nind)
    last[i] = last_capture(y[i]);
  
  // make time index for scaling increasing psi over time
  vector[n_occ_minus_1] t_index;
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

  // detection probability
  real alpha_p;
  vector[n_occ_minus_1] alpha_t_p_z;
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
  vector[nyear] alpha_yr_phi = alpha_yr_phi_z * sigma_alpha_yr_phi;
  vector[nstock] alpha_stk_phi = alpha_stk_phi_z * sigma_alpha_stk_phi;
  vector[n_occ_minus_1] alpha_t_phi = alpha_t_phi_z * sigma_alpha_t_phi;
  
  vector[nyear] alpha_yr_p = alpha_yr_p_z * sigma_alpha_yr_p;
  vector[n_occ_minus_1] alpha_t_p = alpha_t_p_z * sigma_alpha_t_p;
  
  vector[n_occ_minus_1] alpha_t_psi = alpha_t_psi_z * sigma_alpha_t_psi;

  matrix<lower=0,upper=1>[nind, n_occ_minus_1] phi;
  matrix<lower=0,upper=1>[nind, n_occ_minus_1] psi;
  matrix<lower=0,upper=1>[nind, n_occasions] p;

  for (i in 1:nind) {
    for (t in 1:(first[i] - 1)) {
      phi[i, t] = 0;
      psi[i, t] = 0;
      p[i, t] = 0;
    }
    p[i, 1] = 1;
    for (t in 2:n_occasions) {
      p[i, t] = inv_logit(alpha_p + alpha_t_p[t] + alpha_yr_p[year[i]]);
    }
    for (t in first[i]:n_occ_minus_1) {
      phi[i, t] = inv_logit(alpha_phi + alpha_stk_phi[stock[i]] + 
        alpha_yr_phi[year[i]] + alpha_t_phi[t] + beta_date_phi * tag_date_z[i]);
      psi[i, t] = inv_logit(alpha_psi + alpha_t_psi[t] + 
        beta_t_psi * t_index[t] + beta_date_psi * tag_date_z[i]);
    }
  }
}

model {
  alpha_phi ~ normal(0.8, 1);
  to_vector(alpha_yr_phi_z) ~ normal(0, 0.5);
  to_vector(alpha_stk_phi_z) ~ normal(0, 0.5);
  to_vector(alpha_t_phi_z) ~ normal(0, 0.5);
  sigma_alpha_stk_phi ~ exponential(1);
  sigma_alpha_t_phi ~ exponential(1);
  sigma_alpha_yr_phi ~ exponential(1);
  beta_date_phi ~ normal(0.25, 0.5);
  
  alpha_p ~ normal(0.25, 1);
  to_vector(alpha_t_p_z) ~ normal(0, 0.5);
  to_vector(alpha_yr_p_z) ~ normal(0, 0.5);
  sigma_alpha_t_p ~ exponential(1);
  sigma_alpha_yr_p ~ exponential(1);
  
  alpha_psi ~ normal(0, 1);
  beta_date_psi ~ normal(0.25, 0.5);
  beta_t_psi ~ normal(0.25, 0.25);
  to_vector(alpha_t_psi_z) ~ normal(0, 0.5);
  sigma_alpha_t_psi ~ exponential(1);
  
  for (i in 1:nind) {
    if (first[i] > 0) {
      real lp_alive = 0;
      for (t in (first[i] + 1):last[i]) {
        lp_alive += bernoulli_lpmf(1 | phi[i, t - 1]);

        if (y[i, t] != -1) {
          vector[3] obs_probs;
          obs_probs[1] = 1 - p[i, t];
          obs_probs[2] = p[i, t];
          obs_probs[3] = 0;

          if (y[i, t] == 1)
            lp_alive += log(obs_probs[2]);
          else if (y[i, t] == 0)
            lp_alive += log(obs_probs[1]);
          else if (y[i, t] == 2)
            lp_alive += log(1e-9);
        }

        if (y[i, t] == 2) {
          break;
        }
      }
      target += lp_alive;
    }
  }
}

generated quantities {
  array[nind, n_occasions] int y_rep;
  for (i in 1:nind) {
    int z = 1;
    for (t in 1:n_occasions) {
      if (t > 1 && z == 1) {
        real survive = bernoulli_rng(phi[i, t - 1]);
        if (survive == 1) {
          real exit = bernoulli_rng(psi[i, t - 1]);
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
