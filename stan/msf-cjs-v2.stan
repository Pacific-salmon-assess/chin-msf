// This models is derived from section 12.3 of "Stan Modeling Language User's Guide and Reference Manual"
// Based on models originally developed in chin-survival repo
// Includes: stock RI, date covariate, year/stage specific survival and det prob

// === MODIFIED STAN MODEL FOR MULTISTATE DETECTION WITH POSTERIOR PREDICTIVE CHECKS ===
// Observation states: 0 = none, 1 = system, 2 = terminal (exit or known mortality)
// Latent states: 1 = alive in system, 2 = exited (including known death)

functions {
  int first_capture(int[] y_i) {
    for (k in 1:size(y_i))
      if (y_i[k] == 1 || y_i[k] == 2)
        return k;
    return 0;
  }

  int last_capture(int[] y_i) {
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
  int<lower=-1,upper=2> y[nind, n_occasions];
  int<lower=1> nyear;
  int<lower=1,upper=nyear> year[nind];
  int<lower=1> nstock;
  int<lower=1,upper=nstock> stock[nind];
  vector[nind] tag_date_z;
}

transformed data {
  int n_occ_minus_1 = n_occasions - 1;
  int<lower=0,upper=n_occasions> first[nind];
  int<lower=0,upper=n_occasions> last[nind];

  for (i in 1:nind)
    first[i] = first_capture(y[i]);
  for (i in 1:nind)
    last[i] = last_capture(y[i]);
}

parameters {
  // survival
  real alpha_phi;
  vector[n_occ_minus_1] alpha_t_phi;
  vector[nstock] alpha_stk_phi_z;
  real<lower=0> sigma_alpha_stk_phi;
  matrix[n_occ_minus_1, nyear] alpha_yr_phi_z;
  vector<lower=0>[n_occ_minus_1] sigma_alpha_yr_phi;
  cholesky_factor_corr[n_occ_minus_1] L_Rho_yr;
  real beta_date_phi;
  
  // detection probability
  real alpha_p;
  matrix[nyear, n_occasions] alpha_yr_p;

  // exit
  real alpha_psi;
  vector[n_occ_minus_1] alpha_t_psi;
}

transformed parameters {
  matrix[nyear, n_occ_minus_1] alpha_yr_phi = (diag_pre_multiply(sigma_alpha_yr_phi, L_Rho_yr) * alpha_yr_phi_z)';
  vector[nstock] alpha_stk_phi = alpha_stk_phi_z * sigma_alpha_stk_phi;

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
      p[i, t] = inv_logit(alpha_p + alpha_yr_p[year[i], t]);
    }
    for (t in first[i]:n_occ_minus_1) {
      phi[i, t] = inv_logit(alpha_phi + alpha_stk_phi[stock[i]] + alpha_yr_phi[year[i], t] + alpha_t_phi[t] + beta_date_phi * tag_date_z[i]);
      psi[i, t] = inv_logit(alpha_psi + alpha_t_psi[t]);
    }
  }
}

model {
  to_vector(alpha_yr_phi_z) ~ normal(0, 0.5);
  to_vector(alpha_stk_phi_z) ~ normal(0, 0.5);
  alpha_phi ~ normal(0.8, 1);
  alpha_t_phi ~ normal(0, 1);
  beta_date_phi ~ normal(0.25, 0.5);
  sigma_alpha_stk_phi ~ exponential(2);
  sigma_alpha_yr_phi ~ exponential(2);
  L_Rho_yr ~ lkj_corr_cholesky(2);

  alpha_p ~ normal(0.25, 1);
  to_vector(alpha_yr_p) ~ normal(0, 1);

  alpha_psi ~ normal(0, 1);
  alpha_t_psi ~ normal(0, 1);

  for (i in 1:nind) {
    if (first[i] > 0) {
      int alive = 1;
      for (t in (first[i] + 1):last[i]) {
        if (alive == 1) {
          target += bernoulli_lpmf(1 | phi[i, t - 1]);

          if (y[i, t] != -1) {
            vector[3] obs_probs;
            obs_probs[1] = 1 - p[i, t];
            obs_probs[2] = p[i, t];
            obs_probs[3] = 0;

            if (y[i, t] == 1)
              target += log(obs_probs[2]);
            else if (y[i, t] == 0)
              target += log(obs_probs[1]);
            else if (y[i, t] == 2)
              target += log(1e-9); // not expected if still alive
          }

          if (y[i, t] == 2 || bernoulli_logit_rng(logit(psi[i, t - 1])) == 1)
            alive = 0; // exited
        }
      }
    }
  }
} 

generated quantities {
  int y_rep[nind, n_occasions];
  for (i in 1:nind) {
    int z = 1;  // start alive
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
        y_rep[i, t] = -1;  // structural missing
      } else {
        if (z == 1) {
          y_rep[i, t] = bernoulli_rng(p[i, t]);  // 1 = system
        } else {
          y_rep[i, t] = 0;  // not detected after exit
        }
      }
    }
  }
} 
