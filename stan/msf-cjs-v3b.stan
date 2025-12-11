// Based on models originally developed in chin-survival repo
// Includes: no year/stock RIs, year/stage specific survival and det prob, slope on stage for psi

// Note HMM required to model exits stochastically; as is undetected exits will bias survival
// and exit rate downward if these are undetected; likely not an issue given time scales of interest 

// === MULTISTATE DETECTION WITH PPCs ===
// Observation: 0 = none, 1 = system, 2 = terminal (exit or known mortality)
// Latent states used implicitly (no HMM): 1 = alive in system, 2 = exited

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
                            beta_date_phi * tag_date_z[i]);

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

  // --- Likelihood
  for (i in 1:nind) {
    if (first[i] == 0) continue;  // skip never-detected individuals

    real lp = 0;

    // First post-release occasion
    int t_start = first[i] + 1;

    // Find first terminal event (y==2); if none, set past the end
    int t_exit = n_occasions + 1;
    for (t in t_start:n_occasions) {
      if (y[i, t] == 2) { t_exit = t; break; }
    }

    // ---- STATE TRANSITIONS (alive-in-system process; includes psi)
    // For all pre-exit transitions, fish must survive and NOT exit
    int t_trans_last = (t_exit - 1 < n_occasions) ? (t_exit - 1) : n_occasions - 1;
    if (t_start <= t_trans_last) {
      for (t in t_start:t_trans_last) {
        lp += bernoulli_lpmf(1 | phi[i, t - 1]);  // survive
        lp += bernoulli_lpmf(0 | psi[i, t - 1]);  // do NOT exit
      }
    }

    // Transition at the terminal event (if any): must survive AND exit
    if (t_exit <= n_occasions) {
      lp += bernoulli_lpmf(1 | phi[i, t_exit - 1]); // survive to reach exit
      lp += bernoulli_lpmf(1 | psi[i, t_exit - 1]); // exit happens here
    }

    // ---- OBSERVATION MODEL (system detections) up to BEFORE exit only
    int t_obs_last = (t_exit - 1 <= n_occasions) ? (t_exit - 1) : n_occasions;
    if (t_start <= t_obs_last) {
      for (t in t_start:t_obs_last) {
        if (y[i, t] != -1) {
          real pt = p[i, t];
          if      (y[i, t] == 1) lp += bernoulli_lpmf(1 | pt);
          else if (y[i, t] == 0) lp += bernoulli_lpmf(0 | pt);
          // y==2 cannot occur here by construction
        }
      }
    }

    target += lp;
  }
}

generated quantities {
  array[nind, n_occasions] int y_rep;

  for (i in 1:nind) {
    int z = 1; // 1 = alive-in-system, 2 = exited/dead
    int flagged_exit = 0;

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
      } else if (z == 1) {
        y_rep[i, t] = bernoulli_rng(p[i, t]);
      } else {
        // OPTIONAL: mark the *first* time we leave the system as a terminal detection ()
        if (flagged_exit == 0) {
          y_rep[i, t] = 2;          // take terminal detection as certain; or use  ernoulli_rng(p[i,t])
          flagged_exit = 1;
        } else {
          y_rep[i, t] = 0;
        }
      }
    }
  }
}
