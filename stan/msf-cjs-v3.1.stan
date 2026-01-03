// Based on models originally developed in chin-survival repo
// v3.2: Fixed alpha_t_p indexing (occasions 2+ only) and tuned priors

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
  int<lower=2> n_injury;
  array[nind] int<lower=1,upper=n_injury> injury;
  vector[n_injury - 1] alpha_injury;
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
  simplex[n_injury - 1] delta;

  // detection probability
  real alpha_p;
  vector[n_occasions - 1] alpha_t_p_z;
  real<lower=0> sigma_alpha_t_p;
  vector[nyear] alpha_yr_p_z;
  real<lower=0> sigma_alpha_yr_p;

  // exit probability
  real alpha_psi;
  vector[n_occ_minus_1] alpha_t_psi_z;
  real<lower=0> sigma_alpha_t_psi; 
  real beta_date_psi;
  real beta_t_psi;
}

transformed parameters {
  vector[nyear]         alpha_yr_phi = alpha_yr_phi_z * sigma_alpha_yr_phi;
  vector[nstock]        alpha_stk_phi = alpha_stk_phi_z * sigma_alpha_stk_phi;
  vector[n_occ_minus_1] alpha_t_phi  = alpha_t_phi_z  * sigma_alpha_t_phi;
  
  vector[n_injury]      delta_inj = append_row(0, delta);

  vector[nyear]         alpha_yr_p   = alpha_yr_p_z   * sigma_alpha_yr_p;
  vector[n_occasions - 1] alpha_t_p  = alpha_t_p_z    * sigma_alpha_t_p;

  vector[n_occ_minus_1] alpha_t_psi  = alpha_t_psi_z  * sigma_alpha_t_psi;

  matrix<lower=0,upper=1>[nind, n_occ_minus_1] phi;
  matrix<lower=0,upper=1>[nind, n_occ_minus_1] psi;
  matrix<lower=0,upper=1>[nind, n_occasions]   p;

  for (i in 1:nind) {
    if (first[i] == 0) {
      for (t in 1:n_occ_minus_1) {
        phi[i, t] = 0;
        psi[i, t] = 0;
      }
      for (t in 1:n_occasions)
        p[i, t] = 0;
      continue;
    }

    for (t in 1:(first[i] - 1)) {
      if (t <= n_occ_minus_1) {
        phi[i, t] = 0;
        psi[i, t] = 0;
      }
      p[i, t] = 0;
    }

    p[i, 1] = 1;

    for (t in 2:n_occasions) {
      p[i, t] = inv_logit(alpha_p + alpha_t_p[t - 1] + alpha_yr_p[year[i]]);
    }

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
  alpha_phi ~ normal(1.0, 1.0);
  to_vector(alpha_yr_phi_z) ~ normal(0, 1);
  to_vector(alpha_stk_phi_z) ~ normal(0, 1);
  to_vector(alpha_t_phi_z) ~ normal(0, 1);
  sigma_alpha_stk_phi ~ exponential(2);
  sigma_alpha_t_phi ~ exponential(2);
  sigma_alpha_yr_phi ~ exponential(2);
  beta_date_phi ~ normal(0, 0.5);
  beta_injury_phi ~ normal(-0.5, 0.5);
  delta ~ dirichlet(alpha_injury);

  alpha_p ~ normal(0.5, 1.0);
  to_vector(alpha_t_p_z) ~ normal(0, 1);
  to_vector(alpha_yr_p_z) ~ normal(0, 1);
  sigma_alpha_t_p ~ exponential(2);
  sigma_alpha_yr_p ~ exponential(2);

  alpha_psi ~ normal(-2.5, 1.0);
  beta_date_psi ~ normal(0, 0.5);
  beta_t_psi ~ normal(1.0, 0.75);
  to_vector(alpha_t_psi_z) ~ normal(0, 1);
  sigma_alpha_t_psi ~ exponential(2);

  // Likelihood with proper marginalization
  for (i in 1:nind) {
    if (first[i] == 0) continue;

    int f = first[i];
    int l = last[i];
    
    // Check if individual exited
    int exited = 0;
    int exit_time = n_occasions + 1;
    for (t in (f + 1):n_occasions) {
      if (y[i, t] == 2) {
        exited = 1;
        exit_time = t;
        break;
      }
    }
    
    real lp = 0;
    
    if (exited == 1) {
      // CASE 1: Exit was observed
      // Individual survived up to exit_time, then exited
      
      for (t in (f + 1):exit_time) {
        if (t - 1 <= n_occ_minus_1) {
          lp += log(phi[i, t - 1]);  // Survived to t
        }
      }
      
      // Exited at exit_time
      if (exit_time - 1 <= n_occ_minus_1) {
        lp += log(psi[i, exit_time - 1]);
      }
      
      // Observations before exit
      for (t in (f + 1):(exit_time - 1)) {
        if (y[i, t] != -1) {
          // Must not have exited yet
          if (t - 1 <= n_occ_minus_1) {
            lp += log(1 - psi[i, t - 1]);
          }
          // Detection outcome
          if (y[i, t] == 1) {
            lp += log(p[i, t]);
          } else {
            lp += log(1 - p[i, t]);
          }
        }
      }
      
    } else {
      // CASE 2: No exit observed - need to marginalize
      // Build chi: P(never seen again | alive and in system at t)
      
      vector[n_occasions + 1] chi;
      chi[n_occasions + 1] = 1.0;  // Certain to not be seen after study
      
      for (t_rev in 1:n_occasions) {
        int t = n_occasions - t_rev + 1;
        real phi_t = (t <= n_occ_minus_1) ? phi[i, t] : 1.0;
        real psi_t = (t <= n_occ_minus_1) ? psi[i, t] : 0.0;
        real p_t = p[i, t];
        
        // Not detected again = (die) OR (survive AND exit undetected) OR (survive AND stay AND not detected AND not seen after)
        // Exit can be detected (y=2) or undetected (y=0), only undetected exits go into chi
        chi[t] = (1 - phi_t) + 
                 phi_t * psi_t * (1 - p_t) +  // Exit but not detected
                 phi_t * (1 - psi_t) * (1 - p_t) * chi[t + 1];  // Stay, not detected, never seen after
      }
      
      // Observations from first+1 to last
      for (t in (f + 1):l) {
        if (y[i, t] != -1 && t - 1 <= n_occ_minus_1) {
          lp += log(phi[i, t - 1]);      // Survived
          lp += log(1 - psi[i, t - 1]);  // Did not exit
          
          if (y[i, t] == 1) {
            lp += log(p[i, t]);
          } else {
            lp += log(1 - p[i, t]);
          }
        }
      }
      
      // Not seen after last detection
      if (l < n_occasions && l + 1 <= n_occasions + 1) {
        lp += log(chi[l + 1]);
      }
    }
    
    target += lp;
  }
}

generated quantities {
  array[nind, n_occasions] int y_rep;

  for (i in 1:nind) {
    int z = 1;  // 1=alive-in-system, 2=exited, 3=dead
    int exit_observed = 0;  // Track if we've observed an exit
    
    for (t in 1:n_occasions) {
      // State transitions (only if alive and haven't exited)
      if (t > 1 && z == 1 && t - 1 <= n_occ_minus_1) {
        int survive = bernoulli_rng(phi[i, t - 1]);
        if (survive == 1) {
          int exit_event = bernoulli_rng(psi[i, t - 1]);
          if (exit_event == 1) {
            z = 2;  // Fish has exited
          }
        } else {
          z = 3;  // Fish has died
        }
      }
      
      // Observations
      if (y[i, t] == -1 || exit_observed == 1) {
        // Either original data was masked, or we've observed exit and are masking
        y_rep[i, t] = -1;
      } else if (z == 1) {
        // Alive in system: may be detected
        y_rep[i, t] = bernoulli_rng(p[i, t]);
      } else if (z == 2) {
        // Exited: may observe exit (y=2) or just see non-detection (y=0)
        int detect_exit = bernoulli_rng(p[i, t]);
        if (detect_exit == 1) {
          y_rep[i, t] = 2;  // Observed exit
          exit_observed = 1;  // Mark that we've observed exit (mask future)
        } else {
          y_rep[i, t] = 0;  // Unobserved exit (looks like non-detection/death)
        }
      } else {
        // Dead (z == 3)
        y_rep[i, t] = 0;
      }
    }
  }
}
