// Based on models originally developed in chin-survival repo
// v3.4: Fixed alpha_t_p indexing (occasions 2+ only) and tuned priors

// Note HMM required to model exits stochastically; as is undetected exits will bias survival
// and exit rate downward if these are undetected; likely not an issue given time scales of interest 

// === MULTISTATE DETECTION WITH PPCs ===
// Observation: 0 = none, 1 = system, 2 = terminal (exit or known mortality)
// Latent states used implicitly (no HMM): 1 = alive in system, 2 = exited

// Extends from 3.4 but includes two injury scores (handling and hooking)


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
  int<lower=1> n_yr_proj;
  array[nind] int<lower=1,upper=n_yr_proj> yr_proj;
  vector[nind] tag_date_z;
  vector[nind] fl_z;
  int<lower=2> n_injury;
  array[nind] int<lower=1,upper=n_injury> hook_injury;
  array[nind] int<lower=1,upper=n_injury> hndl_injury;
  vector[n_injury - 1] alpha_injury;            // shared between injury scores
  array[nind] int<lower=1,upper=2> sg_terminal; // 1 is baseline, 2 is high terminal detection prob
}

transformed data {
  int n_occ_minus_1 = n_occasions - 1;
  array[nind] int<lower=0,upper=n_occasions> first;
  array[nind] int<lower=0,upper=n_occasions> last;

  for (i in 1:nind)
    first[i] = first_capture(y[i]);
  for (i in 1:nind)
    last[i] = last_capture(y[i]);
}

parameters {
  // survival
  real alpha_phi;
  vector[n_occ_minus_1] alpha_t_phi_z;
  real<lower=0> sigma_alpha_t_phi;
  vector[n_yr_proj] alpha_yr_proj_phi_z;
  real<lower=0> sigma_alpha_yr_proj_phi;
  real beta_date_phi;
  real beta_fl_phi;
  real beta_hook_injury_phi;
  real beta_hndl_injury_phi;
  simplex[n_injury - 1] delta;

  // detection probability
  real alpha_p;
  matrix[n_yr_proj, n_occ_minus_1] alpha_yr_proj_t_p_z;      // Year_project/time intercepts for p
  real<lower=0> sigma_alpha_yr_proj_t_p;

  // exit probability
  real alpha_psi;
  vector[n_occ_minus_1] alpha_t_psi_z;
  real<lower=0> sigma_alpha_t_psi; 
  vector[n_yr_proj] alpha_yr_proj_psi_z;
  real<lower=0> sigma_alpha_yr_proj_psi;
  real beta_date_psi;
  real beta_sg_terminal_psi;  // accounts for variability in individuals being detected exiting
}

transformed parameters {
  vector[n_yr_proj] alpha_yr_proj_phi = alpha_yr_proj_phi_z * sigma_alpha_yr_proj_phi;
  vector[n_occ_minus_1] alpha_t_phi = alpha_t_phi_z * sigma_alpha_t_phi; 
  vector[n_injury] delta_inj = append_row(rep_vector(0.0, 1), delta);


  matrix[n_yr_proj, n_occ_minus_1] alpha_yr_proj_t_p = alpha_yr_proj_t_p_z * sigma_alpha_yr_proj_t_p;

  vector[n_yr_proj] alpha_yr_proj_psi = alpha_yr_proj_psi_z * sigma_alpha_yr_proj_psi;
  vector[n_occ_minus_1] alpha_t_psi = alpha_t_psi_z * sigma_alpha_t_psi;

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
      p[i, t] = inv_logit(alpha_p + alpha_yr_proj_t_p[yr_proj[i], t - 1]);
    }

    for (t in first[i]:n_occ_minus_1) {
      phi[i, t] = inv_logit(alpha_phi + 
                            alpha_yr_proj_phi[yr_proj[i]] + alpha_t_phi[t] +
                            beta_date_phi * tag_date_z[i] +
                            beta_fl_phi * fl_z[i] +
                            beta_hook_injury_phi * sum(delta_inj[1:hook_injury[i]]) +
                            beta_hndl_injury_phi * sum(delta_inj[1:hndl_injury[i]]));

      real sg_terminal_psi = (sg_terminal[i] == 2) ? beta_sg_terminal_psi : 0.0;

      psi[i, t] = inv_logit(alpha_psi + 
                            alpha_yr_proj_psi[yr_proj[i]] + alpha_t_psi[t] +
                            sg_terminal_psi +
                            beta_date_psi * tag_date_z[i]);
    }
  }
}

model {
  // survival priors
  alpha_phi ~ normal(1.5, 1);
  to_vector(alpha_yr_proj_phi_z) ~ normal(0, 1);
  to_vector(alpha_t_phi_z) ~ normal(0, 1);
  sigma_alpha_t_phi ~ exponential(1);
  sigma_alpha_yr_proj_phi ~ exponential(2);
  beta_date_phi ~ normal(0, 0.5);
  beta_fl_phi ~ normal(0, 0.5);
  beta_hndl_injury_phi ~ normal(-0.5, 0.5);
  beta_hook_injury_phi ~ normal(-0.5, 0.5);
  delta ~ dirichlet(alpha_injury);

  // detection prob priors
  alpha_p ~ normal(0.5, 1.0);
  to_vector(alpha_yr_proj_t_p_z) ~ normal(0, 1);
  sigma_alpha_yr_proj_t_p ~ exponential(1);

  // exit prob priors
  alpha_psi ~ normal(-2.5, 1.0);
  beta_date_psi ~ normal(0, 0.5);
  beta_sg_terminal_psi ~ normal(0.25, 0.5);  
  to_vector(alpha_t_psi_z) ~ normal(0, 1);
  sigma_alpha_t_psi ~ exponential(1);
  to_vector(alpha_yr_proj_psi_z) ~ normal(0, 1);
  sigma_alpha_yr_proj_psi ~ exponential(1);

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
        lp += log(p[i, exit_time]); 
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
