// Based on models originally developed in chin-survival repo
// v4.3: extended from v4.2 to include date effects on injury
// v4.4: reverted harvest mortality (code 3) handling back to right-censoring.
//       Confirmed harvest events no longer contribute an explicit log(h[t]) mortality
//       term to the likelihood; the fixed empirical harvest rate vector h is no longer
//       used. Harvested individuals now accumulate phi/(1-psi)/detection terms up to
//       harvest_time-1 -> harvest_time, then drop out of the likelihood with no further
//       contribution (no detection or chi term at/after the harvest occasion).
// v4.5: added net_use (1/2 dummy) as an additive predictor of handling injury.
//       Category 2 (net used) gets a constant additive offset (beta_net_hndl) on the
//       handling-injury latent score relative to category 1 (baseline); proportional-odds
//       structure means this shifts all cumulative logits equally. Also added hook_gap effect
//       on hooking injuries, including interaction with fork length.

// === MULTISTATE DETECTION WITH PPCs ===
// Observation: 0 = none, 1 = system, 2 = terminal (live exit), 3 = confirmed harvest mortality
// Latent states used implicitly (no HMM): 1 = alive in system, 2 = exited alive, 3 = harvested


functions {
  int first_capture(array[] int y_i) {
    for (k in 1:size(y_i))
      if (y_i[k] == 1 || y_i[k] == 2 || y_i[k] == 3)
        return k;
    return 0;
  }
  int last_capture(array[] int y_i) {
    for (k_rev in 0:(size(y_i) - 1)) {
      int k = size(y_i) - k_rev;
      if (y_i[k] == 1 || y_i[k] == 2 || y_i[k] == 3)
        return k;
    }
    return 0;
  }
}

data {
  int<lower=0> nind;
  int<lower=2> n_occasions;
  array[nind, n_occasions] int<lower=-1,upper=3> y;
  int<lower=1> n_yr_proj;
  array[nind] int<lower=1,upper=n_yr_proj> yr_proj;
  int<lower=1> n_proj;
  array[nind] int<lower=1,upper=n_proj> proj;
  vector[nind] hook_gap_z;
  vector[nind] tag_date_z;
  vector[nind] fl_z;
  int<lower=2> n_injury;
  array[nind] int<lower=1,upper=n_injury> hook_injury;
  array[nind] int<lower=1,upper=n_injury> hndl_injury;
  vector[n_injury - 1] alpha_injury;            // shared between injury scores
  array[nind] int<lower=1,upper=2> sg_terminal; // 1 is baseline, 2 is high terminal detection prob
  array[nind] int<lower=1,upper=2> net_use;     // 1 = baseline (no net), 2 = net used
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
  matrix[n_proj, n_occ_minus_1] alpha_proj_t_psi_z;
  real<lower=0> sigma_alpha_proj_t_psi;
  vector[n_yr_proj] alpha_yr_proj_psi_z;
  real<lower=0> sigma_alpha_yr_proj_psi;
  real beta_date_psi;
  real beta_sg_terminal_psi;  // accounts for variability in individuals being detected exiting

  // injury submodel
  ordered[n_injury - 1] c_hook;    // cutpoints for hook injury
  ordered[n_injury - 1] c_hndl;    // cutpoints for handling injury
  real beta_gap_hook;                // effect of hook_gap_z on hook injury latent score
  real beta_fl_hook;                // effect of fl_z on hook injury latent score
  real beta_int_hook;               // interaction fl and gap on hook injury latent score
  real beta_fl_hndl;                // effect of fl_z on hndl injury latent score
  real beta_date_hook;                // effect of yday_z on hook injury latent score
  real beta_date_hndl;                // effect of yday_z on hndl injury latent score
  real beta_net_hndl;                  // additive effect of net use (category 2) on hndl injury latent score
  vector[n_proj] alpha_proj_hook_z;
  vector[n_proj] alpha_proj_hndl_z;
  real<lower=0> sigma_alpha_proj_hook;
  real<lower=0> sigma_alpha_proj_hndl;

  // date submodel
  vector[n_yr_proj] alpha_yr_proj_date_z;
  real<lower=0> sigma_alpha_yr_proj_date;
  real<lower=0> sigma_date;
 
  // fl submodel
  vector[n_yr_proj] alpha_yr_proj_fl_z;
  real<lower=0> sigma_alpha_yr_proj_fl; 
  real beta_date_fl;
  real<lower=0> sigma_fl;
}

transformed parameters {
  vector[n_yr_proj] alpha_yr_proj_phi = alpha_yr_proj_phi_z * sigma_alpha_yr_proj_phi;
  vector[n_occ_minus_1] alpha_t_phi = alpha_t_phi_z * sigma_alpha_t_phi; 
  vector[n_injury] delta_inj = append_row(rep_vector(0.0, 1), delta);

  matrix[n_yr_proj, n_occ_minus_1] alpha_yr_proj_t_p = alpha_yr_proj_t_p_z * sigma_alpha_yr_proj_t_p;

  vector[n_yr_proj] alpha_yr_proj_psi = alpha_yr_proj_psi_z * sigma_alpha_yr_proj_psi;
  matrix[n_proj, n_occ_minus_1] alpha_proj_t_psi = alpha_proj_t_psi_z * sigma_alpha_proj_t_psi;

  vector[n_proj] alpha_proj_hook = alpha_proj_hook_z * sigma_alpha_proj_hook;
  vector[n_proj] alpha_proj_hndl = alpha_proj_hndl_z * sigma_alpha_proj_hndl;
  vector[n_yr_proj] alpha_yr_proj_date = alpha_yr_proj_date_z * sigma_alpha_yr_proj_date;
  vector[n_yr_proj] alpha_yr_proj_fl = alpha_yr_proj_fl_z * sigma_alpha_yr_proj_fl;

  matrix<lower=0,upper=1>[nind, n_occ_minus_1] phi;
  matrix<lower=0,upper=1>[nind, n_occ_minus_1] psi;
  matrix<lower=0,upper=1>[nind, n_occasions] p;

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
                            alpha_yr_proj_psi[yr_proj[i]] + 
                            alpha_proj_t_psi[proj[i], t] +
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
  sigma_alpha_yr_proj_phi ~ exponential(1);
  beta_date_phi ~ normal(0, 0.5);
  beta_fl_phi ~ normal(0, 0.5);
  beta_hndl_injury_phi ~ normal(-0.5, 0.5);
  beta_hook_injury_phi ~ normal(-0.5, 0.5);
  delta ~ dirichlet(alpha_injury);

  // detection prob priors
  alpha_p ~ normal(0.25, 1.0);
  to_vector(alpha_yr_proj_t_p_z) ~ normal(0, 1);
  sigma_alpha_yr_proj_t_p ~ exponential(1);

  // exit prob priors
  alpha_psi ~ normal(-2.5, 1.0);
  beta_date_psi ~ normal(0, 0.5);
  beta_sg_terminal_psi ~ normal(0.25, 0.5);  
  to_vector(alpha_proj_t_psi_z) ~ normal(0, 1);
  sigma_alpha_proj_t_psi ~ exponential(1);
  to_vector(alpha_yr_proj_psi_z) ~ normal(0, 1);
  sigma_alpha_yr_proj_psi ~ exponential(1);

  // injury submodel priors
  c_hook ~ normal(to_vector({0.0, 1.1}), 1.0); // weakly informative prior consistent with greater frequency of lower injury scores
  c_hndl ~ normal(to_vector({0.0, 1.1}), 1.0);
  beta_fl_hook ~ normal(-0.25, 0.5); // weakly informative prior for hyp that fl neg cor with injury
  beta_gap_hook ~ normal(0.25, 0.5); // weakly informative prior for hyp that gap pos cor with injury
  beta_int_hook ~ normal(0, 0.5); // regularizing prior
  beta_fl_hndl ~ normal(-0.25, 0.5);
  beta_date_hook ~ normal(0, 0.5); // regularizing prior
  beta_date_hndl ~ normal(0, 0.5);
  beta_net_hndl ~ normal(0.25, 0.5);  // weakly informative prior for hyp that net pos cor with injury
  to_vector(alpha_proj_hook_z) ~ normal(0, 1);
  sigma_alpha_proj_hook ~ exponential(1);
  to_vector(alpha_proj_hndl_z) ~ normal(0, 1);
  sigma_alpha_proj_hndl ~ exponential(1);

  // date submodel priors
  to_vector(alpha_yr_proj_date_z) ~ normal(0, 1);
  sigma_alpha_yr_proj_date ~ exponential(1);
  sigma_date ~ exponential(1);

  // fl submodel priors
  to_vector(alpha_yr_proj_fl_z) ~ normal(0, 1);
  sigma_alpha_yr_proj_fl ~ exponential(1);
  beta_date_fl ~ normal(0.25, 0.5);
  sigma_fl ~ exponential(1);

  // Likelihood with proper marginalization
  for (i in 1:nind) {
    
    // injury submodels
    hook_injury[i] ~ ordered_logistic(beta_date_hook * tag_date_z[i] + 
                                      beta_fl_hook * fl_z[i] + 
                                      beta_gap_hook * hook_gap_z[i] + 
                                      beta_int_hook * fl_z[i] * hook_gap_z[i] + 
                                      alpha_proj_hook[proj[i]], 
                                      c_hook);
    hndl_injury[i] ~ ordered_logistic(beta_date_hndl * tag_date_z[i] + 
                                      beta_fl_hndl * fl_z[i] + 
                                      beta_net_hndl * (net_use[i] - 1) +
                                      alpha_proj_hndl[proj[i]], 
                                      c_hndl);

    // fl submodel
    fl_z[i] ~ normal(beta_date_fl * tag_date_z[i] + alpha_yr_proj_fl[yr_proj[i]], sigma_fl);

    // date submodel
    tag_date_z[i] ~ normal(alpha_yr_proj_date[yr_proj[i]], sigma_date);

    if (first[i] == 0) continue;

    int f = first[i];
    int l = last[i];
    
    // Check if individual exited alive (code 2 only; harvest=3 handled separately)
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
    
    // Check if individual had a confirmed harvest (code 3)
    int harvested = 0;
    int harvest_time = n_occasions + 1;
    for (t in (f + 1):n_occasions) {
      if (y[i, t] == 3) {
        harvested = 1;
        harvest_time = t;
        break;
      }
    }
    
    if (harvested == 1) {
      // CASE 0: Confirmed harvest mortality (right-censored)
      // Fish survived and did not exit alive in all intervals before harvest_time.
      // No mortality density is assigned to the harvest event itself: the individual
      // simply contributes phi and (1-psi) terms through the interval in which it was
      // harvested, then drops out of the likelihood (right-censored). No detection or
      // chi term is included at or after the harvest occasion.
      for (t in (f + 1):(harvest_time - 1)) {
        lp += log(phi[i, t - 1]);
        lp += log(1 - psi[i, t - 1]);
        if (y[i, t] != -1) {
          if (y[i, t] == 1) {
            lp += log(p[i, t]);
          } else {
            lp += log(1 - p[i, t]);
          }
        }
      }
      // Interval leading to harvest: survived and did not exit; right-censored thereafter
      lp += log(phi[i, harvest_time - 1]);
      lp += log(1 - psi[i, harvest_time - 1]); // harvest and live exit are competing outcomes
      
    } else if (exited == 1) {
      // CASE 1: Live exit was observed
      // State is fully known: alive-in-system from f to exit_time-1, exited at exit_time.
      // Accumulate phi, (1-psi), and detection terms in a single pass.
      
      for (t in (f + 1):(exit_time - 1)) {
        // Interval t-1 -> t: survived and did not exit
        lp += log(phi[i, t - 1]);
        lp += log(1 - psi[i, t - 1]);
        // Detection at t: only skip observation term if receiver was absent;
        // survival and non-exit are known regardless of masking
        if (y[i, t] != -1) {
          if (y[i, t] == 1) {
            lp += log(p[i, t]);
          } else {
            lp += log(1 - p[i, t]);
          }
        }
      }
      
      // Interval exit_time-1 -> exit_time: survived and exited, exit detected
      lp += log(phi[i, exit_time - 1]);
      lp += log(psi[i, exit_time - 1]);
      lp += log(p[i, exit_time]);
      
    } else {
      // CASE 2: No exit observed - need to marginalize
      // Build chi: P(never seen again | alive and in system at t)
      
      vector[n_occasions + 1] chi;
      chi[n_occasions + 1] = 1.0;
      chi[n_occasions] = 1.0;  // study ends; certain non-observation after this
      for (t_rev in 1:n_occ_minus_1) {
        int t = n_occasions - t_rev;
        chi[t] = (1 - phi[i, t]) +
                 phi[i, t] * psi[i, t] * (1 - p[i, t + 1]) +
                 phi[i, t] * (1 - psi[i, t]) * (1 - p[i, t + 1]) * chi[t + 1];
      }
      
      // Observations from first+1 to last
      // The individual is known to be alive-in-system at l (detected there),
      // so survival and non-exit must have occurred over every interval,
      // regardless of whether the receiver was present at intermediate occasions.
      for (t in (f + 1):l) {
        // State terms: always accumulated (state is known from bracketing detections)
        lp += log(phi[i, t - 1]);      // Survived interval t-1 -> t
        lp += log(1 - psi[i, t - 1]);  // Did not exit over interval t-1 -> t
        // Detection term: only when receiver was present
        if (y[i, t] != -1) {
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
    if (first[i] == 0) {
      for (t in 1:n_occasions) y_rep[i, t] = -1;
      continue;
    }
  
    int f = first[i];
    int z = 1;           // 1=alive in system, 2=exited alive, 3=harvested/dead
    int exit_observed = 0;
  
    // Mask pre-release occasions
    for (t in 1:(f - 1)) y_rep[i, t] = -1;
  
    // Condition on release at f
    y_rep[i, f] = 1;
  
    for (t in (f + 1):n_occasions) {
      if (z == 1) {
        int survive = bernoulli_rng(phi[i, t - 1]);
        if (survive == 1) {
          int exit_event = bernoulli_rng(psi[i, t - 1]);
          if (exit_event == 1) z = 2;
        } else {
          z = 3;
        }
      }
      
      if (exit_observed == 1) {
        y_rep[i, t] = -1;
      } else if (z == 1) {
        y_rep[i, t] = bernoulli_rng(p[i, t]);
      } else if (z == 2) {
        int detect_exit = bernoulli_rng(p[i, t]);
        if (detect_exit == 1) {
          y_rep[i, t] = 2;
          exit_observed = 1;
        } else {
          y_rep[i, t] = 0;
        }
      } else {
        // z == 3: dead (natural mortality or harvest) -- not detected
        y_rep[i, t] = 0;
      }
    }
  }
}
