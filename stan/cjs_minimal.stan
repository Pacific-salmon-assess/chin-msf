// MINIMAL CJS MODEL FOR DEBUGGING
// No exits, no injury effects, just survival and detection

functions {
  int first_capture(array[] int y_i) {
    for (k in 1:size(y_i))
      if (y_i[k] == 1)
        return k;
    return 0;
  }
  int last_capture(array[] int y_i) {
    for (k_rev in 0:(size(y_i) - 1)) {
      int k = size(y_i) - k_rev;
      if (y_i[k] == 1)
        return k;
    }
    return 0;
  }
}

data {
  int<lower=0> nind;
  int<lower=2> n_occasions;
  array[nind, n_occasions] int<lower=0,upper=1> y;  // Simple: 0 or 1 only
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
  real alpha_phi;  // Survival intercept
  real alpha_p;    // Detection intercept
}

transformed parameters {
  real<lower=0,upper=1> phi = inv_logit(alpha_phi);
  real<lower=0,upper=1> p = inv_logit(alpha_p);
}

model {
  // Priors
  alpha_phi ~ normal(1, 1);
  alpha_p ~ normal(0, 1);

  // Likelihood - CORRECT CJS formulation
  for (i in 1:nind) {
    if (first[i] == 0) continue;
    
    int f = first[i];
    int l = last[i];
    
    // Probability alive and in study at each occasion
    vector[n_occasions + 1] chi;  // chi[t] = P(not seen again after t-1 | alive at t-1)
    
    // Work backwards from end
    chi[n_occasions + 1] = 1.0;  // Certain to not be seen after study ends
    for (t_rev in 1:n_occasions) {
      int t = n_occasions - t_rev + 1;
      // Not seen again = die OR (survive AND not detected AND not seen after)
      chi[t] = (1 - phi) + phi * (1 - p) * chi[t + 1];
    }
    
    // Build likelihood
    real lp = 0;
    
    // Observations from first+1 to last
    for (t in (f + 1):l) {
      // Survived to t, detected or not
      lp += log(phi);
      if (y[i, t] == 1) {
        lp += log(p);
      } else {
        lp += log(1 - p);
      }
    }
    
    // After last detection: not seen again
    if (l < n_occasions) {
      lp += log(chi[l + 1]);
    }
    
    target += lp;
  }
}

generated quantities {
  array[nind, n_occasions] int y_rep;

  for (i in 1:nind) {
    int alive = 1;
    for (t in 1:n_occasions) {
      if (t == 1) {
        y_rep[i, t] = 1;  // Always detected at release
      } else if (alive == 1) {
        // Survival
        alive = bernoulli_rng(phi);
        if (alive == 1) {
          y_rep[i, t] = bernoulli_rng(p);
        } else {
          y_rep[i, t] = 0;
        }
      } else {
        y_rep[i, t] = 0;
      }
    }
  }
}
