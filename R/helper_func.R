## HELPER FUNCTIONS

ord_logistic_probs <- function(mu, cuts) {
  cum_p <- c(plogis(cuts - mu), 1)
  diff(c(0, cum_p))
}


# Ordered-logistic category probabilities, vectorized over draws.
# eta: length n_draws; cuts: n_draws x (K - 1). Returns n_draws x K.
# Matches Stan's ordered_logistic: P(Y > k) = inv_logit(eta - c_k).
ord_probs_vec <- function(eta, cuts) {
  K <- ncol(cuts) + 1
  aug <- cbind(1, plogis(eta - cuts), 0)
  aug[, 1:K, drop = FALSE] - aug[, 2:(K + 1), drop = FALSE]
}

# Reference: direct effects only
interval_phi <- function(draws_in, det_dat_in,
                         fl = 0, date_z = 0, hook_eff, hndl_eff) {
  n_draws <- nrow(draws_in)
  n_occ_minus_1 <- det_dat_in %>% 
    select(starts_with("det_")) %>% 
    ncol() - 1
  
  alpha_phi_draws <- as.vector(draws_in[, "alpha_phi"])
  alpha_t_phi_draws <- as.matrix(
    draws_in[, paste0("alpha_t_phi[", seq_len(n_occ_minus_1), "]")])
  beta_date_phi_draws <- as.vector(draws_in[, "beta_date_phi"])
  beta_fl_phi_draws <- as.vector(draws_in[, "beta_fl_phi"])
  beta_hook_inj_draws <- as.vector(draws_in[, "beta_hook_injury_phi"])
  beta_hndl_inj_draws <- as.vector(draws_in[, "beta_hndl_injury_phi"])
  
  phi_mat <- matrix(NA, nrow = n_draws, ncol = n_occ_minus_1)
  for (t in seq_len(n_occ_minus_1)) {
    phi_mat[, t] <- plogis(
      alpha_phi_draws +
        alpha_t_phi_draws[, t] +
        beta_date_phi_draws * date_z +
        beta_fl_phi_draws * fl +
        beta_hook_inj_draws * hook_eff +
        beta_hndl_inj_draws * hndl_eff
    )
  }
  phi_mat
}

# General implied-injury function: jointly marginalises over hook and handling 
# injury given fl, date, net use, and hook gap.
interval_phi_implied <- function(draws_in, det_dat_in,
                                 fl = NULL, date_z = 0, net_val = NULL,
                                 hooksize_z = 0,
                                 yr_proj = NA_integer_) {
  
  n_occ_minus_1 <- det_dat_in %>%
    select(starts_with("det_")) %>%
    ncol() - 1
  n_int <- n_occ_minus_1
  n_draws <- nrow(draws_in)
  n_injury <- length(unique(det_dat_in$hook_inj))
  
  # Coerce to a plain numeric matrix. A posterior::draws_matrix keeps dimensions when
  # indexed (x[d, ] is 1 x n, not a vector), which turns outer() output into a 3-D array.
  draws_in <- matrix(as.numeric(draws_in), nrow = n_draws,
                     dimnames = list(NULL, colnames(draws_in)))
  
  beta_date_hook_draws <-as.vector(draws_in[, "beta_date_hook"])
  beta_date_hndl_draws <- as.vector(draws_in[, "beta_date_hndl"])
  beta_date_fl_draws <- as.vector(draws_in[, "beta_date_fl"])
  beta_fl_hook_draws <- as.vector(draws_in[, "beta_fl_hook"])
  beta_fl_hndl_draws <- as.vector(draws_in[, "beta_fl_hndl"])
  beta_hooksize_hook_draws <- as.vector(draws_in[, "beta_gap_hook_within"])
  beta_fl_hooksize_hook_draws <- as.vector(draws_in[, "beta_int_hook"])
  beta_net_hndl_draws <- as.vector(draws_in[, "beta_net_hndl_within"])
  c_hook_draws <- as.matrix(
    draws_in[, paste0("c_hook[", seq_len(n_injury - 1), "]")])
  c_hndl_draws <- as.matrix(
    draws_in[, paste0("c_hndl[", seq_len(n_injury - 1), "]")])
  
  alpha_phi_draws <- as.vector(draws_in[, "alpha_phi"])
  alpha_t_phi_draws <- as.matrix(
    draws_in[, paste0("alpha_t_phi[", seq_len(n_int), "]")])
  beta_date_phi_draws <- as.vector(draws_in[, "beta_date_phi"])
  beta_fl_phi_draws   <- as.vector(draws_in[, "beta_fl_phi"])
  beta_hook_inj_draws <- as.vector(draws_in[, "beta_hook_injury_phi"])
  beta_hndl_inj_draws <- as.vector(draws_in[, "beta_hndl_injury_phi"])
  
  yr_proj_d <- if (is.null(yr_proj) || is.na(yr_proj)) {
    rep(0, n_draws)
  } else {
    as.vector(draws_in[, paste0("alpha_yr_proj_phi[", yr_proj, "]")])
  }
  
  # FL per draw:
  #  - fl = NULL: typical FL given date (date -> FL link on); 0 when date_z = 0
  #  - fl numeric: FL set by intervention (date -> FL link cut)
  fl_d <- if (is.null(fl)) beta_date_fl_draws * date_z else rep_len(fl, n_draws)
  
  
  # net use accounting for among project variability (not necessary for 
  # hook_gap because centered globally)
  m_net <- mean(det_dat_in$net_use_n)
  beta_net_btw_draws <- as.vector(draws_in[, "beta_net_hndl_between"])
  if (is.null(net_val)) net_val <- m_net      # default = average-net-use fish
  
  delta_draws <- as.matrix(
    draws_in[, paste0("delta[", seq_len(n_injury - 1), "]")]
  )
  cum_delta_draws <- matrix(0, nrow = n_draws, ncol = n_injury)
  for (k in 2:n_injury) {
    cum_delta_draws[, k] <- rowSums(delta_draws[, seq_len(k - 1), drop = FALSE])
  }
  
  # all (hook, handling) injury combinations
  combo <- expand.grid(h = seq_len(n_injury), j = seq_len(n_injury))
  
  phi_mat  <- matrix(0, nrow = n_draws, ncol = n_int)  # survivor-weighted interval phi
  cum_surv <- matrix(0, nrow = n_draws, ncol = n_int)  # injury-averaged cumulative survival
  
  for (d in seq_len(n_draws)) {
    fl_i <- fl_d[d]
    
    # injury mix at release
    p_hook <- ord_logistic_probs(
      beta_date_hook_draws[d] * date_z +
        beta_fl_hook_draws[d] * fl_i +
        beta_hooksize_hook_draws[d] * hooksize_z +
        beta_fl_hooksize_hook_draws[d] * hooksize_z * fl_i,
      c_hook_draws[d, ]
    )
    p_hndl <- ord_logistic_probs(
      beta_date_hndl_draws[d] * date_z +
        beta_fl_hndl_draws[d] * fl_i +
        beta_net_hndl_draws[d] * (net_val - m_net) +     # within-project deviation
        beta_net_btw_draws[d] * m_net,                   # between-project term
      c_hndl_draws[d, ]
    )
    w <- p_hook[combo$h] * p_hndl[combo$j] # length n_injury^2, sums to 1
    
    # phi for every injury combination (rows) x interval (cols)
    eta_c <- alpha_phi_draws[d] +
      yr_proj_d[d] +
      beta_date_phi_draws[d] * date_z +
      beta_fl_phi_draws[d] * fl_i +
      beta_hook_inj_draws[d] * cum_delta_draws[d, combo$h] +
      beta_hndl_inj_draws[d] * cum_delta_draws[d, combo$j]
    phi_c <- plogis(
      outer(as.vector(eta_c), as.vector(alpha_t_phi_draws[d, ]), "+")
    )
    
    # cumulative survival for every combination, then average
    S_c <- phi_c
    if (n_int > 1) for (t in 2:n_int) S_c[, t] <- S_c[, t - 1] * phi_c[, t]
    S <- colSums(w * S_c)
    
    phi_mat[d, ] <- S / c(1, S[-n_int])# = survivor-weighted mean phi
  }
  
  phi_mat
}


# Collapse interval-wise phi to a single point + 90% interval
# at the penultimate occasion (excludes final interval, where
# phi is confounded with p)
cum_surv_penultimate <- function(phi_mat, label = NULL, summarize = TRUE) {
  cum_mat <- cbind(
    rep(1, nrow(phi_mat)),
    t(apply(phi_mat, 1, cumprod))
  )
  penultimate_col <- ncol(cum_mat) - 1
  penultimate_draws <- cum_mat[, penultimate_col] 
  if (summarize == TRUE) {
    data.frame(
      label = label,
      median = median(penultimate_draws),
      lower_90 = HPDI(penultimate_draws, prob = 0.9)[1],
      upper_90 = HPDI(penultimate_draws, prob = 0.9)[2]
    )
  } else if (summarize == FALSE) {
    penultimate_draws
  }
}

cum_surv_difference <- function(phi_mat1, phi_mat2, label = NULL) {
  cs1 <- cum_surv_penultimate(phi_mat1, summarize = FALSE)
  cs2 <- cum_surv_penultimate(phi_mat2, summarize = FALSE)
  
  cs_diff <- cs1 -  cs2
  
  data.frame(
    label = label,
    median = median(cs_diff),
    lower_90 = HPDI(cs_diff, prob = 0.9)[1],
    upper_90 = HPDI(cs_diff, prob = 0.9)[2]
  )
}

get1 <- function(nm) unname(as.vector(draws_mat[, nm]))
getm <- function(prefix, idx) {
  unname(draws_mat[, paste0(prefix, "[", idx, "]"), drop = FALSE])
}


# Marginalised over cutpoint uncertainty; exclude year-project intercepts
build_fl_probs <- function(beta_draws, cuts_draws, fl_seq) {
  # Returns long data frame: fl_z × category → median + 90% CI
  prob_calcs <- array(NA, dim = c(n_draws, length(fl_seq), n_injury))
  
  for (i in seq_along(fl_seq)) {
    mu <- beta_draws * fl_seq[i]   # n_draws-length vector
    for (d in seq_len(n_draws)) {
      prob_calcs[d, i, ] <- ord_logistic_probs(mu[d], cuts_draws[d, ])
    }
  }
  
  do.call(rbind, lapply(seq_len(n_injury), function(k) {
    data.frame(
      fl_z = fl_seq,
      category = k,
      median = apply(prob_calcs[, , k], 2, median),
      lower_90 = apply(prob_calcs[, , k], 2, function(x) HPDI(x, prob = 0.9)[1]),
      upper_90 = apply(prob_calcs[, , k], 2, function(x) HPDI(x, prob = 0.9)[2])
    )
  }))
}
