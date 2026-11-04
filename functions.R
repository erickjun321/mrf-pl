################################## FUNCTIONS ###################################

# 1. MAXIMUM LIKELIHOOD ESTIMATION
# ------------------------------------------------------------------------------

# Count total mismatched adjacent pairs M(z) across all interaction directions
count_mismatches <- function(Z, mrfi_obj = mrfi(max_norm = 1)) {
  dims <- dim(Z)
  R_positions <- mrfi_obj
  mismatches <- 0
  
  for (r_idx in 1:length(R_positions)) {
    r_vec <- R_positions[[r_idx]]
    rx <- r_vec[[1]][1]; ry <- r_vec[[1]][2]
    
    for (row in 1:dims[1]) {
      for (col in 1:dims[2]) {
        target_row <- row + rx
        target_col <- col + ry
        
        # Ensure neighbor is within lattice bounds
        if (target_row >= 1 && target_row <= dims[1] && 
            target_col >= 1 && target_col <= dims[2]) {
          if (Z[row, col] != Z[target_row, target_col]) {
            mismatches <- mismatches + 1
          }}}}
  }
  return(mismatches)
}

fit_mle_onepar <- function(Z, mrfi_obj = mrfi(max_norm = 1), phi_true = 0.4, optim_m = "BFGS") {
  dims <- dim(Z)
  n_pixels <- prod(dims)
  
  if (n_pixels > 25) stop("Lattice size > 5x5 is too large for exact ML.")
  
  # 1. Count observed mismatches M(z)
  M_obs <- count_mismatches(Z, mrfi_obj)
  
  # 2. Generate all 2^N state configurations
  all_states_mat <- as.matrix(expand.grid(rep(list(c(0, 1)), n_pixels)))
  
  # 3. Pre-compute mismatch counts M(z') for all configurations
  M_all <- apply(all_states_mat, 1, function(row) {
    grid_state <- matrix(row, nrow = dims[1], ncol = dims[2])
    count_mismatches(grid_state, mrfi_obj)
  })
  
  # 4. Negative Log-Likelihood Function (with max-shift for numerical stability in optim)
  neg_log_lik <- function(phi) {
    log_w <- phi * M_all
    max_w <- max(log_w)
    log_zeta <- max_w + log(sum(exp(log_w - max_w)))
    log_L <- (phi * M_obs) - log_zeta
    return(-log_L)
  }
  
  # 5. Optimize over phi to find MLE
  opt <- optim(par = 0.0, fn = neg_log_lik, method = optim_m)
  phi_mle <- opt$par
  llike   <- -opt$value
  llike_t <- -neg_log_lik(phi_true)
  
  # Construct mrf2d theta array at MLE
  R_len <- length(mrfi_obj)
  theta_mle <- array(0, dim = c(2, 2, R_len))
  for (r in 1:R_len) {
    theta_mle[1, 2, r] <- phi_mle
    theta_mle[2, 1, r] <- phi_mle
  }
  
  # -------------------------------------------------------------
  # A. EVALUATION AT MLE (for Fisher Information & Wald Test)
  # -------------------------------------------------------------
  exp_w_mle   <- exp(phi_mle * M_all)
  zeta_mle    <- sum(exp_w_mle)
  E_M_mle     <- sum(exp_w_mle * M_all) / zeta_mle
  E_M2_mle    <- sum(exp_w_mle * (M_all^2)) / zeta_mle
  If_mle      <- E_M2_mle - (E_M_mle^2)  # Fisher Info at phi_hat
  
  # Wald Statistic: W = (phi_hat - phi_0)^2 * I(phi_hat)
  W_stat <- ((phi_mle - phi_true)^2) * If_mle
  p_wald <- pchisq(q = W_stat, df = 1, lower.tail = FALSE)
  
  # Likelihood Ratio Statistic: LR = 2 * (l(phi_hat) - l(phi_0))
  LR_stat <- 2 * (llike - llike_t)
  p_LR    <- pchisq(q = LR_stat, df = 1, lower.tail = FALSE)
  
  # -------------------------------------------------------------
  # B. EVALUATION AT NULL (phi_true) (for Score / Rao Test)
  # -------------------------------------------------------------
  exp_w_null  <- exp(phi_true * M_all)
  zeta_null   <- sum(exp_w_null)
  E_M_null    <- sum(exp_w_null * M_all) / zeta_null
  E_M2_null   <- sum(exp_w_null * (M_all^2)) / zeta_null
  If_null     <- E_M2_null - (E_M_null^2) # Fisher Info at phi_0
  
  score_null  <- M_obs - E_M_null          # Score S(phi_0)
  
  # Score Statistic: LM = S(phi_0)^2 / I(phi_0)
  LM_stat <- (score_null^2) / If_null
  p_score <- pchisq(q = LM_stat, df = 1, lower.tail = FALSE)
  
  # RETURN RESULTS
  # -------------------------------------------------------------
  return(list(phi_mle = phi_mle, theta = theta_mle,
    mismatches_observed = M_obs,
    loglik_mle = llike, loglik_null = llike_t,
    Fisher_Info_mle = If_mle, Fisher_Info_null = If_null,
    Wald = p_wald, LR = p_LR, Score = p_score))
}

score_fisher_onepar <- function(Z, phi, mrfi_obj = mrfi(max_norm = 1)){
  dims <- dim(Z); n_pixels <- prod(dims)
  
  if (n_pixels > 25) stop("Lattice size > 5x5 is too large for ML.")
  
  # 1. Count observed mismatches M(z)
  M_obs <- count_mismatches(Z, mrfi_obj)
  
  # 2. Generate all 2^N state configurations
  all_states_mat <- as.matrix(expand.grid(rep(list(c(0, 1)), n_pixels)))
  
  # 3. Pre-compute mismatch counts M(z') for all configurations
  M_all <- apply(all_states_mat, 1, function(row) {
    grid_state <- matrix(row, nrow = dims[1], ncol = dims[2])
    count_mismatches(grid_state, mrfi_obj)
  })
  
  # 4. Direct log-weights and partition function evaluation
  log_weights  <- phi * M_all
  exp_weights  <- exp(log_weights)
  zeta         <- sum(exp_weights)
  
  # 5. Theoretical Moments under phi
  first_moment  <- sum(exp_weights * M_all) / zeta
  second_moment <- sum(exp_weights * (M_all^2)) / zeta
  
  # 6. Score and Fisher Information
  score <- M_obs - first_moment
  If    <- second_moment - (first_moment^2)
  
  return(list(M_obs = M_obs, first_moment = first_moment,
    score = score, If = If
  ))
}

#fit_mple_naive_tests <- function(Z, mrfi_obj = mrfi(max_norm = 1), phi_null = 0.0, optim_m = "BFGS") {
  # 1. Enforce 2D matrix structure to guarantee non-NULL dimensions
  Z_mat <- as.matrix(Z)
  dims  <- dim(Z_mat)
  nr    <- dims[1]
  nc    <- dims[2]
  n_pixels <- nr * nc
  
  if (n_pixels == 0) stop("Input lattice grid Z is empty.")
  
  get_idx <- function(r, c) (c - 1) * nr + r
  z_vec   <- as.vector(Z_mat)
  
  # 2. Extract relative positions robustly from S4 mrfi object
  rel_positions  <- as.list(mrfi_obj)
  neighbors_list <- vector("list", n_pixels)
  
  for (i in seq_len(n_pixels)) {
    r <- (i - 1) %% nr + 1
    c <- (i - 1) %/% nr + 1
    
    nb_i <- integer(0)
    for (k in seq_along(rel_positions)) {
      shift <- rel_positions[[k]]
      tr <- r + shift[1]
      tc <- c + shift[2]
      
      if (tr >= 1 && tr <= nr && tc >= 1 && tc <= nc) {
        nb_i <- c(nb_i, get_idx(tr, tc))
      }
    }
    neighbors_list[[i]] <- nb_i
  }
  
  # 3. Compute neighbor counts (d_i) and mismatches (m_i) using seq_len
  d_i <- sapply(neighbors_list, length)
  m_i <- sapply(seq_len(n_pixels), function(i) {
    nb <- neighbors_list[[i]]
    if (length(nb) == 0) return(0)
    sum(z_vec[i] != z_vec[nb])
  })
  
  # 4. Vectorized Naive Pseudo-log-likelihood l_PL(phi)
  log_PL <- function(phi) {
    valid <- d_i > 0
    if (!any(valid)) return(0)
    
    m <- m_i[valid]
    d <- d_i[valid]
    
    log_p <- phi * m - log(exp(phi * m) + exp(phi * (d - m)))
    return(sum(log_p))
  }
  
  neg_log_PL <- function(phi) -log_PL(phi)
  
  # 5. Naive Pseudo-Score function S_PL(phi)
  score_PL <- function(phi) {
    valid <- d_i > 0
    m <- m_i[valid]
    d <- d_i[valid]
    
    denom <- exp(phi * m) + exp(phi * (d - m))
    e_cond <- (m * exp(phi * m) + (d - m) * exp(phi * (d - m))) / denom
    return(sum(m - e_cond))
  }
  
  # 6. Naive Observed Fisher Information I_PL(phi)
  fisher_PL <- function(phi) {
    valid <- d_i > 0
    m <- m_i[valid]
    d <- d_i[valid]
    
    denom <- (exp(phi * m) + exp(phi * (d - m)))^2
    num   <- ((d - 2 * m)^2) * exp(phi * d)
    return(sum(num / denom))
  }
  
  # 7. Optimize for MPLE (phi_hat)
  opt <- optim(par = 0.0, fn = neg_log_PL, method = optim_m)
  phi_mple <- opt$par
  
  l_PL_mple <- log_PL(phi_mple)
  l_PL_null <- log_PL(phi_null)
  
  I_PL_mple <- fisher_PL(phi_mple)
  I_PL_null <- fisher_PL(phi_null)
  S_PL_null <- score_PL(phi_null)
  
  # 8. Compute Test Statistics
  stat_PLRT  <- 2 * (l_PL_mple - l_PL_null)
  stat_Wald  <- ((phi_mple - phi_null)^2) * I_PL_mple
  stat_Score <- (S_PL_null^2) / I_PL_null
  
  return(list(
    phi_mple = phi_mple,
    log_PL_mple = l_PL_mple,
    log_PL_null = l_PL_null,
    I_PL_mple = I_PL_mple,
    I_PL_null = I_PL_null,
    S_PL_null = S_PL_null,
    tests = list(
      Naive_PLRT  = list(stat = stat_PLRT,  p_value = pchisq(stat_PLRT,  df = 1, lower.tail = FALSE)),
      Naive_Wald  = list(stat = stat_Wald,  p_value = pchisq(stat_Wald,  df = 1, lower.tail = FALSE)),
      Naive_Score = list(stat = stat_Score, p_value = pchisq(stat_Score, df = 1, lower.tail = FALSE))
    )
  ))
}



fit_mple_calibrated_tests <- function(Z, mrfi_obj = mrfi(max_norm = 1), phi_null = 0.0, optim_m = "BFGS") {
  # 1. Enforce 2D matrix structure
  Z_mat <- as.matrix(Z)
  dims  <- dim(Z_mat)
  nr    <- dims[1]; nc <- dims[2]
  n_pixels <- nr * nc
  
  if (n_pixels > 25) stop("Grid size > 25 is too large for exact Godambe enumeration.")
  
  get_idx <- function(r, c) (c - 1) * nr + r
  z_obs_vec <- as.vector(Z_mat)
  
  # 2. Map neighborhood relations for all pixels
  rel_positions <- as.list(mrfi_obj)
  neighbors_list <- vector("list", n_pixels)
  
  for (i in seq_len(n_pixels)) {
    r <- (i - 1) %% nr + 1
    c <- (i - 1) %/% nr + 1
    
    nb_i <- integer(0)
    for (k in seq_along(rel_positions)) {
      shift <- rel_positions[[k]]
      tr <- r + shift[1]; tc <- c + shift[2]
      if (tr >= 1 && tr <= nr && tc >= 1 && tc <= nc) {
        nb_i <- c(nb_i, get_idx(tr, tc))
      }
    }
    neighbors_list[[i]] <- nb_i
  }
  
  d_i <- sapply(neighbors_list, length)
  
  # Helper: Evaluate m_i (mismatch count per pixel) for any grid state vector
  get_m_i <- function(grid_vec) {
    sapply(seq_len(n_pixels), function(i) {
      nb <- neighbors_list[[i]]
      if (length(nb) == 0) return(0)
      sum(grid_vec[i] != grid_vec[nb])
    })
  }
  
  m_obs_i <- get_m_i(z_obs_vec)
  
  # 3. Pseudo-Likelihood primitives for observed data
  log_PL <- function(phi, m_vec = m_obs_i) {
    valid <- d_i > 0
    m <- m_vec[valid]; d <- d_i[valid]
    sum(phi * m - log(exp(phi * m) + exp(phi * (d - m))))
  }
  
  score_PL <- function(phi, m_vec = m_obs_i) {
    valid <- d_i > 0
    m <- m_vec[valid]; d <- d_i[valid]
    denom <- exp(phi * m) + exp(phi * (d - m))
    e_cond <- (m * exp(phi * m) + (d - m) * exp(phi * (d - m))) / denom
    sum(m - e_cond)
  }
  
  hessian_PL <- function(phi, m_vec = m_obs_i) {
    valid <- d_i > 0
    m <- m_vec[valid]; d <- d_i[valid]
    denom <- (exp(phi * m) + exp(phi * (d - m)))^2
    num   <- ((d - 2 * m)^2) * exp(phi * d)
    sum(num / denom) # Returns H(phi) = -d^2/dphi^2 log_PL
  }
  
  # 4. Find MPLE phi_hat
  opt <- optim(par = 0.0, fn = function(p) -log_PL(p), method = optim_m)
  phi_mple <- opt$par
  
  # 5. Exact Joint Distribution over all 2^N state configurations
  all_states_mat <- as.matrix(expand.grid(rep(list(c(0, 1)), n_pixels)))
  n_states <- nrow(all_states_mat)
  
  # Compute global mismatches M(z) and pseudo-scores S_PL(phi; z) across all configurations
  all_M <- numeric(n_states)
  all_S_mple <- numeric(n_states)
  all_S_null <- numeric(n_states)
  
  for (k in seq_len(n_states)) {
    state_vec <- all_states_mat[k, ]
    m_k <- get_m_i(state_vec)
    all_M[k]      <- sum(m_k) / 2 # Total undirected mismatch pairs
    all_S_mple[k] <- score_PL(phi_mple, m_vec = m_k)
    all_S_null[k] <- score_PL(phi_null, m_vec = m_k)
  }
  
  # Helper: Exact joint state probabilities P_phi(Z)
  get_joint_probs <- function(phi_val) {
    log_w <- phi_val * all_M
    w <- exp(log_w - max(log_w))
    w / sum(w)
  }
  
  probs_mple <- get_joint_probs(phi_mple)
  probs_null <- get_joint_probs(phi_null)
  
  # 6. Compute Godambe Matrices
  # At MPLE:
  H_mple <- hessian_PL(phi_mple)                                 # Bread
  J_mple <- sum(probs_mple * (all_S_mple^2)) - (sum(probs_mple * all_S_mple))^2 # Meat
  G_mple <- (H_mple^2) / J_mple                                 # Godambe Info
  A_mple <- H_mple / J_mple                                     # Rotnitzky-Jewell factor
  
  # At Null (phi_0):
  H_null <- hessian_PL(phi_null)
  J_null <- sum(probs_null * (all_S_null^2)) - (sum(probs_null * all_S_null))^2 # Var_null(S_PL)
  
  # 7. Evaluate Test Statistics
  l_PL_mple <- log_PL(phi_mple)
  l_PL_null <- log_PL(phi_null)
  S_PL_null <- score_PL(phi_null)
  
  # --- NAIVE TESTS ---
  stat_PLRT_naive  <- 2 * (l_PL_mple - l_PL_null)
  stat_Wald_naive  <- ((phi_mple - phi_null)^2) * H_mple
  stat_Score_naive <- (S_PL_null^2) / H_null
  
  # --- CALIBRATED TESTS ---
  stat_PLRT_cal  <- 2 * A_mple * (l_PL_mple - l_PL_null)
  stat_Wald_cal  <- ((phi_mple - phi_null)^2) * G_mple
  stat_Score_cal <- (S_PL_null^2) / J_null
  
  return(list(
    phi_mple = phi_mple,
    godambe_matrices = list(
      H_mple = H_mple, J_mple = J_mple, G_mple = G_mple, A_factor = A_mple,
      H_null = H_null, J_null = J_null
    ),
    naive_tests = list(
      PLRT  = list(stat = stat_PLRT_naive,  p_value = pchisq(stat_PLRT_naive,  df = 1, lower.tail = FALSE)),
      Wald  = list(stat = stat_Wald_naive,  p_value = pchisq(stat_Wald_naive,  df = 1, lower.tail = FALSE)),
      Score = list(stat = stat_Score_naive, p_value = pchisq(stat_Score_naive, df = 1, lower.tail = FALSE))
    ),
    calibrated_tests = list(
      PLRT_adj   = list(stat = stat_PLRT_cal,  p_value = pchisq(stat_PLRT_cal,  df = 1, lower.tail = FALSE)),
      Wald_God   = list(stat = stat_Wald_cal,  p_value = pchisq(stat_Wald_cal,  df = 1, lower.tail = FALSE)),
      Score_God  = list(stat = stat_Score_cal, p_value = pchisq(stat_Score_cal, df = 1, lower.tail = FALSE))
    )
  ))
}


# 2. TESTS
# ------------------------------------------------------------------------------

# Wald Test
Wald_test <- function(phi, true_phi, Var_phi){
  W <- phi - true_phi/Var_phi
  return(pchisq(q = W, df = 1, lower.tail = FALSE))
}

# Likelihood Ratio Test
LR_test <- function(l_like, l_like_true){
  LR <- 2*(l_like - l_like_true)
  return(pchisq(q = LR, df = 1, lower.tail = FALSE))
}

# Score Test


#fit_mple_naive_mrf2d <- function(Z, mrfi_obj = mrfi(max_norm = 1), phi_0 = 0.0) {
  # 1. Fit MPLE in C++
  fit <- fit_pl(Z, mrfi = mrfi_obj)
  phi_mple <- fit$theta[1, 2, 1]
  
  # Helper: Evaluate log_PL via mrf2d C++ engine
  eval_log_pl <- function(phi_val) {
    R_len <- length(mrfi_obj)
    theta_arr <- array(0, dim = c(2, 2, R_len))
    for (r in 1:R_len) {
      theta_arr[1, 2, r] <- phi_val
      theta_arr[2, 1, r] <- phi_val
    }
    pl_mrf2d(Z, mrfi = mrfi_obj, theta = theta_arr)
  }
  
  # Helper: 5-point stencil derivative evaluation
  get_pl_derivatives <- function(phi_val, eps = 1e-5) {
    l_m2 <- eval_log_pl(phi_val - 2 * eps)
    l_m1 <- eval_log_pl(phi_val - eps)
    l_0  <- eval_log_pl(phi_val)
    l_p1 <- eval_log_pl(phi_val + eps)
    l_p2 <- eval_log_pl(phi_val + 2 * eps)
    
    score_val  <- (-l_p2 + 8 * l_p1 - 8 * l_m1 + l_m2) / (12 * eps)
    hessian_val <- (-l_p2 + 16 * l_p1 - 30 * l_0 + 16 * l_m1 - l_m2) / (12 * eps^2)
    
    return(list(log_PL = l_0, Score = score_val, Fisher_Info = -hessian_val))
  }
  
  derivs_mple <- get_pl_derivatives(phi_mple)
  derivs_null <- get_pl_derivatives(phi_0)
  
  stat_PLRT  <- 2 * (derivs_mple$log_PL - derivs_null$log_PL)
  stat_Wald  <- ((phi_mple - phi_0)^2) * derivs_mple$Fisher_Info
  stat_Score <- (derivs_null$Score^2) / derivs_null$Fisher_Info
  
  return(list(
    phi_mple = phi_mple,
    tests = list(
      Naive_PLRT  = list(stat = stat_PLRT,  p_value = pchisq(stat_PLRT,  df = 1, lower.tail = FALSE)),
      Naive_Wald  = list(stat = stat_Wald,  p_value = pchisq(stat_Wald,  df = 1, lower.tail = FALSE)),
      Naive_Score = list(stat = stat_Score, p_value = pchisq(stat_Score, df = 1, lower.tail = FALSE))
    )
  ))
}








