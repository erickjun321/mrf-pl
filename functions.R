library(mrf2d)

# ------------------------------------------------------------------------------
# 1. Helper: Extract Relative Position Matrix Safely
# ------------------------------------------------------------------------------

get_mrfi_rel_mat <- function(mrfi_obj) {
    # 1. Already a matrix or data.frame?
    if (is.matrix(mrfi_obj) || is.data.frame(mrfi_obj)) {
        return(as.matrix(mrfi_obj))
      }
      
      # 2. Try mrf2d's native as.list() method for mrfi objects
      tryCatch({
        obj_list <- as.list(mrfi_obj)
        if (is.list(obj_list) && length(obj_list) > 0) {
          mat <- do.call(rbind, obj_list)
          if (ncol(mat) == 2) {
            return(matrix(as.numeric(mat), ncol = 2))
          }
        }
      }, error = function(e) NULL)
      
      # 3. If S4, dynamically scan all slots for the coordinates
      if (isS4(mrfi_obj)) {
        for (s in slotNames(mrfi_obj)) {
          val <- slot(mrfi_obj, s)
          if (is.matrix(val) && ncol(val) == 2) {
            return(matrix(as.numeric(val), ncol = 2))
          }
          if (is.list(val) && length(val) > 0 && length(val[[1]]) == 2) {
            return(matrix(as.numeric(do.call(rbind, val)), ncol = 2))
          }
        }
      }
      
      # 4. Try standard list coercion
      if (is.list(mrfi_obj) && length(mrfi_obj) > 0) {
        return(matrix(as.numeric(do.call(rbind, mrfi_obj)), ncol = 2))
      }
      
  stop("Could not extract relative coordinate matrix from mrfi_obj. Check that the mrfi object is valid.")
  }

# ------------------------------------------------------------------------------
# 2. Count Undirected Mismatch Edge Pairs M(z)
# ------------------------------------------------------------------------------
count_mismatches <- function(Z, mrfi_obj = mrfi(max_norm = 1)) {
  dims <- dim(Z)
  nr <- dims[1]; nc <- dims[2]
  rel_mat <- get_mrfi_rel_mat(mrfi_obj)
  
  mismatches <- 0
  for (k in seq_len(nrow(rel_mat))) {
    rx <- rel_mat[k, 1]
    ry <- rel_mat[k, 2]
    
    r_src <- max(1, 1 - rx):min(nr, nr - rx)
    c_src <- max(1, 1 - ry):min(nc, nc - ry)
    r_tgt <- max(1, 1 + rx):min(nr, nr + rx)
    c_tgt <- max(1, 1 + ry):min(nc, nc + ry)
    
    mismatches <- mismatches + sum(Z[r_src, c_src] != Z[r_tgt, c_tgt])
  }
  return(mismatches / 2) # Converts directed counts to undirected edge pairs
}

# ------------------------------------------------------------------------------
# 3. Exact Maximum Likelihood Estimation (MLE) for Small Grids (N <= 25)
# ------------------------------------------------------------------------------
fit_mle_onepar <- function(Z, mrfi_obj = mrfi(max_norm = 1), phi_null = 0.0, optim_m = "BFGS") {
  dims <- dim(Z)
  n_pixels <- prod(dims)
  
  if (n_pixels > 25) stop("Lattice size > 5x5 is too large for exact ML.")
  
  M_obs <- count_mismatches(Z, mrfi_obj)
  
  all_states_mat <- as.matrix(expand.grid(rep(list(c(0, 1)), n_pixels)))
  M_all <- apply(all_states_mat, 1, function(row) {
    grid_state <- matrix(row, nrow = dims[1], ncol = dims[2])
    count_mismatches(grid_state, mrfi_obj)
  })
  
  neg_log_lik <- function(phi) {
    log_w <- phi * M_all
    max_w <- max(log_w)
    log_zeta <- max_w + log(sum(exp(log_w - max_w)))
    log_L <- (phi * M_obs) - log_zeta
    return(-log_L)
  }
  
  opt <- optim(par = 0.0, fn = neg_log_lik, method = optim_m)
  phi_mle <- opt$par
  llike   <- -opt$value
  llike_t <- -neg_log_lik(phi_null)
  
  R_len <- length(mrfi_obj)
  theta_mle <- array(0, dim = c(2, 2, R_len))
  for (r in 1:R_len) {
    theta_mle[1, 2, r] <- phi_mle
    theta_mle[2, 1, r] <- phi_mle
  }
  
  # Evaluation at MLE
  exp_w_mle <- exp(phi_mle * M_all - max(phi_mle * M_all))
  w_mle     <- exp_w_mle / sum(exp_w_mle)
  E_M_mle   <- sum(w_mle * M_all)
  If_mle    <- sum(w_mle * (M_all^2)) - (E_M_mle^2)
  
  W_stat <- ((phi_mle - phi_null)^2) * If_mle
  p_wald <- pchisq(W_stat, df = 1, lower.tail = FALSE)
  
  LR_stat <- 2 * (llike - llike_t)
  p_LR    <- pchisq(LR_stat, df = 1, lower.tail = FALSE)
  
  # Evaluation at NULL
  exp_w_null <- exp(phi_null * M_all - max(phi_null * M_all))
  w_null     <- exp_w_null / sum(exp_w_null)
  E_M_null   <- sum(w_null * M_all)
  If_null    <- sum(w_null * (M_all^2)) - (E_M_null^2)
  
  score_null <- M_obs - E_M_null
  LM_stat    <- (score_null^2) / If_null
  p_score    <- pchisq(LM_stat, df = 1, lower.tail = FALSE)
  
  return(list(
    phi_mle = phi_mle,
    theta = theta_mle,
    mismatches_observed = M_obs,
    loglik_mle = llike,
    loglik_null = llike_t,
    Fisher_Info_mle = If_mle,
    Fisher_Info_null = If_null,
    tests = list(
      Wald  = list(stat = W_stat, p_value = p_wald),
      LR    = list(stat = LR_stat, p_value = p_LR),
      Score = list(stat = LM_stat, p_value = p_score)
    )
  ))
}

# ------------------------------------------------------------------------------
# 4. Calibrated Pseudolikelihood Tests (MPLE + Godambe Adjustment)
# ------------------------------------------------------------------------------
fit_mple_calibrated_tests <- function(Z, mrfi_obj = mrfi(max_norm = 1), phi_null = 0.0, optim_m = "BFGS") {
  Z_mat <- as.matrix(Z)
  dims  <- dim(Z_mat)
  nr    <- dims[1]; nc <- dims[2]
  n_pixels <- nr * nc
  
  if (n_pixels > 25) stop("Grid size > 25 is too large for exact Godambe enumeration.")
  
  get_idx <- function(r, c) (c - 1) * nr + r
  z_obs_vec <- as.vector(Z_mat)
  
  rel_mat <- get_mrfi_rel_mat(mrfi_obj)
  num_rel <- nrow(rel_mat)
  
  neighbors_list <- vector("list", n_pixels)
  for (i in seq_len(n_pixels)) {
    r <- (i - 1) %% nr + 1
    c <- (i - 1) %/% nr + 1
    
    nb_i <- integer(0)
    for (k in seq_len(num_rel)) {
      tr <- r + rel_mat[k, 1]
      tc <- c + rel_mat[k, 2]
      if (tr >= 1 && tr <= nr && tc >= 1 && tc <= nc) {
        nb_i <- c(nb_i, get_idx(tr, tc))
      }
    }
    neighbors_list[[i]] <- nb_i
  }
  
  d_i <- sapply(neighbors_list, length)
  
  get_m_i <- function(grid_vec) {
    sapply(seq_len(n_pixels), function(i) {
      nb <- neighbors_list[[i]]
      if (length(nb) == 0) return(0)
      sum(grid_vec[i] != grid_vec[nb])
    })
  }
  
  m_obs_i <- get_m_i(z_obs_vec)
  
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
    sum(num / denom)
  }
  
  opt <- optim(par = 0.0, fn = function(p) -log_PL(p), method = optim_m)
  phi_mple <- opt$par
  
  all_states_mat <- as.matrix(expand.grid(rep(list(c(0, 1)), n_pixels)))
  n_states <- nrow(all_states_mat)
  
  all_M      <- numeric(n_states)
  all_S_mple <- numeric(n_states)
  all_S_null <- numeric(n_states)
  
  for (k in seq_len(n_states)) {
    state_vec <- all_states_mat[k, ]
    m_k <- get_m_i(state_vec)
    all_M[k]      <- sum(m_k) / 2
    all_S_mple[k] <- score_PL(phi_mple, m_vec = m_k)
    all_S_null[k] <- score_PL(phi_null, m_vec = m_k)
  }
  
  get_joint_probs <- function(phi_val) {
    log_w <- phi_val * all_M
    w <- exp(log_w - max(log_w))
    w / sum(w)
  }
  
  probs_mple <- get_joint_probs(phi_mple)
  probs_null <- get_joint_probs(phi_null)
  
  H_mple <- hessian_PL(phi_mple)
  J_mple <- sum(probs_mple * (all_S_mple^2)) - (sum(probs_mple * all_S_mple))^2
  G_mple <- (H_mple^2) / J_mple
  A_mple <- H_mple / J_mple
  
  H_null <- hessian_PL(phi_null)
  J_null <- sum(probs_null * (all_S_null^2)) - (sum(probs_null * all_S_null))^2
  
  l_PL_mple <- log_PL(phi_mple)
  l_PL_null <- log_PL(phi_null)
  S_PL_null <- score_PL(phi_null)
  
  stat_PLRT_naive  <- 2 * (l_PL_mple - l_PL_null)
  stat_Wald_naive  <- ((phi_mple - phi_null)^2) * H_mple
  stat_Score_naive <- (S_PL_null^2) / H_null
  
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