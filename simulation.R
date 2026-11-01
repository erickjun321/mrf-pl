#########################
# Simulations pre-print

require(mrf2d)

# 1. SETUP PARAMETERS & SIMULATION
# -------------------------------------------------------------------
set.seed(1) # Reprodubility

n_rep = 5   #Number of replications
# Grid dimensions (Must be less than 5 for exact True Likelihood)
n = 4; dims <- c(n, n); N_pixels <- n^2

# Neighborhood structure (1st order nearest neighbors)
interact <- mrfi(max_norm = 1)

# True parameter (beta / interaction strength)
true_beta <- 0.6

# Construct standard mrf2d theta array (family = "onepar")
# Under "onepar": theta[a, b, r] = -beta if a != b, 0 if a == b
theta_true <- array(0, dim = c(2, 2, length(interact)))
theta_true[1, 2, ] <- theta_true[2, 1, ] <- -true_beta

mple_beta <- mle_beta <- numeric(n_rep)
W_ml <- W_pl <- LRt_ml <- LRt_pl <- 0
for(i in 1:n_rep){
  #Simulate the lattice Z
  Z <- rmrf2d(dims, mrfi = interact, theta = theta_true, cycles = 200)
  
  #Pseudolikelihood estimation
  fit_pseudolike <- fit_pl(Z, mrfi = interact, family = "onepar", init = 0, 
                           optim_args = list(method = "BFGS"))
  mple_beta[i] <- -fit_pseudolike$theta[1, 2, 1]
  
  #True likelihood estimation
  fit_mle <- fit_mle_onepar(Z = Z, mrfi_obj = interact)
  mle_beta[i] <- -fit_mle$phi
  
  
  # How Will We calculate Var Beta??????, after this, the Wald test is done.
  # Wald Test
  W_ml <- W_ml + as.integer(Wald_test(beta = mple_beta[i], true_beta = true_beta, Var_beta = var_beta) < 0.05)
  W_pl <- W_pl + as.interger(Wald_test(beta = mle_beta[i], true_beta = true_beta, Var_beta = var_beta) < 0.05)
  
  #Likelihood Ratio Test
  LRt_ml <- LRt_ml + as.integer(LR_test(-1*fit_mle$log_lik, ml_onepar(Z = Z, mrfi_obj = interact, phi = true_beta)) < 0.05)
  LRt_pl <- LRt_pl + as.integer(LR_test(fit_pseudolike$value, pl_mrf2d(Z, mrfi = interact, theta = theta_true, log_scale = TRUE)) < 0.05)
  
  # Score Test
  # Need deep the study here
}

# Count total mismatched adjacent pairs M(z) across all interaction directions
count_mismatches <- function(Z, mrfi_obj) {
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

# Compute Exact MLE for 'onepar'
fit_mle_onepar <- function(Z, mrfi_obj = mrfi(max_norm = 1), optim_m = "BFGS") {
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
  
  # 4. Negative Log-Likelihood: -L(phi) = -phi * M_obs + log sum( exp(phi * M_all) )
  neg_log_lik <- function(phi) {
    log_weights <- phi * M_all
    log_L <- (phi * M_obs) - log(sum(exp(log_weights)))
    return(-log_L)
  }
  # 5. Optimize over phi
  opt <- optim(par = 0.0, fn = neg_log_lik, method = optim_m)
  phi_mle <- opt$par
  
    # Note: mrf2d places phi in the mismatched entries (a != b)
  R_len <- length(mrfi_obj)
  theta_mle <- array(0, dim = c(2, 2, R_len))
  for (r in 1:R_len) {
    theta_mle[1, 2, r] <- phi_mle
    theta_mle[2, 1, r] <- phi_mle
  }
  
  return(list(phi = phi_mle, theta = theta_mle,
    mismatches_observed = M_obs,log_lik = -opt$value))
}

ml_onepar <- function(Z, mrfi_obj = mrfi(max_norm = 1), phi){
  dims <- dim(Z); n_pixels <- prod(dims)
  if (n_pixels > 25) stop("Lattice size > 5x5 is too large for ML.")
  
  M_obs <- count_mismatches(Z, mrfi_obj)
  all_states_mat <- as.matrix(expand.grid(rep(list(c(0, 1)), n_pixels)))
  M_all <- apply(all_states_mat, 1, function(row) {
    grid_state <- matrix(row, nrow = dims[1], ncol = dims[2])
    count_mismatches(grid_state, mrfi_obj)
  })
  
  log_weights <- phi * M_all
  log_L <- (phi * M_obs) - log(sum(exp(log_weights)))
  return(log_L)
  }


Wald_test <- function(beta, true_beta, Var_beta = var(beta)){
  W <- beta - true_beta/Var_beta
  return(pchisq(q = W, df = 1, lower.tail = FALSE))
}

LR_test <- function(l_like, l_like_true){
  LR <- 2*(l_like - l_like_true)
  return(pchisq(q = LR, df = 1, lower.tail = FALSE))
}


