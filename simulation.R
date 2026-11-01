################################## SIMULATION ##################################

require(mrf2d)
source("functions.R")

# 1. SETUP PARAMETERS
# ------------------------------------------------------------------------------
set.seed(1) # Reproducibility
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

# 2. SIMULATION
# ------------------------------------------------------------------------------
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
  W_ml <- W_ml + as.integer(Wald_test(beta = mple_beta[i],
                                      true_beta = true_beta,
                                      Var_beta = var_beta) < 0.05)
  W_pl <- W_pl + as.interger(Wald_test(beta = mle_beta[i],
                                       true_beta = true_beta,
                                       Var_beta = var_beta) < 0.05)
  
  #Likelihood Ratio Test
  LRt_ml <- LRt_ml + as.integer(LR_test(-1*fit_mle$log_lik,
                                        ml_onepar(Z = Z, mrfi_obj = interact,
                                                  phi = true_beta)) < 0.05)
  LRt_pl <- LRt_pl + as.integer(LR_test(fit_pseudolike$value,
                                        pl_mrf2d(Z, mrfi = interact,
                                                 theta = theta_true,
                                                 log_scale = TRUE)) < 0.05)
  
  # Score Test
  # Need deep the study here
}







