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

# True parameter (phi / interaction strength)
true_phi <- 0.6

# Construct standard mrf2d theta array (family = "onepar")
# Under "onepar": theta[a, b, r] = -phi if a != b, 0 if a == b
theta_true <- array(0, dim = c(2, 2, length(interact)))
theta_true[1, 2, ] <- theta_true[2, 1, ] <- -true_phi

mple_phi <- mle_phi <- numeric(n_rep)
W_ml <- W_pl <- LR_ml <- LR_pl <- S_ml <- S_pl <- 0

# 2. Loop for simulation
# ------------------------------------------------------------------------------
for(i in 1:n_rep){
  #Simulate the lattice Z
  Z <- rmrf2d(dims, mrfi = interact, theta = theta_true, cycles = 200)

  #True likelihood estimation
  fit_mle <- fit_mle_onepar(Z = Z, mrfi_obj = interact)
  mle_phi[i] <- -fit_mle$phi
  
  #Pseudolikelihood estimation
  fit_pl <- fit_mple_calibrated_tests(Z = Z, mrfi_obj = interact)
  mple_phi[i] <- -fit_pl$phi_mple
  
  # Wald Test
  var_phi = 
  W_ml <- W_ml + as.integer(fit_mle$Wald < 0.05)
  W_pl <- W_pl + as.integer(fit_pl$naive_tests$Wald$p_value < 0.05)
  
  #Likelihood Ratio Test
  LR_ml <- LRt_ml + as.integer(fit_mle$LR < 0.05)
  LR_pl <- LRt_pl + as.integer(fit_pl$naive_tests$PLRT$p_value < 0.05)
  
  # Score Test
  S_ml <- S_ml + as.integer(fit_mle$Score < 0.05)
  S_pl <- S_pl + as.integer(fit_pl$naive_tests$Score$p_value < 0.05)
}







