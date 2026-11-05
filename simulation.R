require(mrf2d)
source("functions.R")

# ==============================================================================
# 1. SETUP PARAMETERS & CONSTANTS
# ==============================================================================
set.seed(1)
n_rep <- 3          # Number of replications
n <- 4; dims <- c(n, n)
interact <- mrfi(max_norm = 1)

phi_null <- 0.6                # Target null value in user scale
phi_null_internal <- -phi_null # Internal parameter sign convention

# ==============================================================================
# 2. EMPIRICAL DISTRIBUTION UNDER H0 (phi_true = 0.6)
# ==============================================================================
mle_phi  <- numeric(n_rep)
mple_phi <- numeric(n_rep)

# Storage for p-values under H0
# Columns: MLE (Wald, LR, Score), MPLE Naive (Wald, PLRT, Score), MPLE Calibrated (Wald_God, PLRT_adj, Score_God)
p_vals_mle  <- matrix(NA, nrow = n_rep, ncol = 3, dimnames = list(NULL, c("Wald", "LR", "Score")))
p_vals_mple_naive <- matrix(NA, nrow = n_rep, ncol = 3, dimnames = list(NULL, c("Wald", "PLRT", "Score")))
p_vals_mple_cal   <- matrix(NA, nrow = n_rep, ncol = 3, dimnames = list(NULL, c("Wald_God", "PLRT_adj", "Score_God")))

theta_null <- array(0, dim = c(2, 2, length(interact)))
theta_null[1, 2, ] <- theta_null[2, 1, ] <- -phi_null

cat("Running H0 simulation for estimator & test distributions...\n")
for(i in 1:n_rep) {
  # 1. Simulate lattice under H0
  Z <- rmrf2d(dims, mrfi = interact, theta = theta_null, cycles = 200)
  
  # 2. Maximum Likelihood Estimation & Tests
  fit_mle <- fit_mle_onepar(
    Z = Z, 
    mrfi_obj = interact, 
    phi_true = phi_null_internal, 
    phi_null = phi_null_internal
  )
  mle_phi[i] <- -fit_mle$phi_mle
  p_vals_mle[i, "Wald"]  <- fit_mle$Wald
  p_vals_mle[i, "LR"]    <- fit_mle$LR
  p_vals_mle[i, "Score"] <- fit_mle$Score
  
  # 3. Maximum Pseudolikelihood Estimation & Calibrated Tests
  fit_pl <- fit_mple_calibrated_tests(
    Z = Z, 
    mrfi_obj = interact, 
    phi_null = phi_null_internal
  )
  mple_phi[i] <- -fit_pl$phi_mple
  
  # Naive MPLE p-values
  p_vals_mple_naive[i, "Wald"]  <- fit_pl$naive_tests$Wald$p_value
  p_vals_mple_naive[i, "PLRT"]  <- fit_pl$naive_tests$PLRT$p_value
  p_vals_mple_naive[i, "Score"] <- fit_pl$naive_tests$Score$p_value
  
  # Calibrated MPLE p-values
  p_vals_mple_cal[i, "Wald_God"]  <- fit_pl$calibrated_tests$Wald_God$p_value
  p_vals_mple_cal[i, "PLRT_adj"]  <- fit_pl$calibrated_tests$PLRT_adj$p_value
  p_vals_mple_cal[i, "Score_God"] <- fit_pl$calibrated_tests$Score_God$p_value
}

# ==============================================================================
# 3. STATISTICAL SUMMARIES UNDER H0
# ==============================================================================
# Estimator Summary Metrics
estimator_summary <- data.frame(
  Estimator = c("MLE", "MPLE"),
  Mean      = c(mean(mle_phi), mean(mple_phi)),
  Bias      = c(mean(mle_phi) - phi_null, mean(mple_phi) - phi_null),
  SD        = c(sd(mle_phi), sd(mple_phi)),
  RMSE      = c(sqrt(mean((mle_phi - phi_null)^2)), sqrt(mean((mple_phi - phi_null)^2)))
)
cat("\n--- ESTIMATOR PERFORMANCE (phi_null = 0.6) ---\n")
print(round(estimator_summary, 4))

# Empirical Type I Error Rates (Nominal alpha = 0.05)
alpha <- 0.05
size_summary <- data.frame(
  Method = c("MLE", "MPLE Naive", "MPLE Calibrated"),
  Wald   = c(mean(p_vals_mle[,"Wald"] < alpha), 
             mean(p_vals_mple_naive[,"Wald"] < alpha), 
             mean(p_vals_mple_cal[,"Wald_God"] < alpha)),
  LR_PLRT= c(mean(p_vals_mle[,"LR"] < alpha), 
             mean(p_vals_mple_naive[,"PLRT"] < alpha), 
             mean(p_vals_mple_cal[,"PLRT_adj"] < alpha)),
  Score  = c(mean(p_vals_mle[,"Score"] < alpha), 
             mean(p_vals_mple_naive[,"Score"] < alpha), 
             mean(p_vals_mple_cal[,"Score_God"] < alpha))
)
cat("\n--- EMPIRICAL TYPE I ERROR (SIZE AT alpha = 0.05) ---\n")
print(round(size_summary, 4))

# ==============================================================================
# 4. POWER CURVE SIMULATION
# ==============================================================================
phi_grid <- seq(0.2, 1.0, by = 0.1) # Grid of true interaction strengths

# Matrices to store power curves
power_mle        <- matrix(0, nrow = length(phi_grid), ncol = 3, dimnames = list(phi_grid, c("Wald", "LR", "Score")))
power_mple_naive <- matrix(0, nrow = length(phi_grid), ncol = 3, dimnames = list(phi_grid, c("Wald", "PLRT", "Score")))
power_mple_cal   <- matrix(0, nrow = length(phi_grid), ncol = 3, dimnames = list(phi_grid, c("Wald_God", "PLRT_adj", "Score_God")))

cat("\nRunning Power Simulation across phi grid...\n")
for(g in seq_along(phi_grid)) {
  true_phi_curr <- phi_grid[g]
  cat(sprintf("Simulating power for true phi = %.1f\n", true_phi_curr))
  
  theta_sim <- array(0, dim = c(2, 2, length(interact)))
  theta_sim[1, 2, ] <- theta_sim[2, 1, ] <- -true_phi_curr
  
  for(i in 1:n_rep) {
    Z <- rmrf2d(dims, mrfi = interact, theta = theta_sim, cycles = 200)
    
    # Test null hypothesis H0: phi = 0.6
    fit_mle <- fit_mle_onepar(Z = Z, mrfi_obj = interact, phi_true = phi_null_internal, phi_null = phi_null_internal)
    fit_pl  <- fit_mple_calibrated_tests(Z = Z, mrfi_obj = interact, phi_null = phi_null_internal)
    
    # Track rejections
    power_mle[g, "Wald"]  <- power_mle[g, "Wald"]  + (fit_mle$Wald < alpha)
    power_mle[g, "LR"]    <- power_mle[g, "LR"]    + (fit_mle$LR < alpha)
    power_mle[g, "Score"] <- power_mle[g, "Score"] + (fit_mle$Score < alpha)
    
    power_mple_naive[g, "Wald"]  <- power_mple_naive[g, "Wald"]  + (fit_pl$naive_tests$Wald$p_value < alpha)
    power_mple_naive[g, "PLRT"]  <- power_mple_naive[g, "PLRT"]  + (fit_pl$naive_tests$PLRT$p_value < alpha)
    power_mple_naive[g, "Score"] <- power_mple_naive[g, "Score"] + (fit_pl$naive_tests$Score$p_value < alpha)
    
    power_mple_cal[g, "Wald_God"]  <- power_mple_cal[g, "Wald_God"]  + (fit_pl$calibrated_tests$Wald_God$p_value < alpha)
    power_mple_cal[g, "PLRT_adj"]  <- power_mple_cal[g, "PLRT_adj"]  + (fit_pl$calibrated_tests$PLRT_adj$p_value < alpha)
    power_mple_cal[g, "Score_God"] <- power_mple_cal[g, "Score_God"] + (fit_pl$calibrated_tests$Score_God$p_value < alpha)
  }
}

power_mle        <- power_mle / n_rep
power_mple_naive <- power_mple_naive / n_rep
power_mple_cal   <- power_mple_cal / n_rep

# ==============================================================================
# 5. VISUALIZATION
# ==============================================================================
par(mfrow = c(2, 2))

# 1. Estimator Densities
plot(density(mle_phi), col = "blue", lwd = 2, main = expression(paste("Estimator Distributions under ", H[0])),
     xlab = expression(hat(phi)), ylim = c(0, max(c(density(mle_phi)$y, density(mple_phi)$y))))
lines(density(mple_phi), col = "darkgreen", lwd = 2, lty = 2)
abline(v = phi_null, col = "red", lty = 3, lwd = 2)
legend("topright", legend = c("MLE", "MPLE", expression(phi[null])), 
       col = c("blue", "darkgreen", "red"), lty = c(1, 2, 3), lwd = 2)

# 2. MLE Power Curve
plot(phi_grid, power_mle[, "Wald"], type = "b", col = "blue", pch = 16, ylim = c(0, 1),
     xlab = expression(phi[true]), ylab = "Rejection Rate", main = "MLE Power Curves")
lines(phi_grid, power_mle[, "LR"], type = "b", col = "red", pch = 17)
lines(phi_grid, power_mle[, "Score"], type = "b", col = "darkgreen", pch = 18)
abline(v = phi_null, col = "gray", lty = 2)
abline(h = alpha, col = "black", lty = 3)
legend("bottomright", legend = c("Wald", "LR", "Score"), col = c("blue", "red", "darkgreen"), pch = 16:18, lty = 1)

# 3. MPLE Naive Power Curve
plot(phi_grid, power_mple_naive[, "Wald"], type = "b", col = "blue", pch = 16, ylim = c(0, 1),
     xlab = expression(phi[true]), ylab = "Rejection Rate", main = "MPLE Naive Power Curves")
lines(phi_grid, power_mple_naive[, "PLRT"], type = "b", col = "red", pch = 17)
lines(phi_grid, power_mple_naive[, "Score"], type = "b", col = "darkgreen", pch = 18)
abline(v = phi_null, col = "gray", lty = 2)
abline(h = alpha, col = "black", lty = 3)
legend("bottomright", legend = c("Wald", "PLRT", "Score"), col = c("blue", "red", "darkgreen"), pch = 16:18, lty = 1)

# 4. MPLE Calibrated Power Curve
plot(phi_grid, power_mple_cal[, "Wald_God"], type = "b", col = "blue", pch = 16, ylim = c(0, 1),
     xlab = expression(phi[true]), ylab = "Rejection Rate", main = "MPLE Calibrated Power Curves")
lines(phi_grid, power_mple_cal[, "PLRT_adj"], type = "b", col = "red", pch = 17)
lines(phi_grid, power_mple_cal[, "Score_God"], type = "b", col = "darkgreen", pch = 18)
abline(v = phi_null, col = "gray", lty = 2)
abline(h = alpha, col = "black", lty = 3)
legend("bottomright", legend = c("Wald (Godambe)", "PLRT (Adj)", "Score (Godambe)"), 
       col = c("blue", "red", "darkgreen"), pch = 16:18, lty = 1)

par(mfrow = c(1, 1))

