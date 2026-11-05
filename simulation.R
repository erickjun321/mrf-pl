library(mrf2d)
source("functions.R")
# Ensure helper functions (get_mrfi_rel_mat, count_mismatches, 
# fit_mle_onepar, fit_mple_calibrated_tests) are loaded into the workspace.

# ==============================================================================
# 1. SIMULATION INPUT PARAMETERS
# ==============================================================================
set.seed(1)
n_rep <- 100                   # Number of replications per grid size
grid_sizes <- c(3)          # Grid dimensions (3x3 and 4x4)
phi_null <- 0.6                # Null hypothesis parameter (User Scale)
phi_null_internal <- -phi_null # Internal parameter mapping (-phi_user)
phi_grid <- seq(0.2, 1.0, by = 0.1) # Grid of true phi values for power curves
alpha <- 0.05                  # Nominal significance level

interact <- mrfi(max_norm = 1)

# Master Data Storage
results_h0          <- list()
power_mle_list      <- list()
power_mple_cal_list <- list()

# ==============================================================================
# 2. MAIN SIMULATION LOOP (n = 3 AND n = 4)
# ==============================================================================
for (n in grid_sizes) {
  dims <- c(n, n)
  n_str <- paste0("n_", n)
  cat(sprintf("\n==================================================\n"))
  cat(sprintf("   RUNNING SIMULATION FOR GRID SIZE: %d x %d\n", n, n))
  cat(sprintf("==================================================\n"))
  
  # ----------------------------------------------------------------------------
  # A. Simulations Under H0 (phi_true = 0.6)
  # ----------------------------------------------------------------------------
  mle_phi  <- numeric(n_rep)
  mple_phi <- numeric(n_rep)
  
  # Raw Test Statistics Storage
  stats_mle      <- matrix(NA, nrow = n_rep, ncol = 3, dimnames = list(NULL, c("Wald", "LR", "Score")))
  stats_mple_nav <- matrix(NA, nrow = n_rep, ncol = 3, dimnames = list(NULL, c("Wald", "PLRT", "Score")))
  stats_mple_cal <- matrix(NA, nrow = n_rep, ncol = 3, dimnames = list(NULL, c("Wald_God", "PLRT_adj", "Score_God")))
  
  # p-Value Storage
  p_vals_mle     <- matrix(NA, nrow = n_rep, ncol = 3, dimnames = list(NULL, c("Wald", "LR", "Score")))
  p_vals_mple_nav<- matrix(NA, nrow = n_rep, ncol = 3, dimnames = list(NULL, c("Wald", "PLRT", "Score")))
  p_vals_mple_cal<- matrix(NA, nrow = n_rep, ncol = 3, dimnames = list(NULL, c("Wald_God", "PLRT_adj", "Score_God")))
  
  # Simulation Theta under H0
  theta_null <- array(0, dim = c(2, 2, length(interact)))
  theta_null[1, 2, ] <- theta_null[2, 1, ] <- -phi_null
  
  cat("Simulating distributions under H0...\n")
  for (i in 1:n_rep) {
    Z <- rmrf2d(dims, mrfi = interact, theta = theta_null, cycles = 200)
    
    # 1. MLE Estimation & Tests
    fit_mle <- fit_mle_onepar(Z = Z, mrfi_obj = interact, phi_null = phi_null_internal)
    mle_phi[i] <- -fit_mle$phi_mle  # Convert back to user scale
    
    stats_mle[i, "Wald"]  <- fit_mle$tests$Wald$stat
    stats_mle[i, "LR"]    <- max(0, fit_mle$tests$LR$stat)
    stats_mle[i, "Score"] <- fit_mle$tests$Score$stat
    
    p_vals_mle[i, "Wald"]  <- fit_mle$tests$Wald$p_value
    p_vals_mle[i, "LR"]    <- fit_mle$tests$LR$p_value
    p_vals_mle[i, "Score"] <- fit_mle$tests$Score$p_value
    
    # 2. MPLE Estimation & Calibrated Tests
    fit_pl <- fit_mple_calibrated_tests(Z = Z, mrfi_obj = interact, phi_null = phi_null_internal)
    mple_phi[i] <- -fit_pl$phi_mple # Convert back to user scale
    
    # Naive MPLE Tests
    stats_mple_nav[i, "Wald"]  <- fit_pl$naive_tests$Wald$stat
    stats_mple_nav[i, "PLRT"]  <- max(0, fit_pl$naive_tests$PLRT$stat)
    stats_mple_nav[i, "Score"] <- fit_pl$naive_tests$Score$stat
    
    p_vals_mple_nav[i, "Wald"]  <- fit_pl$naive_tests$Wald$p_value
    p_vals_mple_nav[i, "PLRT"]  <- fit_pl$naive_tests$PLRT$p_value
    p_vals_mple_nav[i, "Score"] <- fit_pl$naive_tests$Score$p_value
    
    # Calibrated MPLE Tests
    stats_mple_cal[i, "Wald_God"]  <- fit_pl$calibrated_tests$Wald_God$stat
    stats_mple_cal[i, "PLRT_adj"]  <- max(0, fit_pl$calibrated_tests$PLRT_adj$stat)
    stats_mple_cal[i, "Score_God"] <- fit_pl$calibrated_tests$Score_God$stat
    
    p_vals_mple_cal[i, "Wald_God"]  <- fit_pl$calibrated_tests$Wald_God$p_value
    p_vals_mple_cal[i, "PLRT_adj"]  <- fit_pl$calibrated_tests$PLRT_adj$p_value
    p_vals_mple_cal[i, "Score_God"] <- fit_pl$calibrated_tests$Score_God$p_value
  }
  
  # Store H0 results
  results_h0[[n_str]] <- list(
    mle_phi = mle_phi, 
    mple_phi = mple_phi,
    stats_mle = stats_mle, 
    stats_mple_nav = stats_mple_nav, 
    stats_mple_cal = stats_mple_cal,
    p_vals_mle = p_vals_mle, 
    p_vals_mple_nav = p_vals_mple_nav,
    p_vals_mple_cal = p_vals_mple_cal
  )
  
  # ----------------------------------------------------------------------------
  # B. Power Curve Iterations Across phi_grid
  # ----------------------------------------------------------------------------
  cat("Simulating power curves across parameter grid...\n")
  power_mle <- matrix(0, nrow = length(phi_grid), ncol = 3, dimnames = list(phi_grid, c("Wald", "LR", "Score")))
  power_mple_cal <- matrix(0, nrow = length(phi_grid), ncol = 3, dimnames = list(phi_grid, c("Wald_God", "PLRT_adj", "Score_God")))
  
  for (g in seq_along(phi_grid)) {
    true_phi_curr <- phi_grid[g]
    theta_sim <- array(0, dim = c(2, 2, length(interact)))
    theta_sim[1, 2, ] <- theta_sim[2, 1, ] <- -true_phi_curr
    
    for (i in 1:n_rep) {
      Z <- rmrf2d(dims, mrfi = interact, theta = theta_sim, cycles = 200)
      
      fit_mle <- fit_mle_onepar(Z = Z, mrfi_obj = interact, phi_null = phi_null_internal)
      fit_pl  <- fit_mple_calibrated_tests(Z = Z, mrfi_obj = interact, phi_null = phi_null_internal)
      
      power_mle[g, "Wald"]  <- power_mle[g, "Wald"]  + (fit_mle$tests$Wald$p_value < alpha)
      power_mle[g, "LR"]    <- power_mle[g, "LR"]    + (fit_mle$tests$LR$p_value < alpha)
      power_mle[g, "Score"] <- power_mle[g, "Score"] + (fit_mle$tests$Score$p_value < alpha)
      
      power_mple_cal[g, "Wald_God"]  <- power_mple_cal[g, "Wald_God"]  + (fit_pl$calibrated_tests$Wald_God$p_value < alpha)
      power_mple_cal[g, "PLRT_adj"]  <- power_mple_cal[g, "PLRT_adj"]  + (fit_pl$calibrated_tests$PLRT_adj$p_value < alpha)
      power_mple_cal[g, "Score_God"] <- power_mple_cal[g, "Score_God"] + (fit_pl$calibrated_tests$Score_God$p_value < alpha)
    }
  }
  
  power_mle_list[[n_str]]      <- power_mle / n_rep
  power_mple_cal_list[[n_str]] <- power_mple_cal / n_rep
}

# ==============================================================================
# 3. OUTPUT STATISTICAL SUMMARIES
# ==============================================================================

# Output 1: Estimators Performance (Mean, Bias, SD, RMSE)
est_summary <- do.call(rbind, lapply(grid_sizes, function(n) {
  res <- results_h0[[paste0("n_", n)]]
  data.frame(
    Grid = paste0(n, "x", n),
    Estimator = c("MLE", "MPLE"),
    Mean = c(mean(res$mle_phi), mean(res$mple_phi)),
    Bias = c(mean(res$mle_phi) - phi_null, mean(res$mple_phi) - phi_null),
    SD   = c(sd(res$mle_phi), sd(res$mple_phi)),
    RMSE = c(sqrt(mean((res$mle_phi - phi_null)^2)), sqrt(mean((res$mple_phi - phi_null)^2)))
  )
}))

cat("\n====================================================================\n")
cat(" 1. ESTIMATOR PERFORMANCE (True phi_0 = 0.6)\n")
cat("====================================================================\n")
print(est_summary)

# Output 2: Test Statistic Moments vs Theoretical ChiSq(df=1) [Mean=1, Var=2]
get_moments <- function(stats_mat, label) {
  data.frame(
    Test = paste(label, colnames(stats_mat)),
    Mean = colMeans(stats_mat),
    Var  = apply(stats_mat, 2, var)
  )
}

cat("\n====================================================================\n")
cat(" 2. TEST STATISTIC MOMENTS UNDER H0 vs TARGET ChiSq(1) [Mean=1, Var=2]\n")
cat("====================================================================\n")
for (n in grid_sizes) {
  res <- results_h0[[paste0("n_", n)]]
  cat(sprintf("\n--- Grid Size: %dx%d ---\n", n, n))
  print(round(rbind(
    get_moments(res$stats_mle, "MLE"),
    get_moments(res$stats_mple_nav, "MPLE Naive"),
    get_moments(res$stats_mple_cal, "MPLE Calibrated")
  ), 3))
}

# Output 3: Empirical Type I Error Rates (Size at alpha = 0.05)
size_summary <- do.call(rbind, lapply(grid_sizes, function(n) {
  res <- results_h0[[paste0("n_", n)]]
  data.frame(
    Grid      = paste0(n, "x", n),
    Method    = c("MLE", "MPLE Naive", "MPLE Calibrated"),
    Wald      = c(mean(res$p_vals_mle[,"Wald"] < alpha), 
                  mean(res$p_vals_mple_nav[,"Wald"] < alpha), 
                  mean(res$p_vals_mple_cal[,"Wald_God"] < alpha)),
    LR_PLRT   = c(mean(res$p_vals_mle[,"LR"] < alpha), 
                  mean(res$p_vals_mple_nav[,"PLRT"] < alpha), 
                  mean(res$p_vals_mple_cal[,"PLRT_adj"] < alpha)),
    Score     = c(mean(res$p_vals_mle[,"Score"] < alpha), 
                  mean(res$p_vals_mple_nav[,"Score"] < alpha), 
                  mean(res$p_vals_mple_cal[,"Score_God"] < alpha))
  )
}))

cat("\n====================================================================\n")
cat(" 3. EMPIRICAL TYPE I ERROR RATES (SIZE AT alpha = 0.05)\n")
cat("====================================================================\n")
print(round(size_summary, 4))

# ==============================================================================
# 4. GRAPHICAL OUTPUTS
# ==============================================================================
x_val <- seq(0.01, 8, length.out = 300)
chi1_pdf <- dchisq(x_val, df = 1)

par(mfrow = c(1, 1))

# --- Row 1: 3x3 Grid Visualizations ---
res3 <- results_h0[["n_3"]]

# Estimator Density
plot(density(res3$mle_phi), col = "blue", lwd = 2, main = "Estimators Density (3x3)", xlab = expression(hat(phi)))
lines(density(res3$mple_phi), col = "darkgreen", lwd = 2, lty = 2)
abline(v = phi_null, col = "red", lty = 3, lwd = 2)
legend("topright", legend = c("MLE", "MPLE", expression(phi[0])), col = c("blue", "darkgreen", "red"), lty = 1:3, lwd = 2)

# Test Statistics Density vs ChiSq(1)
plot(x_val, chi1_pdf, type = "l", col = "black", lwd = 2, lty = 2, ylim = c(0, 0.8),
     main = "MLE Stats vs ChiSq(1) (3x3)", xlab = "Statistic Value", ylab = "Density")
lines(density(res3$stats_mle[, "Wald"]), col = "blue", lwd = 2)
lines(density(res3$stats_mle[, "LR"]), col = "red", lwd = 2)
lines(density(res3$stats_mle[, "Score"]), col = "darkgreen", lwd = 2)
legend("topright", legend = c("Wald", "LR", "Score", expression(chi[1]^2)), col = c("blue", "red", "darkgreen", "black"), lty = c(1,1,1,2), lwd = 2)

# Power Curves
plot(phi_grid, power_mle_list[["n_3"]][, "LR"], type = "b", col = "blue", pch = 16, ylim = c(0, 1),
     xlab = expression(phi[true]), ylab = "Power", main = "Power Curves (3x3)")
lines(phi_grid, power_mple_cal_list[["n_3"]][, "PLRT_adj"], type = "b", col = "red", pch = 17, lty = 2)
abline(v = phi_null, col = "gray", lty = 2); abline(h = alpha, col = "black", lty = 3)
legend("bottomright", legend = c("MLE LR", "Calibrated PLRT"), col = c("blue", "red"), pch = 16:17, lty = 1:2)

# --- Row 2: 4x4 Grid Visualizations ---
res4 <- results_h0[["n_4"]]

# Estimator Density
plot(density(res4$mle_phi), col = "blue", lwd = 2, main = "Estimators Density (4x4)", xlab = expression(hat(phi)))
lines(density(res4$mple_phi), col = "darkgreen", lwd = 2, lty = 2)
abline(v = phi_null, col = "red", lty = 3, lwd = 2)
legend("topright", legend = c("MLE", "MPLE", expression(phi[0])), col = c("blue", "darkgreen", "red"), lty = 1:3, lwd = 2)

# Test Statistics Density vs ChiSq(1)
plot(x_val, chi1_pdf, type = "l", col = "black", lwd = 2, lty = 2, ylim = c(0, 0.8),
     main = "MLE Stats vs ChiSq(1) (4x4)", xlab = "Statistic Value", ylab = "Density")
lines(density(res4$stats_mle[, "Wald"]), col = "blue", lwd = 2)
lines(density(res4$stats_mle[, "LR"]), col = "red", lwd = 2)
lines(density(res4$stats_mle[, "Score"]), col = "darkgreen", lwd = 2)
legend("topright", legend = c("Wald", "LR", "Score", expression(chi[1]^2)), col = c("blue", "red", "darkgreen", "black"), lty = c(1,1,1,2), lwd = 2)

# Power Curves
plot(phi_grid, power_mle_list[["n_4"]][, "LR"], type = "b", col = "blue", pch = 16, ylim = c(0, 1),
     xlab = expression(phi[true]), ylab = "Power", main = "Power Curves (4x4)")
lines(phi_grid, power_mple_cal_list[["n_4"]][, "PLRT_adj"], type = "b", col = "red", pch = 17, lty = 2)
abline(v = phi_null, col = "gray", lty = 2); abline(h = alpha, col = "black", lty = 3)
legend("bottomright", legend = c("MLE LR", "Calibrated PLRT"), col = c("blue", "red"), pch = 16:17, lty = 1:2)

par(mfrow = c(1, 1))