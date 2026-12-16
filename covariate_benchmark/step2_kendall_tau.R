# Covariate benchmark, step 2
# Kendall's tau induced by leaving out each covariate (tau_j) and all covariates (tau_all)

fit_dir  <- file.path("output", "benchmark", "fits")
out_dir  <- file.path("output", "benchmark", "tau")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

n_rep <- 500
set.seed(20261214)

cov_names  <- paste0("X", 1:6)
cov_labels <- c(X1 = "cd40", X2 = "cd80", X3 = "age",
                X4 = "karnof", X5 = "symptom", X6 = "str2")

model_names <- c("full", paste0("drop_", cov_names))
fits <- lapply(model_names, function(m)
  readRDS(file.path(fit_dir, paste0("fit_", m, ".rds"))))
names(fits) <- model_names

# posterior means of the AFT locations and sigma
pm0 <- lapply(fits, function(f) colMeans(f$mu0))
pm1 <- lapply(fits, function(f) colMeans(f$mu1))
sg  <- mean(fits$full$sigma)
n   <- length(pm0$full)

kendall   <- function(x, y) cor(x, y, method = "kendall")
col_names <- c("marginal", model_names)
tau <- matrix(NA_real_, n_rep, length(col_names),
              dimnames = list(NULL, col_names))

# T(0) and T(1) drawn independently from the full model
t_start <- Sys.time()
for (r in seq_len(n_rep)) {
  logT0 <- pm0$full + sg * rnorm(n)
  logT1 <- pm1$full + sg * rnorm(n)
  tau[r, "marginal"] <- kendall(logT0, logT1)
  for (m in model_names)
    tau[r, m] <- kendall(logT0 - pm0[[m]], logT1 - pm1[[m]])
  if (r %% 100 == 0)
    cat(sprintf("  %d / %d, %.1f min\n", r, n_rep,
                as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
}

# Clayton: rho = 2 tau / (1 - tau)
tau_to_rho <- function(t) 2 * t / (1 - t)

summ <- data.frame(
  column    = col_names,
  covariate = c("none (marginal)", "all six (self-check)",
                unname(cov_labels[cov_names])),
  tau       = colMeans(tau),
  mc_se     = apply(tau, 2, sd) / sqrt(n_rep)
)
summ$rho <- tau_to_rho(summ$tau)
summ[, 3:5] <- round(summ[, 3:5], 4)

cat("\nInduced Kendall's tau (posterior-mean plug-in) and Clayton rho\n")
cat("mc_se = Monte Carlo standard error over", n_rep, "simulated data sets\n")
print(summ, row.names = FALSE)

drop_cols <- paste0("drop_", cov_names)
j_star    <- drop_cols[which.max(colMeans(tau[, drop_cols]))]
tau_star  <- mean(tau[, j_star])
cat("\nBenchmark covariate:", j_star,
    paste0("(", cov_labels[sub("drop_", "", j_star)], ")"), "\n")
cat(sprintf("tau* = %.3f, rho* = %.3f\n", tau_star, tau_to_rho(tau_star)))
cat(sprintf("tau_all = %.3f\n", mean(tau[, "marginal"])))

saveRDS(list(tau = tau, summary = summ, j_star = j_star,
             tau_star = tau_star, rho_star = tau_to_rho(tau_star),
             sigma_full = sg, n_rep = n_rep),
        file.path(out_dir, "tau_postmean.rds"))
write.csv(summ, file.path(out_dir, "tau_postmean_summary.csv"), row.names = FALSE)
cat("\nSaved to:", out_dir, "\n")
