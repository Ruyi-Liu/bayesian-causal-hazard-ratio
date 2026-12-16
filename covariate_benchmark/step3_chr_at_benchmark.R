# Covariate benchmark, step 3
# CHR(t) under AFT-BART-SP at tau = 0, tau*, tau_all, 0.1, 0.3, 0.5
# using the full-model draws from step 1

fit_dir  <- file.path("output", "benchmark", "fits")
tau_dir  <- file.path("output", "benchmark", "tau")
out_dir  <- file.path("output", "benchmark", "chr")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

full  <- readRDS(file.path(fit_dir, "fit_full.rds"))
tauB  <- readRDS(file.path(tau_dir, "tau_postmean.rds"))

tau_star <- tauB$tau_star
tau_all <- mean(tauB$tau[, "marginal"])

tau_tab <- data.frame(
  label = c("Independence", "Benchmark (cd40)", "All covariates omitted",
            "0.1", "0.3", "0.5"),
  tau   = c(0, tau_star, tau_all, 0.1, 0.3, 0.5)
)
tau_tab$rho <- 2 * tau_tab$tau / (1 - tau_tab$tau)
print(tau_tab)

t_years <- seq(0.25, 2.5, by = 0.25)
t_days  <- t_years * 365.25

n_post <- nrow(full$mu0)
n_t    <- length(t_days)
n_tau  <- nrow(tau_tab)

# rho = 0 uses the independence limit, where the copula factor reduces to S1 * S0
chr_all_rho <- function(mu0, mu1, sigma, time, rho_vec) {
  z0 <- (log(time) - mu0) / sigma
  z1 <- (log(time) - mu1) / sigma
  S0 <- 1 - pnorm(z0); lambda0 <- dnorm(z0) / (sigma * time) / S0
  S1 <- 1 - pnorm(z1); lambda1 <- dnorm(z1) / (sigma * time) / S1
  sapply(rho_vec, function(rho) {
    if (rho == 0) {
      w   <- S1 * S0
      num <- mean(lambda1 * w)
      den <- mean(lambda0 * w)
    } else {
      cf  <- (S1^(-rho) + S0^(-rho) - 1)^(-(1 / rho) - 1)
      num <- mean(lambda1 * S1^(-rho) * cf)
      den <- mean(lambda0 * S0^(-rho) * cf)
    }
    r <- num / den
    if (!is.finite(r) || r <= 0) NA_real_ else r
  })
}

draws <- array(NA_real_, dim = c(n_post, n_t, n_tau))
t_start <- Sys.time()
for (s in seq_len(n_post)) {
  for (j in seq_len(n_t)) {
    draws[s, j, ] <- chr_all_rho(full$mu0[s, ], full$mu1[s, ], full$sigma[s],
                                 t_days[j], tau_tab$rho)
  }
  if (s %% 1000 == 0)
    cat(sprintf("  %d / %d draws, %.1f min\n", s, n_post,
                as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
}

res <- do.call(rbind, lapply(seq_len(n_tau), function(k) {
  do.call(rbind, lapply(seq_len(n_t), function(j) {
    d <- draws[, j, k]; d <- d[is.finite(d)]
    data.frame(label = tau_tab$label[k], tau = round(tau_tab$tau[k], 3),
               rho = round(tau_tab$rho[k], 3), time_years = t_years[j],
               HR = mean(d), X2.5. = unname(quantile(d, 0.025)),
               X97.5. = unname(quantile(d, 0.975)))
  }))
}))
res[, c("HR", "X2.5.", "X97.5.")] <- round(res[, c("HR", "X2.5.", "X97.5.")], 3)

cat("\nCHR(t) under AFT-BART-SP\n")
print(res, row.names = FALSE)

write.csv(res, file.path(out_dir, "chr_benchmark_results.csv"), row.names = FALSE)
saveRDS(list(results = res, tau_tab = tau_tab, draws = draws, t_years = t_years),
        file.path(out_dir, "chr_benchmark_results.rds"))

cat("\nSaved to:", out_dir, "\n")
