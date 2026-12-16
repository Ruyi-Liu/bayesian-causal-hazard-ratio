# ACTG 175: CHR(t) under AFT-Parametric

library(truncnorm)
library(coda)
library(speff2trial)

data(ACTG175, package = "speff2trial")

# ZDV alone (arms = 0) vs ZDV + ddI (arms = 1)
dat <- subset(ACTG175, arms %in% c(0, 1))

actg <- data.frame(
  id    = 1:nrow(dat),
  A     = as.numeric(dat$arms == 1),
  X1    = dat$cd40,
  X2    = dat$cd80,
  X3    = dat$age,
  X4    = dat$karnof,
  X5    = dat$symptom,
  X6    = dat$str2,
  Y     = dat$days,
  delta = dat$cens
)

actg <- actg[actg$Y > 0, ]
actg <- actg[complete.cases(actg[, paste0("X", 1:6)]), ]
cat("Remaining N:", nrow(actg), "\n")

# Gibbs sampler for the log-normal AFT model with censored log-times imputed
run_mcmc_aft <- function(dat,
                         mc_total   = 5000,
                         b0       = rep(0, 4),
                         B0       = diag(1e4, 4),
                         a0       = 0.01,
                         b0_sigma = 0.01,
                         a_rho    = 0,
                         b_rho    = 5,
                         beta_init   = rep(0, 4),
                         sigma2_init = 1,
                         rho_init    = 1,
                         store_Z  = FALSE) {

  n <- nrow(dat)

  W <- cbind(1, dat$A, dat$X1, dat$X2, dat$X3, dat$X4, dat$X5, dat$X6)
  p <- ncol(W)

  if (length(b0) != p) stop("Length of b0 must match number of columns in W.")
  if (!all(dim(B0) == c(p, p))) stop("B0 must be a p x p matrix.")

  Y     <- dat$Y
  delta <- dat$delta

  beta_draws   <- matrix(NA_real_, nrow = mc_total, ncol = p)
  sigma2_draws <- numeric(mc_total)
  rho_draws    <- numeric(mc_total)
  if (store_Z) {
    Z_draws <- matrix(NA_real_, nrow = mc_total, ncol = n)
  } else {
    Z_draws <- NULL
  }

  beta  <- beta_init
  sigma2 <- sigma2_init
  rho   <- rho_init

  B0_inv <- solve(B0)

  for (iter in seq_len(mc_total)) {
    Z <- numeric(n)

    # impute censored log-times from the truncated normal
    idx_obs <- which(delta == 1)
    Z[idx_obs] <- log(Y[idx_obs])

    idx_cens <- which(delta == 0)
    if (length(idx_cens) > 0) {
      mu_c    <- as.vector(W[idx_cens, , drop = FALSE] %*% beta)
      sigma   <- sqrt(sigma2)
      lower_c <- log(Y[idx_cens])
      Z[idx_cens] <-  rtruncnorm(length(idx_cens), a = lower_c, b = Inf, mean = mu_c, sd = sigma)
    }

    # beta | Z, sigma2
    Bn_inv <- B0_inv + (1 / sigma2) * crossprod(W)
    Bn     <- solve(Bn_inv)
    bn <- Bn %*% (B0_inv %*% b0 + (1 / sigma2) * crossprod(W, Z))

    L <- chol(Bn)
    z_norm <- rnorm(p)
    beta   <- as.vector(bn + t(L) %*% z_norm)

    # sigma2 | beta, Z
    r <- Z - as.vector(W %*% beta)

    a_post <- a0 + n / 2
    b_post <- b0_sigma + 0.5 * sum(r^2)

    sigma2 <- 1 / rgamma(1, shape = a_post, rate = b_post)

    rho <- runif(1, min = a_rho, max = b_rho)

    beta_draws[iter, ]   <- beta
    sigma2_draws[iter]   <- sigma2
    rho_draws[iter]      <- rho
    if (store_Z) {
      Z_draws[iter, ] <- Z
    }
  }

  colnames(beta_draws) <- c("beta0", "betaA", "betaX1", "betaX2", "betaX3", "betaX4", "betaX5", "betaX6")

  list(
    beta   = beta_draws,
    sigma2 = sigma2_draws,
    rho    = rho_draws,
    Z      = Z_draws,
    W      = W
  )
}

# CHR(t) under the Clayton copula, averaged over all N participants
compute_HR_clayton <- function(dat, beta, sigma, rho, time) {

  n <- nrow(dat)

  compute_surv_hazard_a <- function(dat, beta, sigma, t, a) {

    W <- cbind(1, a, dat$X1, dat$X2, dat$X3, dat$X4, dat$X5, dat$X6)
    mu <- as.vector(W %*% beta)
    z  <- (log(t) - mu) / sigma
    S  <- 1 - pnorm(z)
    f  <- (1 / t) * dnorm(z) * (1 / sigma)
    lambda <- f / S
    data.frame(S = S, lambda = lambda)
  }

  res1 <- compute_surv_hazard_a(dat, beta, sigma, time, a = 1)
  res0 <- compute_surv_hazard_a(dat, beta, sigma, time, a = 0)

  S1      <- res1$S
  lambda1 <- res1$lambda

  S0      <- res0$S
  lambda0 <- res0$lambda

  copula_factor <- (S1^(-rho) + S0^(-rho) - 1)^(-(1/rho) - 1)

  num <- mean(lambda1 * S1^(-rho) * copula_factor)
  den <- mean(lambda0 * S0^(-rho) * copula_factor)

  HR_t <- num / den

  list(
    HR_t    = HR_t,
    S0      = S0,
    S1      = S1,
    lambda0 = lambda0,
    lambda1 = lambda1
  )
}

compute_HR_clayton_scalar <- function(dat, beta, sigma, rho, time) {
  out <- compute_HR_clayton(dat, beta, sigma, rho, time)
  if (is.na(out$HR_t) || !is.finite(out$HR_t) || out$HR_t <= 0) return(NA_real_)
  out$HR_t
}

run_one_dataset <- function(dat_obs, mc_total, burnin, t_eval_vec,
                            a_rho = 0, b_rho = 5,
                            dataset_id = NA_integer_, plot_trace = FALSE) {

  fit <- run_mcmc_aft(
    dat        = dat_obs,
    mc_total     = mc_total,
    b0         = rep(0, 8),
    B0         = diag(1e4, 8),
    a0         = 0.01,
    b0_sigma   = 0.01,
    a_rho      = a_rho,
    b_rho      = b_rho,
    beta_init  = rep(0, 8),
    sigma2_init = 1,
    rho_init    = 1,
    store_Z     = FALSE
  )

  t_eval_vec <- as.numeric(t_eval_vec)
  n_t <- length(t_eval_vec)
  n_post <- mc_total - burnin

  HR_draws_mat <- matrix(NA_real_, nrow = n_post, ncol = n_t)
  colnames(HR_draws_mat) <- as.character(t_eval_vec)

  for (s in seq(burnin + 1, mc_total)) {
    idx   <- s - burnin

    beta_s  <- fit$beta[s, ]
    sigma_s <- sqrt(fit$sigma2[s])
    rho_s   <- fit$rho[s]

    for (j in seq_len(n_t)) {
      t_eval <- t_eval_vec[j]
      HR_draws_mat[idx, j] <- compute_HR_clayton_scalar(
        dat   = dat_obs,
        beta  = beta_s,
        sigma = sigma_s,
        rho   = rho_s,
        time  = t_eval
      )
    }
  }

  if (plot_trace && n_t == 1) {
    plot(HR_draws_mat[, 1], type = "l",
         xlab = "Post-burn-in iteration",
         ylab = "HR(t)",
         main = paste0("HR trace at t=", t_eval_vec[1]))
  }

  out_rows <- lapply(seq_len(n_t), function(j) {
    draws <- HR_draws_mat[, j]
    draws <- draws[is.finite(draws)]

    data.frame(
      time        = t_eval_vec[j],
      HR       = mean(draws),
      SD         = sd(draws),
      X2.5.       = unname(quantile(draws, 0.025)),
      X97.5.      = unname(quantile(draws, 0.975)),
      dataset_id  = dataset_id,
      stringsAsFactors = FALSE
    )
  })

  # traceplots and Geweke diagnostics
  par(mfrow = c(3, 4), mar = c(3, 3, 2, 1))
  for (j in seq_len(n_t)) {
    draws <- HR_draws_mat[, j]
    draws <- draws[is.finite(draws)]
    plot(draws, type = "l", col = "steelblue",
         xlab = "Post-burnin iteration", ylab = "HR",
         main = paste0("t = ", t_eval_vec[j]))
    gw <- coda::geweke.diag(coda::as.mcmc(draws))
    mtext(paste0("Geweke z = ", round(gw$z, 2)), side = 3, cex = 0.8)
  }
  par(mfrow = c(1, 1))

  do.call(rbind, out_rows)

}

t_targets_years <- seq(0.25, 2.5, by = 0.25)
t_targets <- t_targets_years * 365.25

tau_vals <- c(0.1, 0.3, 0.5)
rho_vals <- 2 * tau_vals / (1 - tau_vals)

out_dir <- "output"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

set.seed(2025)

all_results <- do.call(rbind, lapply(seq_along(tau_vals), function(i) {
  tau <- tau_vals[i]
  rho <- rho_vals[i]

  res <- run_one_dataset(
    dat_obs    = actg,
    mc_total   = 5000,
    burnin     = 1000,
    t_eval_vec = t_targets,
    a_rho      = rho,
    b_rho      = rho,
    dataset_id = i
  )

  res$tau <- tau
  res$rho <- round(rho, 3)
  res
}))

all_results[, c("HR", "SD", "X2.5.", "X97.5.")] <- round(all_results[, c("HR", "SD", "X2.5.", "X97.5.")], 3)
all_results$time_years <- all_results$time / 365.25

result_display <- all_results[, c("tau", "rho", "time_years", "HR", "X2.5.", "X97.5.")]
print(result_display)

writexl::write_xlsx(result_display, file.path(out_dir, "actg175_param_result.xlsx"))
