# ACTG 175: CHR(t) under AFT-BART-NP

library(AFTrees)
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

# CHR(t) under the Clayton copula, averaged over all N participants
compute_HR_clayton <- function(dat, mu0, mu1, sigma, rho, time) {

  n <- nrow(dat)

  z0 <- (log(time) - mu0) / sigma
  S0 <- 1 - pnorm(z0)
  f0 <- dnorm(z0) / (sigma * time)
  lambda0 <- f0 / S0

  z1 <- (log(time) - mu1) / sigma
  S1 <- 1 - pnorm(z1)
  f1 <- dnorm(z1) / (sigma * time)
  lambda1 <- f1 / S1

  copula_factor <- (S1^(-rho) + S0^(-rho) - 1)^(-(1/rho) - 1)

  num <- mean(lambda1 * (S1)^(-rho) * copula_factor)
  den <- mean(lambda0 * (S0)^(-rho) * copula_factor)

  HR_t <- num / den

  list(
    HR_t    = HR_t,
    S0      = S0,
    S1      = S1,
    lambda0 = lambda0,
    lambda1 = lambda1
  )
}

compute_HR_clayton_scalar <- function(dat, mu0, mu1, sigma, rho, time) {
  out <- compute_HR_clayton(dat, mu0, mu1, sigma, rho, time)
  if (is.na(out$HR_t) || !is.finite(out$HR_t) || out$HR_t <= 0) return(NA_real_)
  out$HR_t
}

# residual is a DP mixture of normals, truncated at 99.9% of the mixture weight
compute_HR_clayton_np <- function(mu0, mu1, sigma, mixprop, locations, rho, time) {
  o    <- order(mixprop, decreasing = TRUE)
  keep <- o[cumsum(mixprop[o]) <= 0.999 | seq_along(o) == 1]
  pi_k <- mixprop[keep] / sum(mixprop[keep])
  th_k <- locations[keep]

  z0 <- outer(log(time) - mu0, th_k, "-") / sigma
  z1 <- outer(log(time) - mu1, th_k, "-") / sigma

  S0 <- as.vector(pnorm(z0, lower.tail = FALSE) %*% pi_k)
  S1 <- as.vector(pnorm(z1, lower.tail = FALSE) %*% pi_k)
  lambda0 <- as.vector(dnorm(z0) %*% pi_k) / (sigma * time * S0)
  lambda1 <- as.vector(dnorm(z1) %*% pi_k) / (sigma * time * S1)

  copula_factor <- (S1^(-rho) + S0^(-rho) - 1)^(-(1/rho) - 1)
  t1 <- lambda1 * S1^(-rho) * copula_factor
  t0 <- lambda0 * S0^(-rho) * copula_factor
  ok <- is.finite(t1) & is.finite(t0)
  HR_t <- sum(t1[ok]) / sum(t0[ok])

  if (is.na(HR_t) || !is.finite(HR_t) || HR_t <= 0) return(NA_real_)
  HR_t
}

run_one_dataset <- function(dat_obs, mc_total, burnin, t_eval_vec,
                            a_rho = 0, b_rho = 5,
                            dataset_id = NA_integer_, plot_trace = FALSE) {

  n <- nrow(dat_obs)

  dat_A0 <- dat_obs; dat_A0$A <- 0
  dat_A1 <- dat_obs; dat_A1$A <- 1

  X_train             <- as.matrix(dat_obs[, c("A","X1","X2","X3","X4","X5","X6")])
  X_counterfactual_A0 <- as.matrix(dat_A0[, c("A","X1","X2","X3","X4","X5","X6")])
  X_counterfactual_A1 <- as.matrix(dat_A1[, c("A","X1","X2","X3","X4","X5","X6")])

  fit <- AFTrees(
    x.train  = X_train,
    # AFTrees log-transforms the event times internally
    y.train  = as.numeric(dat_obs$Y),
    status   = as.numeric(dat_obs$delta),
    x.test   = rbind(X_counterfactual_A0, X_counterfactual_A1),
    ndpost   = mc_total - burnin,
    nskip    = burnin,
    ntree    = 50,
    nonparametric = TRUE,
    verbose  = FALSE
  )

  t_eval_vec <- as.numeric(t_eval_vec)
  n_t <- length(t_eval_vec)
  n_post <- mc_total - burnin

  HR_draws_mat <- matrix(NA_real_, nrow = n_post, ncol = n_t)
  colnames(HR_draws_mat) <- as.character(t_eval_vec)

  for (s in seq_len(n_post)) {
    m_s_A0  <- fit$m.test[s, 1:n]
    m_s_A1  <- fit$m.test[s, (n+1):(2*n)]
    sigma_s <- fit$sigma[s]
    rho_s   <- runif(1, min = a_rho, max = b_rho)

    for (j in seq_len(n_t)) {
      t_eval <- t_eval_vec[j]
      HR_draws_mat[s, j] <- compute_HR_clayton_np(mu0 = m_s_A0, mu1 = m_s_A1, sigma = sigma_s,
                                                  mixprop   = fit$mix.prop[s, ],
                                                  locations = fit$locations[s, ],
                                                  rho = rho_s, time = t_eval)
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
  par(mfrow = c(3, 4), mar = c(3, 3, 3.5, 1))
  for (j in seq_len(n_t)) {
    draws <- HR_draws_mat[, j]
    draws <- draws[is.finite(draws)]
    plot(draws, type = "l", col = "steelblue",
         xlab = "Post-burnin iteration", ylab = "HR",
         main = paste0("t = ", t_eval_vec[j]))
    gw <- coda::geweke.diag(coda::as.mcmc(draws))
    mtext(paste0("Geweke z = ", round(gw$z, 2)), side = 3, line = 0.2, cex = 0.8)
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

writexl::write_xlsx(result_display, file.path(out_dir, "actg175_bart_np_result.xlsx"))
