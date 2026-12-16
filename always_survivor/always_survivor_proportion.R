# ACTG 175: always-survivor proportion pi_AS(t) under the three AFT models

library(AFTrees)
library(truncnorm)
library(speff2trial)
library(survival)
library(copula)
library(dplyr)
library(tidyr)

out_dir <- "output"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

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
n <- nrow(actg)
cat("Remaining N:", n, "\n")

Xmat <- as.matrix(actg[, paste0("X", 1:6)])

# same sampler as main_analysis/aft_parametric.R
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

# the outcome models do not depend on rho, so each model is fitted once
mc_total <- 5000
burnin   <- 1000
keep     <- (burnin + 1):mc_total

cat("Fitting AFT-Parametric ...\n")
set.seed(2025)
fit_p <- run_mcmc_aft(
  dat         = actg,
  mc_total    = mc_total,
  b0          = rep(0, 8),
  B0          = diag(1e4, 8),
  a0          = 0.01,
  b0_sigma    = 0.01,
  a_rho       = 1,
  b_rho       = 1,
  beta_init   = rep(0, 8),
  sigma2_init = 1,
  rho_init    = 1,
  store_Z     = FALSE
)
beta_p  <- fit_p$beta[keep, ]
sigma_p <- sqrt(fit_p$sigma2[keep])
mu1_p   <- beta_p %*% t(cbind(1, 1, Xmat))
mu0_p   <- beta_p %*% t(cbind(1, 0, Xmat))

X_train <- as.matrix(actg[, c("A", paste0("X", 1:6))])
X_A0 <- X_train; X_A0[, "A"] <- 0
X_A1 <- X_train; X_A1[, "A"] <- 1

# first n rows of x.test have A = 0, next n rows A = 1
fit_bart <- function(np) {
  AFTrees(
    x.train  = X_train,
    y.train  = as.numeric(actg$Y),
    status   = as.numeric(actg$delta),
    x.test   = rbind(X_A0, X_A1),
    ndpost   = mc_total - burnin,
    nskip    = burnin,
    ntree    = 50,
    nonparametric = np,
    verbose  = FALSE
  )
}

cat("Fitting AFT-BART-SP ...\n")
set.seed(2025); fit_sp <- fit_bart(FALSE)
cat("Fitting AFT-BART-NP ...\n")
set.seed(2025); fit_np <- fit_bart(TRUE)

mu0_sp   <- fit_sp$m.test[, 1:n]
mu1_sp   <- fit_sp$m.test[, (n + 1):(2 * n)]
sigma_sp <- fit_sp$sigma

mu0_np   <- fit_np$m.test[, 1:n]
mu1_np   <- fit_np$m.test[, (n + 1):(2 * n)]
sigma_np <- fit_np$sigma

print(list(param = c(dim(mu0_p),  length(sigma_p)),
           sp    = c(dim(mu0_sp), length(sigma_sp)),
           np    = c(dim(mu0_np), length(sigma_np))))

# survival functions, posterior draws by participants
clayton_C <- function(u, v, rho) {
  if (rho < 1e-8) return(u * v)
  (u^(-rho) + v^(-rho) - 1)^(-1 / rho)
}

S_gauss <- function(t, mu, sigma) {
  pnorm((log(t) - mu) / sigma, lower.tail = FALSE)
}

# DP mixture residual, same truncation as main_analysis/aft_bart_np.R
S_mix <- function(t, mu, sigma, mix_prop, locations, mass = 0.999) {
  S <- matrix(NA_real_, nrow(mu), ncol(mu))
  for (m in seq_len(nrow(mu))) {
    w      <- mix_prop[m, ]
    o      <- order(w, decreasing = TRUE)
    keep_k <- o[cumsum(w[o]) <= mass | seq_along(o) == 1]
    pi_k   <- w[keep_k] / sum(w[keep_k])
    th_k   <- locations[m, keep_k]
    z      <- outer(log(t) - mu[m, ], th_k, "-") / sigma[m]
    S[m, ] <- as.vector(pnorm(z, lower.tail = FALSE) %*% pi_k)
  }
  S
}

S_list <- list(
  "AFT-Parametric" = function(t, a) S_gauss(t, if (a == 1) mu1_p  else mu0_p,  sigma_p),
  "AFT-BART-SP"    = function(t, a) S_gauss(t, if (a == 1) mu1_sp else mu0_sp, sigma_sp),
  "AFT-BART-NP"    = function(t, a) S_mix(t, if (a == 1) mu1_np else mu0_np, sigma_np,
                                          fit_np$mix.prop, fit_np$locations)
)

# pi_AS(t), tau = 0 is the independence reference
t_years  <- seq(0.25, 2.5, by = 0.25)
tau_grid <- c(0, 0.1, 0.3, 0.5)

res <- list()
for (model in names(S_list)) {
  cat("Computing pi_AS for", model, "...\n")
  for (k in seq_along(t_years)) {
    tt <- t_years[k] * 365.25
    S1 <- S_list[[model]](tt, 1)
    S0 <- S_list[[model]](tt, 0)
    for (tau in tau_grid) {
      rho   <- 2 * tau / (1 - tau)
      draws <- rowMeans(clayton_C(S1, S0, rho))
      res[[length(res) + 1]] <- data.frame(
        method   = model,
        time     = t_years[k],
        tau      = tau,
        rho      = round(rho, 3),
        mean     = mean(draws),
        lo       = unname(quantile(draws, 0.025)),
        hi       = unname(quantile(draws, 0.975)),
        lower_bd = mean(S1 * S0),
        upper_bd = mean(pmin(S1, S0)),
        S1bar    = mean(S1),
        S0bar    = mean(S0)
      )
    }
  }
}
as_df <- bind_rows(res) %>%
  mutate(method = factor(method, levels = names(S_list)))

write.csv(as_df, file.path(out_dir, "actg175_as_proportion_all.csv"), row.names = FALSE)

cat("\n===== pi_AS(t) results =====\n")
print(as_df %>% mutate(across(mean:S0bar, ~ round(.x, 3))), row.names = FALSE)

cat("\n===== Checks 1-3 (all should be TRUE) =====\n")
# checks
chk1 <- as_df %>% group_by(method) %>%
  summarise(check1_bounds = all(mean >= lower_bd - 1e-10 & mean <= upper_bd + 1e-10))
chk2 <- as_df %>% group_by(method, time) %>% arrange(tau, .by_group = TRUE) %>%
  summarise(ok = all(diff(mean) > 0), .groups = "drop") %>%
  group_by(method) %>% summarise(check2_incr_in_tau = all(ok))
chk3 <- as_df %>% group_by(method, tau) %>% arrange(time, .by_group = TRUE) %>%
  summarise(ok = all(diff(mean) < 0), .groups = "drop") %>%
  group_by(method) %>% summarise(check3_decr_in_t = all(ok))
print(chk1 %>% left_join(chk2, by = "method") %>% left_join(chk3, by = "method"))

cat("\n===== Check 4: Monte Carlo (two numbers should differ by < 0.003) =====\n")
# Monte Carlo check of the closed form at one posterior draw
set.seed(2026)
m_mc   <- sample(nrow(mu1_sp), 1)
tt_mc  <- 1.5 * 365.25
rho_mc <- 2 * 0.5 / (1 - 0.5)
s1_mc  <- as.vector(S_gauss(tt_mc, mu1_sp[m_mc, , drop = FALSE], sigma_sp[m_mc]))
s0_mc  <- as.vector(S_gauss(tt_mc, mu0_sp[m_mc, , drop = FALSE], sigma_sp[m_mc]))
n_mc   <- 2e5
i_mc   <- sample(n, n_mc, replace = TRUE)
U_mc   <- rCopula(n_mc, claytonCopula(rho_mc))
print(c(formula     = mean(clayton_C(s1_mc, s0_mc, rho_mc)),
        monte_carlo = mean(U_mc[, 1] <= s1_mc[i_mc] & U_mc[, 2] <= s0_mc[i_mc])))

cat("\n===== Check 5: model-based S vs Kaplan-Meier (should be close) =====\n")
km    <- survfit(Surv(Y, delta) ~ A, data = actg)
km_at <- summary(km, times = t_years * 365.25, extend = TRUE)
km_df <- data.frame(
  time = km_at$time / 365.25,
  arm  = ifelse(grepl("A=1", as.character(km_at$strata)), "KM_A1", "KM_A0"),
  KM   = km_at$surv
) %>%
  mutate(time = round(time, 2)) %>%
  pivot_wider(names_from = arm, values_from = KM)
check5 <- as_df %>% filter(tau == 0) %>%
  select(method, time, S0bar, S1bar) %>%
  mutate(time = round(time, 2)) %>%
  left_join(km_df, by = "time") %>%
  mutate(across(c(S0bar, S1bar, KM_A0, KM_A1), ~ round(.x, 3))) %>%
  select(method, time, KM_A0, S0bar, KM_A1, S1bar)
print(as.data.frame(check5), row.names = FALSE)

cat("\n===== Check 6: robustness across models =====\n")
cmp <- as_df %>% filter(tau > 0) %>%
  select(method, time, tau, mean) %>%
  pivot_wider(names_from = method, values_from = mean) %>%
  mutate(max_diff = pmax(`AFT-Parametric`, `AFT-BART-SP`, `AFT-BART-NP`) -
                    pmin(`AFT-Parametric`, `AFT-BART-SP`, `AFT-BART-NP`))
print(as.data.frame(cmp %>% mutate(across(-c(time, tau), ~ round(.x, 3)))), row.names = FALSE)
cat("Largest difference across models:", round(max(cmp$max_diff), 3), "\n")

cat("\nDone. Results saved to:", out_dir, "\n")
