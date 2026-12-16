# Covariate benchmark, step 1
# Fit AFT-BART-SP with all six covariates and with each covariate left out

library(AFTrees)
library(speff2trial)
library(parallel)

out_dir  <- file.path("output", "benchmark", "fits")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

n_cores  <- 1
mc_total <- 5000
burnin   <- 1000
n_post   <- mc_total - burnin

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

saveRDS(actg, file.path(out_dir, "actg_analysis_data.rds"))

cov_names <- paste0("X", 1:6)
models <- c(list(full = cov_names),
            setNames(lapply(cov_names, function(v) setdiff(cov_names, v)),
                     paste0("drop_", cov_names)))

fit_one <- function(k) {
  name <- names(models)[k]
  file <- file.path(out_dir, paste0("fit_", name, ".rds"))
  if (file.exists(file)) return(paste(name, ": already exists, skipped"))

  set.seed(2025 + k - 1)
  vars    <- c("A", models[[name]])
  X_train <- as.matrix(actg[, vars])
  X_A0    <- X_train; X_A0[, "A"] <- 0
  X_A1    <- X_train; X_A1[, "A"] <- 1

  t_start <- Sys.time()
  fit <- AFTrees(
    x.train       = X_train,
    y.train       = as.numeric(actg$Y),
    status        = as.numeric(actg$delta),
    x.test        = rbind(X_A0, X_A1),
    ndpost        = n_post,
    nskip         = burnin,
    ntree         = 50,
    nonparametric = FALSE,
    verbose       = FALSE
  )
  minutes <- as.numeric(difftime(Sys.time(), t_start, units = "mins"))

  saveRDS(list(model      = name,
               covariates = models[[name]],
               mu0        = fit$m.test[, 1:n],
               mu1        = fit$m.test[, (n + 1):(2 * n)],
               sigma      = as.numeric(fit$sigma),
               minutes    = minutes),
          file)
  paste(name, ": done in", round(minutes, 1), "min")
}

msgs <- if (n_cores > 1) {
  mclapply(seq_along(models), fit_one, mc.cores = n_cores, mc.preschedule = FALSE)
} else {
  lapply(seq_along(models), fit_one)
}
print(unlist(msgs))

# dimensions, average treatment shift and sigma for each model
check <- do.call(rbind, lapply(names(models), function(name) {
  f <- readRDS(file.path(out_dir, paste0("fit_", name, ".rds")))
  data.frame(model        = name,
             draws        = nrow(f$mu0),
             n            = ncol(f$mu0),
             n_sigma      = length(f$sigma),
             mean_shift   = round(mean(f$mu1 - f$mu0), 3),
             mean_sigma   = round(mean(f$sigma), 3),
             minutes      = round(f$minutes, 1))
}))
print(check, row.names = FALSE)
