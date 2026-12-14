# Fresh end-to-end B-SLIM fits with an explicit half-Cauchy scale in the C++ Gibbs update.
arguments <- commandArgs(trailingOnly = TRUE)
stopifnot(length(arguments) >= 1L)
requested_trials <- as.integer(strsplit(arguments[1], ",", fixed = TRUE)[[1]])
requested_scales <- if (length(arguments) >= 2L) as.numeric(strsplit(arguments[2], ",", fixed = TRUE)[[1]]) else c(.5, 1, 2, 4, 8)
require_nuisance <- Sys.getenv("BSLIM_REQUIRE_NUISANCE") == "1"
work <- file.path("tmp", "bslim-full-scale-refits-20261211")
dir.create(work, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(BSLIM_PILOT_LOAD_ONLY = "1", BSLIM_PILOT_PARTICIPANTS = "1", BSLIM_PILOT_WORK = work)
saved_command_args <- commandArgs
commandArgs <- function(trailingOnly = FALSE) if (trailingOnly) c("7001", "7350") else saved_command_args()
source("research/sechidis-comparison-2026-12-07/native-pilot/fit_trials.R")
rm(commandArgs)
manifest <- jsonlite::read_json(file.path(work, "kernel", "manifest.json"), simplifyVector = TRUE)
dyn.load(manifest$dll)
source(manifest$wrapper)

make_sampler <- function(local_scale) {
  sampler <- bslim::bcf_linear_probit
  scope <- new.env(parent = asNamespace("bslim"))
  scope$updateLinearTreatmentCpp_cpp_old <- function(...) {
    updateLinearTreatmentScale(..., local_prior_scale = local_scale)
  }
  environment(sampler) <- scope
  sampler
}

for (trial in requested_trials) {
  d <- gen(trial)
  archived <- jsonlite::read_json(file.path("tmp", "mark-eb-issue-5", sprintf("fit-%d.json", trial)),
                                 simplifyVector = TRUE)
  stopifnot(d$sc == archived$scenario, max(abs(cbind(1, d$X) - archived$H_train)) < 1e-14,
            max(abs(d$H - archived$H)) < 1e-14, max(abs(d$truth - archived$truth)) < 1e-14)
  diagnostic_profiles <- d$H
  k <- ncol(d$H)
  for (scale in requested_scales) {
    target <- file.path(work, sprintf("fit-%d-scale-%g.json", trial, scale))
    minimum_retained <- 1000L
    if (file.exists(target)) {
      previous <- jsonlite::read_json(target, simplifyVector = TRUE)
      nuisance_ok <- previous$nuisance_diagnostics[1] < 1.01 && min(previous$nuisance_diagnostics[2:3]) > 400
      if (isTRUE(previous$valid) && (!require_nuisance || nuisance_ok)) next
      minimum_retained <- min(16000L, 2L * previous$keep)
    }
    started <- proc.time()[[3L]]
    sampler <- make_sampler(scale)
    lengths <- c(1000L, 2000L, 4000L, 8000L, 16000L)
    for (retained in lengths[lengths >= minimum_retained]) {
      chains <- lapply(1:4, function(chain) {
        seed <- 31100000L + trial*10L + chain
        gp <- list(standardize = FALSE, standardize_cov = FALSE, propensity_covariate = "none",
                   adaptive_coding = FALSE, orthogonalize = FALSE, interaction_rule = "none",
                   sample_global_prior = "hc-hs", unlink = TRUE, gibbs = TRUE,
                   regularize_ATE = FALSE, random_seed = seed, verbose = FALSE,
                   sigma2_global_init = 1)
        set.seed(seed)
        fit <- sampler(X_train = d$X, Z_train = d$A - .5, y_train = d$y - mean(d$y),
                       propensity_train = rep(.5, nrow(d$X)), num_gfr = 1L,
                       num_burnin = 500L, num_mcmc = retained, general_params = gp,
                       prognostic_forest_params = list(num_trees = 10L, sigma2_leaf_init = .2,
                                                       sigma2_leaf_scale = .1))
        stopifnot(isTRUE(fit$model_params$hchs_variance_scope),
                  fit$model_params$variance_prior_shape == 1,
                  fit$model_params$variance_prior_scale == .001)
        beta <- cbind(as.numeric(fit$alpha), matrix(fit$Beta, nrow = retained))
        prediction <- bslim::predict_linear_bcf(fit, X = d$H[c(1L, nrow(d$H)), -1, drop = FALSE],
                                               Z = rep(-.5, 2L))
        stopifnot(max(abs(prediction$tau_hat - d$H[c(1L, nrow(d$H)), , drop = FALSE] %*% t(beta))) < 1e-8)
        cbind(beta, matrix(fit$Tau, nrow = retained), as.numeric(fit$sigma2_global_samples))
      })
      targets <- lapply(chains, function(m) {
        cbind(m[, 1:k, drop = FALSE], m[, 1:k, drop = FALSE] %*% t(diagnostic_profiles))
      })
      diagnostic <- vapply(seq_len(ncol(targets[[1]])),
                           function(j) chain_stats(sapply(targets, function(m) m[, j])), numeric(3))
      # Record nuisance diagnostics alongside the coefficient/CATE certification.
      nuisance <- vapply((k+1L):ncol(chains[[1]]),
                         function(j) chain_stats(sapply(chains, function(m) log(m[, j]))), numeric(3))
      valid <- max(diagnostic[1, ]) < 1.01 && min(diagnostic[2:3, ]) > 400
      if (require_nuisance) valid <- valid && max(nuisance[1, ]) < 1.01 && min(nuisance[2:3, ]) > 400
      if (valid) break
    }
    raw <- do.call(rbind, chains)
    baseline_error <- NULL
    if (scale == 1 && retained == archived$keep) {
      original <- matrix(readBin(file.path("tmp", "mark-eb-issue-5", sprintf("fit-%d.bin", trial)),
                                 "double", n = 4L*retained*archived$ncols, size = 8L, endian = "little"),
                         ncol = archived$ncols)
      baseline_error <- max(abs(raw[, 1:k] - original[, 1:k]))
      stopifnot(baseline_error < 1e-12)
    }
    raw_path <- sub("json$", "bin", target)
    writeBin(as.double(raw), paste0(raw_path, ".tmp"), size = 8L, endian = "little")
    stopifnot(file.rename(paste0(raw_path, ".tmp"), raw_path))
    jsonlite::write_json(list(trial = trial, scenario = d$sc, scale = scale, n = nrow(d$X),
                             source_pin = manifest$source_pin, kernel_md5 = manifest$modified_md5,
                             ncols = ncol(raw), keep = retained, valid = valid,
                             diagnostics = c(max_rhat = max(diagnostic[1, ]),
                                             min_bulk = min(diagnostic[2, ]), min_tail = min(diagnostic[3, ])),
                             nuisance_diagnostics = c(max_rhat = max(nuisance[1, ]),
                                                      min_bulk = min(nuisance[2, ]), min_tail = min(nuisance[3, ])),
                             baseline_max_error = baseline_error, elapsed_seconds = proc.time()[[3L]] - started),
                         paste0(target, ".tmp"), digits = 16, auto_unbox = TRUE, null = "null")
    stopifnot(file.rename(paste0(target, ".tmp"), target))
    cat(sprintf("Full refit trial %d scale %g keep %d Rhat %.4f ESS %.0f/%.0f seconds %.1f valid %s\n",
                trial, scale, retained, max(diagnostic[1, ]), min(diagnostic[2, ]), min(diagnostic[3, ]),
                proc.time()[[3L]] - started, valid))
    flush.console()
  }
}
