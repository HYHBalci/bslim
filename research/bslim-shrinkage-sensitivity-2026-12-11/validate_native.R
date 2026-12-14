# Reparameterize the native treatment transition to use lambda ~ HC(0, scale).
# The prognostic forest and all outcome and variance transitions remain native.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 2L)
trial_ids <- as.integer(strsplit(args[1], ",", fixed = TRUE)[[1]])
scales <- as.numeric(strsplit(args[2], ",", fixed = TRUE)[[1]])
keep <- if (length(args) >= 3L) as.integer(args[3]) else 2000L
out <- file.path("tmp", "bslim-scale-validation-20261211")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(BSLIM_PILOT_LOAD_ONLY = "1", BSLIM_PILOT_PARTICIPANTS = "1",
           BSLIM_PILOT_WORK = out)
# Load the exact generator, archive checks and chain diagnostics used in issue #5.
old_command_args <- commandArgs
commandArgs <- function(trailingOnly = FALSE) if (trailingOnly) c("7001", "7350") else old_command_args()
source("research/sechidis-comparison-2026-12-07/native-pilot/fit_trials.R")
rm(commandArgs)
paths <- .joint_paths()
native_transition <- get("updateLinearTreatmentCpp_cpp_old", asNamespace("bslim"))

scaled_sampler <- function(scale) {
  sampler <- bslim::bcf_linear_probit
  scope <- new.env(parent = asNamespace("bslim"))
  scope$updateLinearTreatmentCpp_cpp_old <- function(...) {
    a <- list(...)
    stopifnot(a$sample_global_prior == "hc-hs", a$unlink, a$gibbs,
              !a$regularize_ATE, length(a$beta_int) == 0L)
    p <- length(a$beta)
    a$X_design <- a$X_design * scale
    a$XtX_design <- a$XtX_design * scale^2
    a$beta <- a$beta / scale
    a$tau_beta <- a$tau_beta / scale
    a$nu <- a$nu * scale^2
    result <- do.call(native_transition, a)
    result$params[4L + seq_len(p)] <- result$params[4L + seq_len(p)] * scale
    result$params[4L + p + seq_len(p)] <- result$params[4L + p + seq_len(p)] * scale
    result$params[4L + 2L*p + seq_len(p)] <- result$params[4L + 2L*p + seq_len(p)] / scale^2
    result
  }
  environment(sampler) <- scope
  sampler
}

for (trial in trial_ids) {
  d <- gen(trial)
  archive <- jsonlite::read_json(file.path("tmp", "mark-eb-issue-5", sprintf("fit-%d.json", trial)),
                                simplifyVector = TRUE)
  stopifnot(identical(d$sc, archive$scenario), max(abs(cbind(1, d$X) - archive$H_train)) < 1e-14)
  for (scale in scales) {
    target <- file.path(out, sprintf("trial-%d-scale-%g-keep-%d.rds", trial, scale, keep))
    if (file.exists(target)) next
    sampler <- scaled_sampler(scale)
    samples <- lapply(1:4, function(chain) {
      seed <- 31100000L + trial*10L + chain
      gp <- list(standardize = FALSE, standardize_cov = FALSE, propensity_covariate = "none",
                 adaptive_coding = FALSE, orthogonalize = FALSE, interaction_rule = "none",
                 sample_global_prior = "hc-hs", unlink = TRUE, gibbs = TRUE,
                 regularize_ATE = FALSE, random_seed = seed, verbose = FALSE,
                 sigma2_global_init = 1)
      set.seed(seed)
      fit <- sampler(X_train = d$X, Z_train = d$A - .5, y_train = d$y - mean(d$y),
                     propensity_train = rep(.5, nrow(d$X)), num_gfr = 1L, num_burnin = 500L,
                     num_mcmc = keep, general_params = gp,
                     prognostic_forest_params = list(num_trees = 10L, sigma2_leaf_init = .2,
                                                     sigma2_leaf_scale = .1))
      stopifnot(isTRUE(fit$model_params$hchs_variance_scope))
      cbind(as.numeric(fit$alpha), matrix(fit$Beta, nrow = keep),
            matrix(fit$Tau, nrow = keep), as.numeric(fit$sigma2_global_samples))
    })
    k <- ncol(d$H)
    targets <- lapply(samples, function(m) cbind(m[, 1:k], m[, 1:k] %*% t(d$H)))
    diagnostic <- vapply(seq_len(ncol(targets[[1]])),
                         function(j) chain_stats(sapply(targets, function(m) m[, j])), numeric(3))
    raw <- do.call(rbind, samples)
    if (scale == 1 && keep == archive$keep) {
      old <- matrix(readBin(file.path("tmp", "mark-eb-issue-5", sprintf("fit-%d.bin", trial)),
                            "double", n = 4L*keep*archive$ncols, size = 8L, endian = "little"),
                    ncol = archive$ncols)
      stopifnot(max(abs(raw[, 1:k] - old[, 1:k])) < 1e-12)
    }
    saveRDS(list(trial = trial, scale = scale, keep = keep, raw = raw, diagnostic = diagnostic), target)
    jsonlite::write_json(list(trial = trial, scale = scale, keep = keep, raw = raw,
                             diagnostics = c(max_rhat = max(diagnostic[1, ]),
                                             min_bulk = min(diagnostic[2, ]), min_tail = min(diagnostic[3, ]))),
                         sub("rds$", "json", target), matrix = "rowmajor", digits = 16, auto_unbox = TRUE)
    cat(sprintf("Validated native trial %d scale %g keep %d Rhat %.4f bulk %.0f tail %.0f\n",
                trial, scale, keep, max(diagnostic[1, ]), min(diagnostic[2, ]), min(diagnostic[3, ])))
    flush.console()
  }
}
