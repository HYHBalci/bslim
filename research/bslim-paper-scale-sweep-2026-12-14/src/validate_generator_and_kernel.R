# Validate:
# 1) Paper data generator & 14-pair continuous_or_binary interaction basis
# 2) Interaction-enabled C++ scale kernel at a = 1 (exact replay vs unmodified bslim)
# 3) Interaction-enabled C++ scale kernel at a in {0.5, 8} against the exact
#    algebraic rescaled-design oracle using unmodified bslim::updateLinearTreatmentCpp_cpp_old
# 4) CATE reconstruction consistency vs bslim::predict_linear_bcf

repo_root <- normalizePath(".", winslash = "/")
lib_dir <- Sys.getenv("BSLIM_LIB", file.path(repo_root, "tmp", "issue4-bslim-lib"))
.libPaths(c(normalizePath(lib_dir, winslash = "/"), .libPaths()))

study_dir <- file.path(repo_root, "research", "bslim-paper-scale-sweep-2026-12-14")
source(file.path(study_dir, "src", "dgp_and_propensity.R"))

manifest <- jsonlite::read_json(
  file.path(study_dir, "local-output", "kernel", "manifest.json"),
  simplifyVector = TRUE
)
dyn.load(manifest$dll)
source(manifest$wrapper)

val_dir <- file.path(study_dir, "validation")
dir.create(val_dir, recursive = TRUE, showWarnings = FALSE)

cat("=== 1. Generator & Basis Validation ===\n")
d_lin <- generate_data_medical(n = 5000, is_te_hetero = TRUE, is_mu_nonlinear = FALSE,
                               seed = 101, scenario = "default", z_diff = 0.5)
d_nonlin <- generate_data_medical(n = 5000, is_te_hetero = TRUE, is_mu_nonlinear = TRUE,
                                  seed = 102, scenario = "mild_saturation", z_diff = 0.5)
d_hom <- generate_data_medical(n = 500, is_te_hetero = FALSE, is_mu_nonlinear = TRUE,
                               seed = 103, scenario = "default", z_diff = 0.5)

stopifnot(all(d_lin$x4 %in% c(-1, 1)))
stopifnot(all(sort(unique(d_lin$z)) == c(-0.5, 0.5)))
stopifnot(all(d_lin$z == d_lin$z_binary - 0.5))
stopifnot(max(abs(d_lin$y_hat - (d_lin$mu + (d_lin$z_binary - 0.5) * d_lin$tau))) < 1e-12)
stopifnot(all(d_hom$tau == 3))
stopifnot(max(abs(d_lin$tau - (1 + 2 * d_lin$x2 * d_lin$x4))) < 1e-12)
stopifnot(max(abs(d_nonlin$tau - (0.5 + 4 / (1 + exp(-0.4 * d_nonlin$x1))))) < 1e-12)
stopifnot(abs(mean(d_lin$x5_1)) < 0.05, abs(mean(d_lin$x5_2)) < 0.05)

X_test <- as.matrix(d_hom[, 1:6])
basis <- build_interaction_basis(X_test)
stopifnot(ncol(basis$pairs) == 14L)
# Verify x5_1:x5_2 (pair 5,6) is excluded
has_56 <- any(basis$pairs[1, ] == 5L & basis$pairs[2, ] == 6L)
stopifnot(!has_56)
cat("PASS: Generator equations, coding, and 14-pair interaction basis verified.\n")

# Helper: build sampler using new C++ interaction scale kernel
make_kernel_sampler <- function(scale_main, scale_int = scale_main) {
  sampler <- bslim::bcf_linear_probit
  scope <- new.env(parent = asNamespace("bslim"))
  scope$updateLinearTreatmentCpp_cpp_old <- function(...) {
    updateLinearTreatmentScaleInt(...,
      local_prior_scale_main = scale_main,
      local_prior_scale_int = scale_int)
  }
  environment(sampler) <- scope
  sampler
}

# Helper: exact algebraic rescaled-design oracle using unmodified bslim C++ kernel.
# Scaling W_main -> a_m * W_main, W_int -> a_i * W_int and transforming
# (beta, beta_int, tau_beta, nu) gives identical Gibbs conditionals for
# lambda_j ~ HC(0, a_m), lambda_jk ~ HC(0, a_i), lambda_glob ~ HC(0, 1).
native_transition <- get("updateLinearTreatmentCpp_cpp_old", asNamespace("bslim"))
make_oracle_sampler <- function(scale_main, scale_int = scale_main) {
  sampler <- bslim::bcf_linear_probit
  scope <- new.env(parent = asNamespace("bslim"))
  scope$updateLinearTreatmentCpp_cpp_old <- function(...) {
    a <- list(...)
    stopifnot(a$sample_global_prior == "hc-hs", isTRUE(a$unlink), isTRUE(a$gibbs),
              !isTRUE(a$regularize_ATE))
    p <- length(a$beta)
    q <- length(a$beta_int)
    s_vec <- c(rep(scale_main, p), rep(scale_int, q))
    a$X_design <- sweep(a$X_design, 2L, s_vec, "*")
    a$XtX_design <- (s_vec %o% s_vec) * a$XtX_design
    a$beta <- a$beta / scale_main
    if (q > 0L) a$beta_int <- a$beta_int / scale_int
    a$tau_beta <- a$tau_beta / s_vec
    a$nu <- a$nu * (s_vec^2)
    res <- do.call(native_transition, a)
    # params layout: [1:alpha, 2:tau_int, 3:tau_glob, 4:xi, beta(p), beta_int(q), tau_beta(p+q), nu(p+q)]
    idx_b <- 4L + seq_len(p + q)
    idx_t <- 4L + (p + q) + seq_len(p + q)
    idx_n <- 4L + 2L * (p + q) + seq_len(p + q)
    res$params[idx_b] <- res$params[idx_b] * s_vec
    res$params[idx_t] <- res$params[idx_t] * s_vec
    res$params[idx_n] <- res$params[idx_n] / (s_vec^2)
    res
  }
  environment(sampler) <- scope
  sampler
}

cat("\n=== 2. Kernel Validation (a=1 Exact Replay + a in {0.5, 8} Algebraic Oracle) ===\n")
d_val <- generate_data_medical(n = 250, is_te_hetero = TRUE, is_mu_nonlinear = TRUE,
                               seed = 20261214, scenario = "default", z_diff = 0.5)
X_v <- as.matrix(d_val[, 1:6])
pi_v <- if (requireNamespace("arm", quietly = TRUE)) {
  pairwise_logistic_propensity(X_v, d_val$z_binary)$training_probability
} else {
  d_val$pi_x
}
basis_v <- build_interaction_basis(X_v)

run_one <- function(sampler_fn, seed = 4242L) {
  gp <- list(
    cutpoint_grid_size = 100, standardize = TRUE,
    sample_sigma2_global = TRUE, sigma2_global_init = 1,
    sigma2_global_shape = 1, sigma2_global_scale = 0.001,
    propensity_covariate = "mu", adaptive_coding = FALSE,
    control_coding_init = -0.5, treated_coding_init = 0.5,
    random_seed = seed, num_chains = 1L,
    keep_burnin = FALSE, keep_gfr = FALSE, keep_every = 1L,
    verbose = FALSE, sample_global_prior = "hc-hs",
    unlink = TRUE, gibbs = TRUE, hn_scale = 1,
    propensity_seperate = "none",
    interaction_rule = "continuous_or_binary",
    standardize_cov = FALSE, simple_prior = FALSE,
    regularize_ATE = FALSE, sigma_residual = 0,
    use_ncp = FALSE, orthogonalize = FALSE, robust = FALSE, p0 = 0
  )
  set.seed(seed)
  fit <- sampler_fn(
    X_train = X_v, y_train = d_val$y, Z_train = d_val$z_binary - 0.5,
    propensity_train = pi_v, num_gfr = 5L, num_burnin = 40L, num_mcmc = 60L,
    general_params = gp, prognostic_forest_params = list(num_trees = 50L)
  )
  stopifnot(isTRUE(fit$model_params$hchs_variance_scope))
  stopifnot(identical(unname(fit$interaction_pairs), unname(basis_v$pairs)))
  s_y <- fit$model_params$outcome_scale
  beta_m <- matrix(fit$Beta[1, , ], nrow = 60L, ncol = 6L)
  bint_m <- matrix(fit$Beta_int[1, , ], nrow = 60L, ncol = 14L)
  coefs <- cbind(as.numeric(fit$alpha), beta_m, bint_m) * s_y
  tau_hat <- basis_v$H %*% t(coefs)
  list(fit = fit, coefs = coefs, tau = tau_hat,
       sigma2 = as.numeric(fit$sigma2_global_samples) * s_y^2,
       tau_glob = as.numeric(fit$Tau_glob),
       tau_local = matrix(fit$Tau[1, , ], nrow = 60L, ncol = 20L))
}

# 2a. Exact replay at a = 1 vs unmodified bslim::bcf_linear_probit
ref_native <- run_one(bslim::bcf_linear_probit, seed = 4242L)
ref_kernel <- run_one(make_kernel_sampler(1.0, 1.0), seed = 4242L)

err_a1_coef <- max(abs(ref_native$coefs - ref_kernel$coefs))
err_a1_tau  <- max(abs(ref_native$tau - ref_kernel$tau))
err_a1_sig  <- max(abs(ref_native$sigma2 - ref_kernel$sigma2))
err_a1_loc  <- max(abs(ref_native$tau_local - ref_kernel$tau_local))
cat(sprintf("Scale 1 vs unmodified bslim: max|d_coef|=%.3e max|d_tau|=%.3e max|d_sig2|=%.3e max|d_loc|=%.3e\n",
            err_a1_coef, err_a1_tau, err_a1_sig, err_a1_loc))
stopifnot(err_a1_coef < 1e-12, err_a1_tau < 1e-12, err_a1_sig < 1e-12, err_a1_loc < 1e-12)

# 2b. Check predict_linear_bcf agreement on rows 1..5
pred_check <- bslim::predict_linear_bcf(ref_kernel$fit, X = X_v[1:5, , drop = FALSE],
                                        Z = rep(-0.5, 5L), propensity = pi_v[1:5])
err_pred <- max(abs(pred_check$tau_hat - ref_kernel$tau[1:5, ]))
cat(sprintf("predict_linear_bcf vs H*theta reconstruction: max|diff|=%.3e\n", err_pred))
stopifnot(err_pred < 1e-10)

# 2c. Exact algebraic oracle checks at a = 0.5, a = 8, and asymmetric (a_main=0.5, a_int=4)
oracle_results <- list()
for (cfg in list(c(0.5, 0.5), c(8.0, 8.0), c(0.5, 4.0))) {
  am <- cfg[1]; ai <- cfg[2]
  r_k <- run_one(make_kernel_sampler(am, ai), seed = 7777L)
  r_o <- run_one(make_oracle_sampler(am, ai), seed = 7777L)
  ec <- max(abs(r_k$coefs - r_o$coefs))
  et <- max(abs(r_k$tau - r_o$tau))
  es <- max(abs(r_k$sigma2 - r_o$sigma2))
  eg <- max(abs(r_k$tau_glob - r_o$tau_glob))
  el <- max(abs(r_k$tau_local - r_o$tau_local))
  min_loc <- min(r_k$tau_local, r_o$tau_local)
  cat(sprintf("Oracle check (a_main=%g, a_int=%g): max|d_coef|=%.3e max|d_tau|=%.3e max|d_sig2|=%.3e max|d_glob|=%.3e max|d_loc|=%.3e (min_loc=%.2e)\n",
              am, ai, ec, et, es, eg, el, min_loc))
  stopifnot(ec < 1e-9, et < 1e-9, es < 1e-9, eg < 1e-9)
  oracle_results[[sprintf("am%g_ai%g", am, ai)]] <- list(
    a_main = am, a_int = ai,
    max_abs_coef_diff = ec, max_abs_tau_diff = et,
    max_abs_sigma2_diff = es, max_abs_tau_glob_diff = eg,
    max_abs_tau_local_diff = el, min_tau_local = min_loc
  )
}

summary_out <- list(
  status = "PASS",
  timestamp = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
  bslim_version = as.character(packageVersion("bslim")),
  kernel_md5 = manifest$modified_md5,
  interaction_pairs_count = ncol(basis_v$pairs),
  scale_1_replay = list(max_abs_coef_diff = err_a1_coef, max_abs_tau_diff = err_a1_tau,
                        max_abs_sigma2_diff = err_a1_sig, max_abs_tau_local_diff = err_a1_loc),
  predict_reconstruction_diff = err_pred,
  oracle_checks = oracle_results
)
jsonlite::write_json(summary_out, file.path(val_dir, "kernel_validation.json"),
                     auto_unbox = TRUE, pretty = TRUE)
cat("\nALL GENERATOR & INTERACTION SCALE KERNEL VALIDATION CHECKS PASSED.\n")
