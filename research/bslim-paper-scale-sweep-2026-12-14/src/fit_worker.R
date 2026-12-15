# Fit worker for one or more (dataset_id, scale) jobs from a frozen roster CSV.
# Runs 4 independent chains with the paper's full 250-tree, 14-interaction
# unlinked hc-hs B-SLIM model and the verified interaction scale C++ kernel.
# Saves compact binary coefficient + scale draws (43 doubles/draw) and JSON
# diagnostics/metadata atomically. Resumes cleanly if checkpoint already valid.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3L) {
  stop("Usage: Rscript fit_worker.R <roster_csv> <dataset_ids_comma> <scales_comma> [burnin=1000] [init_draws=1000] [max_draws=4000] [out_dir=...]")
}
roster_path <- args[1]
req_ids     <- strsplit(args[2], ",", fixed = TRUE)[[1]]
req_scales  <- as.numeric(strsplit(args[3], ",", fixed = TRUE)[[1]])
burnin      <- if (length(args) >= 4L) as.integer(args[4]) else 1000L
init_draws  <- if (length(args) >= 5L) as.integer(args[5]) else 1000L
max_draws   <- if (length(args) >= 6L) as.integer(args[6]) else 4000L
out_dir     <- if (length(args) >= 7L) args[7] else file.path("research", "bslim-paper-scale-sweep-2026-12-14", "runs", "concentrated150")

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

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
data_cache_dir <- file.path(study_dir, "data", "cohorts")
dir.create(data_cache_dir, recursive = TRUE, showWarnings = FALSE)

roster <- read.csv(roster_path, stringsAsFactors = FALSE)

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

# Compute rank-normalized split Rhat + bulk/tail ESS for a draws x chains x vars array
diagnose_array <- function(arr) {
  if (is.null(dimnames(arr))) {
    dimnames(arr) <- list(NULL, NULL, paste0("v", seq_len(dim(arr)[3L])))
  }
  mcse_q025 <- function(x) posterior::mcse_quantile(x, probs = 0.025)
  d <- posterior::summarise_draws(
    posterior::as_draws_array(arr),
    "rhat", "ess_bulk", "ess_tail", mcse_q025
  )
  c(
    max_rhat = max(d$rhat, na.rm = TRUE),
    min_bulk = min(d$ess_bulk, na.rm = TRUE),
    min_tail = min(d$ess_tail, na.rm = TRUE),
    max_q025_mcse = max(d$mcse_q025, na.rm = TRUE),
    n_nonfinite = sum(!is.finite(d$rhat) | !is.finite(d$ess_bulk) | !is.finite(d$ess_tail))
  )
}

# Generate or load immutable cohort + fixed external pairwise propensity
get_cohort <- function(row) {
  c_path <- file.path(data_cache_dir, paste0(row$dataset_id, ".rds"))
  if (file.exists(c_path)) return(readRDS(c_path))
  d <- generate_data_medical(
    n = as.integer(row$n),
    is_te_hetero = as.logical(row$is_te_hetero),
    is_mu_nonlinear = as.logical(row$is_mu_nonlin),
    seed = as.integer(row$data_seed),
    RCT = FALSE,
    scenario = as.character(row$gen_scenario),
    z_diff = 0.5, contrast_binary = TRUE, BCF = FALSE, sigma_sq = 1
  )
  X <- as.matrix(d[, 1:6])
  storage.mode(X) <- "double"
  prop <- pairwise_logistic_propensity(X, d$z_binary)
  basis <- build_interaction_basis(X)
  obj <- list(
    dataset_id = row$dataset_id,
    scenario = row$scenario,
    mu_form = row$mu_form,
    n = as.integer(row$n),
    data_seed = as.integer(row$data_seed),
    X = X,
    H = basis$H,
    interaction_pairs = basis$pairs,
    z_binary = d$z_binary,
    y = d$y,
    mu = d$mu,
    tau = d$tau,
    pi_true = d$pi_x,
    pi_hat = prop$training_probability,
    prop_meta = prop$metadata
  )
  tmp <- paste0(c_path, ".", Sys.getpid(), ".tmp")
  saveRDS(obj, tmp, version = 3)
  if (!file.exists(c_path)) file.rename(tmp, c_path) else unlink(tmp)
  # Also write lightweight CSV for Python scorer (immutable)
  csv_path <- file.path(data_cache_dir, paste0(row$dataset_id, ".csv"))
  if (!file.exists(csv_path)) {
    df_out <- data.frame(X, z_binary = d$z_binary, y = d$y, mu = d$mu,
                         tau = d$tau, pi_true = d$pi_x, pi_hat = prop$training_probability)
    tmp_csv <- paste0(csv_path, ".", Sys.getpid(), ".tmp")
    write.csv(df_out, tmp_csv, row.names = FALSE)
    if (!file.exists(csv_path)) file.rename(tmp_csv, csv_path) else unlink(tmp_csv)
  }
  obj
}

# Allowed adaptive chain lengths
all_lengths <- c(1000L, 2000L, 4000L)
candidate_lengths <- all_lengths[all_lengths >= init_draws & all_lengths <= max_draws]
if (!length(candidate_lengths)) candidate_lengths <- init_draws

for (did in req_ids) {
  r_idx <- which(roster$dataset_id == did)
  if (length(r_idx) != 1L) stop("Unknown dataset_id: ", did)
  row <- roster[r_idx, ]
  coh <- get_cohort(row)
  n <- coh$n
  H <- coh$H
  # Select 50 evenly spaced patient indices ordered by true CATE (or index if constant)
  ord_pat <- order(coh$tau, seq_len(n))
  diag_pat_idx <- ord_pat[unique(round(seq(1, n, length.out = 50L)))]
  H_diag <- H[diag_pat_idx, , drop = FALSE]

  for (scale in req_scales) {
    scale_tag <- gsub("\\.", "p", sprintf("%g", scale))
    meta_path <- file.path(out_dir, sprintf("%s_scale_%s.json", did, scale_tag))
    bin_path  <- file.path(out_dir, sprintf("%s_scale_%s.bin",  did, scale_tag))

    if (file.exists(meta_path) && file.exists(bin_path)) {
      prev <- jsonlite::read_json(meta_path, simplifyVector = TRUE)
      if (isTRUE(prev$valid) || prev$draws_per_chain >= max_draws) {
        next
      }
    }

    t_start <- proc.time()[[3L]]
    sampler <- make_kernel_sampler(scale, scale)
    scale_seed_offset <- match(scale, c(0.5, 1, 2, 4, 8))
    if (is.na(scale_seed_offset)) scale_seed_offset <- as.integer(round(scale * 100))

    final_chains <- NULL
    final_draws <- NA_integer_
    final_diag_coef <- NULL
    final_diag_cate <- NULL
    final_diag_nuis <- NULL
    final_valid <- FALSE
    final_sy <- numeric(4L)

    for (n_draws in candidate_lengths) {
      chains_mat <- vector("list", 4L)
      for (ch in 1:4) {
        # Same seed across scales for clean common-random-number pairing?
        # Keep independent streams per chain, shared across scales for variance reduction.
        seed <- as.integer(row$fit_seed_base) + ch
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
        fit <- sampler(
          X_train = coh$X, y_train = coh$y, Z_train = coh$z_binary - 0.5,
          propensity_train = coh$pi_hat,
          num_gfr = 25L, num_burnin = burnin, num_mcmc = n_draws,
          general_params = gp
        )
        stopifnot(isTRUE(fit$model_params$hchs_variance_scope))
        stopifnot(identical(unname(fit$interaction_pairs), unname(coh$interaction_pairs)))
        s_y <- fit$model_params$outcome_scale
        final_sy[ch] <- s_y

        alpha_v <- as.numeric(fit$alpha) * s_y
        beta_m  <- matrix(fit$Beta[1, , ], nrow = n_draws, ncol = 6L) * s_y
        bint_m  <- matrix(fit$Beta_int[1, , ], nrow = n_draws, ncol = 14L) * s_y
        sig2_v  <- as.numeric(fit$sigma2_global_samples)
        tglob_v <- as.numeric(fit$Tau_glob)
        tloc_m  <- matrix(fit$Tau[1, , ], nrow = n_draws, ncol = 20L)

        # Quick 2-row prediction consistency check on every chain
        coefs_ch <- cbind(alpha_v, beta_m, bint_m)
        if (ch == 1L) {
          pr2 <- bslim::predict_linear_bcf(fit, X = coh$X[1:2, , drop = FALSE],
                                           Z = rep(-0.5, 2L), propensity = coh$pi_hat[1:2])
          stopifnot(max(abs(pr2$tau_hat - H[1:2, , drop = FALSE] %*% t(coefs_ch))) < 1e-8)
        }

        # Layout: 43 cols = [alpha(1), beta(6), beta_int(14), sigma2_orig(1), tau_glob(1), tau_local(20)]
        chains_mat[[ch]] <- cbind(coefs_ch, sig2_v, tglob_v, tloc_m)
        rm(fit, alpha_v, beta_m, bint_m, sig2_v, tglob_v, tloc_m, coefs_ch)
        gc(FALSE)
      }

      # Convergence diagnostics: 21 coefs + ATE + 50 stratified CATEs
      arr_coef <- array(NA_real_, dim = c(n_draws, 4L, 22L))
      arr_cate <- array(NA_real_, dim = c(n_draws, 4L, nrow(H_diag)))
      arr_nuis <- array(NA_real_, dim = c(n_draws, 4L, 22L))
      h_bar <- colMeans(H)
      for (ch in 1:4) {
        C <- chains_mat[[ch]][, 1:21, drop = FALSE]
        arr_coef[, ch, 1:21] <- C
        arr_coef[, ch, 22L]  <- as.vector(C %*% h_bar)
        arr_cate[, ch, ]     <- C %*% t(H_diag)
        arr_nuis[, ch, ]     <- log(pmax(chains_mat[[ch]][, 22:43, drop = FALSE], 1e-300))
      }
      d_coef <- diagnose_array(arr_coef)
      d_cate <- diagnose_array(arr_cate)
      d_nuis <- diagnose_array(arr_nuis)

      valid <- (d_coef["n_nonfinite"] == 0) && (d_cate["n_nonfinite"] == 0) &&
               (max(d_coef["max_rhat"], d_cate["max_rhat"]) < 1.01) &&
               (min(d_coef["min_bulk"], d_cate["min_bulk"]) > 400) &&
               (min(d_coef["min_tail"], d_cate["min_tail"]) > 400)

      final_chains <- chains_mat
      final_draws <- n_draws
      final_diag_coef <- d_coef
      final_diag_cate <- d_cate
      final_diag_nuis <- d_nuis
      final_valid <- isTRUE(valid)
      if (final_valid) break
    }

    # Stack chains row-wise: (4 * final_draws) x 43, stored row-major as little-endian float64
    raw_mat <- do.call(rbind, final_chains)
    stopifnot(ncol(raw_mat) == 43L, nrow(raw_mat) == 4L * final_draws, all(is.finite(raw_mat)))
    tmp_bin <- paste0(bin_path, ".", Sys.getpid(), ".tmp")
    # Write row-major so Python np.fromfile().reshape(-1, 43) reads directly
    writeBin(as.double(t(raw_mat)), tmp_bin, size = 8L, endian = "little")
    if (file.exists(bin_path)) unlink(bin_path)
    stopifnot(file.rename(tmp_bin, bin_path))

    elapsed <- proc.time()[[3L]] - t_start
    meta <- list(
      dataset_id = did,
      cell_id = as.integer(row$cell_id),
      scenario = as.character(row$scenario),
      mu_form = as.character(row$mu_form),
      replicate = as.integer(row$replicate),
      n = n,
      scale = scale,
      scale_main = scale,
      scale_int = scale,
      chains = 4L,
      num_gfr = 25L,
      num_burnin = burnin,
      draws_per_chain = final_draws,
      total_draws = 4L * final_draws,
      ncols = 43L,
      outcome_scale = final_sy[1L],
      sigma2_scale_fixed = TRUE,
      valid = final_valid,
      coef_diag = as.list(final_diag_coef),
      cate_diag = as.list(final_diag_cate),
      nuis_diag = as.list(final_diag_nuis),
      kernel_md5 = manifest$modified_md5,
      bslim_version = manifest$bslim_version,
      elapsed_seconds = elapsed
    )
    tmp_meta <- paste0(meta_path, ".", Sys.getpid(), ".tmp")
    jsonlite::write_json(meta, tmp_meta, digits = 12, auto_unbox = TRUE, pretty = TRUE)
    if (file.exists(meta_path)) unlink(meta_path)
    stopifnot(file.rename(tmp_meta, meta_path))

    cat(sprintf("[DONE] %s scale=%g draws=%d Rhat=%.4f/%.4f ESS=%.0f/%.0f nuisRhat=%.4f valid=%s (%.1fs)\n",
                did, scale, final_draws,
                final_diag_coef["max_rhat"], final_diag_cate["max_rhat"],
                min(final_diag_coef["min_bulk"], final_diag_cate["min_bulk"]),
                min(final_diag_coef["min_tail"], final_diag_cate["min_tail"]),
                final_diag_nuis["max_rhat"], final_valid, elapsed))
    flush.console()
  }
}
