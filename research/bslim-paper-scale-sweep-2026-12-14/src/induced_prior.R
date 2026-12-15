# Pre-fit induced-prior diagnostic for Delta(x) = tau(x) - ATE across half-Cauchy
# local scales a in {0.5, 1, 2, 4, 8} under the paper's 20-slope interaction model
# (6 main effects + 14 continuous_or_binary interactions).
# Reports both fixed sigma = 1 (original outcome units) and the native
# IG(1, 0.001) residual variance prior on standardized y rescaled by typical s_y.

repo_root <- normalizePath(".", winslash = "/")
study_dir <- file.path(repo_root, "research", "bslim-paper-scale-sweep-2026-12-14")
source(file.path(study_dir, "src", "dgp_and_propensity.R"))

val_dir <- file.path(study_dir, "validation")
dir.create(val_dir, recursive = TRUE, showWarnings = FALSE)

set.seed(20261214L)
# Representative population cohort (n = 2000) to compute covariate centering
pop <- generate_data_medical(n = 2000, is_te_hetero = TRUE, is_mu_nonlinear = TRUE,
                             seed = 999999L, scenario = "mild_saturation", z_diff = 0.5)
X_pop <- as.matrix(pop[, 1:6])
basis_pop <- build_interaction_basis(X_pop)
# Drop intercept column; center basis columns over population for Delta(x) = tau(x) - ATE
B_pop <- cbind(X_pop, basis_pop$W)
B_bar <- colMeans(B_pop)

# Two representative profiles:
# 1) Typical profile: x1=1, x2=1, x3=0, x4=1, x5=1 (x5_1=1, x5_2=0)
# 2) Moderate interaction profile: x1=0, x2=1, x3=0, x4=1, x5=2 (x5_1=0, x5_2=1)
# Plus cohort-average RMS across 200 representative patients
idx_eval <- seq_len(200L)
B_centered <- sweep(B_pop[idx_eval, , drop = FALSE], 2L, B_bar, "-")
p_main <- 6L
p_int <- 14L
K <- p_main + p_int

M <- 100000L
rhalfcauchy <- function(n) abs(rcauchy(n))

# Common random numbers across scales: draw unit HalfCauchy + unit normals once
lam_main_1 <- matrix(rhalfcauchy(M * p_main), nrow = M, ncol = p_main)
lam_int_1  <- matrix(rhalfcauchy(M * p_int),  nrow = M, ncol = p_int)
lam_glob_1 <- rhalfcauchy(M)
z_main     <- matrix(rnorm(M * p_main), nrow = M, ncol = p_main)
z_int      <- matrix(rnorm(M * p_int),  nrow = M, ncol = p_int)

# Unit-scale coefficients at sigma = 1
beta_main_1 <- lam_main_1 * z_main
beta_int_1  <- (lam_int_1 * lam_glob_1) * z_int
B_coef_1    <- cbind(beta_main_1, beta_int_1) # M x 20

# Evaluate Delta_1(x) on 1 representative extreme profile (x1=1, x2=1, x3=0, x4=1, x5=1)
# and across random cohort patients (1 random patient per draw for marginal distribution)
x_rep <- c(1, 1, 0, 1, 1, 0)
w_rep <- vapply(seq_len(ncol(basis_pop$pairs)),
                function(m) x_rep[basis_pop$pairs[1, m]] * x_rep[basis_pop$pairs[2, m]], numeric(1))
b_rep_c <- c(x_rep, w_rep) - B_bar

delta_rep_1 <- as.vector(B_coef_1 %*% b_rep_c)
# Also separate main-only and interaction-only contributions on b_rep_c
delta_rep_main_1 <- as.vector(beta_main_1 %*% b_rep_c[1:p_main])
delta_rep_int_1  <- as.vector(beta_int_1 %*% b_rep_c[(p_main + 1L):K])

# Cohort marginal draw: pair draw m with a random patient from B_centered
pat_idx <- sample.int(nrow(B_centered), M, replace = TRUE)
delta_cohort_1 <- rowSums(B_coef_1 * B_centered[pat_idx, ])

# Native sigma prior on standardized scale (IG(1, 0.001)), rescaled by typical s_y
sigma_native_std <- sqrt(0.001 / rexp(M, rate = 1))
sy_nonlin <- sd(pop$y) # ~5.5 for nonlinear mu

scales <- c(0.5, 1, 2, 4, 8)
rows <- list()
for (regime in c("fixed_sigma_1", "native_IG_nonlin_sy")) {
  sig_mult <- if (regime == "fixed_sigma_1") rep(1.0, M) else sigma_native_std * sy_nonlin
  for (a in scales) {
    d_coh <- a * sig_mult * delta_cohort_1
    d_rep <- a * sig_mult * delta_rep_1
    d_rm  <- a * sig_mult * delta_rep_main_1
    d_ri  <- a * sig_mult * delta_rep_int_1
    q_coh <- quantile(d_coh, c(0.025, 0.05, 0.25, 0.75, 0.95, 0.975), names = FALSE)
    q_rep <- quantile(d_rep, c(0.025, 0.975), names = FALSE)
    q_rm  <- quantile(d_rm,  c(0.025, 0.975), names = FALSE)
    q_ri  <- quantile(d_ri,  c(0.025, 0.975), names = FALSE)
    rows[[length(rows) + 1L]] <- data.frame(
      sigma_regime = regime,
      scale = a,
      cohort_w50 = q_coh[4] - q_coh[3],
      cohort_w90 = q_coh[5] - q_coh[2],
      cohort_w95 = q_coh[6] - q_coh[1],
      cohort_p_gt_1 = mean(abs(d_coh) > 1.0),
      cohort_p_gt_2 = mean(abs(d_coh) > 2.0),
      rep_w95 = q_rep[2] - q_rep[1],
      rep_main_w95 = q_rm[2] - q_rm[1],
      rep_int_w95 = q_ri[2] - q_ri[1],
      stringsAsFactors = FALSE
    )
  }
}

out <- do.call(rbind, rows)
write.csv(out, file.path(val_dir, "induced_prior_summary.csv"), row.names = FALSE)
print(out, digits = 3, row.names = FALSE)
