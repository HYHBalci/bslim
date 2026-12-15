# Faithful copy of the paper-8.3.5 / methodology-8.3.8 data generator and
# pairwise-interaction Bayesian logistic propensity model.

generate_data_medical <- function(n = 250, is_te_hetero = TRUE,
  is_mu_nonlinear = TRUE, seed = 1848, RCT = FALSE, scenario = "default",
  z_diff = 0.5, contrast_binary = TRUE, BCF = FALSE, sigma_sq = 1) {
  set.seed(seed)
  x1 <- rnorm(n); x2 <- rnorm(n); x3 <- rnorm(n)
  x4 <- rbinom(n, 1, .5)
  if (contrast_binary) x4 <- 2 * x4 - 1
  x5_raw <- sample(1:3, n, replace = TRUE, prob = rep(1 / 3, 3))
  g <- c(2, -1, -4)[x5_raw]
  mu <- if (!is_mu_nonlinear) 1 + g + x1 * x3 else -6 + g + 6 * abs(x3 - 1)
  tau <- if (!is_te_hetero) rep(3, n) else switch(scenario,
    complex_interaction = 1 + 4 * x1 + 3 * x2 + 2 * x2 * x1,
    medical_saturation  = .5 + 4 / (1 + exp(-2.5 * x1)),
    mild_saturation     = .5 + 4 / (1 + exp(-.4 * x1)),
    1 + 2 * x2 * x4)
  s <- sd(mu); u <- runif(n)
  pi_x <- if (RCT) rep(.5, n) else .8 * pnorm(3 * mu / s - .5 * x1) + .05 + u / 10
  pi_x <- pmin(pmax(pi_x, 0), 1)
  z <- rbinom(n, 1, pi_x); eps <- rnorm(n, 0, sqrt(sigma_sq))
  z_binary <- z
  delta <- if (is.logical(z_diff)) if (z_diff) .5 else 0 else z_diff
  if (!isFALSE(z_diff) && delta != 0) z <- z - delta
  y <- mu + z * tau + eps; y_hat <- mu + z * tau
  x5 <- factor(x5_raw, levels = 1:3); contrasts(x5) <- contr.sum(3)
  xd <- model.matrix(~ x5)[, -1, drop = FALSE]; colnames(xd) <- c("x5_1", "x5_2")
  if (BCF) z <- z_binary
  data.frame(x1, x2, x3, x4, x5_1 = xd[, 1], x5_2 = xd[, 2],
             z = z, z_binary = z_binary, y = y, mu = mu,
             pi_x = pi_x, tau = tau, y_hat = y_hat)
}

# Exact pairwise_logistic_propensity from submission/paper-8.3.5/simulations/R/common.R
pairwise_logistic_propensity <- function(X, z, X_new = X, trim = NULL) {
  if (!requireNamespace("arm", quietly = TRUE)) {
    stop("Package 'arm' is required for pairwise_logistic_propensity")
  }
  X <- as.matrix(X); X_new <- as.matrix(X_new)
  if (!is.numeric(X) || !is.numeric(X_new) || nrow(X) < 2L || !nrow(X_new) ||
      !ncol(X) || ncol(X_new) != ncol(X) ||
      any(!is.finite(X)) || any(!is.finite(X_new)) ||
      length(z) != nrow(X) || any(!is.finite(z)) || any(!z %in% c(0, 1)) ||
      length(unique(z)) != 2L)
    stop("Propensity fitting requires finite aligned covariates and both binary treatment arms")
  if (!is.null(trim) && (length(trim) != 1L || !is.finite(trim) || trim <= 0 || trim >= .5))
    stop("Propensity trimming must be a single value between zero and one half")
  training_names <- colnames(X)
  if (is.null(training_names)) training_names <- paste0("x", seq_len(ncol(X)))
  if (anyNA(training_names) || any(!nzchar(training_names)) || anyDuplicated(training_names))
    stop("Propensity training columns must have unique nonempty names")
  if (!is.null(colnames(X_new))) {
    if (anyDuplicated(colnames(X_new)) || !setequal(colnames(X_new), training_names))
      stop("Propensity prediction columns do not match the training columns")
    X_new <- X_new[, match(training_names, colnames(X_new)), drop = FALSE]
  }
  colnames(X) <- colnames(X_new) <- training_names
  pairs <- if (ncol(X) > 1L) utils::combn(seq_len(ncol(X)), 2L) else matrix(integer(), 2L, 0L)
  design <- function(A) {
    products <- matrix(0, nrow(A), ncol(pairs))
    if (ncol(pairs)) for (j in seq_len(ncol(pairs)))
      products[, j] <- A[, pairs[1L, j]] * A[, pairs[2L, j]]
    colnames(products) <- if (ncol(pairs))
      paste(training_names[pairs[1L, ]], training_names[pairs[2L, ]], sep = ":") else character()
    cbind("(Intercept)" = 1, A, products)
  }
  training_design <- design(X); prediction_design <- design(X_new)
  if (any(!is.finite(training_design)) || any(!is.finite(prediction_design)))
    stop("Non-finite pairwise propensity design")
  column_scale <- sqrt(colSums(training_design^2))
  column_scale[column_scale == 0] <- 1
  basis <- qr(sweep(training_design, 2L, column_scale, "/"), tol = 1e-8, LAPACK = FALSE)
  retained <- sort(basis$pivot[seq_len(basis$rank)])
  if (!1L %in% retained) stop("Propensity design lost its intercept")
  slopes <- setdiff(retained, 1L)
  training_frame <- as.data.frame(training_design[, slopes, drop = FALSE])
  prediction_frame <- as.data.frame(prediction_design[, slopes, drop = FALSE])
  names(training_frame) <- names(prediction_frame) <-
    if (length(slopes)) paste0("basis", seq_along(slopes)) else character()
  training_frame$.treatment <- as.numeric(z)
  formula <- if (length(slopes)) .treatment ~ . else .treatment ~ 1
  fit_warnings <- character()
  fit <- withCallingHandlers(
    arm::bayesglm(formula, family = stats::binomial(link = "logit"),
      data = training_frame, prior.scale = 2.5, prior.df = 1,
      prior.scale.for.intercept = 10, prior.df.for.intercept = 1,
      scaled = TRUE, maxit = 1000L),
    warning = function(warning) {
      fit_warnings <<- unique(c(fit_warnings, conditionMessage(warning)))
    })
  training_probability <- as.numeric(stats::fitted(fit))
  probability <- as.numeric(stats::predict(fit, newdata = prediction_frame, type = "response"))
  if (!isTRUE(fit$converged) || any(!is.finite(stats::coef(fit))) ||
      length(training_probability) != nrow(X) || length(probability) != nrow(X_new) ||
      any(!is.finite(c(training_probability, probability))))
    stop("Bayesian logistic propensity with main effects and pairwise interactions failed")
  raw_range <- range(c(training_probability, probability))
  if (is.null(trim)) {
    if (any(c(training_probability, probability) <= 0 | c(training_probability, probability) >= 1))
      stop("Bayesian logistic propensity produced a numerical boundary probability")
  } else {
    training_probability <- pmax(trim, pmin(1 - trim, training_probability))
    probability <- pmax(trim, pmin(1 - trim, probability))
  }
  list(training_probability = training_probability, probability = probability,
       metadata = list(
         method = "Bayesian logistic regression with main effects and all pairwise interactions",
         retained_columns = colnames(training_design)[retained],
         dropped_columns = colnames(training_design)[setdiff(seq_len(ncol(training_design)), retained)],
         design_rank = basis$rank,
         raw_probability_range = raw_range,
         warnings = fit_warnings,
         converged = fit$converged,
         iterations = fit$iter
       ))
}

# Build the exact continuous_or_binary interaction design matrix matching bslim
build_interaction_basis <- function(X) {
  X <- as.matrix(X)
  stopifnot(ncol(X) == 6L)
  # x1..x4 are continuous/binary (TRUE), x5_1 & x5_2 are sum-contrast columns (FALSE)
  is_cb <- c(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE)
  pairs_list <- list()
  for (j in 1:(ncol(X) - 1L)) {
    for (k in (j + 1L):ncol(X)) {
      if (is_cb[j] || is_cb[k]) pairs_list[[length(pairs_list) + 1L]] <- c(j, k)
    }
  }
  pairs <- do.call(cbind, pairs_list)
  W <- matrix(0, nrow = nrow(X), ncol = ncol(pairs))
  for (m in seq_len(ncol(pairs))) {
    W[, m] <- X[, pairs[1L, m]] * X[, pairs[2L, m]]
  }
  colnames(W) <- paste0("int_", pairs[1L, ], "_", pairs[2L, ])
  list(pairs = pairs, W = W, H = cbind(intercept = 1, X, W))
}
