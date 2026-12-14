# From stochtree root with the pinned native build and historical sibling checkout:
# Rscript --vanilla research/sechidis-comparison-2026-12-07/native_intercept_check.R
# One contrast of one trial, fixed alternative prior, no selection or EB fitting.
engine <- file.path("..", "bcf-linear", "research-proposals", "issue-4", "boundary-precision",
                    "q-audit", "high-dimensional", "cate-projection", "hillclimb", "native", "engine.R")
source(engine)
paths <- .joint_paths()
source_expr <- as.list(parse(paths$src, keep.source = FALSE))
native_def <- Filter(function(x) is.call(x) && identical(x[[1L]], as.name("<-")) &&
                       identical(x[[2L]], as.name("bcf_linear_probit")), source_expr)
stopifnot(length(native_def) == 1L,
          identical(deparse(body(bslim::bcf_linear_probit)), deparse(native_def[[1L]][[3L]][[3L]])))

# Fixed scale: native engine uses y-mean(y), z=A-.5, standardize=FALSE,
# standardize_cov=FALSE, no treatment interactions; intercept T(0)=alpha ~ N(0,100).
set.seed(218907)
n <- 96L
X <- cbind(x1 = runif(n, -1, 1), x2 = runif(n, -1, 1))
A <- sample(rep(0:1, each = n/2))
z <- A - .5
y <- .3*X[,1L] - .2*X[,2L] + z*(.3 + .45*X[,1L] + .2*X[,2L]) + rnorm(n)
keep <- 4000L
fit_chain <- function(seed) {
  f <- fit_joint(X, A, y, rep(0, n), mode = "full", seed = seed,
                 burn = 500L, keep = keep, trees = 4L)
  stopifnot(identical(f$commit, paths$pin), nrow(f$beta) == keep,
            all(dim(f$native$mu_hat_train) == c(n,keep)), length(f$sigma2) == keep)
  slope <- X %*% t(f$beta[,-1L,drop = FALSE])
  residual <- (y-f$center) - f$native$mu_hat_train - z*slope
  V <- 1/(.01 + sum(z^2)/f$sigma2)
  m <- V*colSums(z*residual)/f$sigma2
  data.frame(alpha = f$beta[,1L], m = m, V = V)
}
samples <- lapply(c(10301L, 10302L), fit_chain)

# Independent evaluations of the same fixed marginal substitution on native draws.
# Tilt each conditional normal by the component prior divided by N(0,100).
# Its integral B supplies the correct nuisance-state and mixture weights.
summarize <- function(x, label) {
  sds <- c(.1, 1)
  proportions <- c(.6, .4)
  empirical_weights <- Reduce("+", Map(function(sd, prop) prop*dnorm(x$alpha, 0, sd),
                                         sds, proportions))/dnorm(x$alpha, 0, 10)
  idx <- order(x$alpha)
  cum <- cumsum(empirical_weights[idx])/sum(empirical_weights)
  components <- lapply(sds, function(sd) {
    Vnew <- 1/(1/x$V + 1/sd^2 - .01)
    mnew <- Vnew*x$m/x$V
    B <- sqrt(100*Vnew/(sd^2*x$V))*exp((mnew^2/Vnew - x$m^2/x$V)/2)
    list(mean = mnew, sd = sqrt(Vnew), evidence = B)
  })
  Zrb <- sum(proportions*vapply(components, function(c) mean(c$evidence), numeric(1)))
  rb_cdf <- function(t) sum(proportions*vapply(components, function(c)
    mean(c$evidence*pnorm(t, c$mean, c$sd)), numeric(1)))/Zrb
  alpha <- c(.025, .5, .975)
  raw <- vapply(alpha, function(p) x$alpha[idx[which(cum >= p)[1L]]], numeric(1))
  rb <- vapply(alpha, function(p) uniroot(function(t) rb_cdf(t)-p, c(-10,10),
                                            tol = 1e-10)$root, numeric(1))
  data.frame(chain = label, draws = nrow(x), probability = alpha, weighted_quantile = raw,
             conditional_quantile = rb, abs_difference = abs(raw-rb),
             weighted_evidence = mean(empirical_weights), conditional_evidence = Zrb,
             weight_ess = sum(empirical_weights)^2/sum(empirical_weights^2))
}
result <- do.call(rbind, list(summarize(samples[[1L]], "10301"), summarize(samples[[2L]], "10302"),
                             summarize(do.call(rbind, samples), "pooled")))
print(result, row.names = FALSE, digits = 6)
# Illustrative numerical agreement gates (outcome units, relative evidence on original scale).
pooled <- result[result$chain == "pooled",]
stopifnot(max(pooled$abs_difference) < .03,
          abs(log(pooled$weighted_evidence[1L]/pooled$conditional_evidence[1L])) < .05)
write.csv(result, file.path("research", "sechidis-comparison-2026-12-07",
                            "native_intercept_check.csv"), row.names = FALSE)
