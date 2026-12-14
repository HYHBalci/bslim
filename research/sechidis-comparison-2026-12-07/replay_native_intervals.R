# From the stochtree project root:
# Rscript --vanilla research/sechidis-comparison-2026-12-07/replay_native_intervals.R
# Optionally pass the path to a different checkout of bcf-linear as the sole argument.
# Requires base R and the sibling checkout's archived draws and band implementation.
# The RDS was written by research-proposals/issue-4/hillclimb/checks/round1.R.
# Audited SHA-256 for the RDS:
# 87df1d927edc7a6b3b989868d540a0084e7937fca37935f5dcca8f49aa216bfe
# Audited SHA-256 for R/subgroup/bands.R:
# 8fe4b1a0f906289390d9196ef039d141efc26dde96a9d171211cdfe63e314063

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("Pass only an optional path to bcf-linear.")
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
out_dir <- dirname(normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE))
source_dir <- if (length(args)) args[[1L]] else file.path(out_dir, "..", "..", "..", "bcf-linear")
source_dir <- normalizePath(source_dir, mustWork = TRUE)
source(file.path(source_dir, "R", "subgroup", "bands.R"))
bank <- readRDS(file.path(source_dir, "research-proposals", "issue-4", "hillclimb",
                          "checks", "round1-native-draws.rds"))

# Finite evaluation panel and generating CATEs from round1.R.
grid <- bank$grid
expected_grid <- expand.grid(x1 = c(-.75, -.25, .25, .75), x3 = c(-.75, -.25, .25, .75))
stopifnot(identical(grid$x1, expected_grid$x1), identical(grid$x3, expected_grid$x3))
truth <- with(grid, list(aligned = 1 + 1.5*x1 + 2*x1*x3,
                         displaced = 1 + 1.5*x1 + 2.5*(x1 > 0 & x3 > 0)))
expected_ids <- as.vector(outer(names(truth), 76110401:76110416, paste, sep = "_"))
stopifnot(setequal(names(bank$draws), expected_ids), !anyDuplicated(names(bank$draws)))

score_trial <- function(id) {
  draws <- bank$draws[[id]]
  stopifnot(identical(dim(draws), c(16L, 800L)), all(is.finite(draws)))
  scenario <- sub("_.*", "", id)
  selected <- head(order(-rowMeans(draws), seq_len(nrow(draws))), 4L)
  effect <- truth[[scenario]]
  point <- t(apply(draws, 1L, quantile,
                   probs = c(.025, .975), type = 7L, names = FALSE))
  # Construct the archived two-sided tolerance band on the full 16-profile panel.
  band <- band_tolerance(draws, tol = .10, conf = .95, method = "exact")
  point_miss <- effect < point[, 1L] | effect > point[, 2L]
  band_miss <- effect < band$lower | effect > band$upper
  rescued <- point_miss & !band_miss
  newly_missed <- !point_miss & band_miss
  stopifnot(all(as.integer(rescued) - as.integer(newly_missed) ==
                as.integer(point_miss) - as.integer(band_miss)))
  coverage <- colMeans(draws >= band$lower & draws <= band$upper)
  assurance <- mean(coverage >= .90)
  stopifnot(assurance >= .95)
  data.frame(scenario, selected = length(selected), panel = length(effect),
             point_misses = sum(point_miss[selected]), tolerance_misses = sum(band_miss[selected]),
             point_panel_misses = sum(point_miss), tolerance_panel_misses = sum(band_miss),
             point_width = mean(point[selected, 2L] - point[selected, 1L]),
             tolerance_width = mean(band$upper[selected] - band$lower[selected]), assurance,
             selected_rescued = sum(rescued[selected]), selected_new_misses = sum(newly_missed[selected]),
             panel_rescued = sum(rescued), panel_new_misses = sum(newly_missed))
}

trials <- do.call(rbind, lapply(names(bank$draws), score_trial))
summarize <- function(scenario) {
  sample <- trials[trials$scenario == scenario, ]
  point_fcp <- sample$point_misses / sample$selected
  tolerance_fcp <- sample$tolerance_misses / sample$selected
  delta_fcp <- tolerance_fcp - point_fcp
  delta_width <- sample$tolerance_width - sample$point_width
  n <- nrow(sample)
  data.frame(scenario, trials = n, selected_total = sum(sample$selected),
             bslim_misses = sum(sample$point_misses), tolerance_misses = sum(sample$tolerance_misses),
             bslim_fcr = mean(point_fcp), tolerance_fcr = mean(tolerance_fcp),
             delta_fcr = mean(delta_fcp), paired_mcse_delta_fcr = sd(delta_fcp) / sqrt(n),
             bslim_width = mean(sample$point_width), tolerance_width = mean(sample$tolerance_width),
             delta_width = mean(delta_width), paired_mcse_delta_width = sd(delta_width) / sqrt(n),
             min_panel_assurance = min(sample$assurance), max_panel_assurance = max(sample$assurance))
}

# FCR is the trial-average false coverage proportion. Its unit is a fraction.
# Both difference columns are tolerance minus B-SLIM. MCSE uses independent trials.
summary_table <- do.call(rbind, lapply(names(truth), summarize))
write.csv(summary_table, file.path(out_dir, "replay_native_intervals_summary.csv"), row.names = FALSE)
print(summary_table, row.names = FALSE)

# Expected FCP for four profiles sampled uniformly without reference to the data
# equals the all-panel FCP within each trial. Averaging all 16 avoids random-set noise.
# The selected and full-panel rates come from the same trial; keep them paired.
compare_selection <- function(scenario, method) {
  sample <- trials[trials$scenario == scenario, ]
  selected_misses <- sample[[paste0(method, "_misses")]]
  panel_misses <- sample[[paste0(method, "_panel_misses")]]
  selected_rate <- selected_misses / sample$selected
  panel_rate <- panel_misses / sample$panel
  gap <- selected_rate - panel_rate
  is_band <- method == "tolerance"
  data.frame(scenario, method = if (is_band) "legacy_tolerance" else "bslim_equal_tailed",
             trials = nrow(sample), selected_total = sum(sample$selected), panel_total = sum(sample$panel),
             selected_misses = sum(selected_misses), panel_misses = sum(panel_misses),
             selected_fcr = mean(selected_rate), panel_fcr = mean(panel_rate),
             selected_minus_panel_fcr = mean(gap), paired_mcse_gap = sd(gap) / sqrt(nrow(sample)),
             selected_rescued_vs_bslim = if (is_band) sum(sample$selected_rescued) else 0L,
             selected_new_misses_vs_bslim = if (is_band) sum(sample$selected_new_misses) else 0L,
             panel_rescued_vs_bslim = if (is_band) sum(sample$panel_rescued) else 0L,
             panel_new_misses_vs_bslim = if (is_band) sum(sample$panel_new_misses) else 0L)
}

gap_table <- do.call(rbind, lapply(names(truth), function(scenario) {
  rbind(compare_selection(scenario, "point"), compare_selection(scenario, "tolerance"))
}))
write.csv(gap_table, file.path(out_dir, "replay_native_selection_gap.csv"), row.names = FALSE)
print(gap_table, row.names = FALSE)
