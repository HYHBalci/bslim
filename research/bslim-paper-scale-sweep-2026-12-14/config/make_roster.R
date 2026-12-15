# Generate deterministic rosters for both the concentrated 50-rep local trial
# and the canonical 8-cell 350-dataset first pass. Replicates 1..44 share
# identical dataset_id and data_seed across both rosters so every concentrated
# fit is directly reusable in the full study.

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args) >= 1L) args[1] else "research/bslim-paper-scale-sweep-2026-12-14/config"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cells <- data.frame(
  cell_id       = 1:8,
  scenario      = rep(c("homogeneous", "linear_interaction", "heavy_saturation", "mild_saturation"), each = 2L),
  gen_scenario  = rep(c("default", "default", "medical_saturation", "mild_saturation"), each = 2L),
  is_te_hetero  = rep(c(FALSE, TRUE, TRUE, TRUE), each = 2L),
  mu_form       = rep(c("linear", "nonlinear"), times = 4L),
  is_mu_nonlin  = rep(c(FALSE, TRUE), times = 4L),
  stringsAsFactors = FALSE
)

# Deterministic seed function matching canonical integer replicate IDs.
# Data generator uses `seed = replicate` (matching paper-8.3.5) OR unique
# per-cell seeds? Note: in paper-8.3.5 `generate_data_medical(..., seed = replicate)`
# reuses covariates across cells at the same replicate index, whereas unique
# per-cell seeds guarantee independent datasets across cells. Using unique
# per-cell seeds (cell_id * 10000 + replicate) keeps every cell strictly
# independent while remaining deterministic and documented.
make_rows <- function(cell_subset, reps_by_cell) {
  rows <- list()
  for (idx in seq_len(nrow(cell_subset))) {
    c_row <- cell_subset[idx, ]
    reps <- seq_len(reps_by_cell[idx])
    df <- data.frame(
      dataset_id   = sprintf("c%d_%s_%s_n500_r%03d",
                             c_row$cell_id, c_row$scenario, c_row$mu_form, reps),
      cell_id      = c_row$cell_id,
      scenario     = c_row$scenario,
      gen_scenario = c_row$gen_scenario,
      is_te_hetero = c_row$is_te_hetero,
      mu_form      = c_row$mu_form,
      is_mu_nonlin = c_row$is_mu_nonlin,
      n            = 500L,
      replicate    = reps,
      data_seed    = 20261214L + c_row$cell_id * 10000L + reps,
      fit_seed_base = 50000000L + c_row$cell_id * 100000L + reps * 100L,
      stringsAsFactors = FALSE
    )
    rows[[idx]] <- df
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

# 1. Canonical 350-dataset full first-pass roster (6 cells x 44 + 2 cells x 43)
# Give 44 replicates to the 6 cells with heterogeneous CATE or nonlinear mu,
# and 43 to linear-mu homogeneous & heavy_saturation.
full_counts <- ifelse(cells$mu_form == "nonlinear" |
                        cells$scenario %in% c("linear_interaction", "mild_saturation"), 44L, 43L)
stopifnot(sum(full_counts) == 350L)
full_roster <- make_rows(cells, full_counts)
full_roster$preflight <- full_roster$replicate <= 2L
write.csv(full_roster, file.path(out_dir, "design_roster_full350.csv"), row.names = FALSE)

# 2. Concentrated local trial roster: 50 replicates x 3 high-leverage nonlinear-mu cells
conc_cells <- cells[cells$mu_form == "nonlinear" &
                      cells$scenario %in% c("homogeneous", "linear_interaction", "mild_saturation"), ]
conc_roster <- make_rows(conc_cells, rep(50L, nrow(conc_cells)))
conc_roster$in_full350 <- conc_roster$replicate <= 44L
write.csv(conc_roster, file.path(out_dir, "design_roster_concentrated150.csv"), row.names = FALSE)

cat(sprintf("Wrote full roster (%d datasets) and concentrated roster (%d datasets) to %s\n",
            nrow(full_roster), nrow(conc_roster), out_dir))
