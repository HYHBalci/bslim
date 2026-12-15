# Build the interaction-enabled C++ local-scale treatment kernel from the pinned
# src/horseshoe_samplers_old.cpp source. Supports separate half-Cauchy local
# scales (local_prior_scale_main, local_prior_scale_int) for unlinked hc-hs Gibbs.

repo_root <- normalizePath(".", winslash = "/")
lib_dir <- Sys.getenv("BSLIM_LIB", file.path(repo_root, "tmp", "issue4-bslim-lib"))
.libPaths(c(normalizePath(lib_dir, winslash = "/"), .libPaths()))

source_root <- normalizePath(Sys.getenv("BSLIM_SOURCE", repo_root), winslash = "/")
original <- file.path(source_root, "src", "horseshoe_samplers_old.cpp")
stopifnot(file.exists(original))

build_dir <- file.path(repo_root, "research", "bslim-paper-scale-sweep-2026-12-14",
                       "local-output", "kernel")
dir.create(build_dir, recursive = TRUE, showWarnings = FALSE)

lines <- readLines(original, warn = FALSE)
end <- which(grepl("SECTION 4: MAIN C++ WORKER", lines, fixed = TRUE))
stopifnot(length(end) == 1L)
lines <- lines[seq_len(end - 2L)]

old_name <- "updateLinearTreatmentCpp_cpp_old("
stopifnot(sum(grepl(old_name, lines, fixed = TRUE)) == 1L)
lines <- sub(old_name, "updateLinearTreatmentScaleInt(", lines, fixed = TRUE)

sig_idx <- which(trimws(lines) == "double hn_scale = 1.0) {")
stopifnot(length(sig_idx) == 1L)
lines[sig_idx] <- paste0(
  "    double hn_scale = 1.0,\n",
  "    double local_prior_scale_main = 1.0,\n",
  "    double local_prior_scale_int = 1.0) {\n",
  "  if (!(local_prior_scale_main > 0.0) || !std::isfinite(local_prior_scale_main) ||\n",
  "      !(local_prior_scale_int > 0.0) || !std::isfinite(local_prior_scale_int) ||\n",
  "      sample_global_prior != \"hc-hs\" || !gibbs || !unlink ||\n",
  "      regularize_ATE) {\n",
  "    cpp11::stop(\"updateLinearTreatmentScaleInt requires hc-hs, unlinked Gibbs, unregularized ATE, and positive main/interaction local scales\");\n",
  "  }"
)

# Patch main-effect local auxiliary update
old_main_nu <- "nu[j] = rinvgamma(1.0, 1.0 + 1.0 / safe_var(tau_beta[j]*tau_beta[j]));"
loc_main <- which(trimws(lines) == old_main_nu)
stopifnot(length(loc_main) == 1L)
lines[loc_main] <- paste0(
  "        nu[j] = rinvgamma(1.0, 1.0 / (local_prior_scale_main * local_prior_scale_main) +\n",
  "                              1.0 / safe_var(tau_beta[j]*tau_beta[j]));"
)

# Patch unlinked interaction local auxiliary update (appears in hybrid and hc-hs branches; patch both)
old_int_nu <- "nu[full_idx] = rinvgamma(1.0, 1.0 + 1.0 / safe_var(tau_beta[full_idx]*tau_beta[full_idx]));"
loc_int <- which(trimws(lines) == old_int_nu)
stopifnot(length(loc_int) == 2L)
lines[loc_int] <- paste0(
  "          nu[full_idx] = rinvgamma(1.0, 1.0 / (local_prior_scale_int * local_prior_scale_int) +\n",
  "                                       1.0 / safe_var(tau_beta[full_idx]*tau_beta[full_idx]));"
)

# Pin identical Eigen headers as the installed bslim package
eigen <- normalizePath(file.path(source_root, "deps", "eigen", "Eigen"), winslash = "/")
stopifnot(file.exists(file.path(eigen, "Dense")))
lines <- sub("#include <Eigen/Dense>", paste0('#include "', eigen, '/Dense"'), lines, fixed = TRUE)
lines <- sub("#include <Eigen/Cholesky>", paste0('#include "', eigen, '/Cholesky"'), lines, fixed = TRUE)

generated <- file.path(build_dir, "scale_kernel_int.cpp")
writeLines(lines, generated)

# Ensure R CMD SHLIB receives basenames so spaces in OneDrive path work on Windows
compile <- cpp11::cpp_source
statements <- as.list(body(compile))
loc_src <- which(vapply(statements, function(expr) {
  is.call(expr) && identical(expr[[1]], as.name("<-")) && identical(expr[[2]], as.name("source_files"))
}, logical(1)))
stopifnot(length(loc_src) == 1L)
statements[[loc_src]] <- quote(source_files <- basename(c(new_file_path, cpp_path)))
body(compile) <- as.call(statements)

compiled_dir <- file.path(build_dir, "compiled")
unlink(compiled_dir, recursive = TRUE)
compile(generated, clean = FALSE, quiet = FALSE, cxx_std = "CXX17", dir = compiled_dir)

dll <- list.files(file.path(compiled_dir, "src"), "\\.dll$", full.names = TRUE)
stopifnot(length(dll) == 1L)

manifest <- list(
  source_file = normalizePath(original, winslash = "/"),
  original_md5 = unname(tools::md5sum(original)),
  modified_md5 = unname(tools::md5sum(generated)),
  bslim_version = as.character(packageVersion("bslim")),
  dll = normalizePath(dll, winslash = "/"),
  wrapper = normalizePath(file.path(compiled_dir, "R", "cpp11.R"), winslash = "/")
)
jsonlite::write_json(manifest, file.path(build_dir, "manifest.json"), auto_unbox = TRUE, pretty = TRUE)
cat("Built interaction-enabled half-Cauchy scale kernel:\n")
cat("  DLL:", manifest$dll, "\n")
cat("  MD5:", manifest$modified_md5, "\n")
