# Build a research copy of the pinned treatment transition with an explicit scale.
source("../bcf-linear/research-proposals/issue-4/boundary-precision/q-audit/high-dimensional/cate-projection/hillclimb/native/engine.R")
paths <- .joint_paths()
source_root <- dirname(dirname(paths$src))
build <- file.path("tmp", "bslim-full-scale-refits-20261211", "kernel")
dir.create(build, recursive = TRUE, showWarnings = FALSE)
original <- file.path(source_root, "src", "horseshoe_samplers_old.cpp")
lines <- readLines(original, warn = FALSE)
end <- which(grepl("SECTION 4: MAIN C++ WORKER", lines, fixed = TRUE))
stopifnot(length(end) == 1L)
lines <- lines[seq_len(end - 2L)]
old_name <- "updateLinearTreatmentCpp_cpp_old("
stopifnot(sum(grepl(old_name, lines, fixed = TRUE)) == 1L)
lines <- sub(old_name, "updateLinearTreatmentScale(", lines, fixed = TRUE)
signature <- which(trimws(lines) == "double hn_scale = 1.0) {")
stopifnot(length(signature) == 1L)
lines[signature] <- paste0("    double hn_scale = 1.0, double local_prior_scale = 1.0) {\n",
  "  if (!(local_prior_scale > 0) || !std::isfinite(local_prior_scale) ||\n",
  "      sample_global_prior != \"hc-hs\" || !gibbs || !unlink ||\n",
  "      regularize_ATE || beta_int.size() != 0) {\n",
  "    cpp11::stop(\"This research kernel requires hc-hs, unlinked main-effects Gibbs and a positive local scale\");\n",
  "  }")
old_update <- "nu[j] = rinvgamma(1.0, 1.0 + 1.0 / safe_var(tau_beta[j]*tau_beta[j]));"
location <- which(trimws(lines) == old_update)
stopifnot(length(location) == 1L)
lines[location] <- paste0("        nu[j] = rinvgamma(1.0, 1.0 / (local_prior_scale * local_prior_scale) +\n",
                         "                              1.0 / safe_var(tau_beta[j]*tau_beta[j]));")
# Use the identical Eigen headers as the pinned package build.
eigen <- normalizePath(file.path(source_root, "deps", "eigen", "Eigen"), winslash = "/")
lines <- sub("#include <Eigen/Dense>", paste0('#include "', eigen, '/Dense"'), lines, fixed = TRUE)
lines <- sub("#include <Eigen/Cholesky>", paste0('#include "', eigen, '/Cholesky"'), lines, fixed = TRUE)
generated <- file.path(build, "scale_kernel.cpp")
writeLines(lines, generated)
# R CMD SHLIB receives basenames in its working directory so workspace spaces
# are preserved by make on Windows.
compile <- cpp11::cpp_source
statements <- as.list(body(compile))
location <- which(vapply(statements, function(expr) is.call(expr) &&
  identical(expr[[1]], as.name("<-")) && identical(expr[[2]], as.name("source_files")), logical(1)))
stopifnot(length(location) == 1L)
statements[[location]] <- quote(source_files <- basename(c(new_file_path, cpp_path)))
body(compile) <- as.call(statements)
compile(generated, clean = FALSE, quiet = FALSE, cxx_std = "CXX17",
        dir = file.path(build, "compiled"))
dll <- list.files(file.path(build, "compiled", "src"), "\\.dll$", full.names = TRUE)
stopifnot(length(dll) == 1L)
jsonlite::write_json(list(source_pin = paths$pin,
                         original_md5 = unname(tools::md5sum(original)),
                         modified_md5 = unname(tools::md5sum(generated)),
                         dll = normalizePath(dll, winslash = "/"),
                         wrapper = normalizePath(file.path(build, "compiled", "R", "cpp11.R"), winslash = "/")),
                    file.path(build, "manifest.json"), auto_unbox = TRUE, pretty = TRUE)
cat("Built native half-Cauchy scale kernel\n")
