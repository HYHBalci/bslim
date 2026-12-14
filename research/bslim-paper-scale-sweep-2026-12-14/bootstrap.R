# Run from the stochtree checkout with Rscript. Default checks the runtime only.
args <- commandArgs(trailingOnly = TRUE)
unknown <- setdiff(args, c("--install", "--check"))
if (length(unknown)) stop("Unknown arguments: ", paste(unknown, collapse = ", "))
file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(file_arg) != 1L) stop("Run this script with Rscript")
here <- dirname(normalizePath(sub("^--file=", "", file_arg), winslash = "/"))
repo <- normalizePath(file.path(here, "../.."), winslash = "/")
source_root <- Sys.getenv("BSLIM_SOURCE", repo)
description <- read.dcf(file.path(source_root, "DESCRIPTION"))
if (description[1, "Package"] != "bslim" || description[1, "Version"] != "0.1.1.9005")
  stop("Use the B-SLIM handoff branch or set BSLIM_SOURCE to the pinned source checkout")
sampler <- file.path(source_root, "R", "bcf_linear_probit.R")
if (!unname(tools::md5sum(sampler)) %in% c("648030e38ad82380e2a0aef291d1d41f",
                                         "170ed52b7162691b67a4e3975cae03d1"))
  stop("The continuous sampler differs from the verified source")
lib <- Sys.getenv("BSLIM_LIB", file.path(repo, "tmp", "issue4-bslim-lib"))
dir.create(lib, recursive = TRUE, showWarnings = FALSE)
lib <- normalizePath(lib, winslash = "/")
.libPaths(c(lib, .libPaths()))
fields <- intersect(c("Imports", "LinkingTo"), colnames(description))
dependencies <- unique(trimws(sub("\\s*\\(.*$", "", unlist(strsplit(
  paste(description[1, fields], collapse = ","), ",")))))
dependencies <- setdiff(unique(c(dependencies, "jsonlite")), c("R", "stats"))
headers <- c("deps/eigen/Eigen/Dense", "deps/fmt/include/fmt/format.h",
             "deps/fast_double_parser/include/fast_double_parser.h")
if (any(!file.exists(file.path(source_root, headers))))
  stop("Source headers are missing. Initialize the checkout's Git submodules")
if ("--install" %in% args) {
  needed <- dependencies[!vapply(dependencies, requireNamespace, logical(1), quietly = TRUE)]
  if (length(needed)) install.packages(needed, lib = lib,
    repos = Sys.getenv("R_REPOSITORY", "https://cloud.r-project.org"))
  install.packages(source_root, lib = lib, repos = NULL, type = "source",
                   INSTALL_opts = "--preclean")
}
missing <- c("bslim", dependencies)[!vapply(c("bslim", dependencies), requireNamespace,
                                           logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing packages: ", paste(missing, collapse = ", "),
                          ". Run this script with --install")
engine <- file.path(repo, "..", "bcf-linear", "research-proposals", "issue-4",
  "boundary-precision", "q-audit", "high-dimensional", "cate-projection", "hillclimb", "native", "engine.R")
if (!file.exists(engine)) stop("Check out the matching bcf-linear branch beside stochtree")
Sys.setenv(BSLIM_LIB = lib, BSLIM_SOURCE = source_root)
source(engine)
paths <- .joint_paths()
cat("PASS: verified B-SLIM", as.character(packageVersion("bslim")), "\n")
cat("Source:", normalizePath(source_root, winslash = "/"), "\nLibrary:", lib, "\n")
cat("Reference commit:", paths$pin, "\n")
cat("The revised paper-scenario generator and interaction scale sweep are still pending.\n")
