# Reproducible synthetic cohort demo. Run from the project root.
suppressPackageStartupMessages(library(MultiAssayExperiment))
source(file.path("R", "simulation", "synthetic_cohort.R"))

cohort <- generate_synthetic_cohort(seed = 20261120L)
output_root <- file.path("data", "synthetic_v0.1")
analysis_dir <- file.path(output_root, "analysis")
truth_dir <- file.path(output_root, "truth")
written <- export_synthetic_cohort(cohort, analysis_dir = analysis_dir, truth_dir = truth_dir)

stopifnot(isTRUE(methods::validObject(cohort$mae)))
cat("Synthetic cohort v0.1 generated with seed", cohort$seed, "\n")
cat("Participants:", nrow(cohort$sample_metadata), "\n")
cat("Truth records:", nrow(cohort$truth$records), "\n")
cat("Output files:\n")
cat(paste0("  ", unname(written)), sep = "\n")
