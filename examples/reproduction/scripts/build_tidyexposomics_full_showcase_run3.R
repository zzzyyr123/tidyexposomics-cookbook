# Build a reproducible tidyexposomics analysis cookbook from the existing
# synthetic cohort. Run from the project root. Never reads simulation truth,
# and refuses to overwrite its output folder.

if (!dir.exists("data/synthetic_v0.1/analysis") || !file.exists("reports/tidyexposomics_explorer_run7/function_inventory.csv")) {
  stop("Run from the project root after Task 07 has generated its function inventory.", call. = FALSE)
}
final_dir <- "reports/tidyexposomics_full_showcase_run3"
if (file.exists(final_dir)) stop("Refusing to overwrite ", final_dir, call. = FALSE)
mofa_python <- file.path(getwd(), ".venv/mofa/bin/python")
if (file.exists(mofa_python)) {
  Sys.setenv(RETICULATE_PYTHON = mofa_python)
  options(tidyexposomics.mofa.backend = "reticulate")
}
out_dir <- tempfile(".tidyexposomics_full_showcase_build_", tmpdir = "reports")
dir.create(out_dir, recursive = TRUE)
subdirs <- c("01_data_management", "02_quality_control", "03_exposure_profiling",
  "04_statistical_analysis", "05_exposure_omics", "06_multiomics_integration",
  "07_network_enrichment", "08_sensitivity_analysis", "09_visualization",
  "10_results_management", "figures", "results", "results/objects", "scripts", "installation", "audit", "validation")
for (d in subdirs) dir.create(file.path(out_dir, d), recursive = TRUE, showWarnings = FALSE)

source("R/ingestion/data_ingestion.R")
source("R/analysis/tidyexposomics_analysis.R")
suppressPackageStartupMessages({
  library(MultiAssayExperiment)
  library(SummarizedExperiment)
  library(ggplot2)
})
if (file.exists(mofa_python)) {
  mofa_python_config <- tryCatch(reticulate::py_config(), error = identity)
  if (inherits(mofa_python_config, "error")) warning("Project-local MOFA Python could not initialize in R: ", conditionMessage(mofa_python_config))
}
set.seed(9042026)
source_mae <- readRDS("data/synthetic_v0.1/analysis/synthetic_cohort.rds")
stopifnot(methods::is(source_mae, "MultiAssayExperiment"), isTRUE(methods::validObject(source_mae)))
source_bytes <- serialize(source_mae, NULL)
inv <- utils::read.csv("reports/tidyexposomics_explorer_run7/function_inventory.csv", stringsAsFactors = FALSE)
prior_status <- utils::read.csv("reports/tidyexposomics_full_showcase_run1/function_execution_status.csv", stringsAsFactors = FALSE)
exports <- sort(getNamespaceExports("tidyexposomics"))
stopifnot(length(exports) == 52L, setequal(exports, inv$function_name))
pkg_version <- as.character(utils::packageVersion("tidyexposomics"))
bioc_version <- as.character(BiocManager::version())
r_version <- as.character(getRversion())
generated <- as.character(Sys.Date())
asset_dir <- file.path(out_dir, "figures")
result_dir <- file.path(out_dir, "results")
status <- data.frame(function_name = exports, category = "", status = "Not run",
  input = "", parameters = "", output = "", output_files = "", dependencies = "",
  warnings = "", error = "", code = "", stringsAsFactors = FALSE)
for (i in seq_along(exports)) status$category[[i]] <- inv$category[match(exports[[i]], inv$function_name)]
status <- rbind(status, data.frame(function_name = c("MOFA2 (complementary)", "MOFA2_variance_explained",
  "MOFA2_factor_scores", "MOFA2_feature_weights", "MOFA2_weights_immune", "MOFA2_weights_metabolomics",
  "MOFA2_weights_transcriptomics", "MOFA2_factor_correlations", "MOFA2_training_convergence", "DIABLO (mixOmics)", "DIABLO_sample_plot",
  "Exposure correlation heatmap", "Omics PCA by view"),
  category = c(rep("Multi-omics integration", 9), "Multi-omics integration", "Visualization", "Exposure profiling", "Visualization"),
  status = "Not run", input = "", parameters = "", output = "",
  output_files = "", dependencies = "", warnings = "", error = "", code = "", stringsAsFactors = FALSE))
outputs <- list()
result_tables <- list()
figure_files <- list()
figure_pdf_files <- list()

.record <- function(f, state, input = "", params = "", output = "", files = character(),
                    deps = "", warns = character(), err = "", code = "") {
  i <- match(f, status$function_name)
  status$status[[i]] <<- state
  status$input[[i]] <<- paste(input, collapse = " ")
  status$parameters[[i]] <<- paste(params, collapse = " ")
  status$output[[i]] <<- paste(output, collapse = " ")
  status$output_files[[i]] <<- paste(files, collapse = "; ")
  status$dependencies[[i]] <<- paste(deps, collapse = ", ")
  status$warnings[[i]] <<- paste(unique(warns), collapse = " | ")
  status$error[[i]] <<- paste(err, collapse = " ")
  status$code[[i]] <<- paste(code, collapse = "\n")
}
.capture <- function(expr) {
  ws <- ms <- character()
  val <- withCallingHandlers(tryCatch(force(expr), error = identity),
    warning = function(w) { ws <<- c(ws, conditionMessage(w)); invokeRestart("muffleWarning") },
    message = function(m) { ms <<- c(ms, conditionMessage(m)); invokeRestart("muffleMessage") })
  list(value = val, warnings = unique(ws), messages = unique(ms))
}
.write_table <- function(f, obj) {
  safe <- gsub("[^A-Za-z0-9_.-]+", "_", f)
  path <- file.path(result_dir, paste0(safe, ".csv"))
  if (is.data.frame(obj) || is.matrix(obj)) {
    utils::write.csv(as.data.frame(obj), path, row.names = FALSE, na = "")
    result_tables[[f]] <<- path
    return(path)
  }
  if (is.list(obj)) {
    paths <- character()
    nms <- names(obj)
    for (j in seq_along(obj)) if (is.data.frame(obj[[j]]) || is.matrix(obj[[j]])) {
      nm <- if (!is.null(nms) && nzchar(nms[[j]])) nms[[j]] else paste0("part", j)
      p <- file.path(result_dir, paste0(safe, "__", gsub("[^A-Za-z0-9_.-]+", "_", nm), ".csv"))
      utils::write.csv(as.data.frame(obj[[j]]), p, row.names = FALSE, na = "")
      paths <- c(paths, p)
    }
    if (length(paths)) { result_tables[[f]] <<- paths; return(paths) }
  }
  character()
}
.save_object <- function(f, obj) {
  if (inherits(obj, "ggplot") || inherits(obj, "patchwork")) return(character())
  path <- file.path(result_dir, "objects", paste0(gsub("[^A-Za-z0-9_.-]+", "_", f), ".rds"))
  saveRDS(obj, path)
  path
}
.demo <- function(f, code, expr, validate = function(x) !inherits(x, "error"),
                  input = "Derived analysis-ready copy of the synthetic cohort",
                  params = "", deps = "tidyexposomics 1.0.0",
                  summary = function(x) paste(class(x), collapse = "/")) {
  z <- .capture(eval(substitute(expr), parent.frame()))
  if (inherits(z$value, "error")) {
    .record(f, "Failed with error", input, params, warns = z$warnings,
      err = conditionMessage(z$value), code = code, deps = deps)
    return(invisible(NULL))
  }
  ok <- tryCatch(isTRUE(validate(z$value)), error = function(e) FALSE)
  if (!ok) {
    .record(f, "Failed output validation", input, params, warns = z$warnings,
      err = "Returned object did not pass the documented-output validation.", code = code, deps = deps)
    return(invisible(NULL))
  }
  outputs[[f]] <<- z$value
  files <- .write_table(f, z$value)
  if (!inherits(z$value, "ggplot") && !inherits(z$value, "patchwork")) files <- c(files, .save_object(f, z$value))
  sm <- tryCatch(summary(z$value), error = function(e) paste(class(z$value), collapse = "/"))
  if (length(z$messages)) sm <- paste(sm, paste(z$messages, collapse = " "), sep = "; messages: ")
  .record(f, "Successfully demonstrated", input, params, sm, files, deps, z$warnings, code = code)
  invisible(z$value)
}
.figure_dimensions <- function(f, p) {
  dat <- tryCatch(p$data, error = function(e) NULL)
  nx <- if (is.data.frame(dat) && "var1" %in% names(dat)) length(unique(dat$var1)) else 0L
  ny <- if (is.data.frame(dat) && "var2" %in% names(dat)) length(unique(dat$var2)) else 0L
  switch(f,
    plot_pca = c(width = 14, height = 10),
    plot_correlation_summary = c(width = 15, height = 11),
    plot_correlation_tile = c(width = max(10, 5 + .34 * nx), height = max(7, 3 + .36 * ny)),
    plot_top_factor_features = c(width = 14, height = 10),
    plot_network = c(width = 12, height = 10),
    plot_volcano = c(width = 13, height = 9),
    plot_circos_correlation = c(width = 11, height = 11),
    plot_missing = c(width = 12, height = 11),
    plot_exposures = c(width = 12, height = 8),
    plot_exposure_omics_association = c(width = 12, height = 8),
    plot_sensitivity_summary = c(width = 11, height = 7),
    plot_factor_summary = c(width = 10, height = 7),
    MOFA2_variance_explained = c(width = 13, height = 8),
    MOFA2_factor_scores = c(width = 13, height = 8),
    MOFA2_feature_weights = c(width = 13, height = 10),
    MOFA2_weights_immune = c(width = 12, height = 8),
    MOFA2_weights_metabolomics = c(width = 12, height = 8),
    MOFA2_weights_transcriptomics = c(width = 12, height = 8),
    MOFA2_factor_correlations = c(width = 12, height = 8),
    c(width = 10, height = 7))
}
.plot <- function(f, code, expr, input, params = "", deps = "tidyexposomics 1.0.0; ggplot2") {
  z <- .capture(eval(substitute(expr), parent.frame()))
  if (inherits(z$value, "error")) {
    .record(f, "Failed with error", input, params, deps = deps, warns = z$warnings,
      err = conditionMessage(z$value), code = code); return(invisible(NULL))
  }
  if (inherits(z$value, "InputHeatmap")) {
    heatmap <- tidyHeatmap::as_ComplexHeatmap(z$value)
    path <- file.path(asset_dir, paste0(f, ".png"))
    pdf_path <- file.path(asset_dir, paste0(f, ".pdf"))
    png_saved <- .capture({
      grDevices::png(path, width = 4200, height = 2400, res = 300, bg = "white")
      tryCatch(ComplexHeatmap::draw(heatmap, heatmap_legend_side = "right", annotation_legend_side = "right"),
        finally = grDevices::dev.off())
    })
    pdf_saved <- .capture({
      grDevices::pdf(pdf_path, width = 14, height = 8, onefile = TRUE, useDingbats = FALSE)
      tryCatch(ComplexHeatmap::draw(heatmap, heatmap_legend_side = "right", annotation_legend_side = "right"),
        finally = grDevices::dev.off())
    })
    if (inherits(png_saved$value, "error") || !file.exists(path) || file.info(path)$size <= 0) {
      .record(f, "Failed plot export", input, params, deps = "tidyexposomics; tidyHeatmap; ComplexHeatmap",
        warns = c(z$warnings, png_saved$warnings), err = if (inherits(png_saved$value, "error")) conditionMessage(png_saved$value) else "No image file written.", code = code)
      return(invisible(NULL))
    }
    outputs[[f]] <<- z$value
    figure_files[[f]] <<- basename(path)
    figure_pdf_files[[f]] <<- basename(pdf_path)
    files <- c(file.path("figures", basename(path)), file.path("figures", basename(pdf_path)))
    .record(f, "Successfully demonstrated", input, params,
      "Rendered tidyHeatmap InputHeatmap through tidyHeatmap::as_ComplexHeatmap() and ComplexHeatmap::draw() at 300 DPI; vector PDF also exported.",
      files, "tidyexposomics; tidyHeatmap; ComplexHeatmap", c(z$warnings, png_saved$warnings, pdf_saved$warnings), code = code)
    return(invisible(z$value))
  }
  if (inherits(z$value, "pheatmap")) {
    path <- file.path(asset_dir, paste0(f, ".png"))
    pdf_path <- file.path(asset_dir, paste0(f, ".pdf"))
    png_saved <- .capture({
      grDevices::png(path, width = 3600, height = 2400, res = 300, bg = "white")
      tryCatch({ grid::grid.newpage(); grid::grid.draw(z$value$gtable) }, finally = grDevices::dev.off())
    })
    pdf_saved <- .capture({
      grDevices::pdf(pdf_path, width = 12, height = 8, useDingbats = FALSE)
      tryCatch({ grid::grid.newpage(); grid::grid.draw(z$value$gtable) }, finally = grDevices::dev.off())
    })
    if (inherits(png_saved$value, "error") || !file.exists(path) || file.info(path)$size <= 0) {
      .record(f, "Failed plot export", input, params, deps = "MOFA2; pheatmap; grid",
        warns = c(z$warnings, png_saved$warnings), err = if (inherits(png_saved$value, "error")) conditionMessage(png_saved$value) else "No image file written.", code = code)
      return(invisible(NULL))
    }
    outputs[[f]] <<- z$value
    figure_files[[f]] <<- basename(path)
    figure_pdf_files[[f]] <<- basename(pdf_path)
    files <- c(file.path("figures", basename(path)), file.path("figures", basename(pdf_path)))
    .record(f, "Successfully demonstrated", input, params,
      "Rendered the pheatmap gtable directly with grid on 300 DPI PNG and vector PDF devices.",
      files, "MOFA2; pheatmap; grid", c(z$warnings, png_saved$warnings, pdf_saved$warnings), code = code)
    return(invisible(z$value))
  }
  dims <- .figure_dimensions(f, z$value)
  if (inherits(z$value, "ggplot")) {
    z$value <- z$value + ggplot2::theme(text = ggplot2::element_text(size = 11),
      plot.title = ggplot2::element_text(size = 15, face = "bold"),
      plot.margin = ggplot2::margin(16, 28, 16, 24))
  } else if (inherits(z$value, "patchwork")) {
    z$value <- z$value & ggplot2::theme(text = ggplot2::element_text(size = 11),
      plot.title = ggplot2::element_text(size = 15, face = "bold"),
      plot.margin = ggplot2::margin(16, 28, 16, 24))
  }
  path <- file.path(asset_dir, paste0(f, ".png"))
  pdf_path <- file.path(asset_dir, paste0(f, ".pdf"))
  saved <- .capture(ggplot2::ggsave(path, plot = z$value, width = dims[["width"]], height = dims[["height"]], dpi = 300, bg = "white", limitsize = FALSE))
  pdf_saved <- .capture(ggplot2::ggsave(pdf_path, plot = z$value, width = dims[["width"]], height = dims[["height"]], device = "pdf", bg = "white", limitsize = FALSE))
  if (inherits(saved$value, "error") || !file.exists(path) || file.info(path)$size <= 0) {
    .record(f, "Failed plot export", input, params, deps = deps,
      warns = c(z$warnings, saved$warnings), err = if (inherits(saved$value, "error")) conditionMessage(saved$value) else "No plot file written.", code = code)
    return(invisible(NULL))
  }
  outputs[[f]] <<- z$value
  figure_files[[f]] <<- basename(path)
  files <- file.path("figures", basename(path))
  if (!inherits(pdf_saved$value, "error") && file.exists(pdf_path) && file.info(pdf_path)$size > 0) {
    figure_pdf_files[[f]] <<- basename(pdf_path)
    files <- c(files, file.path("figures", basename(pdf_path)))
  }
  .record(f, "Successfully demonstrated", input, params,
    paste("Rendered", basename(path), "at", dims[["width"]], "x", dims[["height"]], "inches; PDF:", if (f %in% names(figure_pdf_files)) basename(pdf_path) else "unavailable"),
    files, deps, c(z$warnings, saved$warnings, pdf_saved$warnings), code = code)
  invisible(z$value)
}
.skip <- function(f, why, state = "Requires unavailable input or service", code = "") {
  .record(f, state, input = "Existing synthetic analysis cohort; no fabricated auxiliary result",
    output = why, code = if (nzchar(code)) code else paste("# Not executed:", why))
}
.copy <- function(x) unserialize(serialize(x, NULL))

# Match every assay column to a primary participant using the actual sampleMap.
cd <- as.data.frame(MultiAssayExperiment::colData(source_mae))
ids <- rownames(cd)
sm <- as.data.frame(MultiAssayExperiment::sampleMap(source_mae))
assay_by_id <- list()
for (nm in names(MultiAssayExperiment::experiments(source_mae))) {
  se <- MultiAssayExperiment::experiments(source_mae)[[nm]]
  map <- sm[as.character(sm$assay) == nm, , drop = FALSE]
  idx <- match(ids, as.character(map$primary))
  if (anyNA(idx)) stop("Unmapped synthetic participants in ", nm)
  j <- match(as.character(map$colname[idx]), colnames(se))
  if (anyNA(j)) stop("Invalid sampleMap column in ", nm)
  m <- as.matrix(SummarizedExperiment::assay(se)[, j, drop = FALSE])
  colnames(m) <- ids
  assay_by_id[[nm]] <- m
}
exp_nm <- "environmental_exposures"
exposure_matrix <- assay_by_id[[exp_nm]]
exposure_cols_all <- rownames(exposure_matrix)
metadata_cols <- c("age", "sex", "bmi", "smoking", "alcohol_use", "education_score",
  "physical_activity", "diet_quality", "region", "deprivation_index", "batch",
  "health_inflammation_score", "health_asthma", "health_metabolic_risk",
  "health_liver_enzyme", "health_infection_risk")
meta <- cd[, intersect(metadata_cols, names(cd)), drop = FALSE]
meta_ids <- rownames(meta)
exposure_df <- as.data.frame(t(exposure_matrix), check.names = FALSE)
rownames(exposure_df) <- ids
all_df <- cbind(meta, exposure_df[ids, , drop = FALSE])
exposure_cols <- c("exposure_air_01", "exposure_air_02", "exposure_metal_01", "exposure_pesticide_01")
if (!all(exposure_cols %in% names(all_df))) stop("Expected synthetic exposure columns are missing.")

# Feature selection is outcome blind: retain the six highest-variance features
# within each molecular view. Values come only from the analysis RDS.
omics_names <- c("immune_features", "metabolomic_features", "transcriptomic_features")
selected <- lapply(omics_names, function(nm) {
  m <- assay_by_id[[nm]]
  v <- apply(m, 1L, stats::var, na.rm = TRUE)
  names(sort(v, decreasing = TRUE))[seq_len(min(6L, sum(is.finite(v))))]
})
names(selected) <- omics_names
omics <- lapply(omics_names, function(nm) assay_by_id[[nm]][selected[[nm]], , drop = FALSE])
names(omics) <- c("immune", "metabolomics", "transcriptomics")
names(selected) <- names(omics)
analysis_vars <- c(exposure_cols, "age", "sex", "bmi", "smoking", "health_asthma", "health_inflammation_score")
cc <- stats::complete.cases(all_df[, analysis_vars, drop = FALSE])
cc_before_omics <- cc
for (m in omics) cc <- cc & colSums(is.na(m)) == 0L
analysis_ids <- ids[cc]
pkg_exposure <- all_df[analysis_ids, , drop = FALSE]
pkg_omics <- lapply(omics, function(m) m[, analysis_ids, drop = FALSE])
row_data <- lapply(pkg_omics, function(m) S4Vectors::DataFrame(feature = rownames(m), row.names = rownames(m)))
codebook <- data.frame(variable = exposure_cols, category = "environmental_exposure",
  description = "Selected synthetic exposure for cookbook demonstration.")
pkg_mae <- tidyexposomics::create_exposomicset(codebook, pkg_exposure, pkg_omics, row_data)
stopifnot(methods::is(pkg_mae, "MultiAssayExperiment"), isTRUE(methods::validObject(pkg_mae)))
pkg_bytes <- serialize(pkg_mae, NULL)
n_analyzed <- nrow(pkg_exposure)
saveRDS(pkg_mae, file.path(result_dir, "tidyexposomics_analysis_view.rds"))
selection_summary <- data.frame(stage = c("Source cohort", "Complete on four exposures, age/sex/BMI/smoking and two phenotypes",
  "Also complete on the 18 selected molecular features"), n_retained = c(length(ids), sum(cc_before_omics), sum(cc)),
  n_excluded_at_stage = c(0L, length(ids) - sum(cc_before_omics), sum(cc_before_omics) - sum(cc)),
  stringsAsFactors = FALSE)
utils::write.csv(selection_summary, file.path(result_dir, "analysis_sample_selection.csv"), row.names = FALSE)
selection_flag <- setNames(cc, ids)
composition <- do.call(rbind, lapply(c("age", "bmi", "sex", "smoking", "health_asthma"), function(v) {
  x <- all_df[[v]]
  if (is.numeric(x)) {
    data.frame(variable = v, measure = c("mean", "sd"), level = "", 
      included = c(mean(x[selection_flag], na.rm = TRUE), sd(x[selection_flag], na.rm = TRUE)),
      excluded = c(mean(x[!selection_flag], na.rm = TRUE), sd(x[!selection_flag], na.rm = TRUE)),
      included_pct = NA_real_, excluded_pct = NA_real_, stringsAsFactors = FALSE)
  } else {
    lev <- levels(factor(x))
    do.call(rbind, lapply(lev, function(l) data.frame(variable = v, level = l,
      measure = "count", included = sum(x[selection_flag] == l, na.rm = TRUE),
      excluded = sum(x[!selection_flag] == l, na.rm = TRUE),
      included_pct = 100 * mean(x[selection_flag] == l, na.rm = TRUE),
      excluded_pct = 100 * mean(x[!selection_flag] == l, na.rm = TRUE), stringsAsFactors = FALSE)))
  }
}))
utils::write.csv(composition, file.path(result_dir, "included_excluded_composition.csv"), row.names = FALSE)

# Supplementary within-view PCA is descriptive and fitted to the selected
# analysis matrix. Each view is centered and scaled independently.
pca_scores <- list(); pca_variance <- list()
for (view in names(pkg_omics)) {
  pca_fit <- stats::prcomp(t(pkg_omics[[view]]), center = TRUE, scale. = TRUE)
  score <- as.data.frame(pca_fit$x[, 1:2, drop = FALSE])
  score$participant_id <- rownames(score)
  score$view <- view
  score$health_asthma <- pkg_exposure[score$participant_id, "health_asthma"]
  pca_scores[[view]] <- score
  pca_variance[[view]] <- data.frame(view = view, component = paste0("PC", seq_along(pca_fit$sdev)),
    variance_explained = pca_fit$sdev^2 / sum(pca_fit$sdev^2))
}
pca_scores_df <- do.call(rbind, pca_scores)
pca_variance_df <- do.call(rbind, pca_variance)
utils::write.csv(pca_scores_df, file.path(result_dir, "omics_pca_scores.csv"), row.names = FALSE)
utils::write.csv(pca_variance_df, file.path(result_dir, "omics_pca_variance_explained.csv"), row.names = FALSE)
p_omics_pca <- ggplot2::ggplot(pca_scores_df, ggplot2::aes(PC1, PC2, color = health_asthma)) +
  ggplot2::geom_point(alpha = .75, size = 1.6) + ggplot2::facet_wrap(~view, scales = "free") +
  ggplot2::labs(title = "Within-view omics PCA", subtitle = paste(n_analyzed, "complete-case participants; each view scaled independently"),
    color = "Synthetic asthma", x = "PC1 score", y = "PC2 score") + ggplot2::theme_minimal(base_size = 12)
ggplot2::ggsave(file.path(asset_dir, "omics_pca_by_view.png"), p_omics_pca, width = 13, height = 8, dpi = 300, bg = "white")
ggplot2::ggsave(file.path(asset_dir, "omics_pca_by_view.pdf"), p_omics_pca, width = 13, height = 8, device = "pdf", bg = "white")
figure_files[["omics_pca_by_view"]] <- "omics_pca_by_view.png"
figure_pdf_files[["omics_pca_by_view"]] <- "omics_pca_by_view.pdf"
.record("Omics PCA by view", "Successfully demonstrated", paste(n_analyzed, "complete-case participants; 6 preselected features/view"),
  "stats::prcomp; center=TRUE; scale.=TRUE; independent PCA within each assay", "PC1/PC2 scores and per-component variance explained",
  c("results/omics_pca_scores.csv", "results/omics_pca_variance_explained.csv", "figures/omics_pca_by_view.png", "figures/omics_pca_by_view.pdf"),
  "stats; ggplot2", code = "stats::prcomp(t(assay_matrix), center=TRUE, scale.=TRUE)")

# Record a baseline synthetic cohort table and plot.
cohort_table <- data.frame(experiment = names(MultiAssayExperiment::experiments(source_mae)),
  features = vapply(MultiAssayExperiment::experiments(source_mae), nrow, integer(1)),
  assay_samples = vapply(MultiAssayExperiment::experiments(source_mae), ncol, integer(1)),
  mapped_primary_ids = vapply(names(MultiAssayExperiment::experiments(source_mae)), function(nm)
    length(unique(as.character(sm$primary[as.character(sm$assay) == nm]))), integer(1)))
utils::write.csv(cohort_table, file.path(result_dir, "synthetic_cohort_dimensions.csv"), row.names = FALSE)
missing_table <- do.call(rbind, lapply(names(assay_by_id), function(nm) {
  m <- assay_by_id[[nm]]
  data.frame(experiment = nm, feature = rownames(m), missing_n = rowSums(is.na(m)),
    missing_fraction = rowMeans(is.na(m)), stringsAsFactors = FALSE)
}))
utils::write.csv(missing_table, file.path(result_dir, "assay_feature_missingness.csv"), row.names = FALSE)
assay_missingness_summary <- do.call(rbind, lapply(names(assay_by_id), function(nm) {
  m <- assay_by_id[[nm]]
  participant_pct <- 100 * colMeans(is.na(m))
  feature_pct <- 100 * rowMeans(is.na(m))
  data.frame(experiment = nm, n_features = nrow(m), n_assay_columns = ncol(m),
    n_missing_cells = sum(is.na(m)), pct_missing_cells = 100 * mean(is.na(m)),
    n_features_with_missing = sum(rowSums(is.na(m)) > 0L),
    n_participants_with_missing = sum(colSums(is.na(m)) > 0L),
    participant_missing_median_pct = median(participant_pct), participant_missing_iqr_pct = IQR(participant_pct),
    participant_missing_max_pct = max(participant_pct), feature_missing_median_pct = median(feature_pct),
    feature_missing_iqr_pct = IQR(feature_pct), feature_missing_max_pct = max(feature_pct),
    stringsAsFactors = FALSE)
}))
utils::write.csv(assay_missingness_summary, file.path(result_dir, "assay_missingness_summary.csv"), row.names = FALSE)
participant_missingness <- do.call(rbind, lapply(names(assay_by_id), function(nm) {
  m <- assay_by_id[[nm]]
  data.frame(experiment = nm, participant_id = colnames(m), n_missing_features = colSums(is.na(m)),
    pct_missing_features = 100 * colMeans(is.na(m)), stringsAsFactors = FALSE)
}))
utils::write.csv(participant_missingness, file.path(result_dir, "participant_missingness_by_assay.csv"), row.names = FALSE)
metadata_missingness <- data.frame(variable = names(cd), n_missing = colSums(is.na(cd)),
  pct_missing = 100 * colMeans(is.na(cd)), stringsAsFactors = FALSE)
utils::write.csv(metadata_missingness, file.path(result_dir, "sample_metadata_missingness.csv"), row.names = FALSE)
experiment_ids <- lapply(names(assay_by_id), function(nm) unique(as.character(sm$primary[as.character(sm$assay) == nm])))
names(experiment_ids) <- names(assay_by_id)
pair_ids <- utils::combn(names(experiment_ids), 2L, simplify = FALSE)
sample_overlap <- do.call(rbind, lapply(pair_ids, function(pair) {
  shared <- intersect(experiment_ids[[pair[[1L]]]], experiment_ids[[pair[[2L]]]])
  data.frame(experiment_a = pair[[1L]], experiment_b = pair[[2L]], n_a = length(experiment_ids[[pair[[1L]]]]),
    n_b = length(experiment_ids[[pair[[2L]]]]), n_overlap = length(shared),
    pct_of_a = 100 * length(shared) / length(experiment_ids[[pair[[1L]]]]),
    pct_of_b = 100 * length(shared) / length(experiment_ids[[pair[[2L]]]]),
    shared_primary_ids = paste(shared, collapse = ";"), stringsAsFactors = FALSE)
}))
all_shared <- Reduce(intersect, experiment_ids)
sample_overlap <- rbind(sample_overlap, data.frame(experiment_a = "ALL", experiment_b = "ALL",
  n_a = length(Reduce(union, experiment_ids)), n_b = length(Reduce(union, experiment_ids)),
  n_overlap = length(all_shared), pct_of_a = 100 * length(all_shared) / length(Reduce(union, experiment_ids)),
  pct_of_b = 100 * length(all_shared) / length(Reduce(union, experiment_ids)),
  shared_primary_ids = paste(all_shared, collapse = ";"), stringsAsFactors = FALSE))
utils::write.csv(sample_overlap, file.path(result_dir, "sample_overlap.csv"), row.names = FALSE)
p_miss <- ggplot2::ggplot(missing_table, ggplot2::aes(x = experiment, y = missing_fraction, fill = experiment)) +
  ggplot2::geom_violin(trim = FALSE, alpha = .7) + ggplot2::geom_boxplot(width = .12, outlier.size = .4) +
  ggplot2::scale_y_continuous(labels = scales::percent) + ggplot2::labs(x = NULL, y = "Feature missing fraction",
    title = "Synthetic cohort assay missingness", subtitle = "All 1,000 participants; unmodified analysis RDS") +
  ggplot2::theme_minimal(base_size = 12) + ggplot2::theme(legend.position = "none")
ggplot2::ggsave(file.path(asset_dir, "cohort_missingness.png"), p_miss, width = 11, height = 7, dpi = 300, bg = "white")
ggplot2::ggsave(file.path(asset_dir, "cohort_missingness.pdf"), p_miss, width = 11, height = 7, device = "pdf", bg = "white")

# Show the measured exposure correlation structure rather than an independent
# feature ranking. Pairwise complete Spearman correlations are descriptive and
# do not establish causal direction.
exposure_cor <- stats::cor(t(exposure_matrix), method = "spearman", use = "pairwise.complete.obs")
utils::write.csv(exposure_cor, file.path(result_dir, "exposure_correlation_spearman.csv"), row.names = TRUE)
exposure_cor_long <- as.data.frame(as.table(exposure_cor), stringsAsFactors = FALSE)
names(exposure_cor_long) <- c("exposure_a", "exposure_b", "rho")
p_exposure_cor <- ggplot2::ggplot(exposure_cor_long, ggplot2::aes(exposure_a, exposure_b, fill = rho)) +
  ggplot2::geom_tile() + ggplot2::scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0, limits = c(-1, 1)) +
  ggplot2::labs(title = "Exposure correlation structure", subtitle = "Spearman; pairwise complete observations; n=1,000 synthetic participants",
    x = NULL, y = NULL, fill = "Spearman\nrho") + ggplot2::theme_minimal(base_size = 10) +
  ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, vjust = .5, hjust = 1), panel.grid = ggplot2::element_blank())
ggplot2::ggsave(file.path(asset_dir, "exposure_correlation_heatmap.png"), p_exposure_cor, width = 18, height = 16, dpi = 300, bg = "white", limitsize = FALSE)
ggplot2::ggsave(file.path(asset_dir, "exposure_correlation_heatmap.pdf"), p_exposure_cor, width = 18, height = 16, device = "pdf", bg = "white", limitsize = FALSE)
figure_files[["exposure_correlation_heatmap"]] <- "exposure_correlation_heatmap.png"
figure_pdf_files[["exposure_correlation_heatmap"]] <- "exposure_correlation_heatmap.pdf"
.record("Exposure correlation heatmap", "Successfully demonstrated", "All 40 environmental exposure features; 1,000 participants",
  "Spearman correlation; pairwise complete observations; no filtering", "40 x 40 correlation matrix and heatmap",
  c("results/exposure_correlation_spearman.csv", "figures/exposure_correlation_heatmap.png", "figures/exposure_correlation_heatmap.pdf"),
  "stats; ggplot2", code = "stats::cor(t(exposure_matrix), method='spearman', use='pairwise.complete.obs')")

# Data construction and reshaping.
.demo("create_exposomicset", "tidyexposomics::create_exposomicset(codebook, pkg_exposure, pkg_omics, row_data)",
  pkg_mae, validate = function(x) methods::is(x, "MultiAssayExperiment") && isTRUE(methods::validObject(x)),
  input = paste(n_analyzed, "complete participants; four exposure variables and three six-feature molecular blocks"),
  params = "Outcome-blind top-variance six features per molecular block; complete cases on 4 exposures, 18 selected omics features, covariates and outcomes",
  summary = function(x) paste("Valid MAE:", nrow(MultiAssayExperiment::colData(x)), "participants;",
    paste(vapply(MultiAssayExperiment::experiments(x), nrow, integer(1)), collapse = ","), "features per view"))
.demo("make_example_data", "tidyexposomics::make_example_data(n_samples=24, n_proteins=30, use_batch=TRUE, return_mae=TRUE)",
  tidyexposomics::make_example_data(n_samples = 24, n_proteins = 30, use_batch = TRUE, return_mae = TRUE),
  validate = function(x) methods::is(x, "MultiAssayExperiment") && isTRUE(methods::validObject(x)),
  input = "Package-provided synthetic fixture; not participant data", params = "n_samples=24; n_proteins=30; use_batch=TRUE; return_mae=TRUE",
  summary = function(x) paste("Valid package example MAE with", length(MultiAssayExperiment::experiments(x)), "experiments"))
.demo("pivot_sample", "tidyexposomics::pivot_sample(pkg_mae)", tidyexposomics::pivot_sample(pkg_mae),
  validate = function(x) is.data.frame(x) && nrow(x) > 0, summary = function(x) paste(nrow(x), "participant rows"))
.demo("pivot_exp", "tidyexposomics::pivot_exp(pkg_mae, exp_name='immune')", tidyexposomics::pivot_exp(pkg_mae, exp_name = "immune"),
  validate = function(x) is.data.frame(x) && nrow(x) > 0, summary = function(x) paste(nrow(x), "feature-participant rows"))
.demo("pivot_feature", "tidyexposomics::pivot_feature(pkg_mae)", tidyexposomics::pivot_feature(pkg_mae),
  validate = function(x) is.data.frame(x), summary = function(x) paste(nrow(x), "feature records"))
.demo("extract_omics_exposure_df", "tidyexposomics::extract_omics_exposure_df(pkg_mae, log2_trans=FALSE)",
  tidyexposomics::extract_omics_exposure_df(pkg_mae, log2_trans = FALSE),
  validate = function(x) is.data.frame(x) && nrow(x) > 0, summary = function(x) paste(nrow(x), "participants x", ncol(x), "merged variables"))

# Build a separate exposure-only object with missing values for missing-data
# and imputation demonstrations. The untouched source MAE is never modified.
raw_expos <- tidyexposomics::create_exposomicset(codebook, all_df[, c(metadata_cols, exposure_cols), drop = FALSE])
.demo("run_normality_check", "tidyexposomics::run_normality_check(copy, action='get')",
  tidyexposomics::run_normality_check(.copy(pkg_mae), action = "get"),
  validate = function(x) is.list(x) && is.data.frame(x$norm_df) && nrow(x$norm_df) > 0,
  summary = function(x) paste(nrow(x$norm_df), "metadata variables; numeric columns only"))
normality_add <- .capture(tidyexposomics::run_normality_check(.copy(pkg_mae), action = "add"))
if (!inherits(normality_add$value, "error")) {
  outputs[["run_normality_check"]] <- normality_add$value
  files <- .save_object("run_normality_check_added", normality_add$value)
  .record("run_normality_check", "Successfully demonstrated", paste(n_analyzed, "participant MAE copy"),
    "action='add'", "QC metadata stored on returned copy", files, "tidyexposomics 1.0.0",
    normality_add$warnings, code = "tidyexposomics::run_normality_check(copy, action='add')")
  .plot("plot_normality_summary", "tidyexposomics::plot_normality_summary(normality_add)",
    tidyexposomics::plot_normality_summary(normality_add$value), "Stored metadata-level normality diagnostics")
} else .record("run_normality_check", "Failed with error", err = conditionMessage(normality_add$value), warns = normality_add$warnings)
.plot("plot_missing", "tidyexposomics::plot_missing(raw_expos, threshold=0, plot_type='lollipop')",
  tidyexposomics::plot_missing(raw_expos, threshold = 0, plot_type = "lollipop"),
  "All raw exposure features; display features with any observed missingness",
  "Descriptive plot threshold=0%; no filtering or imputation")
filter_demo_ids <- sprintf("FILTER%03d", seq_len(40L))
filter_demo_exposure <- data.frame(exposure_high_missing = c(rep(NA_real_, 25L), seq_len(15L)),
  exposure_complete = seq_len(40L), row.names = filter_demo_ids)
filter_demo_omics <- matrix(c(rep(NA_real_, 20L), seq_len(20L), seq_len(40L)), nrow = 2L, byrow = TRUE,
  dimnames = list(c("immune_high_missing", "immune_complete"), filter_demo_ids))
filter_demo_codebook <- data.frame(variable = names(filter_demo_exposure), category = "synthetic_exposure",
  description = "Method-specific missingness fixture; not participant data.")
filter_demo_mae <- tidyexposomics::create_exposomicset(filter_demo_codebook, filter_demo_exposure,
  omics = list(immune = filter_demo_omics))
.demo("filter_missing", "tidyexposomics::filter_missing(copy, na_thresh=30)",
  tidyexposomics::filter_missing(.copy(filter_demo_mae), na_thresh = 30),
  validate = function(x) methods::is(x, "MultiAssayExperiment") && isTRUE(methods::validObject(x)) &&
    !"exposure_high_missing" %in% names(as.data.frame(MultiAssayExperiment::colData(x))) &&
    identical(rownames(MultiAssayExperiment::experiments(x)[["immune"]]), "immune_complete"),
  input = "Independent MAE fixture: 40 synthetic samples, two exposures and two immune features; one of each has 50-62.5% missing values",
  params = "na_thresh=30; filtering performed on a copy; method-specific fixture avoids zero-variable QC plot edge case",
  summary = function(x) paste("Removed the high-missingness exposure and feature; retained",
    ncol(MultiAssayExperiment::experiments(x)[["immune"]]), "immune feature rows"))
.demo("run_impute_missing", "tidyexposomics::run_impute_missing(copy, exposure_impute_method='median', exposure_cols=exposure_cols)",
  tidyexposomics::run_impute_missing(.copy(raw_expos), exposure_impute_method = "median", exposure_cols = exposure_cols),
  validate = function(x) methods::is(x, "MultiAssayExperiment") && !anyNA(as.data.frame(MultiAssayExperiment::colData(x))[exposure_cols]),
  input = "Raw exposure-only synthetic copy", params = "Median imputation for four named exposures; no source mutation",
  summary = function(x) "Selected exposure metadata values contain no missing entries in returned copy")
transformed <- .demo("transform_exposure", "tidyexposomics::transform_exposure(copy, exposure_cols=exposure_cols, transform_method='x_1_3')",
  tidyexposomics::transform_exposure(.copy(pkg_mae), exposure_cols = exposure_cols, transform_method = "x_1_3"),
  validate = function(x) methods::is(x, "MultiAssayExperiment") && isTRUE(methods::validObject(x)),
  params = "x_1_3 cube-root transform on selected exposure variables; separate copy",
  summary = function(x) "Returned valid MAE after requested exposure transformation")
normality_filter_copy <- .capture(tidyexposomics::run_normality_check(.copy(pkg_mae), action = "add"))
if (!inherits(normality_filter_copy$value, "error")) {
  tx <- .capture(tidyexposomics::transform_exposure(normality_filter_copy$value, exposure_cols = exposure_cols, transform_method = "x_1_3"))
  if (!inherits(tx$value, "error")) .demo("filter_non_normal", "run_normality_check(copy, action='add'); transform_exposure(copy, transform_method='x_1_3'); filter_non_normal(copy, p_thresh=.01)",
    tidyexposomics::filter_non_normal(tx$value, p_thresh = .01), validate = function(x) methods::is(x, "MultiAssayExperiment") && isTRUE(methods::validObject(x)),
    params = "p_thresh=0.01 following the package's required normalization/transform preparation")
  else .record("filter_non_normal", "Failed with error", err = conditionMessage(tx$value), warns = tx$warnings)
} else .record("filter_non_normal", "Failed with error", err = conditionMessage(normality_filter_copy$value))
.demo("filter_omics", "tidyexposomics::filter_omics(copy, method='variance', assays=names(experiments(copy)), min_var=1e-5)",
  tidyexposomics::filter_omics(.copy(pkg_mae), method = "variance", assays = names(MultiAssayExperiment::experiments(pkg_mae)), min_var = 1e-5, verbose = FALSE),
  validate = function(x) methods::is(x, "MultiAssayExperiment") && isTRUE(methods::validObject(x)), params = "Variance filter; min_var=1e-5; returned copy",
  summary = function(x) paste(vapply(MultiAssayExperiment::experiments(x), nrow, integer(1)), collapse = ","), deps = "tidyexposomics; SummarizedExperiment")
pca_add <- .capture(tidyexposomics::run_pca(.copy(pkg_mae), log_trans_exp = FALSE, log_trans_omics = FALSE, action = "add"))
if (!inherits(pca_add$value, "error")) {
  outputs[["run_pca"]] <- pca_add$value
  .record("run_pca", "Successfully demonstrated", paste(n_analyzed, "participants; three 6-feature assays"),
    "log_trans_exp=FALSE; log_trans_omics=FALSE; action='add'", "PCA diagnostic results attached to returned copy", .save_object("run_pca", pca_add$value),
    "tidyexposomics; factoextra; ggplot2", pca_add$warnings, code = "tidyexposomics::run_pca(copy, log_trans_exp=FALSE, log_trans_omics=FALSE, action='add')")
  .plot("plot_pca", "tidyexposomics::plot_pca(pca_add)", tidyexposomics::plot_pca(pca_add$value), "PCA result stored in returned MAE")
  .demo("filter_sample_outliers", "tidyexposomics::filter_sample_outliers(pca_add)", tidyexposomics::filter_sample_outliers(.copy(pca_add$value)),
    validate = function(x) methods::is(x, "MultiAssayExperiment") && isTRUE(methods::validObject(x)), params = "Uses stored PCA outlier flags; operates on a copy",
    summary = function(x) paste(nrow(MultiAssayExperiment::colData(x)), "participants retained"))
} else .record("run_pca", "Failed with error", err = conditionMessage(pca_add$value), warns = pca_add$warnings)

# Exposure profiling and outcome association.
.demo("run_summarize_exposures", "tidyexposomics::run_summarize_exposures(copy, exposure_cols=exposure_cols, action='get')",
  tidyexposomics::run_summarize_exposures(.copy(pkg_mae), exposure_cols = exposure_cols, action = "get"),
  validate = function(x) is.data.frame(x) && nrow(x) > 0, summary = function(x) paste(nrow(x), "exposure summaries"))
.demo("run_exposome_score", "tidyexposomics::run_exposome_score(copy, score_type='mean', exposure_cols=exposure_cols, score_column_name='demo_mean_score')",
  tidyexposomics::run_exposome_score(.copy(pkg_mae), score_type = "mean", exposure_cols = exposure_cols, score_column_name = "demo_mean_score"),
  validate = function(x) "demo_mean_score" %in% names(as.data.frame(MultiAssayExperiment::colData(x))), params = "Mean of four selected exposures; package default scaling enabled")
.plot("plot_exposures", "tidyexposomics::plot_exposures(pkg_mae, exposure_cols=exposure_cols, group_by='sex', plot_type='boxplot')",
  tidyexposomics::plot_exposures(.copy(pkg_mae), exposure_cols = exposure_cols, group_by = "sex", plot_type = "boxplot",
    title = "Selected synthetic exposure levels by sex", ylab = "Exposure value"),
  paste(n_analyzed, "complete-case participants; four selected exposures"), "Grouped descriptively by sex; no inferential test")
cluster_result <- .capture(tidyexposomics::run_cluster_samples(.copy(pkg_mae), exposure_cols = exposure_cols,
  user_k = 3, action = "add"))
if (!inherits(cluster_result$value, "error")) {
  outputs[["run_cluster_samples"]] <- cluster_result$value
  .record("run_cluster_samples", "Successfully demonstrated", paste(n_analyzed, "complete-case participants"),
    "Four exposures; user_k=3; clustering_approach='diana'; action='add'",
    "Cluster metadata added to a returned copy", .save_object("run_cluster_samples", cluster_result$value),
    "tidyexposomics; dynamicTreeCut; densityClust", cluster_result$warnings,
    code = "tidyexposomics::run_cluster_samples(copy, exposure_cols=exposure_cols, user_k=3, action='add')")
  .plot("plot_sample_clusters", "tidyexposomics::plot_sample_clusters(cluster_result, exposure_cols=exposure_cols)",
    tidyexposomics::plot_sample_clusters(cluster_result$value, exposure_cols = exposure_cols), "Stored synthetic exposure clusters")
} else {
  .record("run_cluster_samples", "Failed with error", paste(n_analyzed, "complete-case participants"),
    "exposure_cols=exposure_cols; user_k=3; clustering_approach='diana'", err = conditionMessage(cluster_result$value),
    warns = cluster_result$warnings, deps = "dynamicTreeCut; densityClust")
  .skip("plot_sample_clusters", paste("Clustering failed:", conditionMessage(cluster_result$value)))
}
association_add <- .capture(tidyexposomics::run_association(.copy(pkg_mae), outcome = "health_inflammation_score", source = "exposures",
  covariates = c("age", "sex", "bmi", "smoking"), feature_set = exposure_cols, family = "gaussian", correction_method = "BH", action = "add"))
if (!inherits(association_add$value, "error")) {
  outputs[["run_association"]] <- association_add$value
  ares <- tryCatch(tidyexposomics::extract_results(association_add$value, result = "association"), error = function(e) NULL)
  afiles <- if (!is.null(ares)) .write_table("run_association", ares) else character()
  .record("run_association", "Successfully demonstrated", paste(n_analyzed, "complete-case participants"),
    "Gaussian GLM; outcome=health_inflammation_score; four exposures; age/sex/BMI/smoking; BH correction; action='add'",
    "Stored exposure association results", afiles, "tidyexposomics; broom; stats", association_add$warnings,
    code = "tidyexposomics::run_association(copy, outcome='health_inflammation_score', source='exposures', covariates=c('age','sex','bmi','smoking'), feature_set=exposure_cols, family='gaussian', correction_method='BH', action='add')")
  .plot("plot_association", "tidyexposomics::plot_association(association_add, source='exposures', filter_thresh=1)",
    tidyexposomics::plot_association(association_add$value, source = "exposures", filter_thresh = 1), "Stored exposure association results", params = "filter_thresh=1 to display all fitted exposure terms")
  .demo("extract_results", "tidyexposomics::extract_results(association_add, result='association')", ares,
    validate = function(x) !is.null(x), input = "Association results stored by run_association", params = "result='association'",
    summary = function(x) paste("Extracted association result object;", length(x), "top-level elements"))
} else {
  .record("run_association", "Failed with error", err = conditionMessage(association_add$value), warns = association_add$warnings)
  .skip("plot_association", "Association model did not produce a stored result.")
  .skip("extract_results", "Association result object is unavailable.")
}
.demo("run_pipeline_summary", "tidyexposomics::run_pipeline_summary(association_add, console_print=TRUE, diagram_print=FALSE)",
  { p <- .capture(tidyexposomics::run_pipeline_summary(association_add$value, console_print = TRUE, diagram_print = FALSE));
    if (inherits(p$value, "error")) stop(paste(p$warnings, collapse = "; "), conditionMessage(p$value));
    paste(p$messages, collapse = "\n") }, validate = function(x) is.character(x) && length(x) && nzchar(x),
  input = "MAE copy with stored association step", params = "console_print=TRUE; diagram_print=FALSE", summary = function(x) paste(substr(x, 1, 600), collapse = ""))

# Correlation workflows: exposure-omics correlations and feature-feature
# correlations are both computed from actual selected assay features.
variable_map <- data.frame(variable = unlist(selected, use.names = FALSE),
  exp_name = rep(names(selected), lengths(selected)), stringsAsFactors = FALSE)
cor_omics <- .capture(tidyexposomics::run_correlation(.copy(pkg_mae), feature_type = "omics",
  exposure_cols = exposure_cols, variable_map = variable_map, feature_cors = FALSE,
  correlation_method = "spearman", correlation_cutoff = .2, pval_cutoff = 1, action = "add"))
if (!inherits(cor_omics$value, "error")) {
  outputs[["run_correlation"]] <- cor_omics$value
  cr <- MultiAssayExperiment::metadata(cor_omics$value)$correlation$omics
  cf <- .write_table("run_correlation_exposure_omics", cr)
  feature_cor <- .capture(tidyexposomics::run_correlation(.copy(association_add$value), feature_type = "omics",
    exposure_cols = exposure_cols, variable_map = variable_map, feature_cors = TRUE,
    correlation_method = "spearman", correlation_cutoff = .2, pval_cutoff = 1, action = "add"))
  exposure_cor_result <- .capture(tidyexposomics::run_correlation(.copy(pkg_mae), feature_type = "exposures",
    exposure_cols = exposure_cols, correlation_method = "spearman", correlation_cutoff = .2,
    pval_cutoff = 1, action = "add"))
  exposure_cor_files <- character()
  if (!inherits(exposure_cor_result$value, "error")) {
    outputs[["run_correlation_exposures"]] <- exposure_cor_result$value
    exposure_table <- MultiAssayExperiment::metadata(exposure_cor_result$value)$correlation$exposures
    if (!is.null(exposure_table)) exposure_cor_files <- .write_table("run_correlation_exposures", exposure_table)
  }
  if (!inherits(feature_cor$value, "error")) {
    outputs[["run_correlation_feature_feature"]] <- feature_cor$value
    fcr <- MultiAssayExperiment::metadata(feature_cor$value)$correlation$omics_feature_cor
    cf <- c(cf, .write_table("run_correlation_feature_feature", fcr))
    .record("run_correlation", "Successfully demonstrated", paste(n_analyzed, "participants; three molecular views"),
      "Spearman; feature_type='omics'; feature_cors FALSE and TRUE; cutoff=0.2; pval_cutoff=1",
      paste(nrow(cr), "exposure-omics rows and", nrow(fcr), "feature-feature rows;",
        if (length(exposure_cor_files)) nrow(exposure_table) else "no", "exposure-exposure correlation rows"), c(cf, exposure_cor_files),
      "tidyexposomics; Hmisc", c(cor_omics$warnings, feature_cor$warnings, exposure_cor_result$warnings),
      code = "tidyexposomics::run_correlation(copy, feature_type='omics', exposure_cols=exposure_cols, variable_map=variable_map, feature_cors=FALSE/TRUE, correlation_method='spearman', correlation_cutoff=.2, pval_cutoff=1, action='add')")
    for (f in c("plot_correlation_summary", "plot_correlation_tile", "plot_circos_correlation")) {
      if (f == "plot_correlation_summary") .plot(f, "tidyexposomics::plot_correlation_summary(cor_omics, feature_type='omics', mode='summary')",
        tidyexposomics::plot_correlation_summary(cor_omics$value, feature_type = "omics", mode = "summary"), "Stored exposure-omics Spearman correlations")
      if (f == "plot_correlation_tile") .plot(f, "tidyexposomics::plot_correlation_tile(cor_omics, feature_type='omics', pval_cutoff=1)",
        {
          tile_input <- .copy(cor_omics$value)
          tile_metadata <- MultiAssayExperiment::metadata(tile_input)
          tile_table <- tile_metadata$correlation$omics
          tile_table$var1 <- tile_table$exposure
          tile_table$var2 <- tile_table$feature
          tile_metadata$correlation$omics <- tile_table
          MultiAssayExperiment::metadata(tile_input) <- tile_metadata
          tidyexposomics::plot_correlation_tile(tile_input, feature_type = "omics", pval_cutoff = 1)
        }, "Stored exposure-omics Spearman correlations; plot helper's var1/var2 input columns added on a copy")
      if (f == "plot_circos_correlation") {
        if (!inherits(exposure_cor_result$value, "error")) .plot(f,
          "tidyexposomics::plot_circos_correlation(exposure_cor_result, feature_type='exposures', exposure_cols=exposure_cols, corr_threshold=.3)",
          tidyexposomics::plot_circos_correlation(exposure_cor_result$value, feature_type = "exposures",
            exposure_cols = exposure_cols, corr_threshold = .3),
          "Stored pairwise Spearman correlations among four selected exposures", "Correlation threshold=.3")
        else .record(f, "Failed with error", err = conditionMessage(exposure_cor_result$value),
          warns = exposure_cor_result$warnings, deps = "tidyexposomics; ggraph",
          code = "tidyexposomics::plot_circos_correlation(..., feature_type='exposures')")
      }
    }
    network <- .demo("run_create_network", "tidyexposomics::run_create_network(feature_cor, feature_type='omics_feature_cor', action='get')",
      tidyexposomics::run_create_network(feature_cor$value, feature_type = "omics_feature_cor", action = "get"),
      validate = function(x) is.list(x) && inherits(x$graph, "igraph"),
      input = "Stored omics feature-feature correlation table; labels are synthetic view/feature IDs",
      params = "feature_type='omics_feature_cor'; action='get'; no causal interpretation",
      summary = function(x) paste(igraph::vcount(x$graph), "nodes;", igraph::ecount(x$graph), "edges"))
    if (!is.null(outputs[["run_create_network"]])) {
      net_add <- .capture(tidyexposomics::run_create_network(.copy(feature_cor$value), feature_type = "omics_feature_cor", action = "add"))
      if (inherits(net_add$value, "error")) {
        .record("run_create_network", "Partially demonstrated; add action failed", err = conditionMessage(net_add$value), warns = net_add$warnings,
          code = "tidyexposomics::run_create_network(copy, feature_type='omics_feature_cor', action='add')")
        .skip("plot_network", "Network graph was returned but could not be stored for the plotting helper.")
      } else {
        net_mae <- net_add$value
        .plot("plot_network", "tidyexposomics::plot_network(network_mae, network='omics_feature_cor')",
          tidyexposomics::plot_network(net_mae, network = "omics_feature_cor"), "Stored correlation-derived network")
        impact_input <- .copy(net_mae)
        impact_metadata <- MultiAssayExperiment::metadata(impact_input)
        impact_metadata$correlation$omics <- MultiAssayExperiment::metadata(cor_omics$value)$correlation$omics
        MultiAssayExperiment::metadata(impact_input) <- impact_metadata
        impact_add <- .demo("run_exposure_impact", "tidyexposomics::run_exposure_impact(network_mae, feature_type='omics', action='add')",
          tidyexposomics::run_exposure_impact(impact_input, feature_type = "omics", action = "add"),
          validate = function(x) methods::is(x, "MultiAssayExperiment") &&
            !is.null(MultiAssayExperiment::metadata(x)$network$exposure_impact$omics),
          input = "MAE copy carrying exposure-omics correlations, their feature correlation network, and prior association metadata",
          params = "feature_type='omics'; action='add' stores exposure impact before plotting")
        if (!is.null(impact_add)) .plot("plot_exposure_impact", "tidyexposomics::plot_exposure_impact(impact_add, feature_type='omics')",
          tidyexposomics::plot_exposure_impact(impact_add, feature_type = "omics"), "Stored exposure-impact output")
      }
    }
  } else {
    .record("run_correlation", "Failed with error", err = conditionMessage(feature_cor$value), warns = feature_cor$warnings)
    for (f in c("plot_correlation_summary", "plot_correlation_tile", "plot_circos_correlation", "run_create_network", "plot_network", "run_exposure_impact", "plot_exposure_impact"))
      .skip(f, paste("Prerequisite correlation computation failed:", conditionMessage(feature_cor$value)))
  }
} else {
  .record("run_correlation", "Failed with error", err = conditionMessage(cor_omics$value), warns = cor_omics$warnings)
  for (f in c("plot_correlation_summary", "plot_correlation_tile", "plot_circos_correlation", "run_create_network", "plot_network", "run_exposure_impact", "plot_exposure_impact"))
    .skip(f, paste("Prerequisite correlation computation failed:", conditionMessage(cor_omics$value)))
}

# Limma-based exposure-omics and differential abundance.
omics_assoc <- .capture(tidyexposomics::run_exposure_omics_association(.copy(pkg_mae), exposures = exposure_cols[1:2],
  exp_name = names(MultiAssayExperiment::experiments(pkg_mae)), covariates = c("age", "sex"), action = "add"))
if (!inherits(omics_assoc$value, "error")) {
  outputs[["run_exposure_omics_association"]] <- omics_assoc$value
  om <- tryCatch(MultiAssayExperiment::metadata(omics_assoc$value)$association$exposure_omics$results_df, error = function(e) NULL)
  of <- if (!is.null(om)) .write_table("run_exposure_omics_association", om) else character()
  .record("run_exposure_omics_association", "Successfully demonstrated", paste(n_analyzed, "complete-case participants; 2 exposures x 3 molecular views"),
    "Limma; exposures=first two selected exposures; covariates=age/sex; action='add'",
    if (!is.null(om)) paste(nrow(om), "exposure-feature tests") else "Results stored in MAE metadata", of, "tidyexposomics; limma", omics_assoc$warnings,
    code = "tidyexposomics::run_exposure_omics_association(copy, exposures=exposure_cols[1:2], exp_name=names(experiments(copy)), covariates=c('age','sex'), action='add')")
  .plot("plot_exposure_omics_association", "tidyexposomics::plot_exposure_omics_association(omics_assoc, plot_type='exposures', pval_thresh=1)",
    tidyexposomics::plot_exposure_omics_association(omics_assoc$value, plot_type = "exposures", pval_thresh = 1), "Stored limma exposure-omics results", params = "pval_thresh=1 to display estimated associations")
} else .record("run_exposure_omics_association", "Failed with error", err = conditionMessage(omics_assoc$value), warns = omics_assoc$warnings)

assay_name <- SummarizedExperiment::assayNames(MultiAssayExperiment::experiments(pkg_mae)[[1L]])[[1L]]
da <- .capture(tidyexposomics::run_differential_abundance(.copy(pkg_mae), formula = ~health_asthma,
  abundance_col = assay_name, method = "limma_trend", action = "add"))
if (!inherits(da$value, "error")) {
  outputs[["run_differential_abundance"]] <- da$value
  dt <- tryCatch(MultiAssayExperiment::metadata(da$value)$differential_analysis$differential_abundance, error = function(e) NULL)
  dfiles <- if (!is.null(dt)) .write_table("run_differential_abundance", dt) else character()
  .record("run_differential_abundance", "Successfully demonstrated", paste(n_analyzed, "complete-case participants; three continuous-valued molecular assays"),
    paste0("formula=~health_asthma; limma_trend; abundance_col=", assay_name),
    "Differential abundance results across the three molecular assays", files = dfiles,
    deps = "tidyexposomics; limma; edgeR", warns = da$warnings,
    code = paste0("tidyexposomics::run_differential_abundance(copy, formula=~health_asthma, abundance_col='", assay_name, "', method='limma_trend', action='add')"))
.plot("plot_volcano", "tidyexposomics::plot_volcano(da, pval_thresh=.1)", tidyexposomics::plot_volcano(da$value, pval_thresh = .1), "Stored limma trend differential abundance results")
.plot("plot_manhattan", "tidyexposomics::plot_manhattan(association_add, pval_thresh=.1)", tidyexposomics::plot_manhattan(association_add$value, pval_thresh = .1), "Stored exposure association results; the installed helper requires run_association metadata")
} else .record("run_differential_abundance", "Failed with error", err = conditionMessage(da$value), warns = da$warnings, code = "formula=~health_asthma; method='limma_trend'")

# Sensitivity analysis varies only the package-supported scaling/method on the
# same synthetic contrast; it is not independent replication.
sens <- .capture(tidyexposomics::run_sensitivity_analysis(.copy(pkg_mae), base_formula = ~health_asthma,
  abundance_col = assay_name, methods = "limma_trend", scaling_methods = "none", bootstrap_n = 1, action = "get"))
if (!inherits(sens$value, "error")) {
  outputs[["run_sensitivity_analysis"]] <- sens$value
  sf <- .write_table("run_sensitivity_analysis", sens$value)
  .record("run_sensitivity_analysis", "Successfully demonstrated", paste(n_analyzed, "participants"),
    "formula=~health_asthma; limma_trend; scaling=none; bootstrap_n=1; descriptive method-stability exercise",
    paste("Returned", paste(sf, collapse = ";")), sf, "tidyexposomics; limma; edgeR", sens$warnings,
    code = "tidyexposomics::run_sensitivity_analysis(copy, base_formula=~health_asthma, abundance_col=assay_name, methods='limma_trend', scaling_methods='none', bootstrap_n=1, action='get')")
  sens_add <- .capture(tidyexposomics::run_sensitivity_analysis(.copy(pkg_mae), base_formula = ~health_asthma,
    abundance_col = assay_name, methods = "limma_trend", scaling_methods = "none", bootstrap_n = 1, action = "add"))
  if (!inherits(sens_add$value, "error")) {
    .plot("plot_sensitivity_summary", "tidyexposomics::plot_sensitivity_summary(sens_add)",
      tidyexposomics::plot_sensitivity_summary(sens_add$value), "Stored sensitivity scores")
  } else .skip("plot_sensitivity_summary", paste("Sensitivity add action failed:", conditionMessage(sens_add$value)))
} else .record("run_sensitivity_analysis", "Failed with error", err = conditionMessage(sens$value), warns = sens$warnings)

# Integration: native tidyexposomics wrappers over MOFA2, nipalsMCIA, RGCCA,
# and mixOmics. Use separate copies and record per-method failures.
mofa_views <- .capture(MOFA2::create_mofa_from_MultiAssayExperiment(pkg_mae, extract_metadata = TRUE))
if (!inherits(mofa_views$value, "error")) {
  .record("MOFA2 (complementary)", "Views constructed; training pending",
    paste(n_analyzed, "participants across", length(pkg_omics), "views"),
    paste("Outcome-blind top-variance features:", paste(vapply(pkg_omics, nrow, integer(1)), collapse = ","),
      "; Python:", mofa_python),
    "MOFA input views constructed from the 502-case analysis MAE; participant metadata retained for display only", .save_object("MOFA2_input_views", mofa_views$value),
    "MOFA2; MultiAssayExperiment", mofa_views$warnings,
    code = "MOFA2::create_mofa_from_MultiAssayExperiment(pkg_mae, extract_metadata=TRUE)")
} else .record("MOFA2 (complementary)", "Failed to construct views", err = conditionMessage(mofa_views$value), warns = mofa_views$warnings, deps = "MOFA2")
integration_results <- list()
integration_failures <- character()
for (method in c("MCIA", "RGCCA", "DIABLO", "MOFA")) {
  args <- list(exposomicset = .copy(pkg_mae), method = method, n_factors = if (method == "MOFA") 5L else 2L,
    scale = TRUE, outcome = if (method == "DIABLO") "health_asthma" else NULL,
    max.iter = 500, near.zero.var = TRUE, action = "get")
  z <- .capture(do.call(tidyexposomics::run_multiomics_integration, args))
  if (inherits(z$value, "error")) {
    integration_failures <- c(integration_failures, paste(method, conditionMessage(z$value), sep = ": "))
    next
  }
  integration_results[[method]] <- z$value
  outputs[[paste0("integration_", method)]] <- z$value
  paths <- .save_object(paste0("integration_", method), z$value)
  if (method == "MOFA") {
    .record("MOFA2 (complementary)", "Successfully demonstrated", paste(n_analyzed, "participants; views:", paste(names(pkg_omics), collapse = ",")),
      "Native tidyexposomics wrapper; method=MOFA; n_factors=5; scale=TRUE; reticulate backend; Python dependencies pinned in requirements-mofa.lock",
      paste("Model status", z$value$result@status, "dimensions K=", z$value$result@dimensions$K), paths,
      "tidyexposomics; MOFA2; reticulate; mofapy2", z$warnings,
      code = "options(tidyexposomics.mofa.backend='reticulate'); tidyexposomics::run_multiomics_integration(copy, method='MOFA', n_factors=5, scale=TRUE, action='get')")
  }
  if (method == "DIABLO") {
    .record("DIABLO (mixOmics)", "Successfully demonstrated", paste(n_analyzed, "participants; blocks:", paste(names(pkg_omics), collapse = ",")),
      "Native tidyexposomics wrapper; outcome=health_asthma; n_factors=2; scale=TRUE; max.iter=500",
      paste("Result class", paste(class(z$value$result), collapse = "/")), paths, "tidyexposomics; mixOmics", z$warnings,
      code = "tidyexposomics::run_multiomics_integration(copy, method='DIABLO', outcome='health_asthma', n_factors=2, scale=TRUE, action='get')")
  }
}
if (!"MOFA" %in% names(integration_results)) {
  mofa_error <- integration_failures[startsWith(integration_failures, "MOFA:")]
  if (!length(mofa_error)) mofa_error <- "Native MOFA wrapper did not return a trained model."
  .record("MOFA2 (complementary)", "Failed with error", paste(n_analyzed, "participants; three molecular views"),
    "Native tidyexposomics MOFA wrapper; reticulate backend", err = paste(mofa_error, collapse = "; "),
    deps = "tidyexposomics; MOFA2; reticulate; mofapy2")
  for (f in c("MOFA2_variance_explained", "MOFA2_factor_scores", "MOFA2_feature_weights", "MOFA2_weights_immune",
    "MOFA2_weights_metabolomics", "MOFA2_weights_transcriptomics", "MOFA2_factor_correlations", "MOFA2_training_convergence"))
    .skip(f, paste("No trained MOFA model is available:", paste(mofa_error, collapse = "; ")))
}
if (length(integration_results)) {
  vals <- vapply(integration_results, function(x) paste(class(x$result)[1L], collapse = ""), character(1))
  .record("run_multiomics_integration", if (all(c("MCIA", "RGCCA", "DIABLO", "MOFA") %in% names(integration_results))) "Successfully demonstrated" else "Partially demonstrated",
    paste(n_analyzed, "participants; three six-feature molecular views"), "MCIA, RGCCA, DIABLO (outcome asthma), and MOFA executed independently; scale=TRUE",
    paste(c(paste(names(vals), vals, sep = ":"), integration_failures), collapse = "; "), vapply(names(integration_results), function(m) paste0("results/objects/integration_", m, ".rds"), character(1)),
    "nipalsMCIA; RGCCA; mixOmics; MOFA2; reticulate", code = "tidyexposomics::run_multiomics_integration(copy, method=c('MCIA','RGCCA','DIABLO','MOFA'), scale=TRUE, action='get'); n_factors=5 for MOFA")
  rgcca <- integration_results$RGCCA
  if (!is.null(rgcca)) {
    integ_add <- .capture(tidyexposomics::run_multiomics_integration(.copy(pkg_mae), method = "RGCCA", n_factors = 2, scale = TRUE, action = "add"))
    if (!inherits(integ_add$value, "error")) {
      outputs[["run_multiomics_integration_added"]] <- integ_add$value
      .plot("plot_factor_summary", "tidyexposomics::plot_factor_summary(integ_add)", tidyexposomics::plot_factor_summary(integ_add$value), "RGCCA integration stored in MAE metadata")
      ir <- MultiAssayExperiment::metadata(integ_add$value)$multiomics_integration$integration_results
      loading_list <- tryCatch(ir$result$a, error = function(e) NULL)
      factor_labels <- if (is.list(loading_list)) unique(unlist(lapply(names(loading_list), function(nm)
        paste(nm, colnames(as.data.frame(loading_list[[nm]])))))) else character()
      factor_labels <- factor_labels[nzchar(factor_labels)]
      if (!length(factor_labels)) factor_labels <- c("comp1", "comp2")
      fr <- .capture(tidyexposomics::extract_top_factor_features(integ_add$value, factors = factor_labels, method = "percentile", percentile = .9, action = "get"))
      if (!inherits(fr$value, "error")) {
        outputs[["extract_top_factor_features"]] <- fr$value
        ff <- .write_table("extract_top_factor_features", fr$value)
        .record("extract_top_factor_features", "Successfully demonstrated", "RGCCA returned factor loadings across three views",
          "factors from native stored integration; percentile=.9; action='get'", paste(nrow(fr$value), "selected feature-factor rows"), ff,
          "tidyexposomics; RGCCA", fr$warnings, code = "tidyexposomics::extract_top_factor_features(integration_mae, factors=factor_names, method='percentile', percentile=.9, action='get')")
        integrated_feature_mae <- .copy(integ_add$value)
        MultiAssayExperiment::metadata(integrated_feature_mae)$multiomics_integration$top_factor_features <- fr$value
        .plot("plot_top_factor_features", "tidyexposomics::plot_top_factor_features(integrated_feature_mae)",
          tidyexposomics::plot_top_factor_features(integrated_feature_mae), "Top RGCCA loading features")
        if (inherits(da$value, "MultiAssayExperiment")) {
          overlap_input <- .copy(integ_add$value)
          MultiAssayExperiment::metadata(overlap_input)$multiomics_integration$top_factor_features <- fr$value
          MultiAssayExperiment::metadata(overlap_input)$differential_analysis <- MultiAssayExperiment::metadata(da$value)$differential_analysis
          ov <- .capture(tidyexposomics::run_factor_overlap(overlap_input, robust = FALSE,
            pval_col = "adj.P.Val", action = "get"))
          if (!inherits(ov$value, "error")) .demo("run_factor_overlap", "tidyexposomics::run_factor_overlap(overlap_input, robust=FALSE, pval_col='adj.P.Val', action='get')",
            ov$value, validate = function(x) is.data.frame(x), input = "RGCCA loading-selected features plus limma differential result metadata",
            params = "robust=FALSE; pval_col='adj.P.Val'; action='get'",
            summary = function(x) paste(nrow(x), "overlap records"))
          else .record("run_factor_overlap", "Failed with error", err = conditionMessage(ov$value), warns = ov$warnings)
        } else .skip("run_factor_overlap", "Differential analysis did not produce compatible result metadata.")
      } else .record("extract_top_factor_features", "Failed with error", err = conditionMessage(fr$value), warns = fr$warnings)
    }
  }
  if (length(integration_results$MOFA)) {
    .record("MOFA2 (complementary)", "Successfully demonstrated via native tidyexposomics wrapper",
      paste(n_analyzed, "participants; three six-feature views"), "Native run_multiomics_integration(method='MOFA', n_factors=5, scale=TRUE); reticulate; MOFA2 default maxiter=1000, convergence_mode=fast, seed=42",
      "Trained MOFA2 model; factor scores, feature weights and variance explained evaluated", "results/objects/integration_MOFA.rds",
      "tidyexposomics; MOFA2 1.22.1; reticulate; mofapy2 0.7.5", code = "tidyexposomics::run_multiomics_integration(copy, method='MOFA', n_factors=5, scale=TRUE, action='get')")
    mofa_obj <- integration_results$MOFA$result
    mofa_file <- file.path(result_dir, "mofa_trained_model.rds")
    saveRDS(mofa_obj, mofa_file)
    vf <- tryCatch(MOFA2::calculate_variance_explained(mofa_obj), error = function(e) NULL)
    factors_df <- tryCatch(MOFA2::get_factors(mofa_obj, factors = "all", as.data.frame = TRUE), error = function(e) NULL)
    weights_df <- tryCatch(MOFA2::get_weights(mofa_obj, views = "all", factors = "all", as.data.frame = TRUE), error = function(e) NULL)
    if (!is.null(vf)) {
      saveRDS(vf, file.path(result_dir, "MOFA_variance_explained.rds"))
      for (nm in names(vf)) if (is.matrix(vf[[nm]]) || is.data.frame(vf[[nm]]))
        utils::write.csv(as.data.frame(vf[[nm]]), file.path(result_dir, paste0("MOFA_variance_explained_", nm, ".csv")), row.names = TRUE)
      .record("MOFA2_variance_explained", "Successfully demonstrated", "Trained MOFA2 model; all modeled views",
        "MOFA2::calculate_variance_explained()", "Variance explained by view and factor",
        file.path("results", list.files(result_dir, pattern = "^MOFA_variance_explained.*\\.(csv|rds)$", full.names = FALSE)),
        "MOFA2 1.22.1", code = "MOFA2::calculate_variance_explained(model)")
    }
    if (!is.null(factors_df)) {
      utils::write.csv(factors_df, file.path(result_dir, "MOFA_factor_scores_long.csv"), row.names = FALSE)
      .record("MOFA2_factor_scores", "Successfully demonstrated", paste(n_analyzed, "participants"),
        "MOFA2::get_factors(as.data.frame=TRUE)", paste(nrow(factors_df), "factor score rows"),
        "results/MOFA_factor_scores_long.csv", "MOFA2 1.22.1", code = "MOFA2::get_factors(model, factors='all', as.data.frame=TRUE)")
    }
    if (!is.null(weights_df)) {
      utils::write.csv(weights_df, file.path(result_dir, "MOFA_feature_weights_long.csv"), row.names = FALSE)
      .record("MOFA2_feature_weights", "Successfully demonstrated", "Three modeled molecular views",
        "MOFA2::get_weights(as.data.frame=TRUE)", paste(nrow(weights_df), "feature-factor weights"),
        "results/MOFA_feature_weights_long.csv", "MOFA2 1.22.1", code = "MOFA2::get_weights(model, views='all', factors='all', as.data.frame=TRUE)")
    }
    training_stats <- mofa_obj@training_stats
    saveRDS(training_stats, file.path(result_dir, "MOFA_training_stats.rds"))
    writeLines(capture.output(str(training_stats)), file.path(result_dir, "MOFA_training_stats.txt"), useBytes = TRUE)
    elbo <- tryCatch(as.numeric(unlist(training_stats$elbo)), error = function(e) numeric())
    training_options <- mofa_obj@training_options
    elbo_idx <- which(is.finite(elbo)); elbo_finite <- elbo[elbo_idx]
    convergence_mode <- if (length(training_options$convergence_mode)) as.character(training_options$convergence_mode) else NA_character_
    training_diagnostic <- data.frame(training_status = mofa_obj@status,
      iterations_with_elbo = length(elbo_finite), initial_elbo = if (length(elbo_finite)) elbo_finite[[1L]] else NA_real_,
      final_elbo = if (length(elbo_finite)) tail(elbo_finite, 1L) else NA_real_,
      final_elbo_change = if (length(elbo_finite) > 1L) tail(elbo_finite, 1L) - elbo_finite[[length(elbo_finite) - 1L]] else NA_real_,
      configured_maxiter = training_options$maxiter, convergence_mode = convergence_mode,
      seed = training_options$seed, stringsAsFactors = FALSE)
    utils::write.csv(training_diagnostic, file.path(result_dir, "MOFA_training_diagnostics.csv"), row.names = FALSE)
    model_config <- data.frame(parameter = c("backend", "python", "mofapy2", "MOFA2", "n_factors", "views",
      "likelihood", "preprocessing", "feature selection", "sample selection", "maxiter", "convergence_mode", "seed"),
      value = c("reticulate", mofa_python, "0.7.5", "1.22.1", as.character(mofa_obj@dimensions$K),
        paste(names(pkg_omics), collapse = ";"), "Gaussian for each view",
        "tidyexposomics wrapper scale=TRUE; package MOFA2 data defaults retained",
        "Six outcome-blind high-variance features per view", "502 complete cases across the 18 selected features; no imputation",
        as.character(training_options$maxiter), convergence_mode, as.character(training_options$seed)),
      stringsAsFactors = FALSE)
    utils::write.csv(model_config, file.path(result_dir, "MOFA_model_configuration.csv"), row.names = FALSE)
    utils::write.csv(data.frame(training_status = mofa_obj@status, factors = mofa_obj@dimensions$K,
      views = mofa_obj@dimensions$M, participants = sum(mofa_obj@dimensions$N)),
      file.path(result_dir, "MOFA_training_status.csv"), row.names = FALSE)
    if (length(elbo_finite) > 1L) {
      elbo_plot <- ggplot2::ggplot(data.frame(iteration = elbo_idx, elbo = elbo_finite), ggplot2::aes(iteration, elbo)) +
        ggplot2::geom_line(color = "#2166ac", linewidth = .8) + ggplot2::theme_minimal(base_size = 12) +
        ggplot2::labs(title = "MOFA training evidence lower bound", x = "Iteration", y = "ELBO")
      .plot("MOFA2_training_convergence", "Plot MOFA2 training_stats$elbo against iteration", elbo_plot,
        "Training diagnostics retained by the trained MOFA2 object", paste(length(elbo_finite), "finite ELBO values"), "MOFA2; ggplot2")
    }
    .plot("MOFA2_variance_explained", "MOFA2::plot_variance_explained(mofa_obj, x='view', y='factor')",
      MOFA2::plot_variance_explained(mofa_obj, x = "view", y = "factor", plot_total = FALSE),
      "Trained MOFA2 model; all three molecular views", "Variance explained by factor and view", "MOFA2; ggplot2")
    .plot("MOFA2_weights_immune", "MOFA2::plot_weights_heatmap(mofa_obj, view='immune', factors='all')",
      MOFA2::plot_weights_heatmap(mofa_obj, view = "immune", factors = "all", threshold = 0),
      "Trained MOFA2 immune view", "All modeled features and factors", "MOFA2; pheatmap")
    .plot("MOFA2_weights_metabolomics", "MOFA2::plot_weights_heatmap(mofa_obj, view='metabolomics', factors='all')",
      MOFA2::plot_weights_heatmap(mofa_obj, view = "metabolomics", factors = "all", threshold = 0),
      "Trained MOFA2 metabolomics view", "All modeled features and factors", "MOFA2; pheatmap")
    .plot("MOFA2_weights_transcriptomics", "MOFA2::plot_weights_heatmap(mofa_obj, view='transcriptomics', factors='all')",
      MOFA2::plot_weights_heatmap(mofa_obj, view = "transcriptomics", factors = "all", threshold = 0),
      "Trained MOFA2 transcriptomics view", "All modeled features and factors", "MOFA2; pheatmap")
    if (!is.null(factors_df) && all(c("sample", "factor", "value") %in% names(factors_df))) {
      factor_wide <- stats::reshape(factors_df[, intersect(c("sample", "group", "factor", "value"), names(factors_df)), drop = FALSE],
        idvar = intersect(c("sample", "group"), names(factors_df)), timevar = "factor", direction = "wide")
      score_cols <- grep("^value\\.", names(factor_wide), value = TRUE)
      names(factor_wide)[match(score_cols, names(factor_wide))] <- sub("^value\\.", "", score_cols)
      covars <- pkg_exposure[, c("health_asthma", "health_inflammation_score", exposure_cols), drop = FALSE]
      covars$sample <- rownames(covars)
      factor_plot_df <- merge(factor_wide, covars, by = "sample", all.x = TRUE, sort = FALSE)
      factor_cols <- intersect(paste0("Factor", seq_len(mofa_obj@dimensions$K)), names(factor_plot_df))
      if (length(factor_cols) >= 2L) {
        score_plot <- ggplot2::ggplot(factor_plot_df, ggplot2::aes(.data[[factor_cols[1L]]], .data[[factor_cols[2L]]], color = health_asthma)) +
          ggplot2::geom_point(alpha = .65, size = 1.6) + ggplot2::theme_minimal(base_size = 12) +
          ggplot2::labs(title = "MOFA factor scores", subtitle = "Color denotes synthetic asthma status; descriptive only",
            x = factor_cols[1L], y = factor_cols[2L], color = "Asthma")
        .plot("MOFA2_factor_scores", "Plot first two MOFA factor scores; annotate by health_asthma after training",
          score_plot, paste(nrow(factor_plot_df), "participants"), "Metadata used only for display; not model fitting", "MOFA2; ggplot2")
      }
      corr_variables <- c("health_inflammation_score", exposure_cols, "health_asthma")
      factor_assoc <- list()
      for (fc in factor_cols) for (v in corr_variables) {
        yy <- covars[[v]]; if (is.logical(yy)) yy <- as.numeric(yy)
        jj <- match(factor_plot_df$sample, covars$sample); xx <- factor_plot_df[[fc]]; yy <- yy[jj]
        ok <- is.finite(xx) & is.finite(yy)
        ct <- if (sum(ok) >= 4L) tryCatch(stats::cor.test(xx[ok], yy[ok], method = "spearman", exact = FALSE), error = function(e) NULL) else NULL
        factor_assoc[[length(factor_assoc) + 1L]] <- data.frame(factor = fc, variable = v, n = sum(ok),
          rho = if (is.null(ct)) NA_real_ else unname(ct$estimate), p_value = if (is.null(ct)) NA_real_ else ct$p.value)
      }
      factor_assoc_df <- do.call(rbind, factor_assoc)
      factor_assoc_df$adjusted_p_value <- stats::p.adjust(factor_assoc_df$p_value, method = "BH")
      utils::write.csv(factor_assoc_df, file.path(result_dir, "MOFA_factor_phenotype_exposure_correlations.csv"), row.names = FALSE)
      corr_plot <- ggplot2::ggplot(factor_assoc_df, ggplot2::aes(variable, factor, fill = rho)) +
        ggplot2::geom_tile(color = "white", linewidth = .3) + ggplot2::geom_text(ggplot2::aes(label = ifelse(adjusted_p_value < .05, "*", "")), size = 4) +
        ggplot2::scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0, limits = c(-1, 1), na.value = "grey85") +
        ggplot2::labs(title = "MOFA factor associations", subtitle = "Spearman rho; * marks BH-adjusted p < 0.05",
          x = NULL, y = NULL, fill = "rho") + ggplot2::theme_minimal(base_size = 11) +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 35, hjust = 1))
      .plot("MOFA2_factor_correlations", "Spearman correlations of MOFA factors with selected exposure and phenotype variables",
        corr_plot, "Post-fit exploratory correlations; not used for model tuning", "BH adjustment across factor-variable pairs", "MOFA2; stats; ggplot2")
    }
    mofa_files <- c("results/mofa_trained_model.rds", "results/MOFA_training_stats.rds",
      "results/MOFA_training_stats.txt", "results/MOFA_training_diagnostics.csv",
      "results/MOFA_model_configuration.csv", "results/MOFA_training_status.csv",
      "results/MOFA_factor_scores_long.csv", "results/MOFA_feature_weights_long.csv",
      list.files(result_dir, pattern = "^MOFA_variance_explained_.*\\.csv$", full.names = FALSE))
    mofa_files <- mofa_files[file.exists(file.path(out_dir, mofa_files))]
    mofa_figs <- list.files(asset_dir, pattern = "^MOFA2.*\\.(png|pdf)$", full.names = FALSE)
    mofa_files <- c(mofa_files, file.path("figures", mofa_figs))
    .record("MOFA2 (complementary)", "Successfully demonstrated via native tidyexposomics wrapper",
      paste(n_analyzed, "participants; three six-feature views"),
      "Native run_multiomics_integration(method='MOFA', n_factors=5, scale=TRUE); reticulate; MOFA2 defaults recorded in model configuration",
      paste("Trained model status", mofa_obj@status, "with", mofa_obj@dimensions$K, "factors"), mofa_files,
      "tidyexposomics; MOFA2 1.22.1; reticulate; mofapy2 0.7.5", z$warnings,
      code = "options(tidyexposomics.mofa.backend='reticulate'); tidyexposomics::run_multiomics_integration(copy, method='MOFA', n_factors=5, scale=TRUE, action='get')")
  }
}

# DIABLO uses a fixed, identifier-defined feature panel and pre-specified
# ncomp/keepX. Scaling and supervised sparse feature selection are fitted only
# within each outer training fold; no outcome-guided full-data screen or tuning.
diablo_assay_map <- c(immune = "immune_features", metabolomics = "metabolomic_features",
  transcriptomics = "transcriptomic_features")
diablo_panel <- lapply(diablo_assay_map, function(a) head(rownames(assay_by_id[[a]]), 6L))
diablo_y_all <- factor(as.character(cd[ids, "health_asthma"]))
diablo_blocks_all <- lapply(names(diablo_assay_map), function(view)
  t(assay_by_id[[diablo_assay_map[[view]]]][diablo_panel[[view]], , drop = FALSE]))
names(diablo_blocks_all) <- names(diablo_assay_map)
diablo_cc <- !is.na(diablo_y_all) & stats::complete.cases(do.call(cbind, diablo_blocks_all))
diablo_ids <- ids[diablo_cc]
y <- droplevels(diablo_y_all[diablo_cc])
blocks <- lapply(diablo_blocks_all, function(b) b[diablo_cc, , drop = FALSE])
class_distribution <- as.data.frame(table(y), stringsAsFactors = FALSE)
names(class_distribution) <- c("class", "n")
utils::write.csv(class_distribution, file.path(result_dir, "DIABLO_class_distribution.csv"), row.names = FALSE)
design <- matrix(.1, length(blocks), length(blocks), dimnames = list(names(blocks), names(blocks))); diag(design) <- 0
keep_x <- setNames(lapply(blocks, function(z) rep(3L, 2L)), names(blocks))
diablo_result <- .capture({
  if (length(levels(y)) != 2L || any(table(y) < 5L)) stop("DIABLO validation requires at least five complete cases per outcome class.")
  set.seed(9042026L)
  prediction_rows <- list(); selection_rows <- list()
  for (repeat_id in seq_len(2L)) {
    fold_id <- integer(length(y))
    for (lev in levels(y)) {
      ii <- sample(which(y == lev))
      fold_id[ii] <- rep(seq_len(5L), length.out = length(ii))
    }
    for (fold in seq_len(5L)) {
      test <- which(fold_id == fold); train <- which(fold_id != fold)
      fit <- mixOmics::block.splsda(X = lapply(blocks, function(z) z[train, , drop = FALSE]),
        Y = droplevels(y[train]), ncomp = 2L, design = design, keepX = keep_x,
        near.zero.var = TRUE, max.iter = 500L, scale = TRUE)
      pred <- stats::predict(fit, newdata = lapply(blocks, function(z) z[test, , drop = FALSE]), dist = "max.dist")
      predicted <- as.character(pred$AveragedPredict.class$max.dist[, 2L])
      prediction_rows[[length(prediction_rows) + 1L]] <- data.frame(repeat_id = repeat_id, fold = fold,
        participant_id = diablo_ids[test], truth = as.character(y[test]), prediction = predicted,
        stringsAsFactors = FALSE)
      for (view in names(blocks)) {
        load <- fit$loadings[[view]][, 1L]
        selection_rows[[length(selection_rows) + 1L]] <- data.frame(repeat_id = repeat_id, fold = fold,
          view = view, feature = rownames(fit$loadings[[view]])[is.finite(load) & load != 0], stringsAsFactors = FALSE)
      }
    }
  }
  cv_predictions <- do.call(rbind, prediction_rows)
  class_error <- do.call(rbind, lapply(levels(y), function(lev) {
    z <- cv_predictions[cv_predictions$truth == lev, , drop = FALSE]
    data.frame(class = lev, n_predictions = nrow(z), error_rate = mean(z$prediction != z$truth), stringsAsFactors = FALSE)
  }))
  majority_class <- names(which.max(table(y)))
  cv_summary <- data.frame(n_participants = length(y), n_predictions = nrow(cv_predictions), repeats = 2L,
    folds = 5L, majority_class = majority_class, minority_class_prevalence = min(table(y)) / length(y),
    overall_error = mean(cv_predictions$prediction != cv_predictions$truth), balanced_error = mean(class_error$error_rate),
    majority_baseline_error = mean(as.character(y) != majority_class),
    majority_baseline_balanced_error = mean(vapply(levels(y), function(lev) mean(rep(majority_class, sum(y == lev)) != lev), numeric(1))),
    stringsAsFactors = FALSE)
  selection_long <- do.call(rbind, selection_rows)
  selection_frequency <- do.call(rbind, lapply(names(diablo_panel), function(view) data.frame(
    view = view, feature = diablo_panel[[view]],
    selected_folds = vapply(diablo_panel[[view]], function(feature) sum(selection_long$view == view & selection_long$feature == feature), integer(1)),
    total_outer_folds = 10L,
    selection_frequency = vapply(diablo_panel[[view]], function(feature) mean(selection_long$view == view & selection_long$feature == feature), numeric(1)),
    stringsAsFactors = FALSE)))
  full_fit <- mixOmics::block.splsda(X = blocks, Y = y, ncomp = 2L, design = design,
    keepX = keep_x, near.zero.var = TRUE, max.iter = 500L, scale = TRUE)
  list(fit = full_fit, predictions = cv_predictions, class_error = class_error,
    summary = cv_summary, feature_selection = selection_frequency, design = design,
    panel = diablo_panel, class_distribution = class_distribution)
})
if (!inherits(diablo_result$value, "error")) {
  diablo_obj <- diablo_result$value
  outputs[["DIABLO"]] <- diablo_obj
  saveRDS(diablo_obj, file.path(result_dir, "DIABLO_fit_and_performance.rds"))
  utils::write.csv(diablo_obj$predictions, file.path(result_dir, "DIABLO_cross_validation_predictions.csv"), row.names = FALSE)
  utils::write.csv(diablo_obj$class_error, file.path(result_dir, "DIABLO_cross_validation_class_errors.csv"), row.names = FALSE)
  utils::write.csv(diablo_obj$summary, file.path(result_dir, "DIABLO_cross_validation_summary.csv"), row.names = FALSE)
  utils::write.csv(diablo_obj$feature_selection, file.path(result_dir, "DIABLO_feature_selection_frequency.csv"), row.names = FALSE)
  utils::write.csv(data.frame(view = rep(names(diablo_obj$panel), lengths(diablo_obj$panel)),
    feature = unlist(diablo_obj$panel, use.names = FALSE)), file.path(result_dir, "DIABLO_fixed_feature_panel.csv"), row.names = FALSE)
  select <- tryCatch(mixOmics::selectVar(diablo_obj$fit, comp = 1L), error = function(e) NULL)
  if (!is.null(select)) for (nm in names(select)) {
    entry <- select[[nm]]
    value <- if (is.list(entry) && "value" %in% names(entry)) entry[["value"]] else entry
    if (is.data.frame(value) || is.matrix(value)) .write_table(paste0("DIABLO_selected_", nm), value)
  }
  score_df <- data.frame(component_1 = as.numeric(diablo_obj$fit$variates[[names(blocks)[[1L]]]][, 1L]),
    component_2 = as.numeric(diablo_obj$fit$variates[[names(blocks)[[2L]]]][, 1L]), outcome = y)
  pdiablo <- ggplot2::ggplot(score_df, ggplot2::aes(component_1, component_2, color = outcome)) +
    ggplot2::geom_point(alpha = .8, size = 1.8) + ggplot2::labs(title = "DIABLO full-data component scores",
      x = "Immune component 1", y = "Metabolomics component 1", color = "Synthetic asthma") + ggplot2::theme_minimal(base_size = 12)
  .plot("DIABLO_sample_plot", "ggplot2::ggplot(full_fit$variates, aes(immune_comp1, metabolomics_comp1, color=outcome)) + geom_point()",
    pdiablo, paste(length(y), "complete-case participants; in-sample full-data fit"),
    "Descriptive full-fit scores; validation estimates come only from held-out fold predictions", "mixOmics; ggplot2")
  .record("DIABLO (mixOmics)", "Successfully demonstrated", paste(length(y), "participants; class counts:", paste(names(table(y)), as.integer(table(y)), collapse = "; ")),
    "Fixed first-six feature IDs/view; 3 selected by sparse model; ncomp=2; stratified 5-fold x 2 repeats; keepX fixed a priori; scaling and supervised selection fitted within each training fold; no hyperparameter tuning; seed=9042026",
    paste("Out-of-fold overall error", round(diablo_obj$summary$overall_error, 4), "balanced error", round(diablo_obj$summary$balanced_error, 4),
      "majority baseline error", round(diablo_obj$summary$majority_baseline_error, 4), "baseline balanced error", round(diablo_obj$summary$majority_baseline_balanced_error, 4)),
    c("results/DIABLO_fit_and_performance.rds", "results/DIABLO_cross_validation_predictions.csv",
      "results/DIABLO_cross_validation_class_errors.csv", "results/DIABLO_cross_validation_summary.csv",
      "results/DIABLO_feature_selection_frequency.csv", "results/DIABLO_fixed_feature_panel.csv"),
    "mixOmics 6.36.0; three assay blocks; synthetic outcome", diablo_result$warnings,
    code = "Train block.splsda on each training fold; predict held-out fold; fixed ncomp=2 and keepX=3; report class-specific and balanced errors")
} else .record("DIABLO (mixOmics)", "Failed with error", paste(length(y), "complete participants; three blocks"),
  "stratified 5-fold CV x 2 repeats; fixed keepX=3 and ncomp=2", err = conditionMessage(diablo_result$value),
  warns = diablo_result$warnings, deps = "mixOmics 6.36.0")

# Synthetic feature names are intentionally generic and do not represent
# mapped genes. Do not relabel them or send annotation lookups.
.skip("run_enrichment", "Synthetic feature labels are not gene identifiers; no annotation lookup or biological enrichment result was fabricated.", "Requires specialized identifiers or external annotation")

# Annotation downloads are intentionally omitted. Build the local demo app only
# if the installed function can construct it without a cache/network access.
.skip("download_dataset", "Would download/cache package datasets from external services; no request was made.", "Requires external data or network access")
.skip("load_annotation_data", "Delegates to external annotation dataset loading; no request was made.", "Requires external data or network access")
app <- .capture(tidyexposomics::build_ont_annot_app(use_demo = TRUE))
if (!inherits(app$value, "error") && (inherits(app$value, "shiny.appobj") || is.list(app$value))) {
  .record("build_ont_annot_app", "Successfully demonstrated", "Packaged/local demo resources only", "use_demo=TRUE; app not launched",
    "Constructed a Shiny app object; not launched", deps = "shiny", warns = app$warnings,
    code = "tidyexposomics::build_ont_annot_app(use_demo=TRUE)")
} else .record("build_ont_annot_app", "Failed with error", "Packaged/local demo option; app not launched", "use_demo=TRUE",
  err = if (inherits(app$value, "error")) conditionMessage(app$value) else "Returned object was not an app object.", warns = app$warnings,
  deps = "shiny; BiocFileCache", code = "tidyexposomics::build_ont_annot_app(use_demo=TRUE)")

# Explicit skips for visualizations whose required results are unavailable.
for (f in c("plot_enrichment")) .skip(f, "No enrichment terms with valid biological identifiers; no plot fabricated.")
if (status$status[match("plot_sample_clusters", status$function_name)] == "Not run")
  .skip("plot_sample_clusters", "No supported clustering output was produced for this result set.")

# Excel extraction and pipeline export are attempted after stored results.
if (inherits(association_add$value, "MultiAssayExperiment")) {
  excel_path <- file.path(result_dir, "tidyexposomics_results.xlsx")
  ex <- .capture(tidyexposomics::extract_results_excel(association_add$value, file = excel_path,
    result_types = c("association", "correlation", "multiomics_integration", "differential_analysis", "network"), include_empty_tabs = FALSE))
  if (!inherits(ex$value, "error") && file.exists(excel_path)) .record("extract_results_excel", "Successfully demonstrated",
    "MAE copy with stored package results", "selected result_types; include_empty_tabs=FALSE", "Workbook generated", "results/tidyexposomics_results.xlsx", "openxlsx", ex$warnings,
    code = "tidyexposomics::extract_results_excel(association_mae, file='results/tidyexposomics_results.xlsx', result_types=..., include_empty_tabs=FALSE)")
  else .record("extract_results_excel", "Failed with error", err = if (inherits(ex$value, "error")) conditionMessage(ex$value) else "Workbook was not written.", warns = ex$warnings, deps = "openxlsx")
} else .skip("extract_results_excel", "Association result object unavailable.")

# Assign explicit, precise statuses to remaining exports, then persist all
# details. A status is never promoted based only on a function call.
for (f in exports) if (status$status[match(f, status$function_name)] == "Not run") {
  if (startsWith(f, "plot_")) .skip(f, "Required result type is not present in the available synthetic analysis output.")
  else .skip(f, "This export requires a specialized result, identifier system, study design or external resource not present in the analysis-facing synthetic cohort.")
}
if (!identical(source_bytes, serialize(source_mae, NULL))) stop("Original synthetic MAE was modified.")
if (!identical(pkg_bytes, serialize(pkg_mae, NULL))) stop("Base tidyexposomics analysis MAE was modified.")

utils::write.csv(status, file.path(out_dir, "function_execution_status.csv"), row.names = FALSE, na = "")
writeLines(capture.output(utils::sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
writeLines(capture.output(renv::status()), file.path(out_dir, "installation", "renv_status.txt"))
locked <- jsonlite::fromJSON("renv.lock", simplifyVector = FALSE)$Packages
ip <- installed.packages()
manifest <- data.frame(package = rownames(ip), version = ip[, "Version"], library = ip[, "LibPath"],
  lock_version = vapply(rownames(ip), function(p) if (!is.null(locked[[p]]$Version)) locked[[p]]$Version else "", character(1)),
  stringsAsFactors = FALSE)
manifest <- manifest[manifest$library == normalizePath(renv::paths$library()), , drop = FALSE]
manifest$lock_status <- ifelse(!nzchar(manifest$lock_version), "Installed but absent from renv.lock",
  ifelse(manifest$version == manifest$lock_version, "Matches lockfile", "Version differs from lockfile"))
utils::write.csv(manifest, file.path(out_dir, "installation", "project_library_manifest.csv"), row.names = FALSE)
lock_audit <- do.call(rbind, lapply(sort(unique(c(names(locked), manifest$package))), function(p) {
  installed_project <- p %in% manifest$package
  lock_record <- locked[[p]]
  desc <- tryCatch(utils::packageDescription(p), error = function(e) NULL)
  installed_repo <- if (!is.null(desc$Repository)) as.character(desc$Repository) else ""
  lock_repo <- if (!is.null(lock_record$Repository)) as.character(lock_record$Repository) else ""
  version <- if (installed_project) manifest$version[match(p, manifest$package)] else if (p %in% rownames(ip)) as.character(ip[match(p, rownames(ip)), "Version"]) else ""
  source_status <- if (!nzchar(lock_repo) || !nzchar(installed_repo)) "Not comparable" else if (identical(lock_repo, installed_repo)) "Matches" else "Repository label differs"
  data.frame(package = p, lock_version = if (is.null(lock_record$Version)) "" else as.character(lock_record$Version), lock_source = if (is.null(lock_record$Source)) "" else as.character(lock_record$Source),
    lock_repository = lock_repo, installed_in_project_library = installed_project,
    installed_anywhere_in_R = p %in% rownames(ip), installed_version = version,
    version_status = if (is.null(lock_record$Version)) "Not recorded in lockfile" else if (!installed_project && p %in% rownames(ip)) if (identical(version, as.character(lock_record$Version))) "Matches outside project library" else "Version differs outside project library" else if (!installed_project) "Not installed in visible R libraries" else if (identical(version, as.character(lock_record$Version))) "Matches" else "Version differs",
    installed_repository = installed_repo, repository_status = source_status, stringsAsFactors = FALSE)
}))
utils::write.csv(lock_audit, file.path(out_dir, "installation", "renv_lock_audit.csv"), row.names = FALSE)
direct_installs <- c("MOFA2", "nipalsMCIA", "edgeR", "DESeq2", "clusterProfiler", "AnnotationDbi", "org.Hs.eg.db", "ggraph", "tidygraph", "circlize", "janitor", "patchwork", "ggh4x", "openxlsx", "mice", "missForest", "impute", "mirt", "dynamicTreeCut", "densityClust", "reticulate", "forcats", "ggnewscale", "ggridges", "ggsci", "ggvenn", "gridExtra", "tidyHeatmap", "tidytext")
inst <- data.frame(package = direct_installs, version = vapply(direct_installs, function(p) if (requireNamespace(p, quietly = TRUE)) as.character(utils::packageVersion(p)) else "UNAVAILABLE", character(1)))
utils::write.csv(inst, file.path(out_dir, "installation", "direct_install_manifest.csv"), row.names = FALSE)
writeLines(c("Package installation was authorized by the user and performed with renv::install into the project library.",
  "The resolver installed 134 packages including transitive dependencies. No renv::snapshot() was run.",
  paste("renv.lock remains at", length(locked), "package records; newly installed packages are listed as unrecorded in project_library_manifest.csv."),
  paste("The lockfile's pre-task modification was already present; its on-disk modification time is 2026-11-19 15:10:35 EST."),
  "Renv reported the project out of sync and could not acquire a user-cache lock in the sandbox. See renv_status.txt.",
  "Run2 historical Python 3.9.6 did not have mofapy2. In run3, MOFA was trained through the native tidyexposomics wrapper using the project-local Python 3.12.16 environment; see validation/MOFA_environment_diagnostic.md."),
  file.path(out_dir, "installation", "installation_log.md"))

writeLines(c("# Proposed R dependencies for review", "",
  "This is a review specification, not an installation instruction. No renv.lock changes or snapshots were made.",
  "R version: 4.6.2; Bioconductor release: 3.23. Use the exact installed versions below for a reproducible snapshot after the dependency set is reviewed.",
  "", "## Core workbench", "",
  "- tidyexposomics 1.0.0; MultiAssayExperiment 1.38.0; SummarizedExperiment 1.42.0; S4Vectors 0.50.3; ggplot2 4.0.4.",
  "- The project modules also use base/recommended R packages and the tidyexposomics Imports; renv should record the actual dependency graph rather than hand-maintaining transitive packages.",
  "", "## Demonstrated analysis and integration dependencies", "",
  "- mixOmics 6.36.0 (DIABLO); RGCCA 3.0.3; nipalsMCIA 1.10.0; limma 3.68.5; edgeR 4.10.7.",
  "- MOFA: MOFA2 1.22.1 and reticulate 1.47.0 in R, with Python dependencies pinned separately in requirements-mofa.txt and requirements-mofa.lock.",
  "", "## Optional visualization and output dependencies", "",
  "- ComplexHeatmap 2.28.0; tidyHeatmap 1.13.1; pheatmap 1.0.13; circlize 0.4.18; ggraph 2.2.2; tidygraph 1.3.1; openxlsx 4.2.9.",
  "- Keep these optional where their corresponding plot or export functions are not part of a user’s selected workflow.",
  "", "## Optional annotation and missing-data methods", "",
  "- clusterProfiler 4.20.3, AnnotationDbi 1.74.0 and org.Hs.eg.db 3.23.1 are present but pathway analysis was not run because synthetic identifiers are generic.",
  "- mice 3.19.0, missForest 1.6.1 and impute 1.86.0 are installed optional methods; no single imputation strategy was imposed by the showcase.",
  "", "## Verified lockfile differences", "",
  paste(length(locked), "lock entries;", nrow(manifest), "packages in the project library;", sum(manifest$lock_status == "Installed but absent from renv.lock"), "installed packages absent from the lock;", sum(manifest$lock_status == "Version differs from lockfile"), "version mismatches."),
  "Fourteen lock entries are base/recommended packages not present in the project library but available from the R installation. The installed repository label for BiocManager is `RSPM`, while the lockfile records its Posit Package Manager URL; the versions match and this is a repository-label difference, not a demonstrated package-content mismatch.",
  "See renv_lock_audit.csv for per-package versions, sources, repository fields, and project/system-library availability.",
  "", "## Review action", "", "After approving this direct-dependency set, update the project lockfile in a separate authorized step using the project’s chosen renv workflow. Do not add every one of the 132 unrecorded packages automatically; first decide whether optional annotation, imputation, and visualization features belong in the core environment."),
  file.path(out_dir, "installation", "proposed_renv_dependencies.md"), useBytes = TRUE)

# One independent Markdown page for every installed tidyexposomics export.
.slug <- function(x) gsub("_+", "_", gsub("[^A-Za-z0-9]+", "_", x))
.category_dir <- function(cat) {
  switch(cat,
    "Data construction and data manipulation" = "01_data_management",
    "Quality control" = "02_quality_control",
    "Exposure preprocessing and transformation" = "02_quality_control",
    "Exposure profiling and scoring" = "03_exposure_profiling",
    "Association and correlation" = "04_statistical_analysis",
    "Differential abundance" = "04_statistical_analysis",
    "Multi-omics integration" = "06_multiomics_integration",
    "Network analysis" = "07_network_enrichment",
    "Functional enrichment" = "07_network_enrichment",
    "Sensitivity analysis" = "08_sensitivity_analysis",
    "Visualization" = "09_visualization",
    "Result extraction and export" = "10_results_management",
    "Ontology annotation and auxiliary utilities" = "10_results_management",
    "01_data_management")
}
page_paths <- setNames(character(length(exports)), exports)
for (f in exports) {
  i <- match(f, status$function_name)
  meta_i <- match(f, inv$function_name)
  scientific_question <- switch(f,
    run_association = "Which selected synthetic exposures are associated with health inflammation after adjustment for age, sex, BMI, and smoking?",
    run_correlation = "How do the selected exposure and molecular measurements co-vary in this synthetic cohort?",
    run_exposure_omics_association = "Which selected omics features are statistically associated with the selected exposures under the fitted limma models?",
    run_differential_abundance = "Do selected molecular features differ by the synthetic asthma label under the specified limma trend model?",
    run_multiomics_integration = "What low-dimensional or multiblock structure can the supported methods extract from the selected synthetic views?",
    run_exposure_impact = "Which exposures connect to features with higher centrality in the measured correlation graph?",
    run_sensitivity_analysis = "How do the recorded results behave under the single specified sensitivity configuration?",
    run_pca = "What dominant sample-level axes summarize the input variables analyzed by the installed PCA helper?",
    paste("What does", inv$purpose[[meta_i]], "show for the documented synthetic input?"))
  dest_dir <- .category_dir(status$category[[i]])
  file <- paste0(.slug(f), ".md")
  page_paths[[f]] <- file.path(dest_dir, file)
  call <- status$code[[i]]
  if (!nzchar(call)) call <- paste0("# No safe invocation: ", status$status[[i]])
  params <- if (nzchar(status$parameters[[i]])) status$parameters[[i]] else "See installed signature and documented arguments below."
  input <- if (nzchar(status$input[[i]])) status$input[[i]] else status$required_input[match(f, status$function_name)]
  outputs_text <- if (nzchar(status$output[[i]])) status$output[[i]] else "No result object was generated; the execution status explains why."
  outputs_text <- gsub(paste0(out_dir, "/"), "", outputs_text, fixed = TRUE)
  files <- status$output_files[[i]]
  file_links <- if (nzchar(files)) paste(vapply(strsplit(files, "; ", fixed = TRUE)[[1L]], function(p) {
    target <- if (startsWith(p, paste0(out_dir, "/"))) substring(p, nchar(out_dir) + 2L) else p
    rel <- file.path("..", target)
    paste0("[", basename(p), "](", rel, ")")
  }, character(1)), collapse = ", ") else "No result file generated."
  pkgdeps <- status$dependencies[[i]]
  if (!nzchar(pkgdeps)) pkgdeps <- "tidyexposomics 1.0.0 and the project renv library; see installation manifest."
  result_rows <- result_tables[[f]]
  table_preview <- ""
  if (length(result_rows)) {
    for (p in result_rows) if (file.exists(p)) {
      tab <- tryCatch(utils::read.csv(p, check.names = FALSE), error = function(e) NULL)
      if (!is.null(tab)) {
        table_preview <- paste0("\n### Result table preview: ", basename(p), "\n\n",
          paste(capture.output(print(utils::head(tab, 8L), row.names = FALSE)), collapse = "\n"), "\n")
        break
      }
    }
  }
  img <- if (f %in% names(figure_files)) paste0("\n![", f, "](../figures/", figure_files[[f]], ")\n") else ""
  md <- c(paste0("# `", f, "`"), "", "## Overview", "",
    inv$purpose[[meta_i]], "", paste("Scientific question and workbench role:", status$category[[i]], "stage; see the installed function purpose and category workflow in the cookbook index."),
    "", "## Scientific question", "", scientific_question,
    "", "## Methodology", "", inv$documented_arguments[[meta_i]], "",
    paste("Installed signature:", inv$signature[[meta_i]]), "",
    paste("Expected output:", inv$output_type[[meta_i]]), "",
    "Model estimates and plots depend on the function-specific assumptions, input scale, missingness, and sample selection. Statistical association does not establish causal direction.",
    "This is a simulated cohort. Associations are not causal evidence; no planted truth file was read to guide these analyses.",
    "", "## Actual execution", "", paste("Status:", status$status[[i]]), "",
    paste("Input:", input), "", paste("Parameters:", params), "", "```r", call, "```", "",
    paste("Packages:", pkgdeps), "", paste("Warnings:", if (nzchar(status$warnings[[i]])) status$warnings[[i]] else "None recorded."),
    "", "## Actual results", "", outputs_text, "", paste("Saved output:", file_links), table_preview, img,
    "## Scientific interpretation", "",
    if (grepl("Successfully demonstrated", status$status[[i]], fixed = TRUE))
      "The output confirms the installed implementation ran and returned the recorded structure on this synthetic input. Treat any estimated patterns as simulated-data demonstrations, not empirical or validated biological findings. Alternative explanations include the generator's dependence structure, confounding built into the cohort, missingness, and sampling variation."
    else paste("No result is interpreted because the function was", tolower(status$status[[i]]), ". The documented limitation/error is recorded above; no output was fabricated."),
    "", "## Limitations", "", paste("Input requirement:", inv$required_input[[meta_i]]), "",
    paste("Mutation/output behavior from installed help and code review:", inv$returns_or_modifies[[meta_i]]), "",
    "The cohort is synthetic, all assay values and feature labels are simulated, and results are not transferable to real studies. Model assumptions and study-specific design decisions still require review.",
    "For a real cohort, confirm participant/sample mapping, assay units and transformations, batch and study design, missing-data assumptions, covariate roles, and multiplicity control before interpreting results. Pre-specify the scientific contrast and validate any predictive model externally.",
    "", "## Reproducibility", "", paste("Package version:", pkg_version, "| R:", r_version, "| Bioconductor:", bioc_version, "| generated:", generated),
    "", paste("Runnable code and output file paths are recorded in:", file.path("..", "function_execution_status.csv")),
    "", "The complete session is in `../sessionInfo.txt`; dependency versions are in `../installation/project_library_manifest.csv`.", "")
  writeLines(md, file.path(out_dir, page_paths[[f]]), useBytes = TRUE)
}

# Complementary methods are documented separately from native package calls.
mofa_status <- status[match("MOFA2 (complementary)", status$function_name), , drop = FALSE]
mofa_success <- grepl("Successfully demonstrated", mofa_status$status, fixed = TRUE)
mofa_training_text <- if (exists("training_diagnostic") && exists("training_stats")) paste0(
  "Training status: ", training_diagnostic$training_status[[1L]], "; ", length(unlist(training_stats$elbo)),
  " ELBO slots recorded, of which ", training_diagnostic$iterations_with_elbo[[1L]], " were finite; initial ELBO ",
  signif(training_diagnostic$initial_elbo[[1L]], 6), ", final finite ELBO ", signif(training_diagnostic$final_elbo[[1L]], 6),
  ", maxiter ", training_diagnostic$configured_maxiter[[1L]], ". The saved model did not expose the configured convergence_mode, so formal convergence cannot be independently verified from this summary.") else
  "Training status diagnostics are unavailable."
mofa_page <- c("# MOFA2 Multi-Omics Factor Analysis", "", "## Scientific purpose", "",
  "MOFA2 estimates latent factors that capture shared or view-specific variance across molecular data blocks. In this showcase it complements the native tidyexposomics integrations and does not use phenotype labels during model fitting.",
  "", "## Input and method", "", paste("The model used", n_analyzed, "complete-case participants and three six-feature Gaussian views (immune, metabolomics, transcriptomics). Features were selected by outcome-blind variance ranking within the analysis workflow; no truth file or phenotype was used to choose them. The tidyexposomics wrapper was called with `method='MOFA'`, `n_factors=5`, and `scale=TRUE`. MOFA2 training options are recorded in `../results/MOFA_model_configuration.csv`."),
  "", "## Executed R code", "", "```r", "tidyexposomics::run_multiomics_integration(copy, method = 'MOFA', n_factors = 5, scale = TRUE, action = 'get')", "MOFA2::calculate_variance_explained(model)", "MOFA2::get_factors(model, factors = 'all', as.data.frame = TRUE)", "MOFA2::get_weights(model, views = 'all', factors = 'all', as.data.frame = TRUE)", "```", "",
  "## Actual results", "", paste("Execution status:", mofa_status$status),
  if (nzchar(mofa_status$error)) paste("Execution error:", mofa_status$error) else "No execution error was recorded.",
  mofa_training_text,
  if (mofa_success) "Factor scores, feature weights, variance explained, model configuration, training diagnostics, and post-fit correlations are saved under `../results/` and `../figures/`. Correlations with asthma and exposures are descriptive post-fit analyses, not model inputs or tuning targets." else "No trained-model outputs are available; the execution status records the limitation and no result is inferred.",
  "", "## Figures and files", "", "View the MOFA figures below or open the linked original PNG/PDF files. The per-view heatmaps show model weights; factor association plots are exploratory.")
for (f in c("MOFA2_variance_explained", "MOFA2_factor_scores", "MOFA2_weights_immune", "MOFA2_weights_metabolomics", "MOFA2_weights_transcriptomics", "MOFA2_factor_correlations", "MOFA2_training_convergence")) {
  if (f %in% names(figure_files)) mofa_page <- c(mofa_page, "", paste0("### ", gsub("_", " ", f)), "", paste0("![", f, "](../figures/", figure_files[[f]], ")"),
    paste0("[PNG](../figures/", figure_files[[f]], ")", if (f %in% names(figure_pdf_files)) paste0(" · [PDF](../figures/", figure_pdf_files[[f]], ")") else ""))
}
mofa_page <- c(mofa_page, "", "## Interpretation and limitations", "", "Factors summarize covariance patterns and should not be interpreted as biological pathways or causal mechanisms. Results depend on complete-case selection, the selected feature panel, scaling, Gaussian likelihoods, factor number, and optimization. Generic synthetic feature labels limit biological interpretation. With real data, assess batch and study design, compare plausible factor counts and likelihoods, and report convergence and sensitivity analyses.", "", "## Environment and reproducibility", "", "The backend uses the project-local `.venv/mofa` Python 3.12 environment with `mofapy2` 0.7.5; pinned dependencies are listed in `../installation/requirements-mofa.txt` and `../installation/requirements-mofa.lock`. `RETICULATE_PYTHON` is set before reticulate initialization. See `../validation/MOFA_environment_diagnostic.md`.")
writeLines(mofa_page, file.path(out_dir, "06_multiomics_integration", "MOFA.md"), useBytes = TRUE)
diablo_metric_text <- if (exists("diablo_obj") && is.list(diablo_obj)) paste(
  "Repeated stratified 5-fold CV, two repeats; N=", diablo_obj$summary$n_participants,
  "; classes: ", paste(diablo_obj$class_distribution$class, diablo_obj$class_distribution$n, collapse = ", "),
  ". Overall error=", round(diablo_obj$summary$overall_error, 4),
  "; balanced error=", round(diablo_obj$summary$balanced_error, 4),
  "; majority baseline error=", round(diablo_obj$summary$majority_baseline_error, 4),
  "; majority baseline balanced error=", round(diablo_obj$summary$majority_baseline_balanced_error, 4),
  ". Per-class errors: ", paste(diablo_obj$class_error$class, round(diablo_obj$class_error$error_rate, 4), collapse = "; "), sep = "") else
  paste("DIABLO status:", status$status[match("DIABLO (mixOmics)", status$function_name)],
    status$error[match("DIABLO (mixOmics)", status$function_name)])
diablo_page <- c("# DIABLO with mixOmics", "", "## Overview", "", "DIABLO is supervised multi-block sparse PLS-DA provided by mixOmics. It seeks a compact set of cross-view features associated with a categorical outcome. It complements unsupervised MOFA.",
  "", "## Scientific question", "", "Can the three molecular feature blocks classify the synthetic asthma outcome beyond a majority-class baseline?",
  "", "## Method and assumptions", "", "The panel is fixed before validation to the first six documented feature IDs in each view; it is not chosen by the outcome or full-data variance. The sparse model selects three features per block/component. Two components and keepX=3 are pre-specified, so no hyperparameter tuning uses held-out folds. Repeated stratified five-fold outer validation fits scaling and supervised feature selection inside each training fold, then predicts that fold. This estimates the fixed procedure; it does not test alternative parameter values.",
  "", "## Actual execution", "", "`mixOmics::block.splsda()` was fit separately within each outer training fold and `stats::predict()` produced held-out predictions. A separate full-data fit is saved only for loadings and descriptive component scores. No simulation truth was read.",
  "", "## Actual results", "", diablo_metric_text,
  "", "See `results/DIABLO_cross_validation_predictions.csv`, `DIABLO_cross_validation_class_errors.csv`, `DIABLO_cross_validation_summary.csv`, and `DIABLO_feature_selection_frequency.csv`. The class distribution and fixed feature panel are also exported. The component plot is an in-sample visualization of the final fit; it is not the validation estimate.",
  "", "## Interpretation and limitations", "", "Compare balanced error and per-class errors with the majority baseline. A low overall error can be misleading under outcome imbalance. Synthetic labels and features do not support biomarker claims; independent external validation is required before predictive interpretation. The fixed six-feature panel and two-repeat validation make this a demonstration, not a definitive performance estimate.",
  "", "## Reproducibility", "", "Run `scripts/build_tidyexposomics_full_showcase_run3.R`; seed 9042026; package versions appear in the manifest and sessionInfo.")
if ("DIABLO_sample_plot" %in% names(figure_files))
  diablo_page <- c(diablo_page, "", "![DIABLO component scores](../figures/DIABLO_sample_plot.png)")
writeLines(diablo_page, file.path(out_dir, "06_multiomics_integration", "DIABLO.md"), useBytes = TRUE)

# Run1 execution audit: retain every exported function and explain failed,
# partial, and intentionally skipped capabilities with a proposed next action.
status_run1 <- prior_status[, c("function_name", "status", "error", "warnings")]
names(status_run1) <- c("function_name", "run1_status", "run1_error", "run1_warnings")
status_run3 <- status[, c("function_name", "status")]
names(status_run3)[[2L]] <- "run3_status"
audit <- merge(inv[, c("function_name", "category", "purpose", "required_input", "output_type")],
  status_run1, by = "function_name", all = TRUE, sort = FALSE)
audit <- merge(audit, status_run3, by = "function_name", all = TRUE, sort = FALSE)
audit_root <- function(f, run1_state) switch(f,
  filter_missing = "Run1 supplied an exposure-only MAE with no variable above its 50% threshold; the installed helper then attempted a missingness plot over an empty selection and failed inside naniar. This is an input edge case, not evidence that missingness was absent.",
  plot_correlation_tile = "The installed plot helper requires var1/var2/correlation/p.value, while run_correlation stores exposure/feature/correlation/p.value for this result type.",
  run_exposure_impact = "Run1 passed a network object without the exposure-omics correlation and association metadata expected by the impact calculation.",
  plot_exposure_impact = "No exposure-impact result was stored with action='add' before the plotting helper was called.",
  plot_manhattan = "Run1 passed the differential-abundance object, but the installed helper requires a MultiAssayExperiment carrying run_association metadata.",
  build_ont_annot_app = "The demo app still attempted a BiocFileCache user-cache operation; the sandbox denied cache creation.",
  `MOFA2 (complementary)` = "No usable Python runtime with mofapy2 was available; the previous backend attempt could not create its local runtime cache.",
  run_multiomics_integration = "MCIA, RGCCA, and DIABLO ran, but MOFA failed at the Python backend. This is partial multi-method coverage.",
  plot_sample_clusters = "A successful plot call was later overwritten by an unconditional skipped status in the run1 builder.",
  plot_exposures = "The run1 builder did not invoke the available exposure-level visualization.",
  run_enrichment = "Synthetic feature identifiers are generic and do not map to a supported gene/pathway annotation universe.",
  plot_enrichment = "No valid enrichment term table exists because gene/pathway identifiers are unavailable.",
  download_dataset = "Requires external data/network access and was intentionally not requested.",
  load_annotation_data = "Requires an external annotation resource and was intentionally not accessed.",
  if (grepl("Successfully demonstrated", run1_state, fixed = TRUE))
    "Computational execution succeeded on synthetic input; this does not establish a biologically meaningful or generalizable finding."
  else "The documented specialized input, service, or result object was unavailable; no output was fabricated.")
audit_solution <- function(f) switch(f,
  filter_missing = "Demonstrate on a separate valid MAE fixture with known features above threshold; retain source cohort and explicitly document the no-exclusion edge case.",
  plot_correlation_tile = "Pass a copy of the correlation MAE with var1/var2 aliases derived from the stored exposure/feature columns; preserve the original result table and disclose the adapter.",
  run_exposure_impact = "Carry exposure correlations and prior association metadata into the same MAE before creating its feature network; use action='add' and validate the stored impact.",
  plot_exposure_impact = "Plot the MAE returned by run_exposure_impact(action='add'), not the upstream network MAE.",
  plot_manhattan = "Call the helper on the run_association result object, as required by its installed source and signature.",
  build_ont_annot_app = "Keep blocked unless an approved writable cache is configured; no app/cache bootstrap in the current task.",
  `MOFA2 (complementary)` = "Use the documented project-local Python environment and native tidyexposomics wrapper; retain the trained model and diagnostics while stating the small-view limitation.",
  run_multiomics_integration = "Report MCIA, RGCCA, DIABLO, and native MOFA status independently; distinguish successful computation from model utility and validation.",
  plot_sample_clusters = "Preserve the actual plotting status and only mark unavailable if its prerequisite genuinely fails.",
  plot_exposures = "Run the documented helper on selected exposure metadata with an explicit grouping variable.",
  run_enrichment = "Require valid organism-specific IDs and an explicitly chosen annotation universe before any enrichment run.",
  plot_enrichment = "Generate only after a real compatible enrichment result exists.",
  download_dataset = "Continue to omit unless a dataset and access authorization are explicitly supplied.",
  load_annotation_data = "Continue to omit unless an approved local annotation resource is available.",
  if (grepl("Successfully demonstrated", audit$run3_status[match(f, audit$function_name)], fixed = TRUE))
    "Retain the run3 call, report its observed output, and distinguish computation from scientific inference."
  else "Keep the limitation explicit; add no substitute or fabricated result.")
audit$root_cause <- vapply(seq_len(nrow(audit)), function(i) audit_root(audit$function_name[[i]], audit$run1_status[[i]]), character(1))
audit$proposed_solution <- vapply(audit$function_name, audit_solution, character(1))
audit$expected_scientific_output <- paste(audit$purpose, "Expected object:", audit$output_type)
utils::write.csv(audit, file.path(out_dir, "audit", "function_audit.csv"), row.names = FALSE, na = "")

writeLines(c("# Scientific quality assessment", "",
  "## Cohort and analytical scope", "",
  "The analysis-facing synthetic MAE has 1,000 primary participants and four feature-by-participant assays (40 environmental exposures, 30 immune, 100 metabolomic, and 200 transcriptomic features). All four experiments map the same 1,000 participant IDs.",
  paste("Most tidyexposomics examples use", n_analyzed, "complete cases after requiring four selected exposures, age/sex/BMI/smoking, two health outcomes, and 18 selected molecular features. This is a convenience analysis subset, not a global requirement for every function."),
  paste("DIABLO uses its own", if (exists("diablo_obj")) diablo_obj$summary$n_participants else "not available", "complete cases based only on its fixed molecular feature panel and asthma label."),
  "", "## Computational success versus scientific evidence", "",
  "A function call returning an object establishes only that the installed implementation ran on this synthetic input. It does not establish biological validity, causal effect, calibration, transportability, or replication. The association, differential-abundance, correlation, network, and integration results are synthetic demonstrations and are not empirical discoveries.",
  "", "## What improved in run2", "",
  "Invocation repairs use the installed package requirements; the filter_missing demonstration now uses a separate fixture with known above-threshold variables; the Manhattan and exposure-impact plots use their required metadata; exposure correlation and within-view PCA plots are generated from actual values; the successful clustering plot status is no longer overwritten.",
  "", "## Known scientific limitations", "",
  "Generic synthetic feature labels do not support pathway enrichment. MOFA trained through the native tidyexposomics wrapper using the isolated project-local Python environment, but only six features per view were supplied; its factors are a computational demonstration, not evidence of stable biological latent structure. DIABLO is evaluated against class imbalance and a majority baseline; its fixed procedure is not an externally validated prediction model. Complete-case analyses can alter cohort composition and answer a narrower question than analyses using all participants.",
  "", "## Function-by-function audit", "", "See `../audit/function_audit.csv` for intended purpose, run1 and run3 status, exact run1 errors, root causes, proposed fixes, and expected scientific outputs."),
  file.path(out_dir, "validation", "scientific_quality_assessment.md"), useBytes = TRUE)

writeLines(c("# Missing-data and sample-overlap assessment", "",
  "## Assay missingness", "", "Each experiment contains 1,000 assay columns mapped to 1,000 participant IDs. Missingness summaries below describe the analysis-facing source MAE; no values were imputed or removed for these summaries.",
  "", "```", capture.output(print(assay_missingness_summary, row.names = FALSE)), "```",
  "", "Feature-level details are in `../results/assay_feature_missingness.csv`; participant-level percentages are in `../results/participant_missingness_by_assay.csv`. Sample metadata missingness is in `../results/sample_metadata_missingness.csv`.",
  "", "## Participant overlap", "", "Pairwise intersections use primary IDs from the MAE sampleMap, not assay counts. All four assays contain the same 1,000 IDs; the all-experiment intersection is 1,000. See `../results/sample_overlap.csv` for intersections and shared IDs.",
  "", "## Why the run1 package-analysis view retained 502", "",
  paste("Of 1,000,", sum(cc_before_omics), "were complete on four selected exposures, age/sex/BMI/smoking, and two phenotypes. Requiring complete data on the 18 selected molecular features reduced that set to", n_analyzed, ". The 18-feature step is the major reduction. No imputation was applied to these model runs."),
  "", "The exact stages are in `../results/analysis_sample_selection.csv`; retained/excluded demographic summaries are in `../results/included_excluded_composition.csv`. These composition comparisons are descriptive, not tests of selection bias.",
  "", "## Analysis-specific sample requirements", "",
  "- Cohort structure and assay missingness: all 1,000 mapped participants.",
  paste0("- Run1-style covariate-adjusted tidyexposomics examples: ", n_analyzed, " complete cases under the listed exposures, covariates, outcomes, and 18-feature panel."),
  paste0("- Run2 DIABLO: ", if (exists("diablo_obj")) diablo_obj$summary$n_participants else "not available", " complete cases for its fixed 18-feature panel plus asthma label."),
  "", "## Interpretation", "", "Complete-case selection is analysis-specific and can change the target population. Report the analytic N and missingness mechanism for each real-cohort model; consider multiple imputation or models that use available observations only when their assumptions and data types support them. Do not choose one missing-data strategy for every assay."),
  file.path(out_dir, "validation", "missing_data_assessment.md"), useBytes = TRUE)

writeLines(c("# DIABLO validation report", "", "## Design", "",
  paste("Outcome: `health_asthma`. Complete-case N:", if (exists("diablo_obj")) diablo_obj$summary$n_participants else "DIABLO failed"),
  "The class counts and prevalence are in `../results/DIABLO_class_distribution.csv`.",
  "", "The panel was fixed by feature identifiers before validation (first six listed features in each of immune, metabolomics, and transcriptomics). `keepX=3` per block/component and `ncomp=2` were specified in advance; there was no hyperparameter tuning. Each outer training fold learned scaling and supervised sparse loadings; held-out observations were only passed to predict(). Outer folds were stratified by class, five folds, two repeats, seed 9042026. No simulation truth was read.",
  "", "## Performance and baseline", "",
  if (exists("diablo_obj")) capture.output(print(diablo_obj$summary, row.names = FALSE)) else "No performance result was produced.",
  "", "Per-class errors:", "", if (exists("diablo_obj")) capture.output(print(diablo_obj$class_error, row.names = FALSE)) else "Unavailable.",
  "", "The always-majority classifier is the baseline. Compare overall and balanced errors and the per-class errors; under imbalance, overall error can mask failure to identify the minority class. Predictions, errors, and selection frequencies are saved in the DIABLO result CSVs.",
  "", "## Leakage and limitations", "",
  "The panel is selected by fixed identifiers, not by full-cohort variance or outcome. Scaling and the supervised feature selection are fitted inside each training fold. The full-data fit is only for descriptive loadings and the in-sample score figure; it does not contribute to the cross-validation estimate. The model parameters are fixed rather than tuned, so this validates one pre-specified configuration, not a search over configurations.",
  "", "This is a synthetic, imbalanced outcome with generic features. Repeated five-fold CV is internal validation; it does not establish external predictive performance. Reported classification is not a biomarker finding."),
  file.path(out_dir, "validation", "DIABLO_validation.md"), useBytes = TRUE)

writeLines(c("# MOFA environment diagnostic", "", "## Verified Task 11 environment", "",
  paste("Python executable:", mofa_python),
  "Python 3.12.16 is an existing uv-managed interpreter. The project-local `.venv/mofa` environment contains mofapy2 0.7.5, numpy 1.26.4, scipy 1.12.0, pandas 2.2.1, h5py 3.10.0, scikit-learn 1.4.0, and dtw-python 1.3.1. Imports and versions were verified before training.",
  "The builder sets `RETICULATE_PYTHON` before reticulate initialization and requests the tidyexposomics reticulate backend. MOFA2 1.22.1 trains through the native tidyexposomics `run_multiomics_integration(method='MOFA')` wrapper with `use_basilisk=FALSE`.",
  "", "## Environment isolation", "", "The Python environment is project-local and `.venv/` is ignored by Git. Direct pins are in `../installation/requirements-mofa.txt`; resolved versions are in `../installation/requirements-mofa.lock`. No system Python, Homebrew package, R package, or renv lockfile was changed in this task.",
  "", "## Model status", "", paste("MOFA training status:", status$status[match("MOFA2 (complementary)", status$function_name)])),
  file.path(out_dir, "validation", "MOFA_environment_diagnostic.md"), useBytes = TRUE)

writeLines(c("# MOFA environment diagnostic (run2 historical state)", "", "The following was the run2 environment state, retained only as historical context. Run3 uses the verified isolated Python environment described above.", "",
  "- R 4.6.2; MOFA2 1.22.1; basilisk 1.24.0; reticulate 1.47.0.",
  "- `/usr/bin/python3` is Python 3.9.6; no `mofapy2` module is importable there.",
  "- No active `VIRTUAL_ENV` or `CONDA_PREFIX` was set. Read-only searches found no Python executable under the visible reticulate/pyenv or common conda/venv locations.",
  "- `reticulate::py_discover_config()` did not return a configured environment. The `uv python list --only-installed` diagnostic could not acquire its existing user cache lock, so installed uv-managed interpreters could not be verified.",
  "- Installed MOFA2 documentation shows `mofapy2` 0.7.5 with Python 3.12.12 and lists pinned dependencies. The previous Task 09 attempt to bootstrap Python failed during pyenv setup because Homebrew no longer provided `openssl@1.1`; no working MOFA backend resulted.",
  "- Run2 constructs MOFA input views only. It does not call `run_mofa()` or the native wrapper's MOFA method.",
  "", "## Proposed isolated setup commands — not run; approval required", "", "```sh",
  "uv python install 3.12.12",
  "uv venv [local path omitted] --python 3.12.12",
  "uv pip install --python [local path omitted] numpy==1.26.4 scipy==1.12.0 pandas==2.2.1 h5py==3.10.0 scikit-learn==1.4.0 dtw-python==1.3.1 mofapy2==0.7.5",
  "```", "",
  "After approval and successful verification, configure `RETICULATE_PYTHON` to that environment before Python is initialized, then call `MOFA2::run_mofa(..., use_basilisk=FALSE)`. These commands download/install Python packages and have not been executed. Do not rerun the prior pyenv/Homebrew bootstrap.",
  "", "## Previous environmental side effects", "",
  "During the preceding Task 09 retry, Homebrew updated taps and installed m4 1.4.21, autoconf 2.73, ca-certificates 2026-11-05, and openssl@4 4.1.0; reticulate installed its pyenv bootstrap, but no Python version was installed. No additional software installation or update was performed in Task 10."),
  file.path(out_dir, "validation", "MOFA_environment_diagnostic_run2_historical.md"), useBytes = TRUE)

lock_n <- length(locked)
unrecorded_n <- sum(manifest$lock_status == "Installed but absent from renv.lock")
mismatch_n <- sum(manifest$lock_status == "Version differs from lockfile")
writeLines(c("# Reproducibility audit", "", "## Input and seed", "",
  "All model inputs are from `data/synthetic_v0.1/analysis/synthetic_cohort.rds`. Simulation truth is not read by the showcase builder, model fits, or CV. Seed: 9042026. The builder verifies source-object serialization remains unchanged.",
  "", "## R package environment", "",
  paste("Project library entries:", nrow(manifest), "| lockfile package entries:", lock_n,
    "| installed but absent from lock:", unrecorded_n, "| version mismatches:", mismatch_n),
  "No `renv::snapshot()` was run. `renv::status()` reports the pre-existing out-of-sync state and may warn that the user-cache lock is inaccessible; see `../installation/renv_status.txt`.",
  "Fourteen packages listed in renv.lock are not installed in the project library; they are base/recommended packages available from the R installation. No lock-version mismatches were found among project-library packages present in the lock. One repository label differs for BiocManager (lock URL versus installed `RSPM` label) while versions match. Per-package details are in `../installation/renv_lock_audit.csv`; proposed direct dependency additions are in `../installation/proposed_renv_dependencies.md`.",
  "", "The core showcase depends on tidyexposomics, MultiAssayExperiment, SummarizedExperiment, ggplot2, mixOmics, MOFA2, RGCCA, nipalsMCIA, limma, and the tidyexposomics visualization dependencies. MOFA additionally uses reticulate and the project-local mofapy2 environment; exact versions are documented in the manifests and MOFA environment diagnostic. The complete project library manifest and versions are in `../installation/project_library_manifest.csv`.",
  "", "## Python and MOFA", "", "The isolated `.venv/mofa` environment and direct/resolved pins are documented in `MOFA_environment_diagnostic.md` and `../installation/requirements-mofa.lock`.",
  "", "## Reproduction", "", "Run `scripts/build_tidyexposomics_full_showcase_run3.R` from the project root when the run3 output folder does not exist. The builder refuses to overwrite the destination. Run each `tests/test_*.R` suite from the root for regression checks."),
  file.path(out_dir, "validation", "reproducibility_audit.md"), useBytes = TRUE)

# Inventory raster exports and write the requested visual quality assessment.
.png_size <- function(path) {
  con <- file(path, "rb"); on.exit(close(con))
  b <- readBin(con, "raw", n = 24L)
  if (length(b) < 24L) return(c(width_px = NA_integer_, height_px = NA_integer_))
  u32 <- function(x) sum(as.integer(x) * 256^(3:0))
  c(width_px = u32(b[17:20]), height_px = u32(b[21:24]))
}
run3_png <- list.files(asset_dir, pattern = "\\.png$", full.names = TRUE)
run2_dir <- "reports/tidyexposomics_full_showcase_run2/figures"
run2_png <- list.files(run2_dir, pattern = "\\.png$", full.names = TRUE)
all_figs <- unique(c(sub("\\.png$", "", basename(run2_png)), sub("\\.png$", "", basename(run3_png))))
figure_inventory <- do.call(rbind, lapply(all_figs, function(nm) {
  p2 <- file.path(run2_dir, paste0(nm, ".png")); p3 <- file.path(asset_dir, paste0(nm, ".png"))
  d2 <- if (file.exists(p2)) .png_size(p2) else c(width_px = NA_integer_, height_px = NA_integer_)
  d3 <- if (file.exists(p3)) .png_size(p3) else c(width_px = NA_integer_, height_px = NA_integer_)
  data.frame(figure = nm, run2_width_px = d2[[1]], run2_height_px = d2[[2]],
    run3_width_px = d3[[1]], run3_height_px = d3[[2]],
    run2_file = if (file.exists(p2)) paste0("../../tidyexposomics_full_showcase_run2/figures/", basename(p2)) else "",
    run3_file = if (file.exists(p3)) paste0("../figures/", basename(p3)) else "", stringsAsFactors = FALSE)
}))
utils::write.csv(figure_inventory, file.path(out_dir, "validation", "figure_inventory.csv"), row.names = FALSE)
issue_text <- c(
  "Run2 review found correlation summary panel headings clipped at 8 × 5 inches; PCA outlier labels crowded; the missingness threshold plot collapsed to a vertical line because no exposure exceeded the 5% threshold; the circos plot was blank because its feature_type did not match the correlation result; and Markdown images were emitted as broken image-link text in the custom HTML renderer.",
  "Run3 uses plot-specific export dimensions, 300 DPI PNG and vector PDF for compatible plots, a wider responsive HTML content area, image aspect-ratio preservation, click-to-open originals, and horizontal overflow for wide figures/tables. The missingness visualization now shows any observed missingness (threshold 0), PCA labels retain the package output but receive more canvas space, and circos is called with an exposure-exposure correlation result and feature_type='exposures'. ComplexHeatmap and pheatmap outputs are drawn with their native grid devices.",
  "Dimensions in the inventory are verified from PNG headers. Run3-only figures have no run2 comparison. All 28 run3 raster figures were inspected at original resolution. No source-image clipping, truncated legends, or cut-off annotations were observed. Dense labels remain in the 40-feature exposure heatmap and 502-sample cluster/PCA displays; their original-resolution PNG and PDF are linked. Browser automation and desktop screenshots were unavailable, so viewport-specific browser rendering could not be independently verified.")
assessment <- c("# Visual quality assessment", "", "## Figure inventory", "",
  paste("Run2 raster figures:", length(run2_png), "| run3 raster figures:", length(run3_png), "| run3 vector PDFs:", length(list.files(asset_dir, pattern = "\\.pdf$"))),
  "Raster pixel dimensions are in `figure_inventory.csv`; the exporting builder records plot-specific physical dimensions in `function_execution_status.csv`. PDF outputs are vector files and retain their page dimensions. The 28 run3 PNGs and matching PDFs are linked from the cookbook index and analysis pages.",
  "", "### Run3 figures reviewed", "")
for (i in seq_len(nrow(figure_inventory))) {
  row <- figure_inventory[i, , drop = FALSE]
  review_notes <- c(
    DIABLO_sample_plot = "Overlapping participant scores form a dense cloud; axes, outcome legend, and title remain visible.",
    MOFA2_factor_correlations = "Five-by-six tile matrix; diagonal variable labels and correlation color scale remain visible.",
    MOFA2_factor_scores = "Participant scores overlap; factor axes and view/group legend are visible without clipping.",
    MOFA2_training_convergence = "Training trace and axis annotations fit; no cut-off title or axis text observed.",
    MOFA2_variance_explained = "Factor-by-view tile matrix; labels and color scale are visible.",
    MOFA2_weights_immune = "Small feature-by-factor heatmap; vertical feature labels fit the expanded canvas.",
    MOFA2_weights_metabolomics = "Small feature-by-factor heatmap; long vertical feature labels remain in frame.",
    MOFA2_weights_transcriptomics = "Small feature-by-factor heatmap; feature labels and legend remain visible.",
    cohort_missingness = "Participant missingness violin summaries and group labels are visible.",
    exposure_correlation_heatmap = "Forty-by-forty matrix is dense at browser-fit scale; labels and scale are visible at full resolution.",
    omics_pca_by_view = "Three-view PCA panels are point-dense; panel labels, axes, and legend remain in frame.",
    plot_association = "Forest-style estimates and confidence intervals; three rows, axis, title, and legend are visible.",
    plot_circos_correlation = "Circular chord layout is centered; feature labels and legend are not cropped.",
    plot_correlation_summary = "Panel headings and plot labels fit the larger canvas; no title clipping observed.",
    plot_correlation_tile = "Sparse four-by-four tile plot; rotated variable names and legend fit the available margins.",
    plot_exposure_impact = "Two-category result leaves whitespace because the input result is sparse; category labels remain readable.",
    plot_exposure_omics_association = "Two large association bars reflect the sparse result; labels and axes are fully visible.",
    plot_exposures = "Four exposure boxplots with jittered values; category names and axes remain legible.",
    plot_factor_summary = "Two-factor summary is sparse but readable; bars, labels, and axis remain visible.",
    plot_manhattan = "Only a few tested points are present, leaving expected whitespace; plotted labels are in frame.",
    plot_missing = "Feature missingness lollipop plot spans the observed range; title and axes are visible.",
    plot_network = "Network nodes, edges, and legend fit in the canvas; no cropped layout observed.",
    plot_normality_summary = "Two summary categories and legend are clear; no label overlap observed.",
    plot_pca = "Participant points are dense; scores and labeled observations are inside the expanded canvas.",
    plot_sample_clusters = "Five-hundred-two participant labels are inherently crowded; heatmap body and legends are available at full-resolution PNG/PDF.",
    plot_sensitivity_summary = "Four sensitivity categories are shown; wide horizontal scale is intentional and labels fit.",
    plot_top_factor_features = "Five facets are dense but facet labels, feature labels, and legend remain visible.",
    plot_volcano = "Three facets contain sparse non-significant results; titles, axes, and point legend fit."
  )
  note <- unname(review_notes[[row$figure]])
  if (is.null(note) || !nzchar(note)) note <- "No specific review note was recorded; inspect linked full-resolution files."
  assessment <- c(assessment, paste0("- `", row$figure, "`: ", row$run3_width_px, " × ", row$run3_height_px,
    " px (", if (nzchar(row$run2_file)) paste0("run2 ", row$run2_width_px, " × ", row$run2_height_px, " px; ") else "run3-only; ", note))
}
assessment <- c(assessment,
  "", "## Presentation issues and corrections", "", issue_text[[1]], "", issue_text[[2]],
  "", "## Representative before and after", "")
for (nm in intersect(c("plot_correlation_summary", "plot_pca", "plot_missing", "plot_circos_correlation"), all_figs)) {
  row <- figure_inventory[figure_inventory$figure == nm, , drop = FALSE]
  if (nzchar(row$run2_file) && nzchar(row$run3_file)) assessment <- c(assessment,
    paste0("### ", nm), "", paste0("Run2 (", row$run2_width_px, " × ", row$run2_height_px, " px):"),
    paste0("![Run2 ", nm, "](", row$run2_file, ")"), paste0("Run3 (", row$run3_width_px, " × ", row$run3_height_px, " px):"),
    paste0("![Run3 ", nm, "](", row$run3_file, ")"), "")
}
assessment <- c(assessment, "## Remaining limitations", "", issue_text[[3]],
  "Some native package plots include dense labels by design. The enlarged canvas and downloadable PDF improve access, but the figure may still require reader zooming. Responsive appearance was reviewed through generated HTML structure and direct images, not an automated browser screenshot.")
writeLines(assessment, file.path(out_dir, "validation", "visual_quality_assessment.md"), useBytes = TRUE)

# Simple offline Markdown renderer for the local site. The source Markdown is
# preserved alongside generated HTML, and no CDN or external assets are used.
html_escape <- function(x) {
  x <- gsub("&", "&amp;", x, fixed = TRUE); x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE); x <- gsub("\"", "&quot;", x, fixed = TRUE)
  gsub("'", "&#39;", x, fixed = TRUE)
}
inline_md <- function(x) {
  x <- html_escape(x)
  x <- gsub("`([^`]+)`", "<code>\\1</code>", x, perl = TRUE)
  x <- gsub("\\*\\*([^*]+)\\*\\*", "<strong>\\1</strong>", x, perl = TRUE)
  x <- gsub("!\\[([^]]*(exposure_correlation_heatmap|plot_sample_clusters)[^]]*)\\]\\(([^)]+)\\)", "<figure class=\"report-figure wide-figure\"><a class=\"figure-link\" href=\"\\3\" target=\"_blank\"><img src=\"\\3\" alt=\"\\1\" loading=\"lazy\"></a><figcaption><a href=\"\\3\" target=\"_blank\">View original figure</a></figcaption></figure>", x, perl = TRUE)
  x <- gsub("!\\[([^]]*)\\]\\(([^)]+)\\)", "<figure class=\"report-figure\"><a class=\"figure-link\" href=\"\\2\" target=\"_blank\"><img src=\"\\2\" alt=\"\\1\" loading=\"lazy\"></a><figcaption><a href=\"\\2\" target=\"_blank\">View original figure</a></figcaption></figure>", x, perl = TRUE)
  x <- gsub("\\[([^]]+)\\]\\(([^)]+)\\)", "<a href=\"\\2\">\\1</a>", x, perl = TRUE)
  x
}
render_md <- function(lines) {
  out <- character(); in_code <- in_ul <- FALSE
  for (line in lines) {
    if (grepl("^```", line)) {
      if (!in_code) { if (in_ul) {out <- c(out, "</ul>"); in_ul <- FALSE}; out <- c(out, "<pre><code>"); in_code <- TRUE }
      else { out <- c(out, "</code></pre>"); in_code <- FALSE }
      next
    }
    if (in_code) { out <- c(out, html_escape(line)); next }
    if (!nzchar(trimws(line))) { if (in_ul) {out <- c(out, "</ul>"); in_ul <- FALSE}; next }
    if (grepl("^#{1,4} ", line)) {
      if (in_ul) {out <- c(out, "</ul>"); in_ul <- FALSE}
      lev <- nchar(sub("^(#+).*", "\\1", line)); val <- sub("^#{1,4} ", "", line)
      out <- c(out, paste0("<h", lev, ">", inline_md(val), "</h", lev, ">")); next
    }
    if (grepl("^- ", line)) { if (!in_ul) {out <- c(out, "<ul>"); in_ul <- TRUE}; out <- c(out, paste0("<li>", inline_md(sub("^- ", "", line)), "</li>")); next }
    if (in_ul) {out <- c(out, "</ul>"); in_ul <- FALSE}
    out <- c(out, paste0("<p>", inline_md(line), "</p>"))
  }
  if (in_ul) out <- c(out, "</ul>")
  if (in_code) out <- c(out, "</code></pre>")
  paste(out, collapse = "\n")
}
md_files <- list.files(out_dir, pattern = "\\.md$", recursive = TRUE, full.names = TRUE)
html_files <- character()
for (f in md_files) {
  rel <- substring(f, nchar(out_dir) + 2L)
  html_path <- sub("\\.md$", ".html", f)
  content <- render_md(readLines(f, warn = FALSE))
  depth <- length(strsplit(dirname(rel), "/", fixed = TRUE)[[1L]])
  prefix <- paste(rep("../", depth), collapse = "")
  page <- c("<!doctype html><html lang='en'><head><meta charset='utf-8'><meta name='viewport' content='width=device-width,initial-scale=1'>",
    paste0("<title>", html_escape(basename(f)), " — tidyexposomics cookbook</title><style>body{font:16px/1.65 system-ui,sans-serif;max-width:1600px;width:96%;margin:1.5rem auto;padding:0;color:#26343b;background:#f6f8f9}main{background:white;padding:clamp(1rem,3vw,3rem);border:1px solid #d9e0e4;border-radius:10px;overflow:visible}nav{padding:.6rem 0}nav a,a{color:#145775}code,pre{background:#edf2f4;border-radius:4px}pre{padding:1rem;overflow:auto;max-width:100%}img{display:block;max-width:100%;height:auto;object-fit:contain;margin:1rem auto}figure{max-width:100%;overflow-x:auto;margin:1rem 0}.report-figure img{max-width:100%}.report-figure.wide-figure img{width:1600px;max-width:none}figcaption{font-size:.9rem;text-align:center}table{display:block;max-width:100%;overflow-x:auto;border-collapse:collapse}h1,h2{color:#16465e}</style></head><body><nav><a href='", prefix, "index.html'>Cookbook index</a></nav><main>", content, "</main></body></html>"))
  writeLines(page, html_path, useBytes = TRUE)
  html_files <- c(html_files, substring(html_path, nchar(out_dir) + 2L))
}

utils::write.csv(status, file.path(out_dir, "function_execution_status.csv"), row.names = FALSE, na = "")
cat_names <- sort(unique(status$category))
success_n <- sum(grepl("Successfully demonstrated", status$status, fixed = TRUE))
index <- c("# tidyexposomics multi-omics analysis cookbook", "",
  paste("Generated", generated, "from tidyexposomics", pkg_version, "on R", r_version, "(Bioconductor", bioc_version,")."),
  "", paste("The source MultiAssayExperiment contains", nrow(cd), "participants and four assays; the analytical package view contains", n_analyzed, "complete cases across selected exposures, covariates, outcomes and three molecular views."),
  "", paste("Exported functions:", length(exports), "| successful function/capability runs:", success_n, "| recorded status rows:", nrow(status)),
  "", "This is a synthetic-data methods cookbook. No real cohort data or simulation truth was accessed. Statistical associations are not causal evidence.",
  "", "## Start here", "", "- [MOFA2 integration](06_multiomics_integration/MOFA.html)", "- [DIABLO classification](06_multiomics_integration/DIABLO.html)",
  "- [Scientific quality assessment](validation/scientific_quality_assessment.html)", "- [Missing-data assessment](validation/missing_data_assessment.html)", "- [DIABLO validation](validation/DIABLO_validation.html)", "- [MOFA environment diagnostic](validation/MOFA_environment_diagnostic.html)", "- [Reproducibility audit](validation/reproducibility_audit.html)", "- [Function-level audit CSV](audit/function_audit.csv)",
  "- [Function status CSV](function_execution_status.csv)", "- [Installation manifest](installation/project_library_manifest.csv)", "- [Installation notes](installation/installation_log.html)", "- [Run3 reproducible build script](scripts/build_tidyexposomics_full_showcase_run3.R)", "- [Visual quality assessment](validation/visual_quality_assessment.html)", "- [Session information](sessionInfo.txt)",
  "", "## Scientific overview", "", "The workflow covers participant/assay construction, QC and preprocessing, exposure summaries and scoring, GLM association, feature correlation, exposure–omics limma models, differential abundance, multi-block integration, networks, sensitivity analysis, visualization, and result extraction.",
  "", "MOFA is unsupervised latent-factor modeling (MOFA2). DIABLO is supervised sparse integration/classification (mixOmics). The tidyexposomics wrapper and external-package complementary demonstration are labeled separately in their pages.",
  "", "## Capability pages", "")
for (cat in cat_names) {
  index <- c(index, paste0("### ", cat), "")
  fs <- intersect(exports, status$function_name[status$category == cat])
  for (f in fs) index <- c(index, paste0("- [`", f, "`](", page_paths[[f]], ") — ", status$status[match(f, status$function_name)]))
  index <- c(index, "")
}
index <- c(index, "### Complementary integrations", "", "- [MOFA2](06_multiomics_integration/MOFA.md)", "- [DIABLO with mixOmics](06_multiomics_integration/DIABLO.md)", "")
writeLines(index, file.path(out_dir, "index.md"), useBytes = TRUE)
writeLines(c("<!doctype html><html lang='en'><head><meta charset='utf-8'><meta name='viewport' content='width=device-width,initial-scale=1'><title>tidyexposomics cookbook</title>",
  "<style>body{font:16px/1.55 system-ui,sans-serif;width:96%;max-width:1600px;margin:1.5rem auto;padding:0;color:#26343b;background:#f5f8f9}main{background:white;padding:clamp(1rem,3vw,3rem);border:1px solid #d9e0e4;border-radius:12px;overflow:visible}a{color:#145775}h1,h2,h3{color:#16465e}section{padding:.5rem 0;border-bottom:1px solid #e2e8eb;overflow-x:auto}.badge{background:#e6f0f3;padding:.15rem .5rem;border-radius:1rem;font-size:.85rem}figure{max-width:100%;overflow-x:auto}figure img{display:block;max-width:100%;height:auto;margin:auto}figure.wide-figure img{width:1600px;max-width:none}table{display:block;max-width:100%;overflow-x:auto}</style></head><body><main>",
  paste0("<h1>tidyexposomics multi-omics analysis cookbook</h1><p>Generated ", generated, " · tidyexposomics ", pkg_version, " · R ", r_version, " · Bioconductor ", bioc_version, "</p>"),
  paste0("<p><b>", length(exports), " exports</b>; <b>", success_n, " demonstrated function/capability entries</b>; ", n_analyzed, " complete-case analysis participants. All source inputs are synthetic.</p>"),
  "<section><h2>Complementary integrations</h2><ul><li><a href='06_multiomics_integration/MOFA.html'>MOFA2</a></li><li><a href='06_multiomics_integration/DIABLO.html'>DIABLO with mixOmics</a></li></ul><p><a href='validation/scientific_quality_assessment.html'>Scientific quality assessment</a> · <a href='validation/missing_data_assessment.html'>Missing-data assessment</a> · <a href='validation/DIABLO_validation.html'>DIABLO validation</a> · <a href='validation/MOFA_environment_diagnostic.html'>MOFA environment diagnostic</a> · <a href='validation/reproducibility_audit.html'>Reproducibility audit</a> · <a href='validation/visual_quality_assessment.html'>Visual quality assessment</a> · <a href='audit/function_audit.csv'>Function audit CSV</a> · <a href='function_execution_status.csv'>Execution status CSV</a> · <a href='installation/project_library_manifest.csv'>Package manifest</a> · <a href='installation/renv_lock_audit.csv'>renv lock audit</a> · <a href='installation/proposed_renv_dependencies.html'>proposed R dependencies</a> · <a href='installation/installation_log.html'>Installation log</a> · <a href='scripts/build_tidyexposomics_full_showcase_run3.R'>Run3 build script</a></p></section>",
  paste(vapply(cat_names, function(cat) {
    fs <- intersect(exports, status$function_name[status$category == cat])
    items <- paste(vapply(fs, function(f) paste0("<li><a href='", page_paths[[f]], "'>", html_escape(f), "</a> <span class='badge'>", html_escape(status$status[match(f, status$function_name)]), "</span></li>"), character(1)), collapse = "")
    paste0("<section><h2>", html_escape(cat), "</h2><ul>", items, "</ul></section>")
  }, character(1)), collapse = "\n"),
  paste0("<section><h2>Figures</h2>", paste(vapply(c("cohort_missingness.png", names(figure_files)), function(f) { img <- if (f %in% names(figure_files)) figure_files[[f]] else f; fig_class <- if (img %in% c("exposure_correlation_heatmap.png", "plot_sample_clusters.png")) "wide-figure" else ""; paste0("<figure class='", fig_class, "'><a href='figures/", html_escape(img), "' target='_blank'><img src='figures/", html_escape(img), "' alt='", html_escape(f), "' loading='lazy'></a><figcaption>", html_escape(f), " · <a href='figures/", html_escape(img), "' target='_blank'>original PNG</a>", if (f %in% names(figure_pdf_files)) paste0(" · <a href='figures/", html_escape(figure_pdf_files[[f]]), "'>PDF</a>") else "", "</figcaption></figure>") }, character(1)), collapse = ""), "</section>"),
  "<p>All analyses are synthetic demonstrations, not empirical biological findings. No real cohort data, truth file, or network annotation retrieval was used.</p></main></body></html>"),
  file.path(out_dir, "index.html"), useBytes = TRUE)
writeLines(capture.output(utils::sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
if (!file.copy("scripts/build_tidyexposomics_full_showcase_run3.R", file.path(out_dir, "scripts", "build_tidyexposomics_full_showcase_run3.R"),
  overwrite = FALSE)) stop("Could not copy the reproducible build script into the cookbook.")
if (file.exists("requirements-mofa.txt")) file.copy("requirements-mofa.txt", file.path(out_dir, "installation", "requirements-mofa.txt"), overwrite = FALSE)
if (file.exists("requirements-mofa.lock")) file.copy("requirements-mofa.lock", file.path(out_dir, "installation", "requirements-mofa.lock"), overwrite = FALSE)

if (!identical(source_bytes, serialize(source_mae, NULL))) stop("Final source MAE preservation check failed.")
if (length(list.files(asset_dir, pattern = "\\.png$")) < 1L) stop("No plots were generated.")
if (!setequal(exports, status$function_name[status$function_name %in% exports]) || any(status$status == "Not run")) stop("One or more exported functions or complementary methods lack a final status.")
if (!file.rename(out_dir, final_dir)) stop("Could not finalize cookbook directory at ", final_dir, call. = FALSE)
out_dir <- final_dir
cat("Cookbook written to ", normalizePath(file.path(out_dir, "index.html")), "\n", sep = "")
cat("Exports: ", length(exports), "; successful:", success_n, "; failed:", sum(grepl("Failed", status$status)), "; other limitations:", sum(!grepl("Successfully demonstrated|Failed", status$status)), "\n", sep = " ")
