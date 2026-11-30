# Tidyexposomics adapter and basic exposure-outcome workflow.

.analysis_abort <- function(code, message, details = list()) {
  stop(structure(list(message = message, call = NULL, code = code, details = details),
                 class = c("workbench_analysis_error", "error", "condition")))
}

.analysis_validate_names <- function(x, label) {
  if (!is.character(x) || !length(x) || anyNA(x) || any(!nzchar(trimws(x))) ||
      anyDuplicated(x)) .analysis_abort("INVALID_CONFIG", paste(label, "must be unique nonblank names."))
}

#' Build a temporary tidyexposomics exposure view from a workbench MAE
#' @param mae Valid MultiAssayExperiment from ingestion or another source.
#' @param exposure_experiment Experiment containing exposure features.
#' @param exposure_features Exposure feature row names to analyze.
#' @param outcomes Participant-level variables in colData.
#' @param covariates Optional participant-level adjustment variables.
#' @param missing_data Either fail on missing values or use global complete cases.
#' @return A traceable adapter result containing a new exposure-only MAE.
prepare_tidyexposomics_view <- function(mae, exposure_experiment,
                                        exposure_features, outcomes,
                                        covariates = NULL,
                                        missing_data = c("error", "complete_case")) {
  missing_data <- match.arg(missing_data)
  if (!methods::is(mae, "MultiAssayExperiment"))
    .analysis_abort("INVALID_OBJECT", "`mae` must be a MultiAssayExperiment.")
  tryCatch(methods::validObject(mae), error = function(e)
    .analysis_abort("INVALID_OBJECT", paste("Invalid MAE:", conditionMessage(e))))
  exps <- MultiAssayExperiment::experiments(mae)
  if (length(exposure_experiment) != 1L || is.na(exposure_experiment) ||
      !exposure_experiment %in% names(exps))
    .analysis_abort("UNKNOWN_EXPERIMENT", "Exposure experiment was not found.", list(available = names(exps)))
  .analysis_validate_names(exposure_features, "exposure_features")
  .analysis_validate_names(outcomes, "outcomes")
  if (!is.null(covariates)) .analysis_validate_names(covariates, "covariates")
  overlap <- intersect(exposure_features, c(outcomes, covariates))
  if (length(overlap)) .analysis_abort("DUPLICATE_VARIABLE_ROLE", "A variable cannot be both exposure and outcome/covariate.", list(variables = overlap))
  cd <- as.data.frame(SummarizedExperiment::colData(mae))
  ids <- rownames(cd)
  if (is.null(ids) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids))
    .analysis_abort("INVALID_PRIMARY_IDS", "MAE colData must have unique, nonblank participant row names.")
  absent <- setdiff(c(outcomes, covariates), names(cd))
  if (length(absent)) .analysis_abort("UNKNOWN_METADATA", "Requested outcomes/covariates are absent from colData.", list(variables = absent))
  se <- exps[[exposure_experiment]]
  mat <- tryCatch(as.matrix(SummarizedExperiment::assay(se)), error = function(e)
    .analysis_abort("ASSAY_READ_ERROR", conditionMessage(e)))
  if (is.null(rownames(mat)) || anyDuplicated(rownames(mat)))
    .analysis_abort("INVALID_FEATURE_NAMES", "Exposure assay must have unique feature row names.")
  absent_features <- setdiff(exposure_features, rownames(mat))
  if (length(absent_features)) .analysis_abort("UNKNOWN_FEATURE", "Requested exposure features are absent from the assay.", list(features = absent_features))
  if (!is.numeric(mat[exposure_features, , drop = FALSE]))
    .analysis_abort("NONNUMERIC_EXPOSURE", "Selected exposure assay features must be numeric.")

  sm <- as.data.frame(MultiAssayExperiment::sampleMap(mae))
  sm$assay <- as.character(sm$assay); sm$primary <- as.character(sm$primary); sm$colname <- as.character(sm$colname)
  sm <- sm[sm$assay == exposure_experiment, , drop = FALSE]
  valid_cols <- colnames(mat)
  bad_map <- sm[is.na(sm$colname) | !sm$colname %in% valid_cols, , drop = FALSE]
  if (nrow(bad_map)) .analysis_abort("INVALID_SAMPLE_MAP", "Exposure sampleMap contains nonexistent assay columns.", list(rows = bad_map))
  sm <- sm[sm$primary %in% ids, , drop = FALSE]
  if (anyDuplicated(sm$primary)) .analysis_abort("AMBIGUOUS_SAMPLE_MAP", "Multiple exposure assay columns map to the same participant.")
  feature_mat <- matrix(NA_real_, nrow = length(ids), ncol = length(exposure_features),
                        dimnames = list(ids, exposure_features))
  map_idx <- match(ids, sm$primary)
  mapped <- !is.na(map_idx)
  assay_idx <- match(sm$colname[map_idx[mapped]], colnames(mat))
  feature_mat[mapped, ] <- t(mat[exposure_features, assay_idx, drop = FALSE])
  data <- cbind(cd[, c(outcomes, covariates), drop = FALSE], as.data.frame(feature_mat, check.names = FALSE))
  data <- data[, c(outcomes, covariates, exposure_features), drop = FALSE]
  missing_cols <- names(data)[vapply(data, anyNA, logical(1))]
  excluded_ids <- character()
  if (length(missing_cols)) {
    if (missing_data == "error") .analysis_abort("MISSING_DATA", "Requested analysis variables contain missing values.", list(columns = missing_cols, n_missing = vapply(data[missing_cols], function(z) sum(is.na(z)), integer(1))))
    keep <- stats::complete.cases(data)
    excluded_ids <- ids[!keep]
    data <- data[keep, , drop = FALSE]
  }
  if (nrow(data) < 3L) .analysis_abort("INSUFFICIENT_SAMPLES", "Fewer than three participants remain for analysis.")
  codebook <- data.frame(variable = exposure_features, category = "environmental_exposure", stringsAsFactors = FALSE)
  before <- serialize(mae, NULL)
  view <- tryCatch(tidyexposomics::create_exposomicset(codebook = codebook, exposure = data), error = function(e)
    .analysis_abort("ADAPTER_FAILED", paste("Could not construct tidyexposomics view:", conditionMessage(e))))
  methods::validObject(view)
  structure(list(mae = view, source_mae = mae,
    provenance = list(exposure_experiment = exposure_experiment, exposure_features = exposure_features,
      outcomes = outcomes, covariates = covariates, participant_ids = rownames(data),
      mapped_participants = ids[mapped], unmapped_participants = ids[!mapped],
      excluded_participants = excluded_ids, missing_data = missing_data,
      source_preserved = identical(before, serialize(mae, NULL))),
    preprocessing = list(
      operation = "identity", parameters = list(transform = NULL, imputation = NULL,
        normalization = NULL, outlier_removal = FALSE), modified = FALSE,
      input = mae, output = mae, warnings = character(),
      sample_selection = list(operation = if (missing_data == "complete_case") "complete_case" else "none",
        parameters = list(policy = missing_data, variables = c(outcomes, covariates, exposure_features)),
        modified = length(excluded_ids) > 0L, input = mae, output = view,
        excluded_participants = excluded_ids, warnings = character()))
    ), class = c("workbench_tidyexposomics_view", "list"))
}

#' Run tidyexposomics GLM exposure-outcome association models
#' @param adapter_result Result from prepare_tidyexposomics_view().
#' @param family `gaussian` or `binomial` (no automatic substitution).
#' @param correction_method Method passed to stats::p.adjust by tidyexposomics.
#' @return Native tidyexposomics results per outcome and reproducible config.
run_tidyexposomics_analysis <- function(adapter_result, method = "run_association",
                                        family = "gaussian", correction_method = "fdr") {
  if (!inherits(adapter_result, "workbench_tidyexposomics_view"))
    .analysis_abort("INVALID_ADAPTER", "Expected a workbench_tidyexposomics_view.")
  if (length(method) != 1L || is.na(method) || method != "run_association")
    .analysis_abort("UNSUPPORTED_METHOD", "Only tidyexposomics run_association is currently supported; no alternative is substituted.", list(requested = method))
  if (length(family) != 1L || is.na(family) || !family %in% c("gaussian", "binomial"))
    .analysis_abort("UNSUPPORTED_FAMILY", "family must be gaussian or binomial; no alternative model is substituted.")
  methods <- stats::p.adjust.methods
  if (length(correction_method) != 1L || is.na(correction_method) || !correction_method %in% methods)
    .analysis_abort("INVALID_CORRECTION", "Unsupported multiple-testing correction method.", list(available = methods))
  view <- adapter_result$mae
  outcomes <- adapter_result$provenance$outcomes
  features <- adapter_result$provenance$exposure_features
  covariates <- adapter_result$provenance$covariates
  results <- setNames(vector("list", length(outcomes)), outcomes)
  messages <- warnings <- character()
  for (outcome in outcomes) {
    one_view <- unserialize(serialize(view, NULL))
    got <- withCallingHandlers(tryCatch(tidyexposomics::run_association(
      one_view, outcome = outcome, source = "exposures", covariates = covariates,
      feature_set = features, family = family, correction_method = correction_method,
      action = "get"), error = function(e) .analysis_abort("ANALYSIS_FAILED",
        paste0("tidyexposomics failed for outcome '", outcome, "': ", conditionMessage(e)),
        list(outcome = outcome))),
      warning = function(w) { warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning") },
      message = function(m) { messages <<- c(messages, conditionMessage(m)); invokeRestart("muffleMessage") })
    if (!is.data.frame(got$results_df) || !nrow(got$results_df))
      .analysis_abort("NO_MODEL_RESULTS", paste0("tidyexposomics returned no association rows for '", outcome, "'."), list(outcome = outcome))
    got$results_df$outcome <- outcome
    results[[outcome]] <- got$results_df
  }
  all_results <- do.call(rbind, results)
  rownames(all_results) <- NULL
  all_results$family <- family
  attr(all_results, "model_data_rows") <- nrow(MultiAssayExperiment::colData(view))
  structure(list(results = results, results_df = all_results, adapter = adapter_result,
    method = paste0("tidyexposomics::", method, "(source='exposures', action='get')"),
    method_id = method,
    family = family, correction_method = correction_method,
    warnings = warnings, messages = unique(messages)), class = c("workbench_tidyexposomics_analysis", "list"))
}

#' Plot tidyexposomics association coefficients with ggplot2
plot_tidyexposomics_associations <- function(analysis_result, output_file = NULL, top_n = 20L) {
  if (!inherits(analysis_result, "workbench_tidyexposomics_analysis")) .analysis_abort("INVALID_ANALYSIS", "Expected a workbench_tidyexposomics_analysis.")
  if (!requireNamespace("ggplot2", quietly = TRUE)) .analysis_abort("MISSING_VISUALIZATION_DEPENDENCY", "ggplot2 is required for association plotting.")
  dat <- analysis_result$results_df
  dat$ci_low <- dat$estimate - 1.96 * dat$std.error
  dat$ci_high <- dat$estimate + 1.96 * dat$std.error
  dat <- do.call(rbind, lapply(split(dat, dat$outcome), function(d) {
    d <- d[order(d$p_adjust, d$p.value), , drop = FALSE]
    head(d, as.integer(top_n))
  }))
  dat$term <- factor(dat$term, levels = rev(unique(dat$term)))
  x_label <- if (analysis_result$family == "binomial")
    "Log-odds coefficient per SD of numeric predictor" else
    "Outcome units per SD of numeric predictor"
  p <- ggplot2::ggplot(dat, ggplot2::aes(x = estimate, y = term, color = p_adjust < 0.05)) +
    ggplot2::geom_vline(xintercept = 0, color = "grey70", linetype = 2) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = ci_low, xmax = ci_high), width = .2, orientation = "y") +
    ggplot2::geom_point(size = 2) + ggplot2::facet_wrap(~outcome, scales = "free_y") +
    ggplot2::scale_color_manual(values = c(`TRUE` = "#B23A48", `FALSE` = "#34699A"), name = "Adjusted p < 0.05") +
    ggplot2::labs(x = x_label, y = NULL,
      title = "Environmental exposure associations",
      subtitle = paste0("95% normal-approximation Wald intervals on the ", analysis_result$family, " model scale; tidyexposomics estimates")) +
    ggplot2::theme_minimal(base_size = 11) + ggplot2::theme(legend.position = "bottom")
  if (!is.null(output_file)) {
    if (file.exists(output_file)) .analysis_abort("OUTPUT_EXISTS", "Refusing to overwrite an existing plot.", list(path = output_file))
    ggplot2::ggsave(output_file, p, width = 9, height = max(5, 0.22 * nrow(dat)), dpi = 300)
  }
  p
}

#' Write association CSV and Markdown summary without overwriting files
write_tidyexposomics_report <- function(analysis_result, output_dir) {
  if (dir.exists(output_dir) && length(list.files(output_dir, all.files = TRUE, no.. = TRUE)))
    .analysis_abort("OUTPUT_NOT_EMPTY", "Analysis output directory must be empty.", list(path = output_dir))
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  targets <- file.path(output_dir, c("associations.csv", "analysis_report.md", "associations.png"))
  if (any(file.exists(targets))) .analysis_abort("OUTPUT_EXISTS", "Refusing to overwrite analysis outputs.", list(paths = targets[file.exists(targets)]))
  plot_tidyexposomics_associations(analysis_result, targets[[3L]])
  utils::write.csv(analysis_result$results_df, targets[[1L]], row.names = FALSE)
  pr <- analysis_result$adapter$provenance
  result_view <- analysis_result$results_df[, intersect(c("outcome", "term", "estimate", "std.error", "statistic", "p.value", "p_adjust"), names(analysis_result$results_df)), drop = FALSE]
  result_view[] <- lapply(result_view, function(x) {
    if (is.numeric(x)) return(format(signif(x, 5), scientific = TRUE, trim = TRUE))
    x <- gsub("|", "/", as.character(x), fixed = TRUE)
    x <- gsub("\r", " ", x, fixed = TRUE)
    gsub("\n", " ", x, fixed = TRUE)
  })
  md_table <- c(paste0("| ", paste(names(result_view), collapse = " | "), " |"),
    paste0("|", paste(rep(" --- ", ncol(result_view)), collapse = "|"), "|"),
    apply(result_view, 1L, function(row) paste0("| ", paste(row, collapse = " | "), " |")))
  package_version <- as.character(utils::packageVersion("tidyexposomics"))
  lines <- c("# Tidyexposomics association analysis", "",
    paste0("- Engine: `", analysis_result$method, "`"),
    paste0("- Model family: `", analysis_result$family, "`"),
    paste0("- tidyexposomics version: `", package_version, "`; R: `", getRversion(), "`"),
    paste0("- Exposure experiment: `", pr$exposure_experiment, "`"),
    paste0("- Exposure features: ", length(pr$exposure_features)),
    paste0("- Outcomes: ", paste(pr$outcomes, collapse = ", ")),
    paste0("- Covariates: ", if (length(pr$covariates)) paste(pr$covariates, collapse = ", ") else "none"),
    paste0("- Participants analyzed: ", length(pr$participant_ids)),
    paste0("- Participants excluded by complete-case rule: ", length(pr$excluded_participants)),
    paste0("- Missing-data policy: `", pr$missing_data, "` (no imputation)"),
    paste0("- Multiple-testing correction: `", analysis_result$correction_method, "`, applied per outcome by tidyexposomics."),
    "- Numeric predictors (including selected exposures and numeric covariates) are standardized internally by tidyexposomics; categorical covariates remain categorical.",
    "- No exposure transformation, normalization, imputation, or outlier removal was applied.",
    "- The source MAE is preserved; the package received a temporary exposure-only analysis view.",
    "", "## Results", "", md_table, "",
    "Plot intervals are normal approximations from the package-reported coefficient standard errors.", "")
  writeLines(lines, targets[[2L]], useBytes = TRUE)
  normalizePath(targets, mustWork = TRUE)
}
