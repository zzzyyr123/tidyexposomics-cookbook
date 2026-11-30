# Data ingestion helpers for the research workbench.

.ingestion_abort <- function(code, message, details = list()) {
  condition <- structure(
    c(list(message = message, call = NULL, code = code, details = details),
      list()),
    class = c("workbench_ingestion_error", "error", "condition")
  )
  stop(condition)
}

.ingestion_warning <- function(code, message, details = list()) {
  structure(list(code = code, message = message, details = details),
            class = "workbench_ingestion_warning")
}

.empty_ingestion_warnings <- function() {
  list()
}

.ingestion_result <- function(mae, summary, warnings, provenance) {
  structure(list(mae = mae, summary = summary, warnings = warnings,
                 provenance = provenance),
            class = "workbench_ingestion_result")
}

.check_mae <- function(x, source) {
  if (!methods::is(x, "MultiAssayExperiment")) {
    .ingestion_abort("UNSUPPORTED_OBJECT",
                     paste0("Input does not contain a MultiAssayExperiment: ", source),
                     list(source = source, class = class(x)))
  }
  tryCatch(
    methods::validObject(x),
    error = function(e) .ingestion_abort(
      "INVALID_MAE", paste0("MultiAssayExperiment is invalid: ", conditionMessage(e)),
      list(source = source, parent_message = conditionMessage(e))
    )
  )
  invisible(x)
}

.mae_summary <- function(mae) {
  exps <- MultiAssayExperiment::experiments(mae)
  experiment_summary <- lapply(seq_along(exps), function(i) {
    experiment <- exps[[i]]
    data.frame(
      experiment = names(exps)[i],
      n_features = nrow(experiment),
      n_assay_samples = ncol(experiment),
      n_missing = sum(is.na(SummarizedExperiment::assay(experiment))),
      stringsAsFactors = FALSE
    )
  })
  experiment_summary <- if (length(experiment_summary)) do.call(rbind, experiment_summary) else
    data.frame(experiment = character(), n_features = integer(),
               n_assay_samples = integer(), n_missing = integer())
  list(
    format = "MultiAssayExperiment RDS",
    n_primary_samples = nrow(SummarizedExperiment::colData(mae)),
    primary_sample_ids = rownames(SummarizedExperiment::colData(mae)),
    experiment_names = names(exps),
    experiments = experiment_summary,
    metadata_columns = colnames(SummarizedExperiment::colData(mae)),
    alignment = data.frame(experiment = names(exps), n_mapped = vapply(
      names(exps), function(nm) sum(as.character(MultiAssayExperiment::sampleMap(mae)$assay) == nm),
      integer(1)), stringsAsFactors = FALSE),
    exclusions = character()
  )
}

#' Ingest and validate an existing MultiAssayExperiment RDS file
#'
#' The serialized object is returned unchanged after class and S4 validity
#' checks. Ingestion never modifies or rewrites the source file.
#' @param path Path to an RDS file containing a MultiAssayExperiment.
#' @return A workbench_ingestion_result with `mae`, `summary`, `warnings`, and
#'   `provenance` fields.
ingest_mae_rds <- function(path) {
  if (length(path) != 1L || is.na(path) || !file.exists(path) || dir.exists(path)) {
    .ingestion_abort("INVALID_PATH", "RDS input path must name an existing file.",
                     list(path = path))
  }
  object <- tryCatch(readRDS(path), error = function(e) .ingestion_abort(
    "RDS_READ_ERROR", paste0("Could not read RDS input: ", conditionMessage(e)),
    list(path = normalizePath(path, mustWork = FALSE), parent_message = conditionMessage(e))
  ))
  .check_mae(object, path)
  .ingestion_result(
    object,
    .mae_summary(object),
    .empty_ingestion_warnings(),
    list(format = "rds", path = normalizePath(path, mustWork = TRUE),
         basename = basename(path), size_bytes = unname(file.info(path)$size))
  )
}

.read_ingestion_csv <- function(path, table_name) {
  tryCatch(
    utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE,
                    na.strings = c("", "NA"), strip.white = FALSE),
    error = function(e) .ingestion_abort(
      "CSV_READ_ERROR", paste0("Could not read ", table_name, ": ", conditionMessage(e)),
      list(path = path, parent_message = conditionMessage(e))
    )
  )
}

.validate_table_ids <- function(table, table_name, id_col) {
  if (!id_col %in% names(table)) {
    .ingestion_abort("MISSING_ID_COLUMN", paste0(table_name, " has no `", id_col, "` column."),
                     list(table = table_name, id_column = id_col, columns = names(table)))
  }
  ids <- as.character(table[[id_col]])
  missing <- which(is.na(ids))
  blank <- which(!is.na(ids) & !nzchar(trimws(ids)))
  if (length(missing) || length(blank)) {
    .ingestion_abort("INVALID_ID", paste0(table_name, " contains missing or blank participant IDs."),
                     list(table = table_name, missing_rows = missing, blank_rows = blank))
  }
  duplicate <- unique(ids[duplicated(ids)])
  if (length(duplicate)) {
    .ingestion_abort("DUPLICATE_ID", paste0(table_name, " contains duplicate participant IDs."),
                     list(table = table_name, duplicate_ids = duplicate))
  }
  ids
}

.align_table <- function(table, table_name, target_ids, id_col) {
  ids <- .validate_table_ids(table, table_name, id_col)
  missing_from_table <- setdiff(target_ids, ids)
  extra_in_table <- setdiff(ids, target_ids)
  if (length(missing_from_table) || length(extra_in_table)) {
    .ingestion_abort("UNMATCHED_IDS", paste0(table_name, " participant IDs do not match sample metadata."),
                     list(table = table_name, missing_ids = missing_from_table,
                          unmatched_ids = extra_in_table))
  }
  order <- match(target_ids, ids)
  aligned <- table[order, , drop = FALSE]
  list(data = aligned, ids = ids, reordered = !identical(order, seq_along(order)))
}

.same_values <- function(x, y) {
  isTRUE(all.equal(x, y, check.attributes = FALSE))
}

.csv_ingestion_summary <- function(metadata, assay_tables, alignments, id_col) {
  assay_summary <- lapply(names(assay_tables), function(nm) {
    mat <- assay_tables[[nm]]
    data.frame(experiment = nm, n_features = nrow(mat), n_assay_samples = ncol(mat),
               n_missing = sum(is.na(mat)), stringsAsFactors = FALSE)
  })
  list(
    format = "synthetic analysis CSV directory",
    n_primary_samples = nrow(metadata),
    primary_sample_ids = rownames(metadata),
    experiment_names = names(assay_tables),
    experiments = do.call(rbind, assay_summary),
    metadata_columns = setdiff(colnames(metadata), id_col),
    phenotype_columns = character(),
    alignment = do.call(rbind, lapply(names(alignments), function(nm) {
      a <- alignments[[nm]]
      data.frame(table = nm, input_participants = length(a$ids), matched = length(a$ids),
                 reordered = a$reordered, excluded = 0L, unmatched = 0L,
                 stringsAsFactors = FALSE)
    })),
    exclusions = character()
  )
}

#' Ingest the documented synthetic participant-level CSV export
#'
#' The CSV export uses participant rows. The returned SummarizedExperiments use
#' feature rows and participant columns. `sample_metadata.csv` defines primary
#' sample order; every other table is matched by ID and must have exactly the
#' same unique, nonblank ID set. The duplicated health phenotype export is
#' checked against the phenotype columns embedded in sample metadata.
#' @param directory Directory containing exactly the six supported analysis
#'   CSV inputs. The truth directory/file is never read.
#' @param id_col Participant identifier column, default `participant_id`.
#' @return A workbench_ingestion_result.
ingest_synthetic_csv <- function(directory, id_col = "participant_id") {
  if (length(directory) != 1L || is.na(directory) || !dir.exists(directory)) {
    .ingestion_abort("INVALID_PATH", "CSV input must be an existing directory.",
                     list(directory = directory))
  }
  filenames <- c(
    metadata = "sample_metadata.csv",
    phenotype = "health_phenotypes.csv",
    environmental_exposures = "environmental_exposures.csv",
    immune_features = "immune_features.csv",
    metabolomic_features = "metabolomic_features.csv",
    transcriptomic_features = "transcriptomic_features.csv"
  )
  paths <- file.path(directory, unname(filenames))
  names(paths) <- names(filenames)
  absent <- paths[!file.exists(paths)]
  if (length(absent)) {
    .ingestion_abort("MISSING_INPUT_FILE", "One or more required CSV input files are missing.",
                     list(missing_files = normalizePath(absent, mustWork = FALSE)))
  }
  tables <- lapply(seq_along(paths), function(i) .read_ingestion_csv(paths[i], names(paths)[i]))
  names(tables) <- names(paths)

  metadata_ids <- .validate_table_ids(tables$metadata, "sample_metadata.csv", id_col)
  if (!length(metadata_ids)) {
    .ingestion_abort("EMPTY_COHORT", "sample_metadata.csv contains no participants.", list())
  }
  phenotype_ids <- .validate_table_ids(tables$phenotype, "health_phenotypes.csv", id_col)
  phenotype <- .align_table(tables$phenotype, "health_phenotypes.csv", metadata_ids, id_col)
  phenotype_cols <- setdiff(names(tables$phenotype), id_col)
  metadata_phenotypes <- setdiff(phenotype_cols, id_col)
  absent_phenotypes <- setdiff(phenotype_cols, names(tables$metadata))
  if (length(absent_phenotypes)) {
    .ingestion_abort("PHENOTYPE_COLUMNS_MISSING", "Phenotype columns are absent from sample metadata.",
                     list(columns = absent_phenotypes))
  }
  for (nm in phenotype_cols) {
    if (!.same_values(tables$metadata[[nm]], phenotype$data[[nm]])) {
      .ingestion_abort("PHENOTYPE_MISMATCH", paste0("Phenotype values disagree between exports: ", nm),
                       list(column = nm, table = "health_phenotypes.csv"))
    }
  }

  metadata <- tables$metadata
  rownames(metadata) <- metadata_ids
  metadata[[id_col]] <- NULL
  metadata_df <- S4Vectors::DataFrame(metadata, check.names = FALSE)
  rownames(metadata_df) <- metadata_ids

  assays <- list()
  alignments <- list(metadata = list(ids = metadata_ids, reordered = FALSE), phenotype = phenotype)
  for (nm in names(filenames)[-(1:2)]) {
    table <- tables[[nm]]
    aligned <- .align_table(table, filenames[[nm]], metadata_ids, id_col)
    alignments[[nm]] <- aligned
    feature_idx <- which(names(aligned$data) != id_col)
    feature_names <- names(aligned$data)[feature_idx]
    if (!length(feature_idx)) {
      .ingestion_abort("NO_FEATURES", paste0(filenames[[nm]], " has no feature columns."),
                       list(table = filenames[[nm]]))
    }
    feature_table <- aligned$data[, feature_idx, drop = FALSE]
    bad <- names(feature_table)[!vapply(feature_table, function(x) is.numeric(x) ||
      (is.logical(x) && all(is.na(x))), logical(1))]
    if (length(bad)) {
      .ingestion_abort("NON_NUMERIC_ASSAY", paste0(filenames[[nm]], " contains nonnumeric assay columns."),
                       list(table = filenames[[nm]], columns = bad))
    }
    for (feature in names(feature_table)) {
      if (is.logical(feature_table[[feature]])) feature_table[[feature]] <- as.numeric(feature_table[[feature]])
    }
    matrix <- as.matrix(feature_table)
    storage.mode(matrix) <- "double"
    rownames(matrix) <- metadata_ids
    matrix <- t(matrix)
    colnames(matrix) <- metadata_ids
    rownames(matrix) <- feature_names
    assays[[nm]] <- matrix
  }

  experiments <- lapply(names(assays), function(nm) {
    SummarizedExperiment::SummarizedExperiment(
      assays = S4Vectors::SimpleList(values = assays[[nm]]),
      colData = metadata_df
    )
  })
  names(experiments) <- names(assays)
  mae <- MultiAssayExperiment::MultiAssayExperiment(
    experiments = experiments,
    colData = metadata_df
  )
  tryCatch(methods::validObject(mae), error = function(e) .ingestion_abort(
    "INVALID_CONSTRUCTED_MAE", paste0("Constructed MultiAssayExperiment is invalid: ", conditionMessage(e)),
    list(parent_message = conditionMessage(e))))

  summary <- .csv_ingestion_summary(metadata, assays, alignments, id_col)
  summary$phenotype_columns <- phenotype_cols
  warnings <- list()
  reordered_tables <- names(alignments)[vapply(alignments, `[[`, logical(1), "reordered")]
  if (length(reordered_tables)) {
    warnings <- list(.ingestion_warning("ROWS_REORDERED",
      "Input table rows were reordered to match sample_metadata.csv participant order.",
      list(tables = reordered_tables)))
  }
  .ingestion_result(
    mae, summary, warnings,
    list(format = "synthetic analysis CSV directory",
         directory = normalizePath(directory, mustWork = TRUE),
         files = normalizePath(paths, mustWork = TRUE), id_column = id_col)
  )
}

#' Dispatch ingestion by explicitly selected supported format
#' @param path RDS file or CSV analysis directory.
#' @param format One of `rds` or `synthetic_csv`.
#' @param ... Passed to the selected ingestion function.
#' @return A workbench_ingestion_result.
ingest_data <- function(path, format = c("rds", "synthetic_csv"), ...) {
  format <- match.arg(format)
  if (format == "rds") ingest_mae_rds(path) else ingest_synthetic_csv(path, ...)
}
