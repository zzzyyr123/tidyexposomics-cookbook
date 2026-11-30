# Synthetic exposomics cohort generator v0.1.
# All generated records are artificial and are not derived from participant data.

.synthetic_z <- function(x) {
  x <- as.numeric(x)
  center <- mean(x)
  spread <- stats::sd(x)
  if (!is.finite(spread) || spread == 0) return(rep(0, length(x)))
  (x - center) / spread
}

.synthetic_feature_matrix <- function(n_features, participant_ids, feature_names) {
  matrix(0, nrow = n_features, ncol = length(participant_ids),
         dimnames = list(feature_names, participant_ids))
}

.synthetic_apply_edges <- function(target, source, edges) {
  if (!nrow(edges)) return(target)
  for (i in seq_len(nrow(edges))) {
    target_feature <- edges$target_feature[[i]]
    source_feature <- edges$source_feature[[i]]
    target[target_feature, ] <- target[target_feature, ] +
      edges$effect_size[[i]] * source[source_feature, ]
  }
  target
}

.synthetic_relationship_table <- function() {
  make_edges <- function(source_assay, source_feature, target_assay, target_feature,
                         effect_size, relationship, effect_scale = "latent standardized linear") {
    data.frame(
      source_assay = source_assay, source_feature = source_feature,
      target_assay = target_assay, target_feature = target_feature,
      relationship = relationship,
      effect_direction = ifelse(effect_size > 0, "positive", "negative"),
      effect_size = as.double(effect_size), effect_scale = effect_scale,
      stringsAsFactors = FALSE
    )
  }

  exposure_immune <- make_edges(
    "environmental_exposures",
    c("exposure_air_01", "exposure_air_02", "exposure_air_03",
      "exposure_metal_01", "exposure_metal_02", "exposure_metal_03",
      "exposure_pesticide_01", "exposure_pesticide_02", "exposure_pesticide_03",
      "exposure_consumer_chemical_01", "exposure_consumer_chemical_02",
      "exposure_consumer_chemical_03"),
    "immune_features",
    c("immune_il6", "immune_crp", "immune_il1b", "immune_tnf_alpha",
      "immune_crp", "immune_il1b", "immune_ifng", "immune_treg_activity",
      "immune_eosinophils", "immune_il10", "immune_eosinophils", "immune_tnf_alpha"),
    c(.70, .62, .42, .58, .48, .40, -.62, -.42, -.38, .55, .45, .35),
    "exposure_to_immune")

  exposure_metabolite <- make_edges(
    "environmental_exposures",
    c("exposure_consumer_chemical_01", "exposure_metal_01", "exposure_air_01",
      "exposure_pesticide_02", "exposure_consumer_chemical_02", "exposure_metal_02",
      "exposure_air_02", "exposure_pesticide_01"),
    "metabolomic_features",
    c("metabolite_001", "metabolite_002", "metabolite_003", "metabolite_004",
      "metabolite_005", "metabolite_006", "metabolite_007", "metabolite_008"),
    c(.58, .52, -.45, .48, .42, .40, .38, -.36),
    "exposure_to_metabolite")

  exposure_transcript <- make_edges(
    "environmental_exposures",
    c("exposure_air_01", "exposure_air_02", "exposure_metal_01", "exposure_metal_02",
      "exposure_pesticide_01", "exposure_pesticide_02", "exposure_consumer_chemical_01",
      "exposure_consumer_chemical_02"),
    "transcriptomic_features",
    sprintf("transcript_%03d", 1:8),
    c(.50, -.38, .46, .40, -.42, .35, .38, -.34),
    "exposure_to_transcript")

  immune_metabolite <- make_edges(
    "immune_features", c("immune_il6", "immune_crp", "immune_tnf_alpha", "immune_il10"),
    "metabolomic_features", sprintf("metabolite_%03d", 1:4),
    c(.30, .28, .25, -.24), "immune_to_metabolite")

  immune_transcript <- make_edges(
    "immune_features", c("immune_il6", "immune_ifng", "immune_treg_activity", "immune_crp"),
    "transcriptomic_features", sprintf("transcript_%03d", 9:12),
    c(.32, .30, -.26, .24), "immune_to_transcript")

  metabolite_transcript <- make_edges(
    "metabolomic_features", sprintf("metabolite_%03d", 1:4),
    "transcriptomic_features", sprintf("transcript_%03d", 13:16),
    c(.25, -.24, .22, .20), "metabolite_to_transcript")

  immune_health <- make_edges(
    "immune_features", c("immune_il6", "immune_crp", "immune_eosinophils",
                          "immune_ifng"),
    "health_phenotypes", c("health_inflammation_score", "health_inflammation_score",
                            "health_asthma", "health_infection_risk"),
    c(.55, .35, .65, -.60), "immune_to_health",
    c("standardized outcome", "standardized outcome", "log odds", "log odds"))

  molecular_health <- make_edges(
    "metabolomic_features", c("metabolite_001", "metabolite_003", "metabolite_006"),
    "health_phenotypes", c("health_metabolic_risk", "health_liver_enzyme",
                            "health_metabolic_risk"),
    c(.52, .48, .24), "metabolite_to_health")

  exposure_health <- make_edges(
    "environmental_exposures", c("exposure_air_01", "exposure_metal_01"),
    "health_phenotypes", c("health_asthma", "health_liver_enzyme"),
    c(.45, .28), "exposure_to_health", c("log odds", "standardized outcome"))

  rbind(exposure_immune, exposure_metabolite, exposure_transcript, immune_metabolite,
        immune_transcript, metabolite_transcript, immune_health, molecular_health,
        exposure_health)
}

.synthetic_covariate_relationships <- function() {
  block <- function(source, target_assay, target, beta, relationship, scale) {
    data.frame(source_assay = rep("sample_covariates", length(source)),
      source_feature = source, target_assay = rep_len(target_assay, length(source)),
      target_feature = rep_len(target, length(source)),
      relationship = rep_len(relationship, length(source)),
      effect_size = as.double(beta), effect_scale = rep_len(scale, length(source)),
      stringsAsFactors = FALSE)
  }
  rbind(
    block(c("smoking_current", "region_urban", "deprivation_index"),
          "exposure_cluster_latent", "air", c(.35, .22, .24), "covariate_confounding",
          "standardized latent predictor"),
    block(c("age", "deprivation_index", "sex_male"), "exposure_cluster_latent", "metal",
          c(.25, .26, .12), "covariate_confounding", "standardized latent predictor"),
    block(c("region_urban", "deprivation_index"), "exposure_cluster_latent", "pesticide",
          c(-.18, .16), "covariate_confounding", "standardized latent predictor"),
    block(c("bmi", "diet_quality"), "exposure_cluster_latent", "consumer_chemical",
          c(.25, .18), "covariate_confounding", "standardized latent predictor"),
    block(c("age", "sex_male", "bmi", "smoking_current"), "immune_features",
          "all_features", c(.18, .10, .15, .20), "covariate_confounding",
          "standardized linear predictor"),
    block(c("age", "bmi", "smoking_current"), "metabolomic_features", "all_features",
          c(.12, .12, .10), "covariate_confounding", "standardized linear predictor"),
    block(c("age", "sex_male", "smoking_current"), "transcriptomic_features",
          "all_features", c(.10, .08, .10), "covariate_confounding",
          "standardized linear predictor"),
    block(c("bmi", "age", "age", "smoking_current"), "health_phenotypes",
          c("health_inflammation_score", "health_inflammation_score",
            "health_infection_risk", "health_asthma"),
          c(.18, .12, .018, .50), "covariate_confounding",
          c("standardized outcome", "standardized outcome", "log odds per year", "log odds")),
    block("region_urban", "sample_covariates", "deprivation_index", -.25,
          "covariate_generation", "unstandardized latent input"),
    block("deprivation_index", "sample_covariates", "education_score", -.42,
          "covariate_generation", "unstandardized latent input"),
    block(c("age", "sex_male", "deprivation_index"), "sample_covariates", "smoking_current",
          c(.018, -.25, .30), "covariate_generation", "log odds"),
    block(c("smoking_current", "age"), "sample_covariates", "physical_activity",
          c(-.85, -.025), "covariate_generation", "unstandardized linear input"),
    block(c("deprivation_index", "physical_activity"), "sample_covariates", "diet_quality",
          c(-5, 1.5), "covariate_generation", "unstandardized linear input"),
    block(c("smoking_current", "physical_activity", "age", "sex_male"),
          "sample_covariates", "bmi", c(1.8, -.16, .035, .6),
          "covariate_generation", "unstandardized linear input")
  )
}

.synthetic_seed_scope <- function(seed, code) {
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  old_kind <- RNGkind()
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(seed)
  force(code)
}

#' Generate the v0.1 synthetic exposomics cohort
#'
#' The returned MultiAssayExperiment contains four feature-by-participant assays
#' with a common set of synthetic participant identifiers. Ground truth is a
#' separate list element and is never stored in the MAE or analysis metadata.
#'
#' @param seed One non-negative integer seed.
#' @return A list with `mae`, `sample_metadata`, `assays`, `truth`, and `seed`.
#' @export
generate_synthetic_cohort <- function(seed = 20261120L) {
  if (!is.numeric(seed) || length(seed) != 1L || is.na(seed) || !is.finite(seed) ||
      seed < 0 || seed > .Machine$integer.max || seed != floor(seed)) {
    stop("'seed' must be one non-negative integer no larger than .Machine$integer.max.",
         call. = FALSE)
  }
  seed <- as.integer(seed)

  .synthetic_seed_scope(seed, {
    n <- 1000L
    participant_ids <- sprintf("SYN%04d", seq_len(n))

    age <- as.integer(round(pmin(85, pmax(18, stats::rnorm(n, 46, 14)))))
    male <- stats::rbinom(n, 1L, .49)
    sex <- factor(ifelse(male == 1L, "male", "female"), levels = c("female", "male"))
    region_urban <- stats::rbinom(n, 1L, .68)
    region <- factor(ifelse(region_urban == 1L, "urban", "rural"),
                     levels = c("rural", "urban"))
    deprivation_index <- .synthetic_z(stats::rnorm(n) - .25 * region_urban)
    education_score <- .synthetic_z(stats::rnorm(n) - .42 * deprivation_index)
    current_smoking <- stats::rbinom(n, 1L, stats::plogis(
      -1.25 + .018 * (age - 46) - .25 * male + .30 * deprivation_index))
    smoking <- factor(ifelse(current_smoking == 1L, "current",
                             ifelse(stats::runif(n) < .48, "former", "never")),
                      levels = c("never", "former", "current"))
    alcohol_prob <- stats::plogis(-.05 - .45 * male + .012 * (age - 46))
    alcohol_use <- factor(ifelse(stats::runif(n) < alcohol_prob, "frequent",
                                 ifelse(stats::runif(n) < .55, "moderate", "none")),
                          levels = c("none", "moderate", "frequent"))
    physical_activity <- pmax(0, stats::rnorm(n, 5.5 - .85 * current_smoking -
                                                .025 * (age - 46), 1.8))
    diet_quality <- pmin(100, pmax(0, 62 - 5 * deprivation_index +
                                    1.5 * physical_activity + stats::rnorm(n, 0, 10)))
    bmi <- 26 + 1.8 * current_smoking - .16 * physical_activity +
      .035 * (age - 46) + .6 * male + stats::rnorm(n, 0, 4.1)

    covariates <- data.frame(
      age = age, sex = sex, bmi = as.double(bmi), smoking = smoking,
      alcohol_use = alcohol_use, education_score = as.double(education_score),
      physical_activity = as.double(physical_activity), diet_quality = as.double(diet_quality),
      region = region, deprivation_index = as.double(deprivation_index),
      row.names = participant_ids, check.names = FALSE
    )
    z_age <- .synthetic_z(age)
    z_bmi <- .synthetic_z(bmi)
    z_activity <- .synthetic_z(physical_activity)
    z_diet <- .synthetic_z(diet_quality)

    batch <- factor(sample(c("batch_A", "batch_B", "batch_C"), n, replace = TRUE,
                           prob = c(.40, .35, .25)),
                    levels = c("batch_A", "batch_B", "batch_C"))

    cluster_names <- c("air", "metal", "pesticide", "consumer_chemical")
    exposure_names <- c(
      unlist(lapply(cluster_names, function(cluster) sprintf("exposure_%s_%02d", cluster, 1:8))),
      sprintf("null_exposure_%02d", 1:8)
    )
    exposures <- .synthetic_feature_matrix(40L, participant_ids, exposure_names)
    urban <- as.numeric(region == "urban")
    smoke <- as.numeric(smoking == "current")
    latent <- list(
      air = .synthetic_z(.35 * smoke + .22 * urban + .24 * deprivation_index + stats::rnorm(n)),
      metal = .synthetic_z(.25 * z_age + .26 * deprivation_index + .12 * male + stats::rnorm(n)),
      pesticide = .synthetic_z(-.18 * urban + .16 * deprivation_index + stats::rnorm(n)),
      consumer_chemical = .synthetic_z(.25 * z_bmi + .18 * z_diet + stats::rnorm(n))
    )
    for (cluster in cluster_names) {
      for (j in seq_len(8L)) {
        feature <- sprintf("exposure_%s_%02d", cluster, j)
        value <- .80 * latent[[cluster]] + stats::rnorm(n, sd = .62)
        if (j %in% c(3L, 7L)) value <- exp(.48 * value)
        exposures[feature, ] <- .synthetic_z(value)
      }
    }
    null_exposure_names <- sprintf("null_exposure_%02d", 1:8)
    for (i in seq_along(null_exposure_names)) {
      exposures[null_exposure_names[[i]], ] <- .synthetic_z(
        stats::rnorm(n) + .10 * z_age + .08 * deprivation_index)
    }

    immune_names <- c("immune_il6", "immune_crp", "immune_il1b", "immune_tnf_alpha",
                      "immune_il10", "immune_ifng", "immune_treg_activity",
                      "immune_eosinophils", sprintf("immune_marker_%03d", 9:30))
    metabolite_names <- sprintf("metabolite_%03d", 1:100)
    transcript_names <- sprintf("transcript_%03d", 1:200)
    immune <- .synthetic_feature_matrix(30L, participant_ids, immune_names)
    metabolomics <- .synthetic_feature_matrix(100L, participant_ids, metabolite_names)
    transcriptomics <- .synthetic_feature_matrix(200L, participant_ids, transcript_names)

    for (i in seq_len(nrow(immune))) {
      immune[i, ] <- .18 * z_age + .10 * male + .15 * z_bmi +
        .20 * smoke + stats::rnorm(n, sd = .82)
    }
    immune <- .synthetic_apply_edges(immune, exposures,
      subset(.synthetic_relationship_table(), target_assay == "immune_features" &
               source_assay == "environmental_exposures"))
    immune["immune_il6", ] <- .synthetic_z(exp(.35 * immune["immune_il6", ]))
    immune["immune_crp", ] <- .synthetic_z(exp(.30 * immune["immune_crp", ]))

    for (i in seq_len(nrow(metabolomics))) {
      metabolomics[i, ] <- .12 * z_age + .12 * z_bmi + .10 * smoke +
        stats::rnorm(n, sd = .90)
    }
    metabolomics <- .synthetic_apply_edges(metabolomics, exposures,
      subset(.synthetic_relationship_table(), target_assay == "metabolomic_features" &
               source_assay == "environmental_exposures"))
    metabolomics <- .synthetic_apply_edges(metabolomics, immune,
      subset(.synthetic_relationship_table(), target_assay == "metabolomic_features" &
               source_assay == "immune_features"))
    for (feature in metabolite_names[1:15]) {
      metabolomics[feature, ] <- .synthetic_z(exp(.38 * metabolomics[feature, ]))
    }

    for (i in seq_len(nrow(transcriptomics))) {
      residual <- if (i <= 20L) stats::rt(n, df = 5) / sqrt(5 / 3) else stats::rnorm(n)
      transcriptomics[i, ] <- .10 * z_age + .08 * male + .10 * smoke + residual
    }
    transcriptomics <- .synthetic_apply_edges(transcriptomics, exposures,
      subset(.synthetic_relationship_table(), target_assay == "transcriptomic_features" &
               source_assay == "environmental_exposures"))
    transcriptomics <- .synthetic_apply_edges(transcriptomics, immune,
      subset(.synthetic_relationship_table(), target_assay == "transcriptomic_features" &
               source_assay == "immune_features"))
    transcriptomics <- .synthetic_apply_edges(transcriptomics, metabolomics,
      subset(.synthetic_relationship_table(), target_assay == "transcriptomic_features" &
               source_assay == "metabolomic_features"))

    inflammation <- .55 * immune["immune_il6", ] + .35 * immune["immune_crp", ] +
      .18 * z_bmi + .12 * z_age + stats::rnorm(n, sd = .85)
    asthma_logit <- -2.3 + .45 * exposures["exposure_air_01", ] +
      .65 * immune["immune_eosinophils", ] + .50 * smoke
    metabolic_risk <- .55 * z_bmi + .52 * metabolomics["metabolite_001", ] +
      .24 * metabolomics["metabolite_006", ] + stats::rnorm(n, sd = .80)
    liver_enzyme <- .28 * exposures["exposure_metal_01", ] +
      .48 * metabolomics["metabolite_003", ] + .15 * z_bmi + stats::rnorm(n, sd = .9)
    infection_logit <- -2 + .018 * (age - 46) - .60 * immune["immune_ifng", ]
    phenotypes <- data.frame(
      health_inflammation_score = as.double(inflammation),
      health_asthma = stats::rbinom(n, 1L, stats::plogis(as.numeric(asthma_logit))) == 1L,
      health_metabolic_risk = as.double(metabolic_risk),
      health_liver_enzyme = as.double(liver_enzyme),
      health_infection_risk = stats::rbinom(n, 1L, stats::plogis(as.numeric(infection_logit))) == 1L,
      row.names = participant_ids, check.names = FALSE
    )

    # Technical batch offsets affect measured assays, not generated phenotypes.
    batch_offsets <- c(batch_A = 0, batch_B = .35, batch_C = -.30)
    batch_shift <- unname(batch_offsets[as.character(batch)])
    immune[1:5, ] <- immune[1:5, ] + matrix(rep(batch_shift, each = 5L), nrow = 5L)
    metabolomics[1:12, ] <- metabolomics[1:12, ] +
      matrix(rep(batch_shift, each = 12L), nrow = 12L)
    transcriptomics[1:15, ] <- transcriptomics[1:15, ] +
      matrix(rep(batch_shift, each = 15L), nrow = 15L)

    # A small set of labeled, injected measurement outliers.
    outlier_specs <- data.frame(
      assay = c("environmental_exposures", "immune_features", "metabolomic_features",
                "transcriptomic_features"),
      feature = c("exposure_air_08", "immune_marker_030", "metabolite_099", "transcript_200"),
      participant_id = participant_ids[c(1L, 11L, 21L, 31L)],
      effect_size = c(8, 8, -9, 9),
      stringsAsFactors = FALSE
    )
    exposures["exposure_air_08", 1L] <- exposures["exposure_air_08", 1L] + 8
    immune["immune_marker_030", 11L] <- immune["immune_marker_030", 11L] + 8
    metabolomics["metabolite_099", 21L] <- metabolomics["metabolite_099", 21L] - 9
    transcriptomics["transcript_200", 31L] <- transcriptomics["transcript_200", 31L] + 9

    # Exact-rate MCAR masks, applied independently to each assay.
    missing_rates <- c(environmental_exposures = .01, immune_features = .02,
                       metabolomic_features = .05, transcriptomic_features = .03)
    assay_matrices <- list(
      environmental_exposures = exposures,
      immune_features = immune,
      metabolomic_features = metabolomics,
      transcriptomic_features = transcriptomics
    )
    for (assay_name in names(assay_matrices)) {
      matrix <- assay_matrices[[assay_name]]
      n_missing <- as.integer(round(length(matrix) * missing_rates[[assay_name]]))
      assay_outliers <- outlier_specs[outlier_specs$assay == assay_name, , drop = FALSE]
      protected <- vapply(seq_len(nrow(assay_outliers)), function(i) {
        (match(assay_outliers$feature[[i]], rownames(matrix)) - 1L) * ncol(matrix) +
          match(assay_outliers$participant_id[[i]], colnames(matrix))
      }, integer(1))
      eligible <- setdiff(seq_along(matrix), protected)
      matrix[sample(eligible, n_missing)] <- NA_real_
      assay_matrices[[assay_name]] <- matrix
    }
    exposures <- assay_matrices$environmental_exposures
    immune <- assay_matrices$immune_features
    metabolomics <- assay_matrices$metabolomic_features
    transcriptomics <- assay_matrices$transcriptomic_features

    # One intentionally missing covariate value; outcomes and assay values are retained.
    diet_quality[sample.int(n, 10L)] <- NA_real_
    covariates$diet_quality <- diet_quality
    sample_metadata <- cbind(covariates, batch = batch, phenotypes)
    sample_metadata <- data.frame(participant_id = participant_ids, sample_metadata,
                                  row.names = NULL, check.names = FALSE)

    feature_edges <- .synthetic_relationship_table()
    covariate_edges <- .synthetic_covariate_relationships()
    relationships <- rbind(
      feature_edges,
      data.frame(
        source_assay = covariate_edges$source_assay,
        source_feature = covariate_edges$source_feature,
        target_assay = covariate_edges$target_assay,
        target_feature = covariate_edges$target_feature,
        relationship = covariate_edges$relationship,
        effect_direction = ifelse(covariate_edges$effect_size > 0, "positive", "negative"),
        effect_size = covariate_edges$effect_size,
        effect_scale = covariate_edges$effect_scale,
        stringsAsFactors = FALSE
      )
    )

    feature_sets <- list(
      environmental_exposures = exposure_names,
      immune_features = immune_names,
      metabolomic_features = metabolite_names,
      transcriptomic_features = transcript_names
    )
    feature_definitions <- do.call(rbind, lapply(names(feature_sets), function(assay_name) {
      features <- feature_sets[[assay_name]]
      direct_edges <- feature_edges[
        feature_edges$source_assay == assay_name | feature_edges$target_assay == assay_name,
        , drop = FALSE]
      linked <- unique(c(direct_edges$source_feature[direct_edges$source_assay == assay_name],
                         direct_edges$target_feature[direct_edges$target_assay == assay_name]))
      direct_count <- vapply(features, function(feature) {
        sum(direct_edges$source_feature == feature & direct_edges$source_assay == assay_name) +
          sum(direct_edges$target_feature == feature & direct_edges$target_assay == assay_name)
      }, integer(1))
      cluster <- if (assay_name == "environmental_exposures") {
        c(rep(cluster_names, each = 8L), rep("null", 8L))
      } else rep(NA_character_, length(features))
      distribution <- rep("approximately_normal", length(features))
      if (assay_name == "environmental_exposures") {
        distribution[grepl("_(03|07)$", features)] <- "right_skewed"
      } else if (assay_name == "immune_features") {
        distribution[features %in% c("immune_il6", "immune_crp")] <- "right_skewed"
      } else if (assay_name == "metabolomic_features") {
        distribution[features %in% sprintf("metabolite_%03d", 1:15)] <- "right_skewed"
      } else if (assay_name == "transcriptomic_features") {
        distribution[features %in% sprintf("transcript_%03d", 1:20)] <- "heavy_tailed"
      }
      data.frame(
        assay = assay_name, feature = features,
        role = ifelse(assay_name == "environmental_exposures" & grepl("^null_", features),
                      "null_exposure", sub("_features$", "", assay_name)),
        cluster = cluster,
        has_planted_direct_association = features %in% linked,
        is_null_feature = !(features %in% linked),
        direct_association_count = direct_count,
        distribution = distribution,
        missingness_rate = unname(missing_rates[[assay_name]]),
        batch_affected = assay_name %in% c("immune_features", "metabolomic_features",
                                          "transcriptomic_features") & seq_along(features) <=
          c(5L, 12L, 15L)[match(assay_name, c("immune_features", "metabolomic_features",
                                             "transcriptomic_features"))],
        stringsAsFactors = FALSE
      )
    }))

    feature_records <- data.frame(
      record_type = "feature_definition", assay = feature_definitions$assay,
      feature = feature_definitions$feature, source_assay = NA_character_,
      source_feature = NA_character_, target_assay = NA_character_, target_feature = NA_character_,
      participant_id = NA_character_,
      relationship = NA_character_, effect_direction = NA_character_, effect_size = NA_real_,
      effect_scale = NA_character_, role = feature_definitions$role,
      cluster = feature_definitions$cluster, is_null_feature = feature_definitions$is_null_feature,
      distribution = feature_definitions$distribution,
      missingness_rate = feature_definitions$missingness_rate,
      batch_affected = feature_definitions$batch_affected,
      notes = "Direct association status describes planted feature-to-feature edges.",
      stringsAsFactors = FALSE
    )
    relationship_records <- data.frame(
      record_type = "planted_relationship", assay = NA_character_, feature = NA_character_,
      source_assay = relationships$source_assay, source_feature = relationships$source_feature,
      target_assay = relationships$target_assay, target_feature = relationships$target_feature,
      participant_id = NA_character_,
      relationship = relationships$relationship,
      effect_direction = relationships$effect_direction,
      effect_size = relationships$effect_size, effect_scale = relationships$effect_scale,
      role = relationships$relationship, cluster = NA_character_, is_null_feature = FALSE,
      distribution = NA_character_, missingness_rate = NA_real_, batch_affected = FALSE,
      notes = "Planted structural association; magnitude applies on the recorded scale.",
      stringsAsFactors = FALSE
    )
    mechanism_records <- data.frame(
      record_type = "simulation_mechanism", assay = NA_character_, feature = NA_character_,
      source_assay = NA_character_, source_feature = NA_character_, target_assay = NA_character_,
      target_feature = NA_character_, participant_id = NA_character_,
      relationship = c("batch_effect", "metadata_missingness", "assay_missingness"),
      effect_direction = NA_character_, effect_size = c(.35, .01, NA_real_),
      effect_scale = c("batch_B shift; batch_C shift -0.30", "fraction of diet_quality",
                       "assay-specific exact MCAR rate"),
      role = c("technical", "MCAR", "MCAR"),
      cluster = NA_character_, is_null_feature = FALSE, distribution = NA_character_,
      missingness_rate = c(NA_real_, .01, NA_real_), batch_affected = TRUE,
      notes = c("Offsets apply to selected features in immune/metabolite/transcript assays.",
        "Ten diet_quality values are set missing.",
        "Rates by assay: exposures .01, immune .02, metabolomics .05, transcriptomics .03."),
      stringsAsFactors = FALSE
    )
    outlier_records <- data.frame(
      record_type = "injected_outlier", assay = outlier_specs$assay,
      feature = outlier_specs$feature, source_assay = NA_character_, source_feature = NA_character_,
      target_assay = outlier_specs$assay, target_feature = outlier_specs$feature,
      participant_id = outlier_specs$participant_id, relationship = "outlier_injection",
      effect_direction = ifelse(outlier_specs$effect_size > 0, "positive", "negative"),
      effect_size = outlier_specs$effect_size, effect_scale = "assay measurement units",
      role = "measurement_artifact", cluster = NA_character_, is_null_feature = FALSE,
      distribution = NA_character_, missingness_rate = NA_real_, batch_affected = FALSE,
      notes = "Injected after biological signal and batch offsets; protected from MCAR masking.",
      stringsAsFactors = FALSE
    )
    truth_records <- rbind(feature_records, relationship_records, mechanism_records,
                           outlier_records)
    truth <- list(
      version = "0.1", seed = seed, relationships = relationships,
      feature_definitions = feature_definitions, records = truth_records,
      assumptions = c(
        "Synthetic associations encode known data-generating structure, not causal claims about people.",
        "Exposure clusters share latent drivers; null exposure features have no planted direct molecular edge.",
        "Batch offsets are technical and do not enter health phenotype equations.",
        "Missingness is exact-rate MCAR for assays and a 1% MCAR mask for diet_quality."
      )
    )

    expt_list <- lapply(assay_matrices, function(matrix) {
      SummarizedExperiment::SummarizedExperiment(
        assays = S4Vectors::SimpleList(values = matrix),
        rowData = S4Vectors::DataFrame(feature_id = rownames(matrix),
                                       row.names = rownames(matrix)),
        colData = S4Vectors::DataFrame(row.names = colnames(matrix))
      )
    })
    names(expt_list) <- names(assay_matrices)
    experiment_list <- MultiAssayExperiment::ExperimentList(expt_list)
    sample_map <- S4Vectors::DataFrame(
      assay = factor(rep(names(assay_matrices), each = n), levels = names(assay_matrices)),
      primary = rep(participant_ids, times = length(assay_matrices)),
      colname = rep(participant_ids, times = length(assay_matrices))
    )
    coldata <- S4Vectors::DataFrame(sample_metadata[, setdiff(names(sample_metadata),
                                                              "participant_id"), drop = FALSE],
                                    row.names = participant_ids)
    mae <- MultiAssayExperiment::MultiAssayExperiment(
      experiments = experiment_list, colData = coldata, sampleMap = sample_map,
      metadata = list(simulation_version = "0.1", seed = seed,
                      data_classification = "synthetic; no participant data")
    )

    list(mae = mae, sample_metadata = sample_metadata,
         assays = assay_matrices, truth = truth, seed = seed)
  })
}

#' Export a generated cohort without mixing analysis data and simulation truth
#'
#' Existing output files are never overwritten. The truth directory must differ
#' from the analysis directory.
#'
#' @param cohort A value returned by `generate_synthetic_cohort()`.
#' @param analysis_dir Directory for analysis-facing CSV and RDS files.
#' @param truth_dir Separate directory for the truth CSV.
#' @return A named character vector of written paths.
#' @export
export_synthetic_cohort <- function(cohort, analysis_dir, truth_dir) {
  if (!is.list(cohort) || !inherits(cohort$mae, "MultiAssayExperiment") ||
      is.null(cohort$sample_metadata) || is.null(cohort$assays) || is.null(cohort$truth$records)) {
    stop("'cohort' must be returned by generate_synthetic_cohort().", call. = FALSE)
  }
  if (length(analysis_dir) != 1L || length(truth_dir) != 1L ||
      !nzchar(analysis_dir) || !nzchar(truth_dir)) {
    stop("'analysis_dir' and 'truth_dir' must be non-empty directory paths.", call. = FALSE)
  }
  analysis_path <- normalizePath(analysis_dir, mustWork = FALSE)
  truth_path <- normalizePath(truth_dir, mustWork = FALSE)
  if (identical(analysis_path, truth_path)) {
    stop("Analysis outputs and simulation truth must use separate directories.", call. = FALSE)
  }

  assay_files <- c(
    environmental_exposures = "environmental_exposures.csv",
    immune_features = "immune_features.csv",
    metabolomic_features = "metabolomic_features.csv",
    transcriptomic_features = "transcriptomic_features.csv"
  )
  phenotypes <- grep("^health_", names(cohort$sample_metadata), value = TRUE)
  analysis_files <- c(
    sample_metadata = file.path(analysis_dir, "sample_metadata.csv"),
    health_phenotypes = file.path(analysis_dir, "health_phenotypes.csv"),
    stats::setNames(file.path(analysis_dir, unname(assay_files)), names(assay_files)),
    multi_assay_experiment = file.path(analysis_dir, "synthetic_cohort.rds")
  )
  truth_file <- file.path(truth_dir, "simulation_truth.csv")
  all_files <- c(analysis_files, truth = truth_file)
  if (any(file.exists(all_files))) {
    stop("Refusing to overwrite existing synthetic cohort output file(s).", call. = FALSE)
  }

  dir.create(analysis_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(truth_dir, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(cohort$sample_metadata, analysis_files[["sample_metadata"]],
                   row.names = FALSE, na = "")
  utils::write.csv(cohort$sample_metadata[, c("participant_id", phenotypes), drop = FALSE],
                   analysis_files[["health_phenotypes"]], row.names = FALSE, na = "")
  for (assay_name in names(assay_files)) {
    assay_table <- data.frame(
      participant_id = colnames(cohort$assays[[assay_name]]),
      as.data.frame(t(cohort$assays[[assay_name]]), check.names = FALSE),
      check.names = FALSE
    )
    utils::write.csv(assay_table, analysis_files[[assay_name]], row.names = FALSE, na = "")
  }
  saveRDS(cohort$mae, analysis_files[["multi_assay_experiment"]])
  utils::write.csv(cohort$truth$records, truth_file, row.names = FALSE, na = "")
  c(analysis_files, truth = truth_file)
}
