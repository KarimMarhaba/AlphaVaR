# ===========================================================================
# 17_evidence.R — Causal Evidence Scoring & Target Gene Mapping
# ===========================================================================
# TASK: Dual-Method Causal Index (TASK_6_pillar)
#
# Implements the Hybrid Target Gene Algorithm:
#   Tier 1 (Direct Link): Variant has high-scoring gene-annotated tracks
#     (RNA_SEQ / SPLICE) → target gene = highest mean abs score.
#   Tier 2 (Proximity Fallback): Variant only has enhancer-type signals
#     (ATAC, CHIP, etc.) → target gene = nearest gene from av_annotate_genes().
#
# Two methods for the alphavar_index:
#   "simple" — Data-driven 3-factor model for publications:
#     Tier 1: max_abs_score * confidence_modifier
#     Tier 2: max_abs_score * confidence_modifier * distance_decay
#   "expert" — Heuristic-weighted model for Shiny UI / exploration:
#     Tier 1: max_abs_score * region_weight
#     Tier 2: max_abs_score * biosample_weight * modality_weight *
#             region_weight * distance_decay
#
# Depends on:
#   - av_summarize_regulatory_impact() (variant summary with n_sig_tracks)
#   - av_calc_pleiotropy()             (top_tissue for biosample lookup)
#   - av_annotate_genes()              (dist_to_tss, region_type columns)
# ===========================================================================


#' Score Causal Evidence and Map Target Genes
#'
#' For each variant, identifies the most likely causal target gene using a
#' hybrid two-tier algorithm and calculates the final \code{alphavar_index}
#' combining AlphaGenome impact scores with evidence-based weighting.
#'
#' Two scoring methods are available:
#'
#' \strong{Simple (default):} A data-driven 3-factor model suitable for
#' publications. Uses \code{confidence_modifier = n_sig_tracks / n_tracks}
#' to weight the index. No heuristic weights are applied.
#'
#' \strong{Expert:} A heuristic-weighted model designed for interactive
#' exploration (Shiny UI). Applies user-tunable weights for genomic region,
#' modality, and biosample type. Transparency columns are stored so the user
#' can inspect the exact penalty decomposition.
#'
#' \strong{Tier 1 (Direct Link):} If any tracks for a variant have
#' \code{abs(score) >= q_threshold} with a valid \code{gene} annotation,
#' the highest-scoring gene is selected.
#'
#' \strong{Tier 2 (Proximity Fallback):} If no directly-annotated tracks pass
#' the threshold, the nearest gene from \code{av_annotate_genes()} is used
#' with an exponential distance decay penalty.
#'
#' @param obj An object of class \code{AlphaVarSet}. Must have
#'   \code{obj$stats$summary[["variant_id"]]} populated and
#'   \code{dist_to_tss} column in \code{obj$data}.
#' @param method Character. Either \code{"simple"} (data-driven, default)
#'   or \code{"expert"} (heuristic weights).
#' @param q_threshold Numeric. Minimum \code{abs(score)} for a track to
#'   qualify as Tier 1 evidence (default: 0.95).
#' @param decay_half_life Numeric. Distance in base pairs at which the
#'   Tier 2 penalty reduces the index to 50 percent (default: 50000).
#' @param gene_types Character vector. Gene biotypes to consider for
#'   Tier 1 ranking (default: \code{c("protein_coding", "lncRNA")}).
#' @param region_weights Named list. Weights for genomic region types.
#'   Must include a \code{"default"} key for unknown regions.
#'   Only used when \code{method = "expert"}.
#' @param modality_weights Named list. Weights for AlphaGenome modalities.
#'   Must include a \code{"default"} key. Only used when
#'   \code{method = "expert"}.
#' @param biosample_weights Named list. Weights for biosample types.
#'   Must include a \code{"default"} key. Only used when
#'   \code{method = "expert"}.
#'
#' @return The updated \code{AlphaVarSet} object with new columns appended
#'   to \code{obj$stats$summary[["variant_id"]]}:
#'   \describe{
#'     \item{target_gene}{Character. The identified causal target gene.}
#'     \item{n_target_genes}{Integer. Number of qualifying Tier 1 genes.}
#'     \item{evidence_tier}{Character. \code{"Tier 1 (Direct)"} or
#'       \code{"Tier 2 (Distal)"}.}
#'     \item{distance_to_tss}{Numeric. Distance from variant to TSS (bp).}
#'     \item{alphavar_index}{Numeric. Final prioritization score.}
#'     \item{confidence_modifier}{Numeric. \code{n_sig_tracks / n_tracks}.
#'       Only present when \code{method = "simple"}.}
#'     \item{weight_region}{Numeric. Applied region weight.
#'       Only present when \code{method = "expert"}.}
#'     \item{weight_modality}{Numeric. Applied modality weight.
#'       \code{NA} for Tier 1 variants. Only when \code{method = "expert"}.}
#'     \item{weight_biosample}{Numeric. Applied biosample weight.
#'       \code{NA} for Tier 1 variants. Only when \code{method = "expert"}.}
#'   }
#'
#' @importFrom dplyr filter group_by summarize slice_max left_join arrange desc mutate select bind_rows first
#' @importFrom rlang .data
#' @export
#' @examples
#' \dontrun{
#' obj <- av_import_csv("variant_scores.csv")
#' obj <- av_summarize_regulatory_impact(obj)
#' obj <- av_calc_pleiotropy(obj)
#' obj <- av_annotate_genes(obj)
#'
#' # Publication-ready (data-driven)
#' obj <- av_score_evidence(obj, method = "simple")
#'
#' # Interactive exploration (heuristic weights)
#' obj <- av_score_evidence(obj, method = "expert")
#' obj$stats$summary[["variant_id"]]
#' }
av_score_evidence <- function(obj,
                              method = c("simple", "expert"),
                              q_threshold = 0.95,
                              decay_half_life = 50000,
                              gene_types = c("protein_coding", "lncRNA"),
                              region_weights = list(
                                "promoter" = 1.0, "cds" = 0.9,
                                "5utr" = 0.9, "3utr" = 0.9,
                                "intron" = 0.7, "intergenic" = 0.4,
                                "default" = 0.5
                              ),
                              modality_weights = list(
                                "PROCAP" = 1.0, "CAGE" = 1.0,
                                "ATAC" = 0.8, "CHIP_HISTONE" = 0.8,
                                "CHIP_TF" = 0.5, "default" = 0.7
                              ),
                              biosample_weights = list(
                                "tissue" = 1.0, "primary_cell" = 0.9,
                                "in_vitro_differentiated_cells" = 0.8,
                                "cell_line" = 0.6, "organoid" = 0.7,
                                "default" = 0.5
                              )) {

  validate_AlphaVarSet(obj)
  method <- match.arg(method)

  # --- Guards ---------------------------------------------------------------
  if (is.null(obj$stats$summary[["variant_id"]])) {
    stop(
      "Variant summary not found in obj$stats$summary[[\"variant_id\"]]. ",
      "Run av_summarize_regulatory_impact(obj) first.",
      call. = FALSE
    )
  }

  if (!"dist_to_tss" %in% names(obj$data)) {
    stop(
      "Column 'dist_to_tss' not found in data. ",
      "Run av_annotate_genes(obj) first to compute TSS distances.",
      call. = FALSE
    )
  }

  score_col <- get_sc(obj)
  variant_ids <- obj$stats$summary[["variant_id"]][["variant_id"]]

  # Check for gene_type column availability
  has_gene_type <- "gene_type" %in% names(obj$data)

  # --- Per-variant evidence extraction --------------------------------------
  evidence_list <- lapply(variant_ids, function(vid) {
    .extract_variant_evidence(
      data = obj$data,
      vid = vid,
      score_col = score_col,
      q_threshold = q_threshold,
      gene_types = gene_types,
      has_gene_type = has_gene_type,
      decay_half_life = decay_half_life
    )
  })

  evidence_tbl <- dplyr::bind_rows(evidence_list)

  # --- Compute alphavar_index -----------------------------------------------
  summary_tbl <- obj$stats$summary[["variant_id"]]

  evidence_tbl <- evidence_tbl |>
    dplyr::left_join(
      summary_tbl[, c("variant_id", "max_abs_score",
                       if (method == "simple") c("n_sig_tracks", "n_tracks"),
                       if (method == "expert") c("lead_category", "top_tissue"))],
      by = "variant_id"
    )

  if (method == "simple") {
    evidence_tbl <- .compute_index_simple(evidence_tbl)
  } else {
    evidence_tbl <- .compute_index_expert(
      evidence_tbl, obj$data,
      region_weights, modality_weights, biosample_weights
    )
  }

  # --- Select output columns ------------------------------------------------
  base_cols <- c("variant_id", "target_gene", "n_target_genes",
                 "evidence_tier", "distance_to_tss", "alphavar_index")

  if (method == "simple") {
    out_cols <- c(base_cols, "confidence_modifier")
  } else {
    out_cols <- c(base_cols, "weight_region", "weight_modality",
                  "weight_biosample")
  }

  evidence_tbl <- evidence_tbl[, out_cols, drop = FALSE]

  # --- Merge into existing summary ------------------------------------------
  obj$stats$summary[["variant_id"]] <- summary_tbl |>
    dplyr::left_join(evidence_tbl, by = "variant_id") |>
    dplyr::arrange(dplyr::desc(.data[["alphavar_index"]]))

  obj
}


# ===========================================================================
# Internal: Per-Variant Evidence Extraction
# ===========================================================================

#' Extract target gene evidence for a single variant
#'
#' @param data The full data tibble from the AlphaVarSet.
#' @param vid Character. The variant_id to process.
#' @param score_col Character. Active score column name.
#' @param q_threshold Numeric. Minimum abs(score) for Tier 1.
#' @param gene_types Character vector. Qualifying gene biotypes.
#' @param has_gene_type Logical. Whether gene_type column exists.
#' @param decay_half_life Numeric. Decay half-life in bp.
#'
#' @return A 1-row tibble with columns: variant_id, target_gene,
#'   n_target_genes, evidence_tier, distance_to_tss, decay_factor.
#' @noRd
.extract_variant_evidence <- function(data, vid, score_col, q_threshold,
                                      gene_types, has_gene_type,
                                      decay_half_life) {

  var_data <- data[data[["variant_id"]] == vid, ]

  # --- Attempt Tier 1 -------------------------------------------------------
  tier1_result <- .try_tier1(var_data, score_col, q_threshold,
                             gene_types, has_gene_type)

  if (!is.null(tier1_result)) {
    # Tier 1 success: extract real distance_to_tss from data
    dist_val <- .extract_variant_dist(var_data)

    return(tibble::tibble(
      variant_id = vid,
      target_gene = tier1_result$target_gene,
      n_target_genes = tier1_result$n_target_genes,
      evidence_tier = "Tier 1 (Direct)",
      distance_to_tss = dist_val,
      decay_factor = 1.0
    ))
  }

  # --- Tier 2 Fallback -------------------------------------------------------
  tier2 <- .try_tier2(var_data, decay_half_life)

  tibble::tibble(
    variant_id = vid,
    target_gene = tier2$target_gene,
    n_target_genes = 0L,
    evidence_tier = "Tier 2 (Distal)",
    distance_to_tss = tier2$distance_to_tss,
    decay_factor = tier2$decay_factor
  )
}


#' Attempt Tier 1 gene extraction
#'
#' @return NULL if no qualifying genes, otherwise list(target_gene, n_target_genes).
#' @noRd
.try_tier1 <- function(var_data, score_col, q_threshold,
                       gene_types, has_gene_type) {

  # Must have 'gene' column
  if (!"gene" %in% names(var_data)) return(NULL)

  # Filter: high score + non-NA gene
  qualifying <- var_data[
    abs(var_data[[score_col]]) >= q_threshold &
      !is.na(var_data[["gene"]]) &
      var_data[["gene"]] != "",
  ]

  if (nrow(qualifying) == 0) return(NULL)

  # Filter by gene_type if column exists
  if (has_gene_type && "gene_type" %in% names(var_data)) {
    qualifying <- qualifying[
      !is.na(qualifying[["gene_type"]]) &
        qualifying[["gene_type"]] %in% gene_types,
    ]
    if (nrow(qualifying) == 0) return(NULL)
  }

  # Rank genes by mean(abs(score))
  gene_scores <- qualifying |>
    dplyr::group_by(.data[["gene"]]) |>
    dplyr::summarize(
      gene_evidence_score = mean(abs(.data[[score_col]])),
      .groups = "drop"
    ) |>
    dplyr::arrange(dplyr::desc(.data[["gene_evidence_score"]]))

  list(
    target_gene = gene_scores[["gene"]][1],
    n_target_genes = nrow(gene_scores)
  )
}


#' Tier 2 fallback: use annotated nearest gene
#'
#' @return list(target_gene, distance_to_tss, decay_factor).
#' @noRd
.try_tier2 <- function(var_data, decay_half_life) {

  # Extract variant-level annotation (should be constant across tracks)
  # Prioritize gene_symbol over nearest_gene
  target_gene <- NA_character_
  if ("gene_symbol" %in% names(var_data)) {
    vals <- stats::na.omit(unique(as.character(var_data[["gene_symbol"]])))
    if (length(vals) > 0) target_gene <- vals[1]
  }
  if (is.na(target_gene) && "nearest_gene" %in% names(var_data)) {
    vals <- stats::na.omit(unique(as.character(var_data[["nearest_gene"]])))
    if (length(vals) > 0) target_gene <- vals[1]
  }

  # Extract distance
  dist_val <- .extract_variant_dist(var_data)

  # Compute decay
  decay_factor <- if (is.na(dist_val)) {
    NA_real_
  } else {
    exp(-log(2) * (abs(dist_val) / decay_half_life))
  }

  list(
    target_gene = target_gene,
    distance_to_tss = dist_val,
    decay_factor = decay_factor
  )
}


#' Extract a single dist_to_tss value for a variant
#'
#' Since dist_to_tss is broadcast across all tracks of the same variant
#' (same genomic coordinate → same nearest gene), we extract the first
#' non-NA value.
#'
#' @param var_data Subset of data for one variant.
#' @return Numeric scalar (or NA_real_).
#' @noRd
.extract_variant_dist <- function(var_data) {
  if (!"dist_to_tss" %in% names(var_data)) return(NA_real_)

  dists <- var_data[["dist_to_tss"]]
  non_na <- dists[!is.na(dists)]
  if (length(non_na) == 0) return(NA_real_)
  non_na[1]
}


# ===========================================================================
# Internal: Method-Specific Index Computation
# ===========================================================================

#' Compute alphavar_index using the simple (data-driven) method
#'
#' @param evidence_tbl Tibble with evidence + joined summary columns.
#' @return Tibble with alphavar_index and confidence_modifier columns added.
#' @noRd
.compute_index_simple <- function(evidence_tbl) {
  evidence_tbl |>
    dplyr::mutate(
      confidence_modifier = dplyr::if_else(
        .data[["n_tracks"]] == 0L,
        0,
        .data[["n_sig_tracks"]] / .data[["n_tracks"]]
      ),
      alphavar_index = .data[["max_abs_score"]] *
        .data[["confidence_modifier"]] *
        .data[["decay_factor"]]
    )
}


#' Compute alphavar_index using the expert (heuristic) method
#'
#' @param evidence_tbl Tibble with evidence + joined summary columns.
#' @param full_data The full obj$data tibble for biosample lookups.
#' @param region_weights Named list of region type weights.
#' @param modality_weights Named list of modality weights.
#' @param biosample_weights Named list of biosample type weights.
#' @return Tibble with alphavar_index and weight_* columns added.
#' @noRd
.compute_index_expert <- function(evidence_tbl, full_data,
                                  region_weights, modality_weights,
                                  biosample_weights) {

  n <- nrow(evidence_tbl)
  w_region <- numeric(n)
  w_modality <- rep(NA_real_, n)
  w_biosample <- rep(NA_real_, n)
  alphavar_index <- numeric(n)

  for (i in seq_len(n)) {
    row <- evidence_tbl[i, ]
    vid <- row[["variant_id"]]
    var_data <- full_data[full_data[["variant_id"]] == vid, ]

    # --- Region weight (always applied) ------------------------------------
    rt <- .extract_variant_value(var_data, "region_type")
    rw <- .lookup_weight(rt, region_weights)
    w_region[i] <- rw

    if (row[["evidence_tier"]] == "Tier 1 (Direct)") {
      # Tier 1: only region_weight; modality/biosample bypassed (NA)
      alphavar_index[i] <- row[["max_abs_score"]] * rw
    } else {
      # Tier 2: all three weights + distance decay
      # Modality weight from lead_category
      lc <- as.character(row[["lead_category"]])
      mw <- .lookup_weight(lc, modality_weights)
      w_modality[i] <- mw

      # Biosample weight from top_tissue → biosample_type lookup
      tt <- as.character(row[["top_tissue"]])
      bst <- .lookup_biosample_type(full_data, tt)
      bw <- .lookup_weight(bst, biosample_weights)
      w_biosample[i] <- bw

      alphavar_index[i] <- row[["max_abs_score"]] * bw * mw * rw *
        row[["decay_factor"]]
    }
  }

  evidence_tbl[["weight_region"]] <- w_region
  evidence_tbl[["weight_modality"]] <- w_modality
  evidence_tbl[["weight_biosample"]] <- w_biosample
  evidence_tbl[["alphavar_index"]] <- alphavar_index

  evidence_tbl
}


#' Extract a single variant-level value from data
#'
#' Uses dplyr::first(na.omit()) to safely extract a per-variant value
#' from a column that is broadcast across all tracks. Returns NA_character_
#' if the column is absent or all values are NA.
#'
#' @param var_data Subset of data for one variant.
#' @param col_name Character. The column to extract from.
#' @return Character scalar (or NA_character_).
#' @noRd
.extract_variant_value <- function(var_data, col_name) {

  if (!col_name %in% names(var_data)) return(NA_character_)

  vals <- var_data[[col_name]]
  non_na <- stats::na.omit(as.character(vals))
  if (length(non_na) == 0) return(NA_character_)
  non_na[1]
}


#' Look up a weight from a named list with default fallback
#'
#' @param key Character. The key to look up.
#' @param weight_list Named list with a "default" key.
#' @return Numeric scalar.
#' @noRd
.lookup_weight <- function(key, weight_list) {
  if (is.na(key) || !key %in% names(weight_list)) {
    return(weight_list[["default"]])
  }
  weight_list[[key]]
}


#' Look up biosample_type for a given biosample_name
#'
#' Searches obj$data for rows matching the given biosample_name and extracts
#' the first non-NA biosample_type value. Returns NA_character_ if not found.
#'
#' @param full_data The full obj$data tibble.
#' @param tissue_name Character. The biosample_name to look up.
#' @return Character scalar (or NA_character_).
#' @noRd
.lookup_biosample_type <- function(full_data, tissue_name) {
  if (is.na(tissue_name)) return(NA_character_)
  if (!"biosample_name" %in% names(full_data)) return(NA_character_)
  if (!"biosample_type" %in% names(full_data)) return(NA_character_)

  matches <- full_data[as.character(full_data[["biosample_name"]]) == tissue_name, ]
  if (nrow(matches) == 0) return(NA_character_)

  bt_vals <- stats::na.omit(as.character(matches[["biosample_type"]]))
  if (length(bt_vals) == 0) return(NA_character_)
  bt_vals[1]
}


# ===========================================================================
# Default weight lookup for evidence scoring
# ===========================================================================

#' @noRd
.default_evidence_weights <- list(
  # Region types
  promoter    = 1.0,
  cds         = 0.9,

  `5utr`      = 0.8,
  `3utr`      = 0.7,
  intron      = 0.7,
  intergenic  = 0.4,
  # Modality types
  PROCAP        = 1.0,
  CAGE          = 1.0,
  ATAC          = 0.8,
  CHIP_HISTONE  = 0.8,
  CHIP_TF       = 0.5,
  DNASE         = 0.7,
  RNA_SEQ       = 0.6,
  SPLICE        = 0.8,
  # Biosample types
  tissue                        = 1.0,
  primary_cell                  = 0.9,
  in_vitro_differentiated_cells = 0.8,
  cell_line                     = 0.6,
  organoid                      = 0.7
)


# ===========================================================================
# Data-Driven Weight Category Discovery
# ===========================================================================

#' Discover Available Weight Categories from an AlphaVarSet
#'
#' Inspects `obj$data` columns to determine which region types, modality types,
#' and biosample types are present in the dataset. Returns a list of named
#' vectors with default weight values for each discovered category.
#'
#' @param obj An `AlphaVarSet` object.
#' @return A named list with elements `region`, `modality`, and `biosample`.
#'   Each element is a named numeric vector where names are category labels
#'   and values are default weights from `.default_evidence_weights`.
#' @export
av_get_weight_categories <- function(obj) {
  validate_AlphaVarSet(obj)

  default_weight <- 0.5
  data <- obj$data

  # --- Region types ---
  region_vals <- character(0)
  if ("region_type" %in% names(data)) {
    region_vals <- sort(unique(stats::na.omit(as.character(data[["region_type"]]))))
  }
  region_weights <- vapply(region_vals, function(k) {
    .default_evidence_weights[[k]] %||% default_weight
  }, numeric(1))


  # --- Modality types ---
  modality_vals <- character(0)
  if ("modality" %in% names(data)) {
    modality_vals <- sort(unique(stats::na.omit(as.character(data[["modality"]]))))
  }
  modality_weights <- vapply(modality_vals, function(k) {
    .default_evidence_weights[[k]] %||% default_weight
  }, numeric(1))

  # --- Biosample types ---
  biosample_vals <- character(0)
  if ("biosample_type" %in% names(data)) {
    biosample_vals <- sort(unique(stats::na.omit(as.character(data[["biosample_type"]]))))
  }
  biosample_weights <- vapply(biosample_vals, function(k) {
    .default_evidence_weights[[k]] %||% default_weight
  }, numeric(1))

  list(
    region    = region_weights,
    modality  = modality_weights,
    biosample = biosample_weights
  )
}
