# ===========================================================================
# 17_evidence.R — Causal Evidence Scoring & Target Gene Mapping
# ===========================================================================
# TASK: Target Gene Mapping (Sprint B)
#
# Implements the Hybrid Target Gene Algorithm:
#   Tier 1 (Direct Link): Variant has high-scoring gene-annotated tracks
#     (RNA_SEQ / SPLICE) → target gene = highest mean abs score.
#   Tier 2 (Proximity Fallback): Variant only has enhancer-type signals
#     (ATAC, CHIP, etc.) → target gene = nearest gene from av_annotate_genes().
#
# Calculates the final alphavar_index as:
#   max_abs_score * decay_factor
# where decay_factor = 1.0 for Tier 1 (direct evidence),
#   exp(-log(2) * dist / half_life) for Tier 2 (distance penalty).
#
# Depends on:
#   - av_summarize_regulatory_impact() (variant summary)
#   - av_annotate_genes()             (dist_to_tss column)
# ===========================================================================


#' Score Causal Evidence and Map Target Genes
#'
#' For each variant, identifies the most likely causal target gene using a
#' hybrid two-tier algorithm and calculates the final \code{alphavar_index}
#' combining AlphaGenome impact scores with distance-based evidence weighting.
#'
#' \strong{Tier 1 (Direct Link):} If any tracks for a variant have
#' \code{abs(score) >= q_threshold} with a valid \code{gene} annotation
#' (from RNA-seq, splicing, etc.), the highest-scoring gene is selected.
#' No distance penalty is applied because AlphaGenome provides direct
#' causal evidence.
#'
#' \strong{Tier 2 (Proximity Fallback):} If no directly-annotated tracks pass
#' the threshold (e.g., pure ATAC/enhancer signals), the nearest gene from
#' \code{av_annotate_genes()} is used with an exponential distance decay
#' penalty on the \code{alphavar_index}.
#'
#' The AlphaVaR Index formula:
#' For Tier 1: alphavar_index = max_abs_score (decay_factor = 1.0).
#' For Tier 2: alphavar_index = max_abs_score * exp(-log(2) * d / half_life).
#'
#' @param obj An object of class \code{AlphaVarSet}. Must have
#'   \code{obj$stats$summary[["variant_id"]]} populated and
#'   \code{dist_to_tss} column in \code{obj$data} (from
#'   \code{\link{av_annotate_genes}}).
#' @param q_threshold Numeric. Minimum \code{abs(score)} for a track to
#'   qualify as Tier 1 evidence (default: 0.95).
#' @param decay_half_life Numeric. Distance in base pairs at which the
#'   Tier 2 penalty reduces the index to 50 percent (default: 50000).
#' @param gene_types Character vector. Gene biotypes to consider for
#'   Tier 1 ranking. Default: \code{c("protein_coding", "lncRNA")}.
#'   Requires a \code{gene_type} column in \code{obj$data}.
#'
#' @return The updated \code{AlphaVarSet} object with five new columns
#'   appended to \code{obj$stats$summary[["variant_id"]]}:
#'   \describe{
#'     \item{target_gene}{Character. The identified causal target gene name.}
#'     \item{n_target_genes}{Integer. Number of qualifying Tier 1 genes
#'       (0 for Tier 2 variants).}
#'     \item{evidence_tier}{Character. \code{"Tier 1 (Direct)"} or
#'       \code{"Tier 2 (Distal)"}.}
#'     \item{distance_to_tss}{Numeric. Distance from variant to TSS of
#'       target gene (in base pairs).}
#'     \item{alphavar_index}{Numeric. Final prioritization score:
#'       \code{max_abs_score * decay_factor}.}
#'   }
#'
#' @importFrom dplyr filter group_by summarize slice_max left_join arrange desc mutate select bind_rows
#' @importFrom rlang .data
#' @export
#' @examples
#' \dontrun{
#' obj <- av_import_csv("variant_scores.csv")
#' obj <- av_summarize_regulatory_impact(obj)
#' obj <- av_annotate_genes(obj)
#' obj <- av_score_evidence(obj)
#' obj$stats$summary[["variant_id"]]
#' }
av_score_evidence <- function(obj,
                              q_threshold = 0.95,
                              decay_half_life = 50000,
                              gene_types = c("protein_coding", "lncRNA")) {

  validate_AlphaVarSet(obj)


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
      summary_tbl[, c("variant_id", "max_abs_score")],
      by = "variant_id"
    ) |>
    dplyr::mutate(
      alphavar_index = .data[["max_abs_score"]] * .data[["decay_factor"]]
    ) |>
    dplyr::select(
      "variant_id", "target_gene", "n_target_genes",
      "evidence_tier", "distance_to_tss", "alphavar_index"
    )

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
