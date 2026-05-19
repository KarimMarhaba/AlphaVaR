#' Calculate Pleiotropy Index and Top Tissue
#'
#' For each variant, computes the Coefficient of Variation (CV) of the
#' maximum absolute score across tissues and identifies the single
#' highest-scoring tissue. Results are merged into the existing variant
#' summary at \code{obj$stats$summary[["variant_id"]]}.
#'
#' @details
#' **Interpretation:**
#' \describe{
#'   \item{Low CV (→ 0)}{Variant has similar regulatory impact across many
#'     tissues — \strong{systemic/pleiotropic} effect (e.g., housekeeping
#'     gene regulation).}
#'   \item{High CV (→ 1+)}{Variant's impact is concentrated in one or few
#'     tissues — \strong{tissue-specific} effect (e.g., frontal cortex
#'     enhancer).}
#' }
#'
#' The \code{top_tissue} column identifies the single \code{biosample_name}
#' with the highest absolute score for each variant. When two or more
#' biosamples tie on maximum absolute score, the first by factor level is
#' returned (\code{which.max} semantics).
#'
#' Rows with \code{NA} in the active score column or in \code{biosample_name}
#' are dropped before grouping; an \code{rlang::warn()} reports the row delta.
#' On \code{raw_score} mode a warning is emitted because the per-tissue
#' maximum mixes modalities on incomparable magnitude scales;
#' \code{quantile_score} is recommended for cross-tissue CV. Re-running the
#' function overwrites the three appended columns rather than producing
#' \code{.x}/\code{.y} duplicates.
#'
#' @param obj An object of class \code{AlphaVarSet}. Must have
#'   \code{obj$stats$summary[["variant_id"]]} populated (e.g., via
#'   \code{\link{av_summarize_regulatory_impact}}).
#' @param tissue_col Name of the column to group tissues by. Default
#'   \code{"biosample_name"} (AlphaGenome native). Pass
#'   \code{"gtex_tissue"} for GTEx-harmonized tissues; expect substantial
#'   row drop because GTEx mapping covers only RNA-seq-like tracks
#'   (\code{NA} elsewhere).
#' @param per_modality Logical. If \code{TRUE}, additionally compute the
#'   CV within each modality (\code{output_type}) and store the result at
#'   \code{obj$stats$pleiotropy_per_modality}. The global CV is always
#'   computed and merged into the variant summary regardless of this flag.
#'   Requires the \code{output_type} column.
#'
#' @return The updated \code{AlphaVarSet} object with three new columns
#'   appended to \code{obj$stats$summary[["variant_id"]]}:
#'   \describe{
#'     \item{pleiotropy_index}{Numeric. CV = sd / mean of tissue scores.
#'       \code{NA} for variants measured in only one tissue or with a
#'       zero-mean tissue-score profile.}
#'     \item{top_tissue}{Character. The \code{biosample_name} with the
#'       highest absolute score.}
#'     \item{n_tissues}{Integer. Number of distinct biosamples
#'       contributing to the CV.}
#'   }
#'
#'   When \code{per_modality = TRUE}, additionally writes
#'   \code{obj$stats$pleiotropy_per_modality}: a tibble with one row per
#'   (\code{variant_id}, \code{output_type}) pair and columns
#'   \code{pleiotropy_index}, \code{top_tissue}, \code{n_tissues}. The
#'   global CV measures pleiotropy across modalities and tissues; the
#'   per-modality CV measures pleiotropy within a single data-type class.
#'
#' @importFrom dplyr group_by summarize left_join mutate
#' @importFrom rlang .data warn
#' @importFrom stats sd
#' @export
#' @examples
#' example_file <- system.file("extdata", "example_scores_adjusted.csv",
#'                             package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#' obj <- av_summarize_regulatory_impact(obj)
#' obj <- av_calc_pleiotropy(obj)
#' obj$stats$summary[["variant_id"]]
#'
#' obj <- av_calc_pleiotropy(obj, per_modality = TRUE)
#' obj$stats$pleiotropy_per_modality
av_calc_pleiotropy <- function(obj,
                               tissue_col = "biosample_name",
                               per_modality = FALSE) {
  validate_AlphaVarSet(obj)

  if (is.null(obj$stats$summary[["variant_id"]])) {
    stop(
      "Variant summary not found in obj$stats$summary[[\"variant_id\"]]. ",
      "Run av_summarize_regulatory_impact(obj) first.",
      call. = FALSE
    )
  }

  if (!tissue_col %in% names(obj$data)) {
    stop(
      "Column '", tissue_col, "' not found in data. ",
      "Pleiotropy calculation requires a tissue column.",
      call. = FALSE
    )
  }

  if (per_modality && !"output_type" %in% names(obj$data)) {
    stop(
      "per_modality = TRUE requires column 'output_type' in obj$data.",
      call. = FALSE
    )
  }

  score_col <- get_sc(obj)

  if (identical(score_col, "raw_score")) {
    rlang::warn(paste(
      "av_calc_pleiotropy: running on raw_score.",
      "Per-tissue max mixes modalities on incomparable magnitude scales;",
      "quantile_score is recommended for cross-tissue CV."
    ))
  }

  n_before <- nrow(obj$data)
  data_clean <- obj$data |>
    dplyr::filter(
      !is.na(.data[[score_col]]),
      !is.na(.data[[tissue_col]])
    )
  n_after <- nrow(data_clean)
  if (n_after < n_before) {
    rlang::warn(sprintf(
      "av_calc_pleiotropy: dropped %d/%d rows with NA in %s or %s.",
      n_before - n_after, n_before, score_col, tissue_col
    ))
  }

  tissue_scores <- data_clean |>
    dplyr::group_by(.data[["variant_id"]], .data[[tissue_col]]) |>
    dplyr::summarize(
      tissue_score = max(abs(.data[[score_col]])),
      .groups = "drop"
    )

  pleiotropy <- tissue_scores |>
    dplyr::group_by(.data[["variant_id"]]) |>
    dplyr::summarize(
      pleiotropy_index = dplyr::if_else(
        mean(.data[["tissue_score"]]) == 0,
        NA_real_,
        stats::sd(.data[["tissue_score"]]) / mean(.data[["tissue_score"]])
      ),
      top_tissue = as.character(
        .data[[tissue_col]][which.max(.data[["tissue_score"]])]
      ),
      n_tissues = dplyr::n(),
      .groups = "drop"
    )

  summary_tbl <- obj$stats$summary[["variant_id"]]
  existing <- intersect(
    c("pleiotropy_index", "top_tissue", "n_tissues"),
    names(summary_tbl)
  )
  if (length(existing) > 0) {
    summary_tbl <- summary_tbl |> dplyr::select(-dplyr::all_of(existing))
  }
  obj$stats$summary[["variant_id"]] <- summary_tbl |>
    dplyr::left_join(pleiotropy, by = "variant_id")

  if (per_modality) {
    obj$stats$pleiotropy_per_modality <- data_clean |>
      dplyr::group_by(.data[["variant_id"]], .data[["output_type"]],
                      .data[[tissue_col]]) |>
      dplyr::summarize(
        tissue_score = max(abs(.data[[score_col]])),
        .groups = "drop"
      ) |>
      dplyr::group_by(.data[["variant_id"]], .data[["output_type"]]) |>
      dplyr::summarize(
        pleiotropy_index = dplyr::if_else(
          mean(.data[["tissue_score"]]) == 0,
          NA_real_,
          stats::sd(.data[["tissue_score"]]) / mean(.data[["tissue_score"]])
        ),
        top_tissue = as.character(
          .data[[tissue_col]][which.max(.data[["tissue_score"]])]
        ),
        n_tissues = dplyr::n(),
        .groups = "drop"
      ) |>
      dplyr::mutate(output_type = as.character(.data[["output_type"]]))
  }

  obj
}
