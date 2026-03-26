# ===========================================================================
# 16_pleiotropy.R — Pleiotropy Index & Tissue Mapping
# ===========================================================================
# TASK: Pleiotropy & Tissue Mapping (Sprint A)
#
# Calculates the Coefficient of Variation (CV) of tissue-level scores
# to quantify whether a variant acts systemically (low CV) or is
# tissue-specific (high CV). Identifies the top target tissue.
#
# Depends on: av_summarize_regulatory_impact() having been run first
#             (variant summary must exist at $stats$summary[["variant_id"]])
# ===========================================================================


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
#' with the highest absolute score for each variant.
#'
#' @param obj An object of class \code{AlphaVarSet}. Must have
#'   \code{obj$stats$summary[["variant_id"]]} populated (e.g., via
#'   \code{\link{av_summarize_regulatory_impact}}).
#'
#' @return The updated \code{AlphaVarSet} object with two new columns
#'   appended to \code{obj$stats$summary[["variant_id"]]}:
#'   \describe{
#'     \item{pleiotropy_index}{Numeric. CV = sd / mean of tissue scores.
#'       \code{NA} for variants measured in only one tissue.}
#'     \item{top_tissue}{Character. The \code{biosample_name} with the
#'       highest absolute score.}
#'   }
#'
#' @importFrom dplyr group_by summarize left_join mutate
#' @importFrom rlang .data
#' @importFrom stats sd
#' @export
#' @examples
#' example_file <- system.file("extdata", "example_scores_adjusted.csv",
#'                             package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#' obj <- av_summarize_regulatory_impact(obj)
#' obj <- av_calc_pleiotropy(obj)
#' obj$stats$summary[["variant_id"]]
av_calc_pleiotropy <- function(obj) {
  validate_AlphaVarSet(obj)

  # --- Guards -----------------------------------------------------------------
  if (is.null(obj$stats$summary[["variant_id"]])) {
    stop(
      "Variant summary not found in obj$stats$summary[[\"variant_id\"]]. ",
      "Run av_summarize_regulatory_impact(obj) first.",
      call. = FALSE
    )
  }

  if (!"biosample_name" %in% names(obj$data)) {
    stop(
      "Column 'biosample_name' not found in data. ",
      "Pleiotropy calculation requires tissue information.",
      call. = FALSE
    )
  }

  score_col <- get_sc(obj)

  # --- Step 1: Private variant × tissue aggregation ---------------------------
  tissue_scores <- obj$data |>
    dplyr::group_by(.data[["variant_id"]], .data[["biosample_name"]]) |>
    dplyr::summarize(
      tissue_score = max(abs(.data[[score_col]]), na.rm = TRUE),
      .groups = "drop"
    )

  # --- Step 2: Pleiotropy index + top tissue per variant ----------------------
  pleiotropy <- tissue_scores |>
    dplyr::group_by(.data[["variant_id"]]) |>
    dplyr::summarize(
      pleiotropy_index = stats::sd(.data[["tissue_score"]]) /
        mean(.data[["tissue_score"]]),
      top_tissue = as.character(
        .data[["biosample_name"]][which.max(.data[["tissue_score"]])]
      ),
      .groups = "drop"
    )

  # --- Step 3: Merge into existing variant summary ----------------------------
  obj$stats$summary[["variant_id"]] <- obj$stats$summary[["variant_id"]] |>
    dplyr::left_join(pleiotropy, by = "variant_id")

  obj
}
