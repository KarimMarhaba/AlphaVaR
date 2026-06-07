#' Calculate Effect Specificity Across a Dimension
#'
#' For a chosen anchor unit (\code{per}), quantifies how concentrated the
#' regulatory effect is across the levels of a chosen dimension (\code{across}),
#' using the Tau specificity index (Yanai et al. 2005) and, optionally, a count
#' of active levels. The same question ("is the effect concentrated or
#' dispersed?") applies to any anchor/dimension pair: tissue specificity per
#' variant (\code{per = "variant_id", across = "biosample_name"}), tissue
#' specificity per modality (\code{per = "output_type", across =
#' "biosample_name"} — useful when cross-modality pooling dilutes the signal),
#' modality specificity per variant, and so on.
#'
#' @details
#' Specificity is a descriptive (Type-B) question: for a given anchor unit, is
#' its effect concentrated on a few levels of \code{across} or spread evenly?
#' Both \code{per} (anchor) and \code{across} (target dimension) are
#' first-class parameters. Ranking units against each other is a separate
#' operation handled by \code{\link{av_score_evidence}}.
#'
#' For each \code{(per, across)} pair the per-level magnitude is the maximum
#' absolute active score (non-negative by construction). Two statistics
#' summarise the resulting per-anchor profile across levels:
#' \describe{
#'   \item{Tau (\code{metric = "tau"})}{Yanai's specificity index in
#'     \code{[0, 1]}: 0 = uniform across levels (broad), 1 = concentrated in a
#'     single level (level-specific). \code{NA} for anchor units with fewer
#'     than two levels or an all-zero profile.}
#'   \item{n_active (\code{metric = "n_active"})}{Count of levels whose
#'     magnitude reaches \code{q_threshold}. Meaningful on \code{quantile_score}
#'     (a comparable rarity rank across modalities); on \code{raw_score} the
#'     threshold is ill-defined and a warning is emitted.}
#' }
#'
#' Results are written to \code{obj$stats$specificity[[across]]}, one row per
#' anchor-unit level, with the first column literally named after \code{per}.
#' Anchor units for which only one \code{across}-level is present collapse to a
#' single level and yield \code{NA} by construction. Partial-rank dimensions
#' (\code{transcription_factor}, \code{histone_mark}, \code{gene_name}) are
#' populated only within their parent \code{output_type}, so call
#' \code{\link{av_subset}} first to avoid specificity computed over a biased,
#' mostly-NA subset.
#'
#' Rows with \code{NA} in the active score, in \code{across}, or in \code{per}
#' are dropped before grouping; an \code{rlang::warn()} reports the row delta.
#' On \code{raw_score} a further warning notes that the per-level maximum mixes
#' modalities on incomparable magnitude scales; \code{quantile_score} is the
#' intended domain.
#'
#' @param obj An object of class \code{AlphaVarSet}.
#' @param across Name of the dimension to measure specificity across. Default
#'   \code{"biosample_name"} (tissue specificity). Any column in
#'   \code{obj$data} is accepted.
#' @param per Name of the anchor-unit column. Default \code{"variant_id"}
#'   (specificity per variant). Other defensible choices include
#'   \code{"output_type"} (specificity per modality, e.g. tissue Tau within
#'   ATAC vs.\ within CHIP_HISTONE) and \code{"scored_interval"} (specificity
#'   per locus, for ISM-style scans). Must be different from \code{across}.
#' @param metric One of \code{"tau"} (default), \code{"n_active"}, or
#'   \code{"both"}. Selects which statistic(s) appear in the result table.
#' @param q_threshold Numeric between 0 and 1. Magnitude a level must reach to
#'   count toward \code{n_active}. Default \code{0.95} matches the top-5 percent
#'   rarity tail of \code{quantile_score} used elsewhere in the package.
#'
#' @return The updated \code{AlphaVarSet}.
#'   \code{obj$stats$specificity[[across]]} holds one row per level of
#'   \code{per}, with the first column literally named after \code{per} and
#'   columns \code{specificity} (Tau; present unless
#'   \code{metric = "n_active"}), \code{n_active} (present unless
#'   \code{metric = "tau"}), \code{n_levels} (distinct \code{across} levels
#'   contributing), and \code{top_level} (highest-scoring \code{across}
#'   level).
#'
#' @references Yanai, I. et al. (2005). Genome-wide midrange transcription
#'   profiles reveal expression level relationships in human tissue
#'   specification. \emph{Bioinformatics} 21(5), 650-659.
#'
#' @seealso \code{\link{av_plot_specificity}}, \code{\link{av_score_evidence}}
#'
#' @importFrom dplyr filter group_by summarize n
#' @importFrom rlang .data warn
#' @export
#' @examples
#' example_file <- system.file("extdata", "bcl11a_rs1427407_example.csv",
#'                             package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#'
#' # Default: tissue specificity per variant
#' obj <- av_calc_specificity(obj)
#' obj$stats$specificity[["biosample_name"]]
#'
#' # Modality specificity per variant
#' obj <- av_calc_specificity(obj, across = "output_type", metric = "both")
#' obj$stats$specificity[["output_type"]]
#'
#' # Tissue specificity per modality — exposes modality-specific tissue
#' # concentration that the per-variant pooled Tau may dilute
#' obj <- av_calc_specificity(obj, across = "biosample_name",
#'                            per = "output_type")
#' obj$stats$specificity[["biosample_name"]]
av_calc_specificity <- function(obj,
                                across = "biosample_name",
                                per    = "variant_id",
                                metric = c("tau", "n_active", "both"),
                                q_threshold = .AV_Q_DEFAULT) {
  validate_AlphaVarSet(obj)
  metric <- match.arg(metric)

  if (!across %in% names(obj$data)) {
    stop(
      "Column '", across, "' not found in data. Available columns: ",
      paste(names(obj$data), collapse = ", "),
      call. = FALSE
    )
  }
  if (!per %in% names(obj$data)) {
    stop(
      "Column '", per, "' not found in data. Available columns: ",
      paste(names(obj$data), collapse = ", "),
      call. = FALSE
    )
  }
  if (identical(per, across)) {
    stop(
      "`per` and `across` must be different columns; both were '",
      per, "'.",
      call. = FALSE
    )
  }

  score_col <- get_sc(obj)
  if (identical(score_col, "raw_score")) {
    rlang::warn(paste(
      "av_calc_specificity: running on raw_score.",
      "Per-level max mixes modalities on incomparable magnitude scales;",
      "quantile_score is the intended domain for Tau."
    ))
  }

  n_before <- nrow(obj$data)
  data_clean <- obj$data |>
    dplyr::filter(
      !is.na(.data[[score_col]]),
      !is.na(.data[[across]]),
      !is.na(.data[[per]])
    )
  n_after <- nrow(data_clean)
  if (n_after < n_before) {
    rlang::warn(sprintf(
      "av_calc_specificity: dropped %d/%d rows with NA in %s, %s, or %s.",
      n_before - n_after, n_before, score_col, across, per
    ))
  }

  level_scores <- data_clean |>
    dplyr::group_by(.data[[per]], .data[[across]]) |>
    dplyr::summarize(
      level_score = max(abs(.data[[score_col]])),
      .groups = "drop"
    )

  spec <- level_scores |>
    dplyr::group_by(.data[[per]]) |>
    dplyr::summarize(
      specificity = .calc_tau(.data[["level_score"]]),
      # >= matches the Tier 1 evidence gate in av_score_evidence()
      n_active    = sum(.data[["level_score"]] >= q_threshold),
      n_levels    = dplyr::n(),
      top_level   = as.character(
        .data[[across]][which.max(.data[["level_score"]])]
      ),
      .groups = "drop"
    )

  detail_cols <- c(
    per,
    if (metric %in% c("tau", "both")) "specificity",
    if (metric %in% c("n_active", "both")) "n_active",
    "n_levels", "top_level"
  )
  if (is.null(obj$stats$specificity)) obj$stats$specificity <- list()
  obj$stats$specificity[[across]] <- spec[, detail_cols, drop = FALSE]

  obj
}
