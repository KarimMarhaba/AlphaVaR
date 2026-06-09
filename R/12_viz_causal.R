#' Plot Variant Specificity
#'
#' Three views built from the specificity statistics in
#' \code{obj$stats$specificity[[across]]} (see \code{\link{av_calc_specificity}}),
#' selected with \code{style}:
#' \describe{
#'   \item{\code{"impact"}}{(default) Scatter of each variant's maximum absolute
#'     regulatory impact against its specificity (Tau, Yanai et al. 2005),
#'     coloured by evidence tier. High Tau marks an element-selective effect, low
#'     Tau a broad one. Additionally needs the evidence summary
#'     (\code{\link{av_summarize}} +
#'     \code{\link{av_score_evidence}}).}
#'   \item{\code{"tau"}}{Bars of Tau per unit (the \code{per} unit of
#'     \code{\link{av_calc_specificity}}), sorted. Shows how concentrated each
#'     unit is across the \code{across} variable. Reads only the specificity
#'     slot, so it works for any \code{(per, across)} pair.}
#'   \item{\code{"top_element"}}{Frequency of the winning \code{across} element over
#'     all units (plurality / mode): in how many units is each element the
#'     strongest? A descriptive consensus summary that complements \code{"tau"}.}
#' }
#'
#' @param obj An \code{AlphaVarSet} with \code{obj$stats$specificity[[across]]}
#'   populated. \code{style = "impact"} additionally needs
#'   \code{obj$stats$summary[["variant_id"]]} (columns \code{max_abs_score},
#'   \code{evidence_tier}, \code{target_gene}, \code{alphavar_index}).
#' @param style One of \code{"impact"} (default), \code{"tau"}, or
#'   \code{"top_element"}. See Description.
#' @param across Name of the specificity variable to plot. Default
#'   \code{"biosample_name"} (tissue); must match an \code{across} passed to
#'   \code{\link{av_calc_specificity}}.
#' @param show_labels Logical. \code{style = "impact"} only: label the top
#'   variants by \code{alphavar_index} (default: \code{TRUE}).
#' @param label_top_n Integer. \code{style = "impact"} only: number of top
#'   variants to label when \code{show_labels = TRUE} (default: \code{5}).
#' @param point_alpha Numeric between 0 and 1. \code{style = "impact"} only:
#'   point transparency (default: \code{0.75}).
#' @param point_size Numeric. \code{style = "impact"} only: point size
#'   (default: \code{3}).
#' @param top_n Integer. Bar styles only: number of bars to show, highest first.
#'   Truncation is reported, never silent (default: \code{20}).
#' @param orientation Either \code{"horizontal"} (default, elements on the
#'   y-axis) or \code{"vertical"}. Bar styles only.
#'
#' @return A \code{ggplot2} object.
#'
#' @seealso \code{\link{av_calc_specificity}},
#'   \code{\link{av_summarize}}, \code{\link{av_score_evidence}}
#'
#' @eval AlphaVaR:::av_doc_plot_info("specificity")
#'
#' @importFrom ggplot2 ggplot aes geom_point geom_col scale_color_manual
#'   scale_y_discrete labs geom_text theme coord_flip
#' @importFrom rlang .data warn
#' @export
#' @examples
#' \dontrun{
#' obj <- av_import_csv("variant_scores.csv")
#' obj <- av_summarize(obj, group_by = "variant_id", balance_by = "output_type", lead_by = "output_type")
#' obj <- av_calc_specificity(obj, across = "biosample_name")
#'
#' # Tau per variant, and the most frequently dominant tissue:
#' av_plot_specificity(obj, style = "tau")
#' av_plot_specificity(obj, style = "top_element")
#'
#' # Generic over any (per, across):
#' obj <- av_calc_specificity(obj, per = "output_type", across = "biosample_name")
#' av_plot_specificity(obj, style = "tau", across = "biosample_name")
#'
#' # The default impact scatter needs the evidence chain:
#' obj <- av_annotate_genes(obj)
#' obj <- av_score_evidence(obj)
#' av_plot_specificity(obj, style = "impact")
#' }
av_plot_specificity <- function(obj,
                                style        = c("impact", "tau", "top_element"),
                                across       = "biosample_name",
                                show_labels  = TRUE,
                                label_top_n  = 5L,
                                point_alpha  = 0.75,
                                point_size   = 3,
                                top_n        = 20L,
                                orientation  = c("horizontal", "vertical")) {
  validate_AlphaVarSet(obj)
  style       <- match.arg(style)
  orientation <- match.arg(orientation)

  switch(style,
    impact    = .av_spec_impact(obj, across, show_labels, label_top_n,
                                point_alpha, point_size),
    tau       = .av_spec_tau(obj, across, top_n, orientation),
    top_element = .av_spec_top_element(obj, across, top_n, orientation)
  )
}

#' @noRd
.av_spec_impact <- function(obj, across, show_labels, label_top_n,
                            point_alpha, point_size) {
  vs <- obj$stats$summary[["variant_id"]]
  if (is.null(vs)) {
    stop(
      "Variant summary not found. Run ",
      "av_summarize(group_by = \"variant_id\", balance_by = \"output_type\", lead_by = \"output_type\") ",
      "and av_score_evidence() first.",
      call. = FALSE
    )
  }

  required <- c("max_abs_score", "evidence_tier", "target_gene", "alphavar_index")
  missing_cols <- setdiff(required, names(vs))
  if (length(missing_cols) > 0) {
    stop(
      "Missing required columns: ", paste(missing_cols, collapse = ", "),
      ". Run av_score_evidence() first.",
      call. = FALSE
    )
  }

  spec_tbl <- obj$stats$specificity[[across]]
  if (is.null(spec_tbl) || !"specificity" %in% names(spec_tbl)) {
    stop(
      "Specificity (Tau) for '", across, "' not found. ",
      "Run av_calc_specificity(obj, across = '", across, "') first.",
      call. = FALSE
    )
  }

  vs <- dplyr::left_join(
    vs[, c("variant_id", required)],
    spec_tbl[, c("variant_id", "specificity")],
    by = "variant_id"
  )

  n_before <- nrow(vs)
  plot_df <- vs[!is.na(vs[["specificity"]]), ]
  n_after <- nrow(plot_df)

  if (n_after == 0) {
    stop("No variants with non-NA specificity.", call. = FALSE)
  }

  if (n_after < n_before) {
    rlang::warn(sprintf(
      "Dropped %d of %d variants with NA specificity (single-tissue variants).",
      n_before - n_after, n_before
    ))
  }

  tier_vals <- unique(as.character(plot_df[["evidence_tier"]]))
  tier_colors <- .av_tier_colors[names(.av_tier_colors) %in% tier_vals]
  tier_n <- table(as.character(plot_df[["evidence_tier"]]))

  is_tissue <- identical(across, "biosample_name")
  x_lab <- if (is_tissue) {
    expression(paste("Tissue Specificity (", tau, ")"))
  } else {
    bquote("Specificity (" * tau * ") across" ~ .(across))
  }
  plot_title <- if (is_tissue) {
    "Variant Impact vs. Tissue Specificity"
  } else {
    paste0("Variant Impact vs. Specificity across ", across)
  }
  score_mode <- if (identical(get_sc(obj), "raw_score")) "Raw Score" else "Quantile Score"

  p <- ggplot2::ggplot(
    plot_df,
    ggplot2::aes(
      x     = .data[["specificity"]],
      y     = .data[["max_abs_score"]],
      color = .data[["evidence_tier"]]
    )
  ) +
    ggplot2::geom_point(alpha = point_alpha, size = point_size) +
    ggplot2::scale_color_manual(
      values = tier_colors,
      labels = .av_n_labels(names(tier_colors), tier_n),
      na.value = "#95A5A6"
    ) +
    ggplot2::labs(
      x        = x_lab,
      y        = "Max Absolute Score",
      color    = "Evidence Tier",
      title    = plot_title,
      subtitle = sprintf("N = %s variants", scales::comma(n_after)),
      caption  = paste0("Tau: Yanai et al. 2005 | Score: ", score_mode)
    ) +
    av_theme_alpha()

  if (show_labels) {
    top_rows <- utils::head(
      plot_df[order(plot_df[["alphavar_index"]], decreasing = TRUE), ],
      label_top_n
    )

    p <- p + ggplot2::geom_text(
      data  = top_rows,
      ggplot2::aes(label = .data[["variant_id"]]),
      size  = 3,
      vjust = -0.8,
      show.legend = FALSE
    )
  }

  p
}

#' @noRd
.av_spec_tau <- function(obj, across, top_n, orientation) {
  spec_tbl <- obj$stats$specificity[[across]]
  if (is.null(spec_tbl) || !"specificity" %in% names(spec_tbl)) {
    stop(
      "Specificity (Tau) for '", across, "' not found. ",
      "Run av_calc_specificity(obj, across = '", across, "') first.",
      call. = FALSE
    )
  }

  # The first column of the specificity table is literally the `per` unit.
  per <- names(spec_tbl)[1]

  n_before <- nrow(spec_tbl)
  plot_df <- spec_tbl[!is.na(spec_tbl[["specificity"]]), ]
  n_after <- nrow(plot_df)

  if (n_after == 0) {
    stop("No ", per, " with non-NA specificity.", call. = FALSE)
  }
  if (n_after < n_before) {
    rlang::warn(sprintf(
      "Dropped %d of %d %s with NA specificity (single-element units).",
      n_before - n_after, n_before, per
    ))
  }

  n_eligible <- n_after
  # with_ties = FALSE keeps the bar count at exactly top_n when Tau ties.
  plot_df <- dplyr::slice_max(
    plot_df, order_by = .data[["specificity"]], n = top_n, with_ties = FALSE
  )
  if (n_eligible > nrow(plot_df)) {
    message(sprintf(
      "Showing top %d of %d %s by Tau.", nrow(plot_df), n_eligible, per
    ))
  }

  n_lab <- stats::setNames(plot_df[["n_elements"]], plot_df[[per]])
  # Ascending factor order places the highest Tau at the top of a horizontal bar.
  plot_df[[per]] <- factor(
    plot_df[[per]], levels = plot_df[[per]][order(plot_df[["specificity"]])]
  )

  score_mode <- if (identical(get_sc(obj), "raw_score")) "Raw Score" else "Quantile Score"
  p <- ggplot2::ggplot(
    plot_df,
    ggplot2::aes(x = .data[["specificity"]], y = .data[[per]])
  ) +
    ggplot2::geom_col(width = 0.7, fill = "#34495E") +
    ggplot2::scale_y_discrete(
      labels = .av_n_labels(levels(plot_df[[per]]), n_lab)
    ) +
    ggplot2::labs(
      x        = bquote("Specificity (" * tau * ") across" ~ .(across)),
      y        = NULL,
      title    = sprintf("Specificity (Tau) per %s", per),
      subtitle = sprintf("Showing top %d of %d %s", nrow(plot_df), n_eligible, per),
      caption  = paste0("Tau: Yanai et al. 2005 | Score: ", score_mode)
    ) +
    av_theme_alpha() +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_blank())

  if (orientation == "vertical") {
    p <- p + ggplot2::coord_flip()
  }

  p
}

#' @noRd
.av_spec_top_element <- function(obj, across, top_n, orientation) {
  spec_tbl <- obj$stats$specificity[[across]]
  if (is.null(spec_tbl) || !"top_element" %in% names(spec_tbl)) {
    stop(
      "Specificity table for '", across, "' not found. ",
      "Run av_calc_specificity(obj, across = '", across, "') first.",
      call. = FALSE
    )
  }

  per <- names(spec_tbl)[1]

  winners <- spec_tbl[["top_element"]]
  winners <- winners[!is.na(winners)]
  if (length(winners) == 0) {
    stop("No ", per, " with a defined top_element.", call. = FALSE)
  }

  tab <- table(winners)
  counts <- dplyr::tibble(
    top_element = names(tab),
    n_anchors = as.integer(tab)
  )
  n_total <- sum(counts[["n_anchors"]])

  n_eligible <- nrow(counts)
  counts <- dplyr::slice_max(
    counts, order_by = .data[["n_anchors"]], n = top_n, with_ties = FALSE
  )
  if (n_eligible > nrow(counts)) {
    message(sprintf(
      "Showing top %d of %d %s elements by win frequency.",
      nrow(counts), n_eligible, across
    ))
  }

  counts[["pct"]] <- counts[["n_anchors"]] / n_total * 100
  counts[["top_element"]] <- factor(
    counts[["top_element"]],
    levels = counts[["top_element"]][order(counts[["n_anchors"]])]
  )

  score_mode <- if (identical(get_sc(obj), "raw_score")) "Raw Score" else "Quantile Score"
  subtitle_txt <- if (n_eligible > nrow(counts)) {
    sprintf("Showing top %d of %d elements | N = %s %s",
            nrow(counts), n_eligible, scales::comma(n_total), per)
  } else {
    sprintf("N = %s %s", scales::comma(n_total), per)
  }

  p <- ggplot2::ggplot(
    counts,
    ggplot2::aes(x = .data[["n_anchors"]], y = .data[["top_element"]])
  ) +
    ggplot2::geom_col(width = 0.7, fill = "#34495E") +
    ggplot2::geom_text(
      ggplot2::aes(label = paste0(
        .data[["n_anchors"]], " (", round(.data[["pct"]], 1), "%)"
      )),
      hjust = -0.1, size = .av_scaled_size(3.5), fontface = "bold"
    ) +
    ggplot2::scale_x_continuous(
      expand = ggplot2::expansion(mult = c(0, 0.15))
    ) +
    ggplot2::labs(
      x        = "Number of units won",
      y        = NULL,
      title    = sprintf("Dominant %s across units", across),
      subtitle = subtitle_txt,
      caption  = paste0("Winner = highest-scoring element per unit | Score: ", score_mode)
    ) +
    av_theme_alpha() +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_blank())

  if (orientation == "vertical") {
    p <- p + ggplot2::coord_flip()
  }

  p
}

#' Plot Top Variants by AlphaVaR Index
#'
#' Ranked bar chart of the top variants by their composite \code{alphavar_index},
#' the final prioritization score from \code{\link{av_score_evidence}} that
#' integrates regulatory impact, specificity, and gene-evidence tier. Bars are
#' coloured by evidence tier. This is the package's variant-level (Type C)
#' summary view, intended for multi-variant cohorts.
#'
#' Requires that \code{\link{av_summarize}},
#' \code{\link{av_annotate_genes}} and \code{\link{av_score_evidence}} have
#' populated \code{obj$stats$summary[["variant_id"]]}.
#'
#' @param obj An \code{AlphaVarSet} object with an \code{alphavar_index} column
#'   in \code{obj$stats$summary[["variant_id"]]}.
#' @param top_n Integer. Number of top-ranked variants to display
#'   (default: \code{20}).
#' @param show_tier Logical. Colour bars by evidence tier (default: \code{TRUE}).
#' @param orientation Either \code{"horizontal"} (default, variants on the
#'   y-axis) or \code{"vertical"} (variants on the x-axis).
#'
#' @return A \code{ggplot2} object.
#'
#' @seealso \code{\link{av_score_evidence}}, \code{\link{av_plot_specificity}}
#'
#' @eval AlphaVaR:::av_doc_plot_info("index")
#'
#' @importFrom ggplot2 ggplot aes geom_col scale_fill_manual labs coord_flip
#' @importFrom rlang .data
#' @export
#' @examples
#' \dontrun{
#' obj <- av_import_csv("variant_scores.csv")
#' obj <- av_summarize(obj, group_by = "variant_id", balance_by = "output_type", lead_by = "output_type")
#' obj <- av_annotate_genes(obj)
#' obj <- av_score_evidence(obj)
#' av_plot_index(obj)
#' }
av_plot_index <- function(obj,
                          top_n       = 20L,
                          show_tier   = TRUE,
                          orientation = c("horizontal", "vertical")) {
  validate_AlphaVarSet(obj)
  orientation <- match.arg(orientation)

  vs <- obj$stats$summary[["variant_id"]]
  if (is.null(vs) || !"alphavar_index" %in% names(vs)) {
    stop(
      "AlphaVaR Index not found. Run ",
      "av_summarize(group_by = \"variant_id\", balance_by = \"output_type\", lead_by = \"output_type\"), ",
      "av_annotate_genes() and av_score_evidence() first.",
      call. = FALSE
    )
  }

  n_total <- nrow(vs)
  # with_ties = FALSE keeps the bar count at exactly top_n when indices tie.
  plot_df <- dplyr::slice_max(
    vs, order_by = .data[["alphavar_index"]], n = top_n, with_ties = FALSE
  )
  # Ascending factor order places the highest index at the top of a horizontal bar.
  plot_df[["variant_id"]] <- factor(
    plot_df[["variant_id"]],
    levels = plot_df[["variant_id"]][order(plot_df[["alphavar_index"]])]
  )

  use_tier <- show_tier && "evidence_tier" %in% names(plot_df)

  if (use_tier) {
    tier_vals <- unique(as.character(plot_df[["evidence_tier"]]))
    tier_colors <- .av_tier_colors[names(.av_tier_colors) %in% tier_vals]
    tier_n <- table(as.character(plot_df[["evidence_tier"]]))
    p <- ggplot2::ggplot(
      plot_df,
      ggplot2::aes(
        x    = .data[["alphavar_index"]],
        y    = .data[["variant_id"]],
        fill = .data[["evidence_tier"]]
      )
    ) +
      ggplot2::geom_col(width = 0.7) +
      ggplot2::scale_fill_manual(
        values   = tier_colors,
        labels   = .av_n_labels(names(tier_colors), tier_n),
        na.value = "#95A5A6",
        name     = "Evidence Tier"
      )
  } else {
    p <- ggplot2::ggplot(
      plot_df,
      ggplot2::aes(x = .data[["alphavar_index"]], y = .data[["variant_id"]])
    ) +
      ggplot2::geom_col(width = 0.7, fill = "#34495E")
  }

  p <- p +
    ggplot2::labs(
      x        = "AlphaVaR Index",
      y        = NULL,
      title    = "Top Variants by AlphaVaR Index",
      subtitle = sprintf("Showing top %d of %d variants", nrow(plot_df), n_total)
    ) +
    av_theme_alpha()

  if (orientation == "vertical") {
    p <- p + ggplot2::coord_flip()
  }

  p
}
