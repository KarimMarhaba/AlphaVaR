#' Plot Variant Impact vs Specificity
#'
#' Scatter plot comparing each variant's maximum absolute regulatory impact
#' score against its specificity (Tau, Yanai et al. 2005) along a chosen
#' dimension. Points are coloured by evidence tier. High Tau marks a
#' dimension-selective effect; low Tau a broad, dispersed one.
#'
#' Requires that \code{\link{av_summarize_regulatory_impact}} and
#' \code{\link{av_score_evidence}} have populated the variant summary, and that
#' \code{\link{av_calc_specificity}} has been run for the chosen \code{across}
#' dimension.
#'
#' @param obj An \code{AlphaVarSet} object with
#'   \code{obj$stats$summary[["variant_id"]]} populated (columns
#'   \code{max_abs_score}, \code{evidence_tier}, \code{target_gene},
#'   \code{alphavar_index}) and \code{obj$stats$specificity[[across]]} populated.
#' @param across Name of the specificity dimension to plot. Default
#'   \code{"biosample_name"} (tissue specificity); must match an \code{across}
#'   passed to \code{\link{av_calc_specificity}}.
#' @param show_labels Logical. Label the top variants by \code{alphavar_index}
#'   (default: \code{TRUE}).
#' @param label_top_n Integer. Number of top variants to label when
#'   \code{show_labels = TRUE} (default: \code{5}).
#' @param point_alpha Numeric (0–1). Transparency of points (default: \code{0.75}).
#' @param point_size Numeric. Size of points (default: \code{3}).
#'
#' @return A \code{ggplot2} object.
#'
#' @seealso \code{\link{av_summarize_regulatory_impact}},
#'   \code{\link{av_calc_specificity}}, \code{\link{av_score_evidence}}
#'
#' @eval AlphaVaR:::av_doc_plot_info("specificity")
#'
#' @importFrom ggplot2 ggplot aes geom_point scale_color_manual labs
#'   geom_text theme
#' @importFrom rlang .data warn
#' @export
#' @examples
#' \dontrun{
#' obj <- av_import_csv("variant_scores.csv")
#' obj <- av_summarize_regulatory_impact(obj)
#' obj <- av_calc_specificity(obj)
#' obj <- av_annotate_genes(obj)
#' obj <- av_score_evidence(obj)
#' av_plot_specificity(obj)
#' }
av_plot_specificity <- function(obj,
                                across       = "biosample_name",
                                show_labels  = TRUE,
                                label_top_n  = 5L,
                                point_alpha  = 0.75,
                                point_size   = 3) {
  validate_AlphaVarSet(obj)

  vs <- obj$stats$summary[["variant_id"]]
  if (is.null(vs)) {
    stop(
      "Variant summary not found. Run av_summarize_regulatory_impact() and ",
      "av_score_evidence() first.",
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
      x     = x_lab,
      y     = "Max Absolute Score",
      color = "Evidence Tier",
      title = plot_title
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

#' Plot Top Variants by AlphaVaR Index
#'
#' Ranked bar chart of the top variants by their composite \code{alphavar_index},
#' the final prioritization score from \code{\link{av_score_evidence}} that
#' integrates regulatory impact, specificity, and gene-evidence tier. Bars are
#' coloured by evidence tier. This is the package's variant-level (Type C)
#' summary view, intended for multi-variant cohorts.
#'
#' Requires that \code{\link{av_summarize_regulatory_impact}},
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
#' obj <- av_summarize_regulatory_impact(obj)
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
      "AlphaVaR Index not found. Run av_summarize_regulatory_impact(), ",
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
