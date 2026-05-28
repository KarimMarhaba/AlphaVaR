#' Plot Variant Impact vs Pleiotropy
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
#' @eval AlphaVaR:::av_doc_plot_info("pleiotropy_impact")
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
#' av_plot_pleiotropy_impact(obj)
#' }
av_plot_pleiotropy_impact <- function(obj,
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


#' Plot Tissue-Level Enrichment for Causal Prioritization
#'
#' Horizontal bar chart showing enrichment significance (\eqn{-\log_{10}(p_{adj})})
#' for each biosample/tissue, computed from a Fisher's Exact Test using
#' \code{biosample_name} as the grouping variable. Highlights significantly
#' enriched tissues in relation to the causal prioritization context.
#'
#' Unlike the global \code{\link{av_plot_enrichment_bar}} (which uses the
#' pre-stored enrichment at whatever \code{group_by} was last set), this
#' function always groups by \code{biosample_name} and returns a static
#' top-20 tissue view.
#'
#' @param obj An \code{AlphaVarSet} object. Must have a
#'   \code{biosample_name} column.
#' @param top_n Integer. Maximum number of tissues to display, sorted by
#'   significance (default: \code{20}).
#' @param sig_threshold Numeric. Significance threshold for the dashed
#'   reference line (default: \code{0.05}).
#'
#' @return A \code{ggplot2} object.
#'
#' @seealso \code{\link{av_calc_enrichment}}, \code{\link{av_plot_enrichment_bar}}
#'
#' @eval AlphaVaR:::av_doc_plot_info("tissue_enrichment")
#'
#' @importFrom ggplot2 ggplot aes geom_col geom_vline scale_fill_manual labs
#' @importFrom rlang .data
#' @importFrom stats setNames
#' @export
#' @examples
#' \dontrun{
#' obj <- av_import_csv("variant_scores.csv")
#' av_plot_tissue_enrichment(obj)
#' }
av_plot_tissue_enrichment <- function(obj,
                                      top_n         = 20L,
                                      sig_threshold = 0.05) {
  validate_AlphaVarSet(obj)

  if (!"biosample_name" %in% names(obj$data)) {
    stop(
      "Column 'biosample_name' not found. Tissue enrichment requires tissue information.",
      call. = FALSE
    )
  }

  # Run enrichment on a temporary copy so the stored result is not overwritten
  tmp <- av_calc_enrichment(obj, group_by = "biosample_name")
  fisher_df <- tmp$stats$comparisons[["enrichment"]][["fisher_tidy"]]

  if (is.null(fisher_df) || nrow(fisher_df) == 0) {
    stop("Tissue enrichment calculation returned no results.", call. = FALSE)
  }

  # 1e-300 floor prevents -log10(0) = Inf from numerically underflowed p_adj
  fisher_df[["neg_log10_padj"]] <- -log10(pmax(fisher_df[["p_adj"]], 1e-300))
  fisher_df <- fisher_df[order(fisher_df[["neg_log10_padj"]], decreasing = TRUE), ]
  fisher_df <- utils::head(fisher_df, top_n)
  fisher_df[["group"]] <- factor(fisher_df[["group"]],
                                  levels = rev(fisher_df[["group"]]))

  sig_line <- -log10(sig_threshold)
  fisher_df[["significant"]] <- fisher_df[["neg_log10_padj"]] > sig_line

  p <- ggplot2::ggplot(
    fisher_df,
    ggplot2::aes(
      x    = .data[["neg_log10_padj"]],
      y    = .data[["group"]],
      fill = .data[["significant"]]
    )
  ) +
    ggplot2::geom_col(show.legend = FALSE) +
    ggplot2::scale_fill_manual(
      values = c("TRUE" = "#E74C3C", "FALSE" = "#95A5A6")
    ) +
    ggplot2::geom_vline(
      xintercept = sig_line,
      linetype   = "dashed",
      color      = "grey40"
    ) +
    ggplot2::labs(
      x     = expression(-log[10](p[adj])),
      y     = NULL,
      title = "Tissue Enrichment (Top Biosample Significance)"
    ) +
    av_theme_alpha() +
    ggplot2::theme(axis.text.y = ggplot2::element_text(size = 8))

  p
}
