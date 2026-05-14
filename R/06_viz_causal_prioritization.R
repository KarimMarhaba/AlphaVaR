# ===========================================================================
# 06_viz_causal_prioritization.R — Causal Prioritization Visualizations
# ===========================================================================
# Plotting helpers for the causal evidence pipeline (15/16/17):
#   av_plot_pleiotropy_impact()   — Impact vs Pleiotropy scatter
#   av_plot_tissue_enrichment()   — Tissue-level enrichment bar chart
# ===========================================================================


#' Plot Variant Impact vs Pleiotropy
#'
#' Scatter plot comparing the maximum absolute regulatory impact score
#' against the pleiotropy index (Coefficient of Variation across tissues)
#' for each variant. Points are coloured by evidence tier.
#'
#' Requires that \code{\link{av_summarize_regulatory_impact}},
#' \code{\link{av_calc_pleiotropy}}, and \code{\link{av_score_evidence}}
#' have already been run on \code{obj}.
#'
#' @param obj An \code{AlphaVarSet} object with
#'   \code{obj$stats$summary[["variant_id"]]} populated, including the
#'   columns \code{pleiotropy_index}, \code{max_abs_score},
#'   \code{evidence_tier}, \code{target_gene}, and \code{alphavar_index}.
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
#'   \code{\link{av_calc_pleiotropy}}, \code{\link{av_score_evidence}}
#'
#' @eval AlphaVaR:::av_doc_plot_info("pleiotropy_impact")
#'
#' @importFrom ggplot2 ggplot aes geom_point scale_color_manual labs
#'   geom_text theme
#' @importFrom rlang .data
#' @export
#' @examples
#' \dontrun{
#' obj <- av_import_csv("variant_scores.csv")
#' obj <- av_summarize_regulatory_impact(obj)
#' obj <- av_calc_pleiotropy(obj)
#' obj <- av_annotate_genes(obj)
#' obj <- av_score_evidence(obj)
#' av_plot_pleiotropy_impact(obj)
#' }
av_plot_pleiotropy_impact <- function(obj,
                                      show_labels  = TRUE,
                                      label_top_n  = 5L,
                                      point_alpha  = 0.75,
                                      point_size   = 3) {
  validate_AlphaVarSet(obj)

  vs <- obj$stats$summary[["variant_id"]]
  if (is.null(vs)) {
    stop(
      "Variant summary not found. Run av_summarize_regulatory_impact() first.",
      call. = FALSE
    )
  }

  required <- c("pleiotropy_index", "max_abs_score", "evidence_tier",
                 "target_gene", "alphavar_index")
  missing_cols <- setdiff(required, names(vs))
  if (length(missing_cols) > 0) {
    stop(
      "Missing required columns: ", paste(missing_cols, collapse = ", "),
      ". Run av_calc_pleiotropy() and av_score_evidence() first.",
      call. = FALSE
    )
  }

  plot_df <- vs[!is.na(vs[["pleiotropy_index"]]), ]

  if (nrow(plot_df) == 0) {
    stop("No variants with non-NA pleiotropy_index.", call. = FALSE)
  }

  tier_colors <- c("Tier 1 (Direct)" = "#18BC9C", "Tier 2 (Distal)" = "#E74C3C")
  tier_vals <- unique(as.character(plot_df[["evidence_tier"]]))
  tier_colors <- tier_colors[names(tier_colors) %in% tier_vals]

  p <- ggplot2::ggplot(
    plot_df,
    ggplot2::aes(
      x     = .data[["pleiotropy_index"]],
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
      x     = "Pleiotropy Index (CV across tissues)",
      y     = "Max Absolute Score",
      color = "Evidence Tier",
      title = "Variant Impact vs. Tissue Pleiotropy"
    ) +
    av_theme_alpha()

  if (show_labels && nrow(plot_df) > 0 && "alphavar_index" %in% names(plot_df)) {
    top_rows <- utils::head(
      plot_df[order(plot_df[["alphavar_index"]], decreasing = TRUE), ],
      label_top_n
    )

    label_col <- if ("variant_id" %in% names(top_rows)) "variant_id" else
      names(top_rows)[1]

    p <- p + ggplot2::geom_text(
      data  = top_rows,
      ggplot2::aes(label = .data[[label_col]]),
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

  # Compute -log10(p_adj), take top N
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
