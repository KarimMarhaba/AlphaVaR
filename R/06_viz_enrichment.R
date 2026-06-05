#' Shared preamble for enrichment plot functions
#'
#' Validates the AlphaVarSet, asserts that enrichment statistics are present,
#' and returns the Fisher results, enrichment parameters, and the active-score
#' label used in plot titles.
#'
#' @keywords internal
#' @noRd
.av_enrich_preamble <- function(obj) {
  validate_AlphaVarSet(obj)

  if (is.null(obj$stats$comparisons[["enrichment"]])) {
    stop("No enrichment statistics found. Please run av_calc_enrichment() first.")
  }

  score_col <- get_sc(obj)
  list(
    res           = obj$stats$comparisons[["enrichment"]]$fisher_tidy,
    enrich_params = obj$stats$comparisons[["enrichment"]]$params,
    score_mode    = if (score_col == "raw_score") "Raw Score" else "Quantile Score"
  )
}


#' Enrichment volcano (av_plot_enrichment style "volcano")
#'
#' @keywords internal
#' @noRd
#' @importFrom ggrepel geom_text_repel
.av_enrich_volcano <- function(obj, label_top_n = 15, highlight = NULL,
                               highlight_color = "#FF6600", fdr_threshold = 0.05) {
  ctx <- .av_enrich_preamble(obj)
  res <- ctx$res

  if (nrow(res) < 15) {
    rlang::inform(
      "Fewer than 15 enrichment groups. Consider style = \"bar\" for small group counts."
    )
  }

  if (!is.null(highlight)) {
    missing_hl <- setdiff(highlight, as.character(res$group))
    if (length(missing_hl) > 0) {
      rlang::warn(sprintf(
        "highlight entries not found in enrichment results: %s",
        paste(missing_hl, collapse = ", ")
      ))
    }
  }

  plot_dat <- res |>
    dplyr::mutate(
      class = dplyr::case_when(
        .data$p_adj < fdr_threshold & .data$log2OR > 0 ~ "Enriched",
        .data$p_adj < fdr_threshold & .data$log2OR < 0 ~ "Depleted",
        TRUE ~ "NS"
      ),
      is_highlighted = .data$group %in% highlight,
      point_label = paste0(
        .data$group, "\n(n=", format(.data$n_obs, big.mark = ","), ")"
      ),
      hover_text = paste0(
        .data$group, "\n",
        "Log2 OR: ", round(.data$log2OR, 2), "\n",
        "adj. P: ", format(.data$p_adj, digits = 3, scientific = TRUE), "\n",
        "N entries: ", .data$n_obs
      )
    )

  if (!is.null(highlight)) {
    label_dat <- dplyr::filter(plot_dat, .data$is_highlighted)
  } else {
    # Re-sort locally so labeling does not depend on av_calc_enrichment row order.
    label_dat <- plot_dat |>
      dplyr::arrange(.data$p_adj, dplyr::desc(abs(.data$log2OR))) |>
      utils::head(label_top_n)
  }

  color_values <- c(
    "Enriched" = "#B22222",
    "Depleted" = "#4682B4",
    "NS"       = "grey80"
  )

  p <- ggplot2::ggplot(
    plot_dat,
    ggplot2::aes(x = .data$log2OR, y = .data$neg_log10_fdr, text = .data$hover_text)
  ) +
    ggplot2::geom_point(
      ggplot2::aes(color = .data$class, size = .data$n_obs)
    )

  if (!is.null(highlight) && any(plot_dat$is_highlighted)) {
    p <- p + ggplot2::geom_point(
      data = dplyr::filter(plot_dat, .data$is_highlighted),
      ggplot2::aes(x = .data$log2OR, y = .data$neg_log10_fdr, size = .data$n_obs),
      shape = 21, fill = NA, color = highlight_color, stroke = 1.5,
      show.legend = FALSE
    )
  }

  p <- p +
    ggrepel::geom_text_repel(
      data = label_dat,
      ggplot2::aes(label = .data$point_label),
      size = 3,
      max.overlaps = 20,
      force = 2,
      fontface = "bold"
    ) +
    ggplot2::scale_color_manual(values = color_values) +
    ggplot2::geom_hline(
      yintercept = -log10(fdr_threshold),
      linetype = "dashed", alpha = 0.4
    ) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dotted", alpha = 0.3) +
    ggplot2::labs(
      title = paste0(
        "Enrichment Volcano Plot (",
        ctx$score_mode, " \u2265 ", ctx$enrich_params$threshold, ")"
      ),
      x = "Log2 Odds Ratio",
      y = expression(-log[10](p[adj])),
      color = "Status",
      size = "N Entries",
      caption = paste0(
        "P-values adjusted via Benjamini-Hochberg | ",
        "Grouped by: ", ctx$enrich_params$group_by
      )
    ) +
    av_theme_alpha()

  if (!is.null(highlight)) {
    p <- p + ggplot2::labs(
      subtitle = paste("Highlighted:", paste(highlight, collapse = ", "))
    )
  }

  p
}


#' Enrichment significance bars (av_plot_enrichment style "bar")
#'
#' @keywords internal
#' @noRd
.av_enrich_bar <- function(obj, fdr_threshold = 0.05, top_n = 20) {
  ctx <- .av_enrich_preamble(obj)

  plot_dat <- ctx$res |>
    dplyr::mutate(
      direction = dplyr::case_when(
        .data$log2OR > 0 ~ "Enriched",
        .data$log2OR < 0 ~ "Depleted",
        TRUE ~ "Neutral"
      ),
      hover_text = paste0(
        .data$group, "\n",
        "Log2 OR: ", round(.data$log2OR, 2), "\n",
        "adj. P: ", format(.data$p_adj, digits = 3, scientific = TRUE), "\n",
        "N entries: ", .data$n_obs
      )
    ) |>
    dplyr::slice_max(.data$neg_log10_fdr, n = top_n, with_ties = FALSE) |>
    dplyr::mutate(
      group = stats::reorder(.data$group, .data$neg_log10_fdr)
    )

  dir_colors <- c(
    "Enriched" = "#4682B4",
    "Depleted" = "#B22222",
    "Neutral"  = "grey60"
  )
  dir_colors <- dir_colors[names(dir_colors) %in% plot_dat$direction]

  # n_obs is the per-group variant count from av_calc_enrichment, one row per
  # group: surface it on the axis so a Fisher bar is read against its sample size.
  group_n <- stats::setNames(plot_dat$n_obs, as.character(plot_dat$group))

  p <- ggplot2::ggplot(
    plot_dat,
    ggplot2::aes(
      x = .data$neg_log10_fdr, y = .data$group,
      fill = .data$direction, text = .data$hover_text
    )
  ) +
    ggplot2::geom_col(alpha = 0.85, width = 0.7) +
    ggplot2::geom_vline(
      xintercept = -log10(fdr_threshold),
      linetype = "dashed", color = "grey40", linewidth = 0.5
    ) +
    ggplot2::scale_fill_manual(values = dir_colors, name = "Direction") +
    ggplot2::scale_y_discrete(labels = .av_n_labels(levels(plot_dat$group), group_n)) +
    ggplot2::labs(
      title = paste0(
        "Enrichment Significance (",
        ctx$score_mode, " \u2265 ", ctx$enrich_params$threshold, ")"
      ),
      x = expression(-log[10](p[adj])),
      y = NULL,
      caption = paste0(
        "P-values adjusted via Benjamini-Hochberg | ",
        "Dashed line: adj. P = ", fdr_threshold, " | ",
        "Grouped by: ", ctx$enrich_params$group_by
      )
    ) +
    av_theme_alpha() +
    ggplot2::theme(
      panel.grid.major.y = ggplot2::element_blank()
    )

  p
}


#' Plot Enrichment Results
#'
#' Unified entry point for Fisher's-Exact-Test enrichment visualisations.
#' \code{style = "bar"} ranks groups by significance, \code{"volcano"} plots
#' effect size (Log2 OR) against significance, and \code{"threshold_scan"}
#' sweeps the hit/non-hit quantile cutoff and plots the log2(OR) trajectory per
#' group. The \code{"bar"} and \code{"volcano"} styles read the stored
#' enrichment and require \code{\link{av_calc_enrichment}} to have been run;
#' \code{"threshold_scan"} runs its own enrichment sweep with
#' \code{return_only = TRUE} and does not mutate \code{obj$stats}.
#'
#' @param obj An \code{AlphaVarSet} object.
#' @param style One of \code{"bar"}, \code{"volcano"}, \code{"threshold_scan"}.
#' @param group_by Grouping column for the \code{"threshold_scan"} sweep
#'   (default \code{"output_type"}).
#' @param fdr_threshold Adjusted-P cutoff for \code{"bar"}/\code{"volcano"}
#'   significance (default \code{0.05}).
#' @param top_n Maximum number of groups for the \code{"bar"} style
#'   (default \code{20}).
#' @param label_top_n Number of points to label in the \code{"volcano"}
#'   (default \code{15}).
#' @param highlight Character vector of group names to ring and label in the
#'   \code{"volcano"} (optional).
#' @param highlight_color Colour of the volcano highlight ring
#'   (default \code{"#FF6600"}).
#' @param thresholds Numeric vector of quantile thresholds for the
#'   \code{"threshold_scan"} sweep (default \code{seq(0.5, 0.95, 0.05)}).
#' @param scan_top_n Integer or \code{NULL}. For \code{"threshold_scan"}, keep
#'   only the \code{scan_top_n} groups with the largest \code{max(abs(log2OR))}.
#'
#' @return A \code{ggplot2} object.
#'
#' @seealso \code{\link{av_calc_enrichment}}
#'
#' @eval AlphaVaR:::av_doc_plot_info("enrichment")
#' @export
#' @examples
#' example_file <- system.file("extdata", "bcl11a_rs1427407_example.csv", package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#' obj <- av_calc_enrichment(obj)
#' av_plot_enrichment(obj, style = "bar")
#' av_plot_enrichment(obj, style = "volcano", label_top_n = 5)
av_plot_enrichment <- function(obj,
                               style           = c("bar", "volcano", "threshold_scan"),
                               group_by        = "output_type",
                               fdr_threshold   = 0.05,
                               top_n           = 20L,
                               label_top_n     = 15L,
                               highlight       = NULL,
                               highlight_color = "#FF6600",
                               thresholds      = seq(0.5, 0.95, 0.05),
                               scan_top_n      = NULL) {
  validate_AlphaVarSet(obj)
  style <- match.arg(style)

  switch(style,
    bar = .av_enrich_bar(obj, fdr_threshold = fdr_threshold, top_n = top_n),
    volcano = .av_enrich_volcano(obj, label_top_n = label_top_n, highlight = highlight,
                                 highlight_color = highlight_color,
                                 fdr_threshold = fdr_threshold),
    threshold_scan = .av_enrich_scan(obj, thresholds = thresholds,
                                     group_by = group_by, top_n = scan_top_n)
  )
}
