#' Plot Enrichment Volcano
#'
#' Visualizes Fisher's Exact Test results (Log2 Odds Ratio vs -Log10 adjusted
#' P-value). Color encodes direction (Enriched/Depleted via Log2 OR sign) and
#' significance gating (adj. P < threshold = colored, otherwise grey).
#' Requires \code{av_calc_enrichment()} to be run first.
#'
#' @param obj An \code{AlphaVarSet} object with computed stats.
#' @param label_top_n Number of top hits to label (default 15).
#' @param highlight Character vector of group names to highlight (optional).
#'   When provided, these groups are shown in a distinct color and labeled.
#' @param highlight_color Color for highlighted points (default "#FF6600").
#' @param fdr_threshold Adjusted P-value cutoff for significance coloring
#'   (default 0.05).
#'
#' @return A ggplot object.
#' @eval AlphaVaR:::av_doc_plot_info("volcano")
#' @importFrom ggrepel geom_text_repel
#' @export
#' @examples
#' example_file <- system.file("extdata", "example_scores_adjusted.csv", package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#' obj <- av_calc_enrichment(obj)
#' av_plot_volcano(obj, label_top_n = 5)
av_plot_volcano <- function(obj, label_top_n = 15, highlight = NULL,
                            highlight_color = "#FF6600", fdr_threshold = 0.05) {
  validate_AlphaVarSet(obj)

  # 1. Check if stats exist
  if (is.null(obj$stats$comparisons[["enrichment"]])) {
    stop("No enrichment statistics found. Please run av_calc_enrichment() first.")
  }

  res <- obj$stats$comparisons[["enrichment"]]$fisher_tidy
  enrich_params <- obj$stats$comparisons[["enrichment"]]$params

  # Determine score mode label
  score_col <- get_sc(obj)
  score_mode <- if (score_col == "raw_score") "Raw Score" else "Quantile Score"

  # 2. Classify: significance via p_adj only; direction via log2OR sign

  plot_dat <- res |>
    dplyr::mutate(
      class = dplyr::case_when(
        !is.null(highlight) & group %in% highlight ~ "Highlighted",
        p_adj < fdr_threshold & log2OR > 0 ~ "Enriched",
        p_adj < fdr_threshold & log2OR < 0 ~ "Depleted",
        TRUE ~ "NS"
      ),
      is_highlighted = !is.null(highlight) & group %in% highlight,
      # Hover text for plotly
      hover_text = paste0(
        group, "\n",
        "Log2 OR: ", round(log2OR, 2), "\n",
        "adj. P: ", format(p_adj, digits = 3, scientific = TRUE), "\n",
        "N entries: ", n_obs
      )
    )

  # Determine label set
  if (!is.null(highlight)) {
    label_dat <- plot_dat |> dplyr::filter(is_highlighted)
  } else {
    # Top N by significance (already sorted by p_adj from av_calc_enrichment)
    label_dat <- utils::head(plot_dat, label_top_n)
  }

  # 3. Define colors
  color_values <- c(
    "Highlighted" = highlight_color,
    "Enriched" = "#B22222",
    "Depleted" = "#4682B4",
    "NS" = "grey80"
  )

  # 4. Plot
  p <- ggplot2::ggplot(
    plot_dat,
    ggplot2::aes(x = log2OR, y = neg_log10_fdr, text = hover_text)
  ) +
    ggplot2::geom_point(
      ggplot2::aes(
        color = class, size = n_obs,
        alpha = ifelse(is_highlighted, 1, 0.6)
      )
    ) +
    ggrepel::geom_text_repel(
      data = label_dat,
      ggplot2::aes(label = group),
      size = 3,
      max.overlaps = 20,
      force = 2,
      fontface = "bold"
    ) +
    ggplot2::scale_color_manual(values = color_values) +
    ggplot2::scale_alpha_identity() +
    ggplot2::geom_hline(
      yintercept = -log10(fdr_threshold),
      linetype = "dashed", alpha = 0.4
    ) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dotted", alpha = 0.3) +
    ggplot2::labs(
      title = paste0(
        "Enrichment Volcano Plot (",
        score_mode, " \u2265 ", enrich_params$threshold, ")"
      ),
      x = "Log2 Odds Ratio",
      y = expression(-log[10](p[adj])),
      color = "Status",
      size = "N Entries",
      caption = paste0(
        "P-values adjusted via Benjamini-Hochberg | ",
        "Grouped by: ", enrich_params$group_by
      )
    ) +
    av_theme_alpha()

  # Add subtitle if highlighting
  if (!is.null(highlight)) {
    p <- p + ggplot2::labs(
      subtitle = paste("Highlighted:", paste(highlight, collapse = ", "))
    )
  }

  p
}


#' Plot Enrichment Bar Chart
#'
#' Horizontal bar chart summarizing Fisher's Exact Test significance across
#' groups (tissues, modalities, etc.). Bars show \eqn{-\log_{10}(p_{adj})}
#' sorted by significance. Color encodes enrichment direction (Log2 OR sign).
#' Requires \code{av_calc_enrichment()} to be run first.
#'
#' @param obj An \code{AlphaVarSet} object with computed stats.
#' @param fdr_threshold Adjusted P-value cutoff for the significance reference
#'   line (default 0.05).
#' @param top_n Maximum number of groups to display (default 20). Groups are
#'   ranked by significance; least-significant groups are dropped.
#'
#' @return A ggplot object.
#' @eval AlphaVaR:::av_doc_plot_info("enrichment_bar")
#' @export
#' @examples
#' example_file <- system.file("extdata", "example_scores_adjusted.csv", package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#' obj <- av_calc_enrichment(obj)
#' av_plot_enrichment_bar(obj)
av_plot_enrichment_bar <- function(obj, fdr_threshold = 0.05, top_n = 20) {
  validate_AlphaVarSet(obj)

  if (is.null(obj$stats$comparisons[["enrichment"]])) {
    stop("No enrichment statistics found. Please run av_calc_enrichment() first.")
  }

  res <- obj$stats$comparisons[["enrichment"]]$fisher_tidy
  enrich_params <- obj$stats$comparisons[["enrichment"]]$params

  # Determine score mode label
  score_col <- get_sc(obj)
  score_mode <- if (score_col == "raw_score") "Raw Score" else "Quantile Score"

  # Prepare data: direction via log2OR sign, take top_n by significance
  plot_dat <- res |>
    dplyr::mutate(
      direction = dplyr::if_else(log2OR >= 0, "Enriched", "Depleted"),
      # Hover text for plotly
      hover_text = paste0(
        group, "\n",
        "Log2 OR: ", round(log2OR, 2), "\n",
        "adj. P: ", format(p_adj, digits = 3, scientific = TRUE), "\n",
        "N entries: ", n_obs
      )
    ) |>
    dplyr::arrange(dplyr::desc(neg_log10_fdr)) |>
    utils::head(top_n) |>
    dplyr::mutate(
      group = stats::reorder(group, neg_log10_fdr)
    )

  # Color palette (consistent with volcano)
  dir_colors <- c("Enriched" = "#B22222", "Depleted" = "#4682B4")

  p <- ggplot2::ggplot(
    plot_dat,
    ggplot2::aes(
      x = neg_log10_fdr, y = group, fill = direction, text = hover_text
    )
  ) +
    ggplot2::geom_col(alpha = 0.85, width = 0.7) +
    ggplot2::geom_vline(
      xintercept = -log10(fdr_threshold),
      linetype = "dashed", color = "grey40", linewidth = 0.5
    ) +
    ggplot2::scale_fill_manual(values = dir_colors, name = "Direction") +
    ggplot2::labs(
      title = paste0(
        "Enrichment Significance (",
        score_mode, " \u2265 ", enrich_params$threshold, ")"
      ),
      x = expression(-log[10](p[adj])),
      y = NULL,
      caption = paste0(
        "P-values adjusted via Benjamini-Hochberg | ",
        "Dashed line: adj. P = ", fdr_threshold, " | ",
        "Grouped by: ", enrich_params$group_by
      )
    ) +
    av_theme_alpha() +
    ggplot2::theme(
      panel.grid.major.y = ggplot2::element_blank()
    )

  p
}


#' Plot Hybrid Score Comparison (Quantile vs Raw)
#'
#' Creates a scatterplot comparing quantile scores (Y-axis) against raw scores
#' (X-axis). This reveals "super-extreme" variants that are compressed at the
#' quantile cap (±0.99999) but have varying magnitudes in raw score space.
#'
#' @param obj An \code{AlphaVarSet} object with both \code{score} (quantile) and
#'   \code{raw_score} columns.
#' @param color_by Column name for coloring points (default NULL for no coloring).
#' @param highlight_extreme Logical. If TRUE (default), highlights points at
#'   quantile saturation (|score| > 0.99).
#' @param extreme_color Color for extreme quantile variants (default "#E41A1C").
#' @param max_points Maximum points to plot (default 10000). Samples if exceeded.
#'
#' @return A ggplot object.
#'
#' @details
#' The quantile score from AlphaGenome saturates at ±0.999990, making it
#' impossible to distinguish between "strong" and "catastrophic" variants.
#' The raw score (log-fold-change) is unbounded and reveals the true magnitude.
#'
#' This plot is essential for identifying high-impact variants that are
#' "hidden" in the saturated region of the quantile distribution.
#'
#' @examples
#' \dontrun{
#' obj <- av_import_csv("variant_scores.csv")
#' av_plot_score_hybrid(obj)
#' av_plot_score_hybrid(obj, color_by = "modality")
#' }
#'
#' @importFrom ggplot2 ggplot aes geom_point geom_hex geom_vline geom_hline
#'   scale_color_viridis_d scale_fill_viridis_c labs theme_minimal annotate
#' @eval AlphaVaR:::av_doc_plot_info("score_hybrid")
#' @export
av_plot_score_hybrid <- function(obj, color_by = NULL, highlight_extreme = TRUE,
                                  extreme_color = "#E41A1C", max_points = 10000) {
  validate_AlphaVarSet(obj)
  
  dat <- obj$data
  
  # Check that both score types exist
  if (!"raw_score" %in% names(dat)) {
    stop(
      "Cannot create hybrid plot: 'raw_score' column not found in data.\n",
      "This plot requires both 'score' (quantile) and 'raw_score' columns."
    )
  }
  
  if (!"score" %in% names(dat)) {
    stop("Cannot create hybrid plot: 'score' (quantile) column not found in data.")
  }
  
  # Prepare data
  plot_dat <- dat |>
    dplyr::filter(!is.na(score), !is.na(raw_score)) |>
    dplyr::mutate(
      is_extreme = abs(score) > 0.99,
      # Hover text for plotly (shows both score types)
      hover_text = paste0(
        "Quantile: ", round(score, 4), "\n",
        "Raw: ", round(raw_score, 4),
        dplyr::if_else(
          !is.na(variant_id),
          paste0("\nVariant: ", variant_id),
          ""
        )
      )
    )
  
  # Sample if too many points
  n_total <- nrow(plot_dat)
  sampled <- FALSE
  if (n_total > max_points) {
    set.seed(42)
    plot_dat <- plot_dat[sample(seq_len(n_total), max_points), ]
    sampled <- TRUE
  }
  
  # Count extremes for subtitle
  n_extreme <- sum(plot_dat$is_extreme)
  pct_extreme <- round(100 * n_extreme / nrow(plot_dat), 1)
  
  # Base plot
  if (!is.null(color_by) && color_by %in% names(plot_dat)) {
    # Colored by grouping variable
    p <- ggplot2::ggplot(plot_dat, ggplot2::aes(x = raw_score, y = score,
                                                 text = hover_text)) +
      ggplot2::geom_point(
        ggplot2::aes(color = .data[[color_by]]),
        alpha = 0.6, size = 1
      ) +
      ggplot2::scale_color_viridis_d()
  } else {
    # Use hex binning for density if no color_by
    if (nrow(plot_dat) > 1000) {
      p <- ggplot2::ggplot(plot_dat, ggplot2::aes(x = raw_score, y = score,
                                                   text = hover_text)) +
        ggplot2::geom_hex(bins = 50) +
        ggplot2::scale_fill_viridis_c(name = "Count", option = "plasma")
    } else {
      p <- ggplot2::ggplot(plot_dat, ggplot2::aes(x = raw_score, y = score,
                                                   text = hover_text)) +
        ggplot2::geom_point(alpha = 0.5, size = 1.5, color = "steelblue")
    }
  }
  
  # Add reference lines at saturation thresholds
  p <- p +
    ggplot2::geom_hline(yintercept = c(-0.99, 0.99), linetype = "dashed", 
                        color = extreme_color, alpha = 0.5) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dotted", alpha = 0.3)
  
  # Highlight extreme variants if requested
  if (highlight_extreme && n_extreme > 0) {
    extreme_dat <- plot_dat |> dplyr::filter(is_extreme)
    p <- p +
      ggplot2::geom_point(
        data = extreme_dat,
        ggplot2::aes(x = raw_score, y = score),
        color = extreme_color, alpha = 0.7, size = 1.2, shape = 1
      )
  }
  
  # Labels and theme
  sample_note <- if (sampled) paste0(" | Showing ", scales::comma(max_points), " of ", scales::comma(n_total)) else ""
  
  p <- p +
    ggplot2::labs(
      title = "Hybrid Score Comparison: Quantile vs Raw",
      subtitle = paste0(
        "Extreme (|quantile| > 0.99): ", n_extreme, " entries (", pct_extreme, "%)",
        " | Dashed lines = saturation threshold",
        sample_note
      ),
      x = "Raw Score (Effect Magnitude)",
      y = "Quantile Score (Rank-based)"
    ) +
    av_theme_alpha() +
    ggplot2::theme(legend.position = "right")
  
  p
}