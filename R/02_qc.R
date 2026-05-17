#' Generate QC Summary
#'
#' Returns a compact field-coverage overview as an \code{AlphaVarQC} object.
#' The \code{$summary} tibble contains one row per tracked field showing the
#' number of unique values, missing values (\code{NA}), and empty values
#' (zero-length or whitespace-only strings). A special \code{"entries"} row
#' reports the total row count.
#'
#' The default tracked fields are \code{variant_id}, \code{coords},
#' \code{gene}, \code{modality}, \code{transcription_factor},
#' \code{histone_mark}, and \code{gtex_tissue}. Fields not present in the
#' data are silently skipped. Fields in \code{extra_cols} that are not found
#' in the data produce a warning and are skipped.
#'
#' @param obj An object of class \code{AlphaVarSet}.
#' @param extra_cols Character vector of additional column names (internal
#'   names as they exist in \code{obj$data}) to include in the summary.
#'
#' @return An object of class \code{AlphaVarQC}, a named list with:
#' \describe{
#'   \item{\code{$summary}}{Tibble with columns \code{field}, \code{n_unique},
#'     \code{n_missing}, \code{n_empty}.}
#'   \item{\code{$score_col}}{Name of the currently active score column.}
#'   \item{\code{$mean_score}}{Mean of the active score column.}
#'   \item{\code{$breakdowns}}{Named list, initially empty. Populate with
#'     \code{av_qc_breakdown()} results for reuse in reports or Shiny.}
#' }
#'
#' @importFrom dplyr n_distinct bind_rows
#' @importFrom tibble tibble
#' @export
#' @examples
#' example_file <- system.file("extdata", "example_scores_adjusted.csv", package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#' av_qc_summary(obj)
#' av_qc_summary(obj, extra_cols = c("biosample_type", "data_source"))
av_qc_summary <- function(obj, extra_cols = NULL) {
  validate_AlphaVarSet(obj)

  dat       <- obj$data
  score_col <- get_sc(obj)

  # Warn about unknown extra_cols before silently dropping them
  if (length(extra_cols) > 0L) {
    unknown <- setdiff(extra_cols, names(dat))
    if (length(unknown) > 0L) {
      warning(
        "The following columns in extra_cols were not found in data and are skipped: ",
        paste(unknown, collapse = ", "),
        call. = FALSE
      )
    }
    # "entries" as an extra column would create a duplicate row
    if ("entries" %in% extra_cols) {
      warning(
        "'entries' is a reserved field name and cannot be used in extra_cols.",
        call. = FALSE
      )
      extra_cols <- setdiff(extra_cols, "entries")
    }
  }

  default_fields <- c("variant_id", "scored_interval", "gene_name", "output_type",
                      "transcription_factor", "histone_mark", "gtex_tissue")
  all_fields <- union(default_fields, extra_cols)
  present    <- intersect(all_fields, names(dat))

  n <- nrow(dat)

  entries_row <- tibble::tibble(
    field       = "entries",
    n_unique    = n,
    pct_unique  = 100,
    n_missing   = 0L,
    pct_missing = 0,
    n_empty     = 0L,
    pct_empty   = 0
  )

  field_rows <- dplyr::bind_rows(lapply(present, function(col) {
    v         <- dat[[col]]
    n_uniq    <- dplyr::n_distinct(v, na.rm = TRUE)
    n_miss    <- sum(is.na(v))
    n_emp     <- qc_n_empty(v)
    tibble::tibble(
      field       = col,
      n_unique    = n_uniq,
      pct_unique  = if (n == 0L) NA_real_ else round(n_uniq  / n * 100, 2L),
      n_missing   = n_miss,
      pct_missing = if (n == 0L) NA_real_ else round(n_miss  / n * 100, 2L),
      n_empty     = n_emp,
      pct_empty   = if (n == 0L) NA_real_ else round(n_emp   / n * 100, 2L)
    )
  }))

  structure(
    list(
      summary    = dplyr::bind_rows(entries_row, field_rows),
      score_col  = score_col,
      mean_score = mean(dat[[score_col]], na.rm = TRUE),
      breakdowns = list()
    ),
    class = "AlphaVarQC"
  )
}

#' Print method for AlphaVarQC
#'
#' @param x An \code{AlphaVarQC} object.
#' @param ... Ignored.
#' @export
print.AlphaVarQC <- function(x, ...) {
  cat("=== AlphaVarQC Summary ===\n")
  cat(sprintf("Score column: %-20s Mean: %.4f\n\n", x$score_col, x$mean_score))
  print(x$summary, n = Inf)
  invisible(x)
}

#' Per-Level Breakdown for a Column
#'
#' Returns a frequency table for a single column, showing count and percentage
#' of each value. \code{NA} values are labelled \code{"(missing)"} and
#' zero-length / whitespace-only strings are labelled \code{"(empty)"}.
#'
#' When \code{extended = TRUE}, score statistics (mean, median, mode, IQR,
#' min, max, range, sd) for the active score column are appended per level.
#' A warning is issued because these statistics are aggregated across all
#' grouping variables and have limited biological interpretability.
#'
#' @param obj An object of class \code{AlphaVarSet}.
#' @param col Character. Internal column name (as it exists in \code{obj$data}).
#' @param extended Logical. If \code{TRUE}, appends per-level score statistics
#'   and emits a warning about their limited interpretability.
#'
#' @return A tibble with columns \code{level}, \code{count}, \code{percent}
#'   (and score statistics when \code{extended = TRUE}), sorted by descending
#'   count.
#' @importFrom tibble tibble
#' @importFrom dplyr case_when left_join bind_rows
#' @export
#' @examples
#' example_file <- system.file("extdata", "example_scores_adjusted.csv", package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#' av_qc_breakdown(obj, "output_type")
#' av_qc_breakdown(obj, "output_type", extended = TRUE)
av_qc_breakdown <- function(obj, col, extended = FALSE) {
  validate_AlphaVarSet(obj)

  if (!col %in% names(obj$data)) {
    stop("Column '", col, "' not found in data.", call. = FALSE)
  }

  v     <- obj$data[[col]]
  v_chr <- as.character(v)
  v_lab <- dplyr::case_when(
    is.na(v)            ~ "(missing)",
    trimws(v_chr) == "" ~ "(empty)",
    TRUE                ~ v_chr
  )

  lvl_counts <- sort(table(v_lab), decreasing = TRUE)
  result <- tibble::tibble(
    level   = names(lvl_counts),
    count   = as.integer(lvl_counts),
    percent = as.double(as.integer(lvl_counts)) / length(v) * 100
  )

  if (extended) {
    score_col <- get_sc(obj)
    dat       <- obj$data

    warning(
      "Score statistics in av_qc_breakdown(extended = TRUE) are aggregated across ALL ",
      "output types, tissues, and other grouping variables. They reflect a mixture of ",
      "contexts and have limited biological interpretability. ", "\n",
      "Active score column: '", score_col, "'.",
      call. = FALSE
    )

    score_stats <- dplyr::bind_rows(lapply(result$level, function(lvl) {
      rows <- switch(lvl,
        "(missing)" = is.na(v),
        "(empty)"   = !is.na(v) & trimws(v_chr) == "",
        !is.na(v) & v_chr == lvl
      )
      sv <- dat[[score_col]][rows]
      tibble::tibble(
        level  = lvl,
        mean   = mean(sv, na.rm = TRUE),
        median = stats::median(sv, na.rm = TRUE),
        mode   = qc_mode_approx(sv),
        iqr    = stats::IQR(sv, na.rm = TRUE),
        min    = if (all(is.na(sv))) NA_real_ else min(sv, na.rm = TRUE),
        max    = if (all(is.na(sv))) NA_real_ else max(sv, na.rm = TRUE),
        range  = if (all(is.na(sv))) NA_real_ else diff(range(sv, na.rm = TRUE)),
        sd     = stats::sd(sv, na.rm = TRUE)
      )
    }))

    result <- dplyr::left_join(result, score_stats, by = "level")
  }

  result
}

#' Plot Score Distribution (QC)
#'
#' Visualizes the distribution of the active score column to check for
#' artifacts, batch effects, or unexpected distributional patterns.
#' The plot title and axis labels reflect the currently active score mode
#' (\code{"Quantile Score"} or \code{"Raw Score"}).
#'
#' @param obj An object of class \code{AlphaVarSet}.
#' @param type Plot type: \code{"histogram"} (default) or \code{"density"}.
#' @return A ggplot object.
#' @eval AlphaVaR:::av_doc_plot_info("qc_dist")
#' @importFrom ggplot2 ggplot aes geom_histogram geom_density labs
#' @export
#' @examples
#' example_file <- system.file("extdata", "example_scores_adjusted.csv", package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#' av_plot_qc_dist(obj, type = "density")
av_plot_qc_dist <- function(obj, type = c("histogram", "density")) {
  validate_AlphaVarSet(obj)
  type <- match.arg(type)

  score_col  <- get_sc(obj)
  score_mode <- if (score_col == "raw_score") "Raw Score" else "Quantile Score"
  y_lab      <- if (type == "histogram") "Count" else "Density"

  p <- ggplot2::ggplot(obj$data, ggplot2::aes(x = .data[[score_col]])) +
    av_theme_alpha() +
    ggplot2::labs(
      title    = paste0("QC: Score Distribution (", score_mode, ")"),
      subtitle = paste0("n = ", format(nrow(obj$data), big.mark = ",")),
      x        = score_mode,
      y        = y_lab
    )

  if (type == "histogram") {
    p <- p + ggplot2::geom_histogram(bins = 50, fill = "steelblue", alpha = 0.7)
  } else {
    p <- p + ggplot2::geom_density(fill = "steelblue", alpha = 0.4)
  }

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
#' av_plot_score_hybrid(obj, color_by = "output_type")
#' }
#'
#' @importFrom ggplot2 ggplot aes geom_point geom_hex geom_vline geom_hline
#'   scale_color_viridis_d scale_fill_viridis_c labs theme_minimal annotate
#' @eval AlphaVaR:::av_doc_plot_info("score_hybrid")
#' @export
av_plot_score_hybrid <- function(obj, color_by = NULL, highlight_extreme = TRUE, extreme_color = "#E41A1C", max_points = 10000) {
  validate_AlphaVarSet(obj)

  dat <- obj$data

  if (!"raw_score" %in% names(dat)) {
    stop(
      "Cannot create hybrid plot: 'raw_score' column not found in data.\n",
      "This plot requires both 'quantile_score' and 'raw_score' columns."
    )
  }

  if (!"quantile_score" %in% names(dat)) {
    stop("Cannot create hybrid plot: 'quantile_score' column not found in data.")
  }

  plot_dat <- dat |>
    dplyr::filter(!is.na(quantile_score), !is.na(raw_score)) |>
    dplyr::mutate(
      is_extreme = abs(quantile_score) > 0.99,
      hover_text = paste0(
        "Quantile: ", round(quantile_score, 4), "\n",
        "Raw: ", round(raw_score, 4),
        dplyr::if_else(
          !is.na(variant_id),
          paste0("\nVariant: ", variant_id),
          ""
        )
      )
    )

  n_total <- nrow(plot_dat)
  sampled <- FALSE
  if (n_total > max_points) {
    set.seed(42)
    plot_dat <- plot_dat[sample(seq_len(n_total), max_points), ]
    sampled <- TRUE
  }

  n_extreme   <- sum(plot_dat$is_extreme)
  pct_extreme <- round(100 * n_extreme / nrow(plot_dat), 1)

  if (!is.null(color_by) && color_by %in% names(plot_dat)) {
    p <- ggplot2::ggplot(plot_dat, ggplot2::aes(x = raw_score, y = quantile_score,
                                                 text = hover_text)) +
      ggplot2::geom_point(ggplot2::aes(color = .data[[color_by]]),
                          alpha = 0.6, size = 1) +
      ggplot2::scale_color_viridis_d()
  } else if (nrow(plot_dat) > 1000) {
    p <- ggplot2::ggplot(plot_dat, ggplot2::aes(x = raw_score, y = quantile_score,
                                                 text = hover_text)) +
      ggplot2::geom_hex(bins = 50) +
      ggplot2::scale_fill_viridis_c(name = "Count", option = "plasma")
  } else {
    p <- ggplot2::ggplot(plot_dat, ggplot2::aes(x = raw_score, y = quantile_score,
                                                 text = hover_text)) +
      ggplot2::geom_point(alpha = 0.5, size = 1.5, color = "steelblue")
  }

  p <- p +
    ggplot2::geom_hline(yintercept = c(-0.99, 0.99), linetype = "dashed",
                        color = extreme_color, alpha = 0.5) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dotted", alpha = 0.3)

  if (highlight_extreme && n_extreme > 0) {
    extreme_dat <- plot_dat |> dplyr::filter(is_extreme)
    p <- p +
      ggplot2::geom_point(
        data = extreme_dat,
        ggplot2::aes(x = raw_score, y = quantile_score),
        color = extreme_color, alpha = 0.7, size = 1.2, shape = 1
      )
  }

  sample_note <- if (sampled)
    paste0(" | Showing ", scales::comma(max_points), " of ", scales::comma(n_total))
  else ""

  p +
    ggplot2::labs(
      title    = "Hybrid Score Comparison: Quantile vs Raw",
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
}

# Internal helpers ------------------------------------------------------------

qc_mode_approx <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0L) return(NA_real_)
  as.numeric(names(sort(table(round(x, 4L)), decreasing = TRUE))[[1L]])
}

qc_n_empty <- function(v) {
  v_chr <- as.character(v)
  sum(!is.na(v) & trimws(v_chr) == "")
}
