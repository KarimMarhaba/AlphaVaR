#' Generate QC Summary
#'
#' Returns a compact overview of the dataset as an object of class
#' \code{AlphaVarQC}, which is a named list of three wide tibbles:
#'
#' \describe{
#'   \item{\code{overview}}{One-row tibble with high-level counts:
#'     \code{n_entries}, \code{n_variants}, \code{n_modalities}, \code{n_genes},
#'     \code{mean_score}, and \code{score_col} (active score column name).}
#'   \item{\code{numeric}}{One row per numeric column with descriptive statistics:
#'     \code{mean}, \code{median}, \code{mode}, \code{iqr},
#'     \code{min}, \code{max}, \code{range}, \code{sd}, \code{n_missing}.}
#'   \item{\code{categorical}}{One row per non-numeric column with
#'     \code{n_unique}, \code{n_missing} (\code{NA}), and \code{n_empty}
#'     (zero-length or whitespace-only strings).}
#' }
#'
#' For per-level frequency breakdowns use \code{\link{av_qc_breakdown}}.
#'
#' @param obj An object of class \code{AlphaVarSet}.
#'
#' @return An object of class \code{AlphaVarQC} (a named list). Print it for
#'   a formatted overview, or access individual tables via
#'   \code{$overview}, \code{$numeric}, \code{$categorical}.
#'
#' @importFrom dplyr n_distinct
#' @importFrom tibble tibble
#' @export
#' @examples
#' example_file <- system.file("extdata", "example_scores_adjusted.csv", package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#' av_qc_summary(obj)
av_qc_summary <- function(obj) {
  validate_AlphaVarSet(obj)

  dat       <- obj$data
  score_col <- get_sc(obj)

  # ---- 1. Overview --------------------------------------------------------
  overview <- tibble::tibble(
    n_entries    = nrow(dat),
    n_variants   = dplyr::n_distinct(dat$variant_id),
    n_modalities = if ("modality" %in% names(dat))
      dplyr::n_distinct(dat$modality) else NA_integer_,
    n_genes      = if ("gene" %in% names(dat))
      dplyr::n_distinct(dat$gene, na.rm = TRUE) else NA_integer_,
    mean_score   = mean(dat[[score_col]], na.rm = TRUE),
    score_col    = score_col
  )

  # ---- 2. Numeric (one row per column, wide) ------------------------------
  .mode_approx <- function(x) {
    x <- x[!is.na(x)]
    if (length(x) == 0L) return(NA_real_)
    as.numeric(names(sort(table(round(x, 4L)), decreasing = TRUE))[[1L]])
  }

  num_cols <- names(dat)[vapply(dat, is.numeric, logical(1L))]

  numeric_tbl <- if (length(num_cols) == 0L) {
    tibble::tibble(
      column = character(), mean = double(), median = double(), mode = double(),
      iqr = double(), min = double(), max = double(), range = double(),
      sd = double(), n_missing = integer()
    )
  } else {
    do.call(rbind, lapply(num_cols, function(col) {
      v   <- dat[[col]]
      rng <- if (all(is.na(v))) NA_real_ else diff(range(v, na.rm = TRUE))
      tibble::tibble(
        column    = col,
        mean      = mean(v, na.rm = TRUE),
        median    = stats::median(v, na.rm = TRUE),
        mode      = .mode_approx(v),
        iqr       = stats::IQR(v, na.rm = TRUE),
        min       = suppressWarnings(min(v, na.rm = TRUE)),
        max       = suppressWarnings(max(v, na.rm = TRUE)),
        range     = rng,
        sd        = stats::sd(v, na.rm = TRUE),
        n_missing = sum(is.na(v))
      )
    }))
  }

  # ---- 3. Categorical (one row per column, wide) --------------------------
  cat_cols <- names(dat)[!vapply(dat, is.numeric, logical(1L))]

  categorical_tbl <- if (length(cat_cols) == 0L) {
    tibble::tibble(
      column = character(), n_unique = integer(),
      n_missing = integer(), n_empty = integer()
    )
  } else {
    do.call(rbind, lapply(cat_cols, function(col) {
      v     <- dat[[col]]
      v_chr <- as.character(v)
      tibble::tibble(
        column    = col,
        n_unique  = dplyr::n_distinct(v, na.rm = TRUE),
        n_missing = sum(is.na(v)),
        n_empty   = sum(!is.na(v) & trimws(v_chr) == "")
      )
    }))
  }

  structure(
    list(overview = overview, numeric = numeric_tbl, categorical = categorical_tbl),
    class = "AlphaVarQC"
  )
}

#' Print method for AlphaVarQC
#'
#' Displays a formatted, section-by-section overview of the QC summary.
#'
#' @param x An \code{AlphaVarQC} object.
#' @param ... Ignored.
#' @export
print.AlphaVarQC <- function(x, ...) {
  ov <- x$overview

  cat("=== AlphaVarQC Summary ===\n")
  cat(sprintf(
    "Entries: %s  |  Variants: %s  |  Modalities: %s  |  Genes: %s\n",
    format(ov$n_entries,    big.mark = ","),
    format(ov$n_variants,   big.mark = ","),
    if (is.na(ov$n_modalities)) "N/A" else as.character(ov$n_modalities),
    if (is.na(ov$n_genes))      "N/A" else as.character(ov$n_genes)
  ))
  cat(sprintf(
    "Mean %-17s %.4f\n\n",
    paste0(ov$score_col, ":"),
    ov$mean_score
  ))

  if (nrow(x$numeric) > 0L) {
    cat("-- Numeric columns --\n")
    print(x$numeric, n = Inf)
    cat("\n")
  }

  if (nrow(x$categorical) > 0L) {
    cat("-- Categorical columns --\n")
    print(x$categorical, n = Inf)
  }

  invisible(x)
}

#' Per-Level Breakdown for a Column
#'
#' Returns a frequency table for a single column, showing count and percentage
#' of each value.  \code{NA} values are labelled \code{"(missing)"} and
#' zero-length / whitespace-only strings are labelled \code{"(empty)"}.
#'
#' @param obj An object of class \code{AlphaVarSet}.
#' @param col Character. Name of the column to break down.
#'
#' @return A tibble with columns \code{level}, \code{count}, \code{percent},
#'   sorted by descending count.
#' @importFrom tibble tibble
#' @importFrom dplyr case_when
#' @export
#' @examples
#' example_file <- system.file("extdata", "example_scores_adjusted.csv", package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#' av_qc_breakdown(obj, "modality")
av_qc_breakdown <- function(obj, col) {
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
  tibble::tibble(
    level   = names(lvl_counts),
    count   = as.integer(lvl_counts),
    percent = as.double(as.integer(lvl_counts)) / length(v) * 100
  )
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

  return(p)
}