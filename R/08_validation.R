# R/08_validation.R

#' Benchmark AlphaGenome Scores Against External Metrics
#'
#' Joins internal variant scores with an external dataframe (e.g., CADD, PhyloP, GERP++)
#' and calculates correlation statistics for cross-method validation.
#'
#' @param obj An object of class \code{AlphaVarSet}.
#' @param external_df A data.frame/tibble containing external scores.
#' @param join_by A named vector indicating the join keys, e.g.,
#'   \code{c("variant_id" = "ID_column_in_external")}. Can also be a single
#'
#'   column name if identical in both datasets.
#' @param external_score_col Character. The name of the column in \code{external_df}
#'   containing the numeric scores.
#' @param metric_name Character. Optional name for the external metric (e.g., "CADD").
#'   Defaults to the value of \code{external_score_col}.
#' @param method Character. Correlation method: "spearman" (default, rank-based) or "pearson".
#' @param sample_n Integer. If provided, sample exactly this many unique variants from
#'   each dataset before joining (overrides \code{max_n}).
#' @param max_n Integer. Maximum number of unique variants to use from each dataset
#'   (default: 5000). Set to \code{NULL} to disable sampling.
#' @param sample_seed Integer. Random seed for reproducible sampling. If \code{NULL},
#'
#'   sampling is non-deterministic.
#'
#' @return A list containing:
#' \itemize{
#'   \item \code{joined_data}: The merged tibble (inner join).
#'   \item \code{stats}: A named vector with correlation statistics (rho, R, p_value, n_overlap).
#'   \item \code{metric_name}: Name of the external metric.
#'   \item \code{labels}: Metadata for plotting.
#' }
#'
#' @details
#' The function performs an inner join, so only variants present in both datasets
#' are included. If variant IDs are formatted differently (e.g., "chr1:100-A-G" vs
#' "1-100-A-G"), the join will fail silently. A warning is issued if the overlap is 0.
#'
#' @export
#' @importFrom dplyr inner_join
#' @importFrom stats cor.test sd
#' @examples
#' \dontrun{
#' # Benchmark against external CADD scores
#' external_data <- data.frame(variant_id = obj$data$variant_id, cadd_score = runif(100))
#' result <- av_benchmark_scores(obj, external_data, external_score_col = "cadd_score")
#' result$stats
#' }
av_benchmark_scores <- function(
  obj,
  external_df,
  join_by = "variant_id",
  external_score_col,
  metric_name = NULL,
  method = "spearman",
  # Memory-safety: limit rows by sampling when inputs are large
  sample_n = NULL,
  max_n = 5000,
  sample_seed = NULL
) {

  # Input Validation

  stopifnot(inherits(obj, "AlphaVarSet"))
  stopifnot(is.data.frame(external_df))

  if (!external_score_col %in% colnames(external_df)) {
    stop(paste0("Column '", external_score_col, "' not found in external_df. ",
                "Available columns: ", paste(colnames(external_df), collapse = ", ")))
  }

  if (is.null(metric_name)) {
    metric_name <- external_score_col
  }

  # Prepare Internal Data
  internal_data <- obj$data

  # Memory-safety: if internal data is large, sample unique variant_ids first
  # `sample_n` overrides `max_n` when provided; if NULL we use `max_n` threshold.
  if (!is.null(sample_seed)) {
    set.seed(sample_seed)
  }

  n_internal <- nrow(internal_data)
  sample_limit <- if (!is.null(sample_n)) sample_n else max_n
  if (!is.null(sample_limit) && n_internal > sample_limit) {
    warning(
      sprintf("Large internal dataset (%d rows). Auto-sampling %d unique variants to limit memory usage.",
              n_internal, sample_limit)
    )
    # sample unique variant_id rows
    internal_data <- internal_data |>
      dplyr::distinct(variant_id, .keep_all = TRUE) |>
      dplyr::slice_sample(n = sample_limit)
  }

  # If external_df is very large, optionally sample it as well (by join key)
  n_external <- nrow(external_df)
  if (!is.null(sample_seed)) {
    set.seed(sample_seed + 1L)
  }
  if (!is.null(sample_limit) && n_external > sample_limit) {
    warning(
      sprintf("Large external dataset (%d rows). Auto-sampling %d unique join keys to limit memory usage.",
              n_external, sample_limit)
    )
    # Determine external join column name (when join_by is named or scalar)
    join_key_ext <- if (is.null(names(join_by))) join_by else unname(join_by)
    # ensure we pick unique keys then sample
    external_df <- external_df |>
      dplyr::distinct(.data[[join_key_ext]], .keep_all = TRUE) |>
      dplyr::slice_sample(n = sample_limit)
  }

  # Perform Inner Join
  joined_df <- dplyr::inner_join(internal_data, external_df, by = join_by)

  n_overlap <- nrow(joined_df)

  # Critical: Warn if overlap is 0 (likely ID format mismatch)
  if (n_overlap == 0) {
    warning(
      "0 overlapping variants found! The join returned no matches.\n",
      "This often indicates a variant ID format mismatch between datasets.\n",
      "  - Internal IDs look like: '", head(internal_data$variant_id, 1), "'\n",
      "  - External IDs look like: '", head(external_df[[names(join_by)[1]]], 1), "'\n",
      "Check if the ID formats are compatible."
    )
    return(list(
      joined_data = joined_df,
      stats = c(rho = NA, R = NA, p_value = NA, n_overlap = 0),
      metric_name = metric_name,
      labels = list(x = "AlphaGenome Score", y = metric_name)
    ))
  }

  if (n_overlap < 3) {
    warning("Less than 3 overlapping variants found. Correlation statistics may be unreliable.")
  }

  # Extract vectors for correlation
  vec_internal <- joined_df$score
  vec_external <- joined_df[[external_score_col]]

  # Check for constant values (undefined correlation)
  if (sd(vec_internal, na.rm = TRUE) == 0 || sd(vec_external, na.rm = TRUE) == 0) {
    warning("One or both score vectors have zero variance. Correlation is undefined.")
    return(list(
      joined_data = joined_df,
      stats = c(rho = NA, R = NA, p_value = NA, n_overlap = n_overlap),
      metric_name = metric_name,
      labels = list(x = "AlphaGenome Score", y = metric_name)
    ))
  }

  # Calculate Spearman correlation (primary)
  # exact = FALSE avoids "cannot compute exact p-value with ties" warning;
  # the asymptotic approximation is appropriate for real-world score data
  cor_spearman <- stats::cor.test(vec_internal, vec_external, method = "spearman", exact = FALSE)

  # Calculate Pearson correlation (secondary)
  cor_pearson <- stats::cor.test(vec_internal, vec_external, method = "pearson")

  # Standardize output: add external_score column for plotting
  joined_df$external_score <- vec_external

  stats_vec <- c(
    rho = unname(cor_spearman$estimate),
    R = unname(cor_pearson$estimate),
    p_value = cor_spearman$p.value,
    n_overlap = n_overlap
  )

  result <- list(
    joined_data = joined_df,
    stats = stats_vec,
    metric_name = metric_name,
    labels = list(
      x = "AlphaGenome Score",
      y = metric_name
    )
  )

  return(result)
}

#' Plot Benchmark Scatterplot
#'
#' Visualizes the correlation between AlphaGenome scores and an external metric
#' with publication-ready formatting.
#'
#' @param benchmark_result The list output from \code{av_benchmark_scores}.
#' @param show_quadrants Logical. If TRUE, adds reference lines at the percentile
#'   cutoffs to visualize quadrants (default: FALSE).
#' @param percentile Numeric. Percentile for quadrant cutoffs (default: 0.9 = 90th).
#' @param density_threshold Integer. If N > this value, use hex binning instead of
#'   points to avoid overplotting (default: 1000).
#' @param alpha Numeric. Transparency of points when using geom_point (default: 0.5).
#'
#' @return A ggplot object.
#' @eval AlphaVaR:::av_doc_plot_info("benchmark_scatter")
#' @export
#' @importFrom ggplot2 ggplot aes geom_point geom_hex geom_smooth geom_vline geom_hline
#' @importFrom ggplot2 labs theme_minimal annotate scale_fill_viridis_c
#' @importFrom stats quantile
#' @examples
#' \dontrun{
#' result <- av_benchmark_scores(obj, external_df, external_score_col = "cadd")
#' av_plot_benchmark_scatter(result)
#' }
av_plot_benchmark_scatter <- function(benchmark_result, show_quadrants = FALSE,
                                       percentile = 0.9, density_threshold = 1000,
                                       alpha = 0.5) {

  data <- benchmark_result$joined_data
  stats <- benchmark_result$stats
  lbls <- benchmark_result$labels
  metric_name <- benchmark_result$metric_name

  n_points <- nrow(data)

  # Correlation annotation text
  cor_text <- paste0(
    "Spearman \u03C1 = ", round(stats["rho"], 3), "\n",
    "Pearson R = ", round(stats["R"], 3), "\n",
    "p < ", format.pval(stats["p_value"], digits = 2), "\n",
    "N = ", format(stats["n_overlap"], big.mark = ",")
  )

  # Base plot
  p <- ggplot2::ggplot(data, ggplot2::aes(x = .data$score, y = .data$external_score))

  # Smart density handling: use hex for large datasets
  if (n_points > density_threshold) {
    p <- p +
      ggplot2::geom_hex(bins = 50) +
      ggplot2::scale_fill_viridis_c(option = "plasma", name = "Count")
  } else {
    p <- p +
      ggplot2::geom_point(alpha = alpha, color = "#2c3e50", size = 1.5)
  }

  # Add regression line
  p <- p +
    ggplot2::geom_smooth(
      method = "lm",
      color = "#e74c3c",
      se = TRUE,
      linetype = "dashed",
      linewidth = 1
    )

  # Add quadrant lines if requested
  if (show_quadrants) {
    cut_internal <- stats::quantile(data$score, probs = percentile, na.rm = TRUE)
    cut_external <- stats::quantile(data$external_score, probs = percentile, na.rm = TRUE)

    p <- p +
      ggplot2::geom_vline(
        xintercept = cut_internal,
        linetype = "dashed",
        color = "#3498db",
        linewidth = 0.8,
        alpha = 0.8
      ) +
      ggplot2::geom_hline(
        yintercept = cut_external,
        linetype = "dashed",
        color = "#3498db",
        linewidth = 0.8,
        alpha = 0.8
      ) +
      # Add quadrant labels
      ggplot2::annotate(
        "text",
        x = max(data$score, na.rm = TRUE) * 0.95,
        y = min(data$external_score, na.rm = TRUE) + diff(range(data$external_score, na.rm = TRUE)) * 0.05,
        label = "Novelty\nCandidates",
        hjust = 1,
        vjust = 0,
        size = 3,
        color = "#27ae60",
        fontface = "bold"
      ) +
      ggplot2::annotate(
        "text",
        x = max(data$score, na.rm = TRUE) * 0.95,
        y = max(data$external_score, na.rm = TRUE) * 0.95,
        label = "Consensus\nHigh",
        hjust = 1,
        vjust = 1,
        size = 3,
        color = "#8e44ad",
        fontface = "bold"
      )
  }

  # Labels and theme
  p <- p +
    ggplot2::labs(
      title = paste("AlphaGenome vs.", metric_name),
      subtitle = paste0("Cross-method validation (N = ", format(n_points, big.mark = ","), " variants)"),
      x = lbls$x,
      y = lbls$y
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold"),
      panel.grid.minor = ggplot2::element_blank()
    ) +
    # Add correlation stats annotation
    ggplot2::annotate(
      "label",
      x = -Inf,
      y = Inf,
      label = cor_text,
      hjust = -0.05,
      vjust = 1.1,
      size = 3.5,
      fill = "white",
      alpha = 0.9,
      linewidth = 0.5
    )

  return(p)
}

#' Analyze Score Discordance (Quadrant Classification)
#'
#' Classifies variants into quadrants based on AlphaGenome and external score
#' agreement. Identifies "Novelty Candidates" - variants with high AlphaGenome
#' scores but low external scores.
#'
#' @param benchmark_result The list output from \code{av_benchmark_scores}.
#' @param percentile Numeric. Percentile cutoff for "high" scores (default: 0.9 = 90th).
#' @param cutoff_internal Numeric. Optional absolute cutoff for internal scores.
#'   If provided with \code{use_percentile = FALSE}, overrides percentile-based cutoff.
#' @param cutoff_external Numeric. Optional absolute cutoff for external scores.
#' @param use_percentile Logical. If TRUE (default), use percentile-based cutoffs.
#'   If FALSE, use the absolute cutoffs provided.
#'
#' @return A list containing:
#' \itemize{
#'   \item \code{data}: The joined data with a new \code{classification} column.
#'   \item \code{cutoffs}: Named vector with the internal and external cutoffs used.
#'   \item \code{summary}: Named vector with counts per quadrant.
#'   \item \code{percentile}: The percentile used (if applicable).
#' }
#'
#' @details
#' Quadrant classifications:
#' \itemize{
#'   \item \strong{consensus_high}: High Alpha, High External (validation).
#'   \item \strong{consensus_low}: Low Alpha, Low External (likely benign).
#'   \item \strong{novelty_candidate}: High Alpha, Low External (thesis gold!).
#'   \item \strong{missed}: Low Alpha, High External (potential false negatives).
#' }
#'
#' @export
#' @importFrom dplyr mutate case_when
#' @importFrom stats quantile
#' @examples
#' \dontrun{
#' result <- av_benchmark_scores(obj, external_df, external_score_col = "cadd")
#' discordance <- av_analyze_discordance(result, percentile = 0.9)
#' discordance$summary
#' }
av_analyze_discordance <- function(benchmark_result, percentile = 0.9,
                                    cutoff_internal = NULL, cutoff_external = NULL,
                                    use_percentile = TRUE) {

  df <- benchmark_result$joined_data

  if (nrow(df) == 0) {
    warning("No data to analyze. Returning empty result.")
    return(list(
      data = df,
      cutoffs = c(internal = NA, external = NA),
      summary = c(consensus_high = 0, consensus_low = 0, novelty_candidate = 0, missed = 0),
      percentile = percentile
    ))
  }

  # Determine cutoffs
  if (use_percentile) {
    cut_internal <- stats::quantile(df$score, probs = percentile, na.rm = TRUE)
    cut_external <- stats::quantile(df$external_score, probs = percentile, na.rm = TRUE)
  } else {
    if (is.null(cutoff_internal) || is.null(cutoff_external)) {
      stop("When use_percentile = FALSE, both cutoff_internal and cutoff_external must be provided.")
    }
    cut_internal <- cutoff_internal
    cut_external <- cutoff_external
  }

  # Classify variants into quadrants
  df <- df |>
    dplyr::mutate(
      classification = dplyr::case_when(
        .data$score >= cut_internal & .data$external_score >= cut_external ~ "consensus_high",
        .data$score < cut_internal & .data$external_score < cut_external ~ "consensus_low",
        .data$score >= cut_internal & .data$external_score < cut_external ~ "novelty_candidate",
        .data$score < cut_internal & .data$external_score >= cut_external ~ "missed",
        TRUE ~ NA_character_
      )
    )

  # Summary counts
  summary_counts <- c(
    consensus_high = sum(df$classification == "consensus_high", na.rm = TRUE),
    consensus_low = sum(df$classification == "consensus_low", na.rm = TRUE),
    novelty_candidate = sum(df$classification == "novelty_candidate", na.rm = TRUE),
    missed = sum(df$classification == "missed", na.rm = TRUE)
  )

  result <- list(
    data = df,
    cutoffs = c(internal = unname(cut_internal), external = unname(cut_external)),
    summary = summary_counts,
    percentile = if (use_percentile) percentile else NA
  )

  return(result)
}

# ==============================================================================
# Legacy Functions (Aliased for Backwards Compatibility)
# ==============================================================================

#' Compare Internal Scores with External Data
#'
#' @description
#' This function is soft-deprecated in favor of \code{\link{av_benchmark_scores}}.
#' It is kept for backwards compatibility.
#'
#' @inheritParams av_benchmark_scores
#' @param method Character. Correlation method: "pearson", "kendall", or "spearman" (default).
#'
#' @return A list containing joined data and correlation statistics.
#' @export
#' @importFrom dplyr inner_join
#' @importFrom stats cor.test
#' @examples
#' \dontrun{
#' result <- av_compare_scores(obj, external_df, external_score_col = "cadd")
#' result$correlation
#' }
av_compare_scores <- function(obj, external_df, join_by = "variant_id",
                               external_score_col, method = "spearman") {

  # Input Validation
  stopifnot(inherits(obj, "AlphaVarSet"))
  stopifnot(is.data.frame(external_df))

  if (!external_score_col %in% colnames(external_df)) {
    stop(paste("Column", external_score_col, "not found in external_df."))
  }

  # Prepare Internal Data
  internal_data <- obj$data

  # Perform Inner Join
  joined_df <- dplyr::inner_join(internal_data, external_df, by = join_by)

  if (nrow(joined_df) < 3) {
    warning("Less than 3 overlapping variants found. Correlation might be meaningless.")
  }

  # Extract vectors for correlation
  vec_internal <- joined_df$score
  vec_external <- joined_df[[external_score_col]]

  # Calculate Correlation
  cor_res <- stats::cor.test(vec_internal, vec_external, method = method)

  # Standardize Output for Plotting
  plot_data <- joined_df
  plot_data$external_score <- vec_external

  result <- list(
    joined_data = plot_data,
    stats = cor_res,
    correlation = list(
      method = method,
      estimate = cor_res$estimate[[1]],
      p.value = cor_res$p.value
    ),
    labels = list(
      x = "AlphaGenome Score",
      y = external_score_col
    )
  )

  return(result)
}

#' Plot Score Comparison (Scatterplot)
#'
#' Visualizes the correlation between AlphaGenome scores and an external metric.
#'
#' @param comparison_result The list output from \code{av_compare_scores}.
#' @param alpha Numeric. Transparency of points (default 0.6).
#'
#' @return A ggplot object.
#' @export
#' @importFrom ggplot2 ggplot aes geom_point geom_smooth labs theme_minimal annotate
#' @examples
#' \dontrun{
#' result <- av_compare_scores(obj, external_df, external_score_col = "cadd")
#' av_plot_compare_scatter(result)
#' }
av_plot_compare_scatter <- function(comparison_result, alpha = 0.6) {
  
  data <- comparison_result$joined_data
  cor_stats <- comparison_result$correlation
  lbls <- comparison_result$labels
  
  # Create Label Text
  cor_text <- paste0(
    tools::toTitleCase(cor_stats$method), ": ", 
    round(cor_stats$estimate, 3), 
    "\n(p < ", format.pval(cor_stats$p.value, digits = 3), ")"
  )
  
  p <- ggplot2::ggplot(data, ggplot2::aes(x = .data$score, y = .data$external_score)) +
    ggplot2::geom_point(alpha = alpha, color = "#2c3e50") +
    ggplot2::geom_smooth(method = "lm", color = "#e74c3c", se = TRUE, linetype = "dashed") +
    ggplot2::labs(
      title = paste("Validation vs.", lbls$y),
      subtitle = paste("N =", nrow(data), "overlapping variants"),
      x = lbls$x,
      y = lbls$y
    ) +
    ggplot2::theme_minimal() +
    # Add correlation text inside the plot
    ggplot2::annotate(
      "text", 
      x = -Inf, y = Inf, 
      label = cor_text, 
      hjust = -0.1, vjust = 1.5, 
      size = 5, fontface = "italic"
    )
    
  return(p)
}

#' Analyze Top-Hit Overlap
#'
#' Calculates the overlap of the top X% variants between AlphaGenome and external scores.
#' Useful for checking if the model prioritizes similar variants ("Venn Diagram logic").
#'
#' @param comparison_result The list output from \code{av_compare_scores}.
#' @param top_percentile Numeric. Cutoff for top hits (e.g., 0.01 for top 1%).
#' @param high_is_good Logical. If TRUE, high scores are top hits. If FALSE (e.g. p-values), low scores are top.
#'
#' @return A list with the confusion matrix and overlap counts.
#' @export
#' @importFrom stats quantile
#' @examples
#' \dontrun{
#' result <- av_compare_scores(obj, external_df, external_score_col = "cadd")
#' overlap <- av_analyze_overlap(result, top_percentile = 0.05)
#' overlap$counts
#' }
av_analyze_overlap <- function(comparison_result, top_percentile = 0.05, high_is_good = TRUE) {
  
  df <- comparison_result$joined_data
  
  # Determine cutoffs
  probs <- if(high_is_good) (1 - top_percentile) else top_percentile
  
  cut_internal <- stats::quantile(df$score, probs = probs, names = FALSE)
  cut_external <- stats::quantile(df$external_score, probs = probs, names = FALSE)
  
  # Label Logic
  if (high_is_good) {
    df$top_internal <- df$score >= cut_internal
    df$top_external <- df$external_score >= cut_external
  } else {
    df$top_internal <- df$score <= cut_internal
    df$top_external <- df$external_score <= cut_external
  }
  
  # Venn / Confusion logic
  # Both Top
  n_intersect <- sum(df$top_internal & df$top_external)
  # Only Alpha
  n_alpha_only <- sum(df$top_internal & !df$top_external)
  # Only External
  n_ext_only <- sum(!df$top_internal & df$top_external)
  # Neither
  n_neither <- sum(!df$top_internal & !df$top_external)
  
  return(list(
    cutoff_percentile = top_percentile,
    cutoffs = c(internal = cut_internal, external = cut_external),
    counts = c(
      intersection = n_intersect,
      alpha_only = n_alpha_only,
      external_only = n_ext_only,
      neither = n_neither
    ),
    overlap_fraction = n_intersect / (n_intersect + n_alpha_only + n_ext_only)
  ))
}

#' Plot Venn Diagram of Top Hits
#'
#' Visualizes the overlap of top-ranked variants between AlphaGenome and external scores
#' using a 2-circle Venn diagram.
#'
#' @param overlap_result The list output from \code{av_analyze_overlap}.
#' @param fill_colors Character vector of length 2. Colors for the circles (default: AlphaVaR blue and External grey/red).
#'
#' @return A ggplot object.
#' @eval AlphaVaR:::av_doc_plot_info("compare_venn")
#' @export
#' @importFrom ggplot2 ggplot geom_polygon annotate theme_void labs coord_fixed scale_fill_identity aes
#' @importFrom tibble tibble
#' @examples
#' \dontrun{
#' result <- av_compare_scores(obj, external_df, external_score_col = "cadd")
#' overlap <- av_analyze_overlap(result)
#' av_plot_compare_venn(overlap)
#' }
av_plot_compare_venn <- function(overlap_result, fill_colors = c("#3498db", "#e74c3c")) {
  
  counts <- overlap_result$counts
  
  # Helper to generate circle coordinates
  # We use simple trigonometry to draw circles without needing 'ggforce'
  get_circle <- function(center_x, center_y, radius = 1.5) {
    theta <- seq(0, 2 * pi, length.out = 200)
    tibble::tibble(
      x = center_x + radius * cos(theta),
      y = center_y + radius * sin(theta)
    )
  }
  
  # Create Data for Plotting
  # Left Circle: AlphaVaR (Center -1, 0)
  c1 <- get_circle(-0.8, 0)
  c1$group <- "AlphaVaR"
  c1$fill <- fill_colors[1]
  
  # Right Circle: External (Center 1, 0)
  c2 <- get_circle(0.8, 0)
  c2$group <- "External"
  c2$fill <- fill_colors[2]
  
  plot_df <- rbind(c1, c2)
  
  # Labels positions
  # Left (Alpha Only), Center (Intersection), Right (External Only)
  label_df <- tibble::tibble(
    x = c(-1.5, 0, 1.5),
    y = c(0, 0, 0),
    label = c(
      paste0("AlphaVaR\nOnly\n", counts["alpha_only"]),
      paste0("Overlap\n", counts["intersection"]),
      paste0("External\nOnly\n", counts["external_only"])
    ),
    color = c("white", "white", "white") # Text color
  )
  
  # Title info
  pct <- overlap_result$cutoff_percentile * 100
  
  # Plotting
  p <- ggplot2::ggplot() +
    # Draw Circles
    ggplot2::geom_polygon(
      data = plot_df,
      ggplot2::aes(x = .data$x, y = .data$y, group = .data$group, fill = .data$fill),
      alpha = 0.6,
      color = "white"
    ) +
    # Add Text Labels
    ggplot2::annotate(
      "text", x = label_df$x, y = label_df$y, label = label_df$label,
      size = 5, fontface = "bold", color = "white" # Contrast text
    ) +
    # Settings
    ggplot2::scale_fill_identity() +
    ggplot2::coord_fixed() +
    ggplot2::theme_void() + # Remove axes/grid
    ggplot2::labs(
      title = paste0("Top ", pct, "% Hits Overlap"),
      subtitle = paste0("Intersection Count: ", counts["intersection"])
    )
  
  return(p)
}