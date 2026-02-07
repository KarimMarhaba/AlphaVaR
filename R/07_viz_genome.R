#' Parse Coordinate Strings
#'
#' Converts strings like "chr1:100-200" or "chr1:100-200:+" into a tibble
#' with chrom, start, end, and optionally strand.
#' @keywords internal
parse_coords <- function(coord_vec) {
  # Try pattern with strand first: chr:start-end:strand
  # Strand can be +, -, or . (unstranded)
  pattern_with_strand <- "^([\\w\\d]+):(\\d+)-(\\d+):([+\\-\\.])$"
  parts <- stringr::str_match(coord_vec, pattern_with_strand)
  
  # If some didn't match, try without strand
  no_match <- is.na(parts[, 1])
  if (any(no_match)) {
    pattern_simple <- "^([\\w\\d]+):(\\d+)-(\\d+)$"
    parts_simple <- stringr::str_match(coord_vec[no_match], pattern_simple)
    
    parts[no_match, 2] <- parts_simple[, 2]
    parts[no_match, 3] <- parts_simple[, 3]
    parts[no_match, 4] <- parts_simple[, 4]
    parts[no_match, 5] <- NA_character_
  }
  
  still_na <- is.na(parts[, 2])
  if (any(still_na)) {
    warning(sprintf(
      "%d coordinates could not be parsed. Expected format 'chr:start-end' or 'chr:start-end:strand'.",
      sum(still_na)
    ))
  }
  
  dplyr::tibble(
    chrom  = parts[, 2],
    start  = as.numeric(parts[, 3]),
    end    = as.numeric(parts[, 4]),
    strand = parts[, 5]
  )
}

#' Parse Variant Position from variant_id
#'
#' Extracts genomic position from variant_id strings like "chr6:125749643:T>A".
#' @keywords internal
parse_variant_position <- function(variant_id_vec) {
  pattern <- "^([\\w\\d]+):(\\d+):([ACGT]+)>([ACGT]+)$"
  parts <- stringr::str_match(variant_id_vec, pattern)
  
  dplyr::tibble(
    var_chrom = parts[, 2],
    var_pos   = as.numeric(parts[, 3]),
    ref       = parts[, 4],
    alt       = parts[, 5]
  )
}

#' Plot Genomic Locus (Manhattan-style)
#'
#' Visualizes variants along genomic coordinates for a specific gene or region.
#' Uses the variant position from `variant_id` (format: chr:pos:ref>alt).
#'
#' @param obj An \code{AlphaVarSet} object.
#' @param gene_name The gene to plot (filters variants for this gene).
#' @param flank_bp Number of base pairs to extend the plotting window (default 500).
#' @param color_by Column to map to color (default "modality").
#'
#' @return A ggplot object.
#' @importFrom dplyr filter bind_cols group_by summarize n
#' @importFrom ggplot2 ggplot aes geom_segment geom_point facet_wrap labs theme_minimal theme element_blank scale_size_continuous scale_x_continuous
#' @importFrom stringr str_match
#' @importFrom scales comma
#' @export
av_plot_locus <- function(obj, gene_name, flank_bp = 0, color_by = "modality") {
  validate_AlphaVarSet(obj)

  dat <- obj$data
  
  if (!"variant_id" %in% names(dat)) {
    stop("No 'variant_id' column found. Required for genomic locus plots.")
  }
  if (!"gene" %in% names(dat)) {
    stop("No 'gene' column found. Required for filtering by gene.")
  }
  
  sub_dat <- dat |> dplyr::filter(gene == gene_name)
  if (nrow(sub_dat) == 0) stop(paste("No variants found for gene:", gene_name))
  
  parsed <- parse_variant_position(sub_dat$variant_id)
  plot_dat <- dplyr::bind_cols(sub_dat, parsed) |>
    dplyr::filter(!is.na(var_pos))
  
  if (nrow(plot_dat) == 0) {
    stop(paste("Could not parse variant positions for gene:", gene_name,
               "\nExpected variant_id format: 'chr:position:ref>alt'"))
  }
  
  min_pos <- min(plot_dat$var_pos) - flank_bp
  max_pos <- max(plot_dat$var_pos) + flank_bp
  chrom <- plot_dat$var_chrom[1]
  
  plot_summary <- plot_dat |>
    dplyr::group_by(var_pos, .data[[color_by]]) |>
    dplyr::summarize(
      max_score = max(abs(score), na.rm = TRUE),
      n_entries = dplyr::n(),
      .groups = "drop"
    )
  
  ggplot2::ggplot(plot_summary, ggplot2::aes(x = var_pos, xend = var_pos, y = 0, yend = max_score)) +
    ggplot2::geom_segment(ggplot2::aes(color = .data[[color_by]]), linewidth = 1.2, alpha = 0.8) +
    ggplot2::geom_point(ggplot2::aes(y = max_score, color = .data[[color_by]], size = n_entries), alpha = 0.8) +
    ggplot2::scale_size_continuous(range = c(2, 6), name = "# Entries") +
    ggplot2::scale_x_continuous(labels = scales::comma) +
    ggplot2::facet_wrap(~ .data[[color_by]], ncol = 1, scales = "free_y") +
    ggplot2::labs(
      title = paste("Genomic Context:", gene_name),
      subtitle = paste0("Region: ", chrom, ":", scales::comma(min_pos), "-", scales::comma(max_pos)),
      x = paste("Genomic Position (", chrom, ")"),
      y = "Max Absolute Score"
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      panel.grid.minor.x = ggplot2::element_blank(),
      legend.position = "right"
    )
}