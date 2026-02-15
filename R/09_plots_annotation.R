#' Visualize Genomic Annotation Landscape
#'
#' Creates publication-ready plots summarizing the genomic context of variants
#' in an annotated \code{AlphaVarSet}. Three plot types are available:
#' \itemize{
#'   \item \code{"region"}: Bar chart of \code{region_type} distribution
#'     (hierarchical: cds, 5utr, 3utr, intron, promoter, intergenic).
#'   \item \code{"tss"}: Density plot of \code{dist_to_tss} on a symmetric
#'     log10 scale, showing how far variants are from the nearest TSS.
#'   \item \code{"custom"}: Bar chart counting variants overlapping with
#'     user-defined custom regions (boolean \code{is_*}/\code{in_*} columns
#'     created by \code{av_annotate_regions}).
#' }
#'
#' @param obj An object of class \code{AlphaVarSet}. Must contain annotation
#'   columns produced by \code{av_annotate_genes()} and/or
#'   \code{av_annotate_regions()}.
#' @param type Character. One of \code{"region"}, \code{"tss"}, or
#'   \code{"custom"}.
#'
#' @return A \code{ggplot} object.
#' @eval AlphaVaR:::av_doc_plot_info("annotation_region")
#' @export
#' @importFrom ggplot2 ggplot aes geom_bar geom_density coord_flip labs
#'   theme_minimal theme element_text scale_fill_manual scale_x_continuous
#'   annotate geom_vline geom_col after_stat
#' @importFrom dplyr filter mutate count summarize across any_of n
#' @importFrom tidyr pivot_longer
#' @importFrom rlang .data
#' @importFrom scales pseudo_log_trans comma
#'
#' @examples
#' \dontrun{
#' obj <- av_import_csv("variant_scores.csv")
#' obj <- av_annotate_genes(obj)
#' av_plot_annotation(obj, type = "region")
#' av_plot_annotation(obj, type = "tss")
#'
#' obj <- av_annotate_regions(obj, "hars.bed", label = "is_HAR")
#' av_plot_annotation(obj, type = "custom")
#' }
av_plot_annotation <- function(obj, type = c("region", "tss", "custom")) {

  # --- Validation ---
  if (!inherits(obj, "AlphaVarSet")) {
    stop("Input must be an AlphaVarSet object.")
  }
  type <- match.arg(type)

  switch(type,
    "region" = .plot_annotation_region(obj),
    "tss"    = .plot_annotation_tss(obj),
    "custom" = .plot_annotation_custom(obj)
  )
}


# ===========================================================================
# Internal: Region Type Distribution
# ===========================================================================

#' @noRd
.plot_annotation_region <- function(obj) {

  if (!"region_type" %in% names(obj$data)) {
    stop(
      "Column 'region_type' not found. ",
      "Run av_annotate_genes() before plotting.",
      call. = FALSE
    )
  }

  # Define hierarchy order and Nature-style palette
  region_levels <- c("cds", "5utr", "3utr", "intron", "promoter", "intergenic")
  region_labels <- c(
    "cds"         = "CDS (Exon)",
    "5utr"        = "5' UTR",
    "3utr"        = "3' UTR",
    "intron"      = "Intron",
    "promoter"    = "Promoter",
    "intergenic"  = "Intergenic"
  )
  region_palette <- c(
    "cds"         = "#E74C3C",
    "5utr"        = "#E67E22",
    "3utr"        = "#F1C40F",
    "intron"      = "#3498DB",
    "promoter"    = "#2ECC71",
    "intergenic"  = "#95A5A6"
  )

  plot_dat <- obj$data |>
    dplyr::filter(!is.na(.data[["region_type"]])) |>
    dplyr::mutate(
      region_type = factor(
        .data[["region_type"]],
        levels = region_levels,
        labels = region_labels[region_levels]
      )
    ) |>
    dplyr::count(.data[["region_type"]], name = "n_variants") |>
    dplyr::mutate(
      pct = .data[["n_variants"]] / sum(.data[["n_variants"]]) * 100
    )

  ggplot2::ggplot(plot_dat, ggplot2::aes(
    x = stats::reorder(.data[["region_type"]], .data[["n_variants"]]),
    y = .data[["n_variants"]],
    fill = .data[["region_type"]]
  )) +
    ggplot2::geom_col(width = 0.7) +
    ggplot2::geom_text(
      ggplot2::aes(label = paste0(.data[["n_variants"]], " (", round(.data[["pct"]], 1), "%)")),
      hjust = -0.1, size = 3.5, fontface = "bold"
    ) +
    ggplot2::coord_flip(clip = "off") +
    ggplot2::scale_fill_manual(
      values = stats::setNames(region_palette, region_labels),
      guide = "none"
    ) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.3))) +
    ggplot2::labs(
      title = "Genomic Region Distribution",
      subtitle = paste0("N = ", scales::comma(sum(plot_dat$n_variants)), " annotated variants"),
      x = NULL,
      y = "Number of Variants"
    ) +
    ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(
      plot.title    = ggplot2::element_text(face = "bold", size = 15),
      plot.subtitle = ggplot2::element_text(color = "grey40"),
      panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.minor   = ggplot2::element_blank()
    )
}


# ===========================================================================
# Internal: Distance to TSS Density
# ===========================================================================

#' @noRd
.plot_annotation_tss <- function(obj) {

  if (!"dist_to_tss" %in% names(obj$data)) {
    stop(
      "Column 'dist_to_tss' not found. ",
      "Run av_annotate_genes() before plotting.",
      call. = FALSE
    )
  }

  plot_dat <- obj$data |>
    dplyr::filter(!is.na(.data[["dist_to_tss"]]))

  n_total <- nrow(plot_dat)
  n_proximal <- sum(abs(plot_dat$dist_to_tss) <= 2000)

  ggplot2::ggplot(plot_dat, ggplot2::aes(x = .data[["dist_to_tss"]])) +
    ggplot2::geom_density(
      fill = "#3498DB", alpha = 0.5, color = "#2C3E50", linewidth = 0.6
    ) +
    ggplot2::geom_vline(
      xintercept = 0, linetype = "dashed", color = "#E74C3C", linewidth = 0.7
    ) +
    ggplot2::annotate(
      "text", x = 0, y = Inf, label = "TSS",
      vjust = 2, hjust = -0.2, color = "#E74C3C", fontface = "bold", size = 4
    ) +
    ggplot2::scale_x_continuous(
      trans = scales::pseudo_log_trans(sigma = 100, base = 10),
      breaks = c(-1e6, -1e5, -1e4, -1e3, 0, 1e3, 1e4, 1e5, 1e6),
      labels = function(x) {
        ifelse(x == 0, "0",
          paste0(ifelse(x > 0, "+", ""), scales::comma(x))
        )
      }
    ) +
    ggplot2::labs(
      title = "Distance to Nearest Transcription Start Site",
      subtitle = paste0(
        "N = ", scales::comma(n_total), " variants | ",
        scales::comma(n_proximal), " within \u00b12 kb of TSS (",
        round(n_proximal / n_total * 100, 1), "%)"
      ),
      x = "Distance to TSS (bp, symmetric log scale)",
      y = "Density"
    ) +
    ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(
      plot.title    = ggplot2::element_text(face = "bold", size = 15),
      plot.subtitle = ggplot2::element_text(color = "grey40"),
      panel.grid.minor = ggplot2::element_blank()
    )
}


# ===========================================================================
# Internal: Custom Region Overlap Summary
# ===========================================================================

#' @noRd
.plot_annotation_custom <- function(obj) {

  # Auto-detect boolean columns with is_* or in_* prefix

custom_cols <- grep("^(is_|in_)", names(obj$data), value = TRUE)
  custom_cols <- custom_cols[vapply(obj$data[custom_cols], is.logical, logical(1))]

  # Graceful fallback: return informative empty plot
  if (length(custom_cols) == 0) {
    return(
      ggplot2::ggplot() +
        ggplot2::annotate(
          "text", x = 0.5, y = 0.5,
          label = "No custom region annotations found.\nUse av_annotate_regions() to add custom regions.",
          size = 5, color = "grey50", fontface = "italic"
        ) +
        ggplot2::theme_void() +
        ggplot2::labs(title = "Custom Region Overlap")
    )
  }

  n_total <- nrow(obj$data)

  # Count TRUE per custom column
  counts <- vapply(custom_cols, function(col) {
    sum(obj$data[[col]], na.rm = TRUE)
  }, integer(1))

  plot_dat <- dplyr::tibble(
    region = gsub("^(is_|in_)", "", custom_cols),
    label  = custom_cols,
    n_overlap = counts,
    pct = counts / n_total * 100
  ) |>
    dplyr::mutate(
      region = forcats::fct_reorder(.data[["region"]], .data[["n_overlap"]])
    )

  # Color palette: generate from viridis for arbitrary number of regions
  n_cols <- nrow(plot_dat)
  palette <- scales::viridis_pal(option = "D")(max(n_cols, 3))[seq_len(n_cols)]

  ggplot2::ggplot(plot_dat, ggplot2::aes(
    x = .data[["region"]],
    y = .data[["n_overlap"]],
    fill = .data[["region"]]
  )) +
    ggplot2::geom_col(width = 0.6) +
    ggplot2::geom_text(
      ggplot2::aes(
        label = paste0(.data[["n_overlap"]], " / ", n_total,
                       " (", round(.data[["pct"]], 1), "%)")
      ),
      hjust = -0.1, size = 3.5, fontface = "bold"
    ) +
    ggplot2::coord_flip(clip = "off") +
    ggplot2::scale_fill_manual(values = stats::setNames(palette, levels(plot_dat$region)), guide = "none") +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.35))) +
    ggplot2::labs(
      title = "Custom Region Overlap",
      subtitle = paste0(
        n_cols, " region(s) annotated | N = ",
        scales::comma(n_total), " total variants"
      ),
      x = NULL,
      y = "Number of Overlapping Variants"
    ) +
    ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(
      plot.title    = ggplot2::element_text(face = "bold", size = 15),
      plot.subtitle = ggplot2::element_text(color = "grey40"),
      panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.minor   = ggplot2::element_blank()
    )
}
