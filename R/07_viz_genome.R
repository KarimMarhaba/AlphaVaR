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
#' The accepted alphabet for `ref` and `alt` is uppercase `[ACGT]+`, matching
#' AlphaGenome's standardized SNV/MNV output. Indels (e.g. `ATG>A`), IUPAC
#' ambiguity codes (`N`, `R`, ...), and lowercase bases do not match and yield
#' an NA row plus a parse-failure warning.
#'
#' @param variant_id_vec Character vector of variant_id strings.
#' @return A tibble with columns `var_chrom` (chr), `var_pos` (numeric, 1-based),
#'   `ref`, `alt`. Unparseable entries are returned as NA rows.
#' @keywords internal
parse_variant_position <- function(variant_id_vec) {
  pattern <- "^([\\w\\d]+):(\\d+):([ACGT]+)>([ACGT]+)$"
  parts <- stringr::str_match(variant_id_vec, pattern)

  still_na <- is.na(parts[, 2])
  if (any(still_na)) {
    warning(sprintf(
      "%d variant_id entries could not be parsed. Expected format 'chr:pos:ref>alt' (uppercase A/C/G/T only).",
      sum(still_na)
    ), call. = FALSE)
  }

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
#' @param flank_bp Number of base pairs to extend the plotting window when the
#'   TxDb lookup fails and only the variant range is available (default 0). The
#'   TxDb success path uses a 10% gene-span flank with a 1 kb minimum and ignores
#'   this argument.
#' @param color_by Column to map to color (default "output_type").
#'
#' @return A ggplot object.
#' @eval AlphaVaR:::av_doc_plot_info("locus")
#' @importFrom dplyr filter bind_cols group_by summarize n
#' @importFrom ggplot2 ggplot aes geom_segment geom_point facet_wrap labs
#'   theme_minimal theme element_blank scale_size_continuous scale_x_continuous
#' @importFrom stringr str_match
#' @importFrom scales comma
#' @export
av_plot_locus <- function(obj, gene_name, flank_bp = 0, color_by = "output_type") {
  validate_AlphaVarSet(obj)

  dat <- obj$data

  if (!"variant_id" %in% names(dat)) {
    stop("No 'variant_id' column found. Required for genomic locus plots.")
  }
  if (!"gene_name" %in% names(dat)) {
    stop("No 'gene_name' column found. Required for filtering by gene.")
  }

  target <- gene_name
  sub_dat <- dat |> dplyr::filter(.data$gene_name == .env$target)
  if (nrow(sub_dat) == 0) stop(paste("No variants found for gene:", target))

  parsed <- parse_variant_position(sub_dat$variant_id)
  plot_dat <- dplyr::bind_cols(sub_dat, parsed) |>
    dplyr::filter(!is.na(var_pos))

  if (nrow(plot_dat) == 0) {
    stop(paste("Could not parse variant positions for gene:", gene_name,
               "\nExpected variant_id format: 'chr:position:ref>alt'"))
  }

  n_dropped <- nrow(sub_dat) - nrow(plot_dat)
  if (n_dropped > 0L) {
    rlang::warn(sprintf(
      paste0("av_plot_locus: dropped %d of %d variants with unparseable ",
             "variant_id (expected 'chr:position:ref>alt')."),
      n_dropped, nrow(sub_dat)
    ))
  }

  var_start <- min(plot_dat$var_pos)
  var_end   <- max(plot_dat$var_pos)
  chrom     <- plot_dat$var_chrom[1]

  gene_coords <- .av_get_gene_coords(gene_name)

  if (!is.null(gene_coords)) {
    gene_span <- gene_coords$end - gene_coords$start
    padding   <- max(gene_span * 0.10, 1000)  # 10% flank, never less than 1 kb
    min_pos   <- gene_coords$start - padding
    max_pos   <- gene_coords$end + padding
    subtitle_text <- paste0(
      gene_coords$chrom, ":",
      scales::comma(gene_coords$start), "-",
      scales::comma(gene_coords$end),
      " (", nrow(plot_dat), " variants)"
    )
  } else {
    # TxDb lookup failed; use variant span with user-supplied flank
    min_pos <- var_start - flank_bp
    max_pos <- var_end + flank_bp
    subtitle_text <- paste0(
      "Gene Locus: ", gene_name,
      " (coordinates unavailable, ",
      nrow(plot_dat), " variants)"
    )
  }

  score_col <- get_sc(obj)
  plot_summary <- plot_dat |>
    dplyr::group_by(var_pos, .data[[color_by]]) |>
    dplyr::summarize(
      max_score = max(abs(.data[[score_col]]), na.rm = TRUE),
      n_entries = dplyr::n(),
      .groups = "drop"
    )

  ggplot2::ggplot(plot_summary, ggplot2::aes(x = var_pos, xend = var_pos, y = 0, yend = max_score)) +
    ggplot2::geom_segment(ggplot2::aes(color = .data[[color_by]]), linewidth = 1.2, alpha = 0.8) +
    ggplot2::geom_point(ggplot2::aes(y = max_score, color = .data[[color_by]], size = n_entries), alpha = 0.8) +
    ggplot2::scale_size_continuous(range = c(2, 6), name = "# Entries") +
    ggplot2::scale_x_continuous(labels = scales::comma, limits = c(min_pos, max_pos)) +
    ggplot2::facet_wrap(~ .data[[color_by]], ncol = 1, scales = "free_y") +
    ggplot2::coord_cartesian(clip = "on") +
    ggplot2::labs(
      title = paste("Gene Locus:", gene_name),
      subtitle = subtitle_text,
      x = paste("Genomic Position (", chrom, ")"),
      y = "Max Absolute Score"
    ) +
    av_theme_alpha() +
    ggplot2::theme(
      panel.grid.minor.x = ggplot2::element_blank(),
      legend.position = "right"
    )
}


#' Look up genomic coordinates for a gene symbol via TxDb
#'
#' Uses org.Hs.eg.db (Symbol -> Entrez ID) and TxDb.Hsapiens.UCSC.hg38.knownGene
#' (Entrez ID -> GRanges) to retrieve the canonical gene boundaries.
#'
#' @param gene_name Character. A HGNC gene symbol (e.g. "HEY2").
#' @return A list with elements \code{chrom}, \code{start}, \code{end} on success,
#'   or \code{NULL} if the gene is not found or packages are unavailable.
#' @keywords internal
#' @noRd
.av_get_gene_coords <- function(gene_name) {
  if (!requireNamespace("org.Hs.eg.db", quietly = TRUE) ||
      !requireNamespace("AnnotationDbi", quietly = TRUE) ||
      !requireNamespace("TxDb.Hsapiens.UCSC.hg38.knownGene", quietly = TRUE)) {
    return(NULL)
  }

  tryCatch({
    entrez_id <- suppressMessages(AnnotationDbi::mapIds(
      org.Hs.eg.db::org.Hs.eg.db,
      keys      = gene_name,
      column    = "ENTREZID",
      keytype   = "SYMBOL",
      multiVals = "first"
    ))

    if (is.na(entrez_id) || length(entrez_id) == 0) return(NULL)

    txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene::TxDb.Hsapiens.UCSC.hg38.knownGene
    gene_gr <- GenomicFeatures::genes(
      txdb,
      filter = list(gene_id = unname(entrez_id))
    )

    if (length(gene_gr) == 0) return(NULL)

    list(
      chrom = as.character(GenomeInfoDb::seqnames(gene_gr)[1]),
      start = BiocGenerics::start(gene_gr)[1],
      end   = BiocGenerics::end(gene_gr)[1]
    )
  }, error = function(e) {
    NULL
  })
}


#' Fetch overlapping transcripts and their exons from a TxDb in tidy form
#'
#' Given a genomic interval, returns one row per (transcript, exon) with
#' transcript bounds, exon bounds, strand, Entrez gene ID, and HGNC symbol.
#' Symbol resolution delegates to \code{.resolve_gene_symbols()}. On TxDb
#' error or no overlapping transcripts, returns \code{NULL} and emits a
#' diagnostic warning so the caller can fall back to a no-gene-models plot.
#'
#' @param txdb A TxDb object.
#' @param chrom Character. Sequence name of the interval.
#' @param start,end Integer. 1-based interval bounds.
#' @param show_all_transcripts Logical. If FALSE, keep only the longest
#'   transcript per gene.
#' @return Tibble with columns \code{tx_name}, \code{gene_id}, \code{tx_start},
#'   \code{tx_end}, \code{tx_width}, \code{exon_start}, \code{exon_end},
#'   \code{strand}, \code{gene_symbol}; or \code{NULL}.
#' @keywords internal
#' @noRd
.av_fetch_transcripts_in_interval <- function(txdb, chrom, start, end, show_all_transcripts = FALSE) {
  gene_data <- NULL

  interval_gr <- GenomicRanges::GRanges(
    seqnames = chrom,
    ranges   = IRanges::IRanges(start = start, end = end)
  )

  tryCatch({
    tx <- GenomicFeatures::transcripts(txdb, columns = c("tx_id", "tx_name", "gene_id"))
    tx_overlap <- IRanges::subsetByOverlaps(tx, interval_gr)

    if (length(tx_overlap) > 0) {
      exons_by_tx <- GenomicFeatures::exonsBy(txdb, by = "tx", use.names = TRUE)
      tx_names    <- S4Vectors::mcols(tx_overlap)$tx_name
      exons_by_tx <- exons_by_tx[names(exons_by_tx) %in% tx_names]

      if (length(exons_by_tx) > 0) {
        tx_data_list <- lapply(names(exons_by_tx), function(tx_name) {
          exons   <- exons_by_tx[[tx_name]]
          tx_info <- tx_overlap[S4Vectors::mcols(tx_overlap)$tx_name == tx_name]

          gene_ids <- S4Vectors::mcols(tx_info)$gene_id
          gene_id <- if (length(gene_ids) > 0 && !is.null(gene_ids[[1]])) {
            gene_ids[[1]][1]
          } else {
            tx_name
          }

          dplyr::tibble(
            tx_name    = tx_name,
            gene_id    = gene_id,
            tx_start   = min(GenomicRanges::start(tx_info)),
            tx_end     = max(GenomicRanges::end(tx_info)),
            tx_width   = max(GenomicRanges::end(tx_info)) - min(GenomicRanges::start(tx_info)),
            exon_start = GenomicRanges::start(exons),
            exon_end   = GenomicRanges::end(exons),
            strand     = as.character(GenomicRanges::strand(tx_info))[1]
          )
        })

        gene_data <- dplyr::bind_rows(tx_data_list)
        n_before  <- nrow(gene_data)
        gene_data <- gene_data |> dplyr::filter(!is.na(gene_id))
        n_dropped <- n_before - nrow(gene_data)
        if (n_dropped > 0) {
          rlang::warn(sprintf(
            "Dropped %d orphan transcript rows with no associated gene_id from the TxDb annotation.",
            n_dropped
          ))
        }

        if (nrow(gene_data) > 0) {
          gene_data$gene_symbol <- .resolve_gene_symbols(gene_data$gene_id)
        }

        if (!show_all_transcripts && nrow(gene_data) > 0) {
          longest_tx <- gene_data |>
            dplyr::distinct(tx_name, gene_id, tx_width) |>
            dplyr::group_by(gene_id) |>
            dplyr::slice_max(tx_width, n = 1, with_ties = FALSE) |>
            dplyr::ungroup()

          gene_data <- gene_data |>
            dplyr::filter(tx_name %in% longest_tx$tx_name)
        }
      }
    }
  }, error = function(e) {
    warning(sprintf(
      "av_plot_interval: TxDb transcript query failed (%s: %s). Plot will show variants without gene models.",
      class(e)[1], conditionMessage(e)
    ), call. = FALSE)
  })

  gene_data
}


#' Plot Scored Interval (UCSC Genome Browser Style)
#'
#' Creates a multi-track visualization of the scored genomic interval similar to
#' the UCSC Genome Browser or AlphaGenome's native view. Shows the scored interval
#' with gene transcripts and variant positions.
#'
#' @param obj An \code{AlphaVarSet} object.
#' @param txdb A TxDb object for transcript annotations (e.g., TxDb.Hsapiens.UCSC.hg38.knownGene).
#'   If NULL, only variant positions are shown without gene models.
#' @param show_all_transcripts Logical. If FALSE (default), show only the longest
#'   transcript per gene. If TRUE, show all transcripts.
#' @param variant_color Color for variant marker(s). Default "red".
#' @param gene_colors Named vector of colors for gene features. Recognized
#'   slots: `exon` (rectangle fill, also used for gene labels) and `intron`
#'   (transcript line and strand-direction arrows). Defaults provided.
#' @param label_genes Logical. Label gene names on the plot? Default TRUE.
#' @param highlight_variant Character. Specific variant_id to highlight (optional).
#'
#' @return A ggplot object showing the genomic interval with transcripts and variants.
#' @eval AlphaVaR:::av_doc_plot_info("interval")
#' @importFrom dplyr filter mutate arrange distinct group_by slice_max ungroup
#' @importFrom ggplot2 ggplot aes geom_rect geom_segment geom_point geom_text
#'   scale_y_continuous scale_x_continuous labs theme_minimal theme
#'   element_blank element_text coord_cartesian annotate
#' @importFrom stringr str_match
#' @importFrom scales comma
#' @export
#'
#' @examples
#' \dontrun{
#' library(TxDb.Hsapiens.UCSC.hg38.knownGene)
#' obj <- av_import_csv("variant_scores.csv")
#'
#' # Basic view with gene models
#' av_plot_interval(obj, txdb = TxDb.Hsapiens.UCSC.hg38.knownGene)
#'
#' # View without gene models (just interval and variants)
#' av_plot_interval(obj)
#' }
av_plot_interval <- function(obj, txdb = NULL, show_all_transcripts = FALSE,
                             variant_color = "#E74C3C",
                             gene_colors = c(exon = "#2C3E50", intron = "#BDC3C7"),
                             label_genes = TRUE, highlight_variant = NULL) {
  validate_AlphaVarSet(obj)
  dat <- obj$data

  if (!"scored_interval" %in% names(dat)) {
    stop("No 'scored_interval' column found. Required for interval visualization.")
  }
  interval_col <- "scored_interval"

  # All variants share the same scored interval; take the first non-NA entry
  unique_intervals <- unique(dat[[interval_col]])
  unique_intervals <- unique_intervals[!is.na(unique_intervals)]

  if (length(unique_intervals) == 0) {
    stop("No valid interval coordinates found.")
  }
  if (length(unique_intervals) > 1) {
    warning(sprintf(
      paste0("av_plot_interval: found %d distinct scored_interval values; ",
             "plotting the first only (%s). Subset the object to a single ",
             "interval to silence this warning."),
      length(unique_intervals), unique_intervals[1]
    ), call. = FALSE)
  }

  interval_parsed <- parse_coords(unique_intervals[1])
  if (is.na(interval_parsed$chrom[1])) {
    stop("Could not parse interval: ", unique_intervals[1])
  }

  interval_chrom <- interval_parsed$chrom[1]
  interval_start <- interval_parsed$start[1]
  interval_end <- interval_parsed$end[1]
  interval_width <- interval_end - interval_start

  if (!"variant_id" %in% names(dat)) {
    stop("No 'variant_id' column found. Required for variant visualization.")
  }

  unique_variants <- unique(dat$variant_id)
  unique_variants <- unique_variants[!is.na(unique_variants)]

  variant_positions <- parse_variant_position(unique_variants)
  variant_positions$variant_id <- unique_variants
  variant_positions <- variant_positions[!is.na(variant_positions$var_pos), ]

  if (nrow(variant_positions) == 0) {
    stop("Could not parse any variant positions from variant_id column.")
  }

  # Layout constants (data units on the genomic-coord axes). Centralised here
  # so the function body below contains no magic numbers.
  # Horizontal padding fractions. Right side is wider to leave room for the
  # italicised gene labels drawn just past the end of each transcript.
  x_pad_left_frac          <- 0.05
  x_pad_right_frac         <- 0.08
  # Vertical layout. y = 0 is the scored-interval bar; transcripts stack at
  # y = 1, 2, ..., variants sit above. Gaps separate tracks visually.
  plot_y_bottom            <- -0.8   # ylim lower bound (room for interval label)
  interval_bar_half_h      <- 0.15   # half-height of the scored-interval rectangle
  interval_label_dy        <- 0.55   # vertical offset of "Scored Interval" label
  exon_half_h              <- 0.3    # half-height of exon rectangles
  gene_to_variant_gap      <- 1.5    # y gap between top transcript and variant track
  variant_to_top_gap       <- 1.5    # y gap above variant markers (ylim headroom)
  variant_stem_bottom      <- -0.5   # y where variant stems start
  # Strand arrows along introns.
  max_arrows_per_tx        <- 5L     # arrows per transcript, hard cap
  arrow_pitch_frac         <- 1 / 20 # min spacing as fraction of plot_width
  # ggrepel and highlight box.
  variant_label_nudge_y    <- 0.5
  highlight_halfwidth_frac <- 0.01   # of interval_width
  highlight_y_top_offset   <- 1      # how far above variant_y the highlight box extends
  gene_label_offset_frac   <- 0.01   # of plot_width, past transcript end
  gene_label_max_overflow  <- 0.06   # max overflow into right padding

  gene_data <- if (!is.null(txdb)) {
    .av_fetch_transcripts_in_interval(
      txdb, interval_chrom, interval_start, interval_end,
      show_all_transcripts = show_all_transcripts
    )
  } else {
    NULL
  }

  # Track layout (bottom to top): interval bar (y=0), transcripts (y=1..n), variant markers on top
  plot_xmin <- interval_start
  plot_xmax <- interval_end

  if (!is.null(gene_data) && nrow(gene_data) > 0) {
    plot_xmin <- min(plot_xmin, min(gene_data$tx_start, na.rm = TRUE))
    plot_xmax <- max(plot_xmax, max(gene_data$tx_end, na.rm = TRUE))
  }

  plot_width  <- plot_xmax - plot_xmin
  x_range_min <- plot_xmin - plot_width * x_pad_left_frac
  x_range_max <- plot_xmax + plot_width * x_pad_right_frac

  n_genes <- if (!is.null(gene_data) && nrow(gene_data) > 0) {
    length(unique(gene_data$gene_id))
  } else {
    0
  }
  estimated_variant_y <- n_genes + gene_to_variant_gap
  estimated_y_max     <- estimated_variant_y + variant_to_top_gap

  # Invisible corner anchors. ggplot computes its initial scale from geom data;
  # the interval bar and gene tracks only span a fraction of the desired window,
  # and the txdb = NULL path has almost no geom data at all. These four points
  # force the scale to cover the full padded range before coord_cartesian zooms
  # to the final viewport.
  boundary_df <- dplyr::tibble(
    x = c(x_range_min, x_range_max, x_range_min, x_range_max),
    y = c(plot_y_bottom, plot_y_bottom, estimated_y_max, estimated_y_max)
  )

  p <- ggplot2::ggplot() +
    ggplot2::geom_point(
      data = boundary_df,
      ggplot2::aes(x = x, y = y),
      alpha = 0, size = 0
    )

  interval_y <- 0
  p <- p +
    ggplot2::annotate(
      "rect",
      xmin = interval_start, xmax = interval_end,
      ymin = interval_y - interval_bar_half_h, ymax = interval_y + interval_bar_half_h,
      fill = "#3498DB", alpha = 0.3, color = "#3498DB", linewidth = 0.5
    ) +
    ggplot2::annotate(
      "text",
      x = interval_start, y = interval_y - interval_label_dy,
      label = "Scored Interval",
      hjust = 0, size = .av_scaled_size(3), color = "#3498DB", fontface = "bold"
    )

  # Default variant-track y when no transcripts overlap the interval.
  # When gene_data exists, this is overwritten below to sit above the top gene row.
  current_y <- 1

  if (!is.null(gene_data) && nrow(gene_data) > 0) {
    if (!"gene_symbol" %in% names(gene_data)) {
      gene_data$gene_symbol <- gene_data$gene_id
    }

    unique_genes <- unique(gene_data$gene_id)
    gene_y_map <- stats::setNames(seq_along(unique_genes), unique_genes)

    gene_data$y_pos <- gene_y_map[gene_data$gene_id]

    # Clip transcript and exon spans to the visible x-range so ggplot doesn't
    # drop them with a "removed N rows" warning.
    intron_data <- gene_data |>
      dplyr::distinct(tx_name, gene_id, gene_symbol, tx_start, tx_end, y_pos, strand) |>
      dplyr::mutate(
        tx_start = pmax(tx_start, x_range_min),
        tx_end = pmin(tx_end, x_range_max)
      )

    p <- p +
      ggplot2::geom_segment(
        data = intron_data,
        ggplot2::aes(x = tx_start, xend = tx_end, y = y_pos, yend = y_pos),
        color = gene_colors["intron"],
        linewidth = 0.5
      )

    exon_draw_data <- gene_data |>
      dplyr::filter(exon_end >= x_range_min, exon_start <= x_range_max) |>
      dplyr::mutate(
        exon_start = pmax(exon_start, x_range_min),
        exon_end = pmin(exon_end, x_range_max)
      )

    p <- p +
      ggplot2::geom_rect(
        data = exon_draw_data,
        ggplot2::aes(
          xmin = exon_start, xmax = exon_end,
          ymin = y_pos - exon_half_h, ymax = y_pos + exon_half_h
        ),
        fill = gene_colors["exon"],
        color = NA
      )

    arrow_data_list <- lapply(seq_len(nrow(intron_data)), function(i) {
      tx_row <- intron_data[i, ]
      arrow_dir <- if (tx_row$strand == "-") "<" else ">"

      n_arrows <- min(max_arrows_per_tx, floor((tx_row$tx_end - tx_row$tx_start) / (plot_width * arrow_pitch_frac)))
      if (n_arrows > 0) {
        arrow_positions <- seq(tx_row$tx_start, tx_row$tx_end, length.out = n_arrows + 2)
        arrow_positions <- arrow_positions[-c(1, length(arrow_positions))]

        dplyr::tibble(
          x = arrow_positions,
          y = tx_row$y_pos,
          label = arrow_dir
        )
      } else {
        NULL
      }
    })

    arrow_data <- dplyr::bind_rows(arrow_data_list)

    if (nrow(arrow_data) > 0) {
      p <- p +
        ggplot2::geom_text(
          data = arrow_data,
          ggplot2::aes(x = x, y = y, label = label),
          size = .av_scaled_size(2), color = gene_colors["intron"]
        )
    }

    if (label_genes) {
      label_data <- gene_data |>
        dplyr::distinct(gene_id, gene_symbol, tx_start, tx_end, y_pos) |>
        dplyr::mutate(label_x = pmin(tx_end, x_range_max) + plot_width * gene_label_offset_frac) |>
        dplyr::filter(label_x <= x_range_max + plot_width * gene_label_max_overflow)

      p <- p +
        ggplot2::geom_text(
          data = label_data,
          ggplot2::aes(x = label_x, y = y_pos, label = gene_symbol),
          hjust = 0, size = .av_scaled_size(3), fontface = "italic", color = gene_colors["exon"]
        )
    }

    current_y <- max(gene_data$y_pos) + gene_to_variant_gap
  }

  variant_y <- current_y

  variants_in_range <- variant_positions |>
    dplyr::filter(var_pos >= x_range_min & var_pos <= x_range_max)

  if (nrow(variants_in_range) > 0) {
    p <- p +
      ggplot2::geom_segment(
        data = variants_in_range,
        ggplot2::aes(x = var_pos, xend = var_pos, y = variant_stem_bottom, yend = variant_y),
        color = variant_color, linewidth = 1.5, alpha = 0.8,
        linetype = "solid"
      ) +
      ggplot2::geom_point(
        data = variants_in_range,
        ggplot2::aes(x = var_pos, y = variant_y),
        color = variant_color, size = 5, shape = 18
      )

    p <- p +
      ggrepel::geom_text_repel(
        data = variants_in_range,
        ggplot2::aes(
          x = var_pos, y = variant_y,
          label = paste0(ref, ">", alt)
        ),
        size = .av_scaled_size(3), color = variant_color, fontface = "bold",
        nudge_y = variant_label_nudge_y,
        direction = "x",
        segment.color = variant_color,
        segment.alpha = 0.4,
        segment.size = 0.3,
        min.segment.length = 0,
        max.overlaps = Inf,
        box.padding = 0.3
      )
  }

  if (!is.null(highlight_variant)) {
    highlight_row <- variants_in_range |>
      dplyr::filter(variant_id == highlight_variant)

    if (nrow(highlight_row) > 0) {
      p <- p +
        ggplot2::annotate(
          "rect",
          xmin = highlight_row$var_pos[1] - interval_width * highlight_halfwidth_frac,
          xmax = highlight_row$var_pos[1] + interval_width * highlight_halfwidth_frac,
          ymin = plot_y_bottom, ymax = variant_y + highlight_y_top_offset,
          fill = variant_color, alpha = 0.1
        )
    }
  }

  y_max <- variant_y + variant_to_top_gap

  p <- p +
    ggplot2::coord_cartesian(
      xlim = c(x_range_min, x_range_max),
      ylim = c(plot_y_bottom, y_max),
      clip = "on"
    ) +
    ggplot2::scale_x_continuous(
      labels = scales::comma,
      expand = ggplot2::expansion(mult = 0),
      oob = scales::oob_keep
    ) +
    ggplot2::scale_y_continuous(
      oob = scales::oob_keep
    ) +
    ggplot2::labs(
      title = "Genomic Interval View",
      subtitle = paste0(
        interval_chrom, ":",
        scales::comma(interval_start), "-",
        scales::comma(interval_end),
        " (", scales::comma(interval_width), " bp)"
      ),
      x = paste("Genomic Position (", interval_chrom, ")"),
      y = NULL,
      caption = paste0(
        "Variants: ", nrow(variants_in_range),
        if (!is.null(gene_data)) paste0(" | Genes: ", length(unique(gene_data$gene_id))) else ""
      )
    ) +
    av_theme_alpha(base_size = 11) +
    ggplot2::theme(
      axis.text.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_blank(),
      plot.margin = ggplot2::margin(10, 40, 10, 10)
    )

  p
}
