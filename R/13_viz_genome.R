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
#' @importFrom ggplot2 theme_minimal theme element_blank scale_size_continuous scale_x_continuous
#' @importFrom stringr str_match
#' @importFrom scales comma
#'
#' @examples
#' example_file <- system.file("extdata", "bcl11a_rs1427407_example.csv",
#'                             package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#'
#' # The filter runs on AlphaGenome's own gene_name column, so pick a symbol
#' # that the export actually carries.
#' head(sort(table(obj$data$gene_name), decreasing = TRUE), 3)
#'
#' # Stem height is the maximum absolute value of the active score column.
#' obj$meta$active_score
#' av_plot_locus(obj, gene_name = "BCL11A")
#'
#' # color_by both colours and facets, so a column with few elements stays legible.
#' av_plot_locus(obj, gene_name = "BCL11A", color_by = "biosample_type")
#'
#' # flank_bp widens the window only when the TxDb symbol lookup fails, as it
#' # does for an unmapped Ensembl gene id: the plot then spans the variants alone.
#' av_plot_locus(obj, gene_name = "ENSG00000233953", flank_bp = 5000)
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
      " (", nrow(plot_dat), " scored rows)"
    )
  } else {
    # TxDb lookup failed; use variant span with user-supplied flank
    min_pos <- var_start - flank_bp
    max_pos <- var_end + flank_bp
    subtitle_text <- paste0(
      "Gene Locus: ", gene_name,
      " (coordinates unavailable, ",
      nrow(plot_dat), " scored rows)"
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
    ggplot2::scale_size_continuous(range = c(2, 6), name = "# Scored rows") +
    ggplot2::scale_x_continuous(labels = scales::comma, limits = c(min_pos, max_pos)) +
    ggplot2::facet_wrap(~ .data[[color_by]], ncol = 1, scales = "free_y") +
    ggplot2::coord_cartesian(clip = "on") +
    # Colour duplicates the facet split, so the colour key is redundant. Keep
    # only the size legend (# Entries).
    ggplot2::guides(color = "none") +
    ggplot2::labs(
      title = paste("Gene Locus:", gene_name),
      subtitle = subtitle_text,
      x = paste0("Genomic Position (", chrom, ")"),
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
#' The result depends on the TxDb and the window only, not on the variant data,
#' so it is cached per (TxDb, window, show_all_transcripts) for the session.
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
  key <- paste("tx_window", .av_txdb_key(txdb), chrom, start, end,
               show_all_transcripts, sep = "|")
  .av_cache_fetch(key, function() {
    .av_query_transcripts_in_interval(txdb, chrom, start, end, show_all_transcripts)
  })
}


#' Uncached TxDb query behind .av_fetch_transcripts_in_interval()
#'
#' @inheritParams .av_fetch_transcripts_in_interval
#' @return See \code{.av_fetch_transcripts_in_interval()}.
#' @keywords internal
#' @noRd
.av_query_transcripts_in_interval <- function(txdb, chrom, start, end, show_all_transcripts = FALSE) {
  gene_data <- NULL

  interval_gr <- GenomicRanges::GRanges(
    seqnames = chrom,
    ranges   = IRanges::IRanges(start = start, end = end)
  )

  tryCatch({
    tx_overlap <- GenomicFeatures::transcriptsByOverlaps(
      txdb, interval_gr, columns = c("tx_id", "tx_name", "gene_id")
    )

    if (length(tx_overlap) > 0) {
      tx_names <- unique(S4Vectors::mcols(tx_overlap)$tx_name)

      # Exons are pulled for the overlapping transcripts only: exonsBy() would
      # materialise the exon sets of all transcripts in the genome first.
      exons_gr <- GenomicFeatures::exons(
        txdb, columns = "tx_name", filter = list(tx_name = tx_names)
      )
      exon_tx <- S4Vectors::mcols(exons_gr)$tx_name
      exon_map <- data.frame(
        tx_name = unlist(exon_tx, use.names = FALSE),
        idx     = rep(seq_along(exons_gr), lengths(exon_tx)),
        stringsAsFactors = FALSE
      )
      # An exon shared with a transcript outside the window comes back tagged
      # with that transcript too.
      exon_map <- exon_map[exon_map$tx_name %in% tx_names, ]
      exon_idx_by_tx <- split(exon_map$idx, exon_map$tx_name)
      tx_names <- tx_names[tx_names %in% names(exon_idx_by_tx)]

      if (length(tx_names) > 0) {
        tx_data_list <- lapply(tx_names, function(tx_name) {
          tx_info <- tx_overlap[S4Vectors::mcols(tx_overlap)$tx_name == tx_name]
          tx_strand <- as.character(GenomicRanges::strand(tx_info))[1]

          idx <- exon_idx_by_tx[[tx_name]]
          idx <- idx[order(GenomicRanges::start(exons_gr)[idx],
                           decreasing = tx_strand == "-")]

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
            exon_start = GenomicRanges::start(exons_gr)[idx],
            exon_end   = GenomicRanges::end(exons_gr)[idx],
            strand     = tx_strand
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
#' The transcript models are a function of the TxDb and the plotted window only,
#' so they are cached for the session: replotting the same interval after a
#' filter or a score switch does not query the TxDb again.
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
#' @importFrom ggplot2 scale_y_continuous scale_x_continuous labs theme_minimal theme
#' @importFrom ggplot2 element_blank element_text coord_cartesian annotate
#' @importFrom stringr str_match
#' @importFrom scales comma
#' @export
#'
#' @examples
#' example_file <- system.file("extdata", "bcl11a_rs1427407_example.csv",
#'                             package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#'
#' # The window comes from scored_interval, the markers from variant_id.
#' unique(obj$data$scored_interval)
#' unique(obj$data$variant_id)
#'
#' av_plot_interval(obj)
#'
#' # Both alleles sit at chr2:60490908; highlight_variant shades one of them.
#' av_plot_interval(obj, highlight_variant = "chr2:60490908:T>C")
#'
#' # Gene models are optional: they need a TxDb, a ~1 GB Suggests package.
#' if (requireNamespace("TxDb.Hsapiens.UCSC.hg38.knownGene", quietly = TRUE)) {
#'   print(av_plot_interval(
#'     obj,
#'     txdb = TxDb.Hsapiens.UCSC.hg38.knownGene::TxDb.Hsapiens.UCSC.hg38.knownGene,
#'     show_all_transcripts = FALSE
#'   ))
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
      x = paste0("Genomic Position (", interval_chrom, ")"),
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
#' @param proximal_window Integer (bp). For \code{type = "tss"} only:
#'   half-width of the window around the TSS used to compute the
#'   "proximal" fraction shown in the subtitle. Default \code{2000} matches
#'   the promoter definition used by \code{av_annotate_genes()}.
#'
#' @return A \code{ggplot} object.
#' @eval AlphaVaR:::av_doc_plot_info("annotation_region")
#' @export
#' @importFrom ggplot2 ggplot aes geom_bar geom_histogram coord_flip labs
#' @importFrom ggplot2 theme_minimal theme element_text scale_fill_manual scale_x_continuous
#' @importFrom ggplot2 annotate geom_vline geom_col after_stat
#' @importFrom dplyr filter mutate count summarize across any_of n
#' @importFrom tidyr pivot_longer
#' @importFrom rlang .data warn %||%
#' @importFrom scales pseudo_log_trans comma viridis_pal
#' @importFrom forcats fct_reorder
#' @importFrom tibble tibble
#'
#' @examples
#' example_file <- system.file("extdata", "bcl11a_rs1427407_example.csv",
#'                             package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#'
#' # type = "custom" needs no TxDb: av_annotate_regions() accepts any GRanges.
#' windows <- GenomicRanges::GRanges(
#'   seqnames = "chr2",
#'   ranges   = IRanges::IRanges(
#'     start = c(60489908, 60590000),
#'     end   = c(60491908, 60592000)
#'   )
#' )
#' obj <- av_annotate_regions(obj, windows[1], label = "is_variant_window")
#' obj <- av_annotate_regions(obj, windows[2], label = "is_control_window")
#' obj$meta$custom_regions
#'
#' av_plot_annotation(obj, type = "custom")
#'
#' # "region" and "tss" read the columns av_annotate_genes() adds, so they need
#' # the hg38 TxDb, a ~1 GB Suggests package.
#' if (requireNamespace("TxDb.Hsapiens.UCSC.hg38.knownGene", quietly = TRUE)) {
#'   obj <- av_annotate_genes(obj)
#'   print(table(obj$data$region_type))
#'   print(av_plot_annotation(obj, type = "region"))
#'   print(av_plot_annotation(obj, type = "tss", proximal_window = 2000))
#' }
av_plot_annotation <- function(obj,
                               type = c("region", "tss", "custom"),
                               proximal_window = 2000) {

  if (!inherits(obj, "AlphaVarSet")) {
    stop("Input must be an AlphaVarSet object.")
  }
  type <- match.arg(type)

  switch(type,
    "region" = .plot_annotation_region(obj),
    "tss"    = .plot_annotation_tss(obj, proximal_window = proximal_window),
    "custom" = .plot_annotation_custom(obj)
  )
}


#' @noRd
.plot_annotation_region <- function(obj) {

  if (!"region_type" %in% names(obj$data)) {
    stop(
      "Column 'region_type' not found. ",
      "Run av_annotate_genes() before plotting.",
      call. = FALSE
    )
  }

  region_elements <- c("cds", "5utr", "3utr", "intron", "promoter", "intergenic")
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

  n_before <- nrow(obj$data)
  plot_dat <- obj$data |>
    dplyr::filter(!is.na(.data[["region_type"]]))
  n_after <- nrow(plot_dat)
  if (n_after < n_before) {
    rlang::warn(sprintf(
      "Dropped %d of %d rows with NA region_type.",
      n_before - n_after, n_before
    ))
  }

  plot_dat <- plot_dat |>
    dplyr::mutate(
      region_type = factor(
        .data[["region_type"]],
        levels = region_elements,
        labels = region_labels[region_elements]
      )
    ) |>
    dplyr::count(.data[["region_type"]], name = "n_variants") |>
    dplyr::mutate(
      pct = .data[["n_variants"]] / sum(.data[["n_variants"]]) * 100
    )

  ggplot2::ggplot(plot_dat, ggplot2::aes(
    x = forcats::fct_reorder(.data[["region_type"]], .data[["n_variants"]]),
    y = .data[["n_variants"]],
    fill = .data[["region_type"]]
  )) +
    ggplot2::geom_col(width = 0.7) +
    ggplot2::geom_text(
      ggplot2::aes(label = paste0(.data[["n_variants"]], " (", round(.data[["pct"]], 1), "%)")),
      hjust = -0.1, size = .av_scaled_size(3.5), fontface = "bold"
    ) +
    ggplot2::coord_flip(clip = "off") +
    ggplot2::scale_fill_manual(
      values = stats::setNames(region_palette, region_labels),
      guide = "none"
    ) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.3))) +
    ggplot2::labs(
      title = "Genomic Region Distribution",
      subtitle = paste0("N = ", scales::comma(sum(plot_dat[["n_variants"]])), " annotated entries"),
      x = NULL,
      y = "Number of Entries"
    ) +
    av_theme_alpha() +
    ggplot2::theme(
      panel.grid.major.y = ggplot2::element_blank()
    )
}


#' @noRd
.plot_annotation_tss <- function(obj, proximal_window = 2000) {

  if (!"dist_to_tss" %in% names(obj$data)) {
    stop(
      "Column 'dist_to_tss' not found. ",
      "Run av_annotate_genes() before plotting.",
      call. = FALSE
    )
  }

  n_before <- nrow(obj$data)
  plot_dat <- obj$data |>
    dplyr::filter(!is.na(.data[["dist_to_tss"]]))
  n_total <- nrow(plot_dat)
  if (n_total < n_before) {
    rlang::warn(sprintf(
      "Dropped %d of %d rows with NA dist_to_tss.",
      n_before - n_total, n_before
    ))
  }

  n_proximal <- sum(abs(plot_dat[["dist_to_tss"]]) <= proximal_window)

  # Bin edges placed on the pseudo-log grid so each bar covers an equal slice
  # of the log-scaled x-axis. Honest counts per bin; geom_density would compute
  # the KDE in linear space and visually distort it on the pseudo-log axis.
  tss_trans <- scales::pseudo_log_trans(sigma = 100, base = 10)
  anchor_breaks <- c(-1e6, -1e5, -1e4, -1e3, 0, 1e3, 1e4, 1e5, 1e6)
  # 60 bins across the pseudo-log range: ~7 per anchor decade, dense enough
  # near TSS to resolve promoter-core structure without bar clutter at extremes.
  bin_edges <- tss_trans$inverse(seq(
    tss_trans$transform(-1e6),
    tss_trans$transform(1e6),
    length.out = 61
  ))

  ggplot2::ggplot(plot_dat, ggplot2::aes(x = .data[["dist_to_tss"]])) +
    ggplot2::geom_histogram(
      breaks = bin_edges,
      fill = "#3498DB", alpha = 0.6, color = "#2C3E50", linewidth = 0.2
    ) +
    ggplot2::geom_vline(
      xintercept = 0, linetype = "dashed", color = "#E74C3C", linewidth = 0.7
    ) +
    ggplot2::annotate(
      "text", x = 0, y = Inf, label = "TSS",
      vjust = 1.5, hjust = -0.1, color = "#E74C3C", fontface = "bold", size = .av_scaled_size(4)
    ) +
    ggplot2::scale_x_continuous(
      # sigma = 100 bp: linear within the promoter core, log10 beyond, so
      # near-TSS bins are readable without compressing distal CRE signal.
      trans = tss_trans,
      breaks = anchor_breaks,
      labels = function(x) {
        ifelse(x == 0, "0",
          paste0(ifelse(x > 0, "+", ""), scales::comma(x))
        )
      }
    ) +
    ggplot2::labs(
      title = "Distance to Nearest Transcription Start Site",
      subtitle = paste0(
        "N = ", scales::comma(n_total), " entries | ",
        scales::comma(n_proximal), " within \u00b1",
        scales::comma(proximal_window), " bp of TSS (",
        round(n_proximal / n_total * 100, 1), "%)"
      ),
      x = "Distance to TSS (bp, symmetric log scale)",
      y = "Number of Entries"
    ) +
    av_theme_alpha()
}


#' @noRd
.plot_annotation_custom <- function(obj) {

  # Registry-driven: av_annotate_regions() records each label in
  # obj$meta$custom_regions, so detection no longer depends on the is_/in_
  # naming convention. intersect() guards against columns dropped by av_subset().
  custom_cols <- obj$meta$custom_regions %||% character(0)
  custom_cols <- intersect(custom_cols, names(obj$data))
  custom_cols <- custom_cols[vapply(obj$data[custom_cols], is.logical, logical(1))]

  if (length(custom_cols) == 0) {
    return(
      ggplot2::ggplot() +
        ggplot2::annotate(
          "text", x = 0.5, y = 0.5,
          label = "No custom region annotations found.\nUse av_annotate_regions() to add custom regions.",
          size = .av_scaled_size(5), color = "grey50", fontface = "italic"
        ) +
        ggplot2::theme_void() +
        ggplot2::labs(title = "Custom Region Overlap")
    )
  }

  n_total <- nrow(obj$data)

  counts <- vapply(custom_cols, function(col) {
    sum(obj$data[[col]])
  }, integer(1))

  # Strip the is_/in_ prefix when present so the bar labels read naturally;
  # otherwise display the registry label verbatim.
  has_prefix <- grepl("^(is_|in_)", custom_cols)
  display <- ifelse(has_prefix, sub("^(is_|in_)", "", custom_cols), custom_cols)

  plot_dat <- tibble::tibble(
    region = display,
    label  = custom_cols,
    n_overlap = counts,
    pct = counts / n_total * 100
  ) |>
    dplyr::mutate(
      region = forcats::fct_reorder(.data[["region"]], .data[["n_overlap"]])
    )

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
      hjust = -0.1, size = .av_scaled_size(3.5), fontface = "bold"
    ) +
    ggplot2::coord_flip(clip = "off") +
    ggplot2::scale_fill_manual(values = stats::setNames(palette, levels(plot_dat[["region"]])), guide = "none") +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.35))) +
    ggplot2::labs(
      title = "Custom Region Overlap",
      subtitle = paste0(
        n_cols, " region(s) annotated | N = ",
        scales::comma(n_total), " total entries"
      ),
      x = NULL,
      y = "Number of Overlapping Entries"
    ) +
    av_theme_alpha() +
    ggplot2::theme(
      panel.grid.major.y = ggplot2::element_blank()
    )
}
