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
#' @eval AlphaVaR:::av_doc_plot_info("locus")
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
  
  # Gene boundaries (true range of variants for this gene)
  var_start <- min(plot_dat$var_pos)
  var_end   <- max(plot_dat$var_pos)
  chrom     <- plot_dat$var_chrom[1]

  # Try to look up real gene coordinates from TxDb

  gene_coords <- .av_get_gene_coords(gene_name)

  if (!is.null(gene_coords)) {
    # SUCCESS: use biological gene boundaries + 10% padding
    gene_span <- gene_coords$end - gene_coords$start
    padding   <- max(gene_span * 0.10, 1000)  # at least 1 kb padding
    min_pos   <- gene_coords$start - padding
    max_pos   <- gene_coords$end + padding
    subtitle_text <- paste0(
      gene_coords$chrom, ":",
      scales::comma(gene_coords$start), "-",
      scales::comma(gene_coords$end),
      " (", nrow(plot_dat), " variants)"
    )
  } else {
    # FAIL: fall back to variant range + user-supplied flank
    min_pos <- var_start - flank_bp
    max_pos <- var_end + flank_bp
    subtitle_text <- paste0(
      "Gene Locus: ", gene_name,
      " (coordinates unavailable, ",
      nrow(plot_dat), " variants)"
    )
  }
  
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


# =============================================================================
# Internal Helper: Gene Coordinates from TxDb
# =============================================================================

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
  # Guard: both annotation packages must be available

  if (!requireNamespace("org.Hs.eg.db", quietly = TRUE) ||
      !requireNamespace("AnnotationDbi", quietly = TRUE) ||
      !requireNamespace("TxDb.Hsapiens.UCSC.hg38.knownGene", quietly = TRUE)) {
    return(NULL)
  }

  tryCatch({
    # Step 1: Symbol -> Entrez ID
    entrez_id <- suppressMessages(AnnotationDbi::mapIds(
      org.Hs.eg.db::org.Hs.eg.db,
      keys      = gene_name,
      column    = "ENTREZID",
      keytype   = "SYMBOL",
      multiVals = "first"
    ))

    if (is.na(entrez_id) || length(entrez_id) == 0) return(NULL)

    # Step 2: Entrez ID -> GRanges from TxDb
    txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene::TxDb.Hsapiens.UCSC.hg38.knownGene
    gene_gr <- GenomicFeatures::genes(
      txdb,
      filter = list(gene_id = as.character(entrez_id))
    )

    if (length(gene_gr) == 0) return(NULL)

    # Step 3: Extract coordinates from the first (and typically only) hit
    list(
      chrom = as.character(GenomeInfoDb::seqnames(gene_gr)[1]),
      start = BiocGenerics::start(gene_gr)[1],
      end   = BiocGenerics::end(gene_gr)[1]
    )
  }, error = function(e) {
    NULL
  })
}


# =============================================================================
# UCSC-Style Genome Browser View
# =============================================================================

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
#' @param gene_colors Named vector of colors for gene features. Defaults provided.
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
av_plot_interval <- function(obj, 
                              txdb = NULL,
                              show_all_transcripts = FALSE,
                              variant_color = "#E74C3C",
                              gene_colors = c(
                                exon = "#2C3E50",
                                utr = "#7F8C8D",
                                intron = "#BDC3C7"
                              ),
                              label_genes = TRUE,
                              highlight_variant = NULL) {
  
 validate_AlphaVarSet(obj)
  dat <- obj$data
  
  # --- 1. Determine scored interval ---
  # Check for coords/scored_interval column
  interval_col <- NULL
  if ("scored_interval" %in% names(dat)) {
    interval_col <- "scored_interval"
  } else if ("coords" %in% names(dat)) {
    interval_col <- "coords"
  }
  
  if (is.null(interval_col)) {
    stop("No 'scored_interval' or 'coords' column found. Required for interval visualization.")
  }
  
  # Parse the interval - take the first unique one (all should be same interval)
  unique_intervals <- unique(dat[[interval_col]])
  unique_intervals <- unique_intervals[!is.na(unique_intervals)]
  
  if (length(unique_intervals) == 0) {
    stop("No valid interval coordinates found.")
  }
  
  # Parse first interval
  interval_parsed <- parse_coords(unique_intervals[1])
  if (is.na(interval_parsed$chrom[1])) {
    stop("Could not parse interval: ", unique_intervals[1])
  }
  
  interval_chrom <- interval_parsed$chrom[1]
  interval_start <- interval_parsed$start[1]
  interval_end <- interval_parsed$end[1]
  interval_width <- interval_end - interval_start
  
  # --- 2. Parse variant positions ---
  if (!"variant_id" %in% names(dat)) {
    stop("No 'variant_id' column found. Required for variant visualization.")
  }
  
  # Get unique variants
  unique_variants <- unique(dat$variant_id)
  unique_variants <- unique_variants[!is.na(unique_variants)]
  
  # Parse positions
  variant_positions <- parse_variant_position(unique_variants)
  variant_positions$variant_id <- unique_variants
  variant_positions <- variant_positions[!is.na(variant_positions$var_pos), ]
  
  if (nrow(variant_positions) == 0) {
    stop("Could not parse any variant positions from variant_id column.")
  }
  
  # --- 3. Initialize plot layers ---
  plot_layers <- list()
  y_levels <- list()  # Track y-positions for different elements
  current_y <- 0

  # --- Helper: Convert Entrez IDs to Gene Symbols ---
  entrez_to_symbol <- function(entrez_ids) {
    if (!requireNamespace("org.Hs.eg.db", quietly = TRUE) ||
        !requireNamespace("AnnotationDbi", quietly = TRUE)) {
      return(entrez_ids)  # Return as-is if packages not available
    }
    
    tryCatch({
      symbols <- suppressMessages(AnnotationDbi::mapIds(
        org.Hs.eg.db::org.Hs.eg.db,
        keys = as.character(entrez_ids),
        column = "SYMBOL",
        keytype = "ENTREZID",
        multiVals = "first"
      ))
      # Replace NAs with original IDs
      symbols[is.na(symbols)] <- entrez_ids[is.na(symbols)]
      symbols
    }, error = function(e) {
      entrez_ids
    })
  }
  
  # --- 4. Get transcripts if txdb provided ---
  gene_data <- NULL
  if (!is.null(txdb)) {
    
    # Create GRanges for interval
    interval_gr <- GenomicRanges::GRanges(
      seqnames = interval_chrom,
      ranges = IRanges::IRanges(start = interval_start, end = interval_end)
    )
    
    # Get transcripts overlapping interval
    tryCatch({
      tx <- GenomicFeatures::transcripts(txdb, columns = c("tx_id", "tx_name", "gene_id"))
      tx_overlap <- IRanges::subsetByOverlaps(tx, interval_gr)
      
      if (length(tx_overlap) > 0) {
        # Get exons for these transcripts
        tx_ids <- S4Vectors::mcols(tx_overlap)$tx_id
        
        # Get exons by transcript
        exons_by_tx <- GenomicFeatures::exonsBy(txdb, by = "tx", use.names = TRUE)
        
        # Filter to our transcripts
        tx_names <- S4Vectors::mcols(tx_overlap)$tx_name
        exons_by_tx <- exons_by_tx[names(exons_by_tx) %in% tx_names]
        
        if (length(exons_by_tx) > 0) {
          # Build transcript data
          tx_data_list <- lapply(names(exons_by_tx), function(tx_name) {
            exons <- exons_by_tx[[tx_name]]
            tx_info <- tx_overlap[S4Vectors::mcols(tx_overlap)$tx_name == tx_name]
            
            # Get gene_id
            gene_ids <- S4Vectors::mcols(tx_info)$gene_id
            gene_id <- if (length(gene_ids) > 0 && !is.null(gene_ids[[1]])) {
              gene_ids[[1]][1]
            } else {
              tx_name
            }
            
            # Build exon data
            exon_df <- dplyr::tibble(
              tx_name = tx_name,
              gene_id = gene_id,
              tx_start = min(GenomicRanges::start(tx_info)),
              tx_end = max(GenomicRanges::end(tx_info)),
              tx_width = max(GenomicRanges::end(tx_info)) - min(GenomicRanges::start(tx_info)),
              exon_start = GenomicRanges::start(exons),
              exon_end = GenomicRanges::end(exons),
              strand = as.character(GenomicRanges::strand(tx_info))[1]
            )
            exon_df
          })
          
          gene_data <- dplyr::bind_rows(tx_data_list)
          
          # Remove transcripts without gene_id (orphan transcripts)
          gene_data <- gene_data |>
            dplyr::filter(!is.na(gene_id))
          
          # Convert Entrez IDs to Gene Symbols
          if (nrow(gene_data) > 0) {
            unique_entrez <- unique(gene_data$gene_id)
            symbol_map <- entrez_to_symbol(unique_entrez)
            gene_data$gene_symbol <- symbol_map[gene_data$gene_id]
          }
          
          # Filter to longest transcript per gene if requested
          if (!show_all_transcripts && nrow(gene_data) > 0) {
            # Get unique transcripts with their widths
            tx_widths <- gene_data |>
              dplyr::distinct(tx_name, gene_id, tx_width) |>
              dplyr::group_by(gene_id) |>
              dplyr::slice_max(tx_width, n = 1, with_ties = FALSE) |>
              dplyr::ungroup()
            
            gene_data <- gene_data |>
              dplyr::filter(tx_name %in% tx_widths$tx_name)
          }
        }
      }
    }, error = function(e) {
      warning("Could not retrieve transcript data: ", e$message)
    })
  }
  
  # --- 5. Build the plot ---
  
  # Calculate y-positions
  # Track layout: from bottom to top
  # - Interval bar (y = 0)
  # - Transcripts (y = 1, 2, 3, ...)
  # - Variant markers at top
  
  # Calculate plot x-range (needs to accommodate genes that extend beyond interval)
  plot_xmin <- interval_start
  plot_xmax <- interval_end
  
  if (!is.null(gene_data) && nrow(gene_data) > 0) {
    plot_xmin <- min(plot_xmin, min(gene_data$tx_start, na.rm = TRUE))
    plot_xmax <- max(plot_xmax, max(gene_data$tx_end, na.rm = TRUE))
  }
  
  plot_width <- plot_xmax - plot_xmin
  
  # Base data frame for ggplot
  plot_df <- dplyr::tibble(x = 0, y = 0)  # Placeholder
  
  # Pre-calculate y_max for proper scaling
  n_genes <- if (!is.null(gene_data) && nrow(gene_data) > 0) {
    length(unique(gene_data$gene_id))
  } else {
    0
  }
  estimated_variant_y <- n_genes + 1.5
  estimated_y_max <- estimated_variant_y + 1.5
  
  # Create boundary points to force correct scale limits
  boundary_df <- dplyr::tibble(
    x = c(plot_xmin - plot_width * 0.05, plot_xmax + plot_width * 0.08,
          plot_xmin - plot_width * 0.05, plot_xmax + plot_width * 0.08),
    y = c(-0.8, -0.8, estimated_y_max, estimated_y_max)
  )
  
  p <- ggplot2::ggplot() +
    # Invisible boundary layer to set scale limits
    ggplot2::geom_point(
      data = boundary_df,
      ggplot2::aes(x = x, y = y),
      alpha = 0, size = 0
    )
  
  # --- 5a. Draw scored interval bar ---
  interval_y <- 0
  p <- p + 
    ggplot2::annotate(
      "rect",
      xmin = interval_start, xmax = interval_end,
      ymin = interval_y - 0.15, ymax = interval_y + 0.15,
      fill = "#3498DB", alpha = 0.3, color = "#3498DB", linewidth = 0.5
    ) +
    ggplot2::annotate(
      "text",
      x = interval_start, y = interval_y - 0.55,
      label = "Scored Interval",
      hjust = 0, size = .av_scaled_size(3), color = "#3498DB", fontface = "bold"
    )
  
  current_y <- 1
  
  # --- 5b. Draw gene tracks ---
  if (!is.null(gene_data) && nrow(gene_data) > 0) {
    # Use gene_symbol if available, fallback to gene_id
    if (!"gene_symbol" %in% names(gene_data)) {
      gene_data$gene_symbol <- gene_data$gene_id
    }
    
    # Assign y-positions to genes
    unique_genes <- unique(gene_data$gene_id)
    gene_y_map <- setNames(seq_along(unique_genes), unique_genes)
    
    gene_data$y_pos <- gene_y_map[gene_data$gene_id]
    
    # Draw intron lines (thin line spanning full transcript)
    # Clip to plot range to avoid "removed rows" warnings
    x_range_min <- plot_xmin - plot_width * 0.05
    x_range_max <- plot_xmax + plot_width * 0.08
    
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
    
    # Draw exons (thick rectangles) - clip to plot range
    exon_height <- 0.3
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
          ymin = y_pos - exon_height, ymax = y_pos + exon_height
        ),
        fill = gene_colors["exon"],
        color = NA
      )
    
    # Draw strand direction arrows on introns (as a single layer)
    arrow_data_list <- lapply(seq_len(nrow(intron_data)), function(i) {
      tx_row <- intron_data[i, ]
      arrow_dir <- if (tx_row$strand == "-") "<" else ">"
      
      n_arrows <- min(5, floor((tx_row$tx_end - tx_row$tx_start) / (plot_width / 20)))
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
    
    # Add gene labels (using gene_symbol) - place at end of transcript
    if (label_genes) {
      label_data <- gene_data |>
        dplyr::distinct(gene_id, gene_symbol, tx_start, tx_end, y_pos) |>
        dplyr::mutate(label_x = pmin(tx_end, x_range_max) + plot_width * 0.01) |>
        dplyr::filter(label_x <= x_range_max + plot_width * 0.06)
      
      p <- p + 
        ggplot2::geom_text(
          data = label_data,
          ggplot2::aes(x = label_x, y = y_pos, label = gene_symbol),
          hjust = 0, size = .av_scaled_size(3), fontface = "italic", color = gene_colors["exon"]
        )
    }
    
    current_y <- max(gene_data$y_pos) + 1.5
  }
  
  # --- 5c. Draw variant markers ---
  variant_y <- current_y
  
  # Filter variants within the visible plot range
  plot_xmin_vis <- plot_xmin - plot_width * 0.05
  plot_xmax_vis <- plot_xmax + plot_width * 0.08
  
  variants_in_range <- variant_positions |>
    dplyr::filter(var_pos >= plot_xmin_vis & var_pos <= plot_xmax_vis)
  
  if (nrow(variants_in_range) > 0) {
    # Draw vertical lines from bottom to variant position
    p <- p + 
      ggplot2::geom_segment(
        data = variants_in_range,
        ggplot2::aes(x = var_pos, xend = var_pos, y = -0.5, yend = variant_y),
        color = variant_color, linewidth = 1.5, alpha = 0.8,
        linetype = "solid"
      ) +
      ggplot2::geom_point(
        data = variants_in_range,
        ggplot2::aes(x = var_pos, y = variant_y),
        color = variant_color, size = 5, shape = 18
      )
    
    # Add variant labels above (using ggrepel for dense regions)
    p <- p + 
      ggrepel::geom_text_repel(
        data = variants_in_range,
        ggplot2::aes(
          x = var_pos, y = variant_y,
          label = paste0(ref, ">", alt)
        ),
        size = .av_scaled_size(3), color = variant_color, fontface = "bold",
        nudge_y = 0.5,
        direction = "x",
        segment.color = variant_color,
        segment.alpha = 0.4,
        segment.size = 0.3,
        min.segment.length = 0,
        max.overlaps = Inf,
        box.padding = 0.3
      )
  }
  
  # --- 5d. Highlight specific variant if requested ---
  if (!is.null(highlight_variant)) {
    highlight_row <- variants_in_range |>
      dplyr::filter(variant_id == highlight_variant)
    
    if (nrow(highlight_row) > 0) {
      p <- p + 
        ggplot2::annotate(
          "rect",
          xmin = highlight_row$var_pos[1] - interval_width * 0.01,
          xmax = highlight_row$var_pos[1] + interval_width * 0.01,
          ymin = -1, ymax = variant_y + 1,
          fill = variant_color, alpha = 0.1
        )
    }
  }
  
  # --- 6. Final styling ---
  y_max <- variant_y + 1.5
  
  p <- p +
    ggplot2::coord_cartesian(
      xlim = c(plot_xmin - plot_width * 0.05, 
               plot_xmax + plot_width * 0.08),
      ylim = c(-0.8, y_max),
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