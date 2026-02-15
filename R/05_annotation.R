#' Annotate Variants with Nearest Gene and High-Resolution Genomic Context
#'
#' Assigns biological context to variants by identifying the nearest gene (TSS),
#' resolving gene symbols, calculating the strand-aware distance to the
#' Transcription Start Site (TSS), and classifying the genomic region using a
#' fine-grained hierarchical scheme.
#'
#' @description
#' This function maps genomic coordinates from the `AlphaVarSet` to a reference
#' transcript database (TxDb). It appends four columns to the `$data` slot:
#' \itemize{
#'   \item \code{nearest_gene}: The Entrez ID of the closest gene.
#'   \item \code{gene_symbol}: The HGNC symbol (resolved via \code{org.Hs.eg.db}).
#'     Falls back to Entrez ID if the annotation package is unavailable.
#'   \item \code{dist_to_tss}: The distance in base pairs to the nearest TSS,
#'     calculated from the exact 1-bp TSS coordinate respecting strand
#'     orientation (+ strand: gene start; - strand: gene end).
#'   \item \code{region_type}: Hierarchical classification using winner-takes-all
#'     logic: \code{"cds"} > \code{"5utr"} > \code{"3utr"} > \code{"intron"} >
#'     \code{"promoter"} > \code{"intergenic"}.
#' }
#'
#' @param obj An object of class \code{AlphaVarSet}.
#' @param txdb_package Character string. Name of the TxDb package to use
#'   (default: \code{"TxDb.Hsapiens.UCSC.hg38.knownGene"}).
#'   Can also be a \code{TxDb} object directly.
#' @param promoter_upstream Numeric. Distance upstream of the TSS to define the
#'   promoter region (default: 2000).
#' @param promoter_downstream Numeric. Distance downstream of the TSS to define
#'   the promoter region (default: 200).
#'
#' @return An \code{AlphaVarSet} object with columns \code{nearest_gene},
#'   \code{gene_symbol}, \code{dist_to_tss}, and \code{region_type} appended
#'   to \code{$data}.
#' @export
#' @importFrom GenomicRanges GRanges mcols distanceToNearest promoters findOverlaps start end seqnames
#' @importFrom IRanges IRanges
#' @importFrom GenomicFeatures genes cdsBy fiveUTRsByTranscript threeUTRsByTranscript
#' @importFrom S4Vectors queryHits subjectHits mcols
#' @importFrom BiocGenerics strand
#' @importFrom methods is
#' @importFrom rlang .data
#'
#' @examples
#' \dontrun{
#' obj <- av_import_csv("variant_scores.csv")
#' obj <- av_annotate_genes(obj, txdb_package = "TxDb.Hsapiens.UCSC.hg38.knownGene")
#' table(obj$data$region_type)
#' head(obj$data[, c("nearest_gene", "gene_symbol", "dist_to_tss", "region_type")])
#' }
av_annotate_genes <- function(obj,
                              txdb_package = "TxDb.Hsapiens.UCSC.hg38.knownGene",
                              promoter_upstream = 2000,
                              promoter_downstream = 200) {

  # --- 1. Validation ---
  if (!inherits(obj, "AlphaVarSet")) stop("Input must be an AlphaVarSet object.")

  # Load TxDb database
  txdb <- .load_txdb(txdb_package)

  # --- 2. Parse User Coordinates to GRanges ---
  variants_gr <- .parse_coords_to_gr(obj$data$coords)

  # --- 3. Extract Genomic Features ---
  message("Extracting gene information from annotation database...")
  genes_gr <- GenomicFeatures::genes(txdb)

  # Keep only standard chromosomes (chr1-22, chrX, chrY, chrM).
  genes_gr <- GenomeInfoDb::keepStandardChromosomes(genes_gr, pruning.mode = "coarse")

  # --- 4. Compute Strand-Aware TSS Distance ---
  message("Calculating strand-aware distances to nearest TSS...")

  # Construct 1-bp TSS GRanges: + strand -> start, - strand -> end
  tss_pos <- ifelse(
    as.character(BiocGenerics::strand(genes_gr)) == "-",
    GenomicRanges::end(genes_gr),
    GenomicRanges::start(genes_gr)
  )
  tss_gr <- GenomicRanges::GRanges(
    seqnames = GenomicRanges::seqnames(genes_gr),
    ranges   = IRanges::IRanges(start = tss_pos, width = 1L),
    strand   = BiocGenerics::strand(genes_gr)
  )
  names(tss_gr) <- names(genes_gr)

  hits <- GenomicRanges::distanceToNearest(variants_gr, tss_gr,
                                           ignore.strand = TRUE)

  # Initialize result vectors
  n_vars <- nrow(obj$data)
  res_gene_id <- rep(NA_character_, n_vars)
  res_dist    <- rep(NA_real_, n_vars)
  res_type    <- rep("intergenic", n_vars)

  query_idx   <- S4Vectors::queryHits(hits)
  subject_idx <- S4Vectors::subjectHits(hits)
  gene_ids    <- names(genes_gr)

  res_gene_id[query_idx] <- gene_ids[subject_idx]
  res_dist[query_idx]    <- S4Vectors::mcols(hits)$distance

  # --- 5. Gene Symbol Resolution ---
  message("Resolving gene symbols...")
  res_symbol <- .resolve_gene_symbols(res_gene_id)

  # --- 6. Hierarchical Region Classification ---
  # Order: cds > 5utr > 3utr > intron > promoter > intergenic
  message("Classifying genomic regions (hierarchical)...")

  # 6a. CDS
  cds_gr <- .safe_extract_features(txdb, "cds")
  if (!is.null(cds_gr)) {
    cds_ov <- GenomicRanges::findOverlaps(variants_gr, cds_gr)
    res_type[unique(S4Vectors::queryHits(cds_ov))] <- "cds"
  }

  # 6b. 5' UTR
  utr5_gr <- .safe_extract_features(txdb, "5utr")
  if (!is.null(utr5_gr)) {
    utr5_ov <- GenomicRanges::findOverlaps(variants_gr, utr5_gr)
    idx_5utr <- unique(S4Vectors::queryHits(utr5_ov))
    # Only override if not already classified as something higher priority
    still_intergenic <- res_type[idx_5utr] == "intergenic"
    res_type[idx_5utr[still_intergenic]] <- "5utr"
  }

  # 6c. 3' UTR
  utr3_gr <- .safe_extract_features(txdb, "3utr")
  if (!is.null(utr3_gr)) {
    utr3_ov <- GenomicRanges::findOverlaps(variants_gr, utr3_gr)
    idx_3utr <- unique(S4Vectors::queryHits(utr3_ov))
    still_lower <- res_type[idx_3utr] %in% c("intergenic")
    res_type[idx_3utr[still_lower]] <- "3utr"
  }

  # 6d. Intron (inside gene body but not exonic/UTR/CDS)
  gene_ov <- GenomicRanges::findOverlaps(variants_gr, genes_gr)
  idx_gene <- unique(S4Vectors::queryHits(gene_ov))
  still_intergenic_gene <- res_type[idx_gene] == "intergenic"
  res_type[idx_gene[still_intergenic_gene]] <- "intron"

  # 6e. Promoter
  promoters_gr <- GenomicRanges::trim(
    GenomicRanges::promoters(genes_gr,
                             upstream = promoter_upstream,
                             downstream = promoter_downstream)
  )
  promoter_ov <- GenomicRanges::findOverlaps(variants_gr, promoters_gr)
  idx_prom <- unique(S4Vectors::queryHits(promoter_ov))
  still_intergenic_prom <- res_type[idx_prom] == "intergenic"
  res_type[idx_prom[still_intergenic_prom]] <- "promoter"

  # --- 7. Update and Return Object ---
  obj$data$nearest_gene <- res_gene_id
  obj$data$gene_symbol  <- res_symbol
  obj$data$dist_to_tss  <- res_dist
  obj$data$region_type  <- res_type

  message("Annotation complete.")
  return(obj)
}

#' Annotate Variants with Custom Regions (e.g., HARs)
#'
#' Checks for overlap between variants and a set of genomic regions provided
#' either as a BED file or a GRanges object. Adds a boolean column to the data.
#'
#' @param obj An object of class `AlphaVarSet`.
#' @param regions Path to a BED file (character) or a `GRanges` object.
#' @param label Character string. Name of the new column (default: "in_region").
#'
#' @return An `AlphaVarSet` object with a new boolean column indicating overlap.
#' @export
#' @importFrom GenomicRanges findOverlaps GRanges
#' @importFrom S4Vectors queryHits
#' @importFrom methods is
av_annotate_regions <- function(obj, regions, label = "in_region") {
  
  # 1. Validation
  if (!inherits(obj, "AlphaVarSet")) stop("Input must be an AlphaVarSet object.")
  if (label %in% names(obj$data)) warning(sprintf("Column '%s' already exists and will be overwritten.", label))
  
  # 2. Parse Regions
  region_gr <- NULL
  
  if (methods::is(regions, "GRanges")) {
    region_gr <- regions
  } else if (is.character(regions) && file.exists(regions)) {
    # We suggest rtracklayer for file import
    if (!requireNamespace("rtracklayer", quietly = TRUE)) {
      stop("Package 'rtracklayer' is required to read BED files. Please install it.")
    }
    region_gr <- rtracklayer::import(regions)
  } else {
    stop("Argument 'regions' must be a GRanges object or a valid file path.")
  }
  
  # 3. Parse Variant Coords
  # Reuse internal helper from previous task
  variants_gr <- .parse_coords_to_gr(obj$data$coords)
  
  # 4. Find Overlaps
  # If no sequence levels in common (e.g., regions on different chromosomes),
  # no overlap is possible — return early with all-FALSE vector
  common_seqs <- intersect(
    GenomeInfoDb::seqlevelsInUse(variants_gr),
    GenomeInfoDb::seqlevelsInUse(region_gr)
  )
  if (length(common_seqs) == 0) {
    obj$data[[label]] <- rep(FALSE, nrow(obj$data))
    return(obj)
  }
  
  # minoverlap=1 is standard. strict overlap.
  ov <- GenomicRanges::findOverlaps(variants_gr, region_gr)
  
  # 5. Create Result Column
  # Initialize FALSE
  res_vec <- rep(FALSE, nrow(obj$data))
  
  # Set TRUE for hits
  # queryHits returns indices of variants that overlap
  res_vec[unique(S4Vectors::queryHits(ov))] <- TRUE
  
  # 6. Update Object
  obj$data[[label]] <- res_vec
  
  return(obj)
}

# --- Internal Helper Functions ---

#' Load TxDb object safely
#' @noRd
.load_txdb <- function(pkg_or_obj) {
  if (methods::is(pkg_or_obj, "TxDb")) {
    return(pkg_or_obj)
  } else if (is.character(pkg_or_obj)) {
    if (!requireNamespace(pkg_or_obj, quietly = TRUE)) {
      stop(sprintf("Package '%s' is required but not installed.", pkg_or_obj))
    }
    # Dynamically load the package namespace
    return(eval(parse(text = paste0(pkg_or_obj, "::", pkg_or_obj))))
  } else {
    stop("Argument 'txdb_package' must be a character string or a TxDb object.")
  }
}

#' Parse "chr:start-end" strings into GRanges (vectorized)
#'
#' Uses `stringr::str_split_fixed()` for vectorized parsing. Handles formats:
#' \itemize{
#'   \item \code{"chr1:100-200"} (standard interval)
#'   \item \code{"chr1:100-100"} (SNV with explicit end)
#'   \item \code{"chr1:100-200:+"} or \code{"chr1:100-200:."} (with strand)
#' }
#'
#' @param coord_strings Character vector of coordinate strings.
#' @return A \code{GRanges} object.
#' @noRd
.parse_coords_to_gr <- function(coord_strings) {
  if (any(is.na(coord_strings))) {
    stop("NA values found in coordinate strings. Cannot parse.")
  }

  # Remove strand suffix if present (trailing :. or :+ or :-)
  clean_coords <- stringr::str_replace(coord_strings, ":[.+-]$", "")

  # Vectorized split: chr:start-end -> 3 columns
  parts <- stringr::str_split_fixed(clean_coords, "[:-]", 3)

  seqnames  <- parts[, 1]
  start_pos <- as.integer(parts[, 2])

  # Handle SNVs: if no end coordinate, end = start
  end_raw <- parts[, 3]
  end_pos <- as.integer(end_raw)
  no_end  <- end_raw == "" | is.na(end_pos)
  end_pos[no_end] <- start_pos[no_end]

  if (any(is.na(start_pos))) {
    stop("Failed to parse coordinates. Ensure format is 'chr:start-end'.")
  }

  GenomicRanges::GRanges(
    seqnames = seqnames,
    ranges   = IRanges::IRanges(start = start_pos, end = end_pos)
  )
}

#' Resolve Entrez IDs to HGNC Gene Symbols
#'
#' Uses `org.Hs.eg.db` for mapping. Falls back to Entrez IDs if package
#' is unavailable.
#'
#' @param entrez_ids Character vector of Entrez Gene IDs (may contain NAs).
#' @return Character vector of gene symbols (same length as input).
#' @noRd
.resolve_gene_symbols <- function(entrez_ids) {
  # Fallback: return Entrez IDs unchanged
  if (!requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
    rlang::warn(
      paste0(
        "Package 'org.Hs.eg.db' not available. ",
        "gene_symbol will contain Entrez IDs instead of HGNC symbols.\n",
        "Install with: BiocManager::install('org.Hs.eg.db')"
      )
    )
    return(entrez_ids)
  }

  if (!requireNamespace("AnnotationDbi", quietly = TRUE)) {
    rlang::warn("Package 'AnnotationDbi' not available. Falling back to Entrez IDs.")
    return(entrez_ids)
  }

  # Only map non-NA, unique IDs for efficiency
  unique_ids <- unique(stats::na.omit(entrez_ids))
  if (length(unique_ids) == 0) return(entrez_ids)

  # Batch mapping: Entrez -> Symbol
  symbol_map <- tryCatch(
    AnnotationDbi::mapIds(
      org.Hs.eg.db::org.Hs.eg.db,
      keys      = unique_ids,
      column    = "SYMBOL",
      keytype   = "ENTREZID",
      multiVals = "first"
    ),
    error = function(e) {
      rlang::warn(paste0("Gene symbol mapping failed: ", e$message))
      stats::setNames(unique_ids, unique_ids)
    }
  )

  # Map back to full vector
  result <- symbol_map[entrez_ids]
  names(result) <- NULL

  # Where mapping returned NA but Entrez ID existed, keep Entrez ID as fallback
  fallback_mask <- is.na(result) & !is.na(entrez_ids)
  result[fallback_mask] <- entrez_ids[fallback_mask]

  result
}

#' Safely Extract Genomic Features from TxDb
#'
#' Wraps feature extraction in tryCatch to handle TxDb objects that may not
#' support all feature types. Returns an unlisted, standard-chromosome GRanges
#' or NULL on failure.
#'
#' @param txdb A TxDb object.
#' @param feature_type One of \code{"cds"}, \code{"5utr"}, \code{"3utr"}.
#' @return A \code{GRanges} object or \code{NULL} if extraction fails.
#' @noRd
.safe_extract_features <- function(txdb, feature_type) {
  tryCatch({
    gr <- switch(feature_type,
      "cds"  = GenomicFeatures::cdsBy(txdb, by = "tx", use.names = FALSE),
      "5utr" = GenomicFeatures::fiveUTRsByTranscript(txdb, use.names = FALSE),
      "3utr" = GenomicFeatures::threeUTRsByTranscript(txdb, use.names = FALSE),
      stop("Unknown feature_type: ", feature_type)
    )
    gr_unlisted <- unlist(gr)
    GenomeInfoDb::keepStandardChromosomes(gr_unlisted, pruning.mode = "coarse")
  }, error = function(e) {
    rlang::warn(paste0("Could not extract ", feature_type, " features: ", e$message))
    NULL
  })
}


# NOTE: av_calc_region_enrichment was removed in TASK_REFACTOR_05.
# Region enrichment is now handled via the unified comparison engine:
#   1. av_annotate_regions(obj, bed_file, label = "is_HAR")
#   2. av_compare_groups(obj, group_by = "is_HAR", compare_by = "gene")
# For visualization, use av_plot_prioritization(obj, region_col = "is_HAR").
# Stats are computed by .compute_region_comparison() in R/10_comparison.R
# and cached in $stats$region_comparisons[[region_col]].