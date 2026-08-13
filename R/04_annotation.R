#' Annotate Variants with Nearest Gene and High-Resolution Genomic Context
#'
#' Assigns biological context to variants by identifying the nearest gene (TSS),
#' resolving gene symbols, calculating the strand-aware distance to the
#' Transcription Start Site (TSS), and classifying the genomic region using a
#' fine-grained hierarchical scheme.
#'
#' @description
#' Maps the exact 1-bp variant position (parsed from \code{obj$data$variant_id},
#' format \code{chr:pos:REF>ALT}) to a reference transcript database (TxDb).
#' Bioconductor lookups run on the deduplicated set of variant positions, so
#' AlphaGenome inputs with many tracks per variant only pay one lookup cost per
#' unique variant. The four annotation columns are joined back onto every row
#' of \code{$data}:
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
#' The four whole-genome TxDb extractions (genes, CDS, 5' UTR, 3' UTR) depend on
#' the annotation database only, so they are cached per TxDb for the duration of
#' the R session. The first call pays the full lookup cost, later calls do not.
#'
#' @param obj An object of class \code{AlphaVarSet}. Must carry a
#'   \code{variant_id} column in the AlphaGenome format \code{chr:pos:REF>ALT}.
#' @param txdb_package Character string. Name of the TxDb package to use
#'   (default: \code{"TxDb.Hsapiens.UCSC.hg38.knownGene"}).
#'   Can also be a \code{TxDb} object directly.
#' @param promoter_upstream Numeric. Distance upstream of the TSS to define the
#'   promoter region (default: 2000).
#' @param promoter_downstream Numeric. Distance downstream of the TSS to define
#'   the promoter region (default: 200).
#'
#' @return An \code{AlphaVarSet} object with columns \code{nearest_gene},
#'   \code{gene_symbol}, \code{dist_to_tss}, and \code{region_type} joined
#'   onto \code{$data} by \code{variant_id}.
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
#' example_file <- system.file(
#'   "extdata", "bcl11a_rs1427407_example.csv",
#'   package = "AlphaVaR"
#' )
#' obj <- av_import_csv(example_file)
#'
#' # TxDb.Hsapiens.UCSC.hg38.knownGene is a ~1 GB Suggests package.
#' if (requireNamespace("TxDb.Hsapiens.UCSC.hg38.knownGene", quietly = TRUE)) {
#'   obj <- av_annotate_genes(
#'     obj,
#'     txdb_package = "TxDb.Hsapiens.UCSC.hg38.knownGene"
#'   )
#'
#'   print(table(obj$data$region_type))
#'
#'   # One annotation row per variant, repeated across all its tracks.
#'   print(unique(
#'     obj$data[, c("variant_id", "gene_symbol", "dist_to_tss", "region_type")]
#'   ))
#' }
av_annotate_genes <- function(obj, txdb_package = "TxDb.Hsapiens.UCSC.hg38.knownGene",
                              promoter_upstream = 2000, promoter_downstream = 200) {

  if (!inherits(obj, "AlphaVarSet")) stop("Input must be an AlphaVarSet object.")
  if (!"variant_id" %in% names(obj$data)) {
    stop("Column 'variant_id' not found in obj$data. Required for annotation.")
  }

  txdb <- .load_txdb(txdb_package)

  # AlphaGenome CSVs carry many tracks per variant; deduplicate before TxDb lookup.
  unique_vids <- unique(obj$data$variant_id)
  variants_gr <- .parse_variant_to_gr(unique_vids)

  rlang::inform("Extracting gene information from annotation database...")
  genes_gr <- .av_cache_fetch(paste0("genes|", .av_txdb_key(txdb)), function() {
    # Keep only standard chromosomes (chr1-22, chrX, chrY, chrM).
    GenomeInfoDb::keepStandardChromosomes(
      GenomicFeatures::genes(txdb),
      pruning.mode = "coarse"
    )
  })

  off_chrom <- !(as.character(GenomicRanges::seqnames(variants_gr)) %in%
                   GenomeInfoDb::seqlevels(genes_gr))
  n_off <- sum(off_chrom)
  if (n_off > 0) {
    rlang::warn(sprintf(
      "%d unique variant(s) on non-standard contigs: nearest_gene/dist_to_tss will be NA and region_type 'intergenic'.",
      n_off
    ))
  }

  rlang::inform("Calculating strand-aware distances to nearest TSS...")

  # 1-bp TSS GRanges: + strand uses gene start, - strand uses gene end.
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

  hits <- GenomicRanges::distanceToNearest(variants_gr, tss_gr, ignore.strand = TRUE)

  n_uniq <- length(variants_gr)
  res_gene_id <- rep(NA_character_, n_uniq)
  res_dist    <- rep(NA_real_, n_uniq)
  res_type    <- rep("intergenic", n_uniq)

  query_idx   <- S4Vectors::queryHits(hits)
  subject_idx <- S4Vectors::subjectHits(hits)
  gene_ids    <- names(genes_gr)

  res_gene_id[query_idx] <- gene_ids[subject_idx]
  res_dist[query_idx]    <- S4Vectors::mcols(hits)$distance

  rlang::inform("Resolving gene symbols...")
  res_symbol <- .resolve_gene_symbols(res_gene_id)

  # Hierarchical region classification, priority: cds > 5utr > 3utr > intron > promoter > intergenic.
  rlang::inform("Classifying genomic regions (hierarchical)...")

  cds_gr <- .safe_extract_features(txdb, "cds")
  if (is.null(cds_gr)) {
    rlang::warn("TxDb has no CDS annotation. Skipping CDS priority tier.")
  } else {
    cds_ov <- GenomicRanges::findOverlaps(variants_gr, cds_gr)
    res_type[unique(S4Vectors::queryHits(cds_ov))] <- "cds"
  }

  utr5_gr <- .safe_extract_features(txdb, "5utr")
  if (is.null(utr5_gr)) {
    rlang::warn("TxDb has no 5' UTR annotation. Skipping 5utr priority tier.")
  } else {
    utr5_ov <- GenomicRanges::findOverlaps(variants_gr, utr5_gr)
    idx_5utr <- unique(S4Vectors::queryHits(utr5_ov))
    # Override only if not already classified at higher priority.
    still_intergenic <- res_type[idx_5utr] == "intergenic"
    res_type[idx_5utr[still_intergenic]] <- "5utr"
  }

  utr3_gr <- .safe_extract_features(txdb, "3utr")
  if (is.null(utr3_gr)) {
    rlang::warn("TxDb has no 3' UTR annotation. Skipping 3utr priority tier.")
  } else {
    utr3_ov <- GenomicRanges::findOverlaps(variants_gr, utr3_gr)
    idx_3utr <- unique(S4Vectors::queryHits(utr3_ov))
    still_lower <- res_type[idx_3utr] == "intergenic"
    res_type[idx_3utr[still_lower]] <- "3utr"
  }

  # Gene-body residue after CDS/UTR pass is intronic.
  gene_ov <- GenomicRanges::findOverlaps(variants_gr, genes_gr)
  idx_gene <- unique(S4Vectors::queryHits(gene_ov))
  still_intergenic_gene <- res_type[idx_gene] == "intergenic"
  res_type[idx_gene[still_intergenic_gene]] <- "intron"

  promoters_gr <- GenomicRanges::trim(
    GenomicRanges::promoters(genes_gr,
                             upstream = promoter_upstream,
                             downstream = promoter_downstream)
  )
  promoter_ov <- GenomicRanges::findOverlaps(variants_gr, promoters_gr)
  idx_prom <- unique(S4Vectors::queryHits(promoter_ov))
  still_intergenic_prom <- res_type[idx_prom] == "intergenic"
  res_type[idx_prom[still_intergenic_prom]] <- "promoter"

  lookup_tbl <- tibble::tibble(
    variant_id   = unique_vids,
    nearest_gene = res_gene_id,
    gene_symbol  = res_symbol,
    dist_to_tss  = res_dist,
    region_type  = res_type
  )

  # Drop any pre-existing annotation columns so a re-run replaces rather than duplicates.
  out_cols <- c("nearest_gene", "gene_symbol", "dist_to_tss", "region_type")
  obj$data <- obj$data |>
    dplyr::select(-dplyr::any_of(out_cols)) |>
    dplyr::left_join(lookup_tbl, by = "variant_id")

  rlang::inform("Annotation complete.")
  obj
}

#' Annotate Variants with Custom Regions (e.g., HARs)
#'
#' Checks for overlap between variants and a set of genomic regions provided
#' either as a BED file or a GRanges object. Adds a boolean column to the data.
#' Uses the 1-bp variant anchor parsed from \code{variant_id} (format
#' \code{chr:pos:REF>ALT}); deduplicates across rows that share a variant
#' before the overlap call and joins the result back.
#'
#' @param obj An object of class `AlphaVarSet`. Must carry a \code{variant_id}
#'   column in the AlphaGenome format \code{chr:pos:REF>ALT}.
#' @param regions Path to a BED file (character) or a `GRanges` object.
#' @param label Character string. Name of the new column (default: "in_region").
#'   Also registered in \code{obj$meta$custom_regions} so downstream consumers
#'   (e.g. \code{av_plot_annotation(type = "custom")}) can discover the column
#'   regardless of its naming convention.
#'
#' @return An `AlphaVarSet` object with a new boolean column indicating overlap.
#' @export
#' @importFrom GenomicRanges findOverlaps GRanges
#' @importFrom S4Vectors queryHits
#' @importFrom methods is
#'
#' @examples
#' example_file <- system.file(
#'   "extdata", "bcl11a_rs1427407_example.csv",
#'   package = "AlphaVaR"
#' )
#' obj <- av_import_csv(example_file)
#'
#' # Two windows on chr2; only the first covers the BCL11A intronic variant.
#' regions <- GenomicRanges::GRanges(
#'   seqnames = "chr2",
#'   ranges = IRanges::IRanges(
#'     start = c(60490000, 60600000),
#'     end   = c(60491500, 60601500)
#'   )
#' )
#'
#' obj <- av_annotate_regions(obj, regions, label = "in_enhancer")
#' print(table(obj$data$in_enhancer))
#'
#' # The label is registered so downstream plots can discover the column.
#' print(obj$meta$custom_regions)
av_annotate_regions <- function(obj, regions, label = "in_region") {

  if (!inherits(obj, "AlphaVarSet")) stop("Input must be an AlphaVarSet object.")
  if (!"variant_id" %in% names(obj$data)) {
    stop("Column 'variant_id' not found in obj$data. Required for annotation.")
  }
  if (label %in% names(obj$data)) warning(sprintf("Column '%s' already exists and will be overwritten.", label))

  region_gr <- NULL
  if (methods::is(regions, "GRanges")) {
    region_gr <- regions
  } else if (is.character(regions) && file.exists(regions)) {
    if (!requireNamespace("rtracklayer", quietly = TRUE)) {
      stop("Package 'rtracklayer' is required to read BED files. Please install it.")
    }
    region_gr <- rtracklayer::import(regions)
  } else {
    stop("Argument 'regions' must be a GRanges object or a valid file path.")
  }

  unique_vids <- unique(obj$data$variant_id)
  variants_gr <- .parse_variant_to_gr(unique_vids)

  # No shared seqlevels (disjoint chromosome sets): no overlap possible.
  common_seqs <- intersect(
    GenomeInfoDb::seqlevelsInUse(variants_gr),
    GenomeInfoDb::seqlevelsInUse(region_gr)
  )
  if (length(common_seqs) == 0) {
    res_vec <- rep(FALSE, length(unique_vids))
  } else {
    ov <- GenomicRanges::findOverlaps(variants_gr, region_gr)
    res_vec <- rep(FALSE, length(unique_vids))
    res_vec[unique(S4Vectors::queryHits(ov))] <- TRUE
  }

  lookup_tbl <- tibble::tibble(variant_id = unique_vids)
  lookup_tbl[[label]] <- res_vec

  # Invalidate any cached one-vs-rest comparison keyed on this label, since the
  # boolean assignment may have changed.
  obj$stats$comparisons[[paste0(label, "_vs_rest")]] <- NULL

  obj$data <- obj$data |>
    dplyr::select(-dplyr::any_of(label)) |>
    dplyr::left_join(lookup_tbl, by = "variant_id")

  obj$meta$custom_regions <- unique(c(obj$meta$custom_regions, label))
  obj
}

#' Load TxDb object safely
#' @noRd
.load_txdb <- function(pkg_or_obj) {
  if (methods::is(pkg_or_obj, "TxDb")) {
    pkg_or_obj
  } else if (is.character(pkg_or_obj)) {
    if (!requireNamespace(pkg_or_obj, quietly = TRUE)) {
      stop(sprintf("Package '%s' is required but not installed.", pkg_or_obj))
    }
    eval(parse(text = paste0(pkg_or_obj, "::", pkg_or_obj)))
  } else {
    stop("Argument 'txdb_package' must be a character string or a TxDb object.")
  }
}

#' Parse AlphaGenome variant_id into 1-bp anchor GRanges (vectorized)
#'
#' Splits the AlphaGenome `variant_id` format `chr:pos:REF>ALT` into a GRanges
#' whose ranges are 1-bp anchors at `pos`. SNVs and indels share the same
#' anchor convention; precise indel width is not modeled because TSS distance
#' and exonic overlap for AlphaGenome variants are dominated by the anchor.
#'
#' @param variant_ids Character vector of variant_id strings.
#' @return A \code{GRanges} of length(variant_ids), each width 1.
#' @noRd
.parse_variant_to_gr <- function(variant_ids) {
  if (any(is.na(variant_ids))) {
    stop("NA values found in variant_id. Cannot parse.")
  }

  parts <- stringr::str_split_fixed(variant_ids, ":", 3)
  seqnames <- parts[, 1]
  pos      <- as.integer(parts[, 2])

  if (any(is.na(pos))) {
    stop("Failed to parse variant_id. Expected format 'chr:pos:REF>ALT'.")
  }

  GenomicRanges::GRanges(
    seqnames = seqnames,
    ranges   = IRanges::IRanges(start = pos, width = 1L)
  )
}

#' Parse "chr:start-end" interval strings into GRanges (vectorized)
#'
#' Used for interval inputs (e.g. AlphaGenome `scored_interval`, locus-plot
#' windows). Handles formats:
#' \itemize{
#'   \item \code{"chr1:100-200"} (standard interval)
#'   \item \code{"chr1:100-100"} (single-base with explicit end)
#'   \item \code{"chr1:100-200:+"} or \code{"chr1:100-200:."} (with strand)
#' }
#'
#' @param coord_strings Character vector of interval coordinate strings.
#' @return A \code{GRanges} object.
#' @noRd
.parse_interval_to_gr <- function(coord_strings) {
  if (any(is.na(coord_strings))) {
    stop("NA values found in coordinate strings. Cannot parse.")
  }

  # Strip trailing strand suffix (:., :+, :-) before splitting.
  clean_coords <- stringr::str_replace(coord_strings, ":[.+-]$", "")

  parts <- stringr::str_split_fixed(clean_coords, "[:-]", 3)

  seqnames  <- parts[, 1]
  start_pos <- as.integer(parts[, 2])

  # Single-base intervals may arrive without an end coordinate; default end = start.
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

  # Map only unique non-NA IDs; results are scattered back over the full vector below.
  unique_ids <- unique(stats::na.omit(entrez_ids))
  if (length(unique_ids) == 0) return(entrez_ids)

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

  result <- symbol_map[entrez_ids]
  names(result) <- NULL

  # Where the symbol lookup returned NA but the Entrez ID was present, keep the Entrez ID.
  fallback_mask <- is.na(result) & !is.na(entrez_ids)
  result[fallback_mask] <- entrez_ids[fallback_mask]

  result
}

#' Safely Extract Genomic Features from TxDb
#'
#' Wraps feature extraction in tryCatch to handle TxDb objects that may not
#' support all feature types. Returns an unlisted, standard-chromosome GRanges
#' or NULL on failure. The extraction spans the whole genome and depends on the
#' TxDb alone, so the result is cached per TxDb for the session.
#'
#' @param txdb A TxDb object.
#' @param feature_type One of \code{"cds"}, \code{"5utr"}, \code{"3utr"}.
#' @return A \code{GRanges} object or \code{NULL} if extraction fails.
#' @noRd
.safe_extract_features <- function(txdb, feature_type) {
  key <- paste0(feature_type, "|", .av_txdb_key(txdb))
  .av_cache_fetch(key, function() {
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
  })
}
