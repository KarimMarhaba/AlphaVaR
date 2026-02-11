#' Annotate Variants with Nearest Gene and Genomic Context
#'
#' Assigns biological context to variants by identifying the nearest gene (TSS),
#' calculating the distance to the Transcription Start Site (TSS), and classifying
#' the genomic region.
#'
#' @description
#' This function maps genomic coordinates from the `AlphaVarSet` to a reference
#' transcript database (TxDb). It appends three columns to the `$data` slot:
#' \itemize{
#'   \item \code{nearest_gene}: The Entrez ID (or identifier) of the closest gene.
#'   \item \code{dist_to_tss}: The distance in base pairs to the nearest TSS.
#'   \item \code{region_type}: Classification into "promoter", "gene_body", or "intergenic".
#' }
#'
#' @param obj An object of class \code{AlphaVarSet}.
#' @param txdb_package Character string. Name of the TxDb package to use 
#' (default: "TxDb.Hsapiens.UCSC.hg38.knownGene"). 
#' Can also be a \code{TxDb} object directly.
#' @param promoter_upstream Numeric. Distance upstream of the TSS to define the promoter region (default: 2000).
#' @param promoter_downstream Numeric. Distance downstream of the TSS to define the promoter region (default: 200).
#'
#' @return An \code{AlphaVarSet} object with updated metadata columns.
#' @export
#' @importFrom GenomicRanges GRanges mcols distanceToNearest promoters findOverlaps
#' @importFrom IRanges IRanges
#' @importFrom GenomicFeatures genes
#' @importFrom S4Vectors queryHits subjectHits mcols
#' @importFrom methods is
#' @importFrom rlang .data
av_annotate_genes <- function(obj, 
                              txdb_package = "TxDb.Hsapiens.UCSC.hg38.knownGene",
                              promoter_upstream = 2000,
                              promoter_downstream = 200) {
  
  # 1. Validation
  if (!inherits(obj, "AlphaVarSet")) stop("Input must be an AlphaVarSet object.")
  
  # Load TxDb database
  txdb <- .load_txdb(txdb_package)
  
  # 2. Parse User Coordinates to GRanges
  # Converts the string representation "chr:start-end" into a GRanges object
  variants_gr <- .parse_coords_to_gr(obj$data$coords)
  
  # 3. Extract Genomic Features
  # We extract gene definitions to calculate proximity and location
  message("Extracting gene information from annotation database...")
  genes_gr <- GenomicFeatures::genes(txdb)
  
  # Keep only standard chromosomes (chr1-22, chrX, chrY, chrM).
  # Alt/random scaffolds can produce out-of-bound promoter ranges and are

  # irrelevant for variant-level annotation.
  genes_gr <- GenomeInfoDb::keepStandardChromosomes(genes_gr, pruning.mode = "coarse")
  
  # Define promoters based on the TSS of the extracted genes
  # trim() clamps any remaining edge-of-chromosome promoters to valid bounds
  promoters_gr <- GenomicRanges::trim(
    GenomicRanges::promoters(genes_gr, 
                             upstream = promoter_upstream, 
                             downstream = promoter_downstream)
  )
  
  # 4. Calculate Nearest Gene (Distance to TSS)
  message("Calculating distances to nearest TSS...")
  
  # Calculate distance to the nearest promoter/TSS (ignoring strand orientation for simple distance)
  hits <- GenomicRanges::distanceToNearest(variants_gr, promoters_gr, ignore.strand = TRUE)
  
  # Initialize result vectors
  n_vars <- nrow(obj$data)
  res_gene_id <- rep(NA_character_, n_vars)
  res_dist <- rep(NA_real_, n_vars)
  res_type <- rep("intergenic", n_vars) # Default state
  
  # Map results back to the original data structure
  query_idx <- S4Vectors::queryHits(hits)
  subject_idx <- S4Vectors::subjectHits(hits)
  
  # Retrieve Gene IDs (typically Entrez IDs in TxDb objects)
  gene_ids <- names(genes_gr) 
  
  res_gene_id[query_idx] <- gene_ids[subject_idx]
  res_dist[query_idx] <- S4Vectors::mcols(hits)$distance
  
  # 5. Determine Region Type 
  # Hierarchy: Promoter > Gene Body > Intergenic
  
  # A. Check Promoter Overlaps
  promoter_ov <- GenomicRanges::findOverlaps(variants_gr, promoters_gr)
  res_type[S4Vectors::queryHits(promoter_ov)] <- "promoter"
  
  # B. Check Gene Body Overlaps 
  # Only check variants that are NOT already classified as promoters
  gene_ov <- GenomicRanges::findOverlaps(variants_gr, genes_gr)
  gene_hits_idx <- S4Vectors::queryHits(gene_ov)
  
  is_promoter <- res_type == "promoter"
  is_in_gene <- seq_len(n_vars) %in% gene_hits_idx
  
  # Assign "gene_body" only if it overlaps a gene but is not in the promoter region
  res_type[!is_promoter & is_in_gene] <- "gene_body"
  
  # 6. Update and Return Object
  obj$data$nearest_gene <- res_gene_id
  obj$data$dist_to_tss <- res_dist
  obj$data$region_type <- res_type
  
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

#' Parse "chr:start-end" strings into GRanges
#' @noRd
.parse_coords_to_gr <- function(coord_strings) {
  # Expected formats:
  # "chr1:100-200" (standard)
  # "chr1:100" (SNV, no end)
  # "chr1:100-200:." or "chr1:100-200:+" (with strand info)
  
  # First, remove strand information if present (trailing :. or :+ or :-)
  clean_coords <- stringr::str_replace(coord_strings, ":[.+-]$", "")
  
  # Split string by delimiters ':' and '-'
  parts <- stringr::str_split_fixed(clean_coords, "[:-]", 3)
  
  seqnames <- parts[, 1]
  start_pos <- as.numeric(parts[, 2])
  
  # Handle potential SNVs where end coordinate might be omitted implies end = start
  end_pos <- as.numeric(parts[, 3])
  end_pos[parts[, 3] == "" | is.na(end_pos)] <- start_pos[parts[, 3] == "" | is.na(end_pos)]
  
  if (any(is.na(start_pos))) {
    stop("Failed to parse coordinates. Ensure format is 'chr:start-end'.")
  }
  
  GenomicRanges::GRanges(
    seqnames = seqnames,
    ranges = IRanges::IRanges(start = start_pos, end = end_pos)
  )
}


#' Calculate Region Enrichment Statistics
#'
#' Compares variant scores inside vs outside annotated genomic regions.
#' Runs a Wilcoxon Rank Sum Test to determine if variants within the specified
#' regions have significantly different scores than the background.
#'
#' @param obj An object of class \code{AlphaVarSet} with an annotated region column.
#' @param region_col Character string. Name of the logical column indicating region membership
#'   (created by \code{av_annotate_regions}, e.g., "is_HAR").
#' @param abs_score Logical. If TRUE (default), uses absolute scores for comparison.
#'
#' @return The \code{AlphaVarSet} object with results stored in \code{obj$stats$prioritization}.
#'   The prioritization list contains:
#'   \itemize{
#'     \item \code{wilcoxon}: Wilcoxon test results (statistic, p_value, medians).
#'     \item \code{summary}: Count summary (n_inside, n_outside, pct_inside).
#'     \item \code{region_col}: Name of the region column used.
#'   }
#'
#' @details
#' This function is designed for prioritization analysis of variants in biologically
#' relevant regions (e.g., HARs, enhancers, conserved elements). The Wilcoxon test
#' is non-parametric and robust to outliers.
#'
#' @examples
#' \dontrun{
#' # Annotate with HARs
#' obj <- av_annotate_regions(obj, "path/to/HARs.bed", label = "is_HAR")
#' # Calculate enrichment
#' obj <- av_calc_region_enrichment(obj, region_col = "is_HAR")
#' # View results
#' obj$stats$prioritization
#' }
#'
#' @importFrom stats wilcox.test median
#' @importFrom rlang warn
#' @export
av_calc_region_enrichment <- function(obj, region_col, abs_score = TRUE) {
  validate_AlphaVarSet(obj)
  
 # Check region column exists
  if (!region_col %in% names(obj$data)) {
    stop(paste("Region column '", region_col, "' not found in data.", sep = ""))
  }
  
  # Check region column is logical
  if (!is.logical(obj$data[[region_col]])) {
    stop(paste("Region column '", region_col, "' must be a logical (boolean) column.", sep = ""))
  }
  
  # Prepare data
  dat <- obj$data
  inside <- dat[[region_col]]
  scores <- if (abs_score) abs(dat$score) else dat$score
  
  # Calculate summary statistics
  n_inside <- sum(inside, na.rm = TRUE)
  n_outside <- sum(!inside, na.rm = TRUE)
  n_total <- n_inside + n_outside
  pct_inside <- round(100 * n_inside / n_total, 2)
  
  # Edge case handling
  if (n_inside == 0) {
    rlang::warn("No variants inside the region. Cannot calculate enrichment.")
    obj$stats$prioritization <- list(
      wilcoxon = list(statistic = NA, p_value = NA, median_inside = NA, median_outside = NA),
      summary = list(n_inside = 0, n_outside = n_outside, pct_inside = 0),
      region_col = region_col
    )
    return(obj)
  }
  
  if (n_outside == 0) {
    rlang::warn("All variants are inside the region. No background for comparison.")
    obj$stats$prioritization <- list(
      wilcoxon = list(statistic = NA, p_value = NA, median_inside = NA, median_outside = NA),
      summary = list(n_inside = n_inside, n_outside = 0, pct_inside = 100),
      region_col = region_col
    )
    return(obj)
  }
  
  # Perform Wilcoxon test
  scores_inside <- scores[inside]
  scores_outside <- scores[!inside]
  
  wt <- stats::wilcox.test(scores_inside, scores_outside, alternative = "two.sided", exact = FALSE)
  
  # Calculate medians
  median_inside <- stats::median(scores_inside, na.rm = TRUE)
  median_outside <- stats::median(scores_outside, na.rm = TRUE)
  
  # Store results
  obj$stats$prioritization <- list(
    wilcoxon = list(
      statistic = unname(wt$statistic),
      p_value = wt$p.value,
      median_inside = median_inside,
      median_outside = median_outside,
      effect_direction = if (median_inside > median_outside) "higher_inside" else "higher_outside"
    ),
    summary = list(
      n_inside = n_inside,
      n_outside = n_outside,
      pct_inside = pct_inside
    ),
    region_col = region_col
  )
  
  return(obj)
}