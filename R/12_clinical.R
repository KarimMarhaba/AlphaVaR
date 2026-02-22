#' Annotate Variants with ClinVar Data (Clinical Prioritization Engine)
#'
#' Enriches the variant data with clinical significance information from a
#' ClinVar VCF file. Maps variants based on genomic coordinates, classifies
#' pathogenicity, identifies VUS, and flags high-interest discovery candidates
#' where the AlphaGenome score disagrees with ClinVar.
#'
#' @param obj An object of class \code{AlphaVarSet}.
#' @param vcf_file Character string. Path to a local ClinVar VCF file
#'   (.vcf, .vcf.gz, or bgzipped .vcf.gz with .tbi index).
#' @param genome Character string. The genome build (default \code{"hg38"}).
#'   Used for coordinate validation and VCF header cross-check.
#' @param threshold Numeric. Quantile score threshold for the
#'   \code{is_high_interest} discovery flag (default 0.95).
#'
#' @details
#' The function is **idempotent**: calling it on an already-annotated object
#' will remove previous clinical columns before re-annotating, preventing
#' column duplication.
#'
#' **Performance:** Uses tabix-indexed targeted queries when possible. If the
#' input is unindexed, a temporary bgzipped/indexed copy is created in
#' \code{tempdir()} — the user's source file is never modified.
#'
#' **Chromosome harmonization:** Automatically reconciles \code{chr} prefix
#' mismatches between object coordinates and VCF via
#' \code{GenomeInfoDb::seqlevelsStyle()}.
#'
#' **Clinical Logic (ACMG-aligned):**
#' \itemize{
#'   \item \code{is_pathogenic}: TRUE if CLNSIG contains
#'     \code{Pathogenic} or \code{Likely_pathogenic}, AND does NOT contain
#'     \code{Conflicting} or \code{Benign}.
#'   \item \code{is_vus}: TRUE if CLNSIG contains
#'     \code{Uncertain_significance}.
#'   \item \code{is_high_interest}: TRUE if \code{score > threshold} AND
#'     variant is NOT classified as pathogenic (discovery candidates where
#'     AlphaGenome predicts high impact but ClinVar disagrees or has no entry).
#' }
#'
#' **Dual Storage:**
#' \itemize{
#'   \item Collapsed (one row per variant) results go into \code{obj$data}.
#'   \item The full, uncollapsed overlap table is stored in
#'     \code{obj$stats$clinical_full} for downstream enrichment analyses.
#' }
#'
#' @return A modified \code{AlphaVarSet} object with clinical annotations.
#'
#' @export
#' @examples
#' \dontrun{
#' obj <- av_annotate_clinvar(obj, vcf_file = "clinvar.vcf.gz")
#' table(obj$data$is_pathogenic)
#' table(obj$data$is_high_interest)
#' # Full overlap details:
#' head(obj$stats$clinical_full)
#' }
av_annotate_clinvar <- function(obj, vcf_file, genome = "hg38",
                                 threshold = 0.95) {

  # =========================================================================
  # 0. Validation & Package Checks
  # =========================================================================
  if (!inherits(obj, "AlphaVarSet")) {
    stop("Input must be an AlphaVarSet object.", call. = FALSE)
  }
  if (!file.exists(vcf_file)) {
    stop("ClinVar VCF file not found at: ", vcf_file, call. = FALSE)
  }
  if (!requireNamespace("VariantAnnotation", quietly = TRUE)) {
    stop(
      "Package 'VariantAnnotation' is required. ",
      "Install via BiocManager::install('VariantAnnotation').",
      call. = FALSE
    )
  }
  if (!requireNamespace("Rsamtools", quietly = TRUE)) {
    stop(
      "Package 'Rsamtools' is required. ",
      "Install via BiocManager::install('Rsamtools').",
      call. = FALSE
    )
  }
  if (!"coords" %in% colnames(obj$data)) {
    stop("Column 'coords' missing in obj$data.", call. = FALSE)
  }

  message(">>> Clinical Engine: Annotating variants with ClinVar data...")

  # =========================================================================
  # 1. Idempotency – Remove existing clinical columns (Clean Slate)
  # =========================================================================
  clinical_cols <- c("clinvar_id", "clinical_significance", "clinvar_trait",
                     "is_pathogenic", "is_vus", "is_high_interest")
  existing <- intersect(clinical_cols, colnames(obj$data))
  if (length(existing) > 0L) {
    message("    -> Removing ", length(existing),
            " existing clinical columns (idempotent re-run).")
    obj$data <- obj$data[, !colnames(obj$data) %in% existing, drop = FALSE]
  }

  # =========================================================================
  # 2. Parse Object Coordinates to GRanges
  # =========================================================================
  coords_df <- obj$data |>
    dplyr::select("variant_id", "coords") |>
    tidyr::separate(.data$coords, into = c("chr", "range_part"),
                    sep = ":", remove = FALSE) |>
    tidyr::separate(.data$range_part, into = c("start", "end"),
                    sep = "-", fill = "right") |>
    dplyr::mutate(
      end = ifelse(is.na(.data$end), .data$start, .data$end),
      start = as.integer(.data$start),
      end   = as.integer(.data$end)
    )

  gr_query <- GenomicRanges::makeGRangesFromDataFrame(
    coords_df,
    keep.extra.columns = TRUE,
    seqnames.field = "chr",
    start.field = "start",
    end.field = "end"
  )

  # =========================================================================
  # 3. Non-Destructive Tabix Engine
  # =========================================================================
  read_vcf <- .av_prepare_vcf(vcf_file, gr_query, genome)

  # =========================================================================

  # 4. Soft Genome Check (VCF header vs parameter)
  # =========================================================================
  .av_soft_genome_check(read_vcf, genome)

  # =========================================================================
  # 5. Chromosome Prefix Harmonization & Targeted Query
  # =========================================================================
  # Harmonize seqlevels style (chr1 vs 1)
  tryCatch({
    vcf_style <- GenomeInfoDb::seqlevelsStyle(read_vcf)
    query_style <- GenomeInfoDb::seqlevelsStyle(gr_query)
    if (!identical(vcf_style[1], query_style[1])) {
      message("    -> Harmonizing chromosome naming: query='",
              query_style[1], "' -> vcf='", vcf_style[1], "'")
      GenomeInfoDb::seqlevelsStyle(gr_query) <- vcf_style[1]
    }
  }, error = function(e) {
    warning("Could not harmonize chromosome styles: ", conditionMessage(e),
            call. = FALSE)
  })

  # Subset to overlapping variants
  vcf_hits <- tryCatch(
    IRanges::subsetByOverlaps(read_vcf, gr_query),
    error = function(e) {
      # If overlap fails (e.g., no shared seqlevels), return empty
      warning("subsetByOverlaps failed: ", conditionMessage(e), call. = FALSE)
      read_vcf[0]
    }
  )

  # =========================================================================
  # 6. Early Return if No Overlaps
  # =========================================================================
  if (length(vcf_hits) == 0L) {
    message("    ! No ClinVar overlaps found.")
    obj$data <- obj$data |>
      dplyr::mutate(
        clinvar_id              = NA_character_,
        clinical_significance   = NA_character_,
        clinvar_trait            = NA_character_,
        is_pathogenic           = FALSE,
        is_vus                  = FALSE,
        is_high_interest        = FALSE
      )
    obj$stats$clinical_full <- tibble::tibble(
      variant_id = character(0),
      clinvar_id = character(0),
      clinical_significance = character(0),
      clinvar_trait = character(0)
    )
    return(obj)
  }

  # =========================================================================
  # 7. Extract Clinical Data from VCF
  # =========================================================================
  info_data  <- VariantAnnotation::info(vcf_hits)
  gr_clinvar <- GenomicRanges::granges(vcf_hits)

  # Flatten CLNSIG (may be CharacterList)
  clnsig_vec <- .av_flatten_info_field(info_data$CLNSIG)

  # Flatten CLNDN (disease name)
  clndn_vec <- .av_flatten_info_field(info_data$CLNDN)

  GenomicRanges::mcols(gr_clinvar)$clinvar_sig   <- clnsig_vec
  GenomicRanges::mcols(gr_clinvar)$clinvar_trait  <- clndn_vec
  GenomicRanges::mcols(gr_clinvar)$clinvar_id     <- names(vcf_hits)

  # =========================================================================
  # 8. Overlap, Full Table & Collapsed Merge
  # =========================================================================
  hits <- GenomicRanges::findOverlaps(gr_query, gr_clinvar)

  # Full (uncollapsed) overlap table -> obj$stats$clinical_full
  matches_full <- tibble::tibble(
    variant_id            = gr_query$variant_id[S4Vectors::queryHits(hits)],
    clinvar_id            = gr_clinvar$clinvar_id[S4Vectors::subjectHits(hits)],
    clinical_significance = gr_clinvar$clinvar_sig[S4Vectors::subjectHits(hits)],
    clinvar_trait          = gr_clinvar$clinvar_trait[S4Vectors::subjectHits(hits)]
  )
  obj$stats$clinical_full <- matches_full

  # Collapsed (one row per variant) for obj$data
  matches_agg <- matches_full |>
    dplyr::group_by(.data$variant_id) |>
    dplyr::summarise(
      clinvar_id = paste(unique(.data$clinvar_id), collapse = ";"),
      clinical_significance = paste(unique(.data$clinical_significance),
                                    collapse = ";"),
      clinvar_trait = paste(unique(.data$clinvar_trait), collapse = ";"),
      .groups = "drop"
    )

  # =========================================================================
  # 9. Clinical Classification & Discovery Flag
  # =========================================================================
  new_data <- obj$data |>
    dplyr::left_join(matches_agg, by = "variant_id") |>
    dplyr::mutate(
      # --- Pathogenic: (Pathogenic | Likely_pathogenic) AND NOT Conflicting/Benign
      is_pathogenic = stringr::str_detect(
        .data$clinical_significance,
        "(?i)Pathogenic|Likely_pathogenic"
      ) & !stringr::str_detect(
        .data$clinical_significance,
        "(?i)Conflicting|Benign"
      ),
      is_pathogenic = tidyr::replace_na(.data$is_pathogenic, FALSE),

      # --- VUS
      is_vus = stringr::str_detect(
        .data$clinical_significance,
        "(?i)Uncertain_significance"
      ),
      is_vus = tidyr::replace_na(.data$is_vus, FALSE),

      # --- Discovery Flag: high score AND NOT already pathogenic
      is_high_interest = (.data$score > threshold) & (!.data$is_pathogenic),
      is_high_interest = tidyr::replace_na(.data$is_high_interest, FALSE)
    )

  obj$data <- new_data

  # =========================================================================
  # 10. Summary Messages
  # =========================================================================
  n_hits     <- nrow(matches_agg)
  n_path     <- sum(new_data$is_pathogenic)
  n_vus      <- sum(new_data$is_vus)
  n_interest <- sum(new_data$is_high_interest)

  message("    -> Annotation complete. ", n_hits, " ClinVar hits.")
  message("    -> ", n_path, " Pathogenic | ", n_vus, " VUS | ",
          n_interest, " High-Interest discoveries.")

  return(obj)
}


# ===========================================================================
# Internal Helpers (not exported)
# ===========================================================================

#' Prepare VCF for reading (Non-destructive Tabix Engine)
#'
#' Handles three cases:
#' 1. .vcf.gz + .tbi -> direct TabixFile read
#' 2. .vcf.gz without .tbi -> index to tempdir
#' 3. raw .vcf -> bgzip to tempdir, then index
#'
#' @param vcf_file Path to VCF file
#' @param gr_query GRanges query for targeted reading
#' @param genome Genome build string
#' @return A VCF object from VariantAnnotation::readVcf
#' @noRd
.av_prepare_vcf <- function(vcf_file, gr_query, genome) {

  param <- VariantAnnotation::ScanVcfParam(
    info  = c("CLNSIG", "CLNDN"),
    fixed = "ALT",
    which = gr_query
  )

  is_gz  <- grepl("\\.gz$", vcf_file)
  tbi_file <- paste0(vcf_file, ".tbi")
  has_tbi  <- file.exists(tbi_file)

  # Helper: safe readVcf that returns empty VCF when query seqnames

  # are absent from the tabix index (e.g., chr99 not in ClinVar)
  .safe_readVcf <- function(tfile, genome, param) {
    tryCatch(
      VariantAnnotation::readVcf(tfile, genome = genome, param = param),
      error = function(e) {
        if (grepl("not present in tabix", conditionMessage(e), fixed = TRUE)) {
          message("    -> Query region not found in VCF index. Returning empty.")
          # Read with no 'which' filter to get an empty VCF with correct structure
          param_empty <- VariantAnnotation::ScanVcfParam(
            info  = c("CLNSIG", "CLNDN"),
            fixed = "ALT"
          )
          full <- VariantAnnotation::readVcf(tfile, genome = genome,
                                              param = param_empty)
          return(full[0])
        }
        stop(e)
      }
    )
  }

  if (is_gz && has_tbi) {
    # Case 1: Ready to go
    message("    -> Tabix index found. Performing targeted query (fast).")
    tfile <- Rsamtools::TabixFile(vcf_file)
    vcf <- .safe_readVcf(tfile, genome, param)

  } else if (is_gz && !has_tbi) {
    # Case 2: bgzipped but no index -> create temp index
    message("    -> bgzipped file without index. Creating temporary index...")
    tmp_gz <- file.path(tempdir(), basename(vcf_file))
    file.copy(vcf_file, tmp_gz, overwrite = TRUE)
    Rsamtools::indexTabix(tmp_gz, format = "vcf")
    tfile <- Rsamtools::TabixFile(tmp_gz)
    vcf <- .safe_readVcf(tfile, genome, param)

  } else {
    # Case 3: raw .vcf -> bgzip + index in tempdir
    message("    -> Uncompressed VCF. Creating temporary bgzipped copy...")
    tmp_gz <- Rsamtools::bgzip(
      vcf_file,
      dest = file.path(tempdir(), paste0(basename(vcf_file), ".gz")),
      overwrite = TRUE
    )
    Rsamtools::indexTabix(tmp_gz, format = "vcf")
    tfile <- Rsamtools::TabixFile(tmp_gz)
    vcf <- .safe_readVcf(tfile, genome, param)
  }

  return(vcf)
}


#' Soft Genome Check
#'
#' Compares VCF header genome info with the user-provided genome parameter.
#' Issues a warning (not error) if mismatch or ambiguous.
#'
#' @param vcf A VCF object
#' @param genome Expected genome build string
#' @noRd
.av_soft_genome_check <- function(vcf, genome) {
  tryCatch({
    vcf_genome <- unique(GenomeInfoDb::genome(vcf))
    vcf_genome <- vcf_genome[!is.na(vcf_genome) & nzchar(vcf_genome)]
    if (length(vcf_genome) > 0L) {
      # Normalize common names
      normalize <- function(g) {
        g <- tolower(g)
        g <- gsub("grch38", "hg38", g)
        g <- gsub("grch37", "hg19", g)
        g
      }
      vcf_norm <- normalize(vcf_genome[1])
      param_norm <- normalize(genome)
      if (vcf_norm != param_norm) {
        warning(
          "Genome mismatch: VCF reports '", vcf_genome[1],
          "' but genome parameter is '", genome,
          "'. Coordinate errors are possible.",
          call. = FALSE
        )
      } else {
        message("    -> Genome check passed: ", genome)
      }
    } else {
      message("    -> VCF header has no genome info. Trusting parameter: ",
              genome)
    }
  }, error = function(e) {
    message("    -> Could not verify genome from VCF header. Proceeding with: ",
            genome)
  })
}


#' Flatten a VCF INFO field (CharacterList or list -> character vector)
#'
#' @param x A CharacterList, list, or character vector from VCF INFO
#' @return Character vector with unique values collapsed by "|"
#' @noRd
.av_flatten_info_field <- function(x) {
  if (inherits(x, "CharacterList") || is.list(x)) {
    vapply(x, function(el) paste(unique(el), collapse = "|"), character(1))
  } else {
    as.character(x)
  }
}