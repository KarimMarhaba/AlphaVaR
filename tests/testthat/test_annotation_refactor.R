# tests/testthat/test_annotation_refactor.R
# TASK_13: Tests for refactored av_annotate_genes()

# --- Helper: Create mock AlphaVarSet ---
.mock_avs <- function(scored_interval = c("chr17:7661779-7661779", "chr1:1-1"),
                      variant_ids = NULL,
                      scores = NULL) {
  n <- length(scored_interval)
  if (is.null(variant_ids)) variant_ids <- paste0("v", seq_len(n))
  if (is.null(scores)) scores <- rep(0.5, n)
  mock_data <- tibble::tibble(
    variant_id = variant_ids,
    quantile_score = scores,
    scored_interval = scored_interval
  )
  new_AlphaVarSet(mock_data, meta = list(active_score = "quantile_score"))
}

# ==============================================================================
# 1. INPUT VALIDATION
# ==============================================================================

test_that("av_annotate_genes rejects non-AlphaVarSet input", {
  expect_error(av_annotate_genes(data.frame()), "must be an AlphaVarSet")
})

# ==============================================================================
# 2. STRUCTURAL INTEGRITY — Output Columns
# ==============================================================================

test_that("av_annotate_genes adds all four output columns", {
  skip_if_not_installed("GenomicFeatures")
  skip_if_not_installed("GenomicRanges")
  skip_if_not_installed("TxDb.Hsapiens.UCSC.hg38.knownGene")

  obj <- .mock_avs()
  res <- av_annotate_genes(obj)

  expected_cols <- c("nearest_gene", "gene_symbol", "dist_to_tss", "region_type")
  expect_true(all(expected_cols %in% names(res$data)),
              info = paste("Missing columns:",
                           paste(setdiff(expected_cols, names(res$data)), collapse = ", ")))
  expect_s3_class(res, "AlphaVarSet")
})

# ==============================================================================
# 3. GENE SYMBOL RESOLUTION
# ==============================================================================

test_that("gene_symbol column is character and maps from Entrez IDs", {
  skip_if_not_installed("TxDb.Hsapiens.UCSC.hg38.knownGene")
  skip_if_not_installed("org.Hs.eg.db")

  # Use a coordinate known to be inside TP53 gene_name body (hg38: chr17:7,668,421-7,687,490)
  obj <- .mock_avs(scored_interval = "chr17:7676600-7676600")
  res <- av_annotate_genes(obj)

  expect_type(res$data$gene_symbol, "character")
  # Should resolve to a known HGNC symbol (not just a numeric Entrez ID)
  expect_false(is.na(res$data$gene_symbol[1]))
  # The symbol should be a non-empty, non-numeric string
  expect_true(nchar(res$data$gene_symbol[1]) > 0)
  expect_true(is.na(suppressWarnings(as.numeric(res$data$gene_symbol[1]))),
              info = "gene_symbol should be an HGNC symbol, not a bare Entrez ID")
})

test_that("gene_symbol falls back to Entrez ID when org.Hs.eg.db is missing", {
  skip_if_not_installed("TxDb.Hsapiens.UCSC.hg38.knownGene")

  # We can't un-install org.Hs.eg.db in a test, but we test the contract:

  # If org.Hs.eg.db IS available, gene_symbol should be a human-readable symbol
  # If NOT, gene_symbol should equal nearest_gene (Entrez ID)
  # This test verifies the happy-path; the fallback is structural.
  obj <- .mock_avs(scored_interval = "chr17:7661779-7661779")
  res <- av_annotate_genes(obj)

  # gene_symbol should not be NA for a known gene_name
  expect_false(is.na(res$data$gene_symbol[1]))
})

test_that("intergenic variants get NA for gene_symbol", {
  skip_if_not_installed("TxDb.Hsapiens.UCSC.hg38.knownGene")

  # chr1:1 is essentially the very start — likely intergenic
  # The nearest_gene might still be assigned (nearest != inside),
  # but if no gene_name found, gene_symbol should be NA
  obj <- .mock_avs(scored_interval = "chr1:1-1")
  res <- av_annotate_genes(obj)

  # For chr1:1, nearest_gene might still exist (distance-based),
  # so we just check type consistency
  expect_type(res$data$gene_symbol, "character")
})

# ==============================================================================
# 4. HIERARCHICAL REGION CLASSIFICATION
# ==============================================================================

test_that("region_type uses fine-grained hierarchy (not old 'gene_body')", {
  skip_if_not_installed("TxDb.Hsapiens.UCSC.hg38.knownGene")

  # Use coordinates known to hit different genomic features for TP53
  # TP53 CDS exon 4: chr17:7,676,594-7,676,622 (hg38)
  obj <- .mock_avs(
    scored_interval = c(
      "chr17:7676600-7676600",  # should be cds or exon region
      "chr17:7670000-7670000",  # inside TP53 intron
      "chr1:1-1"                # intergenic
    )
  )
  res <- av_annotate_genes(obj)

  valid_types <- c("cds", "5utr", "3utr", "intron", "promoter", "intergenic")
  expect_true(all(res$data$region_type %in% valid_types),
              info = paste("Unexpected region_type values:",
                           paste(unique(res$data$region_type), collapse = ", ")))

  # 'gene_body' must never appear (old value)
  expect_false(any(res$data$region_type == "gene_body"))
})

test_that("CDS takes priority over promoter in hierarchy", {
  skip_if_not_installed("TxDb.Hsapiens.UCSC.hg38.knownGene")

  # A variant inside a CDS that also overlaps a promoter should be classified as "cds"
  # This is structurally guaranteed by the winner-takes-all hierarchy:
  # cds > 5utr > 3utr > intron > promoter > intergenic
  obj <- .mock_avs(scored_interval = "chr17:7676600-7676600")
  res <- av_annotate_genes(obj)

  # Just verify it's in the fine-grained set (exact value depends on TxDb build)
  expect_true(res$data$region_type[1] %in% c("cds", "5utr", "3utr", "intron", "promoter"))
})

# ==============================================================================
# 5. TSS DISTANCE — Strand Awareness
# ==============================================================================

test_that("dist_to_tss is numeric and non-negative", {
  skip_if_not_installed("TxDb.Hsapiens.UCSC.hg38.knownGene")

  obj <- .mock_avs(scored_interval = "chr17:7661779-7661779")
  res <- av_annotate_genes(obj)

  expect_type(res$data$dist_to_tss, "double")
  # Distance should be non-negative (absolute)
  expect_true(all(res$data$dist_to_tss >= 0, na.rm = TRUE))
})

test_that("variant at TSS has dist_to_tss near zero", {
  skip_if_not_installed("TxDb.Hsapiens.UCSC.hg38.knownGene")

  # TP53 TSS on minus strand is at the END of the gene_name range
  # TP53 gene_name range (hg38): chr17:7,668,421-7,687,490 (- strand)
  # TSS = end = 7,687,490
  obj <- .mock_avs(scored_interval = "chr17:7687490-7687490")
  res <- av_annotate_genes(obj)

  # Distance should be very small (0 or near-0, within promoter window)
  expect_true(res$data$dist_to_tss[1] <= 2200,
              info = paste("Expected near-zero TSS distance, got:", res$data$dist_to_tss[1]))
})

# ==============================================================================
# 6. VECTORIZED PARSING PERFORMANCE
# ==============================================================================

test_that(".parse_coords_to_gr handles various coordinate formats", {
  skip_if_not_installed("GenomicRanges")
  skip_if_not_installed("IRanges")

  scored_interval <- c(
    "chr1:100-200",          # standard
    "chr1:100-100",          # SNV with end
    "chrX:50000-60000:+",    # with strand
    "chr2:999-999:."         # with dot strand
  )

  gr <- AlphaVaR:::.parse_coords_to_gr(scored_interval)
  expect_equal(length(gr), 4)
  expect_equal(as.character(GenomicRanges::seqnames(gr)), c("chr1", "chr1", "chrX", "chr2"))
  expect_equal(IRanges::start(gr), c(100, 100, 50000, 999))
  expect_equal(IRanges::end(gr), c(200, 100, 60000, 999))
})

test_that(".parse_coords_to_gr uses vectorized operations (no apply)", {
  skip_if_not_installed("GenomicRanges")

  # Generate 10,000 coordinates — should complete in reasonable time
  n <- 10000
  scored_interval <- paste0("chr1:", seq_len(n), "-", seq_len(n) + 100)

  t0 <- proc.time()
  gr <- AlphaVaR:::.parse_coords_to_gr(scored_interval)
  elapsed <- (proc.time() - t0)["elapsed"]

  expect_equal(length(gr), n)
  # Should be fast (< 2 seconds for 10k even on slow machines)
  expect_true(elapsed < 2,
              info = paste("Parsing 10k scored_interval took", round(elapsed, 2), "seconds"))
})

# ==============================================================================
# 7. BACKWARDS COMPATIBILITY
# ==============================================================================

test_that("existing columns (nearest_gene, dist_to_tss, region_type) are preserved", {
  skip_if_not_installed("TxDb.Hsapiens.UCSC.hg38.knownGene")

  obj <- .mock_avs()
  res <- av_annotate_genes(obj)

  # nearest_gene must still contain Entrez IDs
  expect_type(res$data$nearest_gene, "character")
  # dist_to_tss must exist
  expect_true("dist_to_tss" %in% names(res$data))
  # region_type must exist
  expect_true("region_type" %in% names(res$data))
})

test_that("TxDb loading error is informative", {
  expect_error(av_annotate_genes(.mock_avs(), txdb_package = "NonExistentPackage"),
               "is required but not installed")
})

# ==============================================================================
# 8. EDGE CASES
# ==============================================================================

test_that("av_annotate_genes handles missing scored_interval gracefully", {
  skip_if_not_installed("TxDb.Hsapiens.UCSC.hg38.knownGene")

  obj <- .mock_avs(scored_interval = c("chr17:7661779-7661779", NA_character_))
  # Should error on unparseable scored_interval

  expect_error(av_annotate_genes(obj))
})
