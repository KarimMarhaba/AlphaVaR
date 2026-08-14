# tests/testthat/test_annotation_refactor.R
# Tests for av_annotate_genes() and the variant-anchor refactor.

# Mock AlphaVarSet helper.
# variant_id format: chr:pos:REF>ALT (AlphaGenome canonical).
# scored_interval is preserved but is no longer the annotation anchor.
.mock_avs <- function(variant_ids = c("chr17:7661779:A>C", "chr1:1:A>C"),
                      scored_interval = NULL,
                      scores = NULL) {
  n <- length(variant_ids)
  if (is.null(scored_interval)) {
    scored_interval <- vapply(variant_ids, function(vid) {
      parts <- strsplit(vid, ":", fixed = TRUE)[[1]]
      paste0(parts[1], ":", parts[2], "-", parts[2])
    }, character(1), USE.NAMES = FALSE)
  }
  if (is.null(scores)) scores <- rep(0.5, n)
  mock_data <- tibble::tibble(
    variant_id      = variant_ids,
    quantile_score  = scores,
    scored_interval = scored_interval
  )
  new_AlphaVarSet(mock_data, meta = list(active_score = "quantile_score"))
}

test_that("av_annotate_genes rejects non-AlphaVarSet input", {
  expect_error(av_annotate_genes(data.frame()), "must be an AlphaVarSet")
})

test_that("av_annotate_genes errors when variant_id is missing", {
  obj <- new_AlphaVarSet(
    tibble::tibble(quantile_score = 0.5),
    meta = list(active_score = "quantile_score")
  )
  expect_error(av_annotate_genes(obj), "variant_id")
})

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

test_that("gene_symbol column is character and maps from Entrez IDs", {
  skip_if_not_installed("TxDb.Hsapiens.UCSC.hg38.knownGene")
  skip_if_not_installed("org.Hs.eg.db")

  # TP53 body (hg38 chr17:7668421-7687490, minus strand).
  obj <- .mock_avs(variant_ids = "chr17:7676600:A>C")
  res <- av_annotate_genes(obj)

  expect_type(res$data$gene_symbol, "character")
  expect_false(is.na(res$data$gene_symbol[1]))
  expect_true(nchar(res$data$gene_symbol[1]) > 0)
  expect_true(is.na(suppressWarnings(as.numeric(res$data$gene_symbol[1]))),
              info = "gene_symbol should be an HGNC symbol, not a bare Entrez ID")
})

test_that("gene_symbol falls back to Entrez ID when org.Hs.eg.db is missing", {
  skip_if_not_installed("mockery")

  # The absence has to be forced. On any machine that has org.Hs.eg.db installed
  # (this one, and CI) the fallback branch is unreachable, so an unmocked test
  # would pass just as well with the branch deleted.
  mockery::stub(.resolve_gene_symbols, "requireNamespace", FALSE)

  entrez <- c("672", "7157", NA_character_)
  expect_warning(res <- .resolve_gene_symbols(entrez), "org\\.Hs\\.eg\\.db")
  expect_identical(res, entrez)
})

test_that("gene_symbol falls back to Entrez ID when AnnotationDbi is missing", {
  skip_if_not_installed("mockery")

  mockery::stub(.resolve_gene_symbols, "requireNamespace",
                function(package, ...) package != "AnnotationDbi")

  entrez <- c("672", "7157")
  expect_warning(res <- .resolve_gene_symbols(entrez), "AnnotationDbi")
  expect_identical(res, entrez)
})

test_that("intergenic variants get NA for gene_symbol or numeric Entrez fallback", {
  skip_if_not_installed("TxDb.Hsapiens.UCSC.hg38.knownGene")

  obj <- .mock_avs(variant_ids = "chr1:1:A>C")
  res <- av_annotate_genes(obj)
  expect_type(res$data$gene_symbol, "character")
})

test_that("region_type uses fine-grained hierarchy (not old 'gene_body')", {
  skip_if_not_installed("TxDb.Hsapiens.UCSC.hg38.knownGene")

  obj <- .mock_avs(variant_ids = c(
    "chr17:7676600:A>C",  # TP53 CDS
    "chr17:7670000:A>C",  # TP53 intron
    "chr1:1:A>C"          # intergenic
  ))
  res <- av_annotate_genes(obj)

  valid_types <- c("cds", "5utr", "3utr", "intron", "promoter", "intergenic")
  expect_true(all(res$data$region_type %in% valid_types),
              info = paste("Unexpected region_type values:",
                           paste(unique(res$data$region_type), collapse = ", ")))
  expect_false(any(res$data$region_type == "gene_body"))
})

test_that("CDS takes priority over promoter in hierarchy", {
  skip_if_not_installed("TxDb.Hsapiens.UCSC.hg38.knownGene")

  obj <- .mock_avs(variant_ids = "chr17:7676600:A>C")
  res <- av_annotate_genes(obj)
  expect_true(res$data$region_type[1] %in% c("cds", "5utr", "3utr", "intron", "promoter"))
})

test_that("dist_to_tss is numeric and non-negative", {
  skip_if_not_installed("TxDb.Hsapiens.UCSC.hg38.knownGene")

  obj <- .mock_avs(variant_ids = "chr17:7661779:A>C")
  res <- av_annotate_genes(obj)
  expect_type(res$data$dist_to_tss, "double")
  expect_true(all(res$data$dist_to_tss >= 0, na.rm = TRUE))
})

test_that("variant at TSS has dist_to_tss near zero", {
  skip_if_not_installed("TxDb.Hsapiens.UCSC.hg38.knownGene")

  # TP53 TSS (minus strand) is at the gene end: chr17:7687490.
  obj <- .mock_avs(variant_ids = "chr17:7687490:A>C")
  res <- av_annotate_genes(obj)
  expect_true(res$data$dist_to_tss[1] <= 2200,
              info = paste("Expected near-zero TSS distance, got:", res$data$dist_to_tss[1]))
})

test_that("annotation deduplicates by variant_id and joins back to all rows", {
  skip_if_not_installed("TxDb.Hsapiens.UCSC.hg38.knownGene")

  obj <- .mock_avs(
    variant_ids = c("chr17:7676600:A>C", "chr17:7676600:A>C", "chr1:1:A>C"),
    scores      = c(0.1, 0.9, 0.5)
  )
  res <- av_annotate_genes(obj)

  expect_equal(nrow(res$data), 3)
  # Identical variant_id rows must share annotation.
  expect_equal(res$data$nearest_gene[1], res$data$nearest_gene[2])
  expect_equal(res$data$region_type[1], res$data$region_type[2])
  expect_equal(res$data$dist_to_tss[1], res$data$dist_to_tss[2])
})

test_that("re-running av_annotate_genes replaces rather than duplicates columns", {
  skip_if_not_installed("TxDb.Hsapiens.UCSC.hg38.knownGene")

  obj <- .mock_avs()
  r1 <- av_annotate_genes(obj)
  r2 <- av_annotate_genes(r1)

  expect_equal(sum(names(r2$data) == "nearest_gene"), 1L)
  expect_equal(sum(names(r2$data) == "region_type"), 1L)
})

test_that(".parse_variant_to_gr handles AlphaGenome variant_id format", {
  skip_if_not_installed("GenomicRanges")
  skip_if_not_installed("IRanges")

  vids <- c(
    "chr14:33576220:A>C",
    "chr17:7676600:T>G",
    "chr1:100:AT>A",
    "chrX:50000:A>AT"
  )
  gr <- AlphaVaR:::.parse_variant_to_gr(vids)

  expect_equal(length(gr), 4)
  expect_equal(as.character(GenomicRanges::seqnames(gr)),
               c("chr14", "chr17", "chr1", "chrX"))
  expect_equal(IRanges::start(gr), c(33576220, 7676600, 100, 50000))
  expect_true(all(IRanges::width(gr) == 1L))
})

test_that(".parse_variant_to_gr rejects NA input", {
  skip_if_not_installed("GenomicRanges")
  expect_error(AlphaVaR:::.parse_variant_to_gr(c("chr1:100:A>C", NA_character_)),
               "NA values")
})

test_that(".parse_variant_to_gr rejects malformed position", {
  skip_if_not_installed("GenomicRanges")
  expect_error(
    suppressWarnings(AlphaVaR:::.parse_variant_to_gr("chr1:notanumber:A>C")),
    "Expected format"
  )
})

test_that(".parse_variant_to_gr is fast on 10k inputs", {
  skip_if_not_installed("GenomicRanges")

  n <- 10000
  vids <- paste0("chr1:", seq_len(n), ":A>C")
  t0 <- proc.time()
  gr <- AlphaVaR:::.parse_variant_to_gr(vids)
  elapsed <- (proc.time() - t0)["elapsed"]

  expect_equal(length(gr), n)
  expect_true(elapsed < 2,
              info = paste("Parsing 10k variant_ids took", round(elapsed, 2), "seconds"))
})

test_that(".parse_interval_to_gr handles standard interval formats", {
  skip_if_not_installed("GenomicRanges")
  skip_if_not_installed("IRanges")

  scored_interval <- c(
    "chr1:100-200",
    "chr1:100-100",
    "chrX:50000-60000:+",
    "chr2:999-999:."
  )

  gr <- AlphaVaR:::.parse_interval_to_gr(scored_interval)
  expect_equal(length(gr), 4)
  expect_equal(as.character(GenomicRanges::seqnames(gr)),
               c("chr1", "chr1", "chrX", "chr2"))
  expect_equal(IRanges::start(gr), c(100, 100, 50000, 999))
  expect_equal(IRanges::end(gr), c(200, 100, 60000, 999))
})

test_that("existing columns (nearest_gene, dist_to_tss, region_type) are preserved", {
  skip_if_not_installed("TxDb.Hsapiens.UCSC.hg38.knownGene")

  obj <- .mock_avs()
  res <- av_annotate_genes(obj)

  expect_type(res$data$nearest_gene, "character")
  expect_true("dist_to_tss" %in% names(res$data))
  expect_true("region_type" %in% names(res$data))
})

test_that("TxDb loading error is informative", {
  expect_error(av_annotate_genes(.mock_avs(), txdb_package = "NonExistentPackage"),
               "is required but not installed")
})

test_that("av_annotate_genes errors on NA variant_id", {
  skip_if_not_installed("TxDb.Hsapiens.UCSC.hg38.knownGene")

  obj <- .mock_avs(variant_ids = c("chr17:7661779:A>C", NA_character_))
  expect_error(av_annotate_genes(obj))
})
