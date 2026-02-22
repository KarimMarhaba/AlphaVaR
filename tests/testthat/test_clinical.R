# ===========================================================================
# Tests for R/12_clinical.R – av_annotate_clinvar()
# TASK_23: Clinical Engine Refactor
# ===========================================================================

# ---------------------------------------------------------------------------
# Helper: create a minimal AlphaVarSet for testing
# ---------------------------------------------------------------------------
.make_clinical_obj <- function(coords = c("chr1:100-100", "chr1:200-200",
                                           "chr1:300-300", "chr1:400-400",
                                           "chr1:500-500"),
                                scores = c(0.99, 0.10, 0.80, 0.60, 0.30),
                                variant_ids = paste0("v", seq_along(coords))) {

  d <- tibble::tibble(
    variant_id = variant_ids,
    score      = scores,
    modality   = "ATAC",
    coords     = coords
  )
  structure(list(data = d, stats = list(), meta = list(active_score = "score")),
            class = "AlphaVarSet")
}

# ---------------------------------------------------------------------------
# 1. Input Validation
# ---------------------------------------------------------------------------
test_that("av_annotate_clinvar rejects non-AlphaVarSet input", {
  expect_error(av_annotate_clinvar(list(), vcf_file = "fake.vcf"),
               "AlphaVarSet")
})

test_that("av_annotate_clinvar errors when VCF file is missing", {
  obj <- .make_clinical_obj()
  expect_error(av_annotate_clinvar(obj, vcf_file = "nonexistent.vcf"),
               "not found")
})

test_that("av_annotate_clinvar errors when coords column is missing", {
  d <- tibble::tibble(variant_id = "v1", score = 0.5, modality = "ATAC")
  obj <- structure(list(data = d, stats = list(), meta = list()),
                   class = "AlphaVarSet")
  tmp <- tempfile(fileext = ".vcf")
  writeLines("##fileformat=VCFv4.2", tmp)
  on.exit(unlink(tmp))
  expect_error(av_annotate_clinvar(obj, vcf_file = tmp), "coords")
})

# ---------------------------------------------------------------------------
# 2. Idempotency – running twice must not duplicate columns
# ---------------------------------------------------------------------------
test_that("av_annotate_clinvar is idempotent (no column duplication)", {
  skip_if_not_installed("VariantAnnotation")
  skip_if_not_installed("Rsamtools")

  obj <- .make_clinical_obj()
  vcf_file <- system.file("extdata", "mock_clinvar.vcf", package = "AlphaVaR")
  skip_if(vcf_file == "", message = "mock_clinvar.vcf not found in inst/extdata")

  res1 <- av_annotate_clinvar(obj, vcf_file = vcf_file)
  res2 <- av_annotate_clinvar(res1, vcf_file = vcf_file)

  # Column names must be identical (no .x/.y suffixes from double join)
  expect_identical(sort(colnames(res1$data)), sort(colnames(res2$data)))

  # Values must be identical
  expect_equal(res1$data$is_pathogenic, res2$data$is_pathogenic)
  expect_equal(res1$data$is_vus, res2$data$is_vus)
  expect_equal(res1$data$is_high_interest, res2$data$is_high_interest)
})

# ---------------------------------------------------------------------------
# 3. Clinical classification logic
# ---------------------------------------------------------------------------
test_that("Pathogenic variants are correctly flagged", {
  skip_if_not_installed("VariantAnnotation")
  skip_if_not_installed("Rsamtools")

  # v1 at chr1:100 -> hits rsPath1 (Pathogenic)
  obj <- .make_clinical_obj()
  vcf_file <- system.file("extdata", "mock_clinvar.vcf", package = "AlphaVaR")
  skip_if(vcf_file == "", message = "mock_clinvar.vcf not found")

  res <- av_annotate_clinvar(obj, vcf_file = vcf_file)

  v1 <- dplyr::filter(res$data, variant_id == "v1")
  expect_true(v1$is_pathogenic)
  expect_false(v1$is_vus)
})

test_that("Benign variants are not flagged as pathogenic", {
  skip_if_not_installed("VariantAnnotation")
  skip_if_not_installed("Rsamtools")

  obj <- .make_clinical_obj()
  vcf_file <- system.file("extdata", "mock_clinvar.vcf", package = "AlphaVaR")
  skip_if(vcf_file == "", message = "mock_clinvar.vcf not found")

  res <- av_annotate_clinvar(obj, vcf_file = vcf_file)

  v2 <- dplyr::filter(res$data, variant_id == "v2")
  expect_false(v2$is_pathogenic)
  expect_false(v2$is_vus)
})

test_that("VUS variants get is_vus = TRUE", {
  skip_if_not_installed("VariantAnnotation")
  skip_if_not_installed("Rsamtools")

  obj <- .make_clinical_obj()
  vcf_file <- system.file("extdata", "mock_clinvar.vcf", package = "AlphaVaR")
  skip_if(vcf_file == "", message = "mock_clinvar.vcf not found")

  res <- av_annotate_clinvar(obj, vcf_file = vcf_file)

  v3 <- dplyr::filter(res$data, variant_id == "v3")
  expect_true(v3$is_vus)
  expect_false(v3$is_pathogenic)
})

test_that("Conflicting variants are not flagged as pathogenic", {
  skip_if_not_installed("VariantAnnotation")
  skip_if_not_installed("Rsamtools")

  obj <- .make_clinical_obj()
  vcf_file <- system.file("extdata", "mock_clinvar.vcf", package = "AlphaVaR")
  skip_if(vcf_file == "", message = "mock_clinvar.vcf not found")

  res <- av_annotate_clinvar(obj, vcf_file = vcf_file)

  v4 <- dplyr::filter(res$data, variant_id == "v4")
  expect_false(v4$is_pathogenic)
  expect_false(v4$is_vus)
})

# ---------------------------------------------------------------------------
# 4. Discovery flag (is_high_interest)
# ---------------------------------------------------------------------------
test_that("is_high_interest flags high-score non-pathogenic variants", {
  skip_if_not_installed("VariantAnnotation")
  skip_if_not_installed("Rsamtools")

  # v_path: chr1:100 -> Pathogenic, score=0.99 -> NOT high_interest
  # v_benign_high: chr1:200 -> Benign, score=0.97 -> IS high_interest
  # v_low: chr1:500 -> no ClinVar, score=0.30 -> NOT high_interest
  obj <- .make_clinical_obj(
    coords = c("chr1:100-100", "chr1:200-200", "chr1:500-500"),
    scores = c(0.99, 0.97, 0.30),
    variant_ids = c("v_path", "v_benign_high", "v_low")
  )
  vcf_file <- system.file("extdata", "mock_clinvar.vcf", package = "AlphaVaR")
  skip_if(vcf_file == "", message = "mock_clinvar.vcf not found")

  res <- av_annotate_clinvar(obj, vcf_file = vcf_file, threshold = 0.95)

  # v_path: Pathogenic + high score -> NOT high_interest (already classified)
  vp <- dplyr::filter(res$data, variant_id == "v_path")
  expect_false(vp$is_high_interest)

  # v_benign_high: Benign + score 0.97 -> IS high_interest (model disagrees)
  vbh <- dplyr::filter(res$data, variant_id == "v_benign_high")
  expect_true(vbh$is_high_interest)

  # v_low: no ClinVar + low score -> NOT high_interest
  vl <- dplyr::filter(res$data, variant_id == "v_low")
  expect_false(vl$is_high_interest)
})

test_that("threshold parameter controls is_high_interest sensitivity", {
  skip_if_not_installed("VariantAnnotation")
  skip_if_not_installed("Rsamtools")

  obj <- .make_clinical_obj(
    coords = c("chr1:200-200"),
    scores = c(0.85),
    variant_ids = c("v_mid")
  )
  vcf_file <- system.file("extdata", "mock_clinvar.vcf", package = "AlphaVaR")
  skip_if(vcf_file == "", message = "mock_clinvar.vcf not found")

  # threshold = 0.95 -> 0.85 not flagged
  res_strict <- av_annotate_clinvar(obj, vcf_file = vcf_file, threshold = 0.95)
  expect_false(dplyr::filter(res_strict$data, variant_id == "v_mid")$is_high_interest)

  # threshold = 0.80 -> 0.85 IS flagged (Benign + score > 0.80)
  res_lax <- av_annotate_clinvar(obj, vcf_file = vcf_file, threshold = 0.80)
  expect_true(dplyr::filter(res_lax$data, variant_id == "v_mid")$is_high_interest)
})

# ---------------------------------------------------------------------------
# 5. Dual storage: obj$stats$clinical_full
# ---------------------------------------------------------------------------
test_that("Full overlap data is stored in obj$stats$clinical_full", {
  skip_if_not_installed("VariantAnnotation")
  skip_if_not_installed("Rsamtools")

  obj <- .make_clinical_obj()
  vcf_file <- system.file("extdata", "mock_clinvar.vcf", package = "AlphaVaR")
  skip_if(vcf_file == "", message = "mock_clinvar.vcf not found")

  res <- av_annotate_clinvar(obj, vcf_file = vcf_file)

  expect_true("clinical_full" %in% names(res$stats))
  expect_s3_class(res$stats$clinical_full, "tbl_df")
  expect_true(all(c("variant_id", "clinvar_id", "clinical_significance",
                     "clinvar_trait") %in% colnames(res$stats$clinical_full)))
  # Full table should have one row per overlap (not collapsed)
  expect_gte(nrow(res$stats$clinical_full), 1L)
})

# ---------------------------------------------------------------------------
# 6. No-overlap early return
# ---------------------------------------------------------------------------
test_that("No ClinVar overlaps returns defaults gracefully", {
  skip_if_not_installed("VariantAnnotation")
  skip_if_not_installed("Rsamtools")

  # Coordinates that won't match anything in mock VCF
  obj <- .make_clinical_obj(
    coords = c("chr99:9999999-9999999"),
    scores = c(0.5),
    variant_ids = c("v_miss")
  )
  vcf_file <- system.file("extdata", "mock_clinvar.vcf", package = "AlphaVaR")
  skip_if(vcf_file == "", message = "mock_clinvar.vcf not found")

  res <- av_annotate_clinvar(obj, vcf_file = vcf_file)

  expect_false(res$data$is_pathogenic[1])
  expect_false(res$data$is_vus[1])
  expect_false(res$data$is_high_interest[1])
  expect_true(is.na(res$data$clinvar_id[1]))
})

# ---------------------------------------------------------------------------
# 7. Output structure integrity
# ---------------------------------------------------------------------------
test_that("Output has correct column set", {
  skip_if_not_installed("VariantAnnotation")
  skip_if_not_installed("Rsamtools")

  obj <- .make_clinical_obj()
  vcf_file <- system.file("extdata", "mock_clinvar.vcf", package = "AlphaVaR")
  skip_if(vcf_file == "", message = "mock_clinvar.vcf not found")

  res <- av_annotate_clinvar(obj, vcf_file = vcf_file)

  expected_clinical_cols <- c("clinvar_id", "clinical_significance",
                               "clinvar_trait", "is_pathogenic",
                               "is_vus", "is_high_interest")
  expect_true(all(expected_clinical_cols %in% colnames(res$data)))

  # Boolean columns must be logical
  expect_type(res$data$is_pathogenic, "logical")
  expect_type(res$data$is_vus, "logical")
  expect_type(res$data$is_high_interest, "logical")
})