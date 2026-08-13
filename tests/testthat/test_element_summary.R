# Tests for av_element_summary().
#
# Scores are hand-set so every expectation is computable on paper; every
# category value is drawn from the shipped example file, so the fixture is
# structurally indistinguishable from real AlphaGenome output.

#' 20 tracks over 2 real modalities, 2 real alleles and 4 real genes.
#'
#' The two alleles alternate in pairs, so every gene block and every modality
#' contains both of them (n_variants = 2 per group).
.element_mock_obj <- function(with_raw_score = TRUE) {
  variants <- av_real("variant_id")

  dat <- dplyr::tibble(
    variant_id = rep_len(rep(variants, each = 2L), 20L),
    quantile_score = c(
      0.95, 0.88, 0.72, 0.60, 0.55,
      0.45, 0.40, 0.35, 0.30, 0.25,
      0.15, 0.12, 0.10, 0.08, 0.05,
      0.90, 0.10, 0.50, 0.20, 0.70
    ),
    output_type = rep(c("ATAC", "CHIP_HISTONE"), 10),
    biosample_name = rep(c("K562", "liver"), each = 10),
    gene_name = rep(c("BCL11A", "PAPOLG", "REL", "MIR4432HG"), each = 5),
    scored_interval = "chr2:59966621-61015197:."
  )
  if (with_raw_score) dat$raw_score <- dat$quantile_score * 2 - 1
  AlphaVarSet(dat)
}

descriptive_cols <- c("max_abs_score", "mean_score", "median_score", "n_tracks",
                      "n_variants", "n_tissues", "n_sig_tracks", "direction_sign",
                      "direction_consistency")

test_that("descriptive block is always present, one row per level", {
  obj <- .element_mock_obj()
  res <- av_element_summary(obj, element = "output_type", tests = character(0))

  expect_s3_class(res, "tbl_df")
  expect_equal(nrow(res), 2L)                       # ATAC + CHIP_HISTONE
  expect_equal(names(res)[1], "output_type")
  expect_true(all(descriptive_cols %in% names(res)))
  expect_false(any(grepl("^fisher_|^wilcox_|^spec_", names(res))))
})

test_that("enrichment block adds the fisher_* columns", {
  obj <- .element_mock_obj()
  res <- av_element_summary(obj, element = "output_type", tests = "enrichment")

  expect_true(all(c("fisher_n_hits", "fisher_log2OR", "fisher_or",
                    "fisher_p_raw", "fisher_q", "fisher_sig") %in% names(res)))
  expect_type(res$fisher_sig, "logical")
})

test_that("shift block adds the wilcox_* columns", {
  obj <- .element_mock_obj()
  res <- av_element_summary(obj, element = "output_type", tests = "shift")

  expect_true(all(c("wilcox_median_diff", "wilcox_r", "wilcox_q",
                    "wilcox_sig") %in% names(res)))
  expect_type(res$wilcox_sig, "logical")
})

test_that("enrichment + shift compose without column collision", {
  obj <- .element_mock_obj()
  res <- av_element_summary(obj, element = "output_type",
                              tests = c("enrichment", "shift"))

  expect_false(any(duplicated(names(res))))
})

test_that("specificity block adds Tau columns", {
  obj <- .element_mock_obj()
  res <- av_element_summary(obj, element = "output_type",
                              specificity_across = "biosample_name",
                              tests = "specificity")

  expect_true(all(c("spec_tau", "spec_n_active", "spec_top_element") %in% names(res)))
})

test_that("significance flags are effect-size gated, not p-only", {
  obj <- .element_mock_obj()
  # An impossible effect floor must zero out every flag regardless of q.
  res <- av_element_summary(obj, element = "output_type",
                              tests = c("enrichment", "shift"),
                              log2or_floor = Inf, r_floor = Inf)
  expect_false(any(res$fisher_sig, na.rm = TRUE))
  expect_false(any(res$wilcox_sig, na.rm = TRUE))
})

test_that("the function never writes to the caller's stats", {
  obj <- .element_mock_obj()
  original <- obj$stats

  av_element_summary(obj, element = "output_type",
                       tests = c("enrichment", "shift"))
  av_element_summary(obj, element = "output_type",
                       specificity_across = "biosample_name",
                       tests = c("enrichment", "shift", "specificity"))

  expect_identical(obj$stats, original)
})

test_that("rows are sorted by max_abs_score descending", {
  obj <- .element_mock_obj()
  res <- suppressWarnings(
    av_element_summary(obj, element = "gene_name", tests = "enrichment"))
  expect_false(is.unsorted(rev(res$max_abs_score)))
})

test_that("a sub-parameter element triggers an advisory warning", {
  obj <- .element_mock_obj()
  expect_warning(
    av_element_summary(obj, element = "gene_name", tests = "enrichment"),
    "sub-parameter"
  )
})

test_that("gene-level call reproduces the legacy balanced summary", {
  obj <- .element_mock_obj(with_raw_score = TRUE)
  res <- suppressWarnings(
    av_element_summary(obj, element = "gene_name",
                         balance_by = "output_type", tests = "enrichment"))

  expect_equal(res$gene_name[1], "BCL11A")
  expect_equal(res$max_abs_score[1], 0.95)
  bcl11a <- res[res$gene_name == "BCL11A", ]
  # BCL11A: ATAC = (0.95, 0.72, 0.55), CHIP_HISTONE = (0.88, 0.60); balanced = 0.74.
  expect_equal(bcl11a$mean_score, 0.74, tolerance = 1e-6)
  # Every gene block spans both alleles of the example locus.
  expect_true(all(res$n_variants == 2L))
  expect_true(all(res$n_tracks == 5L))
})

test_that("max_abs_score follows the active score (HSS)", {
  obj_q <- .element_mock_obj(with_raw_score = TRUE)
  obj_r <- av_set_active_score(obj_q, score_type = "raw")

  res_q <- suppressWarnings(
    av_element_summary(obj_q, element = "gene_name", tests = "enrichment"))
  res_r <- suppressWarnings(
    av_element_summary(obj_r, element = "gene_name", tests = "enrichment"))

  expect_false(identical(res_q$max_abs_score, res_r$max_abs_score))
})

test_that("a single-level element drops one-vs-rest with a warning", {
  dat <- dplyr::tibble(
    variant_id = rep_len(av_real("variant_id"), 6L),
    quantile_score = c(0.9, 0.2, 0.8, 0.3, 0.7, 0.4),
    output_type = "ATAC",
    gene_name = rep(c("BCL11A", "PAPOLG"), each = 3)
  )
  obj <- AlphaVarSet(dat)

  expect_warning(
    res <- av_element_summary(obj, element = "output_type",
                                tests = c("enrichment", "shift")),
    "element"
  )
  expect_false(any(grepl("^fisher_|^wilcox_", names(res))))
  expect_true(all(descriptive_cols %in% names(res)))
})

test_that("specificity_across must differ from element", {
  obj <- .element_mock_obj()
  expect_error(
    av_element_summary(obj, element = "output_type",
                         specificity_across = "output_type",
                         tests = "specificity"),
    "differ"
  )
})

test_that("element, balance_by and per must be distinct for shift", {
  obj <- .element_mock_obj()
  expect_error(
    av_element_summary(obj, element = "output_type",
                         balance_by = "output_type", tests = "shift"),
    "different"
  )
})

test_that("errors on missing element column and unknown test name", {
  obj <- .element_mock_obj()
  expect_error(av_element_summary(obj, element = "not_a_column"), "not found")
  expect_error(av_element_summary(obj, element = "output_type",
                                    tests = "bogus"), "Unknown tests")
})
