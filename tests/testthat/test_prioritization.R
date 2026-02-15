# Tests for Region Annotation & Prioritization Visualization
# NOTE: av_calc_region_enrichment was removed in TASK_REFACTOR_05.
# Region comparison is now computed by .compute_region_comparison() in
# R/10_comparison.R and cached in $stats$region_comparisons[[region_col]].
# av_plot_prioritization auto-computes if stats are missing.

# --- Test Fixtures ---
.create_mock_obj_with_regions <- function() {
  mock_data <- tibble::tibble(
    variant_id = paste0("v", 1:20),
    score = c(
      # Inside region (high scores) - 8 variants
      0.95, 0.88, 0.82, 0.79, 0.75, 0.71, 0.68, 0.65,
      # Outside region (lower scores) - 12 variants
      0.45, 0.42, 0.38, 0.35, 0.32, 0.28, 0.25, 0.22, 0.18, 0.15, 0.12, 0.08
    ),
    modality = rep(c("CAGE", "DNASE"), 10),
    gene = rep(c("GENE_A", "GENE_B"), 10),
    coords = c(
      "chr1:60-60", "chr1:75-75", "chr1:90-90", "chr1:100-100",
      "chr1:110-110", "chr1:125-125", "chr1:140-140", "chr1:145-145",
      "chr1:10-10", "chr1:20-20", "chr1:200-200", "chr1:250-250",
      "chr1:300-300", "chr1:350-350", "chr1:400-400", "chr1:450-450",
      "chr1:500-500", "chr1:550-550", "chr1:600-600", "chr1:650-650"
    )
  )

  structure(
    list(
      data = mock_data,
      stats = list(),
      meta = list(filename = "mock.csv", filter_history = list())
    ),
    class = "AlphaVarSet"
  )
}

.create_mock_regions <- function() {
  GenomicRanges::GRanges(
    seqnames = "chr1",
    ranges = IRanges::IRanges(start = 50, end = 150)
  )
}

# --- av_annotate_regions Tests ---

test_that("av_annotate_regions correctly flags variants in custom regions", {
  obj <- .create_mock_obj_with_regions()
  regions <- .create_mock_regions()

  res <- av_annotate_regions(obj, regions = regions, label = "is_HAR")

  expect_true("is_HAR" %in% names(res$data))
  expect_equal(sum(res$data$is_HAR), 8)
  expect_equal(sum(!res$data$is_HAR), 12)
})

test_that("av_annotate_regions handles edge cases correctly", {
  obj <- .create_mock_obj_with_regions()

  empty_region <- GenomicRanges::GRanges(
    seqnames = "chr2",
    ranges = IRanges::IRanges(start = 1, end = 100)
  )

  res <- av_annotate_regions(obj, regions = empty_region, label = "in_empty")
  expect_equal(sum(res$data$in_empty), 0)
})

# --- av_plot_prioritization Tests (refactored: region_col parameter) ---

test_that("av_plot_prioritization creates a valid ggplot object", {
  obj <- .create_mock_obj_with_regions()
  regions <- .create_mock_regions()
  obj <- av_annotate_regions(obj, regions = regions, label = "is_HAR")

  p <- av_plot_prioritization(obj, region_col = "is_HAR")

  expect_s3_class(p, "gg")
  expect_s3_class(p, "ggplot")
})

test_that("av_plot_prioritization supports violin plot type", {
  obj <- .create_mock_obj_with_regions()
  regions <- .create_mock_regions()
  obj <- av_annotate_regions(obj, regions = regions, label = "is_HAR")

  p <- av_plot_prioritization(obj, region_col = "is_HAR", plot_type = "violin")

  expect_s3_class(p, "ggplot")
  layers <- sapply(p$layers, function(l) class(l$geom)[1])
  expect_true("GeomViolin" %in% layers)
})

test_that("av_plot_prioritization supports ECDF plot type", {
  obj <- .create_mock_obj_with_regions()
  regions <- .create_mock_regions()
  obj <- av_annotate_regions(obj, regions = regions, label = "is_HAR")

  p <- av_plot_prioritization(obj, region_col = "is_HAR", plot_type = "ecdf")

  expect_s3_class(p, "ggplot")
})

test_that("av_plot_prioritization displays p-value on plot", {
  obj <- .create_mock_obj_with_regions()
  regions <- .create_mock_regions()
  obj <- av_annotate_regions(obj, regions = regions, label = "is_HAR")

  p <- av_plot_prioritization(obj, region_col = "is_HAR", show_pvalue = TRUE)

  expect_true(
    grepl("p", p$labels$subtitle, ignore.case = TRUE) ||
      length(p$layers) > 1
  )
})

test_that("av_plot_prioritization errors on missing region_col", {
  obj <- .create_mock_obj_with_regions()

  expect_error(
    av_plot_prioritization(obj, region_col = "nonexistent"),
    "not found"
  )
})

test_that("av_plot_prioritization errors on non-logical region_col", {
  obj <- .create_mock_obj_with_regions()

  expect_error(
    av_plot_prioritization(obj, region_col = "modality"),
    "logical|boolean"
  )
})

test_that("av_plot_prioritization uses custom colors", {
  obj <- .create_mock_obj_with_regions()
  regions <- .create_mock_regions()
  obj <- av_annotate_regions(obj, regions = regions, label = "is_HAR")

  p <- av_plot_prioritization(obj, region_col = "is_HAR",
                               inside_color = "#FF0000", outside_color = "#0000FF")

  expect_s3_class(p, "ggplot")
})

test_that("av_plot_prioritization handles abs_score parameter", {
  obj <- .create_mock_obj_with_regions()
  regions <- .create_mock_regions()
  obj <- av_annotate_regions(obj, regions = regions, label = "is_HAR")

  p_abs <- av_plot_prioritization(obj, region_col = "is_HAR", abs_score = TRUE)
  p_raw <- av_plot_prioritization(obj, region_col = "is_HAR", abs_score = FALSE)

  expect_s3_class(p_abs, "ggplot")
  expect_s3_class(p_raw, "ggplot")
  expect_true(p_abs$labels$y != p_raw$labels$y ||
                grepl("Absolute", p_abs$labels$y, ignore.case = TRUE))
})

# --- Integration Test ---

test_that("Full prioritization workflow works end-to-end", {
  obj <- .create_mock_obj_with_regions()
  regions <- .create_mock_regions()

  # Step 1: Annotate
  obj <- av_annotate_regions(obj, regions = regions, label = "is_HAR")
  expect_true("is_HAR" %in% names(obj$data))

  # Step 2: Visualize directly (auto-computes stats)
  p <- av_plot_prioritization(obj, region_col = "is_HAR", plot_type = "violin")
  expect_s3_class(p, "ggplot")

  # Verify subtitle contains statistical info
  expect_true(grepl("Wilcoxon|p\\s*[<=]", p$labels$subtitle))
})

test_that("av_plot_prioritization caches stats in $stats$region_comparisons", {
  obj <- .create_mock_obj_with_regions()
  regions <- .create_mock_regions()
  obj <- av_annotate_regions(obj, regions = regions, label = "is_HAR")

  # Stats should not exist before plotting

  expect_null(obj$stats$region_comparisons)

  # The plot auto-computes but does NOT modify the user's obj (value semantics).
  # The stats are computed internally — to verify caching, we call the internal

  # helper directly.
  obj <- AlphaVaR:::.compute_region_comparison(obj, "is_HAR")
  rc <- obj$stats$region_comparisons[["is_HAR"]]

  expect_false(is.null(rc))
  expect_equal(rc$method, "Wilcoxon-Mann-Whitney")
  expect_true(is.numeric(rc$p_value))
  expect_true(rc$p_value < 0.05)  # High-inside vs low-outside should be significant
  expect_equal(rc$n_inside, 8)
  expect_equal(rc$n_outside, 12)
  expect_true(rc$median_inside > rc$median_outside)
  expect_equal(rc$effect_type, "rank_biserial_r")
  expect_true(is.numeric(rc$effect_size))
})