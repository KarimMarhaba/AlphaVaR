# Tests for Region Annotation & Prioritization Visualization
# Region comparison is computed by av_compare_target() in R/10_comparison.R
# and cached in $stats$comparisons[[paste0(region_col, "_vs_rest")]].
# av_plot_prioritization requires a precomputed comparison and does not
# auto-compute.

# --- Test Fixtures ---
.create_mock_obj_with_regions <- function() {
  positions <- c(60, 75, 90, 100, 110, 125, 140, 145,
                 10, 20, 200, 250, 300, 350, 400, 450,
                 500, 550, 600, 650)
  mock_data <- tibble::tibble(
    variant_id = paste0("chr1:", positions, ":A>C"),
    quantile_score = c(
      # Inside region (high scores) - 8 variants
      0.95, 0.88, 0.82, 0.79, 0.75, 0.71, 0.68, 0.65,
      # Outside region (lower scores) - 12 variants
      0.45, 0.42, 0.38, 0.35, 0.32, 0.28, 0.25, 0.22, 0.18, 0.15, 0.12, 0.08
    ),
    output_type = rep(c("CAGE", "DNASE"), 10),
    gene_name = rep(c("GENE_A", "GENE_B"), 10),
    scored_interval = paste0("chr1:", positions, "-", positions)
  )

  new_AlphaVarSet(
    data = mock_data,
    meta = list(filename = "mock.csv", filter_history = list())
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
  obj <- av_compare_target(obj, target_col = "is_HAR")

  p <- av_plot_prioritization(obj, region_col = "is_HAR")

  expect_s3_class(p, "gg")
  expect_s3_class(p, "ggplot")
})

test_that("av_plot_prioritization supports violin plot type", {
  obj <- .create_mock_obj_with_regions()
  regions <- .create_mock_regions()
  obj <- av_annotate_regions(obj, regions = regions, label = "is_HAR")
  obj <- av_compare_target(obj, target_col = "is_HAR")

  p <- av_plot_prioritization(obj, region_col = "is_HAR", plot_type = "violin")

  expect_s3_class(p, "ggplot")
  layers <- sapply(p$layers, function(l) class(l$geom)[1])
  expect_true("GeomViolin" %in% layers)
})

test_that("av_plot_prioritization supports ECDF plot type", {
  obj <- .create_mock_obj_with_regions()
  regions <- .create_mock_regions()
  obj <- av_annotate_regions(obj, regions = regions, label = "is_HAR")
  obj <- av_compare_target(obj, target_col = "is_HAR")

  p <- av_plot_prioritization(obj, region_col = "is_HAR", plot_type = "ecdf")

  expect_s3_class(p, "ggplot")
})

test_that("av_plot_prioritization displays p-value on plot", {
  obj <- .create_mock_obj_with_regions()
  regions <- .create_mock_regions()
  obj <- av_annotate_regions(obj, regions = regions, label = "is_HAR")
  obj <- av_compare_target(obj, target_col = "is_HAR")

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
    av_plot_prioritization(obj, region_col = "output_type"),
    "logical|boolean"
  )
})

test_that("av_plot_prioritization uses custom colors", {
  obj <- .create_mock_obj_with_regions()
  regions <- .create_mock_regions()
  obj <- av_annotate_regions(obj, regions = regions, label = "is_HAR")
  obj <- av_compare_target(obj, target_col = "is_HAR")

  p <- av_plot_prioritization(obj, region_col = "is_HAR",
                               inside_color = "#FF0000", outside_color = "#0000FF")

  expect_s3_class(p, "ggplot")
})

test_that("av_plot_prioritization handles abs_score parameter", {
  obj <- .create_mock_obj_with_regions()
  regions <- .create_mock_regions()
  obj <- av_annotate_regions(obj, regions = regions, label = "is_HAR")
  obj <- av_compare_target(obj, target_col = "is_HAR")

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

  obj <- av_annotate_regions(obj, regions = regions, label = "is_HAR")
  expect_true("is_HAR" %in% names(obj$data))

  obj <- av_compare_target(obj, target_col = "is_HAR")

  p <- av_plot_prioritization(obj, region_col = "is_HAR", plot_type = "violin")
  expect_s3_class(p, "ggplot")

  # Verify subtitle contains statistical info
  expect_true(grepl("Wilcoxon|p\\s*[<=]", p$labels$subtitle))
})

test_that("av_compare_target caches region stats in $stats$comparisons", {
  obj <- .create_mock_obj_with_regions()
  regions <- .create_mock_regions()
  obj <- av_annotate_regions(obj, regions = regions, label = "is_HAR")

  expect_null(obj$stats$comparisons)

  obj <- av_compare_target(obj, target_col = "is_HAR")
  rc <- obj$stats$comparisons[["is_HAR_vs_rest"]]

  expect_false(is.null(rc))
  row <- rc$results_tidy
  expect_equal(row$method, "Wilcoxon-Mann-Whitney")
  expect_true(is.numeric(row$p_val))
  expect_true(row$p_val < 0.05)  # High-inside vs low-outside should be significant
  expect_equal(row$n_group, 8)
  expect_equal(row$n_rest, 12)
  expect_true(row$median_group > row$median_rest)
  expect_equal(row$effect_type, "rank_biserial_r")
  expect_true(is.numeric(row$effect_size))
})
