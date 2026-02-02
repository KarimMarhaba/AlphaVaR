# Tests for TASK_04: Genomic Region Annotation & Prioritization

# --- Test Fixtures ---
.create_mock_obj_with_regions <- function() {
  # Create mock data with a mix of variants inside/outside a region
  # Region will be chr1:50-150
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
      # Inside region (chr1:50-150)
      "chr1:60-60", "chr1:75-75", "chr1:90-90", "chr1:100-100",
      "chr1:110-110", "chr1:125-125", "chr1:140-140", "chr1:145-145",
      # Outside region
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

# --- av_annotate_regions Tests (already exists, verifying integration) ---

test_that("av_annotate_regions correctly flags variants in custom regions", {
  obj <- .create_mock_obj_with_regions()
  regions <- .create_mock_regions()
  
  res <- av_annotate_regions(obj, regions = regions, label = "is_HAR")
  
  # Check column exists

  expect_true("is_HAR" %in% names(res$data))
  
  # Check correct flagging (8 inside, 12 outside)
  expect_equal(sum(res$data$is_HAR), 8)
  expect_equal(sum(!res$data$is_HAR), 12)
})

test_that("av_annotate_regions handles edge cases correctly", {
  obj <- .create_mock_obj_with_regions()
  
  # Empty region (no overlaps expected)
  empty_region <- GenomicRanges::GRanges(
    seqnames = "chr2",  # Different chromosome
    ranges = IRanges::IRanges(start = 1, end = 100)
  )
  
  res <- av_annotate_regions(obj, regions = empty_region, label = "in_empty")
  expect_equal(sum(res$data$in_empty), 0)
})

# --- av_calc_region_enrichment Tests ---

test_that("av_calc_region_enrichment calculates statistics correctly", {
  obj <- .create_mock_obj_with_regions()
  regions <- .create_mock_regions()
  
  # First annotate
  obj <- av_annotate_regions(obj, regions = regions, label = "is_HAR")
  
  # Then calculate enrichment
  res <- av_calc_region_enrichment(obj, region_col = "is_HAR")
  
  # Check stats structure exists
  expect_true(!is.null(res$stats$prioritization))
  
  # Check that stats contains expected components
  expect_true("wilcoxon" %in% names(res$stats$prioritization))
  expect_true("summary" %in% names(res$stats$prioritization))
  
  # Wilcoxon should show significant difference (inside has higher scores)
  wilcox_res <- res$stats$prioritization$wilcoxon
  expect_true(wilcox_res$p_value < 0.05)
  expect_true(wilcox_res$median_inside > wilcox_res$median_outside)
})

test_that("av_calc_region_enrichment handles missing region column", {
  obj <- .create_mock_obj_with_regions()
  
  expect_error(
    av_calc_region_enrichment(obj, region_col = "nonexistent"),
    "not found"
  )
})

test_that("av_calc_region_enrichment handles non-boolean column", {
  obj <- .create_mock_obj_with_regions()
  
  expect_error(
    av_calc_region_enrichment(obj, region_col = "modality"),
    "logical|boolean"
  )
})

test_that("av_calc_region_enrichment returns correct summary structure", {
  obj <- .create_mock_obj_with_regions()
  regions <- .create_mock_regions()
  obj <- av_annotate_regions(obj, regions = regions, label = "test_region")
  
  res <- av_calc_region_enrichment(obj, region_col = "test_region")
  
  summary <- res$stats$prioritization$summary
  expect_true(all(c("n_inside", "n_outside", "pct_inside") %in% names(summary)))
  expect_equal(summary$n_inside, 8)
  expect_equal(summary$n_outside, 12)
})

test_that("av_calc_region_enrichment handles edge case with all inside", {
  obj <- .create_mock_obj_with_regions()
  
  # Create region that covers everything
  all_region <- GenomicRanges::GRanges(
    seqnames = "chr1",
    ranges = IRanges::IRanges(start = 1, end = 1000)
  )
  obj <- av_annotate_regions(obj, regions = all_region, label = "all_inside")
  
  # Should warn or handle gracefully - using expect_condition for rlang warnings
  expect_condition(
    res <- av_calc_region_enrichment(obj, region_col = "all_inside"),
    class = "warning"
  )
})

test_that("av_calc_region_enrichment handles edge case with all outside", {
  obj <- .create_mock_obj_with_regions()
  
  # Create region that covers nothing
  none_region <- GenomicRanges::GRanges(
    seqnames = "chr99",
    ranges = IRanges::IRanges(start = 1, end = 100)
  )
  suppressWarnings({
    obj <- av_annotate_regions(obj, regions = none_region, label = "all_outside")
  })
  
  # Should warn or handle gracefully - using expect_condition for rlang warnings
  expect_condition(
    res <- av_calc_region_enrichment(obj, region_col = "all_outside"),
    class = "warning"
  )
})

# --- av_plot_prioritization Tests ---

test_that("av_plot_prioritization creates a valid ggplot object", {
  obj <- .create_mock_obj_with_regions()
  regions <- .create_mock_regions()
  obj <- av_annotate_regions(obj, regions = regions, label = "is_HAR")
  obj <- av_calc_region_enrichment(obj, region_col = "is_HAR")
  
  p <- av_plot_prioritization(obj)
  
  expect_s3_class(p, "gg")
  expect_s3_class(p, "ggplot")
})

test_that("av_plot_prioritization supports violin plot type", {
  obj <- .create_mock_obj_with_regions()
  regions <- .create_mock_regions()
  obj <- av_annotate_regions(obj, regions = regions, label = "is_HAR")
  obj <- av_calc_region_enrichment(obj, region_col = "is_HAR")
  
  p <- av_plot_prioritization(obj, plot_type = "violin")
  
  expect_s3_class(p, "ggplot")
  # Check that violin layer is present
  layers <- sapply(p$layers, function(l) class(l$geom)[1])
  expect_true("GeomViolin" %in% layers)
})

test_that("av_plot_prioritization supports ECDF plot type", {
  obj <- .create_mock_obj_with_regions()
  regions <- .create_mock_regions()
  obj <- av_annotate_regions(obj, regions = regions, label = "is_HAR")
  obj <- av_calc_region_enrichment(obj, region_col = "is_HAR")
  
  p <- av_plot_prioritization(obj, plot_type = "ecdf")
  
  expect_s3_class(p, "ggplot")
})

test_that("av_plot_prioritization displays p-value on plot", {
  obj <- .create_mock_obj_with_regions()
  regions <- .create_mock_regions()
  obj <- av_annotate_regions(obj, regions = regions, label = "is_HAR")
  obj <- av_calc_region_enrichment(obj, region_col = "is_HAR")
  
  p <- av_plot_prioritization(obj, show_pvalue = TRUE)
  
  # Check that subtitle or annotation contains p-value info
  expect_true(
    grepl("p", p$labels$subtitle, ignore.case = TRUE) ||
    length(p$layers) > 1  # Has annotation layer

)
})

test_that("av_plot_prioritization requires prioritization stats", {
  obj <- .create_mock_obj_with_regions()
  regions <- .create_mock_regions()
  obj <- av_annotate_regions(obj, regions = regions, label = "is_HAR")
  # Don't run av_calc_region_enrichment
  
  expect_error(
    av_plot_prioritization(obj),
    "prioritization|av_calc_region_enrichment"
  )
})

test_that("av_plot_prioritization uses custom colors", {
  obj <- .create_mock_obj_with_regions()
  regions <- .create_mock_regions()
  obj <- av_annotate_regions(obj, regions = regions, label = "is_HAR")
  obj <- av_calc_region_enrichment(obj, region_col = "is_HAR")
  
  p <- av_plot_prioritization(obj, inside_color = "#FF0000", outside_color = "#0000FF")
  
  expect_s3_class(p, "ggplot")
})

test_that("av_plot_prioritization handles abs_score parameter", {
  obj <- .create_mock_obj_with_regions()
  regions <- .create_mock_regions()
  obj <- av_annotate_regions(obj, regions = regions, label = "is_HAR")
  obj <- av_calc_region_enrichment(obj, region_col = "is_HAR")
  
  p_abs <- av_plot_prioritization(obj, abs_score = TRUE)
  p_raw <- av_plot_prioritization(obj, abs_score = FALSE)
  
  expect_s3_class(p_abs, "ggplot")
  expect_s3_class(p_raw, "ggplot")
  # Check that labels differ
  expect_true(p_abs$labels$y != p_raw$labels$y || 
              grepl("Absolute", p_abs$labels$y, ignore.case = TRUE))
})

# --- Integration Test ---

test_that("Full prioritization workflow works end-to-end",
{
  obj <- .create_mock_obj_with_regions()
  regions <- .create_mock_regions()
  
  # Step 1: Annotate
  obj <- av_annotate_regions(obj, regions = regions, label = "is_HAR")
  expect_true("is_HAR" %in% names(obj$data))
  
 # Step 2: Calculate enrichment
  obj <- av_calc_region_enrichment(obj, region_col = "is_HAR")
  expect_true(!is.null(obj$stats$prioritization))
  
  # Step 3: Visualize
  p <- av_plot_prioritization(obj, plot_type = "violin")
  expect_s3_class(p, "ggplot")
  
  # Verify scientific insight: inside regions should have higher scores
  wilcox <- obj$stats$prioritization$wilcoxon
  expect_true(wilcox$median_inside > wilcox$median_outside)
})
