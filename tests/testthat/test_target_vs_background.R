# Tests for the generic target-vs-background pipeline
# Covers av_compare_target() and av_plot_target_vs_background(), plus the
# backwards-compatible wrappers av_plot_prioritization() and
# av_plot_gene_vs_background().

.tvbg_mock_obj <- function() {
  positions <- c(60, 75, 90, 100, 110, 125, 140, 145,
                 10, 20, 200, 250, 300, 350, 400, 450,
                 500, 550, 600, 650)
  mock_data <- tibble::tibble(
    variant_id = paste0("chr1:", positions, ":A>C"),
    quantile_score = c(
      0.95, 0.88, 0.82, 0.79, 0.75, 0.71, 0.68, 0.65,
      0.45, 0.42, 0.38, 0.35, 0.32, 0.28, 0.25, 0.22, 0.18, 0.15, 0.12, 0.08
    ),
    output_type = rep(c("CAGE", "DNASE"), 10),
    gene_name = c(rep("GENE_A", 10), rep("GENE_B", 10)),
    scored_interval = paste0("chr1:", positions, "-", positions),
    is_ROI = c(rep(TRUE, 8), rep(FALSE, 12))
  )
  new_AlphaVarSet(mock_data, meta = list(active_score = "quantile_score",
                                         filename = "mock.csv",
                                         filter_history = list()))
}

# --- av_compare_target ---

test_that("av_compare_target writes to the target_comparisons slot (logical)", {
  obj <- .tvbg_mock_obj()
  obj <- av_compare_target(obj, target_col = "is_ROI")
  rc <- obj$stats$target_comparisons[["is_ROI"]]

  expect_false(is.null(rc))
  expect_equal(rc$method, "Wilcoxon-Mann-Whitney")
  expect_equal(rc$n_inside, 8L)
  expect_equal(rc$n_outside, 12L)
  expect_true(rc$median_inside > rc$median_outside)
  expect_identical(rc$target_col, "is_ROI")
  expect_identical(rc$target_value, TRUE)
})

test_that("av_compare_target writes to target_comparisons slot (character)", {
  obj <- .tvbg_mock_obj()
  obj <- av_compare_target(obj, target_col = "gene_name",
                           target_value = "GENE_A")
  rc <- obj$stats$target_comparisons[["gene_name=GENE_A"]]

  expect_false(is.null(rc))
  expect_equal(rc$n_inside, 10L)
  expect_equal(rc$n_outside, 10L)
  expect_identical(rc$target_value, "GENE_A")
})

test_that("av_compare_target stops on unknown target_value", {
  obj <- .tvbg_mock_obj()
  expect_error(
    av_compare_target(obj, target_col = "gene_name", target_value = "GHOST"),
    "not found"
  )
})

# --- av_compare_regions wrapper ---

test_that("av_compare_regions delegates to target_comparisons", {
  obj <- .tvbg_mock_obj()
  obj <- av_compare_regions(obj, region_col = "is_ROI")

  expect_false(is.null(obj$stats$target_comparisons[["is_ROI"]]))
  expect_null(obj$stats$region_comparisons)
})

# --- av_plot_target_vs_background ---

test_that("av_plot_target_vs_background supports all three plot types (logical)", {
  obj <- .tvbg_mock_obj()
  obj <- av_compare_target(obj, target_col = "is_ROI")

  for (pt in c("violin", "ecdf", "density")) {
    p <- av_plot_target_vs_background(obj, target_col = "is_ROI", plot_type = pt)
    expect_s3_class(p, "ggplot")
  }
})

test_that("av_plot_target_vs_background supports all three plot types (character)", {
  obj <- .tvbg_mock_obj()
  obj <- av_compare_target(obj, target_col = "gene_name",
                           target_value = "GENE_A")

  for (pt in c("violin", "ecdf", "density")) {
    p <- av_plot_target_vs_background(
      obj, target_col = "gene_name", target_value = "GENE_A", plot_type = pt
    )
    expect_s3_class(p, "ggplot")
  }
})

test_that("av_plot_target_vs_background hard-stops on missing stats", {
  obj <- .tvbg_mock_obj()
  expect_error(
    av_plot_target_vs_background(obj, target_col = "is_ROI"),
    "av_compare_target"
  )
})

test_that("av_plot_target_vs_background validates target_col existence", {
  obj <- .tvbg_mock_obj()
  expect_error(
    av_plot_target_vs_background(obj, target_col = "nonexistent"),
    "not found"
  )
})

# --- Wrapper compatibility ---

test_that("av_plot_prioritization wrapper returns a ggplot", {
  obj <- .tvbg_mock_obj()
  obj <- av_compare_regions(obj, region_col = "is_ROI")
  p <- av_plot_prioritization(obj, region_col = "is_ROI")
  expect_s3_class(p, "ggplot")
})

test_that("av_plot_gene_vs_background wrapper auto-computes the comparison", {
  obj <- .tvbg_mock_obj()
  expect_null(obj$stats$target_comparisons)
  p <- av_plot_gene_vs_background(obj, gene_name = "GENE_A")
  expect_s3_class(p, "ggplot")
})

test_that("av_plot_gene_vs_background errors on unknown gene", {
  obj <- .tvbg_mock_obj()
  expect_error(
    av_plot_gene_vs_background(obj, gene_name = "GHOST"),
    "No variants found for gene"
  )
})
