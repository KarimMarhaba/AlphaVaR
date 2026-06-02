# Tests for the one-vs-rest target pipeline
# Covers av_compare_target() (the stats function) and av_plot_target()
# (the plotting dispatcher).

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

test_that("av_compare_target writes a one-row tidy to comparisons (logical)", {
  obj <- av_compare_target(.tvbg_mock_obj(), target_col = "is_ROI")
  rc <- obj$stats$comparisons[["is_ROI_vs_rest"]]

  expect_false(is.null(rc))
  expect_true(is.na(rc$global_p))            # single hypothesis: no omnibus
  row <- rc$results_tidy
  expect_equal(nrow(row), 1L)
  expect_equal(row$group, "is_ROI")
  expect_equal(row$n_group, 8L)
  expect_equal(row$n_rest, 12L)
  expect_true(row$median_group > row$median_rest)
  expect_equal(row$method, "Wilcoxon-Mann-Whitney")
  expect_identical(rc$params$target_col, "is_ROI")
  expect_identical(rc$params$target_value, TRUE)
})

test_that("av_compare_target writes to comparisons slot (character)", {
  obj <- av_compare_target(.tvbg_mock_obj(), target_col = "gene_name",
                           target_value = "GENE_A")
  rc <- obj$stats$comparisons[["gene_name=GENE_A"]]

  expect_false(is.null(rc))
  row <- rc$results_tidy
  expect_equal(row$group, "GENE_A")
  expect_equal(row$n_group, 10L)
  expect_equal(row$n_rest, 10L)
  expect_identical(rc$params$target_value, "GENE_A")
})

test_that("av_compare_target stops on unknown target_value", {
  expect_error(
    av_compare_target(.tvbg_mock_obj(), target_col = "gene_name",
                      target_value = "GHOST"),
    "not found"
  )
})

test_that("av_compare_target rejects balance_by equal to target_col", {
  expect_error(
    av_compare_target(.tvbg_mock_obj(), target_col = "gene_name",
                      target_value = "GENE_A", balance_by = "gene_name"),
    "different columns"
  )
})

test_that("av_compare_target drops a level below min_n (empty tidy)", {
  # is_ROI has 8 TRUE; min_n = 9 forces a drop of the only level.
  obj <- suppressWarnings(
    av_compare_target(.tvbg_mock_obj(), target_col = "is_ROI", min_n = 9L)
  )
  rc <- obj$stats$comparisons[["is_ROI_vs_rest"]]
  expect_equal(nrow(rc$results_tidy), 0L)
  expect_true("is_ROI" %in% rc$dropped_groups)
})

# --- av_plot_target ---

test_that("av_plot_target supports all three plot types (logical)", {
  obj <- av_compare_target(.tvbg_mock_obj(), target_col = "is_ROI")

  for (pt in c("violin", "ecdf", "density")) {
    p <- av_plot_target(obj, target_col = "is_ROI", style = pt)
    expect_s3_class(p, "ggplot")
  }
})

test_that("av_plot_target supports all three plot types (character)", {
  obj <- av_compare_target(.tvbg_mock_obj(), target_col = "gene_name",
                           target_value = "GENE_A")

  for (pt in c("violin", "ecdf", "density")) {
    p <- av_plot_target(
      obj, target_col = "gene_name", target_value = "GENE_A", style = pt
    )
    expect_s3_class(p, "ggplot")
  }
})

test_that("av_plot_target hard-stops on missing stats", {
  expect_error(
    av_plot_target(.tvbg_mock_obj(), target_col = "is_ROI"),
    "No target comparison"
  )
})

test_that("av_plot_target validates target_col existence", {
  expect_error(
    av_plot_target(.tvbg_mock_obj(), target_col = "nonexistent"),
    "not found"
  )
})

# --- Gene-vs-background pattern (av_compare_target then av_plot_target) ---

test_that("av_plot_target on gene_name returns a ggplot after av_compare_target", {
  obj <- av_compare_target(.tvbg_mock_obj(), target_col = "gene_name",
                           target_value = "GENE_A")
  p <- av_plot_target(obj, target_col = "gene_name", target_value = "GENE_A",
                      style = "density")
  expect_s3_class(p, "ggplot")
})

test_that("av_plot_target hard-errors on gene_name without a cached comparison", {
  obj <- .tvbg_mock_obj()
  expect_null(obj$stats$comparisons)
  expect_error(
    av_plot_target(obj, target_col = "gene_name", target_value = "GENE_A"),
    "No target comparison"
  )
})

test_that("av_compare_target errors on unknown gene", {
  expect_error(
    av_compare_target(.tvbg_mock_obj(), target_col = "gene_name",
                      target_value = "GHOST"),
    "not found"
  )
})
