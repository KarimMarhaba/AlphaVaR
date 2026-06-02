# Tests for the consolidated av_plot_target (absorbs target_vs_background,
# prioritization, gene_vs_background; no auto-compute).

make_target_obj <- function() {
  positions <- c(60, 75, 90, 100, 110, 125, 140, 145,
                 10, 20, 200, 250, 300, 350, 400, 450,
                 500, 550, 600, 650)
  mock_data <- tibble::tibble(
    variant_id     = paste0("chr1:", positions, ":A>C"),
    quantile_score = c(
      0.95, 0.88, 0.82, 0.79, 0.75, 0.71, 0.68, 0.65,
      0.45, 0.42, 0.38, 0.35, 0.32, 0.28, 0.25, 0.22, 0.18, 0.15, 0.12, 0.08
    ),
    output_type = rep(c("CAGE", "DNASE"), 10),
    gene_name   = c(rep("GENE_A", 10), rep("GENE_B", 10)),
    is_ROI      = c(rep(TRUE, 8), rep(FALSE, 12))
  )
  new_AlphaVarSet(mock_data, meta = list(active_score = "quantile_score",
                                         filename = "mock.csv",
                                         filter_history = list()))
}

test_that("av_plot_target returns a ggplot for every style (logical target)", {
  obj <- av_compare_target(make_target_obj(), target_col = "is_ROI")
  for (st in c("violin", "ecdf", "density")) {
    p <- suppressWarnings(av_plot_target(obj, target_col = "is_ROI", style = st))
    expect_s3_class(p, "ggplot")
  }
})

test_that("av_plot_target hard-errors without a cached comparison (no auto-compute)", {
  obj <- make_target_obj()
  expect_error(av_plot_target(obj, target_col = "is_ROI"),
               "No target comparison found")
  # The gene path used to auto-compute; it must now error too.
  expect_error(av_plot_target(obj, target_col = "gene_name", target_value = "GENE_A"),
               "No target comparison found")
})

test_that("av_plot_target labels override the auto-derived group names", {
  obj <- av_compare_target(make_target_obj(), target_col = "is_ROI")
  p <- suppressWarnings(av_plot_target(
    obj, target_col = "is_ROI", style = "violin",
    labels = c(target = "Inside ROI", background = "Outside")
  ))
  expect_true(grepl("Inside ROI", p$labels$title))
  expect_true(grepl("Outside", p$labels$title))
})

test_that("av_plot_target works on a categorical target after av_compare_target", {
  obj <- av_compare_target(make_target_obj(), target_col = "gene_name",
                           target_value = "GENE_A")
  p <- suppressWarnings(av_plot_target(obj, target_col = "gene_name",
                                       target_value = "GENE_A", style = "density"))
  expect_s3_class(p, "ggplot")
})

test_that("av_plot_target rejects an unknown style", {
  obj <- make_target_obj()
  expect_error(av_plot_target(obj, target_col = "is_ROI", style = "bogus"))
})
