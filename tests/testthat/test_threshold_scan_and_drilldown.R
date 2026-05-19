# Tests for av_plot_threshold_scan() and av_plot_drilldown().

.ts_mock_obj <- function() {
  # 30 variants: 10 per output_type. CAGE is enriched at high quantile scores,
  # DNASE is depleted, CHIP_HISTONE is mixed — gives threshold-sensitive
  # trajectories that aren't all flat.
  mock_data <- tibble::tibble(
    variant_id      = paste0("v", seq_len(30)),
    quantile_score  = c(seq(0.90, 0.99, length.out = 10),
                        seq(0.05, 0.40, length.out = 10),
                        seq(0.20, 0.85, length.out = 10)),
    output_type     = rep(c("CAGE", "DNASE", "CHIP_HISTONE"), each = 10),
    gene_name       = rep(c("GENE_A", "GENE_B", "GENE_C"), each = 10),
    biosample_name  = rep(c("brain", "liver", "muscle"), times = 10),
    scored_interval = paste0("chr1:", seq_len(30), "-", seq_len(30))
  )
  new_AlphaVarSet(mock_data,
                  meta = list(active_score = "quantile_score",
                              filename = "mock.csv",
                              filter_history = list()))
}

# --- av_plot_threshold_scan ---

test_that("av_plot_threshold_scan returns a ggplot with one trajectory per group", {
  obj <- .ts_mock_obj()
  ths <- seq(0.5, 0.9, 0.1)
  p <- av_plot_threshold_scan(obj, thresholds = ths)

  expect_s3_class(p, "ggplot")
  expect_equal(unique(p$data$threshold), ths)
  expect_setequal(unique(p$data$group),
                  c("CAGE", "DNASE", "CHIP_HISTONE"))
})

test_that("av_plot_threshold_scan respects top_n", {
  obj <- .ts_mock_obj()
  p <- av_plot_threshold_scan(obj, thresholds = c(0.5, 0.7, 0.9), top_n = 1)
  expect_equal(length(unique(p$data$group)), 1L)
})

test_that("av_plot_threshold_scan errors on missing group_by column", {
  obj <- .ts_mock_obj()
  expect_error(
    av_plot_threshold_scan(obj, group_by = "nonexistent"),
    "not found"
  )
})

test_that("av_plot_threshold_scan errors on empty thresholds", {
  obj <- .ts_mock_obj()
  expect_error(av_plot_threshold_scan(obj, thresholds = numeric(0)),
               "non-empty numeric")
})

# --- av_plot_drilldown ---

test_that("av_plot_drilldown returns a ggplot for each drilldown type", {
  obj <- .ts_mock_obj()
  for (kind in c("directionality", "ridges", "ranking", "ecdf")) {
    p <- av_plot_drilldown(obj,
                           outer_group_by = "output_type",
                           outer_value = "CAGE",
                           inner_group_by = "biosample_name",
                           drilldown = kind)
    expect_s3_class(p, "ggplot")
  }
})

test_that("av_plot_drilldown caption records the outer filter and sample size", {
  obj <- .ts_mock_obj()
  p <- av_plot_drilldown(obj,
                         outer_group_by = "output_type",
                         outer_value = "CAGE",
                         inner_group_by = "biosample_name",
                         drilldown = "ridges")
  expect_true(grepl("output_type == CAGE", p$labels$caption))
  expect_true(grepl("n = 10", p$labels$caption))
})

test_that("av_plot_drilldown errors on unknown outer_value", {
  obj <- .ts_mock_obj()
  expect_error(
    av_plot_drilldown(obj,
                      outer_group_by = "output_type",
                      outer_value = "GHOST"),
    "GHOST"
  )
})

test_that("av_plot_drilldown errors on unknown outer_group_by column", {
  obj <- .ts_mock_obj()
  expect_error(
    av_plot_drilldown(obj,
                      outer_group_by = "nonexistent",
                      outer_value = "x"),
    "not found"
  )
})

test_that("av_plot_drilldown errors on unknown drilldown choice", {
  obj <- .ts_mock_obj()
  expect_error(
    av_plot_drilldown(obj,
                      outer_group_by = "output_type",
                      outer_value = "CAGE",
                      drilldown = "scatter"),
    "must be one of"
  )
})
