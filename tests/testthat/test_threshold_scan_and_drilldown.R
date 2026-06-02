# Tests for av_plot_enrichment(style = "threshold_scan") and the drilldown pattern.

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

# --- threshold_scan ---

test_that("av_plot_enrichment (threshold_scan) returns a ggplot with one trajectory per group", {
  obj <- .ts_mock_obj()
  ths <- seq(0.5, 0.9, 0.1)
  p <- av_plot_enrichment(obj, style = "threshold_scan", thresholds = ths)

  expect_s3_class(p, "ggplot")
  expect_equal(unique(p$data$threshold), ths)
  expect_setequal(unique(p$data$group),
                  c("CAGE", "DNASE", "CHIP_HISTONE"))
})

test_that("av_plot_enrichment (threshold_scan) respects top_n", {
  obj <- .ts_mock_obj()
  p <- av_plot_enrichment(obj, style = "threshold_scan",
                          thresholds = c(0.5, 0.7, 0.9), scan_top_n = 1)
  expect_equal(length(unique(p$data$group)), 1L)
})

test_that("av_plot_enrichment (threshold_scan) errors on missing group_by column", {
  obj <- .ts_mock_obj()
  expect_error(
    av_plot_enrichment(obj, style = "threshold_scan", group_by = "nonexistent"),
    "not found"
  )
})

test_that("av_plot_enrichment (threshold_scan) errors on empty thresholds", {
  obj <- .ts_mock_obj()
  expect_error(av_plot_enrichment(obj, style = "threshold_scan", thresholds = numeric(0)),
               "non-empty numeric")
})

# --- drilldown pattern ---

test_that("drilldown pattern (av_subset |> av_plot_distribution) returns a ggplot", {
  obj <- .ts_mock_obj()
  p <- av_subset(obj, .data[["output_type"]] == "CAGE") |>
    av_plot_distribution(style = "boxplots", group_by = "biosample_name")
  expect_s3_class(p, "ggplot")
})
