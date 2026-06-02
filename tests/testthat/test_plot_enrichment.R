# Tests for the consolidated av_plot_enrichment dispatcher (bar/volcano/threshold_scan).

make_enrich_obj <- function() {
  dat <- dplyr::tibble(
    variant_id     = paste0("v", 1:100),
    quantile_score = c(runif(50, 0.8, 1), runif(50, -1, -0.8)),
    output_type    = rep(c("ATAC", "DNase"), 50)
  )
  AlphaVarSet(dat)
}

test_that("av_plot_enrichment style='bar' returns a bar ggplot", {
  obj <- av_calc_enrichment(make_enrich_obj(), group_by = "output_type", threshold = 0.5)
  p <- av_plot_enrichment(obj, style = "bar")
  expect_s3_class(p, "ggplot")
  expect_true(inherits(p$layers[[1]]$geom, "GeomCol"))
})

test_that("av_plot_enrichment style='volcano' returns a point ggplot", {
  obj <- av_calc_enrichment(make_enrich_obj(), group_by = "output_type", threshold = 0.5)
  p <- av_plot_enrichment(obj, style = "volcano", label_top_n = 5)
  expect_s3_class(p, "ggplot")
  expect_true(inherits(p$layers[[1]]$geom, "GeomPoint"))
})

test_that("av_plot_enrichment style='threshold_scan' needs no prior stats and draws lines", {
  obj <- make_enrich_obj()
  # threshold_scan computes its own sweep; no av_calc_enrichment required first.
  p <- av_plot_enrichment(obj, style = "threshold_scan",
                          thresholds = c(0.5, 0.7, 0.9))
  expect_s3_class(p, "ggplot")
  geom_classes <- vapply(p$layers, function(l) class(l$geom)[1], character(1))
  expect_true("GeomLine" %in% geom_classes)
})

test_that("av_plot_enrichment bar/volcano require enrichment stats", {
  obj <- make_enrich_obj()
  expect_error(av_plot_enrichment(obj, style = "bar"), "Please run av_calc_enrichment")
  expect_error(av_plot_enrichment(obj, style = "volcano"), "Please run av_calc_enrichment")
})

test_that("av_plot_enrichment scan_top_n limits the trajectories", {
  dat <- dplyr::tibble(
    variant_id     = paste0("v", 1:500),
    quantile_score = runif(500, -1, 1),
    output_type    = sample(LETTERS[1:8], 500, replace = TRUE)
  )
  obj <- AlphaVarSet(dat)
  p <- av_plot_enrichment(obj, style = "threshold_scan",
                          thresholds = c(0.5, 0.7), scan_top_n = 3)
  expect_lte(length(unique(p$data$group)), 3L)
})

test_that("av_plot_enrichment rejects an unknown style", {
  obj <- make_enrich_obj()
  expect_error(av_plot_enrichment(obj, style = "bogus"))
})
