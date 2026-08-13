# Tests for the consolidated av_plot_enrichment dispatcher (bar/volcano/threshold_scan).
#
# Fisher runs on the shipped AlphaGenome example, whose 11 real output_type
# modalities carry genuine structure at the top-5% quantile cutoff (ATAC
# enriched, RNA_SEQ and the splice modalities depleted), so the plots are
# exercised on a result that is not uniform noise.

make_enrich_obj <- function() {
  # Threshold passed explicitly: the score-aware default emits a one-time
  # message that would otherwise leak into the first test to call this.
  av_calc_enrichment(av_test_obj(), group_by = "output_type", threshold = 0.95)
}

test_that("av_plot_enrichment style='bar' returns a bar ggplot", {
  p <- av_plot_enrichment(make_enrich_obj(), style = "bar")
  expect_s3_class(p, "ggplot")
  expect_true(inherits(p$layers[[1]]$geom, "GeomCol"))
})

test_that("av_plot_enrichment style='volcano' returns a point ggplot", {
  obj <- make_enrich_obj()
  # 11 modalities is below the 15-group volcano guidance, and the function says so.
  expect_message(
    p <- av_plot_enrichment(obj, style = "volcano", label_top_n = 5),
    "Fewer than 15 enrichment groups"
  )
  expect_s3_class(p, "ggplot")
  expect_true(inherits(p$layers[[1]]$geom, "GeomPoint"))
})

test_that("av_plot_enrichment style='threshold_scan' needs no prior stats and draws lines", {
  obj <- av_test_obj()
  # threshold_scan computes its own sweep; no av_calc_enrichment required first.
  p <- av_plot_enrichment(obj, style = "threshold_scan",
                          thresholds = c(0.5, 0.7, 0.9))
  expect_s3_class(p, "ggplot")
  geom_classes <- vapply(p$layers, function(l) class(l$geom)[1], character(1))
  expect_true("GeomLine" %in% geom_classes)
  # The sweep runs with return_only = TRUE, so the caller's stats stay untouched.
  expect_null(obj$stats$comparisons[["enrichment"]])
})

test_that("av_plot_enrichment bar/volcano require enrichment stats", {
  obj <- av_test_obj()
  expect_error(av_plot_enrichment(obj, style = "bar"), "Please run av_calc_enrichment")
  expect_error(av_plot_enrichment(obj, style = "volcano"), "Please run av_calc_enrichment")
})

test_that("av_plot_enrichment scan_top_n limits the trajectories", {
  p <- av_plot_enrichment(av_test_obj(), style = "threshold_scan",
                          thresholds = c(0.5, 0.7), scan_top_n = 3)
  kept <- unique(as.character(p$data$group))
  expect_equal(length(kept), 3L)
  expect_true(all(kept %in% av_real("output_type")))
})

test_that("av_plot_enrichment rejects an unknown style", {
  expect_error(av_plot_enrichment(av_test_obj(), style = "bogus"))
})

test_that("av_plot_enrichment reads the enrichment named by key", {
  # Four rows of the example file carry no biosample_type; the NA-drop warning
  # belongs to the import tests.
  obj <- suppressWarnings(
    av_calc_enrichment(av_test_obj(), group_by = "biosample_type",
                       threshold = 0.95, key = "enrichment_by_biosample_type")
  )

  p <- av_plot_enrichment(obj, style = "volcano",
                          key = "enrichment_by_biosample_type")
  expect_s3_class(p, "ggplot")
  expect_setequal(as.character(p$data$group),
                  as.character(obj$stats$comparisons[["enrichment_by_biosample_type"]]$fisher_tidy$group))

  # The default key is untouched by the keyed write, so it is still absent.
  expect_error(av_plot_enrichment(obj, style = "volcano"),
               "No enrichment statistics found at key 'enrichment'")
})
