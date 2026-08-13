# Tests for av_plot_comparison styles (effect_size / boxplots / ridges).
#
# The fixture is the shipped AlphaGenome example rather than a synthetic table:
# the two real alleles at chr2:60490908 are the compared groups and the 11 real
# output_type modalities are the stratifying items, so the plot is exercised on
# the same vocabulary the parser produces.

make_comp_obj <- function() {
  # SPLICE_SITES carries 4 tracks and is dropped at min_n = 5. That warning is a
  # property of the real file, so assert it here instead of muffling it.
  expect_warning(
    obj <- av_compare_groups(av_test_obj(), group_by = "variant_id",
                             compare_by = "output_type"),
    "SPLICE_SITES"
  )
  obj
}

geom_classes <- function(p) vapply(p$layers, function(l) class(l$geom)[1], character(1))

test_that("av_plot_comparison effect_size draws a lollipop forest with a zero line", {
  obj <- make_comp_obj()
  p <- av_plot_comparison(obj, style = "effect_size")
  expect_s3_class(p, "ggplot")
  gc <- geom_classes(p)
  expect_true("GeomPoint" %in% gc)
  expect_true("GeomVline" %in% gc)
})

test_that("av_plot_comparison boxplots and ridges dispatch their geoms", {
  obj <- make_comp_obj()
  expect_true("GeomBoxplot" %in% geom_classes(av_plot_comparison(obj, style = "boxplots")))
  expect_true(any(grepl("Ridges", geom_classes(av_plot_comparison(obj, style = "ridges")))))
})

test_that("av_plot_comparison defaults to the effect_size style", {
  obj <- make_comp_obj()
  expect_true("GeomPoint" %in% geom_classes(av_plot_comparison(obj)))
})

test_that("av_plot_comparison requires comparison stats", {
  obj <- av_test_obj()
  expect_error(av_plot_comparison(obj), "comparison|av_compare_groups", ignore.case = TRUE)
})

test_that("av_plot_comparison rejects an unknown style", {
  obj <- make_comp_obj()
  expect_error(av_plot_comparison(obj, style = "bogus"))
})

test_that("av_plot_comparison effect_size renders an av_calc_shift sweep (one-vs-rest)", {
  expect_warning(
    obj <- av_calc_shift(av_test_obj(), group_by = "output_type"),
    "SPLICE_SITES"
  )
  key <- "output_type_vs_rest"

  p <- av_plot_comparison(obj, comparison_name = key, style = "effect_size")
  expect_s3_class(p, "ggplot")
  gc <- vapply(p$layers, function(l) class(l$geom)[1], character(1))
  expect_true("GeomPoint" %in% gc && "GeomVline" %in% gc)

  # boxplots/ridges do not apply to a one-vs-rest comparison.
  expect_error(av_plot_comparison(obj, comparison_name = key, style = "boxplots"),
               "one-vs-rest")
})
