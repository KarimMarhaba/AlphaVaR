# Tests for av_plot_comparison styles (effect_size / boxplots / ridges).

make_comp_obj <- function() {
  withr::with_seed(1, {
    dat <- dplyr::tibble(
      variant_id     = paste0("v", seq_len(90)),
      quantile_score = c(stats::rnorm(30, 0.9, 0.05),
                         stats::rnorm(30, 0.5, 0.05),
                         stats::rnorm(30, 0.1, 0.05)),
      gene_name      = rep(rep(paste0("GENE", 1:3), each = 10), 3),
      tissue         = rep(c("Brain", "Heart", "Liver"), each = 30)
    )
  })
  obj <- AlphaVarSet(dat)
  av_compare_groups(obj, group_by = "tissue", compare_by = "gene_name")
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
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:20), quantile_score = stats::runif(20),
    gene_name = rep("GENE1", 20), tissue = rep(c("A", "B"), 10)
  )
  obj <- AlphaVarSet(dat)
  expect_error(av_plot_comparison(obj), "comparison|av_compare_groups", ignore.case = TRUE)
})

test_that("av_plot_comparison rejects an unknown style", {
  obj <- make_comp_obj()
  expect_error(av_plot_comparison(obj, style = "bogus"))
})

test_that("av_plot_comparison effect_size renders an av_calc_shift sweep (one-vs-rest)", {
  withr::with_seed(2, {
    dat <- dplyr::tibble(
      variant_id     = paste0("v", seq_len(90)),
      quantile_score = c(stats::rnorm(30, 0.9, 0.05),
                         stats::rnorm(30, 0.5, 0.05),
                         stats::rnorm(30, 0.1, 0.05)),
      output_type    = rep(c("ATAC", "DNase", "H3K27ac"), each = 30)
    )
  })
  obj <- AlphaVarSet(dat)
  obj <- av_calc_shift(obj, group_by = "output_type")
  key <- "output_type_vs_rest"

  p <- av_plot_comparison(obj, comparison_name = key, style = "effect_size")
  expect_s3_class(p, "ggplot")
  gc <- vapply(p$layers, function(l) class(l$geom)[1], character(1))
  expect_true("GeomPoint" %in% gc && "GeomVline" %in% gc)

  # boxplots/ridges do not apply to a one-vs-rest comparison.
  expect_error(av_plot_comparison(obj, comparison_name = key, style = "boxplots"),
               "one-vs-rest")
})
