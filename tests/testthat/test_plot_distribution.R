# Tests for the consolidated av_plot_distribution dispatcher.

make_dist_obj <- function(with_raw = FALSE, n = 30L) {
  dat <- dplyr::tibble(
    variant_id     = paste0("v", seq_len(n)),
    quantile_score = stats::runif(n, -1, 1),
    output_type    = rep(c("ATAC", "DNase", "H3K27ac"), length.out = n)
  )
  if (with_raw) dat$raw_score <- dat$quantile_score * 2
  AlphaVarSet(dat)
}

test_that("av_plot_distribution returns a ggplot for every group-based style", {
  obj <- make_dist_obj()
  for (st in c("density", "ecdf", "directionality", "ridges", "boxplots")) {
    p <- suppressWarnings(av_plot_distribution(obj, style = st))
    expect_s3_class(p, "ggplot")
  }
})

test_that("av_plot_distribution dispatches the expected geom per style", {
  obj <- make_dist_obj()
  expect_true(inherits(av_plot_distribution(obj, style = "density")$layers[[1]]$geom,
                       "GeomDensity"))
  expect_true(inherits(av_plot_distribution(obj, style = "boxplots")$layers[[1]]$geom,
                       "GeomBoxplot"))
  # geom_histogram backs the directionality style.
  expect_true(inherits(av_plot_distribution(obj, style = "directionality")$layers[[1]]$geom,
                       "GeomBar"))
})

test_that("av_plot_distribution calibration requires raw_score", {
  obj <- make_dist_obj(with_raw = FALSE)
  expect_error(av_plot_distribution(obj, style = "calibration"),
               "requires both 'raw_score'")
})

test_that("av_plot_distribution calibration clips and annotates outliers", {
  dat <- dplyr::tibble(
    variant_id     = paste0("v", 1:100),
    quantile_score = stats::runif(100, -1, 1),
    raw_score      = c(stats::rnorm(98, 0, 0.1), 100, -100),
    output_type    = rep(c("ATAC", "DNase"), 50)
  )
  obj <- AlphaVarSet(dat)
  p <- av_plot_distribution(obj, style = "calibration", outlier_handling = "clip")
  expect_s3_class(p, "ggplot")
  expect_true(grepl("beyond axis", p$labels$caption))
  expect_true(inherits(p$coordinates, "CoordCartesian"))
})

test_that("av_plot_distribution calibration supports pseudolog", {
  obj <- make_dist_obj(with_raw = TRUE, n = 40L)
  p <- av_plot_distribution(obj, style = "calibration", outlier_handling = "pseudolog")
  expect_s3_class(p, "ggplot")
  expect_true(grepl("pseudo-log", p$labels$caption))
})

test_that("av_plot_distribution calibration warns on NA score rows dropped", {
  dat <- dplyr::tibble(
    variant_id     = paste0("v", 1:30),
    quantile_score = c(NA, NA, stats::runif(28, -1, 1)),
    raw_score      = c(stats::rnorm(28, 0, 0.2), NA, NA),
    output_type    = rep(c("ATAC", "DNase"), 15)
  )
  obj <- AlphaVarSet(dat)
  expect_warning(av_plot_distribution(obj, style = "calibration"),
                 "Dropped .* rows with NA")
})

test_that("av_plot_distribution exposes max_points for calibration sampling", {
  obj <- make_dist_obj(with_raw = TRUE, n = 40L)
  p <- av_plot_distribution(obj, style = "calibration", max_points = 10L)
  expect_s3_class(p, "ggplot")
  expect_true(grepl("Showing 10 of 40", p$labels$caption))
})

test_that("av_plot_distribution rejects an unknown style", {
  obj <- make_dist_obj()
  expect_error(av_plot_distribution(obj, style = "bogus"))
})
