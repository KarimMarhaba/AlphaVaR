# Tests for the consolidated av_plot_distribution dispatcher.
#
# The fixture is the shipped AlphaGenome example: 2,676 tracks across the 11 real
# output_type modalities, with both score columns present and no missing values.
# Scores are only edited where a test needs a value the real file does not
# contain, and the edit is a fixed row index rather than a random draw.

test_that("av_plot_distribution returns a ggplot for every group-based style", {
  obj <- av_test_obj()
  for (st in c("density", "ecdf", "directionality", "ridges", "boxplots")) {
    p <- av_plot_distribution(obj, style = st)
    expect_s3_class(p, "ggplot")
  }
})

test_that("av_plot_distribution dispatches the expected geom per style", {
  obj <- av_test_obj()
  expect_true(inherits(av_plot_distribution(obj, style = "density")$layers[[1]]$geom,
                       "GeomDensity"))
  expect_true(inherits(av_plot_distribution(obj, style = "boxplots")$layers[[1]]$geom,
                       "GeomBoxplot"))
  # geom_histogram backs the directionality style.
  expect_true(inherits(av_plot_distribution(obj, style = "directionality")$layers[[1]]$geom,
                       "GeomBar"))
})

test_that("av_plot_distribution calibration requires raw_score", {
  obj <- av_test_obj()
  obj$data$raw_score <- NULL
  expect_error(av_plot_distribution(obj, style = "calibration"),
               "requires both 'raw_score'")
})

test_that("av_plot_distribution calibration clips and annotates outliers", {
  # The real raw_score spans [-0.16, 10198], so the default 0.5/99.5 percentile
  # clip already leaves 28 of 2,676 tracks outside the axis: 1% of the rows, no
  # synthetic outlier injection needed.
  obj <- av_test_obj()
  p <- av_plot_distribution(obj, style = "calibration", outlier_handling = "clip")
  expect_s3_class(p, "ggplot")
  expect_match(p$labels$caption, "^28 plotted track\\(s\\) beyond axis")
  expect_true(inherits(p$coordinates, "CoordCartesian"))
})

test_that("av_plot_distribution calibration supports pseudolog", {
  p <- av_plot_distribution(av_test_obj(), style = "calibration",
                            outlier_handling = "pseudolog")
  expect_s3_class(p, "ggplot")
  expect_true(grepl("pseudo-log", p$labels$caption))
})

test_that("av_plot_distribution calibration warns on NA score rows dropped", {
  # The shipped file has no missing scores, so the NA guard needs cells blanked
  # explicitly. Four distinct rows, two per score column.
  obj <- av_test_obj()
  obj$data$quantile_score[1:2] <- NA_real_
  obj$data$raw_score[3:4] <- NA_real_
  expect_warning(av_plot_distribution(obj, style = "calibration"),
                 "Dropped 4 of 2676 rows with NA")
})

test_that("av_plot_distribution exposes max_points for calibration sampling", {
  p <- av_plot_distribution(av_test_obj(), style = "calibration", max_points = 10L)
  expect_s3_class(p, "ggplot")
  expect_true(grepl("Showing 10 of 2,676 rows", p$labels$caption))
})

test_that("av_plot_distribution rejects an unknown style", {
  expect_error(av_plot_distribution(av_test_obj(), style = "bogus"))
})
