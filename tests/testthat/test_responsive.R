# tests/testthat/test_responsive.R
# TASK_21: Tests for context-aware responsive rendering

test_that("av_theme_alpha returns a ggplot2 theme", {
 th <- av_theme_alpha()
  expect_s3_class(th, "theme")
})

test_that("av_theme_alpha respects scale_factor = 1 (default)", {
  th <- av_theme_alpha(base_size = 13, scale_factor = 1)
  # Title should be base_size + 2 = 15
  expect_equal(th$plot.title$size, 15)
  # Axis text should be base_size - 1 = 12
  expect_equal(th$axis.text$size, 12)
  # Margin should be 10 on all sides
  expect_equal(as.numeric(th$plot.margin), c(10, 10, 10, 10))
})

test_that("av_theme_alpha scales down with scale_factor < 1", {
  th_full <- av_theme_alpha(base_size = 13, scale_factor = 1)
  th_half <- av_theme_alpha(base_size = 13, scale_factor = 0.5)

  # All text sizes should be smaller
  expect_lt(th_half$plot.title$size, th_full$plot.title$size)
  expect_lt(th_half$axis.text$size, th_full$axis.text$size)
  expect_lt(th_half$strip.text$size, th_full$strip.text$size)

  # Margins should be smaller
  expect_true(all(as.numeric(th_half$plot.margin) < as.numeric(th_full$plot.margin)))
})

test_that("av_theme_alpha scale_factor = 0 produces 0-size elements gracefully", {
  # Edge case: should not error
  th <- av_theme_alpha(base_size = 13, scale_factor = 0)
  expect_s3_class(th, "theme")
  expect_equal(th$plot.title$size, 2)  # 0 * 13 + 2
})

test_that("av_theme_alpha scale_factor > 1 enlarges elements", {
  th <- av_theme_alpha(base_size = 13, scale_factor = 1.5)
  # Title: 13 * 1.5 + 2 = 21.5
  expect_equal(th$plot.title$size, 21.5)
})

test_that("av_theme_alpha includes legend.spacing.y scaled by scale_factor", {
  th <- av_theme_alpha(base_size = 13, scale_factor = 1)
  expect_false(is.null(th$legend.spacing.y))

  th_small <- av_theme_alpha(base_size = 13, scale_factor = 0.5)
  spacing_full <- as.numeric(th$legend.spacing.y)
  spacing_half <- as.numeric(th_small$legend.spacing.y)
  expect_lt(spacing_half, spacing_full)
})

# --- Context Pattern: av_scale_factor option overrides param ---

test_that("av_theme_alpha reads av_scale_factor option when set", {
  withr::with_options(list(av_scale_factor = 0.7), {
    th <- av_theme_alpha(base_size = 13)
    # Option 0.7 should override default scale_factor=1
    # Title: 13 * 0.7 + 2 = 11.1
    expect_equal(th$plot.title$size, 11.1)
  })
})

test_that("av_theme_alpha option takes precedence over explicit param", {
  withr::with_options(list(av_scale_factor = 0.5), {
    th <- av_theme_alpha(base_size = 13, scale_factor = 1.0)
    # Option 0.5 wins over explicit scale_factor = 1.0
    # Title: 13 * 0.5 + 2 = 8.5
    expect_equal(th$plot.title$size, 8.5)
  })
})

test_that("av_theme_alpha uses param when option is unset", {
  withr::with_options(list(av_scale_factor = NULL), {
    th <- av_theme_alpha(base_size = 13, scale_factor = 0.8)
    # No option → param 0.8 is used
    # Title: 13 * 0.8 + 2 = 12.4
    expect_equal(th$plot.title$size, 12.4)
  })
})

# --- .av_scaled_size tests ---

test_that(".av_scaled_size returns base when option is unset", {
  withr::with_options(list(av_scale_factor = NULL), {
    expect_equal(.av_scaled_size(3), 3)
    expect_equal(.av_scaled_size(5), 5)
  })
})

test_that(".av_scaled_size scales by option", {
  withr::with_options(list(av_scale_factor = 0.5), {
    expect_equal(.av_scaled_size(4), 2)
    expect_equal(.av_scaled_size(10), 5)
  })
})

test_that(".av_scaled_size with default factor 1", {
  withr::with_options(list(av_scale_factor = 1), {
    expect_equal(.av_scaled_size(3.5), 3.5)
  })
})

# --- av_plot_distribution no longer takes scale_factor ---

test_that("av_plot_distribution works without scale_factor param", {
  test_file <- system.file("extdata", "bcl11a_rs1427407_example.csv",
                           package = "AlphaVaR")
  skip_if(!nzchar(test_file) || !file.exists(test_file),
          "Example CSV not available in inst/extdata")
  obj <- av_import_csv(test_file, verbose = FALSE)
  p <- av_plot_distribution(obj, style = "ecdf")
  expect_s3_class(p, "gg")
})

# --- .av_estimate_height tests ---

test_that(".av_estimate_height returns base_height for NULL input", {
  expect_equal(.av_estimate_height(NULL), 450L)
})

test_that(".av_estimate_height returns base_height for non-AlphaVarSet input", {
  expect_equal(.av_estimate_height(list(data = data.frame(x = 1))), 450L)
})

test_that(".av_estimate_height calculates correctly with modalities", {
  candidates <- system.file("extdata", package = "AlphaVaR") |>
    list.files(pattern = "\\.csv$", full.names = TRUE)
  skip_if(length(candidates) == 0, "No test CSV available in extdata")

  obj <- av_import_csv(candidates[1], verbose = FALSE)
  h <- .av_estimate_height(obj, base_height = 400, per_element = 120)
  n_mod <- dplyr::n_distinct(obj$data$output_type, na.rm = TRUE)
  expect_equal(h, as.integer(400 + n_mod * 120))
})

test_that(".av_estimate_height works with custom count_col", {
  obj <- new_AlphaVarSet(
    data = dplyr::tibble(
      variant_id = paste0("v", 1:10),
      quantile_score = runif(10),
      gene_name = rep(c("A", "B"), each = 5)
    ),
    meta = list(
      source_file = "test",
      n_original = 10L,
      import_time = Sys.time(),
      filter_history = list(),
      active_score = "quantile_score"
    )
  )

  h <- .av_estimate_height(obj, base_height = 300, per_element = 100,
                           count_col = "gene_name")
  # 2 unique genes
  expect_equal(h, as.integer(300 + 2 * 100))
})

test_that(".av_estimate_height returns base_height when count_col missing", {
  obj <- new_AlphaVarSet(
    data = dplyr::tibble(
      variant_id = "v1",
      quantile_score = 0.5
    ),
    meta = list(
      source_file = "test",
      n_original = 1L,
      import_time = Sys.time(),
      filter_history = list(),
      active_score = "quantile_score"
    )
  )

  h <- .av_estimate_height(obj, count_col = "nonexistent_col")
  expect_equal(h, 450L)
})

test_that(".av_estimate_height returns integer", {
  obj <- new_AlphaVarSet(
    data = dplyr::tibble(
      variant_id = "v1",
      quantile_score = 0.5,
      output_type = "ATAC"
    ),
    meta = list(
      source_file = "test",
      n_original = 1L,
      import_time = Sys.time(),
      filter_history = list(),
      active_score = "quantile_score"
    )
  )

  h <- .av_estimate_height(obj)
  expect_type(h, "integer")
})
