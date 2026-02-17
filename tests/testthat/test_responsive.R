# tests/testthat/test_responsive.R
# TASK_19: Tests for responsive rendering helpers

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

# --- .av_estimate_height tests ---

test_that(".av_estimate_height returns base_height for NULL input", {
  expect_equal(.av_estimate_height(NULL), 400L)
})

test_that(".av_estimate_height returns base_height for non-AlphaVarSet input", {
  expect_equal(.av_estimate_height(list(data = data.frame(x = 1))), 400L)
})

test_that(".av_estimate_height calculates correctly with modalities", {
  obj <- av_import_csv(
    system.file("extdata", package = "AlphaVaR") |>
      list.files(pattern = "\\.csv$", full.names = TRUE) |>
      head(1)
  )

  # If no CSV in extdata, create a minimal mock
 if (is.null(obj)) {
    skip("No test CSV available in extdata")
  }

  h <- .av_estimate_height(obj, base_height = 400, per_element = 120)
  n_mod <- dplyr::n_distinct(obj$data$modality, na.rm = TRUE)
  expect_equal(h, as.integer(400 + n_mod * 120))
})

test_that(".av_estimate_height works with custom count_col", {
  obj <- new_AlphaVarSet(
    data = dplyr::tibble(
      variant_id = paste0("v", 1:10),
      score = runif(10),
      gene = rep(c("A", "B"), each = 5)
    ),
    meta = list(
      source_file = "test",
      n_original = 10L,
      import_time = Sys.time(),
      filter_history = list(),
      active_score = "score"
    )
  )

  h <- .av_estimate_height(obj, base_height = 300, per_element = 100,
                           count_col = "gene")
  # 2 unique genes
  expect_equal(h, as.integer(300 + 2 * 100))
})

test_that(".av_estimate_height returns base_height when count_col missing", {
  obj <- new_AlphaVarSet(
    data = dplyr::tibble(
      variant_id = "v1",
      score = 0.5
    ),
    meta = list(
      source_file = "test",
      n_original = 1L,
      import_time = Sys.time(),
      filter_history = list(),
      active_score = "score"
    )
  )

  h <- .av_estimate_height(obj, count_col = "nonexistent_col")
  expect_equal(h, 400L)
})

test_that(".av_estimate_height returns integer", {
  obj <- new_AlphaVarSet(
    data = dplyr::tibble(
      variant_id = "v1",
      score = 0.5,
      modality = "ATAC"
    ),
    meta = list(
      source_file = "test",
      n_original = 1L,
      import_time = Sys.time(),
      filter_history = list(),
      active_score = "score"
    )
  )

  h <- .av_estimate_height(obj)
  expect_type(h, "integer")
})
