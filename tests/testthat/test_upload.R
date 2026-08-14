# tests/testthat/test_upload.R
# TDD for TASK_20: Upload size limit configuration

test_that("av_run_shiny() sets shiny.maxRequestSize option", {
  skip_if_not_installed("mockery")

  # Save current value

  original <- getOption("shiny.maxRequestSize")

  # Mock runApp to avoid actually launching the app
  mockery::stub(av_run_shiny, "shiny::runApp", function(...) invisible(NULL))

  # Run with default (500 MB)
  av_run_shiny()
  expect_equal(
    getOption("shiny.maxRequestSize"),
    original,
    info = "Option must be restored after av_run_shiny() exits"
  )
})

test_that("av_run_shiny() applies custom max_upload_mb inside function", {
  skip_if_not_installed("mockery")

  # We need to capture the option value *during* execution.

  # Mock runApp to record the option value at call time.
  captured_value <- NULL
  mockery::stub(av_run_shiny, "shiny::runApp", function(...) {
    captured_value <<- getOption("shiny.maxRequestSize")
    invisible(NULL)
  })

  av_run_shiny(max_upload_mb = 200)
  expect_equal(captured_value, 200 * 1024^2)
})

test_that("av_run_shiny() uses 500 MB default", {
  skip_if_not_installed("mockery")

  captured_value <- NULL
  mockery::stub(av_run_shiny, "shiny::runApp", function(...) {
    captured_value <<- getOption("shiny.maxRequestSize")
    invisible(NULL)
  })

  av_run_shiny()
  expect_equal(captured_value, 500 * 1024^2)
})

test_that("av_run_shiny() restores original option on exit", {
  skip_if_not_installed("mockery")

  old_val <- 42
  options(shiny.maxRequestSize = old_val)

  mockery::stub(av_run_shiny, "shiny::runApp", function(...) invisible(NULL))

  av_run_shiny(max_upload_mb = 100)

  expect_equal(
    getOption("shiny.maxRequestSize"),
    old_val,
    info = "Original shiny.maxRequestSize must be restored"
  )

  # Cleanup

  options(shiny.maxRequestSize = NULL)
})

test_that("av_run_shiny() restores option even on error", {
  skip_if_not_installed("mockery")

  old_val <- 99

  options(shiny.maxRequestSize = old_val)

  mockery::stub(av_run_shiny, "shiny::runApp", function(...) stop("simulated crash"))

  expect_error(av_run_shiny(max_upload_mb = 300), "simulated crash")

  expect_equal(
    getOption("shiny.maxRequestSize"),
    old_val,
    info = "Option must be restored even after an error"
  )

  # Cleanup
  options(shiny.maxRequestSize = NULL)
})

test_that("av_run_shiny() rejects non-positive max_upload_mb", {
  expect_error(av_run_shiny(max_upload_mb = 0), "max_upload_mb")
  expect_error(av_run_shiny(max_upload_mb = -10), "max_upload_mb")
})

test_that("av_explore() passes max_upload_mb through", {
  skip_if_not_installed("mockery")

  mockery::stub(av_explore, "av_import_csv", function(...) {
    AlphaVarSet(
      data = tibble::tibble(
        variant_id = av_real("variant_id", n = 1),
        quantile_score = 0.5,
        raw_score = 0.5,
        output_type = av_real("output_type", n = 1)
      ),
      meta = list(
        filename = basename(av_test_path()),
        imported_at = Sys.time(),
        active_score = "quantile_score"
      )
    )
  })
  mockery::stub(av_explore, "av_calc_enrichment", function(obj, ...) obj)

  captured_mb <- NULL
  mockery::stub(av_explore, "av_run_shiny", function(obj, max_upload_mb = 500) {
    captured_mb <<- max_upload_mb
    invisible(NULL)
  })

  av_explore("fake.csv", max_upload_mb = 250)
  expect_equal(captured_mb, 250)
})
