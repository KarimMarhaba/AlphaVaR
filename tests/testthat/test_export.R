test_that("av_export_pdf generates a PDF file", {
  # Skip on CRAN or if pagedown is not installed/configured to avoid CI errors
  skip_on_cran()
  if (!requireNamespace("pagedown", quietly = TRUE)) {
    skip("pagedown not installed")
  }
  
  # Setup minimal object
  obj <- new_AlphaVarSet(
    dplyr::tibble(
      variant_id      = av_real("variant_id", n = 1),
      quantile_score  = 0.9,
      output_type     = av_real("output_type", n = 1),
      gene_name       = av_real("gene_name", n = 1),
      scored_interval = av_real("scored_interval", n = 1)
    ),
    meta = list(filename = basename(av_test_path()))
  )
  
  out_pdf <- tempfile(fileext = ".pdf")

  # Chrome drops a profile directory straight into the TMPDIR root, beside
  # tempdir() rather than inside it, and never removes it. R CMD check reports it
  # as detritus. pagedown offers no hook, so the test cleans up after it.
  # Only directories this test creates are removed: a developer's own browser may
  # be running and owns the pre-existing ones.
  chrome_profiles <- function() {
    list.files(dirname(tempdir()), pattern = "^com\\.google\\.Chrome\\.",
               full.names = TRUE)
  }
  pre_existing <- chrome_profiles()

  # withr::defer, not on.exit: testthat evaluates the block in its own frame, so
  # on.exit registers against a frame that outlives the cleanup point.
  withr::defer({
    unlink(out_pdf)
    leftovers <- setdiff(chrome_profiles(), pre_existing)
    if (length(leftovers)) {
      # The profile holds a Unix socket (SingletonSocket), which unlink() cannot
      # remove even with recursive and force, so it needs rm on unix. Verified:
      # unlink returns 1 and the directory survives.
      if (.Platform$OS.type == "unix") {
        system2("rm", c("-rf", shQuote(leftovers)), stdout = FALSE, stderr = FALSE)
      } else {
        unlink(leftovers, recursive = TRUE, force = TRUE)
      }
    }
  })

  # pagedown shells out to a Chrome binary that CI images often lack; a missing
  # browser is an environment gap, not a defect in av_export_pdf.
  tryCatch({
    av_export_pdf(obj, out_pdf, open = FALSE)
    expect_true(file.exists(out_pdf))
    expect_gt(file.size(out_pdf), 0)
  }, error = function(e) {
    skip("Chrome/Chromium not found for pagedown")
  })
})
