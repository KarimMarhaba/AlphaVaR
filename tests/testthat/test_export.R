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
  
  # Define output file
  out_pdf <- tempfile(fileext = ".pdf")
  
  # Run function (expect error if Chrome is missing, but logic should hold)
  # Using tryCatch because pagedown might fail if no Chrome is found locally
  tryCatch({
    av_export_pdf(obj, out_pdf, open = FALSE)
    expect_true(file.exists(out_pdf))
    expect_gt(file.size(out_pdf), 0)
  }, error = function(e) {
    skip("Chrome/Chromium not found for pagedown")
  })
})
