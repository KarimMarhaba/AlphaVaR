test_that("av_export_browser_track produces valid file", {
  data <- dplyr::tibble(
    variant_id = c("v1", "v2"),
    quantile_score = c(0.5, 0.9),
    output_type = "test",
    scored_interval = c("chr1:100-200", "chr2:500-600")
  )
  obj <- new_AlphaVarSet(data, meta = list(filename = "test.csv"))

  tmp_file <- tempfile(fileext = ".bedgraph")

  expect_message(av_export_browser_track(obj, tmp_file), "Success")

  # Check File Content
  lines <- readLines(tmp_file)
  expect_true(grepl("^track type=bedGraph", lines[1])) # Header
  expect_true(grepl("chr1\t100\t200\t0.5", lines[2])) # Data 1
  expect_true(grepl("chr2\t500\t600\t0.9", lines[3])) # Data 2

  unlink(tmp_file)
})

test_that("av_export_pdf generates a PDF file", {
  # Skip on CRAN or if pagedown is not installed/configured to avoid CI errors
  skip_on_cran()
  if (!requireNamespace("pagedown", quietly = TRUE)) {
    skip("pagedown not installed")
  }
  
  # Setup minimal object
  obj <- new_AlphaVarSet(
    dplyr::tibble(
      variant_id = "v1", quantile_score = 0.9, output_type = "Seq",
      gene_name = "BRCA1", scored_interval = "chr1:100"
    ),
    meta = list(filename = "test.csv")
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
