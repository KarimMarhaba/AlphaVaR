test_that("NULL-path zero-setup: av_create_report(obj) works on fresh obj and HTML contains enrichment content", {
  skip_if_not_installed("rmarkdown")
  skip_if_not_installed("DT")
  skip_if_not_installed("plotly")

  if (!rmarkdown::pandoc_available()) {
    skip("Pandoc not found - skipping report generation test.")
  }

  dat <- dplyr::tibble(
    variant_id      = paste0("chr1:", 100 + seq_len(20), ":A>T"),
    quantile_score  = runif(20),
    raw_score       = rnorm(20),
    output_type     = rep(c("ATAC", "CAGE"), each = 10),
    gene_name       = rep(paste0("G", seq_len(5)), 4),
    scored_interval = "chr1:100-200"
  )
  obj <- AlphaVarSet(dat)

  tmp_file <- tempfile(fileext = ".html")
  on.exit(unlink(tmp_file), add = TRUE)

  out <- av_create_report(obj, output_file = tmp_file, open = FALSE)

  expect_true(file.exists(tmp_file))

  html_text <- paste(readLines(tmp_file, warn = FALSE), collapse = "\n")
  expect_true(
    grepl("Enrichment|enrichment", html_text, ignore.case = TRUE),
    info = "HTML must contain enrichment content, proving auto_compute ran"
  )
})

test_that(".Rmd passthrough: av_create_report with custom_template .Rmd renders the supplied file", {
  skip_if_not_installed("rmarkdown")

  if (!rmarkdown::pandoc_available()) {
    skip("Pandoc not found - skipping .Rmd passthrough test.")
  }

  dat <- dplyr::tibble(
    variant_id     = paste0("chr1:", 100 + seq_len(5), ":A>T"),
    quantile_score = runif(5),
    raw_score      = rnorm(5),
    output_type    = "ATAC",
    gene_name      = paste0("G", seq_len(5))
  )
  obj <- AlphaVarSet(dat)

  rmd_path <- tempfile(fileext = ".Rmd")
  writeLines(c(
    "---",
    "title: Passthrough Test",
    "output: html_document",
    "params:",
    "  obj: NA",
    "  top_n_genes: 3",
    "---",
    "",
    "Passthrough report rendered successfully."
  ), rmd_path)

  tmp_html <- tempfile(fileext = ".html")
  on.exit(unlink(c(rmd_path, tmp_html)), add = TRUE)

  out <- av_create_report(obj, output_file = tmp_html, open = FALSE,
                          custom_template = rmd_path)

  expect_true(file.exists(tmp_html))
})
