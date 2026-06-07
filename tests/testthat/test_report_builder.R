# ===========================================================================
# Tests for Report Builder Engine (TASK_24)
# ===========================================================================

# ---------------------------------------------------------------------------
# Helper: create a minimal AlphaVarSet for testing
# ---------------------------------------------------------------------------
.mock_obj <- function(with_enrichment = FALSE) {
  dat <- dplyr::tibble(
    variant_id = paste0("chr1:", 100 + seq_len(20), ":A>T"),
    quantile_score      = runif(20),
    raw_score  = rnorm(20),
    output_type   = rep(c("ATAC", "CAGE"), each = 10),
    gene_name       = rep(paste0("G", 1:5), 4),
    scored_interval     = "chr1:100-200"
  )
  obj <- AlphaVarSet(dat)
  if (with_enrichment) {
    obj <- av_calc_enrichment(obj)
  }
  obj
}


# ===========================================================================
# 1. Block Registry
# ===========================================================================
test_that("av_report_registry returns a named list of blocks", {
  reg <- av_report_registry()

  expect_type(reg, "list")
  expect_true(length(reg) > 0L)
  expect_true(all(nchar(names(reg)) > 0L))
})

test_that("every registry entry has the required schema fields", {
  reg <- av_report_registry()

  for (nm in names(reg)) {
    entry <- reg[[nm]]
    expect_true("type" %in% names(entry),
                info = paste("Missing 'type' in", nm))
    expect_true("function_name" %in% names(entry),
                info = paste("Missing 'function_name' in", nm))
    expect_true("label" %in% names(entry),
                info = paste("Missing 'label' in", nm))
    expect_true("params" %in% names(entry),
                info = paste("Missing 'params' in", nm))
    expect_true("requires_stats" %in% names(entry),
                info = paste("Missing 'requires_stats' in", nm))
  }
})

test_that("registry block types are valid", {
  reg <- av_report_registry()
  valid_types <- c("section", "text", "plot", "table", "composite")

  for (nm in names(reg)) {
    expect_true(reg[[nm]]$type %in% valid_types,
                info = paste("Invalid type in", nm))
  }
})


# ===========================================================================
# 2. AlphaVarReportSpec class
# ===========================================================================
test_that("new_report_spec creates correct class", {
  spec <- AlphaVaR:::new_report_spec("Test", blocks = list())

  expect_s3_class(spec, "AlphaVarReportSpec")
  expect_equal(spec$title, "Test")
  expect_length(spec$blocks, 0L)
})

test_that("validate_report_spec passes on valid spec", {
  spec <- av_report_template_default()
  expect_true(validate_report_spec(spec))
})

test_that("validate_report_spec errors on non-spec object", {
  expect_error(validate_report_spec(list(a = 1)),
               "not an `AlphaVarReportSpec`")
})

test_that("validate_report_spec errors on missing block_id", {
  spec <- AlphaVaR:::new_report_spec("Test",
    blocks = list(list(params = list()))
  )
  expect_error(validate_report_spec(spec), "missing `block_id`")
})

test_that("validate_report_spec errors on invalid block_id", {
  spec <- AlphaVaR:::new_report_spec("Test",
    blocks = list(list(block_id = "nonexistent_block_xyz"))
  )
  expect_error(validate_report_spec(spec), "not in the registry")
})

test_that("validate_report_spec errors on non-list params", {
  spec <- AlphaVaR:::new_report_spec("Test",
    blocks = list(list(block_id = "summary_qc", params = "bad"))
  )
  expect_error(validate_report_spec(spec), "must be a list or NULL")
})


# ===========================================================================
# 3. Print method
# ===========================================================================
test_that("print.AlphaVarReportSpec outputs without error", {
  spec <- av_report_template_default()
  out <- capture.output(print(spec))
  expect_true(any(grepl("AlphaVarReportSpec", out)))
  expect_true(any(grepl("Blocks:", out)))
})


# ===========================================================================
# 4. Console API: av_report_template_default
# ===========================================================================
test_that("av_report_template_default returns a valid spec", {
  spec <- av_report_template_default()

  expect_s3_class(spec, "AlphaVarReportSpec")
  expect_true(validate_report_spec(spec))
  expect_true(length(spec$blocks) > 0L)
})

test_that("default template contains expected block types", {
  spec <- av_report_template_default()
  block_ids <- vapply(spec$blocks, `[[`, character(1), "block_id")

  expect_true("section_header" %in% block_ids)
  expect_true("summary_qc" %in% block_ids)
  expect_true("plot_ecdf" %in% block_ids)
  expect_true("plot_volcano" %in% block_ids)
  expect_true("gene_deep_dive" %in% block_ids)
  expect_true("table_variant_data" %in% block_ids)
})


# ===========================================================================
# 5. Console API: av_report_add_block
# ===========================================================================
test_that("av_report_add_block appends block at end", {
  spec <- AlphaVaR:::new_report_spec("Test", blocks = list(
    list(block_id = "summary_qc")
  ))

  spec2 <- av_report_add_block(spec, "plot_ridges",
                                params = list(group_by = "output_type"))

  expect_length(spec2$blocks, 2L)
  expect_equal(spec2$blocks[[2]]$block_id, "plot_ridges")
  expect_equal(spec2$blocks[[2]]$params$group_by, "output_type")
})

test_that("av_report_add_block inserts at position", {
  spec <- AlphaVaR:::new_report_spec("Test", blocks = list(
    list(block_id = "summary_qc"),
    list(block_id = "plot_ecdf")
  ))

  spec2 <- av_report_add_block(spec, "plot_ridges", position = 2)

  expect_length(spec2$blocks, 3L)
  expect_equal(spec2$blocks[[2]]$block_id, "plot_ridges")
  expect_equal(spec2$blocks[[3]]$block_id, "plot_ecdf")
})

test_that("av_report_add_block errors on invalid block_id", {
  spec <- AlphaVaR:::new_report_spec("Test", blocks = list())
  expect_error(av_report_add_block(spec, "fake_block"),
               "Unknown block_id")
})

test_that("av_report_add_block errors on invalid position", {
  spec <- AlphaVaR:::new_report_spec("Test", blocks = list(
    list(block_id = "summary_qc")
  ))
  expect_error(av_report_add_block(spec, "plot_ridges", position = 5),
               "must be between")
})

test_that("av_report_add_block preserves custom title", {
  spec <- AlphaVaR:::new_report_spec("Test", blocks = list())
  spec <- av_report_add_block(spec, "plot_ridges", title = "My Ridge")

  expect_equal(spec$blocks[[1]]$title, "My Ridge")
})


# ===========================================================================
# 6. Console API: av_report_remove_block
# ===========================================================================
test_that("av_report_remove_block removes correct block", {
  spec <- AlphaVaR:::new_report_spec("Test", blocks = list(
    list(block_id = "summary_qc"),
    list(block_id = "plot_ridges"),
    list(block_id = "plot_ecdf")
  ))

  spec2 <- av_report_remove_block(spec, 2)

  expect_length(spec2$blocks, 2L)
  expect_equal(spec2$blocks[[1]]$block_id, "summary_qc")
  expect_equal(spec2$blocks[[2]]$block_id, "plot_ecdf")
})

test_that("av_report_remove_block errors on invalid position", {
  spec <- AlphaVaR:::new_report_spec("Test", blocks = list(
    list(block_id = "summary_qc")
  ))
  expect_error(av_report_remove_block(spec, 0), "must be between")
  expect_error(av_report_remove_block(spec, 2), "must be between")
})


# ===========================================================================
# 7. Console API: Save / Load YAML roundtrip
# ===========================================================================
test_that("save/load YAML roundtrip preserves spec", {
  skip_if_not_installed("yaml")

  spec <- av_report_template_default()
  tmp <- tempfile(fileext = ".yaml")
  on.exit(unlink(tmp), add = TRUE)

  av_report_save_template(spec, tmp)
  expect_true(file.exists(tmp))

  loaded <- av_report_load_template(tmp)
  expect_s3_class(loaded, "AlphaVarReportSpec")
  expect_equal(loaded$title, spec$title)
  expect_length(loaded$blocks, length(spec$blocks))

  # Verify block_ids match
  orig_ids <- vapply(spec$blocks, `[[`, character(1), "block_id")
  loaded_ids <- vapply(loaded$blocks, `[[`, character(1), "block_id")
  expect_equal(loaded_ids, orig_ids)
})

test_that("av_report_save_template errors on invalid spec", {
  skip_if_not_installed("yaml")
  expect_error(av_report_save_template(list(a = 1), tempfile()),
               "not an `AlphaVarReportSpec`")
})

test_that("av_report_load_template errors on missing file", {
  expect_error(av_report_load_template("/nonexistent/file.yaml"),
               "File not found")
})

test_that("av_report_load_template errors on invalid YAML content", {
  skip_if_not_installed("yaml")

  tmp <- tempfile(fileext = ".yaml")
  on.exit(unlink(tmp), add = TRUE)

  # Write a YAML with an invalid block_id
  yaml::write_yaml(list(
    title = "Bad Template",
    blocks = list(list(block_id = "does_not_exist"))
  ), tmp)

  expect_error(av_report_load_template(tmp), "not in the registry")
})


# ===========================================================================
# 8. Required Stats Check (Hard Error)
# ===========================================================================
test_that(".check_required_stats passes when stats present", {
  obj <- .mock_obj(with_enrichment = TRUE)
  expect_true(
    AlphaVaR:::.check_required_stats(obj, "plot_volcano", "comparisons.enrichment")
  )
})

test_that(".check_required_stats errors when stats missing", {
  obj <- .mock_obj(with_enrichment = FALSE)
  expect_error(
    AlphaVaR:::.check_required_stats(obj, "plot_volcano", "comparisons.enrichment"),
    "requires.*comparisons"
  )
})

test_that(".check_required_stats passes with empty requires_stats", {
  obj <- .mock_obj()
  expect_true(
    AlphaVaR:::.check_required_stats(obj, "summary_qc", character(0))
  )
})


# ===========================================================================
# 9. Rmd Block Generation (internal)
# ===========================================================================
test_that(".render_block_rmd generates section header", {
  reg <- av_report_registry()
  block <- list(block_id = "section_header",
                params = list(title = "My Section", level = 2L))

  rmd <- AlphaVaR:::.render_block_rmd(block, 1, reg)

  expect_true(grepl("## My Section", rmd, fixed = TRUE))
})

test_that(".render_block_rmd generates text markdown", {
  reg <- av_report_registry()
  block <- list(block_id = "text_markdown",
                params = list(content = "Hello **world**"))

  rmd <- AlphaVaR:::.render_block_rmd(block, 1, reg)

  expect_true(grepl("Hello **world**", rmd, fixed = TRUE))
})

test_that(".render_block_rmd generates plot chunk", {
  reg <- av_report_registry()
  block <- list(block_id = "plot_ecdf",
                params = list(abs_score = TRUE))

  rmd <- AlphaVaR:::.render_block_rmd(block, 1, reg)

  expect_true(grepl("av_plot_distribution", rmd))
  expect_true(grepl('style = "ecdf"', rmd, fixed = TRUE))
  expect_true(grepl("fig.height", rmd))
  expect_true(grepl("echo=FALSE", rmd))
})

test_that(".render_block_rmd generates table chunk", {
  reg <- av_report_registry()
  block <- list(block_id = "summary_qc")

  rmd <- AlphaVaR:::.render_block_rmd(block, 1, reg)

  expect_true(grepl("av_overview_summary", rmd))
  expect_true(grepl("DT::datatable", rmd))
})

test_that(".render_block_rmd generates gene_name deep-dive", {
  reg <- av_report_registry()
  block <- list(block_id = "gene_deep_dive",
                params = list(top_n_genes = 3L))

  rmd <- AlphaVaR:::.render_block_rmd(block, 1, reg)

  expect_true(grepl("av_summarize", rmd))
  expect_true(grepl("for.*seq_along", rmd))
  expect_true(grepl("head\\(3\\)", rmd))
})


# ===========================================================================
# 10. Type Detection in av_create_report
# ===========================================================================
test_that("av_create_report detects YAML template", {
  skip_if_not_installed("yaml")
  skip_if_not_installed("rmarkdown")
  skip_if_not_installed("DT")

  if (!rmarkdown::pandoc_available()) {
    skip("Pandoc not available")
  }

  obj <- .mock_obj(with_enrichment = TRUE)

  # Create a minimal spec with just QC
  spec <- AlphaVaR:::new_report_spec("Test", blocks = list(
    list(block_id = "section_header",
         params = list(title = "Test", level = 1L)),
    list(block_id = "summary_qc")
  ))

  tmp_yaml <- tempfile(fileext = ".yaml")
  tmp_html <- tempfile(fileext = ".html")
  on.exit(unlink(c(tmp_yaml, tmp_html)), add = TRUE)

  av_report_save_template(spec, tmp_yaml)

  # This should use modular engine
  out <- av_create_report(obj, output_file = tmp_html,
                          open = FALSE, custom_template = tmp_yaml)

  expect_true(file.exists(tmp_html))
})

test_that("av_create_report accepts spec object directly", {
  skip_if_not_installed("rmarkdown")
  skip_if_not_installed("DT")

  if (!rmarkdown::pandoc_available()) {
    skip("Pandoc not available")
  }

  obj <- .mock_obj(with_enrichment = FALSE)

  # Minimal spec with no stats requirements
  spec <- AlphaVaR:::new_report_spec("Direct Test", blocks = list(
    list(block_id = "summary_qc")
  ))

  tmp_html <- tempfile(fileext = ".html")
  on.exit(unlink(tmp_html), add = TRUE)

  out <- av_create_report(obj, output_file = tmp_html,
                          open = FALSE, custom_template = spec)

  expect_true(file.exists(tmp_html))
})

test_that("av_create_report legacy mode still works", {
  skip_if_not_installed("rmarkdown")
  skip_if_not_installed("DT")
  skip_if_not_installed("plotly")

  if (!rmarkdown::pandoc_available()) {
    skip("Pandoc not available")
  }

  obj <- .mock_obj()
  tmp_html <- tempfile(fileext = ".html")
  on.exit(unlink(tmp_html), add = TRUE)

  # Legacy mode: locate template
  candidates <- c(
    "../../inst/rmd/report_master.Rmd",
    "inst/rmd/report_master.Rmd",
    system.file("rmd", "report_master.Rmd", package = "AlphaVaR")
  )
  valid_paths <- Filter(file.exists, candidates)
  if (length(valid_paths) == 0L) skip("Legacy template not found")

  out <- av_create_report(obj, output_file = tmp_html,
                          open = FALSE, custom_template = valid_paths[1])

  expect_true(file.exists(tmp_html))
})

test_that("modular engine hard-errors on missing stats", {
  skip_if_not_installed("rmarkdown")
  skip_if_not_installed("DT")

  if (!rmarkdown::pandoc_available()) {
    skip("Pandoc not available")
  }

  obj <- .mock_obj(with_enrichment = FALSE)

  # Spec that requires enrichment stats

  spec <- AlphaVaR:::new_report_spec("Test", blocks = list(
    list(block_id = "plot_volcano")
  ))

  tmp_html <- tempfile(fileext = ".html")
  on.exit(unlink(tmp_html), add = TRUE)

  # Should error because enrichment stats are missing
  expect_error(
    av_create_report(obj, output_file = tmp_html,
                     open = FALSE, custom_template = spec),
    "requires"
  )
})
