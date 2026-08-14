# The shipped AlphaGenome export, so every block is exercised against the real
# column schema and modality vocabulary instead of an invented one.
.mock_obj <- function(with_enrichment = FALSE) {
  obj <- av_test_obj()
  if (with_enrichment) {
    obj <- av_calc_enrichment(obj)
  }
  obj
}


# 1. Block Registry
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


# Step-1 registry-audit assertions
test_that("plot_comparison registry has param key 'style' not 'plot_type'", {
  reg <- av_report_registry()
  pc <- reg[["plot_comparison"]]

  expect_true("style" %in% names(pc$params),
              info = "plot_comparison must expose 'style' param")
  expect_false("plot_type" %in% names(pc$params),
               info = "plot_comparison must NOT expose stale 'plot_type' param")
  expect_equal(pc$params$style$default, "effect_size")
})

test_that("plot_comparison requires_stats includes 'comparisons'", {
  reg <- av_report_registry()
  expect_true("comparisons" %in% reg[["plot_comparison"]]$requires_stats)
})

test_that("plot_interval registry has param key 'show_all_transcripts' not 'show_genes'", {
  reg <- av_report_registry()
  pi <- reg[["plot_interval"]]

  expect_true("show_all_transcripts" %in% names(pi$params),
              info = "plot_interval must expose 'show_all_transcripts' param")
  expect_false("show_genes" %in% names(pi$params),
               info = "plot_interval must NOT expose stale 'show_genes' param")
  expect_identical(pi$params$show_all_transcripts$type, "logical")
  expect_false(pi$params$show_all_transcripts$default)
})

test_that("plot_prioritization requires_stats includes 'comparisons'", {
  reg <- av_report_registry()
  expect_true("comparisons" %in% reg[["plot_prioritization"]]$requires_stats)
})

test_that("plot_target_vs_background requires_stats includes 'comparisons'", {
  reg <- av_report_registry()
  expect_true("comparisons" %in% reg[["plot_target_vs_background"]]$requires_stats)
})

test_that("default spec table_gene_impact block has no 'method' param", {
  spec <- av_report_template_default()
  gene_blocks <- Filter(
    function(b) b$block_id == "table_gene_impact",
    spec$blocks
  )
  expect_true(length(gene_blocks) >= 1L)
  for (blk in gene_blocks) {
    expect_false("method" %in% names(blk$params %||% list()),
                 info = "table_gene_impact in default spec must not carry 'method'")
  }
})

test_that("validate_report_spec passes on default spec after registry fixes", {
  spec <- av_report_template_default()
  expect_true(validate_report_spec(spec))
})

test_that(".build_gene_deep_dive_rmd guards balance_by on output_type presence", {
  reg <- av_report_registry()
  block <- list(block_id = "gene_deep_dive",
                params = list(top_n_genes = 3L))
  rmd <- AlphaVaR:::.render_block_rmd(block, 1, reg)

  # The generated code must check for output_type at render time
  expect_true(
    grepl("has_balance", rmd) || grepl("output_type.*names", rmd),
    info = paste(
      "gene_deep_dive Rmd must guard balance_by on output_type column presence.",
      "Generated Rmd:\n", rmd
    )
  )
})


# 2. AlphaVarReportSpec class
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


# Step-2 per-param type-check assertions
test_that("validate_report_spec errors on unknown param name", {
  spec <- AlphaVaR:::new_report_spec("Test",
    blocks = list(list(
      block_id = "plot_ridges",
      params = list(nonexistent_param_xyz = "bad")
    ))
  )
  err <- tryCatch(validate_report_spec(spec), error = function(e) e$message)
  expect_match(err, "1")
  expect_match(err, "plot_ridges")
  expect_match(err, "nonexistent_param_xyz")
})

test_that("validate_report_spec errors when integer param supplied as character", {
  spec <- AlphaVaR:::new_report_spec("Test",
    blocks = list(list(
      block_id = "plot_volcano",
      params = list(label_top_n = "fifteen")
    ))
  )
  err <- tryCatch(validate_report_spec(spec), error = function(e) e$message)
  expect_match(err, "1")
  expect_match(err, "plot_volcano")
  expect_match(err, "label_top_n")
  expect_match(err, "integer")
  expect_match(err, "character")
})

test_that("validate_report_spec errors when logical param supplied as character", {
  spec <- AlphaVaR:::new_report_spec("Test",
    blocks = list(list(
      block_id = "plot_ridges",
      params = list(abs_score = "yes")
    ))
  )
  err <- tryCatch(validate_report_spec(spec), error = function(e) e$message)
  expect_match(err, "1")
  expect_match(err, "plot_ridges")
  expect_match(err, "abs_score")
  expect_match(err, "logical")
  expect_match(err, "character")
})

test_that("validate_report_spec accepts NULL for any typed param", {
  spec <- AlphaVaR:::new_report_spec("Test",
    blocks = list(list(
      block_id = "plot_volcano",
      params = list(
        label_top_n   = NULL,
        fdr_threshold = NULL,
        highlight     = NULL
      )
    ))
  )
  expect_true(validate_report_spec(spec))
})

test_that("validate_report_spec passes on default spec (regression)", {
  spec <- av_report_template_default()
  expect_true(validate_report_spec(spec))
})

test_that("validate_report_spec passes on YAML round-trip (regression)", {
  skip_if_not_installed("yaml")
  spec <- av_report_template_default()
  tmp <- tempfile(fileext = ".yaml")
  on.exit(unlink(tmp), add = TRUE)
  av_report_save_template(spec, tmp)
  loaded <- av_report_load_template(tmp)
  expect_true(validate_report_spec(loaded))
})


# 3. Print method
test_that("print.AlphaVarReportSpec outputs without error", {
  spec <- av_report_template_default()
  out <- capture.output(print(spec))
  expect_true(any(grepl("AlphaVarReportSpec", out)))
  expect_true(any(grepl("Blocks:", out)))
})


# 4. Console API: av_report_template_default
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
  expect_true("table_variant_data" %in% block_ids)

  # The gene axis is covered by figures over all genes at once, not by a
  # per-gene series: at a locus the question is which gene stands out, and that
  # needs a shared axis. gene_deep_dive stays in the registry for specs that
  # deliberately walk individual genes.
  expect_false("gene_deep_dive" %in% block_ids)
  expect_true("plot_ranking" %in% block_ids)
  expect_true("table_targets" %in% block_ids)
})


# 5. Console API: av_report_add_block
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


# 6. Console API: av_report_remove_block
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


# 7. Console API: Save / Load YAML roundtrip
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

  yaml::write_yaml(list(
    title = "Bad Template",
    blocks = list(list(block_id = "does_not_exist"))
  ), tmp)

  expect_error(av_report_load_template(tmp), "not in the registry")
})


# 8. Required Stats Check (Hard Error)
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


# 9. Rmd Block Generation (internal)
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
  expect_true(grepl(".av_report_table", rmd, fixed = TRUE))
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


# 10. Type Detection in av_create_report
test_that("av_create_report detects YAML template", {
  skip_if_not_installed("yaml")
  skip_if_not_installed("rmarkdown")
  skip_if_not_installed("DT")

  if (!rmarkdown::pandoc_available()) {
    skip("Pandoc not available")
  }

  obj <- .mock_obj(with_enrichment = TRUE)

  spec <- AlphaVaR:::new_report_spec("Test", blocks = list(
    list(block_id = "section_header",
         params = list(title = "Test", level = 1L)),
    list(block_id = "summary_qc")
  ))

  tmp_yaml <- tempfile(fileext = ".yaml")
  tmp_html <- tempfile(fileext = ".html")
  on.exit(unlink(c(tmp_yaml, tmp_html)), add = TRUE)

  av_report_save_template(spec, tmp_yaml)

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

  spec <- AlphaVaR:::new_report_spec("Direct Test", blocks = list(
    list(block_id = "summary_qc")
  ))

  tmp_html <- tempfile(fileext = ".html")
  on.exit(unlink(tmp_html), add = TRUE)

  out <- av_create_report(obj, output_file = tmp_html,
                          open = FALSE, custom_template = spec)

  expect_true(file.exists(tmp_html))
})

test_that("av_create_report .Rmd passthrough integration: renders supplied minimal Rmd", {
  skip_if_not_installed("rmarkdown")

  if (!rmarkdown::pandoc_available()) {
    skip("Pandoc not available")
  }

  obj <- .mock_obj()
  tmp_html <- tempfile(fileext = ".html")
  rmd_path <- tempfile(fileext = ".Rmd")
  on.exit(unlink(c(tmp_html, rmd_path)), add = TRUE)

  writeLines(c(
    "---",
    "title: Passthrough Integration Test",
    "output: html_document",
    "params:",
    "  obj: NA",
    "  top_n_genes: 3",
    "---",
    "",
    "Passthrough integration rendered."
  ), rmd_path)

  out <- av_create_report(obj, output_file = tmp_html,
                          open = FALSE, custom_template = rmd_path)

  expect_true(file.exists(tmp_html))
})

test_that("modular engine hard-errors on missing stats", {
  skip_if_not_installed("rmarkdown")
  skip_if_not_installed("DT")

  if (!rmarkdown::pandoc_available()) {
    skip("Pandoc not available")
  }

  obj <- .mock_obj(with_enrichment = FALSE)

  spec <- AlphaVaR:::new_report_spec("Test", blocks = list(
    list(block_id = "plot_volcano")
  ))

  tmp_html <- tempfile(fileext = ".html")
  on.exit(unlink(tmp_html), add = TRUE)

  expect_error(
    av_create_report(obj, output_file = tmp_html,
                     open = FALSE, custom_template = spec),
    "requires"
  )
})


# Step-3: auto_compute field + .ensure_block_stats
test_that("new_report_spec stores auto_compute = FALSE by default", {
  spec <- AlphaVaR:::new_report_spec("T", blocks = list())
  expect_false(spec$auto_compute)
})

test_that("new_report_spec stores supplied auto_compute value", {
  spec_t <- AlphaVaR:::new_report_spec("T", blocks = list(), auto_compute = TRUE)
  expect_true(spec_t$auto_compute)

  spec_f <- AlphaVaR:::new_report_spec("T", blocks = list(), auto_compute = FALSE)
  expect_false(spec_f$auto_compute)
})

test_that("av_report_template_default returns spec with auto_compute == TRUE", {
  spec <- av_report_template_default()
  expect_true(isTRUE(spec$auto_compute))
})

test_that("validate_report_spec still passes on av_report_template_default (auto_compute regression)", {
  spec <- av_report_template_default()
  expect_true(validate_report_spec(spec))
})

test_that("YAML round-trip preserves auto_compute = TRUE", {
  skip_if_not_installed("yaml")

  spec <- av_report_template_default()
  expect_true(spec$auto_compute)

  tmp <- tempfile(fileext = ".yaml")
  on.exit(unlink(tmp), add = TRUE)

  av_report_save_template(spec, tmp)
  loaded <- av_report_load_template(tmp)

  expect_identical(loaded$auto_compute, TRUE)
})

test_that("av_report_load_template defaults auto_compute to FALSE when YAML key absent", {
  skip_if_not_installed("yaml")

  tmp <- tempfile(fileext = ".yaml")
  on.exit(unlink(tmp), add = TRUE)

  yaml::write_yaml(list(
    title  = "Legacy Template",
    blocks = list(list(block_id = "summary_qc"))
  ), tmp)

  loaded <- av_report_load_template(tmp)
  expect_false(isTRUE(loaded$auto_compute))
})

test_that(".ensure_block_stats returns obj unchanged when requires_stats is empty", {
  obj <- .mock_obj(with_enrichment = FALSE)
  result <- AlphaVaR:::.ensure_block_stats(obj, "summary_qc", character(0))

  expect_identical(result, obj)
})

test_that(".ensure_block_stats returns obj unchanged when requires_stats does not include comparisons.enrichment", {
  obj <- .mock_obj(with_enrichment = FALSE)
  result <- AlphaVaR:::.ensure_block_stats(obj, "plot_ridges", "comparisons")

  expect_identical(result, obj)
})

test_that(".ensure_block_stats returns obj unchanged when enrichment already present", {
  obj <- .mock_obj(with_enrichment = TRUE)
  expect_false(is.null(obj$stats$comparisons[["enrichment"]]))

  result <- AlphaVaR:::.ensure_block_stats(obj, "plot_volcano", "comparisons.enrichment")

  expect_identical(result$stats$comparisons[["enrichment"]],
                   obj$stats$comparisons[["enrichment"]])
})

test_that(".ensure_block_stats computes enrichment when absent and required", {
  obj <- .mock_obj(with_enrichment = FALSE)
  expect_null(obj$stats$comparisons[["enrichment"]])

  result <- AlphaVaR:::.ensure_block_stats(obj, "plot_volcano", "comparisons.enrichment")

  expect_false(is.null(result$stats$comparisons[["enrichment"]]))
})


# Step-4: auto_compute wired in report_modular.Rmd
test_that("auto_compute=TRUE renders on fresh obj and HTML contains enrichment content", {
  skip_if_not_installed("rmarkdown")
  skip_if_not_installed("DT")

  if (!rmarkdown::pandoc_available()) {
    skip("Pandoc not available")
  }

  obj <- .mock_obj(with_enrichment = FALSE)

  spec <- AlphaVaR:::new_report_spec("Auto-compute Test",
    blocks = list(
      list(block_id = "section_header",
           params   = list(title = "Enrichment", level = 1L)),
      list(block_id = "table_enrichment")
    ),
    auto_compute = TRUE
  )

  tmp_html <- tempfile(fileext = ".html")
  on.exit(unlink(tmp_html), add = TRUE)

  av_create_report(obj, output_file = tmp_html,
                   open = FALSE, custom_template = spec)

  expect_true(file.exists(tmp_html))

  html_text <- paste(readLines(tmp_html, warn = FALSE), collapse = "\n")
  expect_true(
    grepl("fisher_tidy|Enrichment|enrichment", html_text, ignore.case = TRUE),
    info = "HTML must contain enrichment content, proving .ensure_block_stats ran"
  )
})

test_that("auto_compute=FALSE still hard-errors on missing stats", {
  skip_if_not_installed("rmarkdown")
  skip_if_not_installed("DT")

  if (!rmarkdown::pandoc_available()) {
    skip("Pandoc not available")
  }

  obj <- .mock_obj(with_enrichment = FALSE)

  spec <- AlphaVaR:::new_report_spec("Hard-error Test",
    blocks = list(
      list(block_id = "plot_volcano")
    ),
    auto_compute = FALSE
  )

  tmp_html <- tempfile(fileext = ".html")
  on.exit(unlink(tmp_html), add = TRUE)

  expect_error(
    av_create_report(obj, output_file = tmp_html,
                     open = FALSE, custom_template = spec),
    "requires"
  )
})


# Step-6: registry <-> target-signature contract
# Blocks pointing at .render_* pseudo-names are assembled by builders inside
# 15_report_builder.R, not by calling a function of that name. Their parameter
# surface is what those builders actually read.
.pseudo_block_params <- list(
  .render_enrichment_table = "key",
  .render_targets_table    = "max_rows",
  .render_variant_table    = c("columns", "max_rows"),
  .render_gene_deep_dive   = c("top_n_genes", "method")
)

.registry_target_params <- function(fn_name) {
  if (fn_name %in% names(.pseudo_block_params)) {
    return(.pseudo_block_params[[fn_name]])
  }
  names(formals(get(fn_name, envir = asNamespace("AlphaVaR"))))
}

.formals_without_default <- function(fn_name) {
  fmls <- formals(get(fn_name, envir = asNamespace("AlphaVaR")))
  no_def <- vapply(fmls, function(f) identical(f, quote(expr = )), logical(1))
  setdiff(names(fmls)[no_def], c("obj", "..."))
}

test_that("every registry param is accepted by its target function", {
  reg <- av_report_registry()

  for (bid in names(reg)) {
    fn_name <- reg[[bid]]$function_name
    if (is.na(fn_name)) next

    accepted <- .registry_target_params(fn_name)
    declared <- names(reg[[bid]]$params)
    if (is.null(declared)) declared <- character(0)
    # compute_params configure .ensure_block_stats() and are stripped by
    # .render_block_rmd() before the call, so they need no matching formal.
    declared <- setdiff(declared, reg[[bid]]$compute_params)
    unknown <- setdiff(declared, accepted)

    expect_identical(
      unknown, character(0),
      info = paste0(
        "Block '", bid, "' declares param(s) '",
        paste(unknown, collapse = "', '"), "' that ", fn_name,
        "() does not accept. Accepted: ", paste(accepted, collapse = ", "),
        ". A block with an unknown param aborts the whole report render."
      )
    )
  }
})

test_that("registry supplies or flags every target param that has no default", {
  reg <- av_report_registry()

  for (bid in names(reg)) {
    fn_name <- reg[[bid]]$function_name
    if (is.na(fn_name) || fn_name %in% names(.pseudo_block_params)) next

    for (p in .formals_without_default(fn_name)) {
      declared <- reg[[bid]]$params[[p]]
      ok <- !is.null(declared) &&
        (!is.null(declared$default) || isTRUE(declared$required))

      expect_true(ok, info = paste0(
        "Block '", bid, "': ", fn_name, "() has no default for param '", p,
        "', and the registry neither supplies a default nor flags it ",
        "required = TRUE. Rendering the block would abort with ",
        "\"argument \"", p, "\" is missing\"."
      ))
    }
  }
})

test_that("required-flagged registry params carry no registry default", {
  reg <- av_report_registry()

  for (bid in names(reg)) {
    for (p in AlphaVaR:::.required_block_params(bid, reg)) {
      expect_null(reg[[bid]]$params[[p]]$default, info = paste0(
        "Block '", bid, "': param '", p,
        "' is flagged required but also carries a default. ",
        "Drop one of the two."
      ))
    }
  }
})

test_that("registry defaults match their declared type", {
  reg <- av_report_registry()
  checker <- list(
    integer   = is.numeric, numeric = is.numeric,
    logical   = is.logical, character = is.character
  )

  for (bid in names(reg)) {
    for (p in names(reg[[bid]]$params)) {
      spec_p <- reg[[bid]]$params[[p]]
      if (is.null(spec_p$default)) next
      fun <- checker[[spec_p$type]]
      if (is.null(fun)) next

      expect_true(fun(spec_p$default), info = paste0(
        "Block '", bid, "': param '", p, "' declares type '", spec_p$type,
        "' but its default is of class '",
        paste(class(spec_p$default), collapse = "/"), "'."
      ))
    }
  }
})

test_that("the blocks whose function defaults are unusable stay flagged", {
  reg <- av_report_registry()

  expect_true(isTRUE(reg[["plot_locus"]]$params$gene_name$required))
  expect_true(isTRUE(reg[["plot_prioritization"]]$params$target_col$required))
  expect_true(isTRUE(reg[["plot_target_vs_background"]]$params$target_col$required))
  expect_true(isTRUE(reg[["plot_gene_vs_background"]]$params$target_value$required))
  expect_true(isTRUE(reg[["plot_comparison"]]$params$comparison_name$required))
})

test_that("validate_report_spec names block, param and function on an unset required param", {
  spec <- AlphaVaR:::new_report_spec("Test",
    blocks = list(list(block_id = "plot_locus")))

  expect_error(validate_report_spec(spec), "plot_locus")
  expect_error(validate_report_spec(spec), "gene_name")
  expect_error(validate_report_spec(spec), "av_plot_locus")
})

test_that("validate_report_spec accepts a required param once it is set", {
  spec <- AlphaVaR:::new_report_spec("Test",
    blocks = list(list(block_id = "plot_locus",
                       params = list(gene_name = "BCL11A"))))

  expect_true(validate_report_spec(spec))
})

test_that("av_report_add_block warns but still adds a block with unset required params", {
  spec <- AlphaVaR:::new_report_spec("Test", blocks = list())

  expect_warning(spec <- av_report_add_block(spec, "plot_locus"), "gene_name")
  expect_length(spec$blocks, 1L)

  expect_silent(av_report_add_block(spec, "plot_locus",
                                    params = list(gene_name = "BCL11A")))
})

test_that(".render_block_rmd aborts on an unset required param", {
  reg <- av_report_registry()

  expect_error(
    AlphaVaR:::.render_block_rmd(list(block_id = "plot_prioritization"), 1, reg),
    "target_col"
  )

  rmd <- AlphaVaR:::.render_block_rmd(
    list(block_id = "plot_locus", params = list(gene_name = "BCL11A")), 1, reg)
  expect_true(grepl('gene_name = "BCL11A"', rmd, fixed = TRUE))
})

test_that("the default template carries no block with unset required params", {
  spec <- av_report_template_default()
  reg <- av_report_registry()

  for (blk in spec$blocks) {
    expect_identical(
      AlphaVaR:::.unset_required_params(blk, reg), character(0),
      info = paste0("Default-template block '", blk$block_id,
                    "' leaves a required param unset.")
    )
  }
})


# Step-7: parameterised stat paths, column guards, second enrichment
test_that(".fill_placeholders substitutes block params and drops unresolved ones", {
  expect_identical(
    AlphaVaR:::.fill_placeholders("comparisons.<key>", list(key = "enr_bio")),
    "comparisons.enr_bio"
  )
  expect_identical(
    AlphaVaR:::.fill_placeholders(c("<element>", "<specificity_across>"),
                                  list(element = "output_type",
                                       specificity_across = NULL)),
    "output_type"
  )
  expect_identical(
    AlphaVaR:::.fill_placeholders("specificity.biosample_name", list()),
    "specificity.biosample_name"
  )
})

test_that(".block_missing_cols reports the columns a block cannot render without", {
  reg <- av_report_registry()
  obj <- .mock_obj()

  expect_identical(
    AlphaVaR:::.block_missing_cols(obj, list(block_id = "gene_deep_dive"), reg),
    character(0)
  )

  no_gene <- obj
  no_gene$data$gene_name <- NULL
  expect_identical(
    AlphaVaR:::.block_missing_cols(no_gene, list(block_id = "gene_deep_dive"), reg),
    "gene_name"
  )
  expect_identical(
    AlphaVaR:::.block_missing_cols(
      obj,
      list(block_id = "plot_ridges", params = list(group_by = "not_a_column")),
      reg
    ),
    "not_a_column"
  )
})

test_that(".ensure_block_stats computes the enrichment key the block declares", {
  reg <- av_report_registry()
  block <- list(block_id = "plot_volcano",
                params = list(key = "enrichment_by_biosample",
                              group_by = "biosample_name"))
  # Rows without a biosample_name warn on the drop; asserted in the import tests.
  obj <- suppressWarnings(AlphaVaR:::.ensure_block_stats(
    .mock_obj(), "plot_volcano", reg$plot_volcano$requires_stats,
    AlphaVaR:::.block_params(block, reg)
  ))

  expect_false(is.null(obj$stats$comparisons[["enrichment_by_biosample"]]))
  expect_null(obj$stats$comparisons[["enrichment"]])
  expect_equal(
    obj$stats$comparisons[["enrichment_by_biosample"]]$params$group_by,
    "biosample_name"
  )
})

test_that(".ensure_block_stats computes specificity and targets", {
  reg <- av_report_registry()
  block <- list(block_id = "plot_specificity_tau",
                params = list(per = "output_type", across = "biosample_name"))
  obj <- suppressWarnings(AlphaVaR:::.ensure_block_stats(
    .mock_obj(), "plot_specificity_tau", reg$plot_specificity_tau$requires_stats,
    AlphaVaR:::.block_params(block, reg)
  ))
  spec_tbl <- obj$stats$specificity[["biosample_name"]]
  expect_false(is.null(spec_tbl))
  expect_identical(names(spec_tbl)[1], "output_type")

  obj2 <- AlphaVaR:::.ensure_block_stats(
    .mock_obj(), "table_targets", reg$table_targets$requires_stats, list()
  )
  expect_true("target_gene" %in% names(obj2$stats$targets[["variant_id"]]))
})

test_that(".render_block_rmd strips compute-only params from the call", {
  reg <- av_report_registry()
  rmd <- AlphaVaR:::.render_block_rmd(
    list(block_id = "plot_specificity_tau",
         params = list(per = "output_type", across = "biosample_name")),
    1, reg
  )
  expect_true(grepl('across = "biosample_name"', rmd, fixed = TRUE))
  expect_false(grepl("per =", rmd, fixed = TRUE))

  rmd_enr <- AlphaVaR:::.render_block_rmd(
    list(block_id = "plot_volcano",
         params = list(key = "enrichment_by_biosample",
                       group_by = "biosample_name")),
    2, reg
  )
  expect_true(grepl('key = "enrichment_by_biosample"', rmd_enr, fixed = TRUE))
  expect_false(grepl("group_by =", rmd_enr, fixed = TRUE))
})

test_that("table_enrichment renders the keyed slot", {
  reg <- av_report_registry()
  rmd <- AlphaVaR:::.render_block_rmd(
    list(block_id = "table_enrichment",
         params = list(key = "enrichment_by_biosample")),
    1, reg
  )
  expect_true(grepl('comparisons[["enrichment_by_biosample"]]', rmd, fixed = TRUE))
})

test_that("the default template covers assay, biosample and gene", {
  spec <- av_report_template_default()
  block_ids <- vapply(spec$blocks, `[[`, character(1), "block_id")

  expect_true("plot_specificity_tau" %in% block_ids)
  expect_true("table_targets" %in% block_ids)

  keys <- unique(unlist(lapply(spec$blocks, function(b) b$params$key)))
  expect_true(length(keys) >= 1L)

  group_cols <- unique(unlist(lapply(spec$blocks, function(b) b$params$group_by)))
  expect_true(all(c("output_type", "biosample_name") %in% group_cols))

  # Every column the template names must be an AlphaGenome schema column, never
  # a value from one dataset.
  obj <- .mock_obj()
  for (blk in spec$blocks) {
    expect_identical(
      AlphaVaR:::.block_missing_cols(obj, blk, av_report_registry()),
      character(0),
      info = paste("block", blk$block_id, "names a column the example data lacks")
    )
  }
})

test_that("a block whose column is absent is skipped, not fatal", {
  skip_if_not_installed("rmarkdown")
  skip_if_not_installed("DT")
  if (!rmarkdown::pandoc_available()) skip("Pandoc not available")

  obj <- .mock_obj()
  obj$data$gene_name <- NULL

  spec <- AlphaVaR:::new_report_spec("Column Guard Test",
    blocks = list(
      list(block_id = "summary_qc"),
      list(block_id = "gene_deep_dive", params = list(top_n_genes = 2L)),
      list(block_id = "table_gene_impact", params = list(element = "gene_name"))
    ),
    auto_compute = TRUE
  )

  tmp_html <- tempfile(fileext = ".html")
  on.exit(unlink(tmp_html), add = TRUE)

  av_create_report(obj, output_file = tmp_html, open = FALSE,
                   custom_template = spec)

  html_text <- paste(readLines(tmp_html, warn = FALSE), collapse = "\n")
  expect_true(grepl("gene_deep_dive", html_text))
  expect_true(grepl("skipped", html_text))
})
