# tests/testthat/test_plot_info.R
# TDD for TASK_14: Plot Metadata Registry & UI Help System

# ===========================================================================
# Registry: av_plot_info
# ===========================================================================

test_that("av_plot_info is a non-empty named list", {
  expect_true(is.list(av_plot_info))
  expect_true(length(av_plot_info) > 0)
  expect_true(!is.null(names(av_plot_info)))
  expect_true(all(nzchar(names(av_plot_info))))
})

test_that("av_plot_info entries have required structure", {
  required_fields <- c("title", "desc", "interpretation")

  for (id in names(av_plot_info)) {
    info <- av_plot_info[[id]]
    expect_true(is.list(info), info = paste("Entry", id, "is not a list"))
    for (field in required_fields) {
      expect_true(
        field %in% names(info),
        info = paste("Entry", id, "missing field:", field)
      )
      expect_true(
        is.character(info[[field]]) && nzchar(info[[field]]),
        info = paste("Entry", id, "field", field, "is empty or not character")
      )
    }
  }
})

test_that("all consolidated plot functions have registry entries", {
  # IDs match the consolidated av_plot_* function names (without the prefix),
  # plus the three annotation sub-types keyed by av_plot_annotation(type=).
  expected_ids <- c(
    "enrichment", "comparison", "distribution", "target",
    "specificity", "priority", "locus", "interval",
    "annotation_region", "annotation_tss", "annotation_custom"
  )

  for (id in expected_ids) {
    expect_true(
      id %in% names(av_plot_info),
      info = paste("Missing registry entry for plot:", id)
    )
  }
})

test_that("multi-style registry entries carry a valid styles vector", {
  multi_style <- c("enrichment", "comparison", "distribution", "target")
  for (id in multi_style) {
    styles <- av_plot_info[[id]]$styles
    expect_true(is.character(styles) && length(styles) > 0,
                info = paste("Entry", id, "missing a styles vector"))
    expect_true(!is.null(names(styles)) && all(nzchar(names(styles))),
                info = paste("Entry", id, "styles must be a named vector"))
  }
})

# ===========================================================================
# Getter: av_get_plot_info()
# ===========================================================================

test_that("av_get_plot_info returns correct entry", {
  info <- av_get_plot_info("volcano")
  expect_true(is.list(info))
  expect_true("title" %in% names(info))
  expect_true("desc" %in% names(info))
  expect_true("interpretation" %in% names(info))
})

test_that("av_get_plot_info returns fallback for unknown ID", {
  info <- av_get_plot_info("nonexistent_plot_xyz")
  expect_true(is.list(info))
  expect_true("title" %in% names(info))
  # Fallback should have a sensible default, not error
  expect_true(nzchar(info$title))
})

test_that("av_get_plot_info does NOT error on NULL or empty string", {
  expect_no_error(av_get_plot_info(NULL))
  expect_no_error(av_get_plot_info(""))
})

# ===========================================================================
# Roxygen generator: av_doc_plot_info()
# ===========================================================================

test_that("av_doc_plot_info returns character vector with @section", {

  result <- av_doc_plot_info("volcano")
  expect_true(is.character(result))
  expect_true(length(result) >= 1)
  expect_true(any(grepl("@section Interpretation:", result)))
})
  
test_that("av_doc_plot_info returns fallback for unknown ID", {
  result <- av_doc_plot_info("nonexistent_plot_xyz")
  expect_true(is.character(result))
  expect_true(any(grepl("@section Interpretation:", result)))
})

# ===========================================================================
# UI wrapper: av_ui_plot_card()
# ===========================================================================

test_that("av_ui_plot_card returns a shiny.tag", {
  skip_if_not_installed("bslib")
  skip_if_not_installed("shiny")

  card <- av_ui_plot_card(
    output_id = "test_plot",
    plot_id = "volcano"
  )
  expect_true(inherits(card, "shiny.tag") || inherits(card, "shiny.tag.list"))
})

test_that("av_ui_plot_card works with unknown plot_id (uses fallback)", {
  skip_if_not_installed("bslib")
  skip_if_not_installed("shiny")

  card <- av_ui_plot_card(
    output_id = "test_plot",
    plot_id = "nonexistent_xyz"
  )
  expect_true(inherits(card, "shiny.tag") || inherits(card, "shiny.tag.list"))
})

test_that("av_ui_plot_card supports custom height", {
  skip_if_not_installed("bslib")
  skip_if_not_installed("shiny")

  card <- av_ui_plot_card(
    output_id = "test_plot",
    plot_id = "volcano",
    height = "600px"
  )
  expect_true(inherits(card, "shiny.tag") || inherits(card, "shiny.tag.list"))
})

test_that("av_ui_plot_card supports plotly output type", {
  skip_if_not_installed("bslib")
  skip_if_not_installed("shiny")
  skip_if_not_installed("plotly")

  card <- av_ui_plot_card(
    output_id = "test_plotly",
    plot_id = "volcano",
    output_type = "plotly"
  )
  expect_true(inherits(card, "shiny.tag") || inherits(card, "shiny.tag.list"))
})

test_that("av_ui_plot_card accepts extra card body content", {
  skip_if_not_installed("bslib")
  skip_if_not_installed("shiny")

  card <- av_ui_plot_card(
    output_id = "test_plot",
    plot_id = "volcano",
    footer = shiny::tags$small("Test footer")
  )
  expect_true(inherits(card, "shiny.tag") || inherits(card, "shiny.tag.list"))
})

# ===========================================================================
# UI helper: av_ui_plot_header()
# ===========================================================================

test_that("av_ui_plot_header returns a shiny.tag", {
  skip_if_not_installed("bslib")
  skip_if_not_installed("shiny")

  header <- av_ui_plot_header("volcano")
  expect_true(inherits(header, "shiny.tag") || inherits(header, "shiny.tag.list"))
})

test_that("av_ui_plot_header works with unknown plot_id (uses fallback)", {
  skip_if_not_installed("bslib")
  skip_if_not_installed("shiny")

  header <- av_ui_plot_header("nonexistent_xyz")
  expect_true(inherits(header, "shiny.tag") || inherits(header, "shiny.tag.list"))
})
