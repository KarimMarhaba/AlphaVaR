# tests/testthat/test_help_info.R
# TDD for TASK_miscellaneous_3: DRY Help System (av_help_info registry)

# ===========================================================================
# Registry: av_help_info
# ===========================================================================

test_that("av_help_info is a non-empty named list", {
  expect_true(is.list(av_help_info))
  expect_true(length(av_help_info) > 0)
  expect_true(!is.null(names(av_help_info)))
  expect_true(all(nzchar(names(av_help_info))))
})

test_that("av_help_info entries have required structure", {
  required_fields <- c("title", "desc")

  for (id in names(av_help_info)) {
    info <- av_help_info[[id]]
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

test_that("all expected help IDs are present", {
  expected_ids <- c(
    # Tabs
    "tab_dashboard", "tab_landscape", "tab_prioritization",
    "tab_enrichment", "tab_comparison", "tab_genomic_view",
    "tab_data_explorer", "tab_report",
    # Sidebar elements
    "ui_score_switcher", "ui_filter_builder", "ui_cohort_builder"
  )

  for (id in expected_ids) {
    expect_true(
      id %in% names(av_help_info),
      info = paste("Missing registry entry:", id)
    )
  }
})

# ===========================================================================
# Getter: av_get_help_info()
# ===========================================================================

test_that("av_get_help_info returns correct entry", {
  info <- av_get_help_info("tab_dashboard")
  expect_true(is.list(info))
  expect_true("title" %in% names(info))
  expect_true("desc" %in% names(info))
  expect_equal(info$title, "Dashboard")
})

test_that("av_get_help_info returns fallback for unknown ID", {
  info <- av_get_help_info("nonexistent_help_xyz")
  expect_true(is.list(info))
  expect_true("title" %in% names(info))
  expect_true(nzchar(info$title))
  expect_true(nzchar(info$desc))
})

test_that("av_get_help_info does NOT error on NULL or empty string", {
  expect_no_error(av_get_help_info(NULL))
  expect_no_error(av_get_help_info(""))

  # Both return a sensible fallback
  info_null <- av_get_help_info(NULL)
  expect_true(is.list(info_null))
  expect_true(nzchar(info_null$title))

  info_empty <- av_get_help_info("")
  expect_true(is.list(info_empty))
  expect_true(nzchar(info_empty$title))
})

# ===========================================================================
# Roxygen Generator: av_doc_help_info()
# ===========================================================================

test_that("av_doc_help_info returns character vector with @section", {
  result <- av_doc_help_info("tab_enrichment")
  expect_true(is.character(result))
  expect_true(length(result) >= 1)
  expect_true(any(grepl("@section", result)))
})

test_that("av_doc_help_info returns fallback for unknown ID", {
  result <- av_doc_help_info("nonexistent_help_xyz")
  expect_true(is.character(result))
  expect_true(any(grepl("@section", result)))
})

# ===========================================================================
# UI Helper: av_ui_help_popover()
# ===========================================================================

test_that("av_ui_help_popover returns a shiny.tag", {
  skip_if_not_installed("bslib")
  skip_if_not_installed("shiny")

  popover <- av_ui_help_popover("ui_score_switcher")
  expect_true(inherits(popover, "shiny.tag") || inherits(popover, "shiny.tag.list"))
})

test_that("av_ui_help_popover works with unknown help_id (uses fallback)", {
  skip_if_not_installed("bslib")
  skip_if_not_installed("shiny")

  popover <- av_ui_help_popover("nonexistent_xyz")
  expect_true(inherits(popover, "shiny.tag") || inherits(popover, "shiny.tag.list"))
})

# ===========================================================================
# UI Helper: av_ui_tab_intro()
# ===========================================================================

test_that("av_ui_tab_intro returns a shiny.tag", {
  skip_if_not_installed("shiny")

  intro <- av_ui_tab_intro("tab_dashboard")
  expect_true(inherits(intro, "shiny.tag") || inherits(intro, "shiny.tag.list"))
})

test_that("av_ui_tab_intro works with unknown help_id (uses fallback)", {
  skip_if_not_installed("shiny")

  intro <- av_ui_tab_intro("nonexistent_xyz")
  expect_true(inherits(intro, "shiny.tag") || inherits(intro, "shiny.tag.list"))
})

# ===========================================================================
# Plot titles: No brackets in av_plot_info
# ===========================================================================

test_that("av_plot_info titles contain no parentheses", {
  for (id in names(av_plot_info)) {
    title <- av_plot_info[[id]]$title
    expect_false(
      grepl("\\(", title),
      info = paste("Title for", id, "contains parentheses:", title)
    )
  }
})
