# tests/testthat/test_cohort_builder.R
# Tests for av_tag_cohort()

# Helper: create a minimal multi-output_type AlphaVarSet
make_cohort_obj <- function() {
  data <- tibble::tibble(
    variant_id = c("v1", "v1", "v2", "v2", "v3", "v3"),
    output_type   = c("ATAC", "RNAseq", "ATAC", "RNAseq", "ATAC", "RNAseq"),
    quantile_score      = c(0.9, 0.5, 0.4, 0.8, 0.7, 0.6)
  )
  obj <- new_AlphaVarSet(data, meta = list(source = "test"))
  obj
}

# ─────────────────────────────────────────────────────────────────────────────
# PART A: Input validation
# ─────────────────────────────────────────────────────────────────────────────

test_that("av_tag_cohort errors on empty cohort name", {
  obj <- make_cohort_obj()
  filtered <- obj
  expect_error(
    av_tag_cohort(obj, filtered, cohort_name = "  "),
    "must not be empty"
  )
  expect_error(
    av_tag_cohort(obj, filtered, cohort_name = ""),
    "must not be empty"
  )
})

test_that("av_tag_cohort trims whitespace from cohort name", {
  obj      <- make_cohort_obj()
  filtered <- obj  # tag all rows
  result   <- av_tag_cohort(obj, filtered, cohort_name = "  Brain  ")
  expect_true("Brain" %in% result$data[["custom_cohort"]])
  expect_false(any(result$data[["custom_cohort"]] == "  Brain  "))
})

# ─────────────────────────────────────────────────────────────────────────────
# PART B: scope = "variants"
# ─────────────────────────────────────────────────────────────────────────────

test_that("scope='variants' tags all rows of matched variant_ids", {
  obj      <- make_cohort_obj()
  # Filter: only v1 ATAC rows
  filtered <- obj
  filtered$data <- obj$data[obj$data$variant_id == "v1" &
                               obj$data$output_type  == "ATAC", ]

  result <- av_tag_cohort(obj, filtered, "CohortA", scope = "variants")

  # Both v1 rows (ATAC + RNAseq) should be tagged
  v1_rows <- result$data[result$data$variant_id == "v1", ]
  expect_true(all(v1_rows$custom_cohort == "CohortA"))

  # v2 and v3 remain Unassigned
  others <- result$data[result$data$variant_id != "v1", ]
  expect_true(all(others$custom_cohort == "Unassigned"))
})

test_that("scope='variants' initialises custom_cohort column if absent", {
  obj <- make_cohort_obj()
  expect_false("custom_cohort" %in% names(obj$data))
  filtered <- obj
  result <- av_tag_cohort(obj, filtered, "All", scope = "variants")
  expect_true("custom_cohort" %in% names(result$data))
})

# ─────────────────────────────────────────────────────────────────────────────
# PART C: scope = "rows"
# ─────────────────────────────────────────────────────────────────────────────

test_that("scope='rows' tags only exact matching rows", {
  obj      <- make_cohort_obj()
  # Only v1-ATAC row
  filtered <- obj
  filtered$data <- obj$data[obj$data$variant_id == "v1" &
                               obj$data$output_type  == "ATAC", ]

  result <- av_tag_cohort(obj, filtered, "CohortB", scope = "rows")

  v1_atac <- result$data[result$data$variant_id == "v1" &
                            result$data$output_type  == "ATAC", ]
  v1_rna  <- result$data[result$data$variant_id == "v1" &
                            result$data$output_type  == "RNAseq", ]

  expect_equal(v1_atac$custom_cohort, "CohortB")
  expect_equal(v1_rna$custom_cohort,  "Unassigned")
})

# ─────────────────────────────────────────────────────────────────────────────
# PART D: Overwrite tracking
# ─────────────────────────────────────────────────────────────────────────────

test_that("overwrite count is 0 when tagging fresh background rows", {
  obj      <- make_cohort_obj()
  filtered <- obj
  filtered$data <- obj$data[obj$data$variant_id == "v1", ]
  result <- av_tag_cohort(obj, filtered, "CohortA", scope = "variants")
  expect_equal(attr(result, "cohort_overwrite_count"), 0L)
})

test_that("overwrite count > 0 when reassigning already-tagged rows", {
  obj      <- make_cohort_obj()
  # Tag all as CohortA first
  filtered_all <- obj
  obj <- av_tag_cohort(obj, filtered_all, "CohortA", scope = "variants")

  # Now re-tag v1 as CohortB — should overwrite 2 rows
  filtered_v1 <- obj
  filtered_v1$data <- obj$data[obj$data$variant_id == "v1", ]
  result <- av_tag_cohort(obj, filtered_v1, "CohortB", scope = "variants")

  expect_gt(attr(result, "cohort_overwrite_count"), 0L)
})

# ─────────────────────────────────────────────────────────────────────────────
# PART E: Side effects
# ─────────────────────────────────────────────────────────────────────────────

test_that("av_tag_cohort clears only $stats$comparisons, preserves other stats", {
  obj <- make_cohort_obj()
  obj$stats <- list(
    comparisons = list(enrichment = "stale"),
    pleiotropy  = "preserved",
    evidence    = "preserved"
  )
  filtered <- obj
  result <- av_tag_cohort(obj, filtered, "Test", scope = "variants")
  expect_null(result$stats$comparisons)
  expect_equal(result$stats$pleiotropy, "preserved")
  expect_equal(result$stats$evidence,   "preserved")
})

test_that("av_tag_cohort appends to filter_history", {
  obj <- make_cohort_obj()
  expect_null(obj$meta$filter_history)
  filtered <- obj
  result <- av_tag_cohort(obj, filtered, "Test", scope = "variants")
  expect_length(result$meta$filter_history, 1L)
  expect_true(grepl("Tagged", result$meta$filter_history[[1]]$description))
})

test_that("custom_cohort column is character type", {
  obj      <- make_cohort_obj()
  filtered <- obj
  result   <- av_tag_cohort(obj, filtered, "Test", scope = "variants")
  expect_type(result$data[["custom_cohort"]], "character")
})

# ─────────────────────────────────────────────────────────────────────────────
# PART F: Integration with av_compare_groups
# ─────────────────────────────────────────────────────────────────────────────

test_that("custom_cohort column is usable in av_compare_groups", {
  obj      <- make_cohort_obj()
  # Tag v1 as CohortA, v2 as CohortB, v3 stays Unassigned
  f1 <- obj; f1$data <- obj$data[obj$data$variant_id == "v1", ]
  obj <- av_tag_cohort(obj, f1, "CohortA", scope = "variants")
  f2 <- obj; f2$data <- obj$data[obj$data$variant_id == "v2", ]
  obj <- av_tag_cohort(obj, f2, "CohortB", scope = "variants")

  expect_true("custom_cohort" %in% names(obj$data))
  expect_equal(sort(unique(obj$data$custom_cohort)),
               sort(c("CohortA", "CohortB", "Unassigned")))

  # Should run without error
  result <- av_compare_groups(obj,
    group_by   = "custom_cohort",
    compare_by = "output_type",
    min_n      = 1
  )
  expect_s3_class(result, "AlphaVarSet")
})
