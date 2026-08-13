# tests/testthat/test_cohort_builder.R
# Tests for av_tag_cohort()

# Two real variants (the example locus carries two alt alleles) x two real
# modalities. Two rows per variant keep scope="variants" and scope="rows"
# observably different, which is what every test below turns on.
make_cohort_obj <- function() {
  av_test_fixture(
    modalities  = c("ATAC", "RNA_SEQ"),
    n_per_group = 1L,
    scores      = c(0.9, 0.5, 0.4, 0.8),
    variants    = av_real("variant_id")
  )
}

# PART A: Input validation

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
  # Cohort names are free user labels, not AlphaGenome vocabulary.
  result   <- av_tag_cohort(obj, filtered, cohort_name = "  Erythroid  ")
  expect_true("Erythroid" %in% result$data[["custom_cohort"]])
  expect_false(any(result$data[["custom_cohort"]] == "  Erythroid  "))
})

# PART B: scope = "variants"

test_that("scope='variants' tags all rows of matched variant_ids", {
  obj      <- make_cohort_obj()
  ids      <- av_real("variant_id")
  # Filter: only the ATAC rows of the first variant
  filtered <- obj
  filtered$data <- obj$data[obj$data$variant_id == ids[1] &
                               obj$data$output_type  == "ATAC", ]

  result <- av_tag_cohort(obj, filtered, "CohortA", scope = "variants")

  # Both rows of that variant (ATAC + RNA_SEQ) should be tagged
  hit_rows <- result$data[result$data$variant_id == ids[1], ]
  expect_true(all(hit_rows$custom_cohort == "CohortA"))

  # The second variant remains Unassigned
  others <- result$data[result$data$variant_id != ids[1], ]
  expect_true(all(others$custom_cohort == "Unassigned"))
})

test_that("scope='variants' initialises custom_cohort column if absent", {
  obj <- make_cohort_obj()
  expect_false("custom_cohort" %in% names(obj$data))
  filtered <- obj
  result <- av_tag_cohort(obj, filtered, "All", scope = "variants")
  expect_true("custom_cohort" %in% names(result$data))
})

# PART C: scope = "rows"

test_that("scope='rows' tags only exact matching rows", {
  obj      <- make_cohort_obj()
  ids      <- av_real("variant_id")
  # Only the ATAC row of the first variant
  filtered <- obj
  filtered$data <- obj$data[obj$data$variant_id == ids[1] &
                               obj$data$output_type  == "ATAC", ]

  result <- av_tag_cohort(obj, filtered, "CohortB", scope = "rows")

  hit_atac <- result$data[result$data$variant_id == ids[1] &
                            result$data$output_type  == "ATAC", ]
  hit_rna  <- result$data[result$data$variant_id == ids[1] &
                            result$data$output_type  == "RNA_SEQ", ]

  expect_equal(hit_atac$custom_cohort, "CohortB")
  expect_equal(hit_rna$custom_cohort,  "Unassigned")
})

# PART D: Overwrite tracking

test_that("overwrite count is 0 when tagging fresh background rows", {
  obj      <- make_cohort_obj()
  ids      <- av_real("variant_id")
  filtered <- obj
  filtered$data <- obj$data[obj$data$variant_id == ids[1], ]
  result <- av_tag_cohort(obj, filtered, "CohortA", scope = "variants")
  expect_equal(attr(result, "cohort_overwrite_count"), 0L)
})

test_that("overwrite count > 0 when reassigning already-tagged rows", {
  obj      <- make_cohort_obj()
  ids      <- av_real("variant_id")
  # Tag all as CohortA first
  filtered_all <- obj
  obj <- av_tag_cohort(obj, filtered_all, "CohortA", scope = "variants")

  # Re-tagging the first variant overwrites its two rows (ATAC + RNA_SEQ)
  filtered_v1 <- obj
  filtered_v1$data <- obj$data[obj$data$variant_id == ids[1], ]
  result <- av_tag_cohort(obj, filtered_v1, "CohortB", scope = "variants")

  expect_equal(attr(result, "cohort_overwrite_count"), 2L)
})

# PART E: Side effects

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
  # An imported set starts with an empty history, not a NULL one
  expect_length(obj$meta$filter_history, 0L)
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

# PART F: Integration with av_compare_groups

test_that("custom_cohort column is usable in av_compare_groups", {
  obj <- av_test_obj()
  # biosample_type spans every modality in the real file, so cohorts cut across
  # output_type instead of coinciding with it and each item stays comparable.
  cell_lines <- obj
  cell_lines$data <- obj$data[obj$data$biosample_type == "cell_line", ]
  obj <- av_tag_cohort(obj, cell_lines, "CohortA", scope = "rows")

  primary <- obj
  primary$data <- obj$data[obj$data$biosample_type == "primary_cell", ]
  obj <- av_tag_cohort(obj, primary, "CohortB", scope = "rows")

  expect_true("custom_cohort" %in% names(obj$data))
  expect_equal(sort(unique(obj$data$custom_cohort)),
               sort(c("CohortA", "CohortB", "Unassigned")))

  # SPLICE_SITES holds 4 tracks from a single cohort in the shipped file, so the
  # engine drops that item; every other item is compared.
  result <- NULL
  expect_warning(
    result <- av_compare_groups(obj,
      group_by   = "custom_cohort",
      compare_by = "output_type",
      min_n      = 1
    ),
    "insufficient sample size"
  )
  expect_s3_class(result, "AlphaVarSet")
  expect_true("custom_cohort_by_output_type" %in% names(result$stats$comparisons))
})
