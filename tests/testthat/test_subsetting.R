# Flexible data architecture and subsetting engine.
#
# Every category value below comes from the shipped AlphaGenome file via
# av_real() / av_test_fixture(), so a fixture cannot drift into a vocabulary the
# parser will never see. Columns invented on purpose (to prove that user columns
# survive) carry a "user_" prefix and are called out in a comment.

# ==============================================================================
# PART A: Flexible Data Ingestion Tests
# ==============================================================================

test_that("av_import_csv preserves ALL columns from input CSV", {
  # Round-trip the real file with one column appended: this proves both that the
  # 25 AlphaGenome columns survive import and that a column outside the schema
  # is carried through untouched.
  raw <- readr::read_csv(av_test_path(), show_col_types = FALSE)
  raw$user_annotation <- paste0("note_", seq_len(nrow(raw)))

  tmp_file <- tempfile(fileext = ".csv")
  readr::write_csv(raw, tmp_file)

  obj <- av_import_csv(tmp_file, verbose = FALSE)

  # Core columns should be mapped correctly
  expect_true("variant_id" %in% names(obj$data))
  expect_true("quantile_score" %in% names(obj$data))
  expect_true("output_type" %in% names(obj$data))

  # ALL additional columns should be preserved: two real optional AlphaGenome
  # fields and the user column that is not part of the schema at all.
  expect_true("gtex_tissue" %in% names(obj$data))
  expect_true("variant_scorer" %in% names(obj$data))
  expect_true("user_annotation" %in% names(obj$data))

  unlink(tmp_file)
})

test_that("validator only requires variant_id and quantile_score (output_type is optional)",
{
  # This tests the updated validator behavior
  dat_minimal <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), length.out = 3),
    quantile_score = c(0.5, 0.8, 0.3)
  )

  # Should NOT error - output_type is now optional
  expect_no_error(new_AlphaVarSet(dat_minimal))
})

test_that("validator requires numeric quantile_score column", {
  dat_bad_score <- dplyr::tibble(
    variant_id = av_real("variant_id"),
    quantile_score = c("high", "low")  # non-numeric
  )

  expect_error(
    AlphaVarSet(dat_bad_score),
    "numeric"
  )
})

test_that("validator rejects missing required columns", {
  mods <- av_real("output_type", n = 2)  # ATAC, CAGE

  # Missing variant_id
  dat_no_id <- dplyr::tibble(
    quantile_score = c(0.5, 0.8),
    output_type = mods
  )

  expect_error(
    AlphaVarSet(dat_no_id),
    "variant_id"
  )

  # Missing quantile_score
  dat_no_score <- dplyr::tibble(
    variant_id = av_real("variant_id"),
    output_type = mods
  )

  expect_error(
    AlphaVarSet(dat_no_score),
    "quantile_score"
  )
})

# ==============================================================================
# PART B: Subsetting Engine Tests
# ==============================================================================

test_that("av_subset works with custom columns", {
  mods    <- av_real("output_type", n = 2)     # ATAC, CAGE
  samples <- av_real("biosample_name", n = 4)  # A172, A375, A549, A673
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 10),
    quantile_score = c(rep(0.1, 10), rep(0.9, 10)),
    output_type = rep(mods, each = 10),
    biosample_name = rep(samples, each = 5),
    # user_cohort is deliberately not an AlphaGenome field: it stands in for the
    # arbitrary annotation columns users bolt onto their exports.
    user_cohort = rep(c("cohort_A", "cohort_B"), 10)
  )
  obj <- AlphaVarSet(dat)

  # Filter by the optional 'biosample_name' column
  first_sample <- samples[1]
  sample_obj <- av_subset(obj, biosample_name == first_sample)
  expect_equal(nrow(sample_obj$data), 5)
  expect_true(all(sample_obj$data$biosample_name == first_sample))

  # Filter by the off-schema 'user_cohort' column
  cohort_a_obj <- av_subset(obj, user_cohort == "cohort_A")
  expect_equal(nrow(cohort_a_obj$data), 10)
})

test_that("av_subset sets $stats to NULL (lazy stats pattern)", {
  mods <- av_real("output_type", n = 2)
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 10),
    quantile_score = c(rep(0.1, 10), rep(0.9, 10)),
    output_type = rep(mods, each = 10)
  )
  obj <- AlphaVarSet(dat)

  # Manually add fake stats in the new comparison architecture
  obj$stats$comparisons <- list(enrichment = list(fisher_tidy = data.frame(fake = TRUE)))
  expect_true(length(obj$stats) > 0)

  # After subset, stats MUST be NULL/empty
  subset_obj <- av_subset(obj, output_type == mods[1])
  expect_equal(length(subset_obj$stats), 0)
  expect_null(subset_obj$stats$comparisons)
})

test_that("av_subset appends to $meta$filter_history", {
  mods <- av_real("output_type", n = 2)
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 10),
    quantile_score = seq(0.05, 0.95, length.out = 20),
    output_type = rep(mods, 10)
  )
  obj <- AlphaVarSet(dat)

  # First filter
  obj1 <- av_subset(obj, output_type == mods[1])
  expect_equal(length(obj1$meta$filter_history), 1)

  # Second filter (chained)
  obj2 <- av_subset(obj1, quantile_score > 0.5)
  expect_equal(length(obj2$meta$filter_history), 2)

  # Verify structure
  expect_true("step" %in% names(obj2$meta$filter_history[[1]]))
  expect_true("n_before" %in% names(obj2$meta$filter_history[[1]]))
  expect_true("n_after" %in% names(obj2$meta$filter_history[[1]]))
})

# ==============================================================================
# PART C: Generalized Statistics Interface Tests
# ==============================================================================

test_that("av_calc_enrichment works with any grouping column", {
  mods    <- av_real("output_type", n = 3)     # ATAC, CAGE, CHIP_HISTONE
  samples <- av_real("biosample_name", n = 6)
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 30),
    quantile_score = c(rep(0.9, 20), rep(0.5, 20), rep(0.1, 20)),
    output_type = rep(mods, each = 20),
    biosample_name = rep(samples, each = 10),
    # off-schema column, kept to prove grouping is not restricted to AlphaGenome fields
    user_batch = rep(c("batch_1", "batch_2"), 30)
  )
  obj <- AlphaVarSet(dat)

  # Group by default (output_type)
  obj_mod <- av_calc_enrichment(obj, group_by = "output_type", threshold = 0.5)
  expect_true("enrichment" %in% names(obj_mod$stats$comparisons))
  expect_equal(nrow(obj_mod$stats$comparisons[["enrichment"]]$fisher_tidy), 3)  # 3 modalities

  # Group by the optional column 'biosample_name'
  obj_sample <- av_calc_enrichment(obj, group_by = "biosample_name", threshold = 0.5)
  expect_equal(nrow(obj_sample$stats$comparisons[["enrichment"]]$fisher_tidy), 6)  # 6 biosamples

  # Group by the off-schema column 'user_batch'
  obj_batch <- av_calc_enrichment(obj, group_by = "user_batch", threshold = 0.5)
  expect_equal(nrow(obj_batch$stats$comparisons[["enrichment"]]$fisher_tidy), 2)  # 2 batches
})

test_that("av_calc_enrichment handles small/empty subsets gracefully", {
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 5),
    quantile_score = rep(0.1, 10),  # All low scores, no hits
    output_type = rep(av_real("output_type", n = 2), 5)
  )
  obj <- AlphaVarSet(dat)

  # Should NOT error even with 0 hits
  expect_no_error(av_calc_enrichment(obj, group_by = "output_type", threshold = 0.5))
})

test_that("av_calc_enrichment errors on non-existent grouping column", {
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 5),
    quantile_score = seq(0.05, 0.95, length.out = 10),
    output_type = rep(av_real("output_type", n = 1), 10)
  )
  obj <- AlphaVarSet(dat)

  expect_error(
    av_calc_enrichment(obj, group_by = "nonexistent_column"),
    "not found"
  )
})

# ==============================================================================
# PART D: End-to-End Workflow Tests
# ==============================================================================

test_that("full workflow: import -> subset -> calc_enrichment", {
  obj <- av_import_csv(av_test_path(), verbose = FALSE)

  # Optional AlphaGenome columns survive import alongside the core three
  expect_true("gtex_tissue" %in% names(obj$data))
  expect_true("variant_scorer" %in% names(obj$data))

  # Subset by biosample_type, the real column that carries the tissue/cell-line
  # distinction (there is no "tissue" column in the schema)
  tissue_obj <- obj |>
    av_subset(biosample_type == "tissue", .description = "tissue biosamples")

  # Stats should be empty after subset
  expect_equal(length(tissue_obj$stats), 0)

  # Now calculate enrichment by modality on the subset
  tissue_obj <- av_calc_enrichment(tissue_obj, group_by = "output_type",
                                   threshold = 0.95)
  expect_true("enrichment" %in% names(tissue_obj$stats$comparisons))

  # Filter history should be tracked
  history <- av_get_filter_history(tissue_obj)
  expect_equal(nrow(history), 1)
  expect_equal(history$description[1], "tissue biosamples")
})

test_that("workflow: user can drill down by biosample then by gene_name", {
  obj <- av_test_obj()
  top_sample <- names(sort(table(av_test_data()$biosample_name),
                           decreasing = TRUE))[1]  # HepG2, the densest biosample

  # Most tracks are not gene-linked, so grouping by gene_name must announce the
  # NA rows it drops rather than silently shrinking the table.
  result <- NULL
  expect_warning(
    result <- obj |>
      av_subset(biosample_name == top_sample,
                .description = paste("biosample", top_sample)) |>
      av_calc_enrichment(group_by = "gene_name", threshold = 0.95),
    "Dropped"
  )

  # Should have enrichment stats
  expect_true("enrichment" %in% names(result$stats$comparisons))

  # Should have filter history
  expect_equal(length(result$meta$filter_history), 1)

  # Breadcrumbs should work
  output <- capture.output(av_print_breadcrumbs(result))
  expect_true(grepl(top_sample, output))
})
