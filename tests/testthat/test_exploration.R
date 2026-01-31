test_that("av_subset filters data correctly", {
  dat <- dplyr::tibble(
    variant_id = 1:20,
    score = c(rep(0.1, 10), rep(0.9, 10)),
    modality = c(rep("Brain", 10), rep("Heart", 10)),
    gene = rep(c("GENE1", "GENE2"), each = 10)
  )
  obj <- AlphaVarSet(dat)

  # Filter by modality

  brain_obj <- av_subset(obj, modality == "Brain")

  expect_equal(nrow(brain_obj$data), 10)
  expect_true(all(brain_obj$data$modality == "Brain"))
})

test_that("av_subset clears stats", {
  dat <- dplyr::tibble(
    variant_id = 1:20,
    score = c(rep(0.1, 10), rep(0.9, 10)),
    modality = c(rep("Brain", 10), rep("Heart", 10)),
    gene = rep(c("GENE1", "GENE2"), each = 10)
  )
  obj <- AlphaVarSet(dat)

  # Add some stats first
  obj <- av_calc_enrichment(obj)
  expect_true(length(obj$stats) > 0)

  # Now subset - stats should be cleared
  subset_obj <- av_subset(obj, modality == "Brain")
  expect_equal(length(subset_obj$stats), 0)
})

test_that("av_subset tracks filter history", {
  dat <- dplyr::tibble(
    variant_id = 1:20,
    score = c(rep(0.1, 10), rep(0.9, 10)),
    modality = c(rep("Brain", 10), rep("Heart", 10)),
    gene = rep(c("GENE1", "GENE2"), each = 10)
  )
  obj <- AlphaVarSet(dat)

  # No history initially
  expect_null(obj$meta$filter_history)

  # Apply filter
  filtered <- av_subset(obj, modality == "Brain", .description = "Brain tissue")

  # Check history exists
  expect_true(!is.null(filtered$meta$filter_history))
  expect_equal(length(filtered$meta$filter_history), 1)
  expect_equal(filtered$meta$filter_history[[1]]$description, "Brain tissue")
  expect_equal(filtered$meta$filter_history[[1]]$n_before, 20)
  expect_equal(filtered$meta$filter_history[[1]]$n_after, 10)
})

test_that("av_subset chains filters correctly", {
  dat <- dplyr::tibble(
    variant_id = 1:40,
    score = rep(c(0.1, 0.3, 0.7, 0.9), 10),
    modality = rep(c("Brain", "Heart"), each = 20),
    gene = rep(c("GENE1", "GENE2", "GENE3", "GENE4"), 10)
  )
  obj <- AlphaVarSet(dat)

  # Chain multiple filters
  result <- obj |>
    av_subset(modality == "Brain", .description = "Brain") |>
    av_subset(abs(score) > 0.5, .description = "High scores")

  # Should have 2 steps in history
  expect_equal(length(result$meta$filter_history), 2)
  expect_equal(result$meta$filter_history[[1]]$description, "Brain")
  expect_equal(result$meta$filter_history[[2]]$description, "High scores")
})

test_that("av_subset warns on empty result", {
  dat <- dplyr::tibble(
    variant_id = 1:10,
    score = rep(0.5, 10),
    modality = rep("Brain", 10),
    gene = rep("GENE1", 10)
  )
  obj <- AlphaVarSet(dat)

  # Filter that returns no rows
  expect_warning(
    av_subset(obj, modality == "Nonexistent"),
    "Filter resulted in 0 rows"
  )
})

test_that("av_subset auto-generates description from expression", {
  dat <- dplyr::tibble(
    variant_id = 1:20,
    score = c(rep(0.1, 10), rep(0.9, 10)),
    modality = c(rep("Brain", 10), rep("Heart", 10)),
    gene = rep(c("GENE1", "GENE2"), each = 10)
  )
  obj <- AlphaVarSet(dat)

  # No .description provided
  filtered <- av_subset(obj, modality == "Brain")

  # Should auto-generate
  expect_true(grepl("modality", filtered$meta$filter_history[[1]]$description))
})

# --- av_get_top tests ---

test_that("av_get_top returns top n individual entries", {
  dat <- dplyr::tibble(
    variant_id = 1:20,
    score = 1:20 / 20,  # 0.05 to 1.0
    modality = rep("Brain", 20),
    gene = rep(c("GENE1", "GENE2"), each = 10)
  )
  obj <- AlphaVarSet(dat)

  top5 <- av_get_top(obj, n = 5)

  expect_equal(nrow(top5$data), 5)
  # Should be the 5 highest scores (16-20)
  expect_true(all(top5$data$score >= 0.8))
})

test_that("av_get_top returns top n genes", {
  dat <- dplyr::tibble(
    variant_id = 1:30,
    score = c(rep(0.9, 10), rep(0.5, 10), rep(0.1, 10)),
    modality = rep("Brain", 30),
    gene = rep(c("TOP_GENE", "MID_GENE", "LOW_GENE"), each = 10)
  )
  obj <- AlphaVarSet(dat)

  # Get top 2 genes by max score
  top_genes <- av_get_top(obj, n = 2, group_by = "gene", method = "max")

  expect_true("TOP_GENE" %in% top_genes$data$gene)
  expect_true("MID_GENE" %in% top_genes$data$gene)
  expect_false("LOW_GENE" %in% top_genes$data$gene)
})

test_that("av_get_top clears stats and tracks history", {
  dat <- dplyr::tibble(
    variant_id = 1:20,
    score = 1:20 / 20,
    modality = rep("Brain", 20),
    gene = rep(c("GENE1", "GENE2"), each = 10)
  )
  obj <- AlphaVarSet(dat)
  obj <- av_calc_enrichment(obj)

  top_obj <- av_get_top(obj, n = 5)

  # Stats should be cleared
  expect_equal(length(top_obj$stats), 0)

  # History should be recorded
  expect_true(!is.null(top_obj$meta$filter_history))
  expect_equal(length(top_obj$meta$filter_history), 1)
})

test_that("av_get_top works with count_hits method", {
  dat <- dplyr::tibble(
    variant_id = 1:30,
    score = c(rep(0.9, 10), rep(0.6, 8), rep(0.4, 2), rep(0.1, 10)),
    modality = rep("Brain", 30),
    gene = c(rep("MANY_HITS", 10), rep("SOME_HITS", 10), rep("FEW_HITS", 10))
  )
  obj <- AlphaVarSet(dat)

  # Top 2 by hit count (threshold 0.5)
  top_hits <- av_get_top(obj, n = 2, group_by = "gene",
                         method = "count_hits", threshold = 0.5)

  genes_present <- unique(top_hits$data$gene)
  expect_true("MANY_HITS" %in% genes_present)
  expect_true("SOME_HITS" %in% genes_present)
  expect_false("FEW_HITS" %in% genes_present)
})

# --- av_get_filter_history tests ---

test_that("av_get_filter_history returns tibble", {
  dat <- dplyr::tibble(
    variant_id = 1:20,
    score = rep(0.5, 20),
    modality = c(rep("A", 10), rep("B", 10)),
    gene = rep("GENE1", 20)
  )
  obj <- AlphaVarSet(dat)

  # Apply filters
  filtered <- obj |>
    av_subset(modality == "A") |>
    av_subset(score > 0.3)

  history <- av_get_filter_history(filtered)

  expect_s3_class(history, "tbl_df")
  expect_equal(nrow(history), 2)
  expect_true("step" %in% names(history))
  expect_true("description" %in% names(history))
  expect_true("n_before" %in% names(history))
  expect_true("n_after" %in% names(history))
})

test_that("av_get_filter_history returns NULL for unfiltered object", {
  dat <- dplyr::tibble(
    variant_id = 1:10,
    score = rep(0.5, 10),
    modality = rep("A", 10),
    gene = rep("GENE1", 10)
  )
  obj <- AlphaVarSet(dat)

  expect_message(
    result <- av_get_filter_history(obj),
    "No filter history"
  )
  expect_null(result)
})

# --- av_print_breadcrumbs tests ---

test_that("av_print_breadcrumbs outputs correct format", {
  dat <- dplyr::tibble(
    variant_id = 1:20,
    score = rep(0.5, 20),
    modality = c(rep("Brain", 10), rep("Heart", 10)),
    gene = rep("GENE1", 20)
  )
  obj <- AlphaVarSet(dat)

  filtered <- av_subset(obj, modality == "Brain", .description = "Brain")

  output <- capture.output(av_print_breadcrumbs(filtered))

  expect_true(grepl("All Data", output))
  expect_true(grepl("Brain", output))
  expect_true(grepl("->", output))
})
