# Exploration engine: av_subset, av_get_top, filter history, breadcrumbs.
#
# The fixtures keep their hand-set scores and group sizes so every count below
# stays computable by hand, but all category values are drawn from the shipped
# AlphaGenome file via av_real().

test_that("av_subset filters data correctly", {
  mods  <- av_real("output_type", n = 2)   # ATAC, CAGE
  genes <- av_real("gene_name", n = 2)     # ATP1B3P1, BCL11A
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 10),
    quantile_score = c(rep(0.1, 10), rep(0.9, 10)),
    output_type = rep(mods, each = 10),
    gene_name = rep(genes, each = 10)
  )
  obj <- AlphaVarSet(dat)

  # Filter by output_type

  atac_obj <- av_subset(obj, output_type == mods[1])

  expect_equal(nrow(atac_obj$data), 10)
  expect_true(all(atac_obj$data$output_type == mods[1]))
})

test_that("av_subset clears stats", {
  mods  <- av_real("output_type", n = 2)
  genes <- av_real("gene_name", n = 2)
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 10),
    quantile_score = c(rep(0.1, 10), rep(0.9, 10)),
    output_type = rep(mods, each = 10),
    gene_name = rep(genes, each = 10)
  )
  obj <- AlphaVarSet(dat)

  # Add some stats first
  obj <- av_calc_enrichment(obj)
  expect_true(length(obj$stats) > 0)

  # Now subset - stats should be cleared
  subset_obj <- av_subset(obj, output_type == mods[1])
  expect_equal(length(subset_obj$stats), 0)
})

test_that("av_subset tracks filter history", {
  mods  <- av_real("output_type", n = 2)
  genes <- av_real("gene_name", n = 2)
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 10),
    quantile_score = c(rep(0.1, 10), rep(0.9, 10)),
    output_type = rep(mods, each = 10),
    gene_name = rep(genes, each = 10)
  )
  obj <- AlphaVarSet(dat)

  # No history initially
  expect_null(obj$meta$filter_history)

  # Apply filter
  filtered <- av_subset(obj, output_type == mods[1], .description = "ATAC tracks")

  # Check history exists
  expect_true(!is.null(filtered$meta$filter_history))
  expect_equal(length(filtered$meta$filter_history), 1)
  expect_equal(filtered$meta$filter_history[[1]]$description, "ATAC tracks")
  expect_equal(filtered$meta$filter_history[[1]]$n_before, 20)
  expect_equal(filtered$meta$filter_history[[1]]$n_after, 10)
})

test_that("av_subset chains filters correctly", {
  mods  <- av_real("output_type", n = 2)
  genes <- av_real("gene_name", n = 4)
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 20),
    quantile_score = rep(c(0.1, 0.3, 0.7, 0.9), 10),
    output_type = rep(mods, each = 20),
    gene_name = rep(genes, 10)
  )
  obj <- AlphaVarSet(dat)

  # Chain multiple filters
  result <- obj |>
    av_subset(output_type == mods[1], .description = "ATAC") |>
    av_subset(abs(quantile_score) > 0.5, .description = "High scores")

  # Should have 2 steps in history
  expect_equal(length(result$meta$filter_history), 2)
  expect_equal(result$meta$filter_history[[1]]$description, "ATAC")
  expect_equal(result$meta$filter_history[[2]]$description, "High scores")
})

test_that("av_subset warns on empty result", {
  mods <- av_real("output_type")  # all 11 real modalities
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 5),
    quantile_score = rep(0.5, 10),
    output_type = rep(mods[1], 10),
    gene_name = rep(av_real("gene_name", n = 1), 10)
  )
  obj <- AlphaVarSet(dat)

  # Filter for a real modality that this subset does not contain
  absent_mod <- mods[length(mods)]
  expect_warning(
    av_subset(obj, output_type == absent_mod),
    "Filter resulted in 0 rows"
  )
})

test_that("av_subset auto-generates description from expression", {
  mods  <- av_real("output_type", n = 2)
  genes <- av_real("gene_name", n = 2)
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 10),
    quantile_score = c(rep(0.1, 10), rep(0.9, 10)),
    output_type = rep(mods, each = 10),
    gene_name = rep(genes, each = 10)
  )
  obj <- AlphaVarSet(dat)

  # No .description provided
  filtered <- av_subset(obj, output_type == mods[1])

  # Should auto-generate
  expect_true(grepl("output_type", filtered$meta$filter_history[[1]]$description))
})

# --- av_get_top tests ---

test_that("av_get_top returns top n individual entries", {
  genes <- av_real("gene_name", n = 2)
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 10),
    quantile_score = 1:20 / 20,  # 0.05 to 1.0
    output_type = rep(av_real("output_type", n = 1), 20),
    gene_name = rep(genes, each = 10)
  )
  obj <- AlphaVarSet(dat)

  top5 <- av_get_top(obj, n = 5)

  expect_equal(nrow(top5$data), 5)
  # Should be the 5 highest scores (16-20)
  expect_true(all(top5$data$quantile_score >= 0.8))
})

test_that("av_get_top returns top n genes", {
  # genes[1] carries the 0.9 block, genes[2] the 0.5 block, genes[3] the 0.1 block
  genes <- av_real("gene_name", n = 3)
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 15),
    quantile_score = c(rep(0.9, 10), rep(0.5, 10), rep(0.1, 10)),
    output_type = rep(av_real("output_type", n = 1), 30),
    gene_name = rep(genes, each = 10)
  )
  obj <- AlphaVarSet(dat)

  # Get top 2 genes by max quantile_score
  top_genes <- av_get_top(obj, n = 2, group_by = "gene_name", method = "max")

  expect_true(genes[1] %in% top_genes$data$gene_name)
  expect_true(genes[2] %in% top_genes$data$gene_name)
  expect_false(genes[3] %in% top_genes$data$gene_name)
})

test_that("av_get_top clears stats and tracks history", {
  genes <- av_real("gene_name", n = 2)
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 10),
    quantile_score = 1:20 / 20,
    output_type = rep(av_real("output_type", n = 1), 20),
    gene_name = rep(genes, each = 10)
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
  # At threshold 0.5 the hit counts are 10 / 8 / 0, so the top 2 are genes[1:2]
  genes <- av_real("gene_name", n = 3)
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 15),
    quantile_score = c(rep(0.9, 10), rep(0.6, 8), rep(0.4, 2), rep(0.1, 10)),
    output_type = rep(av_real("output_type", n = 1), 30),
    gene_name = rep(genes, each = 10)
  )
  obj <- AlphaVarSet(dat)

  # Top 2 by hit count (threshold 0.5)
  top_hits <- av_get_top(obj, n = 2, group_by = "gene_name",
                         method = "count_hits", threshold = 0.5)

  genes_present <- unique(top_hits$data$gene_name)
  expect_true(genes[1] %in% genes_present)
  expect_true(genes[2] %in% genes_present)
  expect_false(genes[3] %in% genes_present)
})

# --- av_get_filter_history tests ---

test_that("av_get_filter_history returns tibble", {
  mods <- av_real("output_type", n = 2)
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 10),
    quantile_score = rep(0.5, 20),
    output_type = rep(mods, each = 10),
    gene_name = rep(av_real("gene_name", n = 1), 20)
  )
  obj <- AlphaVarSet(dat)

  # Apply filters
  filtered <- obj |>
    av_subset(output_type == mods[1]) |>
    av_subset(quantile_score > 0.3)

  history <- av_get_filter_history(filtered)

  expect_s3_class(history, "tbl_df")
  expect_equal(nrow(history), 2)
  expect_true("step" %in% names(history))
  expect_true("description" %in% names(history))
  expect_true("n_before" %in% names(history))
  expect_true("n_after" %in% names(history))
})

test_that("av_get_filter_history returns empty tibble for unfiltered object", {
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 5),
    quantile_score = rep(0.5, 10),
    output_type = rep(av_real("output_type", n = 1), 10),
    gene_name = rep(av_real("gene_name", n = 1), 10)
  )
  obj <- AlphaVarSet(dat)

  result <- av_get_filter_history(obj)
  expect_s3_class(result, "tbl_df")
  expect_equal(nrow(result), 0)
  expect_named(result, c("step", "description", "n_before", "n_after", "timestamp"))
})

# --- av_print_breadcrumbs tests ---

test_that("av_print_breadcrumbs outputs correct format", {
  mods <- av_real("output_type", n = 2)
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 10),
    quantile_score = rep(0.5, 20),
    output_type = rep(mods, each = 10),
    gene_name = rep(av_real("gene_name", n = 1), 20)
  )
  obj <- AlphaVarSet(dat)

  filtered <- av_subset(obj, output_type == mods[1], .description = mods[1])

  output <- capture.output(av_print_breadcrumbs(filtered))

  expect_true(grepl("All Data", output))
  expect_true(grepl(mods[1], output))
  expect_true(grepl("->", output))
})
