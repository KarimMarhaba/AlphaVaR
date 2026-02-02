# Test file for TASK_02_COMPARISON: Group Comparison & Differential Analysis Engine
# Following TDD principles - tests first

# ==============================================================================
# PART A: av_compare_groups() - Core Statistical Engine
# ==============================================================================

test_that("av_compare_groups correctly identifies known differences", {
  # Synthetic data with clear difference between groups
  # Each gene needs >= 5 variants per tissue group
  set.seed(42)
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:40),
    score = c(
      rnorm(10, mean = 0.8, sd = 0.1),  # GENE1 in Brain: high
      rnorm(10, mean = 0.3, sd = 0.1),  # GENE1 in Heart: low
      rnorm(10, mean = 0.2, sd = 0.1),  # GENE2 in Brain: low
      rnorm(10, mean = 0.7, sd = 0.1)   # GENE2 in Heart: high
    ),
    gene = c(rep("GENE1", 20), rep("GENE2", 20)),
    tissue = rep(c(rep("Brain", 10), rep("Heart", 10)), 2)
  )
  obj <- AlphaVarSet(dat)

  # Compare by tissue
  result <- av_compare_groups(obj, group_by = "tissue", compare_by = "gene")

  # Should detect significant difference
  expect_s3_class(result, "AlphaVarSet")
  expect_true("comparison" %in% names(result$stats))
  expect_true(nrow(result$stats$comparison) > 0)

  # Check column structure
  expected_cols <- c("item", "group_A", "group_B", "median_A", "median_B", "diff", "p_val", "p_adj")
  expect_true(all(expected_cols %in% names(result$stats$comparison)))
})

test_that("av_compare_groups stores results in $stats$comparison", {
  # Each gene must have >= 5 variants in BOTH tissue groups
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:60),
    score = c(rep(0.9, 30), rep(0.1, 30)),
    gene = rep(paste0("GENE", 1:3), each = 20),
    tissue = rep(c(rep("Brain", 10), rep("Heart", 10)), 3)
  )
  obj <- AlphaVarSet(dat)

  result <- av_compare_groups(obj, group_by = "tissue", compare_by = "gene")

  # Stats slot must be populated
  expect_false(is.null(result$stats$comparison))
  expect_s3_class(result$stats$comparison, "tbl_df")

  # BH adjustment applied
  expect_true("p_adj" %in% names(result$stats$comparison))
})

test_that("av_compare_groups handles n < 5 gracefully with warning", {
  # Create data where one gene has < 5 variants in one group
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:20),
    score = runif(20),
    gene = c(rep("GENE1", 12), rep("GENE2", 8)),  # GENE2 may have < 5 per group
    tissue = rep(c("Brain", "Heart"), 10)
  )
  obj <- AlphaVarSet(dat)

  # Should warn but not error
  expect_warning(
    result <- av_compare_groups(obj, group_by = "tissue", compare_by = "gene"),
    "skipped|insufficient|< 5",
    ignore.case = TRUE
  )

  # Result should still be valid
  expect_s3_class(result, "AlphaVarSet")
})

test_that("av_compare_groups requires exactly 2 groups", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:30),
    score = runif(30),
    gene = rep(paste0("GENE", 1:3), each = 10),
    tissue = rep(c("Brain", "Heart", "Liver"), 10)  # 3 groups
  )
  obj <- AlphaVarSet(dat)

  # Should error with more than 2 groups
  expect_error(
    av_compare_groups(obj, group_by = "tissue", compare_by = "gene"),
    "exactly 2|two groups",
    ignore.case = TRUE
  )
})

test_that("av_compare_groups errors on non-existent columns", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:20),
    score = runif(20),
    gene = rep("GENE1", 20),
    tissue = rep(c("A", "B"), 10)
  )
  obj <- AlphaVarSet(dat)

  expect_error(
    av_compare_groups(obj, group_by = "nonexistent", compare_by = "gene"),
    "not found"
  )

  expect_error(
    av_compare_groups(obj, group_by = "tissue", compare_by = "nonexistent"),
    "not found"
  )
})

test_that("av_compare_groups calculates correct median difference", {
  # Known medians for verification: each gene in both tissues
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:20),
    score = c(rep(0.9, 10), rep(0.1, 10)),  # Brain: 0.9, Heart: 0.1
    gene = rep("GENE1", 20),
    tissue = c(rep("Brain", 10), rep("Heart", 10))
  )
  obj <- AlphaVarSet(dat)

  result <- av_compare_groups(obj, group_by = "tissue", compare_by = "gene")
  comp <- result$stats$comparison

  # Check medians are correct (alphabetical: Brain = A, Heart = B)
  expect_equal(comp$median_A[1], 0.9, tolerance = 0.01)
  expect_equal(comp$median_B[1], 0.1, tolerance = 0.01)
  expect_equal(abs(comp$diff[1]), 0.8, tolerance = 0.01)
})

test_that("av_compare_groups uses absolute scores by default", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:20),
    score = c(rep(-0.9, 10), rep(0.9, 10)),  # Negative vs positive
    gene = rep("GENE1", 20),
    tissue = c(rep("Brain", 10), rep("Heart", 10))
  )
  obj <- AlphaVarSet(dat)

  result <- av_compare_groups(obj, group_by = "tissue", compare_by = "gene", abs_score = TRUE)
  comp <- result$stats$comparison

  # With absolute scores, both medians should be 0.9
  expect_equal(comp$median_A[1], 0.9, tolerance = 0.01)
  expect_equal(comp$median_B[1], 0.9, tolerance = 0.01)
})

# ==============================================================================
# PART B: av_get_intersection() - Shared/Unique Analysis
# ==============================================================================

test_that("av_get_intersection returns correct structure", {
  # Each gene must have variants in both groups
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:100),
    score = runif(100),
    gene = rep(paste0("GENE", 1:10), each = 10),
    tissue = rep(c(rep("Brain", 5), rep("Heart", 5)), 10)
  )
  obj <- AlphaVarSet(dat)

  result <- av_get_intersection(obj, group_by = "tissue", compare_by = "gene", n = 5)

  # Should return a named list
  expect_type(result, "list")
  expect_true("shared" %in% names(result))
  expect_true("unique_A" %in% names(result))
  expect_true("unique_B" %in% names(result))

  # All elements should be character vectors
  expect_type(result$shared, "character")
  expect_type(result$unique_A, "character")
  expect_type(result$unique_B, "character")
})

test_that("av_get_intersection identifies shared elements correctly", {
  # Create data where GENE1 is top in both groups
  set.seed(42)
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:60),
    score = c(
      # Brain: GENE1 high, GENE2 medium, GENE3 low
      rep(0.95, 10), rep(0.5, 10), rep(0.1, 10),
      # Heart: GENE1 high, GENE2 low, GENE3 medium
      rep(0.95, 10), rep(0.1, 10), rep(0.5, 10)
    ),
    gene = rep(rep(c("GENE1", "GENE2", "GENE3"), each = 10), 2),
    tissue = rep(c("Brain", "Heart"), each = 30)
  )
  obj <- AlphaVarSet(dat)

  result <- av_get_intersection(obj, group_by = "tissue", compare_by = "gene", n = 2)

  # GENE1 should be shared (top in both)
  expect_true("GENE1" %in% result$shared)
})

test_that("av_get_intersection identifies unique elements correctly", {
  # GENE_A only high in Brain, GENE_B only high in Heart
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:40),
    score = c(
      rep(0.95, 10), rep(0.1, 10),   # Brain: GENE_A high, GENE_B low
      rep(0.1, 10), rep(0.95, 10)    # Heart: GENE_A low, GENE_B high
    ),
    gene = rep(rep(c("GENE_A", "GENE_B"), each = 10), 2),
    tissue = rep(c("Brain", "Heart"), each = 20)
  )
  obj <- AlphaVarSet(dat)

  result <- av_get_intersection(obj, group_by = "tissue", compare_by = "gene", n = 1)

  # GENE_A unique to Brain (alphabetically first = A)
  expect_true("GENE_A" %in% result$unique_A)
  # GENE_B unique to Heart (alphabetically second = B)
  expect_true("GENE_B" %in% result$unique_B)
  # Nothing shared
  expect_equal(length(result$shared), 0)
})

# ==============================================================================
# PART C: av_plot_comparison() - Visualization
# ==============================================================================

test_that("av_plot_comparison returns a ggplot object", {
  set.seed(42)
  # Each gene needs >= 5 variants per tissue
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:100),
    score = c(
      rnorm(50, 0.8, 0.1),  # Genes 1-5 in Brain
      rnorm(50, 0.3, 0.1)   # Genes 1-5 in Heart
    ),
    gene = rep(paste0("GENE", 1:5), each = 20),
    tissue = rep(c(rep("Brain", 10), rep("Heart", 10)), 5)
  )
  obj <- AlphaVarSet(dat)
  obj <- av_compare_groups(obj, group_by = "tissue", compare_by = "gene")

  p <- av_plot_comparison(obj)

  expect_s3_class(p, "ggplot")
})

test_that("av_plot_comparison requires comparison stats", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:20),
    score = runif(20),
    gene = rep("GENE1", 20),
    tissue = rep(c("A", "B"), 10)
  )
  obj <- AlphaVarSet(dat)

  # No comparison stats yet
  expect_error(
    av_plot_comparison(obj),
    "comparison|av_compare_groups",
    ignore.case = TRUE
  )
})

test_that("av_plot_comparison respects label_top_n parameter", {
  set.seed(42)
  # 20 genes, each with 10 variants (5 per tissue)
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:200),
    score = c(rnorm(100, 0.8, 0.1), rnorm(100, 0.3, 0.1)),
    gene = rep(paste0("GENE", 1:20), each = 10),
    tissue = rep(c(rep("Brain", 5), rep("Heart", 5)), 20)
  )
  obj <- AlphaVarSet(dat)
  obj <- av_compare_groups(obj, group_by = "tissue", compare_by = "gene")

  # Should not error with different label counts
  expect_no_error(av_plot_comparison(obj, label_top_n = 5))
  expect_no_error(av_plot_comparison(obj, label_top_n = 0))
})

# ==============================================================================
# PART D: Integration with av_subset() - Stats Clearing
# ==============================================================================

test_that("av_subset clears $stats$comparison", {
  # Each gene needs variants in both tissues
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:100),
    score = runif(100),
    gene = rep(paste0("GENE", 1:10), each = 10),
    tissue = rep(c(rep("Brain", 5), rep("Heart", 5)), 10)
  )
  obj <- AlphaVarSet(dat)
  obj <- av_compare_groups(obj, group_by = "tissue", compare_by = "gene")

  # Verify comparison stats exist
  expect_true("comparison" %in% names(obj$stats))

  # After subset, stats should be cleared
  subset_obj <- av_subset(obj, gene == "GENE1")
  expect_equal(length(subset_obj$stats), 0)
  expect_null(subset_obj$stats$comparison)
})

test_that("av_get_top clears $stats$comparison", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:100),
    score = runif(100),
    gene = rep(paste0("GENE", 1:10), each = 10),
    tissue = rep(c(rep("Brain", 5), rep("Heart", 5)), 10)
  )
  obj <- AlphaVarSet(dat)
  obj <- av_compare_groups(obj, group_by = "tissue", compare_by = "gene")

  # After get_top, stats should be cleared
  top_obj <- av_get_top(obj, n = 20)
  expect_equal(length(top_obj$stats), 0)
})

# ==============================================================================
# PART E: Performance & Edge Cases
# ==============================================================================

test_that("av_compare_groups handles empty data gracefully", {
  dat <- dplyr::tibble(
    variant_id = character(),
    score = numeric(),
    gene = character(),
    tissue = character()
  )
  obj <- AlphaVarSet(dat)

  expect_warning(
    result <- av_compare_groups(obj, group_by = "tissue", compare_by = "gene"),
    "empty|no data",
    ignore.case = TRUE
  )
})

test_that("av_compare_groups performance: 100+ genes < 2 seconds", {
  skip_on_cran()

  # Create large dataset: 150 genes, 10 variants each, 5 per tissue
  set.seed(42)
  n_genes <- 150
  n_per_gene <- 10
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:(n_genes * n_per_gene)),
    score = runif(n_genes * n_per_gene),
    gene = rep(paste0("GENE", 1:n_genes), each = n_per_gene),
    tissue = rep(c(rep("Brain", 5), rep("Heart", 5)), n_genes)
  )
  obj <- AlphaVarSet(dat)

  # Time the comparison
  start_time <- Sys.time()
  result <- av_compare_groups(obj, group_by = "tissue", compare_by = "gene")
  elapsed <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))

  expect_lt(elapsed, 2)  # Must be < 2 seconds
})
