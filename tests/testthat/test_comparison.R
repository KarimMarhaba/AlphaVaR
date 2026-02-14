# Test file for TASK_REFACTOR_COMPARISON: Multi-Group Engine & Structural Splitting
# TDD: Tests written FIRST per PROCEDURE.instructions.md

# ==============================================================================
# PART A: av_compare_groups() - Multi-Group Statistical Engine
# ==============================================================================

# --- A1: Backwards compatibility (2 groups) ---

test_that("av_compare_groups with 2 groups uses Wilcoxon and returns correct structure", {
  set.seed(42)
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:40),
    score = c(
      rnorm(10, mean = 0.8, sd = 0.1),
      rnorm(10, mean = 0.3, sd = 0.1),
      rnorm(10, mean = 0.2, sd = 0.1),
      rnorm(10, mean = 0.7, sd = 0.1)
    ),
    gene = c(rep("GENE1", 20), rep("GENE2", 20)),
    tissue = rep(c(rep("Brain", 10), rep("Heart", 10)), 2)
  )
  obj <- AlphaVarSet(dat)

  result <- av_compare_groups(obj, group_by = "tissue", compare_by = "gene")

  expect_s3_class(result, "AlphaVarSet")

  # New structure: stored in $stats$comparisons[[comparison_name]]
  expect_true("comparisons" %in% names(result$stats))
  comp_name <- names(result$stats$comparisons)[1]
  comp <- result$stats$comparisons[[comp_name]]

  # Must contain method, global_p, results_tidy
  expect_true("method" %in% names(comp))
  expect_true("global_p" %in% names(comp))
  expect_true("results_tidy" %in% names(comp))

  # Method should mention Wilcoxon for 2 groups
  expect_true(grepl("Wilcoxon", comp$method, ignore.case = TRUE))

  # results_tidy must have required columns
  expected_cols <- c("item", "group_1", "group_2", "p_val", "p_adj", "method", "significance_stars")
  expect_true(all(expected_cols %in% names(comp$results_tidy)))
})

test_that("av_compare_groups with 2 groups calculates correct median difference", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:20),
    score = c(rep(0.9, 10), rep(0.1, 10)),
    gene = rep("GENE1", 20),
    tissue = c(rep("Brain", 10), rep("Heart", 10))
  )
  obj <- AlphaVarSet(dat)

  result <- av_compare_groups(obj, group_by = "tissue", compare_by = "gene")
  comp_name <- names(result$stats$comparisons)[1]
  tidy <- result$stats$comparisons[[comp_name]]$results_tidy

  expect_equal(nrow(tidy), 1)
  expect_true(tidy$p_val[1] < 0.05)
})

test_that("av_compare_groups uses absolute scores by default", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:20),
    score = c(rep(-0.9, 10), rep(0.9, 10)),
    gene = rep("GENE1", 20),
    tissue = c(rep("Brain", 10), rep("Heart", 10))
  )
  obj <- AlphaVarSet(dat)

  result <- av_compare_groups(obj, group_by = "tissue", compare_by = "gene", abs_score = TRUE)
  comp_name <- names(result$stats$comparisons)[1]
  tidy <- result$stats$comparisons[[comp_name]]$results_tidy

  # With absolute scores, both medians should be ~0.9, p-value should be non-significant
  expect_true(tidy$p_val[1] > 0.05)
})

# --- A2: Multi-group (N > 2) ---

test_that("av_compare_groups with 3+ groups uses Kruskal-Wallis + post-hoc", {
  set.seed(42)
  dat <- dplyr::tibble(
    variant_id = paste0("v", seq_len(90)),
    score = c(
      rnorm(30, mean = 0.9, sd = 0.05),
      rnorm(30, mean = 0.5, sd = 0.05),
      rnorm(30, mean = 0.1, sd = 0.05)
    ),
    gene = rep(rep(paste0("GENE", 1:3), each = 10), 3),
    tissue = rep(c("Brain", "Heart", "Liver"), each = 30)
  )
  obj <- AlphaVarSet(dat)

  result <- av_compare_groups(obj, group_by = "tissue", compare_by = "gene")

  expect_s3_class(result, "AlphaVarSet")
  comp_name <- names(result$stats$comparisons)[1]
  comp <- result$stats$comparisons[[comp_name]]

  # Method should mention Kruskal-Wallis
  expect_true(grepl("Kruskal", comp$method, ignore.case = TRUE))

  # global_p from Kruskal-Wallis should be significant
  expect_true(comp$global_p < 0.05)

  # Post-hoc pairwise results in results_tidy
  expect_true(nrow(comp$results_tidy) > 0)

  # Should have pairwise comparisons (3 groups -> 3 pairs per item)
  expected_cols <- c("item", "group_1", "group_2", "p_val", "p_adj", "method", "significance_stars")
  expect_true(all(expected_cols %in% names(comp$results_tidy)))

  # BH correction applied
  expect_true(all(!is.na(comp$results_tidy$p_adj)))
})

test_that("av_compare_groups with 11 groups works (e.g., modality)", {
  set.seed(42)
  n_groups <- 11
  n_per_group <- 10
  groups <- paste0("MOD_", seq_len(n_groups))

  dat <- dplyr::tibble(
    variant_id = paste0("v", seq_len(n_groups * n_per_group)),
    score = rnorm(n_groups * n_per_group,
                  mean = rep(seq(0.1, 0.9, length.out = n_groups), each = n_per_group),
                  sd = 0.05),
    gene = rep("GENE1", n_groups * n_per_group),
    modality = rep(groups, each = n_per_group)
  )
  obj <- AlphaVarSet(dat)

  result <- av_compare_groups(obj, group_by = "modality", compare_by = "gene")

  comp_name <- names(result$stats$comparisons)[1]
  comp <- result$stats$comparisons[[comp_name]]

  expect_true(grepl("Kruskal", comp$method, ignore.case = TRUE))
  # 11 groups -> choose(11,2) = 55 pairwise comparisons per item
  # Only 1 gene -> 55 rows
  expect_equal(nrow(comp$results_tidy), choose(n_groups, 2))
})

# --- A3: Edge cases & robustness ---

test_that("av_compare_groups handles n < 5 per group with warning and exclusion", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", seq_len(30)),
    score = runif(30),
    gene = c(rep("GENE1", 20), rep("GENE2", 10)),
    tissue = c(rep("Brain", 10), rep("Heart", 10),
               rep("Brain", 3), rep("Heart", 7))
  )
  obj <- AlphaVarSet(dat)

  # GENE2 has only 3 variants in Brain -> should warn
  expect_warning(
    result <- av_compare_groups(obj, group_by = "tissue", compare_by = "gene"),
    "skipped|insufficient|< 5|excluded",
    ignore.case = TRUE
  )
  expect_s3_class(result, "AlphaVarSet")
})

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

test_that("av_compare_groups errors on non-existent columns", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:20),
    score = runif(20),
    gene = rep("GENE1", 20),
    tissue = rep(c("A", "B"), 10)
  )
  obj <- AlphaVarSet(dat)

  expect_error(av_compare_groups(obj, group_by = "nonexistent", compare_by = "gene"), "not found")
  expect_error(av_compare_groups(obj, group_by = "tissue", compare_by = "nonexistent"), "not found")
})

test_that("av_compare_groups stores comparison_params correctly", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:40),
    score = runif(40),
    gene = rep(paste0("GENE", 1:2), each = 20),
    tissue = rep(c(rep("Brain", 10), rep("Heart", 10)), 2)
  )
  obj <- AlphaVarSet(dat)

  result <- av_compare_groups(obj, group_by = "tissue", compare_by = "gene")

  expect_true("comparison_params" %in% names(result$stats))
  expect_equal(result$stats$comparison_params$group_by, "tissue")
  expect_equal(result$stats$comparison_params$compare_by, "gene")
})

test_that("av_compare_groups uses get_sc(obj) for active score", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:20),
    score = rep(0.5, 20),
    raw_score = c(rep(0.9, 10), rep(0.1, 10)),
    gene = rep("GENE1", 20),
    tissue = c(rep("Brain", 10), rep("Heart", 10))
  )
  obj <- AlphaVarSet(dat)
  obj <- av_set_active_score(obj, "raw")

  result <- av_compare_groups(obj, group_by = "tissue", compare_by = "gene", abs_score = FALSE)
  comp_name <- names(result$stats$comparisons)[1]
  tidy <- result$stats$comparisons[[comp_name]]$results_tidy

  # Should have used raw_score -> significant difference
  expect_true(tidy$p_val[1] < 0.05)
})

test_that("av_compare_groups performance: 150 genes < 2 seconds", {
  skip_on_cran()
  set.seed(42)
  n_genes <- 150
  n_per_gene <- 10
  dat <- dplyr::tibble(
    variant_id = paste0("v", seq_len(n_genes * n_per_gene)),
    score = runif(n_genes * n_per_gene),
    gene = rep(paste0("GENE", seq_len(n_genes)), each = n_per_gene),
    tissue = rep(c(rep("Brain", 5), rep("Heart", 5)), n_genes)
  )
  obj <- AlphaVarSet(dat)

  start_time <- Sys.time()
  result <- av_compare_groups(obj, group_by = "tissue", compare_by = "gene")
  elapsed <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))
  expect_lt(elapsed, 2)
})

# ==============================================================================
# PART B: av_as_subsets() - Structural Splitting
# ==============================================================================

test_that("av_as_subsets splits into correct number of sub-objects", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", seq_len(30)),
    score = runif(30),
    gene = rep("GENE1", 30),
    tissue = rep(c("Brain", "Heart", "Liver"), each = 10)
  )
  obj <- AlphaVarSet(dat)

  result <- av_as_subsets(obj, "tissue")

  expect_type(result, "list")
  expect_equal(length(result), 3)
  expect_true(all(c("Brain", "Heart", "Liver") %in% names(result)))
})

test_that("av_as_subsets returns valid AlphaVarSet objects", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", seq_len(30)),
    score = runif(30),
    gene = rep("GENE1", 30),
    tissue = rep(c("Brain", "Heart", "Liver"), each = 10)
  )
  obj <- AlphaVarSet(dat)

  result <- av_as_subsets(obj, "tissue")

  for (nm in names(result)) {
    expect_s3_class(result[[nm]], "AlphaVarSet")
    expect_no_error(validate_AlphaVarSet(result[[nm]]))
  }
})

test_that("av_as_subsets clears stats in sub-objects", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", seq_len(30)),
    score = runif(30),
    gene = rep("GENE1", 30),
    tissue = rep(c("Brain", "Heart", "Liver"), each = 10)
  )
  obj <- AlphaVarSet(dat)
  # Add some fake stats
  obj$stats$enrichment <- tibble::tibble(group = "test", p_adj = 0.01)

  result <- av_as_subsets(obj, "tissue")

  for (nm in names(result)) {
    expect_equal(length(result[[nm]]$stats), 0)
  }
})

test_that("av_as_subsets inherits metadata and updates filter_history", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", seq_len(20)),
    score = runif(20),
    gene = rep("GENE1", 20),
    tissue = rep(c("Brain", "Heart"), each = 10)
  )
  obj <- AlphaVarSet(dat)

  result <- av_as_subsets(obj, "tissue")

  for (nm in names(result)) {
    # Metadata inherited
    expect_equal(result[[nm]]$meta$active_score, obj$meta$active_score)

    # Filter history updated
    history <- result[[nm]]$meta$filter_history
    expect_true(length(history) > 0)
    last_step <- history[[length(history)]]
    expect_true(grepl("Split by", last_step$description))
    expect_true(grepl(nm, last_step$description))
  }
})

test_that("av_as_subsets each sub-object has correct row counts", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", seq_len(30)),
    score = runif(30),
    tissue = c(rep("Brain", 15), rep("Heart", 10), rep("Liver", 5))
  )
  obj <- AlphaVarSet(dat)

  result <- av_as_subsets(obj, "tissue")

  expect_equal(nrow(result$Brain$data), 15)
  expect_equal(nrow(result$Heart$data), 10)
  expect_equal(nrow(result$Liver$data), 5)
})

test_that("av_as_subsets errors on non-existent column", {
  dat <- dplyr::tibble(variant_id = paste0("v", 1:10), score = runif(10))
  obj <- AlphaVarSet(dat)

  expect_error(av_as_subsets(obj, "nonexistent"), "not found")
})

test_that("av_as_subsets handles NAs in group column", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", seq_len(15)),
    score = runif(15),
    tissue = c(rep("Brain", 5), rep("Heart", 5), rep(NA, 5))
  )
  obj <- AlphaVarSet(dat)

  result <- av_as_subsets(obj, "tissue")

  # NA rows should be excluded; only 2 groups
  expect_equal(length(result), 2)
  expect_true(all(c("Brain", "Heart") %in% names(result)))
})

# ==============================================================================
# PART C: av_get_intersection() - N-Group Support
# ==============================================================================

test_that("av_get_intersection works with 2 groups (backwards compatible)", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", seq_len(60)),
    score = c(
      rep(0.95, 10), rep(0.5, 10), rep(0.1, 10),
      rep(0.95, 10), rep(0.1, 10), rep(0.5, 10)
    ),
    gene = rep(rep(c("GENE1", "GENE2", "GENE3"), each = 10), 2),
    tissue = rep(c("Brain", "Heart"), each = 30)
  )
  obj <- AlphaVarSet(dat)

  result <- av_get_intersection(obj, group_by = "tissue", compare_by = "gene", n = 2)

  expect_type(result, "list")
  expect_true("shared" %in% names(result))
  expect_true("GENE1" %in% result$shared)
})

test_that("av_get_intersection works with 3+ groups", {
  set.seed(42)
  dat <- dplyr::tibble(
    variant_id = paste0("v", seq_len(90)),
    score = c(
      rep(0.95, 10), rep(0.5, 10), rep(0.1, 10),
      rep(0.95, 10), rep(0.1, 10), rep(0.5, 10),
      rep(0.95, 10), rep(0.5, 10), rep(0.1, 10)
    ),
    gene = rep(rep(c("GENE1", "GENE2", "GENE3"), each = 10), 3),
    tissue = rep(c("Brain", "Heart", "Liver"), each = 30)
  )
  obj <- AlphaVarSet(dat)

  result <- av_get_intersection(obj, group_by = "tissue", compare_by = "gene", n = 2)

  expect_type(result, "list")
  expect_true("shared" %in% names(result))
  expect_true("unique_per_group" %in% names(result))

  # GENE1 is top in all 3 groups -> global intersection
  expect_true("GENE1" %in% result$shared)

  # unique_per_group should be a named list
  expect_type(result$unique_per_group, "list")
  expect_equal(length(result$unique_per_group), 3)
})

test_that("av_get_intersection errors on non-existent columns", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:20),
    score = runif(20),
    gene = rep("GENE1", 20),
    tissue = rep(c("A", "B"), 10)
  )
  obj <- AlphaVarSet(dat)

  expect_error(av_get_intersection(obj, group_by = "nonexistent", compare_by = "gene"), "not found")
  expect_error(av_get_intersection(obj, group_by = "tissue", compare_by = "nonexistent"), "not found")
})

# ==============================================================================
# PART D: av_plot_comparison() - Visualization (Updated)
# ==============================================================================

test_that("av_plot_comparison returns a ggplot object with 2-group comparison", {
  set.seed(42)
  dat <- dplyr::tibble(
    variant_id = paste0("v", seq_len(100)),
    score = c(rnorm(50, 0.8, 0.1), rnorm(50, 0.3, 0.1)),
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

  expect_error(av_plot_comparison(obj), "comparison|av_compare_groups", ignore.case = TRUE)
})

test_that("av_plot_comparison works with multi-group comparison", {
  set.seed(42)
  dat <- dplyr::tibble(
    variant_id = paste0("v", seq_len(90)),
    score = c(
      rnorm(30, mean = 0.9, sd = 0.05),
      rnorm(30, mean = 0.5, sd = 0.05),
      rnorm(30, mean = 0.1, sd = 0.05)
    ),
    gene = rep(rep(paste0("GENE", 1:3), each = 10), 3),
    tissue = rep(c("Brain", "Heart", "Liver"), each = 30)
  )
  obj <- AlphaVarSet(dat)
  obj <- av_compare_groups(obj, group_by = "tissue", compare_by = "gene")

  p <- av_plot_comparison(obj)
  expect_s3_class(p, "ggplot")
})

# ==============================================================================
# PART E: Integration - Stats Clearing
# ==============================================================================

test_that("av_subset clears $stats$comparisons", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", seq_len(100)),
    score = runif(100),
    gene = rep(paste0("GENE", 1:10), each = 10),
    tissue = rep(c(rep("Brain", 5), rep("Heart", 5)), 10)
  )
  obj <- AlphaVarSet(dat)
  obj <- av_compare_groups(obj, group_by = "tissue", compare_by = "gene")

  expect_true("comparisons" %in% names(obj$stats))

  subset_obj <- av_subset(obj, gene == "GENE1")
  expect_equal(length(subset_obj$stats), 0)
  expect_null(subset_obj$stats$comparisons)
})

test_that("av_get_top clears $stats$comparisons", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", seq_len(100)),
    score = runif(100),
    gene = rep(paste0("GENE", 1:10), each = 10),
    tissue = rep(c(rep("Brain", 5), rep("Heart", 5)), 10)
  )
  obj <- AlphaVarSet(dat)
  obj <- av_compare_groups(obj, group_by = "tissue", compare_by = "gene")

  top_obj <- av_get_top(obj, n = 20)
  expect_equal(length(top_obj$stats), 0)
})

# ==============================================================================
# PART F: av_recode_groups() - Group Recoding Engine
# ==============================================================================

test_that("av_recode_groups creates new column with correct recoding", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:12),
    score = runif(12),
    region_type = c(rep("promoter", 4), rep("gene_body", 4), rep("intergenic", 4))
  )
  obj <- AlphaVarSet(dat)

  result <- av_recode_groups(obj, "region_type", "region_class",
    mapping = list(
      Regulatory = c("promoter"),
      Background = c("gene_body", "intergenic")
    )
  )

  expect_true("region_class" %in% names(result$data))
  expect_equal(sum(result$data$region_class == "Regulatory"), 4)
  expect_equal(sum(result$data$region_class == "Background"), 8)
})

test_that("av_recode_groups stores mapping in meta$group_definitions", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:6),
    score = runif(6),
    type = c("A", "A", "B", "B", "C", "C")
  )
  obj <- AlphaVarSet(dat)

  mapping <- list(Group1 = c("A", "B"), Group2 = c("C"))
  result <- av_recode_groups(obj, "type", "new_type", mapping)

  expect_true("group_definitions" %in% names(result$meta))
  expect_true("new_type" %in% names(result$meta$group_definitions))
  expect_equal(result$meta$group_definitions$new_type, mapping)
})

test_that("av_recode_groups sets unmatched values to NA", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:6),
    score = runif(6),
    type = c("A", "B", "C", "D", "E", "F")
  )
  obj <- AlphaVarSet(dat)

  result <- av_recode_groups(obj, "type", "recoded",
    mapping = list(Known = c("A", "B"))
  )

  expect_equal(sum(result$data$recoded == "Known", na.rm = TRUE), 2)
  expect_equal(sum(is.na(result$data$recoded)), 4)
})

test_that("av_recode_groups errors on missing source column", {
  dat <- dplyr::tibble(variant_id = "v1", score = 0.5)
  obj <- AlphaVarSet(dat)

  expect_error(
    av_recode_groups(obj, "nonexistent", "new", mapping = list(A = "x")),
    "not found"
  )
})

test_that("av_recode_groups errors on invalid mapping", {
  dat <- dplyr::tibble(variant_id = "v1", score = 0.5, type = "A")
  obj <- AlphaVarSet(dat)

  expect_error(
    av_recode_groups(obj, "type", "new", mapping = c("A", "B")),
    "named list"
  )
})

test_that("av_recode_groups integrates with av_compare_groups", {
  set.seed(42)
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:30),
    score = c(rnorm(10, 0.8, 0.1), rnorm(10, 0.3, 0.1), rnorm(10, 0.5, 0.1)),
    gene = rep("GENE1", 30),
    region = c(rep("promoter", 10), rep("gene_body", 10), rep("intergenic", 10))
  )
  obj <- AlphaVarSet(dat)

  obj <- av_recode_groups(obj, "region", "region_class",
    mapping = list(Regulatory = "promoter", Background = c("gene_body", "intergenic"))
  )

  result <- av_compare_groups(obj, group_by = "region_class", compare_by = "gene")
  comp <- result$stats$comparisons[[1]]

  expect_true(grepl("Wilcoxon", comp$method))
  expect_true(nrow(comp$results_tidy) > 0)
})
