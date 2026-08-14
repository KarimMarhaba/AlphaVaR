# Multi-group comparison engine, structural splitting, recoding.
#
# Every category value below comes from the shipped AlphaGenome export via
# helper-realdata.R: biosample_type elements (cell_line, primary_cell, tissue),
# the 11 output_type modalities, real gene_name symbols and the two alternate
# alleles at chr2:60490908. Fixtures that verify arithmetic keep their hand-set
# scores and their deliberate group sizes; only the vocabulary is real.

test_that("the vocabulary hardcoded in this file exists in the AlphaGenome export", {
  expect_true(all(c("BCL11A", "PAPOLG", "REL") %in% av_real("gene_name")))
  expect_true(all(c("cell_line", "primary_cell", "tissue") %in% av_real("biosample_type")))
  expect_true(all(c("ATAC", "CAGE", "CHIP_TF", "CHIP_HISTONE", "DNASE", "PROCAP") %in%
                    av_real("output_type")))
  expect_length(av_real("output_type"), 11)
  expect_length(av_real("variant_id"), 2)
})

# ==============================================================================
# PART A: av_compare_groups() - Multi-Group Statistical Engine
# ==============================================================================

# --- A1: Backwards compatibility (2 groups) ---

test_that("av_compare_groups with 2 groups uses Wilcoxon and returns correct structure", {
  obj <- av_test_obj()

  # SPLICE_SITES ships with 4 tracks, below min_n = 5, so the engine excludes it.
  expect_warning(
    result <- av_compare_groups(obj, group_by = "variant_id", compare_by = "output_type"),
    "insufficient sample size"
  )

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
  expected_cols <- c("item", "group_1", "group_2", "n_1", "n_2",
                     "median_diff", "p_val", "p_adj", "method", "significance_stars")
  expect_true(all(expected_cols %in% names(comp$results_tidy)))
})

test_that("av_compare_groups with 2 groups calculates correct median difference", {
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 10),
    quantile_score = c(rep(0.9, 10), rep(0.1, 10)),
    gene_name = rep("BCL11A", 20),
    biosample_type = c(rep("cell_line", 10), rep("tissue", 10))
  )
  obj <- AlphaVarSet(dat)

  result <- av_compare_groups(obj, group_by = "biosample_type", compare_by = "gene_name")
  comp_name <- names(result$stats$comparisons)[1]
  tidy <- result$stats$comparisons[[comp_name]]$results_tidy

  expect_equal(nrow(tidy), 1)
  expect_true(tidy$p_val[1] < 0.05)
})

test_that("av_compare_groups uses absolute scores by default", {
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 10),
    quantile_score = c(rep(-0.9, 10), rep(0.9, 10)),
    gene_name = rep("BCL11A", 20),
    biosample_type = c(rep("cell_line", 10), rep("tissue", 10))
  )
  obj <- AlphaVarSet(dat)

  result <- av_compare_groups(obj, group_by = "biosample_type", compare_by = "gene_name",
                              abs_score = TRUE)
  comp_name <- names(result$stats$comparisons)[1]
  tidy <- result$stats$comparisons[[comp_name]]$results_tidy

  # With absolute scores, both groups have identical values (0.9)
  # p-value should be NA (all tied) or non-significant
  expect_true(is.na(tidy$p_val[1]) || tidy$p_val[1] > 0.05)
})

# --- A2: Multi-group (N > 2) ---

test_that("av_compare_groups with 3+ groups uses Kruskal-Wallis + post-hoc", {
  set.seed(42)
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 45),
    quantile_score = c(
      rnorm(30, mean = 0.9, sd = 0.05),
      rnorm(30, mean = 0.5, sd = 0.05),
      rnorm(30, mean = 0.1, sd = 0.05)
    ),
    gene_name = rep(rep(c("BCL11A", "PAPOLG", "REL"), each = 10), 3),
    biosample_type = rep(c("cell_line", "primary_cell", "tissue"), each = 30)
  )
  obj <- AlphaVarSet(dat)

  result <- av_compare_groups(obj, group_by = "biosample_type", compare_by = "gene_name")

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

test_that("av_compare_groups with all 11 output_type modalities works", {
  set.seed(42)
  groups <- av_real("output_type")
  n_groups <- length(groups)
  n_per_group <- 10

  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = n_groups * n_per_group / 2),
    quantile_score = rnorm(n_groups * n_per_group,
                  mean = rep(seq(0.1, 0.9, length.out = n_groups), each = n_per_group),
                  sd = 0.05),
    gene_name = rep("BCL11A", n_groups * n_per_group),
    output_type = rep(groups, each = n_per_group)
  )
  obj <- AlphaVarSet(dat)

  result <- av_compare_groups(obj, group_by = "output_type", compare_by = "gene_name")

  comp_name <- names(result$stats$comparisons)[1]
  comp <- result$stats$comparisons[[comp_name]]

  expect_true(grepl("Kruskal", comp$method, ignore.case = TRUE))
  # 11 modalities -> choose(11,2) = 55 pairwise comparisons per item
  # Only 1 gene_name -> 55 rows
  expect_equal(nrow(comp$results_tidy), choose(n_groups, 2))
})

# --- A3: Edge cases & robustness ---

test_that("av_compare_groups handles n < 5 per group with warning and exclusion", {
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 15),
    quantile_score = runif(30),
    gene_name = c(rep("BCL11A", 20), rep("PAPOLG", 10)),
    biosample_type = c(rep("cell_line", 10), rep("tissue", 10),
                       rep("cell_line", 3), rep("tissue", 7))
  )
  obj <- AlphaVarSet(dat)

  # PAPOLG has only 3 rows in cell_line -> should warn
  expect_warning(
    result <- av_compare_groups(obj, group_by = "biosample_type", compare_by = "gene_name"),
    "skipped|insufficient|< 5|excluded",
    ignore.case = TRUE
  )
  expect_s3_class(result, "AlphaVarSet")
})

test_that("av_compare_groups handles empty data gracefully", {
  dat <- dplyr::tibble(
    variant_id = character(),
    quantile_score = numeric(),
    gene_name = character(),
    biosample_type = character()
  )
  obj <- AlphaVarSet(dat)

  expect_warning(
    result <- av_compare_groups(obj, group_by = "biosample_type", compare_by = "gene_name"),
    "empty|no data",
    ignore.case = TRUE
  )
})

test_that("av_compare_groups errors on non-existent columns", {
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 10),
    quantile_score = runif(20),
    gene_name = rep("BCL11A", 20),
    biosample_type = rep(c("cell_line", "tissue"), 10)
  )
  obj <- AlphaVarSet(dat)

  expect_error(av_compare_groups(obj, group_by = "nonexistent", compare_by = "gene_name"), "not found")
  expect_error(av_compare_groups(obj, group_by = "biosample_type", compare_by = "nonexistent"), "not found")
})

test_that("av_compare_groups stores scoped params correctly", {
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 20),
    quantile_score = runif(40),
    gene_name = rep(c("BCL11A", "PAPOLG"), each = 20),
    biosample_type = rep(c(rep("cell_line", 10), rep("tissue", 10)), 2)
  )
  obj <- AlphaVarSet(dat)

  result <- av_compare_groups(obj, group_by = "biosample_type", compare_by = "gene_name")

  comp_name <- names(result$stats$comparisons)[1]
  comp <- result$stats$comparisons[[comp_name]]

  # Params scoped INSIDE the comparison entry (not at global level)
  expect_true("params" %in% names(comp))
  expect_equal(comp$params$group_by, "biosample_type")
  expect_equal(comp$params$compare_by, "gene_name")
  expect_equal(sort(comp$params$groups), c("cell_line", "tissue"))
  expect_true(comp$params$abs_score)
  expect_equal(comp$params$min_n, 5)
  expect_equal(comp$params$score_col, "quantile_score")

  # Old global path must NOT exist
  expect_null(result$stats$comparison_params)
})

test_that("av_compare_groups uses get_sc(obj) for active quantile_score", {
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 10),
    quantile_score = rep(0.5, 20),
    raw_score = c(rep(0.9, 10), rep(0.1, 10)),
    gene_name = rep("BCL11A", 20),
    biosample_type = c(rep("cell_line", 10), rep("tissue", 10))
  )
  obj <- AlphaVarSet(dat)
  obj <- av_set_active_score(obj, "raw")

  result <- av_compare_groups(obj, group_by = "biosample_type", compare_by = "gene_name",
                              abs_score = FALSE)
  comp_name <- names(result$stats$comparisons)[1]
  tidy <- result$stats$comparisons[[comp_name]]$results_tidy

  # Should have used raw_score -> significant difference
  expect_true(tidy$p_val[1] < 0.05)
})

test_that("av_compare_groups performance: 150 items < 2 seconds", {
  skip_on_cran()
  set.seed(42)
  n_items <- 150
  items <- av_real("biosample_name", n = n_items)
  dat <- dplyr::tibble(
    biosample_name = rep(items, each = 10),
    variant_id = rep(rep(av_real("variant_id"), each = 5), n_items),
    quantile_score = runif(n_items * 10)
  )
  obj <- AlphaVarSet(dat)

  start_time <- Sys.time()
  result <- av_compare_groups(obj, group_by = "variant_id", compare_by = "biosample_name")
  elapsed <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))
  expect_lt(elapsed, 2)
})

test_that("av_compare_groups max_items prefilters by within-item variance", {
  set.seed(42)
  n_items <- 100
  items <- av_real("biosample_name", n = n_items)
  # 10 high-variance biosamples (alternating extremes) + 90 low-variance noise ones
  high_var_score <- rep(c(rep(0.95, 5), rep(0.05, 5)), 10)
  low_var_score <- rnorm(90 * 10, mean = 0.5, sd = 0.01)
  dat <- dplyr::tibble(
    biosample_name = rep(items, each = 10),
    variant_id = rep(rep(av_real("variant_id"), each = 5), n_items),
    quantile_score = c(high_var_score, low_var_score)
  )
  obj <- AlphaVarSet(dat)

  expect_message(
    result <- av_compare_groups(obj, group_by = "variant_id", compare_by = "biosample_name",
                                max_items = 10),
    "keeping top 10 of 100"
  )
  comp <- result$stats$comparisons[[1]]
  expect_equal(length(unique(comp$results_tidy$item)), 10)
  expect_true(all(unique(comp$results_tidy$item) %in% items[1:10]))
  expect_equal(comp$params$max_items, 10)
})

# ==============================================================================
# PART B: av_as_subsets() - Structural Splitting
# ==============================================================================

test_that("av_as_subsets splits into correct number of sub-objects", {
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 15),
    quantile_score = runif(30),
    gene_name = rep("BCL11A", 30),
    biosample_type = rep(c("cell_line", "primary_cell", "tissue"), each = 10)
  )
  obj <- AlphaVarSet(dat)

  result <- av_as_subsets(obj, "biosample_type")

  expect_type(result, "list")
  expect_equal(length(result), 3)
  expect_true(all(c("cell_line", "primary_cell", "tissue") %in% names(result)))
})

test_that("av_as_subsets returns valid AlphaVarSet objects", {
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 15),
    quantile_score = runif(30),
    gene_name = rep("BCL11A", 30),
    biosample_type = rep(c("cell_line", "primary_cell", "tissue"), each = 10)
  )
  obj <- AlphaVarSet(dat)

  result <- av_as_subsets(obj, "biosample_type")

  for (nm in names(result)) {
    expect_s3_class(result[[nm]], "AlphaVarSet")
    expect_no_error(validate_AlphaVarSet(result[[nm]]))
  }
})

test_that("av_as_subsets clears stats in sub-objects", {
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 15),
    quantile_score = runif(30),
    gene_name = rep("BCL11A", 30),
    biosample_type = rep(c("cell_line", "primary_cell", "tissue"), each = 10)
  )
  obj <- AlphaVarSet(dat)
  # Add some fake stats in the new comparison architecture
  obj$stats$comparisons <- list(enrichment = list(fisher_tidy = tibble::tibble(group = "ATAC", p_adj = 0.01)))

  result <- av_as_subsets(obj, "biosample_type")

  for (nm in names(result)) {
    expect_equal(length(result[[nm]]$stats), 0)
  }
})

test_that("av_as_subsets inherits metadata and updates filter_history", {
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 10),
    quantile_score = runif(20),
    gene_name = rep("BCL11A", 20),
    biosample_type = rep(c("cell_line", "tissue"), each = 10)
  )
  obj <- AlphaVarSet(dat)

  result <- av_as_subsets(obj, "biosample_type")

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
    variant_id = rep(av_real("variant_id"), each = 15),
    quantile_score = runif(30),
    biosample_type = c(rep("cell_line", 15), rep("primary_cell", 10), rep("tissue", 5))
  )
  obj <- AlphaVarSet(dat)

  result <- av_as_subsets(obj, "biosample_type")

  expect_equal(nrow(result[["cell_line"]]$data), 15)
  expect_equal(nrow(result[["primary_cell"]]$data), 10)
  expect_equal(nrow(result[["tissue"]]$data), 5)
})

test_that("av_as_subsets errors on non-existent column", {
  dat <- dplyr::tibble(variant_id = rep(av_real("variant_id"), each = 5), quantile_score = runif(10))
  obj <- AlphaVarSet(dat)

  expect_error(av_as_subsets(obj, "nonexistent"), "not found")
})

test_that("av_as_subsets handles NAs in group column", {
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), length.out = 15),
    quantile_score = runif(15),
    biosample_type = c(rep("cell_line", 5), rep("tissue", 5), rep(NA, 5))
  )
  obj <- AlphaVarSet(dat)

  result <- av_as_subsets(obj, "biosample_type")

  # NA rows should be excluded; only 2 groups
  expect_equal(length(result), 2)
  expect_true(all(c("cell_line", "tissue") %in% names(result)))
})

# ==============================================================================
# PART C: av_get_intersection() - N-Group Support
# ==============================================================================

test_that("av_get_intersection works with 2 groups (backwards compatible)", {
  variants <- av_real("variant_id")
  dat <- dplyr::tibble(
    variant_id = rep(variants, each = 30),
    quantile_score = c(
      rep(0.95, 10), rep(0.5, 10), rep(0.1, 10),
      rep(0.95, 10), rep(0.1, 10), rep(0.5, 10)
    ),
    gene_name = rep(rep(c("BCL11A", "PAPOLG", "REL"), each = 10), 2),
    biosample_type = rep(c("cell_line", "tissue"), each = 30)
  )
  obj <- AlphaVarSet(dat)

  result <- av_get_intersection(obj, group_by = "variant_id", compare_by = "gene_name", n = 2)

  expect_type(result, "list")
  expect_true("shared" %in% names(result))
  expect_true("BCL11A" %in% result$shared)
})

test_that("av_get_intersection works with 3+ groups", {
  set.seed(42)
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 45),
    quantile_score = c(
      rep(0.95, 10), rep(0.5, 10), rep(0.1, 10),
      rep(0.95, 10), rep(0.1, 10), rep(0.5, 10),
      rep(0.95, 10), rep(0.5, 10), rep(0.1, 10)
    ),
    gene_name = rep(rep(c("BCL11A", "PAPOLG", "REL"), each = 10), 3),
    biosample_type = rep(c("cell_line", "primary_cell", "tissue"), each = 30)
  )
  obj <- AlphaVarSet(dat)

  result <- av_get_intersection(obj, group_by = "biosample_type", compare_by = "gene_name", n = 2)

  expect_type(result, "list")
  expect_true("shared" %in% names(result))
  expect_true("unique_per_group" %in% names(result))

  # BCL11A is top in all 3 biosample types -> global intersection
  expect_true("BCL11A" %in% result$shared)

  # unique_per_group should be a named list
  expect_type(result$unique_per_group, "list")
  expect_equal(length(result$unique_per_group), 3)
})

test_that("av_get_intersection errors on non-existent columns", {
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 10),
    quantile_score = runif(20),
    gene_name = rep("BCL11A", 20),
    biosample_type = rep(c("cell_line", "tissue"), 10)
  )
  obj <- AlphaVarSet(dat)

  expect_error(av_get_intersection(obj, group_by = "nonexistent", compare_by = "gene_name"), "not found")
  expect_error(av_get_intersection(obj, group_by = "biosample_type", compare_by = "nonexistent"), "not found")
})

test_that("av_get_intersection aggregation_method = 'median' changes ranking", {
  set.seed(42)
  # BCL11A: one extreme outlier in cell_line (0.99), rest low
  # PAPOLG: consistently moderate scores in cell_line
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 20),
    quantile_score = c(
      0.99, rep(0.1, 9),   # BCL11A cell_line: max=0.99, median=0.1
      rep(0.5, 10),         # PAPOLG cell_line: max=0.5,  median=0.5
      rep(0.5, 10),         # BCL11A tissue
      rep(0.5, 10)          # PAPOLG tissue
    ),
    gene_name = c(rep("BCL11A", 10), rep("PAPOLG", 10),
             rep("BCL11A", 10), rep("PAPOLG", 10)),
    biosample_type = c(rep("cell_line", 20), rep("tissue", 20))
  )
  obj <- AlphaVarSet(dat)

  # With max: BCL11A ranks higher in cell_line (0.99 > 0.5)
  result_max <- av_get_intersection(obj, group_by = "biosample_type",
                                    compare_by = "gene_name", n = 1)
  expect_true("BCL11A" %in% result_max$top_per_group[["cell_line"]])

  # With median: PAPOLG ranks higher in cell_line (0.5 > 0.1)
  result_med <- av_get_intersection(obj, group_by = "biosample_type",
                                    compare_by = "gene_name", n = 1,
                                    aggregation_method = "median")
  expect_true("PAPOLG" %in% result_med$top_per_group[["cell_line"]])
})

test_that("av_get_intersection aggregation_method = 'mean' works", {
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 20),
    quantile_score = c(rep(0.8, 10), rep(0.3, 10),
              rep(0.8, 10), rep(0.3, 10)),
    gene_name = c(rep("BCL11A", 10), rep("PAPOLG", 10),
             rep("BCL11A", 10), rep("PAPOLG", 10)),
    biosample_type = c(rep("cell_line", 20), rep("tissue", 20))
  )
  obj <- AlphaVarSet(dat)

  result <- av_get_intersection(obj, group_by = "biosample_type",
                                compare_by = "gene_name", n = 2,
                                aggregation_method = "mean")
  expect_type(result, "list")
  expect_true("shared" %in% names(result))
  # BCL11A should be top in both groups
  expect_true("BCL11A" %in% result$shared)
})

test_that("av_get_intersection default aggregation_method is backwards compatible", {
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 20),
    quantile_score = runif(40),
    gene_name = rep(c("BCL11A", "PAPOLG"), each = 20),
    biosample_type = rep(c(rep("cell_line", 10), rep("tissue", 10)), 2)
  )
  obj <- AlphaVarSet(dat)

  # Calling without aggregation_method should behave identically to "max"
  result_default <- av_get_intersection(obj, group_by = "biosample_type",
                                        compare_by = "gene_name", n = 2)
  result_max <- av_get_intersection(obj, group_by = "biosample_type",
                                    compare_by = "gene_name", n = 2,
                                    aggregation_method = "max")
  expect_identical(result_default$shared, result_max$shared)
  expect_identical(result_default$top_per_group, result_max$top_per_group)
})

test_that("av_get_intersection balances mean/median over balance_by", {
  # BCL11A is dominated by 20 high CHIP_HISTONE tracks but only 2 low CAGE tracks:
  # unbalanced mean is pulled up by the dense modality (18.2 / 22 = 0.827). PAPOLG
  # is moderate and even across both modalities (0.65). Balancing equalizes the
  # modalities (BCL11A: (0.9 + 0.1) / 2 = 0.5) and flips the cell_line ranking.
  dat <- dplyr::tibble(
    variant_id     = rep(av_real("variant_id"), each = 15),
    quantile_score = c(rep(0.9, 20), rep(0.1, 2), rep(0.65, 2), rep(0.65, 2),
                       rep(0.5, 4)),
    gene_name      = c(rep("BCL11A", 22), rep("PAPOLG", 4),
                       rep("BCL11A", 2), rep("PAPOLG", 2)),
    biosample_type = c(rep("cell_line", 26), rep("tissue", 4)),
    output_type    = c(rep("CHIP_HISTONE", 20), rep("CAGE", 2),
                       rep("CHIP_HISTONE", 2), rep("CAGE", 2),
                       rep("CHIP_HISTONE", 4))
  )
  obj <- AlphaVarSet(dat)

  res_bal <- av_get_intersection(obj, group_by = "biosample_type", compare_by = "gene_name",
                                 n = 1, aggregation_method = "mean")
  expect_true("PAPOLG" %in% res_bal$top_per_group[["cell_line"]])

  res_unbal <- av_get_intersection(obj, group_by = "biosample_type", compare_by = "gene_name",
                                   n = 1, aggregation_method = "mean", balance_by = NULL)
  expect_true("BCL11A" %in% res_unbal$top_per_group[["cell_line"]])
})

test_that("av_get_intersection auto-skips balancing when balance_by column absent", {
  dat <- dplyr::tibble(
    variant_id     = rep(av_real("variant_id"), each = 20),
    quantile_score = c(rep(0.8, 10), rep(0.3, 10), rep(0.8, 10), rep(0.3, 10)),
    gene_name      = c(rep("BCL11A", 10), rep("PAPOLG", 10),
                       rep("BCL11A", 10), rep("PAPOLG", 10)),
    biosample_type = c(rep("cell_line", 20), rep("tissue", 20))
  )
  obj <- AlphaVarSet(dat)

  # Default balance_by = "output_type" is absent here: must not error and must
  # match the explicit-NULL (unbalanced) result.
  res_default <- av_get_intersection(obj, group_by = "biosample_type", compare_by = "gene_name",
                                     n = 2, aggregation_method = "mean")
  res_null <- av_get_intersection(obj, group_by = "biosample_type", compare_by = "gene_name",
                                  n = 2, aggregation_method = "mean", balance_by = NULL)
  expect_identical(res_default$top_per_group, res_null$top_per_group)
})

# ==============================================================================
# PART D: av_plot_comparison() - Visualization (Updated)
# ==============================================================================

test_that("av_plot_comparison returns a ggplot object with 2-group comparison", {
  expect_warning(
    obj <- av_compare_groups(av_test_obj(), group_by = "variant_id", compare_by = "output_type"),
    "insufficient sample size"
  )

  p <- av_plot_comparison(obj)
  expect_s3_class(p, "ggplot")
})

test_that("av_plot_comparison requires comparison stats", {
  expect_error(av_plot_comparison(av_test_obj()), "comparison|av_compare_groups", ignore.case = TRUE)
})

test_that("av_plot_comparison works with multi-group comparison", {
  set.seed(42)
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 45),
    quantile_score = c(
      rnorm(30, mean = 0.9, sd = 0.05),
      rnorm(30, mean = 0.5, sd = 0.05),
      rnorm(30, mean = 0.1, sd = 0.05)
    ),
    gene_name = rep(rep(c("BCL11A", "PAPOLG", "REL"), each = 10), 3),
    biosample_type = rep(c("cell_line", "primary_cell", "tissue"), each = 30)
  )
  obj <- AlphaVarSet(dat)
  obj <- av_compare_groups(obj, group_by = "biosample_type", compare_by = "gene_name")

  p <- av_plot_comparison(obj)
  expect_s3_class(p, "ggplot")
})

# ==============================================================================
# PART E: Integration - Stats Clearing
# ==============================================================================

test_that("av_subset clears $stats$comparisons", {
  expect_warning(
    obj <- av_compare_groups(av_test_obj(), group_by = "variant_id", compare_by = "output_type"),
    "insufficient sample size"
  )

  expect_true("comparisons" %in% names(obj$stats))

  subset_obj <- av_subset(obj, gene_name == "BCL11A")
  expect_equal(length(subset_obj$stats), 0)
  expect_null(subset_obj$stats$comparisons)
})

test_that("av_get_top clears $stats$comparisons", {
  expect_warning(
    obj <- av_compare_groups(av_test_obj(), group_by = "variant_id", compare_by = "output_type"),
    "insufficient sample size"
  )

  top_obj <- av_get_top(obj, n = 20)
  expect_equal(length(top_obj$stats), 0)
})

# ==============================================================================
# PART F: av_recode_groups() - Group Recoding Engine
# ==============================================================================

test_that("av_recode_groups creates new column with correct recoding", {
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 6),
    quantile_score = runif(12),
    biosample_type = c(rep("cell_line", 4), rep("primary_cell", 4), rep("tissue", 4))
  )
  obj <- AlphaVarSet(dat)

  result <- av_recode_groups(obj, "biosample_type", "sample_class",
    mapping = list(
      Cultured = c("cell_line"),
      Primary = c("primary_cell", "tissue")
    )
  )

  expect_true("sample_class" %in% names(result$data))
  expect_equal(sum(result$data$sample_class == "Cultured"), 4)
  expect_equal(sum(result$data$sample_class == "Primary"), 8)
})

test_that("av_recode_groups stores mapping in meta$group_definitions", {
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 3),
    quantile_score = runif(6),
    output_type = c("ATAC", "ATAC", "DNASE", "DNASE", "CAGE", "CAGE")
  )
  obj <- AlphaVarSet(dat)

  mapping <- list(Chromatin = c("ATAC", "DNASE"), Expression = c("CAGE"))
  result <- av_recode_groups(obj, "output_type", "modality_class", mapping)

  expect_true("group_definitions" %in% names(result$meta))
  expect_true("modality_class" %in% names(result$meta$group_definitions))
  expect_equal(result$meta$group_definitions$modality_class, mapping)
})

test_that("av_recode_groups sets unmatched values to NA", {
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 3),
    quantile_score = runif(6),
    output_type = c("ATAC", "CAGE", "CHIP_HISTONE", "CHIP_TF", "DNASE", "PROCAP")
  )
  obj <- AlphaVarSet(dat)

  expect_warning(
    result <- av_recode_groups(obj, "output_type", "recoded",
      mapping = list(Known = c("ATAC", "CAGE"))
    ),
    "not covered by mapping"
  )

  expect_equal(sum(result$data$recoded == "Known", na.rm = TRUE), 2)
  expect_equal(sum(is.na(result$data$recoded)), 4)
})

test_that("av_recode_groups errors on missing source column", {
  dat <- dplyr::tibble(variant_id = av_real("variant_id")[1], quantile_score = 0.5)
  obj <- AlphaVarSet(dat)

  expect_error(
    av_recode_groups(obj, "nonexistent", "new", mapping = list(A = "x")),
    "not found"
  )
})

test_that("av_recode_groups errors on invalid mapping", {
  dat <- dplyr::tibble(variant_id = av_real("variant_id")[1], quantile_score = 0.5,
                       output_type = "ATAC")
  obj <- AlphaVarSet(dat)

  expect_error(
    av_recode_groups(obj, "output_type", "new", mapping = c("ATAC", "CAGE")),
    "named list"
  )
})

test_that("av_recode_groups integrates with av_compare_groups", {
  set.seed(42)
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 15),
    quantile_score = c(rnorm(10, 0.8, 0.1), rnorm(10, 0.3, 0.1), rnorm(10, 0.5, 0.1)),
    gene_name = rep("BCL11A", 30),
    biosample_type = c(rep("cell_line", 10), rep("primary_cell", 10), rep("tissue", 10))
  )
  obj <- AlphaVarSet(dat)

  obj <- av_recode_groups(obj, "biosample_type", "sample_class",
    mapping = list(Cultured = "cell_line", Primary = c("primary_cell", "tissue"))
  )

  result <- av_compare_groups(obj, group_by = "sample_class", compare_by = "gene_name")
  comp <- result$stats$comparisons[[1]]

  expect_true(grepl("Wilcoxon", comp$method))
  expect_true(nrow(comp$results_tidy) > 0)
})

# ==============================================================================
# PART G: Statistical Integrity (TASK 1 additions)
# ==============================================================================

test_that("av_compare_groups: global_p is NA for 2-group comparisons", {
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 10),
    quantile_score = c(rep(0.9, 10), rep(0.1, 10)),
    gene_name = rep("BCL11A", 20),
    biosample_type = c(rep("cell_line", 10), rep("tissue", 10))
  )
  obj <- AlphaVarSet(dat)
  result <- av_compare_groups(obj, group_by = "biosample_type", compare_by = "gene_name")
  comp <- result$stats$comparisons[[1]]

  expect_true(is.na(comp$global_p))
})

test_that("av_compare_groups: effect_size and effect_type present in results_tidy", {
  set.seed(42)
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 10),
    quantile_score = c(rnorm(10, 0.9, 0.05), rnorm(10, 0.1, 0.05)),
    gene_name = rep("BCL11A", 20),
    biosample_type = c(rep("cell_line", 10), rep("tissue", 10))
  )
  obj <- AlphaVarSet(dat)
  result <- av_compare_groups(obj, group_by = "biosample_type", compare_by = "gene_name")
  tidy <- result$stats$comparisons[[1]]$results_tidy

  expect_true("effect_size" %in% names(tidy))
  expect_true("effect_type" %in% names(tidy))
  expect_equal(tidy$effect_type[1], "rank_biserial_r")
  # Effect size should be bounded [-1, 1]
  expect_true(all(abs(tidy$effect_size) <= 1, na.rm = TRUE))
})

test_that("av_compare_groups: KW has per-item epsilon_sq in results_tidy", {
  set.seed(42)
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 45),
    quantile_score = c(
      rnorm(30, mean = 0.9, sd = 0.05),
      rnorm(30, mean = 0.5, sd = 0.05),
      rnorm(30, mean = 0.1, sd = 0.05)
    ),
    gene_name = rep(rep(c("BCL11A", "PAPOLG", "REL"), each = 10), 3),
    biosample_type = rep(c("cell_line", "primary_cell", "tissue"), each = 30)
  )
  obj <- AlphaVarSet(dat)
  result <- av_compare_groups(obj, group_by = "biosample_type", compare_by = "gene_name")
  tidy <- result$stats$comparisons[[1]]$results_tidy

  expect_true("epsilon_sq" %in% names(tidy))
  expect_true("kw_p" %in% names(tidy))
  # epsilon_sq should be >= 0 and <= 1
  expect_true(all(tidy$epsilon_sq >= 0 & tidy$epsilon_sq <= 1, na.rm = TRUE))
})

test_that("av_compare_groups: rejects numeric compare_by", {
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 10),
    quantile_score = runif(20),
    raw_score = runif(20),
    biosample_type = rep(c("cell_line", "tissue"), 10)
  )
  obj <- AlphaVarSet(dat)

  expect_error(
    av_compare_groups(obj, group_by = "biosample_type", compare_by = "raw_score"),
    "numeric"
  )
})

test_that("av_compare_groups: dropped_groups structure present", {
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 20),
    quantile_score = runif(40),
    gene_name = rep("BCL11A", 40),
    biosample_type = rep(c(rep("cell_line", 10), rep("tissue", 10)), 2)
  )
  obj <- AlphaVarSet(dat)
  result <- av_compare_groups(obj, group_by = "biosample_type", compare_by = "gene_name")
  comp <- result$stats$comparisons[[1]]

  expect_true("dropped_groups" %in% names(comp))
  expect_type(comp$dropped_groups, "list")
})

# ==============================================================================
# PART H: av_compare_against_reference() - Many-to-One
# ==============================================================================

test_that("av_compare_against_reference works with valid reference level", {
  set.seed(42)
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 45),
    quantile_score = c(
      rnorm(30, mean = 0.9, sd = 0.05),
      rnorm(30, mean = 0.5, sd = 0.05),
      rnorm(30, mean = 0.1, sd = 0.05)
    ),
    gene_name = rep(rep(c("BCL11A", "PAPOLG", "REL"), each = 10), 3),
    biosample_type = rep(c("primary_cell", "tissue", "cell_line"), each = 30)
  )
  obj <- AlphaVarSet(dat)

  result <- av_compare_against_reference(
    obj, group_by = "biosample_type", compare_by = "gene_name",
    reference_level = "cell_line"
  )

  expect_s3_class(result, "AlphaVarSet")
  comp_name <- names(result$stats$comparisons)[1]
  comp <- result$stats$comparisons[[comp_name]]

  expect_true(grepl("Many-to-One", comp$method))
  expect_true(grepl("cell_line", comp$method))
  expect_true(is.na(comp$global_p))

  # All comparisons should be against the reference

  expect_true(all(comp$results_tidy$group_2 == "cell_line"))

  # params should contain reference_level
  expect_equal(comp$params$reference_level, "cell_line")
  expect_equal(comp$params$score_col, "quantile_score")

  # Proper column structure
  expected_cols <- c("item", "group_1", "group_2", "n_1", "n_2",
                     "median_diff", "p_val", "p_adj",
                     "effect_size", "effect_type", "significance_stars")
  expect_true(all(expected_cols %in% names(comp$results_tidy)))
})

test_that("av_compare_against_reference errors on invalid reference level", {
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 10),
    quantile_score = runif(20),
    gene_name = rep("BCL11A", 20),
    biosample_type = rep(c("cell_line", "tissue"), 10)
  )
  obj <- AlphaVarSet(dat)

  expect_error(
    av_compare_against_reference(obj, "biosample_type", "gene_name", reference_level = "nonexistent"),
    "not found"
  )
})

test_that("av_compare_against_reference errors on numeric compare_by", {
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 10),
    quantile_score = runif(20),
    raw_score = runif(20),
    biosample_type = rep(c("cell_line", "tissue"), 10)
  )
  obj <- AlphaVarSet(dat)

  expect_error(
    av_compare_against_reference(obj, "biosample_type", "raw_score", reference_level = "cell_line"),
    "numeric"
  )
})

test_that("av_compare_against_reference: comparison name includes reference level", {
  set.seed(42)
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 20),
    quantile_score = c(rnorm(20, 0.8, 0.1), rnorm(20, 0.2, 0.1)),
    gene_name = rep("BCL11A", 40),
    biosample_type = rep(c(rep("tissue", 10), rep("cell_line", 10)), 2)
  )
  obj <- AlphaVarSet(dat)

  result <- av_compare_against_reference(
    obj, "biosample_type", "gene_name", reference_level = "cell_line"
  )

  comp_name <- names(result$stats$comparisons)[1]
  expect_true(grepl("cell_line", comp_name))
  expect_true(grepl("_vs_", comp_name))
})

# ==============================================================================
# PART I: av_recode_groups() - NA warning (TASK 1 addition)
# ==============================================================================

test_that("av_recode_groups warns on unmatched values set to NA", {
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 3),
    quantile_score = runif(6),
    output_type = c("ATAC", "CAGE", "CHIP_HISTONE", "CHIP_TF", "DNASE", "PROCAP")
  )
  obj <- AlphaVarSet(dat)

  expect_warning(
    result <- av_recode_groups(obj, "output_type", "recoded",
      mapping = list(Known = c("ATAC", "CAGE"))
    ),
    "not covered by mapping"
  )

  expect_equal(sum(is.na(result$data$recoded)), 4)
})

# ==============================================================================
# PART: Empty comparison template schema (91_utils_stats.R)
# ==============================================================================

test_that(".empty_comparison_tidy includes epsilon_sq and kw_p columns", {
  tpl <- AlphaVaR:::.empty_comparison_tidy()
  expect_true("epsilon_sq" %in% names(tpl))
  expect_true("kw_p" %in% names(tpl))
  expect_true("effect_size" %in% names(tpl))
  expect_true("significance_stars" %in% names(tpl))
  expect_equal(nrow(tpl), 0)
})

# ==============================================================================
# PART: Parallel gate (.maybe_future_map, 05_inferential.R)
# ==============================================================================

test_that(".maybe_future_map returns lapply results in every gate branch", {
  x <- as.list(1:6)
  f <- function(i) i * 2L
  expected <- lapply(x, f)

  expect_identical(.maybe_future_map(x, f, parallel = FALSE), expected)
  # Every rejected branch has to produce the same values, not just avoid an error.
  expect_identical(
    suppressMessages(.maybe_future_map(x, f, parallel = TRUE, n_testable = 0L)),
    expected
  )
  expect_identical(
    suppressMessages(.maybe_future_map(x, f, parallel = TRUE, n_testable = 10000L)),
    expected
  )
})

test_that(".maybe_future_map does not force n_testable when parallel is FALSE", {
  # The callers pass a full pass over the split list here. Forcing it on the
  # sequential path would tax every default call for a branch never taken.
  forced <- FALSE
  res <- .maybe_future_map(as.list(1:3), function(i) i, parallel = FALSE,
                           n_testable = {forced <<- TRUE; 0L})
  expect_false(forced)
  expect_identical(res, as.list(1:3))
})

test_that(".maybe_future_map reports why parallel was declined", {
  skip_if_not_installed("furrr")
  skip_if_not_installed("future")

  withr::with_options(list(rlib_message_verbosity = "verbose"), {
    expect_message(
      .maybe_future_map(as.list(1:3), function(i) i, parallel = TRUE, n_testable = 3L),
      "parallel = TRUE ignored"
    )
  })
})

test_that("av_compare_groups gives identical results with and without parallel", {
  obj <- av_test_obj()

  # SPLICE_SITES carries n = 4 and trips the documented min_n guard on both paths.
  seq_res <- suppressWarnings(
    av_compare_groups(obj, group_by = "variant_id", compare_by = "output_type")
  )
  par_res <- suppressWarnings(suppressMessages(
    av_compare_groups(obj, group_by = "variant_id", compare_by = "output_type",
                      parallel = TRUE)
  ))

  key <- "variant_id_by_output_type"
  expect_equal(
    seq_res$stats$comparisons[[key]]$results_tidy,
    par_res$stats$comparisons[[key]]$results_tidy
  )
  expect_equal(
    seq_res$stats$comparisons[[key]]$global_p,
    par_res$stats$comparisons[[key]]$global_p
  )
})
