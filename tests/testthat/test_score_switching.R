# Tests for TASK_09: Score Switching (Quantile vs Raw)

# --- av_get_scores() accessor --------------------------------------------------

test_that("av_get_scores returns quantile scores by default", {
  test_data <- tibble::tibble(
    variant_id = c("chr1:100:A>G", "chr1:200:C>T", "chr1:300:G>A"),
    score = c(-0.5, 0.8, 0.3),
    raw_score = c(-2.1, 4.5, 1.0)
  )
  obj <- AlphaVarSet(test_data, meta = list(filename = "test.csv"))

  result <- av_get_scores(obj)
  expect_equal(result, c(-0.5, 0.8, 0.3))
  expect_true(is.numeric(result))
  expect_length(result, 3L)
})

test_that("av_get_scores returns raw scores after switching", {
  test_data <- tibble::tibble(
    variant_id = c("chr1:100:A>G", "chr1:200:C>T"),
    score = c(-0.5, 0.8),
    raw_score = c(-2.1, 4.5)
  )
  obj <- AlphaVarSet(test_data, meta = list(filename = "test.csv"))
  obj <- av_set_active_score(obj, "raw")

  expect_equal(av_get_scores(obj), c(-2.1, 4.5))
})

test_that("av_get_scores errors on invalid object", {
  expect_error(av_get_scores(list(data = 1)), "not of class")
})

test_that("av_get_scores errors when active column is missing", {
  test_data <- tibble::tibble(
    variant_id = c("chr1:100:A>G"),
    score = 0.5
  )
  obj <- AlphaVarSet(test_data, meta = list(filename = "test.csv"))
  # Manually set active to a non-existent column

  obj$meta$active_score <- "raw_score"

  expect_error(av_get_scores(obj), "not found")
})

# --- Constructor & get_sc() ----------------------------------------------------

test_that("AlphaVarSet constructor sets default active_score", {
  # Create minimal test object
  test_data <- tibble::tibble(
    variant_id = c("chr1:100:A>G", "chr1:200:C>T"),
    score = c(-0.5, 0.8)
  )
  
  obj <- AlphaVarSet(test_data, meta = list(filename = "test.csv"))
  
  expect_equal(obj$meta$active_score, "score")
})

test_that("get_sc returns active_score from meta", {
  test_data <- tibble::tibble(
    variant_id = c("chr1:100:A>G", "chr1:200:C>T"),
    score = c(-0.5, 0.8),
    raw_score = c(-0.3, 0.6)
  )
  
  obj <- AlphaVarSet(test_data, meta = list(filename = "test.csv"))
  
  # Default should be "score"
  expect_equal(get_sc(obj), "score")
  
  # After changing meta, should return new value
  obj$meta$active_score <- "raw_score"
  expect_equal(get_sc(obj), "raw_score")
})

test_that("get_sc falls back to 'score' for legacy objects", {
  test_data <- tibble::tibble(
    variant_id = c("chr1:100:A>G", "chr1:200:C>T"),
    score = c(-0.5, 0.8)
  )
  
  # Create object and manually remove active_score (simulating legacy)
  obj <- AlphaVarSet(test_data, meta = list(filename = "test.csv"))
  obj$meta$active_score <- NULL
  
  expect_equal(get_sc(obj), "score")
})

test_that("av_set_active_score switches to raw mode", {
  test_data <- tibble::tibble(
    variant_id = c("chr1:100:A>G", "chr1:200:C>T"),
    score = c(-0.5, 0.8),
    raw_score = c(-0.3, 0.6)
  )
  
  obj <- AlphaVarSet(test_data, meta = list(filename = "test.csv"))
  
  obj <- av_set_active_score(obj, "raw")
  
  expect_equal(obj$meta$active_score, "raw_score")
})

test_that("av_set_active_score switches back to quantile mode", {
  test_data <- tibble::tibble(
    variant_id = c("chr1:100:A>G", "chr1:200:C>T"),
    score = c(-0.5, 0.8),
    raw_score = c(-0.3, 0.6)
  )
  
  obj <- AlphaVarSet(test_data, meta = list(filename = "test.csv"))
  obj$meta$active_score <- "raw_score"
  
  obj <- av_set_active_score(obj, "quantile")
  
  expect_equal(obj$meta$active_score, "score")
})

test_that("av_set_active_score clears stats when switching", {
  test_data <- tibble::tibble(
    variant_id = paste0("chr1:", seq(100, 600, by = 100), ":A>G"),
    score = c(-0.2, 0.3, -0.6, 0.7, -0.4, 0.5),
    raw_score = c(-0.1, 0.2, -0.4, 0.5, -0.3, 0.4),
    modality = rep(c("ATAC", "H3K27ac"), 3)
  )
  
  obj <- AlphaVarSet(test_data, meta = list(filename = "test.csv"))
  
  # Run enrichment to populate stats
  obj <- av_calc_enrichment(obj, group_by = "modality", threshold = 0.3)
  expect_true(length(obj$stats) > 0)
  
  # Switch score type - stats should be cleared
  obj <- av_set_active_score(obj, "raw")
  
  expect_equal(length(obj$stats), 0)
})

test_that("av_set_active_score errors when raw_score missing", {
  test_data <- tibble::tibble(
    variant_id = c("chr1:100:A>G", "chr1:200:C>T"),
    score = c(-0.5, 0.8)
  )
  
  obj <- AlphaVarSet(test_data, meta = list(filename = "test.csv"))
  
  expect_error(
    av_set_active_score(obj, "raw"),
    "raw_score.*not found"
  )
})

test_that("av_set_active_score does not clear stats when mode unchanged", {
  test_data <- tibble::tibble(
    variant_id = paste0("chr1:", seq(100, 600, by = 100), ":A>G"),
    score = c(-0.2, 0.3, -0.6, 0.7, -0.4, 0.5),
    raw_score = c(-0.1, 0.2, -0.4, 0.5, -0.3, 0.4),
    modality = rep(c("ATAC", "H3K27ac"), 3)
  )
  
  obj <- AlphaVarSet(test_data, meta = list(filename = "test.csv"))
  obj <- av_calc_enrichment(obj, group_by = "modality", threshold = 0.3)
  
  n_stats_before <- length(obj$stats)
  
  # Set to same mode - should not clear
  obj <- av_set_active_score(obj, "quantile")
  
  expect_equal(length(obj$stats), n_stats_before)
})

test_that("av_calc_enrichment uses active score column", {
  test_data <- tibble::tibble(
    variant_id = paste0("chr1:", seq(100, 1000, by = 100), ":A>G"),
    score = c(-0.2, 0.3, -0.6, 0.7, -0.4, 0.5, -0.8, 0.9, -0.1, 0.2),
    raw_score = c(-5, 1, -10, 2, -3, 4, -15, 8, -1, 0.5),
    modality = rep(c("ATAC", "H3K27ac"), 5)
  )
  
  obj <- AlphaVarSet(test_data, meta = list(filename = "test.csv"))
  
  # Calculate with quantile score
  obj_q <- av_calc_enrichment(obj, group_by = "modality", threshold = 0.5)

  # Calculate with raw score
  obj <- av_set_active_score(obj, "raw")
  obj_r <- av_calc_enrichment(obj, group_by = "modality", threshold = 5)

  # Results should be different
  expect_false(identical(
    obj_q$stats$comparisons[["enrichment"]]$fisher_tidy,
    obj_r$stats$comparisons[["enrichment"]]$fisher_tidy
  ))

  # Params should indicate which score was used
  expect_equal(obj_r$stats$comparisons[["enrichment"]]$params$score_col, "raw_score")
})

test_that("av_import_csv imports raw_score when present", {
  # Use the actual test file that has raw_score
  test_file <- system.file("extdata", "example_scores_adjusted.csv", package = "AlphaVaR")
  skip_if(!file.exists(test_file), "Example file not found")
  
  obj <- av_import_csv(test_file)
  
  # Default active_score should be "score"
  expect_equal(obj$meta$active_score, "score")
})

test_that("av_aggregate_genes uses active score column", {
  test_data <- tibble::tibble(
    variant_id = paste0("chr1:", 1:10, ":A>G"),
    score = c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0),
    raw_score = c(1, 2, 3, 4, 5, 6, 7, 8, 9, 10),
    gene = rep(c("GENE1", "GENE2"), 5)
  )
  
  obj <- AlphaVarSet(test_data, meta = list(filename = "test.csv"))
  
  # With quantile score
  res_q <- av_aggregate_genes(obj, method = "max")
  
  # Switch to raw
  obj <- av_set_active_score(obj, "raw")
  res_r <- av_aggregate_genes(obj, method = "max")
  
  # Max scores should be different
  expect_false(identical(res_q$gene_score, res_r$gene_score))
})

test_that("av_plot_score_hybrid requires both score columns", {
  # Object with only quantile score
  test_data <- tibble::tibble(
    variant_id = c("chr1:100:A>G", "chr1:200:C>T"),
    score = c(-0.5, 0.8)
  )
  
  obj <- AlphaVarSet(test_data, meta = list(filename = "test.csv"))
  
  expect_error(
    av_plot_score_hybrid(obj),
    "raw_score.*not found"
  )
})

test_that("av_plot_score_hybrid creates plot with both scores", {
  test_data <- tibble::tibble(
    variant_id = paste0("chr1:", 1:100, ":A>G"),
    score = runif(100, -1, 1),
    raw_score = rnorm(100, 0, 5),
    modality = sample(c("ATAC", "H3K27ac"), 100, replace = TRUE)
  )
  
  obj <- AlphaVarSet(test_data, meta = list(filename = "test.csv"))
  
  p <- av_plot_score_hybrid(obj)
  
  expect_s3_class(p, "gg")
  expect_equal(p$labels$x, "Raw Score (Effect Magnitude)")
  expect_equal(p$labels$y, "Quantile Score (Rank-based)")
})

test_that("av_plot_score_hybrid respects color_by parameter", {
  test_data <- tibble::tibble(
    variant_id = paste0("chr1:", 1:100, ":A>G"),
    score = runif(100, -1, 1),
    raw_score = rnorm(100, 0, 5),
    modality = sample(c("ATAC", "H3K27ac"), 100, replace = TRUE)
  )
  
  obj <- AlphaVarSet(test_data, meta = list(filename = "test.csv"))
  
  p <- av_plot_score_hybrid(obj, color_by = "modality")
  
  expect_s3_class(p, "gg")
})

test_that("av_plot_ridges uses active score column", {
  test_data <- tibble::tibble(
    variant_id = paste0("chr1:", 1:100, ":A>G"),
    score = runif(100, -1, 1),
    raw_score = rnorm(100, 0, 5),
    modality = sample(c("ATAC", "H3K27ac", "DNase"), 100, replace = TRUE)
  )
  
  obj <- AlphaVarSet(test_data, meta = list(filename = "test.csv"))
  
  # Should work with quantile
  p1 <- av_plot_ridges(obj, group_by = "modality")
  expect_s3_class(p1, "gg")
  
  # Switch to raw
  obj <- av_set_active_score(obj, "raw")
  p2 <- av_plot_ridges(obj, group_by = "modality")
  expect_s3_class(p2, "gg")
})
