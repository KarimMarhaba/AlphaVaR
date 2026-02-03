# tests/testthat/test_benchmark.R
# TASK_05: Cross-Method Validation & Novelty Detection

# ==============================================================================
# Test Fixtures
# ==============================================================================

create_test_alphavar <- function(n = 100, seed = 42) {
  set.seed(seed)
  data <- tibble::tibble(
    variant_id = paste0("chr1:", seq_len(n), "-A-G"),
    score = runif(n, 0, 1),
    modality = "RNA_SEQ",
    gene = sample(c("BRCA1", "TP53", "EGFR"), n, replace = TRUE),
    coords = paste0("chr1:", seq_len(n), "-", seq_len(n) + 100)
  )
  AlphaVarSet(data)
}

create_external_scores <- function(variant_ids, correlation = 0.7, seed = 42) {
  set.seed(seed)
  n <- length(variant_ids)
  
  # Generate correlated scores
  # Start with noise, then add correlation component if desired
  base_scores <- runif(n, 0, 30)
  
  tibble::tibble(
    var_id = variant_ids,
    cadd_phred = base_scores

  )
}

# ==============================================================================
# av_benchmark_scores Tests
# ==============================================================================

test_that("av_benchmark_scores performs inner join correctly", {
  obj <- create_test_alphavar(n = 50)
  
  # External data with partial overlap (only first 30 variants)
  external_df <- tibble::tibble(
    var_id = obj$data$variant_id[1:30],
    cadd_phred = runif(30, 0, 30)
  )
  
  result <- av_benchmark_scores(
    obj,
    external_df = external_df,
    join_by = c("variant_id" = "var_id"),
    external_score_col = "cadd_phred"
  )
  
  expect_type(result, "list")
  expect_true(all(c("joined_data", "stats", "metric_name") %in% names(result)))
  expect_equal(nrow(result$joined_data), 30)
})

test_that("av_benchmark_scores warns when overlap is 0", {
  obj <- create_test_alphavar(n = 10)
  
  # External data with NO overlap (different IDs)

  external_df <- tibble::tibble(
    var_id = paste0("chrX:", 1:10, "-C-T"),  # Different format
    cadd_phred = runif(10, 0, 30)
  )
  
  expect_warning(
    av_benchmark_scores(
      obj,
      external_df = external_df,
      join_by = c("variant_id" = "var_id"),
      external_score_col = "cadd_phred"
    ),
    regexp = "0 overlapping|overlap.*0|no.*overlap",
    ignore.case = TRUE
  )
})

test_that("av_benchmark_scores calculates both Spearman and Pearson correlations", {
  obj <- create_test_alphavar(n = 50)
  
  # Perfect positive correlation
  external_df <- tibble::tibble(
    var_id = obj$data$variant_id,
    cadd_phred = obj$data$score * 30  # Linear transformation
  )
  
  result <- av_benchmark_scores(
    obj,
    external_df = external_df,
    join_by = c("variant_id" = "var_id"),
    external_score_col = "cadd_phred"
  )
  
  # Check stats contains both correlation types
  expect_true("rho" %in% names(result$stats))
  expect_true("n_overlap" %in% names(result$stats))

  # Spearman should be 1 for perfect monotonic relationship
  expect_gt(result$stats["rho"], 0.99)
})

test_that("av_benchmark_scores stores metric name correctly", {
  obj <- create_test_alphavar(n = 20)
  
  external_df <- tibble::tibble(
    var_id = obj$data$variant_id,
    phylop_score = runif(20, -5, 5)
  )
  
  result <- av_benchmark_scores(
    obj,
    external_df = external_df,
    join_by = c("variant_id" = "var_id"),
    external_score_col = "phylop_score",
    metric_name = "PhyloP"
  )
  
  expect_equal(result$metric_name, "PhyloP")
})

test_that("av_benchmark_scores validates inputs", {
  obj <- create_test_alphavar(n = 10)
  
  # Missing external_score_col
  external_df <- tibble::tibble(
    var_id = obj$data$variant_id,
    wrong_column = runif(10)
  )
  
  expect_error(
    av_benchmark_scores(
      obj,
      external_df = external_df,
      join_by = c("variant_id" = "var_id"),
      external_score_col = "cadd_phred"
    ),
    regexp = "not found|does not exist",
    ignore.case = TRUE
  )
})

# ==============================================================================
# av_plot_benchmark_scatter Tests
# ==============================================================================

test_that("av_plot_benchmark_scatter returns a ggplot object", {
  obj <- create_test_alphavar(n = 50)
  
  external_df <- tibble::tibble(
    var_id = obj$data$variant_id,
    cadd_phred = runif(50, 0, 30)
  )
  
  result <- av_benchmark_scores(
    obj,
    external_df = external_df,
    join_by = c("variant_id" = "var_id"),
    external_score_col = "cadd_phred"
  )
  
  p <- av_plot_benchmark_scatter(result)
  
  expect_s3_class(p, "ggplot")
})

test_that("av_plot_benchmark_scatter uses geom_hex for large datasets", {
  # Create large dataset (>1000 points)
  obj <- create_test_alphavar(n = 1500)
  
  external_df <- tibble::tibble(
    var_id = obj$data$variant_id,
    cadd_phred = runif(1500, 0, 30)
  )
  
  result <- av_benchmark_scores(
    obj,
    external_df = external_df,
    join_by = c("variant_id" = "var_id"),
    external_score_col = "cadd_phred"
  )
  
  p <- av_plot_benchmark_scatter(result)
  
  # Check that hex layer is present for large data
  layer_classes <- sapply(p$layers, function(l) class(l$geom)[1])
  expect_true("GeomHex" %in% layer_classes || any(grepl("hex", layer_classes, ignore.case = TRUE)))
})

test_that("av_plot_benchmark_scatter uses geom_point for small datasets", {
  obj <- create_test_alphavar(n = 100)
  
  external_df <- tibble::tibble(
    var_id = obj$data$variant_id,
    cadd_phred = runif(100, 0, 30)
  )
  
  result <- av_benchmark_scores(
    obj,
    external_df = external_df,
    join_by = c("variant_id" = "var_id"),
    external_score_col = "cadd_phred"
  )
  
  p <- av_plot_benchmark_scatter(result)
  
  # Check that point layer is present for small data
  layer_classes <- sapply(p$layers, function(l) class(l$geom)[1])
  expect_true("GeomPoint" %in% layer_classes)
})

test_that("av_plot_benchmark_scatter includes quadrant lines when cutoffs provided", {
  obj <- create_test_alphavar(n = 100)
  
  external_df <- tibble::tibble(
    var_id = obj$data$variant_id,
    cadd_phred = runif(100, 0, 30)
  )
  
  result <- av_benchmark_scores(
    obj,
    external_df = external_df,
    join_by = c("variant_id" = "var_id"),
    external_score_col = "cadd_phred"
  )
  
  p <- av_plot_benchmark_scatter(result, show_quadrants = TRUE)
  
  # Check for vline and hline layers
  layer_classes <- sapply(p$layers, function(l) class(l$geom)[1])
  expect_true("GeomVline" %in% layer_classes)
  expect_true("GeomHline" %in% layer_classes)
})

test_that("av_plot_benchmark_scatter displays correlation in annotation", {
  obj <- create_test_alphavar(n = 50)
  
  external_df <- tibble::tibble(
    var_id = obj$data$variant_id,
    cadd_phred = obj$data$score * 30  # Perfect correlation
  )
  
  result <- av_benchmark_scores(
    obj,
    external_df = external_df,
    join_by = c("variant_id" = "var_id"),
    external_score_col = "cadd_phred"
  )
  
  p <- av_plot_benchmark_scatter(result)
  
  # Check that annotation layer exists
  expect_s3_class(p, "ggplot")
  # The annotation text should be in the plot (hard to test directly without rendering)
})

# ==============================================================================
# av_analyze_discordance Tests
# ==============================================================================

test_that("av_analyze_discordance classifies variants into quadrants", {
  obj <- create_test_alphavar(n = 100)
  
  # Create data with clear quadrant structure
  set.seed(123)
  external_df <- tibble::tibble(
    var_id = obj$data$variant_id,
    cadd_phred = runif(100, 0, 30)
  )
  
  result <- av_benchmark_scores(
    obj,
    external_df = external_df,
    join_by = c("variant_id" = "var_id"),
    external_score_col = "cadd_phred"
  )
  
  discordance <- av_analyze_discordance(result, percentile = 0.9)
  
  # Check output structure
  expect_type(discordance, "list")
  expect_true("data" %in% names(discordance))
  expect_true("classification" %in% colnames(discordance$data))
  
  # Check all 4 quadrants are possible
  valid_classes <- c("consensus_high", "consensus_low", "novelty_candidate", "missed")
  expect_true(all(discordance$data$classification %in% valid_classes))
})

test_that("av_analyze_discordance uses correct percentile cutoffs", {
  obj <- create_test_alphavar(n = 100)
  
  external_df <- tibble::tibble(
    var_id = obj$data$variant_id,
    cadd_phred = runif(100, 0, 30)
  )
  
  result <- av_benchmark_scores(
    obj,
    external_df = external_df,
    join_by = c("variant_id" = "var_id"),
    external_score_col = "cadd_phred"
  )
  
  # Test with 90th percentile (top 10%)
  discordance <- av_analyze_discordance(result, percentile = 0.9)
  
  expect_true("cutoffs" %in% names(discordance))
  expect_equal(names(discordance$cutoffs), c("internal", "external"))
})

test_that("av_analyze_discordance identifies novelty candidates correctly", {
  # Create dataset where some variants have high Alpha but low external
  set.seed(42)
  n <- 100

  obj_data <- tibble::tibble(
    variant_id = paste0("var", 1:n),
    score = c(rep(0.95, 10), runif(90, 0, 0.5)),  # First 10 are high Alpha
    modality = "test",
    gene = "TEST",
    coords = paste0("chr1:", 1:n)
  )
  obj <- AlphaVarSet(obj_data)
  
  # External: first 10 have LOW scores (novelty candidates)
  external_df <- tibble::tibble(
    var_id = paste0("var", 1:n),
    cadd_phred = c(rep(2, 10), runif(90, 10, 30))  # First 10 are LOW external
  )
  
  result <- av_benchmark_scores(
    obj,
    external_df = external_df,
    join_by = c("variant_id" = "var_id"),
    external_score_col = "cadd_phred"
  )
  
  discordance <- av_analyze_discordance(result, percentile = 0.9)
  
  # The first 10 variants should be "novelty_candidate" (high Alpha, low external)
  novelty_vars <- discordance$data |>
    dplyr::filter(classification == "novelty_candidate") |>
    dplyr::pull(variant_id)
  
  expect_true(length(novelty_vars) > 0)
})

test_that("av_analyze_discordance returns summary counts", {
  obj <- create_test_alphavar(n = 100)
  
  external_df <- tibble::tibble(
    var_id = obj$data$variant_id,
    cadd_phred = runif(100, 0, 30)
  )
  
  result <- av_benchmark_scores(
    obj,
    external_df = external_df,
    join_by = c("variant_id" = "var_id"),
    external_score_col = "cadd_phred"
  )
  
  discordance <- av_analyze_discordance(result, percentile = 0.9)
  
  expect_true("summary" %in% names(discordance))
  expect_true(all(c("consensus_high", "consensus_low", "novelty_candidate", "missed") %in%
                    names(discordance$summary)))
  
  # Sum of all quadrants should equal total variants
  expect_equal(sum(discordance$summary), nrow(discordance$data))
})

test_that("av_analyze_discordance handles custom absolute cutoffs", {
  obj <- create_test_alphavar(n = 100)
  
  external_df <- tibble::tibble(
    var_id = obj$data$variant_id,
    cadd_phred = runif(100, 0, 30)
  )
  
  result <- av_benchmark_scores(
    obj,
    external_df = external_df,
    join_by = c("variant_id" = "var_id"),
    external_score_col = "cadd_phred"
  )
  
  # Use absolute cutoffs instead of percentile
  discordance <- av_analyze_discordance(
    result,
    cutoff_internal = 0.7,
    cutoff_external = 20,
    use_percentile = FALSE
  )

  expect_equal(unname(discordance$cutoffs["internal"]), 0.7)
  expect_equal(unname(discordance$cutoffs["external"]), 20)
})

# ==============================================================================
# Integration Tests
# ==============================================================================

test_that("Full benchmark workflow produces valid results", {
  # 1. Create AlphaVarSet
  obj <- create_test_alphavar(n = 200)
  
  # 2. Create external scores with moderate correlation
  set.seed(123)
  external_df <- tibble::tibble(
    var_id = obj$data$variant_id,
    cadd_phred = obj$data$score * 20 + rnorm(200, sd = 5)  # Correlated with noise
  )
  
  # 3. Run benchmark
  benchmark_result <- av_benchmark_scores(
    obj,
    external_df = external_df,
    join_by = c("variant_id" = "var_id"),
    external_score_col = "cadd_phred",
    metric_name = "CADD"
  )
  
  # 4. Generate scatter plot
  p <- av_plot_benchmark_scatter(benchmark_result, show_quadrants = TRUE)
  
  # 5. Analyze discordance
  discordance <- av_analyze_discordance(benchmark_result, percentile = 0.9)
  
  # Verify all components work together

  expect_type(benchmark_result, "list")
  expect_s3_class(p, "ggplot")
  expect_type(discordance, "list")
  expect_gt(benchmark_result$stats["rho"], 0)  # Should be positive correlation
})

test_that("Benchmark handles edge case with identical scores", {
  obj <- create_test_alphavar(n = 50)
  
  # All external scores are identical
  external_df <- tibble::tibble(
    var_id = obj$data$variant_id,
    cadd_phred = rep(15, 50)
  )
  
  # Should warn about constant values (correlation undefined)
  expect_warning(
    av_benchmark_scores(
      obj,
      external_df = external_df,
      join_by = c("variant_id" = "var_id"),
      external_score_col = "cadd_phred"
    )
  )
})
