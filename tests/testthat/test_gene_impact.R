# tests/testthat/test_gene_impact.R
# TDD tests for TASK_18: Gene Impact Summary & Gene vs Background Plot

# ===========================================================================
# Test Data Factory
# ===========================================================================
make_gene_test_obj <- function(with_raw_score = TRUE) {
  dat <- dplyr::tibble(
    variant_id = paste0("chr1:", 100 + seq_len(20), ":A>T"),
    score = c(
      # GeneA: 5 variants, high scores
      0.95, 0.88, 0.72, 0.60, 0.55,
      # GeneB: 5 variants, medium scores
      0.45, 0.40, 0.35, 0.30, 0.25,
      # GeneC: 5 variants, low scores
      0.15, 0.12, 0.10, 0.08, 0.05,
      # GeneD: 5 variants, mixed
      0.90, 0.10, 0.50, 0.20, 0.70
    ),
    modality = rep(c("ATAC", "H3K27ac"), 10),
    gene = rep(c("GeneA", "GeneB", "GeneC", "GeneD"), each = 5),
    coords = "chr1:100-200"
  )

  if (with_raw_score) {
    dat$raw_score <- dat$score * 2 - 1  # Transform to -1..1 range
  }

  AlphaVarSet(dat)
}

# ===========================================================================
# av_gene_impact_summary()
# ===========================================================================

test_that("av_gene_impact_summary returns correct tibble structure", {
  obj <- make_gene_test_obj()
  result <- av_gene_impact_summary(obj)

  # Must be a tibble

  expect_s3_class(result, "tbl_df")

  # Required columns
  expect_true(all(c("gene", "max_quantile", "mean_raw", "n_variants",
                     "p_adj", "is_significant") %in% names(result)))
})

test_that("av_gene_impact_summary sorts by max_quantile descending", {
  obj <- make_gene_test_obj()
  result <- av_gene_impact_summary(obj)

  # GeneA has the highest single score (0.95)
  expect_equal(result$gene[1], "GeneA")
  expect_equal(result$max_quantile[1], 0.95)
})

test_that("av_gene_impact_summary calculates mean_raw correctly", {
  obj <- make_gene_test_obj(with_raw_score = TRUE)
  result <- av_gene_impact_summary(obj)

  gene_a <- result[result$gene == "GeneA", ]
  # GeneA raw_scores: 0.95*2-1=0.9, 0.88*2-1=0.76, 0.72*2-1=0.44, 0.60*2-1=0.2, 0.55*2-1=0.1
  expected_mean_raw <- mean(c(0.9, 0.76, 0.44, 0.2, 0.1))
  expect_equal(gene_a$mean_raw, expected_mean_raw, tolerance = 0.01)
})

test_that("av_gene_impact_summary handles missing raw_score gracefully", {
  obj <- make_gene_test_obj(with_raw_score = FALSE)
  result <- av_gene_impact_summary(obj)

  # mean_raw should be NA, not error
  expect_true(all(is.na(result$mean_raw)))
  # Other columns should still work
  expect_equal(result$gene[1], "GeneA")
  expect_true("p_adj" %in% names(result))
})

test_that("av_gene_impact_summary does NOT mutate the original object", {
  obj <- make_gene_test_obj()
  original_stats <- obj$stats

  result <- av_gene_impact_summary(obj)

  # obj$stats should be unchanged

  expect_identical(obj$stats, original_stats)
})

test_that("av_gene_impact_summary includes is_significant boolean", {
  obj <- make_gene_test_obj()
  result <- av_gene_impact_summary(obj)

  expect_type(result$is_significant, "logical")
})

test_that("av_gene_impact_summary works with active score switching", {
  obj <- make_gene_test_obj(with_raw_score = TRUE)
  obj <- av_set_active_score(obj, score_type = "raw")

  result <- av_gene_impact_summary(obj)

  # Should still return valid tibble
  expect_s3_class(result, "tbl_df")
  expect_true(all(c("gene", "max_quantile", "p_adj") %in% names(result)))
})

test_that("av_gene_impact_summary errors on missing gene column", {
  dat <- dplyr::tibble(
    variant_id = c("v1", "v2"),
    score = c(0.5, 0.6),
    modality = "ATAC"
  )
  obj <- AlphaVarSet(dat)

  expect_error(av_gene_impact_summary(obj), "gene")
})

# ===========================================================================
# av_plot_gene_vs_background()
# ===========================================================================

test_that("av_plot_gene_vs_background returns a ggplot", {
  obj <- make_gene_test_obj()
  p <- av_plot_gene_vs_background(obj, gene_name = "GeneA")

  expect_s3_class(p, "ggplot")
})

test_that("av_plot_gene_vs_background errors on missing gene", {
  obj <- make_gene_test_obj()

  expect_error(
    av_plot_gene_vs_background(obj, gene_name = "NonExistent"),
    "No variants found"
  )
})

test_that("av_plot_gene_vs_background works with abs_score = FALSE", {
  obj <- make_gene_test_obj()
  p <- av_plot_gene_vs_background(obj, gene_name = "GeneA", abs_score = FALSE)

  expect_s3_class(p, "ggplot")
})

test_that("av_plot_gene_vs_background includes p-value annotation", {
  obj <- make_gene_test_obj()
  p <- av_plot_gene_vs_background(obj, gene_name = "GeneA")

  # The plot should have annotation layers (geom_text or annotate)
  # We check that the plot has more than just the base density layers
  expect_true(length(p$layers) >= 2)
})
