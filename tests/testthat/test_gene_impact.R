make_gene_test_obj <- function(with_raw_score = TRUE) {
  dat <- dplyr::tibble(
    variant_id = paste0("chr1:", 100 + seq_len(20), ":A>T"),
    quantile_score = c(
      0.95, 0.88, 0.72, 0.60, 0.55,
      0.45, 0.40, 0.35, 0.30, 0.25,
      0.15, 0.12, 0.10, 0.08, 0.05,
      0.90, 0.10, 0.50, 0.20, 0.70
    ),
    output_type = rep(c("ATAC", "H3K27ac"), 10),
    gene_name = rep(c("GeneA", "GeneB", "GeneC", "GeneD"), each = 5),
    scored_interval = "chr1:100-200"
  )

  if (with_raw_score) {
    dat$raw_score <- dat$quantile_score * 2 - 1
  }

  AlphaVarSet(dat)
}

test_that("av_gene_impact_summary returns correct tibble structure", {
  obj <- make_gene_test_obj()
  result <- av_gene_impact_summary(obj)

  expect_s3_class(result, "tbl_df")
  expect_true(all(c("gene_name", "max_quantile", "mean_raw", "n_variants",
                    "p_adj", "is_significant") %in% names(result)))
})

test_that("av_gene_impact_summary sorts by max_quantile descending", {
  obj <- make_gene_test_obj()
  result <- av_gene_impact_summary(obj)

  expect_equal(result$gene_name[1], "GeneA")
  expect_equal(result$max_quantile[1], 0.95)
})

test_that("av_gene_impact_summary calculates mean_raw correctly", {
  obj <- make_gene_test_obj(with_raw_score = TRUE)
  result <- av_gene_impact_summary(obj)

  gene_a <- result[result$gene_name == "GeneA", ]
  expected_mean_raw <- mean(c(0.9, 0.76, 0.44, 0.2, 0.1))
  expect_equal(gene_a$mean_raw, expected_mean_raw, tolerance = 0.01)
})

test_that("av_gene_impact_summary handles missing raw_score gracefully", {
  obj <- make_gene_test_obj(with_raw_score = FALSE)
  result <- av_gene_impact_summary(obj)

  expect_true(all(is.na(result$mean_raw)))
  expect_equal(result$gene_name[1], "GeneA")
  expect_true("p_adj" %in% names(result))
})

test_that("av_gene_impact_summary does NOT mutate the original object", {
  obj <- make_gene_test_obj()
  original_stats <- obj$stats

  result <- av_gene_impact_summary(obj)

  expect_identical(obj$stats, original_stats)
})

test_that("av_gene_impact_summary includes is_significant boolean", {
  obj <- make_gene_test_obj()
  result <- av_gene_impact_summary(obj)

  expect_type(result$is_significant, "logical")
})

test_that("av_gene_impact_summary works with active quantile_score switching", {
  obj <- make_gene_test_obj(with_raw_score = TRUE)
  obj <- av_set_active_score(obj, score_type = "raw")

  result <- av_gene_impact_summary(obj)

  expect_s3_class(result, "tbl_df")
  expect_true(all(c("gene_name", "max_quantile", "p_adj") %in% names(result)))
})

test_that("av_gene_impact_summary errors on missing gene_name column", {
  dat <- dplyr::tibble(
    variant_id = c("v1", "v2"),
    quantile_score = c(0.5, 0.6),
    output_type = "ATAC"
  )
  obj <- AlphaVarSet(dat)

  expect_error(av_gene_impact_summary(obj), "gene_name")
})

test_that("av_plot_gene_vs_background returns a ggplot", {
  obj <- make_gene_test_obj()
  p <- av_plot_gene_vs_background(obj, gene_name = "GeneA")

  expect_s3_class(p, "ggplot")
})

test_that("av_plot_gene_vs_background errors on missing gene_name", {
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

  expect_true(length(p$layers) >= 2)
})
