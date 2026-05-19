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
  expect_true(all(c("gene_name", "max_score", "mean_score", "median_score",
                    "n_variants", "n_tracks", "n_sig_tracks",
                    "p_raw", "p_adj", "is_significant") %in% names(result)))
})

test_that("av_gene_impact_summary sorts by max_score descending", {
  obj <- make_gene_test_obj()
  result <- av_gene_impact_summary(obj)

  expect_equal(result$gene_name[1], "GeneA")
  expect_equal(result$max_score[1], 0.95)
})

test_that("av_gene_impact_summary computes balanced mean_score on active score", {
  obj <- make_gene_test_obj(with_raw_score = TRUE)
  result <- av_gene_impact_summary(obj)

  # GeneA quantile_scores: ATAC = (0.95, 0.72, 0.55), H3K27ac = (0.88, 0.60).
  # Balanced mean: mean(c(mean(ATAC), mean(H3K27ac))) = mean(c(0.74, 0.74)) = 0.74
  gene_a <- result[result$gene_name == "GeneA", ]
  expect_equal(gene_a$mean_score, 0.74, tolerance = 1e-6)
})

test_that("av_gene_impact_summary mean_score follows the active score (HSS)", {
  obj_q <- make_gene_test_obj(with_raw_score = TRUE)
  obj_r <- av_set_active_score(obj_q, score_type = "raw")

  res_q <- av_gene_impact_summary(obj_q)
  res_r <- av_gene_impact_summary(obj_r)

  expect_false(identical(res_q$mean_score, res_r$mean_score))
  expect_false(identical(res_q$max_score, res_r$max_score))
})

test_that("av_gene_impact_summary works without raw_score", {
  obj <- make_gene_test_obj(with_raw_score = FALSE)
  result <- av_gene_impact_summary(obj)

  expect_s3_class(result, "tbl_df")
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

test_that("av_gene_impact_summary reports both p_raw and p_adj", {
  obj <- make_gene_test_obj()
  result <- av_gene_impact_summary(obj)

  expect_true(all(c("p_raw", "p_adj") %in% names(result)))
  expect_type(result$p_raw, "double")
  expect_type(result$p_adj, "double")
})

test_that("av_gene_impact_summary counts distinct variants in n_variants", {
  obj <- make_gene_test_obj()
  result <- av_gene_impact_summary(obj)

  # Each gene has 5 distinct variant_ids (5 rows, all unique).
  expect_true(all(result$n_variants == 5L))
  expect_true(all(result$n_tracks == 5L))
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
