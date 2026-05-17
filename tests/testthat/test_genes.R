test_that("Gene aggregation works correctly", {
  dat <- dplyr::tibble(
    variant_id = 1:3,
    quantile_score = c(0.1, 0.9, 0.2),
    output_type = "ATAC",
    gene_name = c("GeneA", "GeneA", "GeneB")
  )
  obj <- AlphaVarSet(dat)

  res_max <- av_aggregate_genes(obj, method = "max")
  expect_equal(res_max$gene_name[1], "GeneA")
  expect_equal(res_max$gene_score[1], 0.9)

  res_mean <- av_aggregate_genes(obj, method = "mean")
  expect_equal(res_mean$gene_name[1], "GeneA")
  expect_equal(res_mean$gene_score[1], 0.5)

  res_count <- av_aggregate_genes(obj, method = "count_hits", threshold = 0.5)
  expect_equal(res_count$gene_score[1], 1)
})

test_that("Drill down returns correct variants", {
  dat <- dplyr::tibble(
    variant_id = c("v1", "v2"),
    quantile_score = c(0.5, 0.6),
    output_type = "ATAC",
    gene_name = c("Target", "Other")
  )
  obj <- AlphaVarSet(dat)

  res <- av_get_variants_in_gene(obj, "Target")
  expect_equal(nrow(res), 1)
  expect_equal(res$variant_id, "v1")

  expect_warning(av_get_variants_in_gene(obj, "MissingGene"), "No variants found")
})
