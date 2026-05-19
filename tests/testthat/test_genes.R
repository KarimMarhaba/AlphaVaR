test_that("Gene aggregation via av_summarize works correctly", {
  dat <- dplyr::tibble(
    variant_id = 1:3,
    quantile_score = c(0.1, 0.9, 0.2),
    output_type = "ATAC",
    gene_name = c("GeneA", "GeneA", "GeneB")
  )
  obj <- AlphaVarSet(dat)

  res <- av_summarize(obj, group_by = "gene_name", balance_by = "output_type",
                     q_threshold = 0.5)$stats$summary[["gene_name"]]
  gene_a <- res[res$gene_name == "GeneA", ]
  gene_b <- res[res$gene_name == "GeneB", ]

  expect_equal(gene_a$max_abs_score, 0.9)
  expect_equal(gene_a$mean_score, 0.5)
  expect_equal(gene_a$n_variants, 2L)
  expect_equal(gene_a$n_tracks, 2L)
  expect_equal(gene_a$n_sig_tracks, 1L)
  expect_equal(gene_b$max_abs_score, 0.2)
  expect_equal(gene_b$n_variants, 1L)
})

test_that("av_get_top with group_by gene_name ranks by max", {
  dat <- dplyr::tibble(
    variant_id = 1:3,
    quantile_score = c(0.1, 0.9, 0.2),
    output_type = "ATAC",
    gene_name = c("GeneA", "GeneA", "GeneB")
  )
  obj <- AlphaVarSet(dat)

  top <- av_get_top(obj, n = 1, group_by = "gene_name", method = "max")
  expect_true(all(top$data$gene_name == "GeneA"))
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
