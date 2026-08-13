# Gene-level aggregation. The scores stay hand-set so every expectation below is
# computable by hand; only the category values come from the shipped export.

.gene_fixture <- function() {
  variants <- av_real("variant_id")
  genes    <- av_real("gene_name", n = 2)

  dplyr::tibble(
    # The first gene spans both alleles (n_variants 2), the second only one.
    variant_id     = c(variants[1], variants[2], variants[1]),
    quantile_score = c(0.1, 0.9, 0.2),
    output_type    = av_real("output_type", n = 1),
    gene_name      = c(genes[1], genes[1], genes[2])
  )
}

test_that("Gene aggregation via av_summarize works correctly", {
  genes <- av_real("gene_name", n = 2)
  obj   <- AlphaVarSet(.gene_fixture())

  res <- av_summarize(obj, group_by = "gene_name", balance_by = "output_type",
                     q_threshold = 0.5)$stats$summary[["gene_name"]]
  gene_a <- res[res$gene_name == genes[1], ]
  gene_b <- res[res$gene_name == genes[2], ]

  expect_equal(gene_a$max_abs_score, 0.9)
  expect_equal(gene_a$mean_score, 0.5)
  expect_equal(gene_a$n_variants, 2L)
  expect_equal(gene_a$n_tracks, 2L)
  expect_equal(gene_a$n_sig_tracks, 1L)
  expect_equal(gene_b$max_abs_score, 0.2)
  expect_equal(gene_b$n_variants, 1L)
})

test_that("av_get_top with group_by gene_name ranks by max", {
  genes <- av_real("gene_name", n = 2)
  obj   <- AlphaVarSet(.gene_fixture())

  top <- av_get_top(obj, n = 1, group_by = "gene_name", method = "max")
  expect_true(all(top$data$gene_name == genes[1]))
})
