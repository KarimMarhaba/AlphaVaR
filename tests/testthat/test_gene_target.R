make_gene_test_obj <- function(with_raw_score = TRUE) {
  dat <- dplyr::tibble(
    variant_id = rep(av_real("variant_id"), each = 10),
    quantile_score = c(
      0.95, 0.88, 0.72, 0.60, 0.55,
      0.45, 0.40, 0.35, 0.30, 0.25,
      0.15, 0.12, 0.10, 0.08, 0.05,
      0.90, 0.10, 0.50, 0.20, 0.70
    ),
    output_type = rep(c("ATAC", "CHIP_HISTONE"), 10),
    gene_name = rep(av_real("gene_name", n = 4), each = 5),
    scored_interval = av_real("scored_interval")
  )

  if (with_raw_score) {
    dat$raw_score <- dat$quantile_score * 2 - 1
  }

  AlphaVarSet(dat)
}

test_that("av_plot_target on gene_name returns a ggplot", {
  obj <- make_gene_test_obj()
  obj <- av_compare_target(obj, target_col = "gene_name", target_value = av_real("gene_name", n = 1))
  p <- av_plot_target(obj, target_col = "gene_name", target_value = av_real("gene_name", n = 1),
                      style = "density")

  expect_s3_class(p, "ggplot")
})

test_that("gene target pipeline errors on missing gene_name", {
  obj <- make_gene_test_obj()

  expect_error(
    av_compare_target(obj, target_col = "gene_name", target_value = "NonExistent")
  )
})

test_that("av_plot_target on gene_name works with abs_score = FALSE", {
  obj <- make_gene_test_obj()
  obj <- av_compare_target(obj, target_col = "gene_name", target_value = av_real("gene_name", n = 1),
                           abs_score = FALSE)
  p <- av_plot_target(obj, target_col = "gene_name", target_value = av_real("gene_name", n = 1),
                      style = "density", abs_score = FALSE)

  expect_s3_class(p, "ggplot")
})

test_that("av_plot_target on gene_name includes p-value annotation", {
  obj <- make_gene_test_obj()
  obj <- av_compare_target(obj, target_col = "gene_name", target_value = av_real("gene_name", n = 1))
  p <- av_plot_target(obj, target_col = "gene_name", target_value = av_real("gene_name", n = 1),
                      style = "density")

  expect_true(length(p$layers) >= 2)
})
