# Tests for av_plot_index (Type C variant-level ranking).

make_index_test_obj <- function(with_tier = TRUE, n = 8L) {
  dat <- dplyr::tibble(
    variant_id     = paste0("chr1:", 100 + seq_len(n), ":A>T"),
    quantile_score = seq(0.1, 0.9, length.out = n),
    output_type    = rep(c("ATAC", "H3K27ac"), length.out = n)
  )
  obj <- AlphaVarSet(dat)

  summ <- dplyr::tibble(
    variant_id     = dat$variant_id,
    max_abs_score  = seq(0.9, 0.1, length.out = n),
    alphavar_index = as.numeric(rev(seq_len(n))),
    target_gene    = paste0("GENE", seq_len(n))
  )
  if (with_tier) {
    summ$evidence_tier <- rep(c("Tier 1 (Direct)", "Tier 2 (Distal)"),
                              length.out = n)
  }
  obj$stats$summary[["variant_id"]] <- summ
  obj
}

test_that("av_plot_index returns a ggplot with a bar layer", {
  obj <- make_index_test_obj()
  p <- av_plot_index(obj)
  expect_s3_class(p, "ggplot")
  expect_true(inherits(p$layers[[1]]$geom, "GeomCol"))
})

test_that("av_plot_index respects top_n", {
  obj <- make_index_test_obj(n = 8L)
  p <- av_plot_index(obj, top_n = 5L)
  built <- ggplot2::ggplot_build(p)
  expect_equal(nrow(built$data[[1]]), 5L)
})

test_that("av_plot_index colours by evidence tier when present", {
  obj <- make_index_test_obj(with_tier = TRUE)
  p <- av_plot_index(obj, show_tier = TRUE)
  expect_true("fill" %in% names(p$mapping))
})

test_that("av_plot_index drops tier fill when show_tier = FALSE", {
  obj <- make_index_test_obj(with_tier = TRUE)
  p <- av_plot_index(obj, show_tier = FALSE)
  expect_false("fill" %in% names(p$mapping))
})

test_that("av_plot_index supports vertical orientation", {
  obj <- make_index_test_obj()
  p <- av_plot_index(obj, orientation = "vertical")
  expect_s3_class(p, "ggplot")
  expect_true(inherits(p$coordinates, "CoordFlip"))
})

test_that("av_plot_index errors when the index is absent", {
  obj <- AlphaVarSet(dplyr::tibble(
    variant_id     = paste0("chr1:", 1:6, ":A>T"),
    quantile_score = seq(0.1, 0.6, length.out = 6)
  ))
  expect_error(av_plot_index(obj), "AlphaVaR Index not found")
})
