# Tests for av_plot_annotation (region / tss / custom).
#
# The "region" and "tss" panels read columns that av_annotate_genes() derives
# from a ~1 GB TxDb, so those columns are filled here on top of the shipped
# example table: real variant ids, real modalities, real gene symbols, with
# region_type and dist_to_tss laid down deterministically rather than sampled.
# The "custom" panel needs no TxDb, so it runs the real av_annotate_regions()
# against genuine chr2 windows around the BCL11A enhancer variant.

make_annot_obj <- function(n = NULL) {
  obj <- av_test_obj()
  if (!is.null(n)) obj$data <- utils::head(obj$data, n)
  n_rows <- nrow(obj$data)

  # Repeating pattern rather than a weighted draw, at the proportions
  # av_annotate_genes() produces on a regulatory locus: intron and intergenic
  # dominate, promoter is a sizeable minority, the coding classes are rare.
  region_pattern <- c(rep("intron", 6), rep("intergenic", 6), rep("promoter", 5),
                      "cds", "5utr", "3utr")

  obj$data$region_type <- rep_len(region_pattern, n_rows)
  obj$data$dist_to_tss <- round(seq(-50000, 50000, length.out = n_rows))
  # av_annotate_genes() also adds nearest_gene (an Entrez ID); no annotation
  # plot reads it, so only the symbol column is reproduced here.
  obj$data$gene_symbol <- rep_len(av_real("gene_name", n = 4), n_rows)
  obj
}

bare_obj <- function(n = 10L) {
  AlphaVarSet(dplyr::select(utils::head(av_test_data(), n),
                            "variant_id", "quantile_score"))
}

test_that("av_plot_annotation(type='region') returns a ggplot", {
  p <- av_plot_annotation(make_annot_obj(), type = "region")
  expect_true(inherits(p, "ggplot"))
})

test_that("av_plot_annotation(type='region') errors without region_type column", {
  expect_error(av_plot_annotation(bare_obj(), type = "region"), "region_type")
})

test_that("av_plot_annotation(type='region') handles all region types", {
  obj <- make_annot_obj(n = 60)
  p <- av_plot_annotation(obj, type = "region")

  build <- ggplot2::ggplot_build(p)
  # 60 rows over the 20-element pattern hit every one of the six classes, and
  # every annotated entry lands in exactly one bar.
  expect_equal(nrow(build$data[[1]]), 6L)
  expect_equal(sum(build$data[[1]]$y), 60)
})

test_that("av_plot_annotation(type='tss') returns a ggplot", {
  p <- av_plot_annotation(make_annot_obj(), type = "tss")
  expect_true(inherits(p, "ggplot"))
})

test_that("av_plot_annotation(type='tss') errors without dist_to_tss column", {
  obj <- bare_obj()
  obj$data$region_type <- "intergenic"
  expect_error(av_plot_annotation(obj, type = "tss"), "dist_to_tss")
})

test_that("av_plot_annotation(type='tss') handles zero and negative distances", {
  dat <- utils::head(av_test_data(), 20)
  dat$dist_to_tss <- c(0, -100, 100, -50000, 50000, rep(c(-500, 500), 7), 0)
  p <- av_plot_annotation(AlphaVarSet(dat), type = "tss")
  expect_true(inherits(p, "ggplot"))
  # 18 of the 20 distances sit inside the default 2 kb promoter window; only the
  # two 50 kb entries fall outside it.
  expect_match(p$labels$subtitle, "18 within \u{00b1}2,000 bp of TSS \\(90%\\)")
})

test_that("av_plot_annotation(type='custom') counts overlaps with annotated regions", {
  windows <- GenomicRanges::GRanges(
    seqnames = "chr2",
    ranges   = IRanges::IRanges(
      start = c(60489908, 60590000),
      end   = c(60491908, 60592000)
    )
  )
  obj <- av_annotate_regions(av_test_obj(), windows[1], label = "is_variant_window")
  obj <- av_annotate_regions(obj, windows[2], label = "is_control_window")

  p <- av_plot_annotation(obj, type = "custom")
  expect_true(inherits(p, "ggplot"))
  expect_true(inherits(p$layers[[1]]$geom, "GeomCol"))
  # Both alleles sit at chr2:60490908, inside the first window and outside the
  # second, so every track counts for one bar and none for the other.
  expect_equal(unname(p$data$n_overlap[p$data$label == "is_variant_window"]), 2676L)
  expect_equal(unname(p$data$n_overlap[p$data$label == "is_control_window"]), 0L)
})

test_that("av_plot_annotation(type='custom') falls back to a message when nothing is annotated", {
  p <- av_plot_annotation(av_test_obj(), type = "custom")
  expect_true(inherits(p, "ggplot"))
  expect_equal(p$labels$title, "Custom Region Overlap")
  # The placeholder is a single annotate("text") layer, not a bar chart.
  expect_true(inherits(p$layers[[1]]$geom, "GeomText"))
})

test_that("av_plot_annotation validates input class", {
  expect_error(av_plot_annotation(list(), type = "region"), "AlphaVarSet")
})

test_that("av_plot_annotation validates type argument", {
  expect_error(av_plot_annotation(make_annot_obj(), type = "invalid"),
               "should be one of")
})

test_that("av_plot_annotation works with all valid type values", {
  obj <- make_annot_obj()
  for (t in c("region", "tss", "custom")) {
    p <- av_plot_annotation(obj, type = t)
    expect_true(inherits(p, "ggplot"), info = paste("Failed for type:", t))
  }
})
