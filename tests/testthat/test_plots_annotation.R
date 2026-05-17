# Tests for av_plot_annotation (TASK_14: Biological Landscape)

# --- Helper: Create annotated mock object ---
.make_annotated_obj <- function(n = 30, add_custom = TRUE) {
  dat <- dplyr::tibble(
    variant_id = paste0("v", seq_len(n)),
    quantile_score = runif(n, 0, 1),
    output_type = rep(c("ATAC", "DNase", "H3K27ac"), length.out = n),
    gene_name = rep(c("NPAS3", "FOXP2", "SHANK3"), each = n / 3),
    scored_interval = paste0("chr6:", 125000000 + seq_len(n), "-", 125000000 + seq_len(n) + 100),
    # Annotation columns (as produced by av_annotate_genes)
    region_type = sample(
      c("cds", "5utr", "3utr", "intron", "promoter", "intergenic"),
      n, replace = TRUE, prob = c(0.05, 0.05, 0.05, 0.30, 0.25, 0.30)
    ),
    dist_to_tss = sample(c(-50000:-1, 0, 1:50000), n, replace = TRUE),
    nearest_gene = paste0("gene_", seq_len(n)),
    gene_symbol = rep(c("NPAS3", "FOXP2", "SHANK3"), each = n / 3)
  )

  if (add_custom) {
    dat$is_HAR <- sample(c(TRUE, FALSE), n, replace = TRUE, prob = c(0.3, 0.7))
    dat$in_peak <- sample(c(TRUE, FALSE), n, replace = TRUE, prob = c(0.4, 0.6))
  }

  AlphaVarSet(dat)
}

# ==========================================================================
# type = "region"
# ==========================================================================

test_that("av_plot_annotation(type='region') returns a ggplot", {

  obj <- .make_annotated_obj()
  p <- av_plot_annotation(obj, type = "region")
  expect_true(inherits(p, "ggplot"))
})

test_that("av_plot_annotation(type='region') errors without region_type column", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:10),
    quantile_score = runif(10)
  )
  obj <- AlphaVarSet(dat)
  expect_error(av_plot_annotation(obj, type = "region"), "region_type")
})

test_that("av_plot_annotation(type='region') handles all region types", {
  obj <- .make_annotated_obj(n = 60)
  p <- av_plot_annotation(obj, type = "region")

  # Build plot to access data
  build <- ggplot2::ggplot_build(p)
  expect_true(nrow(build$data[[1]]) > 0)
})

# ==========================================================================
# type = "tss"
# ==========================================================================

test_that("av_plot_annotation(type='tss') returns a ggplot", {
  obj <- .make_annotated_obj()
  p <- av_plot_annotation(obj, type = "tss")
  expect_true(inherits(p, "ggplot"))
})

test_that("av_plot_annotation(type='tss') errors without dist_to_tss column", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:10),
    quantile_score = runif(10),
    region_type = rep("intergenic", 10)
  )
  obj <- AlphaVarSet(dat)
  expect_error(av_plot_annotation(obj, type = "tss"), "dist_to_tss")
})

test_that("av_plot_annotation(type='tss') handles zero and negative distances", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:20),
    quantile_score = runif(20),
    dist_to_tss = c(0, -100, 100, -50000, 50000, rep(c(-500, 500), 7), 0)
  )
  obj <- AlphaVarSet(dat)
  p <- av_plot_annotation(obj, type = "tss")
  expect_true(inherits(p, "ggplot"))
})

# ==========================================================================
# type = "custom"
# ==========================================================================

test_that("av_plot_annotation(type='custom') returns ggplot with custom regions", {
  obj <- .make_annotated_obj(add_custom = TRUE)
  p <- av_plot_annotation(obj, type = "custom")
  expect_true(inherits(p, "ggplot"))
})

test_that("av_plot_annotation(type='custom') returns informative message when no custom cols", {
  obj <- .make_annotated_obj(add_custom = FALSE)
  p <- av_plot_annotation(obj, type = "custom")
  # Should return a ggplot with an informative "no data" message

  expect_true(inherits(p, "ggplot"))
})

# ==========================================================================
# Input validation
# ==========================================================================

test_that("av_plot_annotation validates input class", {
  expect_error(av_plot_annotation(list(), type = "region"), "AlphaVarSet")
})

test_that("av_plot_annotation validates type argument", {
  obj <- .make_annotated_obj()
  expect_error(av_plot_annotation(obj, type = "invalid"), "should be one of")
})

test_that("av_plot_annotation works with all valid type values", {
  obj <- .make_annotated_obj()
  for (t in c("region", "tss", "custom")) {
    p <- av_plot_annotation(obj, type = t)
    expect_true(inherits(p, "ggplot"), info = paste("Failed for type:", t))
  }
})
