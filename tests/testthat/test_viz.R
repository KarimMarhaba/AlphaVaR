test_that("Visualization functions return ggplots", {
  # Mock Data
  dat <- dplyr::tibble(
    variant_id = 1:20,
    score = runif(20),
    modality = rep(c("A", "B"), 10)
  )
  obj <- AlphaVarSet(dat)
  
  # Test Ridge (without stats)
  p1 <- av_plot_ridges(obj)
  expect_true(inherits(p1, "ggplot"))
  
  # Test ECDF
  p2 <- av_plot_ecdf(obj)
  expect_true(inherits(p2, "ggplot"))
  
  # Test Ranking
  p3 <- av_plot_ranking(obj)
  expect_true(inherits(p3, "ggplot"))
})

test_that("av_plot_ecdf supports group_by parameter", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:30),
    score = runif(30, -1, 1),
    modality = rep(c("ATAC", "DNase", "H3K27ac"), 10),
    gene = rep(c("NPAS3", "FOXP2", "SHANK3"), each = 10)
  )
  obj <- AlphaVarSet(dat)
  
  # Default grouping by modality
  p1 <- av_plot_ecdf(obj)
  expect_true(inherits(p1, "ggplot"))
  
  # Group by gene
  p2 <- av_plot_ecdf(obj, group_by = "gene")
  expect_true(inherits(p2, "ggplot"))
  expect_true(grepl("gene", p2$labels$subtitle))
  
  # Invalid column should error

  expect_error(av_plot_ecdf(obj, group_by = "nonexistent"), "not found")
})

test_that("av_plot_ecdf supports filter_groups parameter", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:30),
    score = runif(30, -1, 1),
    modality = rep(c("ATAC", "DNase", "H3K27ac"), 10),
    gene = rep(c("NPAS3", "FOXP2", "SHANK3"), each = 10)
  )
  obj <- AlphaVarSet(dat)
  
  # Filter to specific groups
  p <- av_plot_ecdf(obj, group_by = "gene", filter_groups = c("NPAS3", "FOXP2"))
  expect_true(inherits(p, "ggplot"))
  
  # Check that only filtered groups are in the plot data
  plot_data <- ggplot2::ggplot_build(p)$data[[1]]
  # Should have 2 groups (NPAS3, FOXP2)
  expect_equal(length(unique(plot_data$colour)), 2)
  
  # Empty filter should warn
  expect_warning(
    av_plot_ecdf(obj, group_by = "gene", filter_groups = c("NONEXISTENT")),
    "No data remaining"
  )
})

test_that("av_plot_ridges supports group_by and filter_groups", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:40),
    score = runif(40, -1, 1),
    modality = rep(c("ATAC", "DNase"), 20),
    tissue = rep(c("Brain", "Liver", "Heart", "Kidney"), each = 10)
  )
  obj <- AlphaVarSet(dat)
  
  # Group by tissue
  p1 <- av_plot_ridges(obj, group_by = "tissue")
  expect_true(inherits(p1, "ggplot"))
  
  # Filter to specific tissues
  p2 <- av_plot_ridges(obj, group_by = "tissue", filter_groups = c("Brain", "Liver"))
  expect_true(inherits(p2, "ggplot"))
  
  # Invalid column should error
  expect_error(av_plot_ridges(obj, group_by = "nonexistent"), "not found")
})

test_that("av_plot_ranking supports group_by and filter_groups", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:30),
    score = runif(30, -1, 1),
    modality = rep(c("A", "B", "C"), 10),
    category = rep(c("X", "Y", "Z"), each = 10)
  )
  obj <- AlphaVarSet(dat)
  
  # Group by category
  p1 <- av_plot_ranking(obj, group_by = "category")
  expect_true(inherits(p1, "ggplot"))
  
  # Filter groups
  p2 <- av_plot_ranking(obj, group_by = "category", filter_groups = c("X", "Y"))
  expect_true(inherits(p2, "ggplot"))
})

test_that("av_plot_ranking supports orientation parameter", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:30),
    score = runif(30, -1, 1),
    modality = rep(c("A", "B", "C"), 10)
  )
  obj <- AlphaVarSet(dat)

  # Default = horizontal (backwards compatible with existing coord_flip)
  p_h <- av_plot_ranking(obj, orientation = "horizontal")
  expect_true(inherits(p_h, "ggplot"))

  # Vertical orientation
  p_v <- av_plot_ranking(obj, orientation = "vertical")
  expect_true(inherits(p_v, "ggplot"))

  # Invalid orientation errors
  expect_error(av_plot_ranking(obj, orientation = "diagonal"), "should be one of")
})

test_that("av_plot_ranking supports add_jitter parameter", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:30),
    score = runif(30, -1, 1),
    modality = rep(c("A", "B", "C"), 10)
  )
  obj <- AlphaVarSet(dat)

  # With jitter (default FALSE for backwards compat)
  p_jitter <- av_plot_ranking(obj, add_jitter = TRUE)
  expect_true(inherits(p_jitter, "ggplot"))

  # Without jitter
  p_no_jitter <- av_plot_ranking(obj, add_jitter = FALSE)
  expect_true(inherits(p_no_jitter, "ggplot"))

  # Check that jitter layer is present when enabled (geom_jitter uses GeomPoint)
  layers_jitter <- sapply(p_jitter$layers, function(l) class(l$geom)[1])
  expect_true("GeomPoint" %in% layers_jitter)

  # Check that no GeomPoint layer exists when jitter disabled
  layers_no <- sapply(p_no_jitter$layers, function(l) class(l$geom)[1])
  expect_false("GeomPoint" %in% layers_no)
})

test_that("av_plot_ranking backwards compatible with old signature", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:20),
    score = runif(20, 0, 1),
    modality = rep(c("A", "B"), 10)
  )
  obj <- AlphaVarSet(dat)

  # Old-style call (no orientation, no jitter) still works

  p <- av_plot_ranking(obj)
  expect_true(inherits(p, "ggplot"))

  # Old-style with abs_score
  p2 <- av_plot_ranking(obj, abs_score = FALSE)
  expect_true(inherits(p2, "ggplot"))
})

test_that("av_plot_directionality supports filter_groups", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:40),
    score = runif(40, -1, 1),
    modality = rep(c("A", "B", "C", "D"), 10)
  )
  obj <- AlphaVarSet(dat)
  
  # Default
  p1 <- av_plot_directionality(obj)
  expect_true(inherits(p1, "ggplot"))
  
  # Filter to specific modalities
  p2 <- av_plot_directionality(obj, facet_by = "modality", filter_groups = c("A", "B"))
  expect_true(inherits(p2, "ggplot"))
  
  # Empty filter should warn
  expect_warning(
    av_plot_directionality(obj, filter_groups = c("NONEXISTENT")),
    "No data remaining"
  )
})

test_that("Volcano plot handles missing stats", {
  dat <- dplyr::tibble(
    variant_id = 1:10, score = 0.5, modality = "A"
  )
  obj <- AlphaVarSet(dat)
  
  # Must fail because av_calc_enrichment wasn't run
  expect_error(av_plot_volcano(obj), "Please run av_calc_enrichment")
  
  # Run stats and try again
  obj <- av_calc_enrichment(obj)
  p <- av_plot_volcano(obj)
  expect_true(inherits(p, "ggplot"))
})

test_that("Volcano plot includes hover text for plotly", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:100),
    score = c(runif(50, 0.8, 1), runif(50, -1, -0.8)),
    modality = rep(c("ATAC", "DNase"), 50)
  )
  obj <- AlphaVarSet(dat)
  obj <- av_calc_enrichment(obj, group_by = "modality", threshold = 0.5)
  
  p <- av_plot_volcano(obj)
  expect_true(inherits(p, "ggplot"))
  
  # Check that hover_text is in the plot data
  expect_true("hover_text" %in% names(p$data))
  
  # Verify hover text contains expected elements
  hover_samples <- head(p$data$hover_text, 1)
  expect_true(grepl("Log2 OR:", hover_samples))
  expect_true(grepl("FDR:", hover_samples))
  expect_true(grepl("N variants:", hover_samples))
})