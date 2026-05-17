test_that("Visualization functions return ggplots", {
  # Mock Data
  dat <- dplyr::tibble(
    variant_id = 1:20,
    quantile_score = runif(20),
    output_type = rep(c("A", "B"), 10)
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
    quantile_score = runif(30, -1, 1),
    output_type = rep(c("ATAC", "DNase", "H3K27ac"), 10),
    gene_name = rep(c("NPAS3", "FOXP2", "SHANK3"), each = 10)
  )
  obj <- AlphaVarSet(dat)
  
  # Default grouping by output_type
  p1 <- av_plot_ecdf(obj)
  expect_true(inherits(p1, "ggplot"))
  
  # Group by gene_name
  p2 <- av_plot_ecdf(obj, group_by = "gene_name")
  expect_true(inherits(p2, "ggplot"))
  expect_true(grepl("gene_name", p2$labels$subtitle))
  
  # Invalid column should error

  expect_error(av_plot_ecdf(obj, group_by = "nonexistent"), "not found")
})

test_that("av_plot_ecdf supports filter_groups parameter", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:30),
    quantile_score = runif(30, -1, 1),
    output_type = rep(c("ATAC", "DNase", "H3K27ac"), 10),
    gene_name = rep(c("NPAS3", "FOXP2", "SHANK3"), each = 10)
  )
  obj <- AlphaVarSet(dat)
  
  # Filter to specific groups
  p <- av_plot_ecdf(obj, group_by = "gene_name", filter_groups = c("NPAS3", "FOXP2"))
  expect_true(inherits(p, "ggplot"))
  
  # Check that only filtered groups are in the plot data
  plot_data <- ggplot2::ggplot_build(p)$data[[1]]
  # Should have 2 groups (NPAS3, FOXP2)
  expect_equal(length(unique(plot_data$colour)), 2)
  
  # Empty filter should warn
  expect_warning(
    av_plot_ecdf(obj, group_by = "gene_name", filter_groups = c("NONEXISTENT")),
    "No data remaining"
  )
})

test_that("av_plot_ridges supports group_by and filter_groups", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:40),
    quantile_score = runif(40, -1, 1),
    output_type = rep(c("ATAC", "DNase"), 20),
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
    quantile_score = runif(30, -1, 1),
    output_type = rep(c("A", "B", "C"), 10),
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
    quantile_score = runif(30, -1, 1),
    output_type = rep(c("A", "B", "C"), 10)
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
    quantile_score = runif(30, -1, 1),
    output_type = rep(c("A", "B", "C"), 10)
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
    quantile_score = runif(20, 0, 1),
    output_type = rep(c("A", "B"), 10)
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
    quantile_score = runif(40, -1, 1),
    output_type = rep(c("A", "B", "C", "D"), 10)
  )
  obj <- AlphaVarSet(dat)
  
  # Default
  p1 <- av_plot_directionality(obj)
  expect_true(inherits(p1, "ggplot"))
  
  # Filter to specific modalities
  p2 <- av_plot_directionality(obj, facet_by = "output_type", filter_groups = c("A", "B"))
  expect_true(inherits(p2, "ggplot"))
  
  # Empty filter should warn
  expect_warning(
    av_plot_directionality(obj, filter_groups = c("NONEXISTENT")),
    "No data remaining"
  )
})

test_that("Volcano plot handles missing stats", {
  dat <- dplyr::tibble(
    variant_id = 1:10, quantile_score = 0.5, output_type = "A"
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
    quantile_score = c(runif(50, 0.8, 1), runif(50, -1, -0.8)),
    output_type = rep(c("ATAC", "DNase"), 50)
  )
  obj <- AlphaVarSet(dat)
  obj <- av_calc_enrichment(obj, group_by = "output_type", threshold = 0.5)

  p <- av_plot_volcano(obj)
  expect_true(inherits(p, "ggplot"))

  # Check that hover_text is in the plot data
  expect_true("hover_text" %in% names(p$data))

  # Verify hover text contains expected elements
  hover_samples <- head(p$data$hover_text, 1)
  expect_true(grepl("Log2 OR:", hover_samples))
  expect_true(grepl("adj. P:", hover_samples))
  expect_true(grepl("N entries:", hover_samples))
})

test_that("Volcano color logic uses p_adj only, not |log2OR| > 1", {
  # Create data where log2OR is between 0 and 1 but p_adj is significant
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:200),
    quantile_score = c(runif(100, 0.6, 0.7), runif(100, 0, 0.1)),
    output_type = rep(c("High", "Low"), each = 100)
  )
  obj <- AlphaVarSet(dat)
  obj <- av_calc_enrichment(obj, group_by = "output_type", threshold = 0.5)

  p <- av_plot_volcano(obj)

  # Significant points with positive log2OR should be "Enriched" even if |log2OR| < 1
  plot_data <- p$data
  sig_positive <- plot_data[plot_data$p_adj < 0.05 & plot_data$log2OR > 0, ]
  if (nrow(sig_positive) > 0) {
    expect_true(all(sig_positive$class == "Enriched"))
  }
})

test_that("Volcano title includes quantile_score mode and threshold", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:50),
    quantile_score = runif(50),
    output_type = rep(c("A", "B"), 25)
  )
  obj <- AlphaVarSet(dat)
  obj <- av_calc_enrichment(obj, threshold = 0.6)

  p <- av_plot_volcano(obj)
  # Title should mention quantile_score type and threshold value
  expect_true(grepl("0.6", p$labels$title))
  expect_true(grepl("Quantile Score", p$labels$title))
})

# ===========================================================================
# TASK_17: Enrichment Bar Chart Tests
# ===========================================================================

test_that("av_plot_enrichment_bar handles missing stats", {
  dat <- dplyr::tibble(
    variant_id = 1:10, quantile_score = 0.5, output_type = "A"
  )
  obj <- AlphaVarSet(dat)
  expect_error(av_plot_enrichment_bar(obj), "Please run av_calc_enrichment")
})

test_that("av_plot_enrichment_bar returns a ggplot", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:100),
    quantile_score = c(runif(50, 0.8, 1), runif(50, -1, -0.8)),
    output_type = rep(c("ATAC", "DNase"), 50)
  )
  obj <- AlphaVarSet(dat)
  obj <- av_calc_enrichment(obj, group_by = "output_type", threshold = 0.5)

  p <- av_plot_enrichment_bar(obj)
  expect_true(inherits(p, "ggplot"))

  # Check hover_text for plotly

  expect_true("hover_text" %in% names(p$data))
  hover <- head(p$data$hover_text, 1)
  expect_true(grepl("Log2 OR:", hover))
  expect_true(grepl("adj. P:", hover))
})

test_that("av_plot_enrichment_bar respects top_n", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:500),
    quantile_score = runif(500, -1, 1),
    output_type = sample(LETTERS[1:15], 500, replace = TRUE)
  )
  obj <- AlphaVarSet(dat)
  obj <- av_calc_enrichment(obj, group_by = "output_type", threshold = 0.3)

  p_5 <- av_plot_enrichment_bar(obj, top_n = 5)
  p_all <- av_plot_enrichment_bar(obj, top_n = 20)

  # The top_n = 5 plot should have at most 5 groups
  expect_true(nrow(p_5$data) <= 5)
  expect_true(nrow(p_all$data) <= 20)
})

test_that("av_plot_enrichment_bar title includes quantile_score mode and threshold", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:50),
    quantile_score = runif(50),
    output_type = rep(c("A", "B"), 25)
  )
  obj <- AlphaVarSet(dat)
  obj <- av_calc_enrichment(obj, threshold = 0.7)

  p <- av_plot_enrichment_bar(obj)
  expect_true(grepl("0.7", p$labels$title))
  expect_true(grepl("Quantile Score", p$labels$title))
})


# ===========================================================================
# TASK_15: Theme & ECDF Upgrade Tests
# ===========================================================================

test_that("av_theme_alpha returns a ggplot2 theme", {
  th <- AlphaVaR:::av_theme_alpha()
  expect_true(inherits(th, "theme"))
  
  # Check key properties are set
  expect_equal(th$text$colour, "#000000")
  expect_equal(th$plot.title$face, "bold")
  expect_true(inherits(th$panel.grid.minor, "element_blank"))
})

test_that("av_theme_alpha respects custom base_size", {
  th_small <- AlphaVaR:::av_theme_alpha(base_size = 10)
  th_large <- AlphaVaR:::av_theme_alpha(base_size = 16)
  
  # axis.text size should differ

  expect_equal(th_small$axis.text$size, 9)
  expect_equal(th_large$axis.text$size, 15)
})

test_that("av_plot_ecdf basic functionality", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:30),
    quantile_score = runif(30, 0.01, 1),
    output_type = rep(c("A", "B", "C"), 10)
  )
  obj <- AlphaVarSet(dat)
  
  # Default call
  p1 <- av_plot_ecdf(obj)
  expect_true(inherits(p1, "ggplot"))
  
  # With filter_groups
  p2 <- av_plot_ecdf(obj, abs_score = TRUE, group_by = "output_type",
                     filter_groups = c("A", "B"))
  expect_true(inherits(p2, "ggplot"))
})

test_that("av_plot_ecdf uses step geom without text aesthetic", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:30),
    quantile_score = runif(30, -1, 1),
    output_type = rep(c("ATAC", "DNase", "H3K27ac"), 10)
  )
  obj <- AlphaVarSet(dat)
  
  p <- av_plot_ecdf(obj)
  
  # Step geom via stat_ecdf
  layer_classes <- sapply(p$layers, function(l) class(l$geom)[1])
  expect_true(any(layer_classes %in% c("GeomStep", "GeomLine")))
  
  # No text aesthetic (removed to prevent ghost hover points in plotly)
  expect_false("text" %in% names(p$mapping))
})

test_that("av_plot_qc_dist uses active quantile_score column and sets correct labels", {
  dat <- dplyr::tibble(
    variant_id = 1:20,
    quantile_score      = runif(20),
    raw_score  = runif(20, 0, 100)
  )
  obj_q <- AlphaVarSet(dat)
  obj_r <- av_set_active_score(obj_q, "raw")

  p_q <- av_plot_qc_dist(obj_q)
  p_r <- av_plot_qc_dist(obj_r)

  # Mapped aesthetic should reflect the active quantile_score column
  expect_equal(rlang::as_label(p_q$mapping$x), "quantile_score")
  expect_equal(rlang::as_label(p_r$mapping$x), "raw_score")

  # Titles should mention the quantile_score mode
  expect_true(grepl("Quantile Score", p_q$labels$title))
  expect_true(grepl("Raw Score",      p_r$labels$title))
})

test_that("av_plot_qc_dist density type sets correct y-axis label", {
  dat <- dplyr::tibble(variant_id = 1:10, quantile_score = runif(10))
  obj <- AlphaVarSet(dat)

  p_h <- av_plot_qc_dist(obj, type = "histogram")
  p_d <- av_plot_qc_dist(obj, type = "density")

  expect_equal(p_h$labels$y, "Count")
  expect_equal(p_d$labels$y, "Density")
})

test_that("av_plot_qc_dist rejects invalid type argument", {
  dat <- dplyr::tibble(variant_id = 1:5, quantile_score = runif(5))
  obj <- AlphaVarSet(dat)
  expect_error(av_plot_qc_dist(obj, type = "boxplot"), "arg")
})

test_that("all av_plot_* functions use av_theme_alpha", {
  # Verify theme consistency across all main plot functions
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:20),
    quantile_score = runif(20, -1, 1),
    output_type = rep(c("A", "B"), 10)
  )
  obj <- AlphaVarSet(dat)
  
  plots <- list(
    ridges = av_plot_ridges(obj),
    ecdf = av_plot_ecdf(obj),
    ranking = av_plot_ranking(obj),
    qc_dist = av_plot_qc_dist(obj)
  )
  
  for (name in names(plots)) {
    p <- plots[[name]]
    # All should use black axis text from av_theme_alpha
    built <- ggplot2::ggplot_build(p)
    theme_used <- built$plot$theme
    expect_equal(theme_used$text$colour, "#000000",
                 info = paste("Theme text colour check failed for:", name))
  }
})
