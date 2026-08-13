# Visualization tests run on the shipped AlphaGenome example (av_test_obj()), so
# the vocabulary under test is the one the parser actually sees: 11 real
# output_type modalities, ENCODE biosample terms, no invented "tissue" column.
# Where an assertion depends on exact counts, av_test_fixture() keeps the numbers
# hand-set while still drawing every category value from the real file.

test_that("Visualization functions return ggplots", {
  obj <- av_test_obj()

  # Test Ridge (without stats)
  p1 <- av_plot_distribution(obj, style = "ridges")
  expect_true(inherits(p1, "ggplot"))

  # Test ECDF
  p2 <- av_plot_distribution(obj, style = "ecdf")
  expect_true(inherits(p2, "ggplot"))

  # Test Ranking
  p3 <- av_plot_distribution(obj, style = "boxplots")
  expect_true(inherits(p3, "ggplot"))
})

test_that("av_plot_distribution (ecdf) supports group_by parameter", {
  obj <- av_test_obj()

  # Default grouping by output_type
  p1 <- av_plot_distribution(obj, style = "ecdf")
  expect_true(inherits(p1, "ggplot"))

  # Group by biosample_type. The four tracks without a biosample annotation are
  # dropped, and the drop must be announced rather than silent.
  expect_warning(
    p2 <- av_plot_distribution(obj, style = "ecdf", group_by = "biosample_type"),
    "Dropped 4 of 2676"
  )
  expect_true(inherits(p2, "ggplot"))
  expect_true(grepl("biosample_type", p2$labels$subtitle))

  # Invalid column should error

  expect_error(av_plot_distribution(obj, style = "ecdf", group_by = "nonexistent"), "not found")
})

test_that("av_plot_distribution (ecdf) supports filter_groups parameter", {
  obj <- av_test_obj()

  # Filter to specific groups
  p <- av_plot_distribution(obj, style = "ecdf", group_by = "biosample_type",
                            filter_groups = c("cell_line", "tissue"))
  expect_true(inherits(p, "ggplot"))

  # Check that only filtered groups are in the plot data
  plot_data <- ggplot2::ggplot_build(p)$data[[1]]
  # Should have 2 groups (cell_line, tissue)
  expect_equal(length(unique(plot_data$colour)), 2)

  # Empty filter should warn, both about the unknown value and the empty result
  expect_warning(
    expect_warning(
      av_plot_distribution(obj, style = "ecdf", group_by = "biosample_type",
                           filter_groups = c("NONEXISTENT")),
      "ignoring unknown"
    ),
    "No data remaining"
  )
})

test_that("av_plot_distribution (ridges) supports group_by and filter_groups", {
  obj <- av_test_obj()

  # Group by biosample_type (the real column; AlphaGenome emits no "tissue" field)
  expect_warning(
    p1 <- av_plot_distribution(obj, style = "ridges", group_by = "biosample_type"),
    "Dropped 4 of 2676"
  )
  expect_true(inherits(p1, "ggplot"))

  # Filter to specific biosample types
  p2 <- av_plot_distribution(obj, style = "ridges", group_by = "biosample_type",
                             filter_groups = c("cell_line", "primary_cell"))
  expect_true(inherits(p2, "ggplot"))

  # Invalid column should error
  expect_error(av_plot_distribution(obj, style = "ridges", group_by = "nonexistent"), "not found")
})

test_that("av_plot_distribution (boxplots) supports group_by and filter_groups", {
  obj <- av_test_obj()
  # user_cohort is deliberately not an AlphaGenome field: it proves the plot
  # groups by columns the user attaches, not only by the shipped schema.
  obj$data$user_cohort <- rep(c("cohort_A", "cohort_B", "cohort_C"),
                              length.out = nrow(obj$data))

  # Group by the user column
  p1 <- av_plot_distribution(obj, style = "boxplots", group_by = "user_cohort")
  expect_true(inherits(p1, "ggplot"))

  # Filter groups
  p2 <- av_plot_distribution(obj, style = "boxplots", group_by = "user_cohort",
                             filter_groups = c("cohort_A", "cohort_B"))
  expect_true(inherits(p2, "ggplot"))
})

test_that("av_plot_distribution (boxplots) supports orientation parameter", {
  obj <- av_test_obj()

  # Default = horizontal (backwards compatible with existing coord_flip)
  p_h <- av_plot_distribution(obj, style = "boxplots", orientation = "horizontal")
  expect_true(inherits(p_h, "ggplot"))

  # Vertical orientation
  p_v <- av_plot_distribution(obj, style = "boxplots", orientation = "vertical")
  expect_true(inherits(p_v, "ggplot"))

  # Invalid orientation errors (match.arg now produces "should be one of")
  expect_error(av_plot_distribution(obj, style = "boxplots", orientation = "diagonal"), "one of")
})

test_that("av_plot_distribution (boxplots) supports add_jitter parameter", {
  obj <- av_test_obj()

  # With jitter (default FALSE for backwards compat)
  p_jitter <- av_plot_distribution(obj, style = "boxplots", add_jitter = TRUE)
  expect_true(inherits(p_jitter, "ggplot"))

  # Without jitter
  p_no_jitter <- av_plot_distribution(obj, style = "boxplots", add_jitter = FALSE)
  expect_true(inherits(p_no_jitter, "ggplot"))

  # Check that jitter layer is present when enabled (geom_jitter uses GeomPoint)
  layers_jitter <- sapply(p_jitter$layers, function(l) class(l$geom)[1])
  expect_true("GeomPoint" %in% layers_jitter)

  # Check that no GeomPoint layer exists when jitter disabled
  layers_no <- sapply(p_no_jitter$layers, function(l) class(l$geom)[1])
  expect_false("GeomPoint" %in% layers_no)
})

test_that("av_plot_distribution (boxplots) backwards compatible with old signature", {
  obj <- av_test_obj()

  # Old-style call (no orientation, no jitter) still works

  p <- av_plot_distribution(obj, style = "boxplots")
  expect_true(inherits(p, "ggplot"))

  # Old-style with abs_score
  p2 <- av_plot_distribution(obj, style = "boxplots", abs_score = FALSE)
  expect_true(inherits(p2, "ggplot"))
})

test_that("av_plot_distribution (directionality) supports filter_groups", {
  obj <- av_test_obj()

  # Default
  p1 <- av_plot_distribution(obj, style = "directionality")
  expect_true(inherits(p1, "ggplot"))

  # Filter to specific modalities
  p2 <- av_plot_distribution(obj, style = "directionality", group_by = "output_type",
                             filter_groups = c("ATAC", "CHIP_TF"))
  expect_true(inherits(p2, "ggplot"))

  # Empty filter should warn, both about the unknown value and the empty result
  expect_warning(
    expect_warning(
      av_plot_distribution(obj, style = "directionality", filter_groups = c("NONEXISTENT")),
      "ignoring unknown"
    ),
    "No data remaining"
  )
})

test_that("Volcano plot handles missing stats", {
  obj <- av_test_obj()

  # Must fail because av_calc_enrichment wasn't run
  expect_error(av_plot_enrichment(obj, style = "volcano"), "Please run av_calc_enrichment")

  # Run stats and try again
  obj <- av_calc_enrichment(obj)
  p <- av_plot_enrichment(obj, style = "volcano")
  expect_true(inherits(p, "ggplot"))
})

test_that("Volcano plot includes hover text for plotly", {
  obj <- av_test_obj()
  obj <- av_calc_enrichment(obj, group_by = "output_type", threshold = 0.5)

  p <- av_plot_enrichment(obj, style = "volcano")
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
  # Hit counts are hand-picked so log2OR really does land inside (0, 1) while the
  # Fisher test stays significant, the situation the colour rule must survive.
  # Per modality across both variants: CHIP_TF 240/400 hits, CHIP_HISTONE 190/400.
  # log2OR(CHIP_TF) = log2((240 * 210) / (160 * 190)) = log2(50400 / 30400) = 0.7294.
  obj <- av_test_fixture(
    modalities  = c("CHIP_TF", "CHIP_HISTONE"),
    n_per_group = 200L,
    # Grid order is rep_id, then modality, then variant, so this 400-value block
    # is the per-variant pattern and recycles unchanged onto the second variant.
    scores      = c(rep(0.9, 120), rep(0.1, 80),
                    rep(0.9, 95), rep(0.1, 105))
  )
  obj <- av_calc_enrichment(obj, group_by = "output_type", threshold = 0.5)

  p <- av_plot_enrichment(obj, style = "volcano")

  # Significant points with positive log2OR should be "Enriched" even if |log2OR| < 1
  plot_data <- p$data
  sig_positive <- plot_data[plot_data$p_adj < 0.05 & plot_data$log2OR > 0, ]
  expect_equal(nrow(sig_positive), 1L)
  expect_equal(sig_positive$log2OR, log2(50400 / 30400), tolerance = 1e-6)
  expect_true(all(abs(sig_positive$log2OR) < 1))
  expect_true(all(sig_positive$class == "Enriched"))
})

test_that("Volcano title includes quantile_score mode and threshold", {
  obj <- av_test_obj()
  obj <- av_calc_enrichment(obj, threshold = 0.6)

  p <- av_plot_enrichment(obj, style = "volcano")
  # Title should mention quantile_score type and threshold value
  expect_true(grepl("0.6", p$labels$title))
  expect_true(grepl("Quantile Score", p$labels$title))
})

# ===========================================================================
# TASK_17: Enrichment Bar Chart Tests
# ===========================================================================

test_that("av_plot_enrichment (bar) handles missing stats", {
  obj <- av_test_obj()
  expect_error(av_plot_enrichment(obj, style = "bar"), "Please run av_calc_enrichment")
})

test_that("av_plot_enrichment (bar) returns a ggplot", {
  obj <- av_test_obj()
  obj <- av_calc_enrichment(obj, group_by = "output_type", threshold = 0.5)

  p <- av_plot_enrichment(obj, style = "bar")
  expect_true(inherits(p, "ggplot"))

  # Check hover_text for plotly

  expect_true("hover_text" %in% names(p$data))
  hover <- head(p$data$hover_text, 1)
  expect_true(grepl("Log2 OR:", hover))
  expect_true(grepl("adj. P:", hover))
})

test_that("av_plot_enrichment (bar) respects top_n", {
  obj <- av_test_obj()
  # biosample_name carries 620 non-missing elements, far past both cutoffs, so
  # truncation is actually exercised instead of being masked by a short list.
  expect_warning(
    obj <- av_calc_enrichment(obj, group_by = "biosample_name", threshold = 0.3),
    "Dropped 4 of 2676"
  )

  p_5 <- av_plot_enrichment(obj, style = "bar", top_n = 5)
  p_all <- av_plot_enrichment(obj, style = "bar", top_n = 20)

  # The top_n = 5 plot should have exactly 5 groups
  expect_equal(nrow(p_5$data), 5L)
  expect_equal(nrow(p_all$data), 20L)
})

test_that("av_plot_enrichment (bar) title includes quantile_score mode and threshold", {
  obj <- av_test_obj()
  obj <- av_calc_enrichment(obj, threshold = 0.7)

  p <- av_plot_enrichment(obj, style = "bar")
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

test_that("av_plot_distribution (ecdf) basic functionality", {
  obj <- av_test_obj()

  # Default call
  p1 <- av_plot_distribution(obj, style = "ecdf")
  expect_true(inherits(p1, "ggplot"))

  # With filter_groups
  p2 <- av_plot_distribution(obj, style = "ecdf", abs_score = TRUE, group_by = "output_type",
                     filter_groups = c("ATAC", "DNASE"))
  expect_true(inherits(p2, "ggplot"))
})

test_that("av_plot_distribution (ecdf) uses step geom without text aesthetic", {
  obj <- av_test_obj()

  p <- av_plot_distribution(obj, style = "ecdf")

  # Step geom via stat_ecdf
  layer_classes <- sapply(p$layers, function(l) class(l$geom)[1])
  expect_true(any(layer_classes %in% c("GeomStep", "GeomLine")))

  # No text aesthetic (removed to prevent ghost hover points in plotly)
  expect_false("text" %in% names(p$mapping))
})

test_that("all av_plot_* functions use av_theme_alpha", {
  # Verify theme consistency across all main plot functions
  obj <- av_test_obj()

  plots <- list(
    ridges = av_plot_distribution(obj, style = "ridges"),
    ecdf = av_plot_distribution(obj, style = "ecdf"),
    ranking = av_plot_distribution(obj, style = "boxplots")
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
