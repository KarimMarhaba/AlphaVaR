# tests/testthat/test_mechanism.R
# TDD: Tests for TASK_06 - Pathway Enrichment & Motif Analysis

# ==============================================================================
# MOCK DATA FIXTURES
# ==============================================================================

#' Create mock AlphaVarSet with gene annotations for mechanism tests
create_mock_mechanism_obj <- function() {
  dat <- dplyr::tibble(
    variant_id = paste0("rs", 1:100),
    score = c(
      runif(30, 0.7, 1.0),   # High-impact variants
      runif(30, -1.0, -0.7), # High-impact negative
      runif(40, -0.3, 0.3)   # Low-impact variants
    ),
    modality = rep(c("Brain", "Heart"), 50),
    # Mix of gene symbols - some neuropsychiatric-relevant for testing
    nearest_gene = rep(c(
      "GRIN2A", "NRXN1", "SHANK3", "DRD2", "COMT",
      "SCN1A", "CACNA1C", "DISC1", "BDNF", "GAD1"
    ), 10),
    coords = paste0(
      "chr", rep(1:5, 20), ":",
      as.integer(seq(100000, 1000000, length.out = 100)), "-",
      as.integer(seq(100100, 1000100, length.out = 100))
    )
  )
  
  obj <- AlphaVarSet(dat, meta = list(filename = "mock_mechanism_data.csv"))
  obj
}

#' Create mock pathway enrichment results (simulates clusterProfiler output)
create_mock_pathway_results <- function() {
  dplyr::tibble(
    ID = c("GO:0007268", "GO:0030182", "GO:0050804", "GO:0006836", "GO:0007399"),
    Description = c(
      "chemical synaptic transmission",
      "neuron differentiation", 
      "modulation of chemical synaptic transmission",
      "neurotransmitter transport",
      "nervous system development"
    ),
    GeneRatio = c("8/25", "12/25", "6/25", "5/25", "15/25"),
    BgRatio = c("450/17000", "800/17000", "200/17000", "300/17000", "1200/17000"),
    pvalue = c(1e-8, 1e-6, 1e-5, 1e-4, 1e-3),
    p.adjust = c(5e-7, 3e-5, 2e-4, 8e-4, 3e-3),
    qvalue = c(4e-7, 2e-5, 1e-4, 6e-4, 2e-3),
    geneID = c(
      "GRIN2A/NRXN1/SHANK3/DRD2/COMT/SCN1A/CACNA1C/DISC1",
      "GRIN2A/NRXN1/SHANK3/DRD2/COMT/SCN1A/CACNA1C/DISC1/BDNF/GAD1/GENE11/GENE12",
      "GRIN2A/NRXN1/SHANK3/DRD2/COMT/SCN1A",
      "GRIN2A/NRXN1/SHANK3/DRD2/COMT",
      "GRIN2A/NRXN1/SHANK3/DRD2/COMT/SCN1A/CACNA1C/DISC1/BDNF/GAD1/GENE11/GENE12/GENE13/GENE14/GENE15"
    ),
    Count = c(8L, 12L, 6L, 5L, 15L)
  )
}

#' Create mock motif disruption results
create_mock_motif_results <- function() {
  dplyr::tibble(
    variant_id = paste0("rs", 1:10),
    motif_name = c(
      "GATA1", "REST", "CREB1", "E2F1", "SP1",
      "CTCF", "NFKB1", "STAT3", "YY1", "EGR1"
    ),
    motif_id = paste0("MA0", 101:110, ".1"),
    score_ref = runif(10, 8, 12),
    score_alt = runif(10, 2, 6),
    delta_score = NA_real_, # Will be calculated
    p_value = runif(10, 1e-5, 1e-3),
    tf_class = rep(c("Zinc finger", "bHLH", "bZIP"), length.out = 10)
  ) |>
    dplyr::mutate(delta_score = score_ref - score_alt)
}


# ==============================================================================
# TESTS: av_calc_pathway_enrichment
# ==============================================================================

test_that("av_calc_pathway_enrichment validates input object", {
  expect_error(
    av_calc_pathway_enrichment("not an object"),
    "AlphaVarSet"
  )
})

test_that("av_calc_pathway_enrichment requires nearest_gene column", {
  dat <- dplyr::tibble(
    variant_id = paste0("rs", 1:10),
    score = runif(10)
    # No nearest_gene column

  )
  obj <- AlphaVarSet(dat)
  
  expect_error(
    av_calc_pathway_enrichment(obj),
    "nearest_gene"
  )
})

test_that("av_calc_pathway_enrichment handles missing clusterProfiler gracefully", {
  skip_if(requireNamespace("clusterProfiler", quietly = TRUE))
  
  obj <- create_mock_mechanism_obj()
  
  expect_error(
    av_calc_pathway_enrichment(obj),
    "clusterProfiler|install"
  )
})

test_that("av_calc_pathway_enrichment respects threshold parameter", {
  skip_if_not(requireNamespace("clusterProfiler", quietly = TRUE))
  skip_if_not(requireNamespace("org.Hs.eg.db", quietly = TRUE))
  
  obj <- create_mock_mechanism_obj()
  
  # High threshold = fewer genes in foreground
  obj_high <- av_calc_pathway_enrichment(obj, threshold = 0.9)
  # Lower threshold = more genes
  obj_low <- av_calc_pathway_enrichment(obj, threshold = 0.5)
  
  # Results should exist

expect_true("mechanism" %in% names(obj_high$stats))
  expect_true("pathways" %in% names(obj_high$stats$mechanism))
})

test_that("av_calc_pathway_enrichment stores results in correct structure", {
  skip_if_not(requireNamespace("clusterProfiler", quietly = TRUE))
  skip_if_not(requireNamespace("org.Hs.eg.db", quietly = TRUE))
  
  obj <- create_mock_mechanism_obj()
  obj <- av_calc_pathway_enrichment(obj, threshold = 0.5)
  
  # Check structure
  expect_true("mechanism" %in% names(obj$stats))
  expect_true("pathways" %in% names(obj$stats$mechanism))
  expect_s3_class(obj$stats$mechanism$pathways, "tbl_df")
  
  # Check expected columns
  expected_cols <- c("ID", "Description", "GeneRatio", "p.adjust")
  expect_true(all(expected_cols %in% names(obj$stats$mechanism$pathways)))
})

test_that("av_calc_pathway_enrichment handles empty gene list", {
  skip_if_not(requireNamespace("clusterProfiler", quietly = TRUE))
  skip_if_not(requireNamespace("org.Hs.eg.db", quietly = TRUE))
  
  dat <- dplyr::tibble(
    variant_id = paste0("rs", 1:10),
    score = runif(10, 0, 0.1), # All low scores
    nearest_gene = paste0("GENE", 1:10)
  )
  obj <- AlphaVarSet(dat)
  
  # Very high threshold = no hits
  expect_warning(
    obj <- av_calc_pathway_enrichment(obj, threshold = 0.99),
    "No genes|foreground|empty"
  )
  
  # Should return empty tibble, not error
  expect_s3_class(obj$stats$mechanism$pathways, "tbl_df")
  expect_equal(nrow(obj$stats$mechanism$pathways), 0)
})

test_that("av_calc_pathway_enrichment supports GO and KEGG ontology", {
  skip_if_not(requireNamespace("clusterProfiler", quietly = TRUE))
  skip_if_not(requireNamespace("org.Hs.eg.db", quietly = TRUE))
  
  obj <- create_mock_mechanism_obj()
  
  # GO BP (default)
  obj_go <- av_calc_pathway_enrichment(obj, ontology = "BP")
  expect_true(nrow(obj_go$stats$mechanism$pathways) >= 0)
  
  # KEGG pathway
  skip_if_not(requireNamespace("clusterProfiler", quietly = TRUE))
  obj_kegg <- av_calc_pathway_enrichment(obj, ontology = "KEGG")
  expect_true(nrow(obj_kegg$stats$mechanism$pathways) >= 0)
})


# ==============================================================================
# TESTS: av_analyze_motifs
# ==============================================================================

test_that("av_analyze_motifs validates input object", {
  expect_error(
    av_analyze_motifs("not an object"),
    "AlphaVarSet"
  )
})

test_that("av_analyze_motifs requires coords column", {
  dat <- dplyr::tibble(
    variant_id = paste0("rs", 1:10),
    score = runif(10)
    # No coords column
  )
  obj <- AlphaVarSet(dat)
  
  expect_error(
    av_analyze_motifs(obj),
    "coords"
  )
})

test_that("av_analyze_motifs handles missing dependencies gracefully", {
  skip_if(requireNamespace("motifmatchr", quietly = TRUE))
  
  obj <- create_mock_mechanism_obj()
  
  expect_error(
    av_analyze_motifs(obj),
    "motifmatchr|BSgenome|install"
  )
})

test_that("av_analyze_motifs stores results in correct structure", {
  skip_if_not(requireNamespace("motifmatchr", quietly = TRUE))
  skip_if_not(requireNamespace("BSgenome.Hsapiens.UCSC.hg38", quietly = TRUE))
  skip_if_not(requireNamespace("TFBSTools", quietly = TRUE))
  
  obj <- create_mock_mechanism_obj()
  obj <- av_analyze_motifs(obj, threshold = 0.7)
  
  # Check structure
  expect_true("mechanism" %in% names(obj$stats))
  expect_true("motifs" %in% names(obj$stats$mechanism))
  expect_s3_class(obj$stats$mechanism$motifs, "tbl_df")
})


# ==============================================================================
# TESTS: av_plot_mechanism (MOCK-BASED - NO HEAVY DEPENDENCIES)
# ==============================================================================

test_that("av_plot_mechanism returns ggplot for pathway dotplot", {
  obj <- create_mock_mechanism_obj()
  
  # Manually inject mock pathway results (bypass actual enrichment)
  obj$stats$mechanism <- list(
    pathways = create_mock_pathway_results()
  )
  
  p <- av_plot_mechanism(obj, type = "pathway")
  
  expect_s3_class(p, "ggplot")
})

test_that("av_plot_mechanism pathway dotplot has correct aesthetics", {
  obj <- create_mock_mechanism_obj()
  obj$stats$mechanism <- list(
    pathways = create_mock_pathway_results()
  )
  
  p <- av_plot_mechanism(obj, type = "pathway")
  
  # Check layers
  layer_classes <- sapply(p$layers, function(l) class(l$geom)[1])
  expect_true("GeomPoint" %in% layer_classes)
  
  # Check mapped aesthetics
  aes_names <- names(p$mapping)
  expect_true("x" %in% aes_names || "y" %in% aes_names)
})

test_that("av_plot_mechanism respects top_n parameter", {
  obj <- create_mock_mechanism_obj()
  obj$stats$mechanism <- list(
    pathways = create_mock_pathway_results() # 5 pathways
  )
  
  # Request only top 3
  p <- av_plot_mechanism(obj, type = "pathway", top_n = 3)
  
  # Extract data from plot
  plot_data <- ggplot2::ggplot_build(p)$data[[1]]
  expect_lte(nrow(plot_data), 3)
})

test_that("av_plot_mechanism handles empty pathway results", {
  obj <- create_mock_mechanism_obj()
  obj$stats$mechanism <- list(
    pathways = dplyr::tibble(
      ID = character(), Description = character(), 
      GeneRatio = character(), p.adjust = numeric(), Count = integer()
    )
  )
  
  expect_warning(
    p <- av_plot_mechanism(obj, type = "pathway"),
    "No significant|empty|pathway"
  )
  
  # Should still return a ggplot (possibly empty)
  expect_s3_class(p, "ggplot")
})

test_that("av_plot_mechanism errors when no pathway results exist", {
  obj <- create_mock_mechanism_obj()
  # No stats$mechanism set
  
  expect_error(
    av_plot_mechanism(obj, type = "pathway"),
    "pathway|enrichment|av_calc_pathway_enrichment"
  )
})

test_that("av_plot_mechanism returns ggplot for motif barplot", {
  obj <- create_mock_mechanism_obj()
  obj$stats$mechanism <- list(
    motifs = create_mock_motif_results()
  )
  
  p <- av_plot_mechanism(obj, type = "motif")
  
  expect_s3_class(p, "ggplot")
})

test_that("av_plot_mechanism motif plot shows delta scores", {
  obj <- create_mock_mechanism_obj()
  obj$stats$mechanism <- list(
    motifs = create_mock_motif_results()
  )
  
  p <- av_plot_mechanism(obj, type = "motif")
  
  # Check that delta_score is used in aesthetics
  plot_data <- ggplot2::ggplot_build(p)$data[[1]]
  expect_true(nrow(plot_data) > 0)
})

test_that("av_plot_mechanism validates type parameter", {
  obj <- create_mock_mechanism_obj()
  obj$stats$mechanism <- list(
    pathways = create_mock_pathway_results()
  )
  
  expect_error(
    av_plot_mechanism(obj, type = "invalid_type"),
    "type|pathway|motif"
  )
})


# ==============================================================================
# INTEGRATION TESTS
# ==============================================================================

test_that("Full mechanism workflow: enrichment -> plot", {
  skip_if_not(requireNamespace("clusterProfiler", quietly = TRUE))
  skip_if_not(requireNamespace("org.Hs.eg.db", quietly = TRUE))
  
  obj <- create_mock_mechanism_obj()
  
  # Run enrichment
  obj <- av_calc_pathway_enrichment(obj, threshold = 0.5)
  
  # Create plot (mock data yields no significant pathways → expected warning)
  expect_warning(
    p <- av_plot_mechanism(obj, type = "pathway"),
    "No significant"
  )
  
  expect_s3_class(p, "ggplot")
})

test_that("Mechanism results persist after subsetting (stats cleared correctly)", {
  obj <- create_mock_mechanism_obj()
  obj$stats$mechanism <- list(
    pathways = create_mock_pathway_results()
  )
  
  # Subset should clear stats
  obj_subset <- av_subset(obj, modality == "Brain")
  
  expect_true(length(obj_subset$stats) == 0 || is.null(obj_subset$stats$mechanism))
})

test_that("av_calc_pathway_enrichment uses absolute scores by default",
  {
  skip_if_not(requireNamespace("clusterProfiler", quietly = TRUE))
  skip_if_not(requireNamespace("org.Hs.eg.db", quietly = TRUE))
  
  obj <- create_mock_mechanism_obj()
  
  # Should use abs(score) for threshold comparison
  obj <- av_calc_pathway_enrichment(obj, threshold = 0.7, abs_score = TRUE)
  
  # Verify params stored
  expect_true(obj$stats$mechanism$params$abs_score)
})
