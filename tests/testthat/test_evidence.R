# Tests for av_score_evidence()
# TASK: Dual-Method Causal Evidence Scoring (TASK_6_pillar)

# ===========================================================================
# Test Fixtures
# ===========================================================================

#' Create a mock AlphaVarSet with known gene scores for evidence testing.
#'
#' 2 variants:
#'   var_TIER1: Has RNA_SEQ tracks with gene annotations → Tier 1
#'   var_TIER2: Only ATAC tracks, no gene annotations → Tier 2
#'
#' Both variants have been through av_annotate_genes() (dist_to_tss present).
#' Mock data includes biosample_name, biosample_type, region_type for expert mode.
.create_evidence_mock <- function() {
  mock_data <- tibble::tibble(
    variant_id = c(
      # var_TIER1: 6 RNA tracks (2 genes × 3 tissues) + 2 ATAC tracks (no gene)
      rep("var_TIER1", 8),
      # var_TIER2: 4 ATAC tracks only (no gene)
      rep("var_TIER2", 4)
    ),
    score = c(
      # var_TIER1 RNA tracks: GeneA gets higher scores
      0.98, 0.96, 0.94,  # GeneA in 3 tissues
      0.80, 0.75, 0.70,  # GeneB in 3 tissues
      0.99, 0.97,         # ATAC (no gene)
      # var_TIER2: pure ATAC
      0.90, 0.88, 0.85, 0.80
    ),
    gene = c(
      # var_TIER1 RNA
      "GeneA", "GeneA", "GeneA",
      "GeneB", "GeneB", "GeneB",
      NA_character_, NA_character_,
      # var_TIER2
      NA_character_, NA_character_, NA_character_, NA_character_
    ),
    gene_type = c(
      rep("protein_coding", 6),
      NA_character_, NA_character_,
      NA_character_, NA_character_, NA_character_, NA_character_
    ),
    modality = factor(c(
      rep("RNA_SEQ", 6), "ATAC", "ATAC",
      "ATAC", "ATAC", "CHIP_HISTONE", "CHIP_HISTONE"
    )),
    # Annotation columns from av_annotate_genes()
    dist_to_tss = c(
      rep(15000, 8),
      rep(120000, 4)
    ),
    nearest_gene = c(
      rep("12345", 8),
      rep("67890", 4)
    ),
    gene_symbol = c(
      rep("NearGene1", 8),
      rep("NearGene2", 4)
    ),
    region_type = c(
      rep("cds", 8),
      rep("intergenic", 4)
    ),
    biosample_name = c(
      "Brain", "Heart", "Liver", "Brain", "Heart", "Liver", "Brain", "Heart",
      "Kidney", "Kidney", "Spleen", "Spleen"
    ),
    biosample_type = factor(c(
      rep("tissue", 6), "primary_cell", "primary_cell",
      "cell_line", "cell_line", "tissue", "tissue"
    )),
    coords = c(
      rep("chr1:100-100", 8),
      rep("chr2:200-200", 4)
    )
  )

  obj <- structure(
    list(
      data = mock_data,
      stats = list(),
      meta = list(
        filename = "mock_evidence.csv",
        active_score = "score",
        filter_history = list()
      )
    ),
    class = "AlphaVarSet"
  )

  # Pre-populate variant summary (from av_summarize_regulatory_impact + pleiotropy)
  obj$stats$summary <- list()
  obj$stats$summary[["variant_id"]] <- tibble::tibble(
    variant_id = c("var_TIER1", "var_TIER2"),
    max_abs_score = c(0.99, 0.90),
    n_tracks = c(8L, 4L),
    n_sig_tracks = c(4L, 2L),
    direction_consistency = c(0.7, 0.8),
    lead_category = c("ATAC", "CHIP_HISTONE"),
    pleiotropy_index = c(0.02, 0.05),
    top_tissue = c("Brain", "Kidney")
  )

  obj
}

#' Mock with a variant that has no genes at all and no annotation
.create_evidence_mock_no_annotation <- function() {
  mock_data <- tibble::tibble(
    variant_id = "var_X",
    score = 0.95,
    modality = factor("ATAC"),
    gene = NA_character_,
    gene_type = NA_character_,
    coords = "chr3:300-300"
    # NOTE: no dist_to_tss, nearest_gene, gene_symbol
  )

  obj <- structure(
    list(
      data = mock_data,
      stats = list(summary = list(
        variant_id = tibble::tibble(
          variant_id = "var_X",
          max_abs_score = 0.95,
          n_tracks = 1L,
          n_sig_tracks = 1L
        )
      )),
      meta = list(filename = "mock.csv", active_score = "score",
                  filter_history = list())
    ),
    class = "AlphaVarSet"
  )
  obj
}

#' Mock with Tier 1 that also has a lncRNA gene (tests gene_types filter)
.create_evidence_mock_gene_types <- function() {
  mock_data <- tibble::tibble(
    variant_id = rep("var_MIXED", 6),
    score = c(0.98, 0.97, 0.96, 0.99, 0.95, 0.50),
    gene = c("ProtGene", "ProtGene", "ProtGene",
             "LncGene", "LncGene", "PseudoGene"),
    gene_type = c("protein_coding", "protein_coding", "protein_coding",
                  "lncRNA", "lncRNA", "processed_pseudogene"),
    modality = factor(rep("RNA_SEQ", 6)),
    dist_to_tss = rep(5000, 6),
    nearest_gene = rep("111", 6),
    gene_symbol = rep("NearbyGene", 6),
    region_type = rep("promoter", 6),
    biosample_name = rep("Brain", 6),
    biosample_type = factor(rep("tissue", 6)),
    coords = rep("chr5:500-500", 6)
  )

  obj <- structure(
    list(
      data = mock_data,
      stats = list(summary = list(
        variant_id = tibble::tibble(
          variant_id = "var_MIXED",
          max_abs_score = 0.99,
          n_tracks = 6L,
          n_sig_tracks = 5L,
          lead_category = "RNA_SEQ",
          top_tissue = "Brain"
        )
      )),
      meta = list(filename = "mock.csv", active_score = "score",
                  filter_history = list())
    ),
    class = "AlphaVarSet"
  )
  obj
}


# ===========================================================================
# Guards
# ===========================================================================

test_that("av_score_evidence errors when variant summary is missing", {
  obj <- .create_evidence_mock()
  obj$stats$summary <- list()

  expect_error(av_score_evidence(obj), "summary.*not found|Run.*av_summarize")
})

test_that("av_score_evidence errors when dist_to_tss column is absent", {
  obj <- .create_evidence_mock_no_annotation()

  expect_error(av_score_evidence(obj), "dist_to_tss|av_annotate_genes")
})

test_that("av_score_evidence errors on non-AlphaVarSet input", {
  expect_error(av_score_evidence(list()), "AlphaVarSet")
})

# ===========================================================================
# Tier 1: Direct Gene Link
# ===========================================================================

test_that("Tier 1 correctly identifies target gene by mean(abs(score))", {
  obj <- .create_evidence_mock()
  res <- av_score_evidence(obj, method = "simple")
  tbl <- res$stats$summary[["variant_id"]]

  row_t1 <- tbl[tbl$variant_id == "var_TIER1", ]

  # GeneA mean abs: mean(0.98, 0.96) = 0.97 (only tracks >= 0.95 qualify)
  # GeneB: none pass threshold
  # GeneA should win
  expect_equal(row_t1$target_gene, "GeneA")
  expect_equal(row_t1$evidence_tier, "Tier 1 (Direct)")
})

test_that("Tier 1 n_target_genes reflects number of qualifying genes", {
  obj <- .create_evidence_mock()
  res <- av_score_evidence(obj, method = "simple")
  tbl <- res$stats$summary[["variant_id"]]

  row_t1 <- tbl[tbl$variant_id == "var_TIER1", ]
  # Only GeneA passes threshold (0.98, 0.96 >= 0.95; 0.94 < 0.95)
  # GeneB: 0.80, 0.75, 0.70 → all below
  expect_equal(row_t1$n_target_genes, 1L)
})

test_that("Tier 1 distance_to_tss is extracted from real data (not hardcoded)", {
  obj <- .create_evidence_mock()
  res <- av_score_evidence(obj, method = "simple")
  tbl <- res$stats$summary[["variant_id"]]

  row_t1 <- tbl[tbl$variant_id == "var_TIER1", ]

  # dist_to_tss for var_TIER1 is 15000 in the mock
  expect_equal(row_t1$distance_to_tss, 15000)
})

# ===========================================================================
# Tier 2: Proximity Fallback
# ===========================================================================

test_that("Tier 2 correctly falls back to annotated gene", {
  obj <- .create_evidence_mock()
  res <- av_score_evidence(obj, method = "simple")
  tbl <- res$stats$summary[["variant_id"]]

  row_t2 <- tbl[tbl$variant_id == "var_TIER2", ]

  # Should be the gene_symbol from annotation
  expect_equal(row_t2$target_gene, "NearGene2")
  expect_equal(row_t2$evidence_tier, "Tier 2 (Distal)")
  expect_equal(row_t2$n_target_genes, 0L)
})

test_that("Tier 2 applies exponential distance decay correctly (simple)", {
  obj <- .create_evidence_mock()
  half_life <- 50000
  res <- av_score_evidence(obj, method = "simple", decay_half_life = half_life)
  tbl <- res$stats$summary[["variant_id"]]

  row_t2 <- tbl[tbl$variant_id == "var_TIER2", ]

  # confidence_modifier = n_sig_tracks / n_tracks = 2 / 4 = 0.5
  expected_decay <- exp(-log(2) * (120000 / half_life))
  expected_index <- 0.90 * 0.5 * expected_decay

  expect_equal(row_t2$alphavar_index, expected_index, tolerance = 1e-8)
  expect_equal(row_t2$distance_to_tss, 120000)
})

test_that("Tier 2 prefers gene_symbol over nearest_gene", {
  obj <- .create_evidence_mock()
  # Clear gene_symbol for var_TIER2 → should fallback to nearest_gene
  obj$data$gene_symbol[obj$data$variant_id == "var_TIER2"] <- NA_character_

  res <- av_score_evidence(obj, method = "simple")
  tbl <- res$stats$summary[["variant_id"]]
  row_t2 <- tbl[tbl$variant_id == "var_TIER2", ]

  expect_equal(row_t2$target_gene, "67890")  # Entrez ID fallback
})

# ===========================================================================
# Simple Mode: Confidence Modifier
# ===========================================================================

test_that("simple mode applies confidence_modifier to Tier 1", {
  obj <- .create_evidence_mock()
  res <- av_score_evidence(obj, method = "simple")
  tbl <- res$stats$summary[["variant_id"]]

  row_t1 <- tbl[tbl$variant_id == "var_TIER1", ]

  # confidence_modifier = n_sig_tracks / n_tracks = 4 / 8 = 0.5
  # Tier 1: alphavar_index = max_abs_score * confidence_modifier
  expect_equal(row_t1$alphavar_index, 0.99 * 0.5, tolerance = 1e-8)
})

test_that("simple mode stores confidence_modifier column", {
  obj <- .create_evidence_mock()
  res <- av_score_evidence(obj, method = "simple")
  tbl <- res$stats$summary[["variant_id"]]

  expect_true("confidence_modifier" %in% names(tbl))

  row_t1 <- tbl[tbl$variant_id == "var_TIER1", ]
  expect_equal(row_t1$confidence_modifier, 4 / 8, tolerance = 1e-8)

  row_t2 <- tbl[tbl$variant_id == "var_TIER2", ]
  expect_equal(row_t2$confidence_modifier, 2 / 4, tolerance = 1e-8)
})

test_that("simple mode does not produce weight_* columns", {
  obj <- .create_evidence_mock()
  res <- av_score_evidence(obj, method = "simple")
  tbl <- res$stats$summary[["variant_id"]]

  expect_false("weight_biosample" %in% names(tbl))
  expect_false("weight_modality" %in% names(tbl))
  expect_false("weight_region" %in% names(tbl))
})

test_that("simple mode handles n_tracks == 0 gracefully", {
  obj <- .create_evidence_mock()
  obj$stats$summary[["variant_id"]]$n_tracks[1] <- 0L
  obj$stats$summary[["variant_id"]]$n_sig_tracks[1] <- 0L

  res <- av_score_evidence(obj, method = "simple")
  tbl <- res$stats$summary[["variant_id"]]

  row_t1 <- tbl[tbl$variant_id == "var_TIER1", ]
  expect_equal(row_t1$confidence_modifier, 0)
  expect_equal(row_t1$alphavar_index, 0)
})

# ===========================================================================
# Expert Mode: Weight Lookups
# ===========================================================================

test_that("expert mode applies region_weight for Tier 1", {
  obj <- .create_evidence_mock()
  res <- av_score_evidence(obj, method = "expert")
  tbl <- res$stats$summary[["variant_id"]]

  row_t1 <- tbl[tbl$variant_id == "var_TIER1", ]

  # var_TIER1 region_type = "cds" → region_weight = 0.9
  # Tier 1: alphavar_index = max_abs_score * region_weight
  expect_equal(row_t1$alphavar_index, 0.99 * 0.9, tolerance = 1e-8)
})

test_that("expert mode stores NA_real_ for bypassed Tier 1 weights", {
  obj <- .create_evidence_mock()
  res <- av_score_evidence(obj, method = "expert")
  tbl <- res$stats$summary[["variant_id"]]

  row_t1 <- tbl[tbl$variant_id == "var_TIER1", ]

  expect_equal(row_t1$weight_region, 0.9, tolerance = 1e-8)
  expect_true(is.na(row_t1$weight_modality))
  expect_true(is.na(row_t1$weight_biosample))
})

test_that("expert mode applies all weights for Tier 2", {
  obj <- .create_evidence_mock()
  half_life <- 50000
  res <- av_score_evidence(obj, method = "expert", decay_half_life = half_life)
  tbl <- res$stats$summary[["variant_id"]]

  row_t2 <- tbl[tbl$variant_id == "var_TIER2", ]

  # var_TIER2:
  # region_type = "intergenic" → region_weight = 0.4
  # lead_category = "CHIP_HISTONE" → modality_weight = 0.8
  # top_tissue = "Kidney" → biosample_type of "Kidney" in data = "cell_line"
  #   → biosample_weight = 0.6
  # distance_decay = exp(-log(2) * 120000 / 50000)
  expected_decay <- exp(-log(2) * (120000 / half_life))
  expected_index <- 0.90 * 0.6 * 0.8 * 0.4 * expected_decay

  expect_equal(row_t2$alphavar_index, expected_index, tolerance = 1e-8)
  expect_equal(row_t2$weight_region, 0.4, tolerance = 1e-8)
  expect_equal(row_t2$weight_modality, 0.8, tolerance = 1e-8)
  expect_equal(row_t2$weight_biosample, 0.6, tolerance = 1e-8)
})

test_that("expert mode correctly extracts biosample_type from top_tissue", {
  obj <- .create_evidence_mock()
  res <- av_score_evidence(obj, method = "expert")
  tbl <- res$stats$summary[["variant_id"]]

  # var_TIER2: top_tissue = "Kidney", biosample_type of Kidney rows = "cell_line"
  row_t2 <- tbl[tbl$variant_id == "var_TIER2", ]
  expect_equal(row_t2$weight_biosample, 0.6, tolerance = 1e-8)
})

test_that("expert mode falls back to default when biosample_type is NA", {
  obj <- .create_evidence_mock()
  # Set top_tissue to something not in the data
  obj$stats$summary[["variant_id"]]$top_tissue[2] <- "UnknownTissue"

  res <- av_score_evidence(obj, method = "expert")
  tbl <- res$stats$summary[["variant_id"]]

  row_t2 <- tbl[tbl$variant_id == "var_TIER2", ]
  # Should fall back to biosample_weights$default = 0.5
  expect_equal(row_t2$weight_biosample, 0.5, tolerance = 1e-8)
})

test_that("expert mode falls back to default for unknown region_type", {
  obj <- .create_evidence_mock()
  obj$data$region_type[obj$data$variant_id == "var_TIER2"] <- "unknown_region"

  res <- av_score_evidence(obj, method = "expert")
  tbl <- res$stats$summary[["variant_id"]]

  row_t2 <- tbl[tbl$variant_id == "var_TIER2", ]
  # region_weights$default = 0.5
  expect_equal(row_t2$weight_region, 0.5, tolerance = 1e-8)
})

test_that("expert mode falls back to default for unknown lead_category", {
  obj <- .create_evidence_mock()
  obj$stats$summary[["variant_id"]]$lead_category[2] <- "UNKNOWN_MODALITY"

  res <- av_score_evidence(obj, method = "expert")
  tbl <- res$stats$summary[["variant_id"]]

  row_t2 <- tbl[tbl$variant_id == "var_TIER2", ]
  # modality_weights$default = 0.7
  expect_equal(row_t2$weight_modality, 0.7, tolerance = 1e-8)
})

test_that("expert mode does not produce confidence_modifier column", {
  obj <- .create_evidence_mock()
  res <- av_score_evidence(obj, method = "expert")
  tbl <- res$stats$summary[["variant_id"]]

  expect_false("confidence_modifier" %in% names(tbl))
})

test_that("expert mode custom weights override defaults", {
  obj <- .create_evidence_mock()
  custom_rw <- list("cds" = 0.5, "default" = 0.1)
  res <- av_score_evidence(obj, method = "expert", region_weights = custom_rw)
  tbl <- res$stats$summary[["variant_id"]]

  row_t1 <- tbl[tbl$variant_id == "var_TIER1", ]
  # Tier 1: alphavar_index = max_abs_score * region_weight = 0.99 * 0.5
  expect_equal(row_t1$alphavar_index, 0.99 * 0.5, tolerance = 1e-8)
  expect_equal(row_t1$weight_region, 0.5, tolerance = 1e-8)

  # var_TIER2 region_type = "intergenic" → not in custom → default = 0.1
  row_t2 <- tbl[tbl$variant_id == "var_TIER2", ]
  expect_equal(row_t2$weight_region, 0.1, tolerance = 1e-8)
})

# ===========================================================================
# Decay Mathematics
# ===========================================================================

test_that("decay formula at distance=0 gives index = max_abs_score * modifier", {
  obj <- .create_evidence_mock()
  obj$data$dist_to_tss[obj$data$variant_id == "var_TIER2"] <- 0

  res <- av_score_evidence(obj, method = "simple")
  tbl <- res$stats$summary[["variant_id"]]
  row_t2 <- tbl[tbl$variant_id == "var_TIER2", ]

  # confidence_modifier = 2/4 = 0.5, decay at 0 = 1.0
  expect_equal(row_t2$alphavar_index, 0.90 * 0.5, tolerance = 1e-8)
})

test_that("decay at half_life distance gives 50% reduction", {
  obj <- .create_evidence_mock()
  obj$data$dist_to_tss[obj$data$variant_id == "var_TIER2"] <- 50000

  res <- av_score_evidence(obj, method = "simple", decay_half_life = 50000)
  tbl <- res$stats$summary[["variant_id"]]
  row_t2 <- tbl[tbl$variant_id == "var_TIER2", ]

  # confidence_modifier = 0.5, decay = 0.5
  expect_equal(row_t2$alphavar_index, 0.90 * 0.5 * 0.5, tolerance = 1e-8)
})

test_that("custom decay_half_life is respected", {
  obj <- .create_evidence_mock()

  res_short <- av_score_evidence(obj, method = "simple", decay_half_life = 1000)
  tbl_short <- res_short$stats$summary[["variant_id"]]
  idx_short <- tbl_short$alphavar_index[tbl_short$variant_id == "var_TIER2"]

  res_long <- av_score_evidence(obj, method = "simple", decay_half_life = 1e8)
  tbl_long <- res_long$stats$summary[["variant_id"]]
  idx_long <- tbl_long$alphavar_index[tbl_long$variant_id == "var_TIER2"]

  expect_true(idx_long > idx_short)
})

# ===========================================================================
# Gene Types Filter
# ===========================================================================

test_that("gene_types parameter filters non-qualifying gene types", {
  obj <- .create_evidence_mock_gene_types()
  res <- av_score_evidence(obj, method = "simple")
  tbl <- res$stats$summary[["variant_id"]]

  row <- tbl[tbl$variant_id == "var_MIXED", ]
  expect_true(row$target_gene %in% c("LncGene", "ProtGene"))
  expect_equal(row$evidence_tier, "Tier 1 (Direct)")
})

test_that("restricting gene_types to protein_coding excludes lncRNA", {
  obj <- .create_evidence_mock_gene_types()
  res <- av_score_evidence(obj, method = "simple", gene_types = "protein_coding")
  tbl <- res$stats$summary[["variant_id"]]

  row <- tbl[tbl$variant_id == "var_MIXED", ]
  expect_equal(row$target_gene, "ProtGene")
})

# ===========================================================================
# Merge & Sorting
# ===========================================================================

test_that("new columns are merged into existing summary", {
  obj <- .create_evidence_mock()
  res <- av_score_evidence(obj, method = "simple")
  tbl <- res$stats$summary[["variant_id"]]

  # Original columns preserved
  expect_true(all(c("max_abs_score", "n_tracks", "pleiotropy_index") %in% names(tbl)))
  # New columns added
  expect_true(all(c("target_gene", "n_target_genes", "evidence_tier",
                     "distance_to_tss", "alphavar_index",
                     "confidence_modifier") %in% names(tbl)))
})

test_that("merge does not duplicate rows", {
  obj <- .create_evidence_mock()
  n_before <- nrow(obj$stats$summary[["variant_id"]])
  res <- av_score_evidence(obj, method = "simple")
  n_after <- nrow(res$stats$summary[["variant_id"]])

  expect_equal(n_before, n_after)
})

test_that("result is sorted descending by alphavar_index", {
  obj <- .create_evidence_mock()
  res <- av_score_evidence(obj, method = "simple")
  tbl <- res$stats$summary[["variant_id"]]

  expect_true(tbl$alphavar_index[1] >= tbl$alphavar_index[2])
})

test_that("av_score_evidence returns an AlphaVarSet", {
  obj <- .create_evidence_mock()
  res <- av_score_evidence(obj, method = "simple")
  expect_s3_class(res, "AlphaVarSet")
})

# ===========================================================================
# Active Score (get_sc) Integration
# ===========================================================================

test_that("av_score_evidence respects active raw_score mode", {
  obj <- .create_evidence_mock()
  # Add raw_score with different values
  obj$data$raw_score <- c(
    # var_TIER1: GeneA has high raw scores
    -5.0, -4.8, -4.5,  # GeneA
    -2.0, -1.5, -1.0,  # GeneB
    -6.0, -5.5,         # ATAC (no gene)
    # var_TIER2
    3.0, 2.8, 2.5, 2.0
  )
  obj$meta$active_score <- "raw_score"

  res <- av_score_evidence(obj, method = "simple")
  tbl <- res$stats$summary[["variant_id"]]

  row_t1 <- tbl[tbl$variant_id == "var_TIER1", ]

  # raw_score threshold: abs(-5.0) >= 0.95 ✓, abs(-4.8) ✓, abs(-4.5) ✓
  # GeneA raw: mean(abs(-5.0, -4.8, -4.5)) = 4.77
  # GeneB raw: mean(abs(-2.0, -1.5, -1.0)) = 1.50 → all pass threshold
  # Both genes qualify → GeneA wins by score
  expect_equal(row_t1$target_gene, "GeneA")
  expect_equal(row_t1$evidence_tier, "Tier 1 (Direct)")
})

# ===========================================================================
# Edge Cases
# ===========================================================================

test_that("variant with gene_column but all below threshold falls to Tier 2", {
  obj <- .create_evidence_mock()
  # Lower all gene-track scores for var_TIER1 below threshold
  has_gene <- !is.na(obj$data$gene) & obj$data$variant_id == "var_TIER1"
  obj$data$score[has_gene] <- 0.50  # below 0.95 threshold

  res <- av_score_evidence(obj, method = "simple")
  tbl <- res$stats$summary[["variant_id"]]
  row <- tbl[tbl$variant_id == "var_TIER1", ]

  # Should fall to Tier 2 since no gene tracks pass threshold
  expect_equal(row$evidence_tier, "Tier 2 (Distal)")
  expect_equal(row$target_gene, "NearGene1")
  expect_equal(row$n_target_genes, 0L)
})

test_that("variant with NA dist_to_tss gets NA alphavar_index for Tier 2", {
  obj <- .create_evidence_mock()
  # Set dist_to_tss to NA for var_TIER2
  obj$data$dist_to_tss[obj$data$variant_id == "var_TIER2"] <- NA_real_

  res <- av_score_evidence(obj, method = "simple")
  tbl <- res$stats$summary[["variant_id"]]
  row_t2 <- tbl[tbl$variant_id == "var_TIER2", ]

  expect_true(is.na(row_t2$alphavar_index))
})

test_that("expert mode with missing region_type column falls back to default", {
  obj <- .create_evidence_mock()
  obj$data$region_type <- NULL

  res <- av_score_evidence(obj, method = "expert")
  tbl <- res$stats$summary[["variant_id"]]

  # Should use region_weights$default = 0.5 for all variants
  row_t1 <- tbl[tbl$variant_id == "var_TIER1", ]
  expect_equal(row_t1$weight_region, 0.5, tolerance = 1e-8)
})

test_that("expert mode with missing biosample_type column falls back to default", {
  obj <- .create_evidence_mock()
  obj$data$biosample_type <- NULL

  res <- av_score_evidence(obj, method = "expert")
  tbl <- res$stats$summary[["variant_id"]]

  row_t2 <- tbl[tbl$variant_id == "var_TIER2", ]
  # biosample_weights$default = 0.5
  expect_equal(row_t2$weight_biosample, 0.5, tolerance = 1e-8)
})

test_that("method defaults to simple when not specified", {
  obj <- .create_evidence_mock()
  res <- av_score_evidence(obj)
  tbl <- res$stats$summary[["variant_id"]]

  # Simple mode → confidence_modifier present, no weight_* columns
  expect_true("confidence_modifier" %in% names(tbl))
  expect_false("weight_region" %in% names(tbl))
})

# ===========================================================================
# Expert Mode: Biosample Type Extraction (factor safety)
# ===========================================================================

test_that("expert mode extracts biosample_type from factor column correctly", {
  obj <- .create_evidence_mock()
  # biosample_type is already a factor in mock (via import compression)
  expect_true(is.factor(obj$data$biosample_type))

  res <- av_score_evidence(obj, method = "expert")
  tbl <- res$stats$summary[["variant_id"]]

  # var_TIER2: top_tissue = "Kidney", biosample_type of Kidney = "cell_line"
  row_t2 <- tbl[tbl$variant_id == "var_TIER2", ]
  expect_equal(row_t2$weight_biosample, 0.6, tolerance = 1e-8)
})
