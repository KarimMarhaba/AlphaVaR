# Tests for av_score_evidence()
# TASK: Causal Evidence Scoring & Target Gene Mapping (Sprint B)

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
      # var_TIER1: all tracks have same annotation (variant-level)
      rep(15000, 8),
      # var_TIER2: 120kb from nearest gene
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
    pleiotropy_index = c(0.02, 0.05),
    top_tissue = c("Brain", "Liver")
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
          max_abs_score = 0.95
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
    coords = rep("chr5:500-500", 6)
  )

  obj <- structure(
    list(
      data = mock_data,
      stats = list(summary = list(
        variant_id = tibble::tibble(
          variant_id = "var_MIXED",
          max_abs_score = 0.99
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
  res <- av_score_evidence(obj)
  tbl <- res$stats$summary[["variant_id"]]

  row_t1 <- tbl[tbl$variant_id == "var_TIER1", ]

  # GeneA mean abs: mean(0.98, 0.96, 0.94) = 0.96
  # GeneB mean abs: mean(0.80, 0.75, 0.70) = 0.75
  # GeneA should win
  expect_equal(row_t1$target_gene, "GeneA")
  expect_equal(row_t1$evidence_tier, "Tier 1 (Direct)")
})

test_that("Tier 1 n_target_genes reflects number of qualifying genes", {
  obj <- .create_evidence_mock()
  res <- av_score_evidence(obj)
  tbl <- res$stats$summary[["variant_id"]]

  row_t1 <- tbl[tbl$variant_id == "var_TIER1", ]
  # GeneA and GeneB: but only GeneA passes threshold (0.95)
  # GeneA tracks: 0.98, 0.96, 0.94 → all >= 0.95? 0.94 < 0.95!
  # Wait — threshold is on abs(score), and q_threshold default is 0.95

  # GeneA: 0.98 >= 0.95 ✓, 0.96 >= 0.95 ✓, 0.94 < 0.95 ✗
  # GeneB: 0.80, 0.75, 0.70 → all < 0.95
  # So tracks passing: GeneA has 2 tracks (0.98, 0.96)
  # GeneB has 0 tracks passing
  # n_target_genes should be 1 (only GeneA)
  expect_equal(row_t1$n_target_genes, 1L)
})

test_that("Tier 1 applies decay_factor = 1.0 (no distance penalty)", {
  obj <- .create_evidence_mock()
  res <- av_score_evidence(obj)
  tbl <- res$stats$summary[["variant_id"]]

  row_t1 <- tbl[tbl$variant_id == "var_TIER1", ]

  # alphavar_index = max_abs_score * 1.0
  expect_equal(row_t1$alphavar_index, 0.99)
})

test_that("Tier 1 distance_to_tss is extracted from real data (not hardcoded)", {
  obj <- .create_evidence_mock()
  res <- av_score_evidence(obj)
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
  res <- av_score_evidence(obj)
  tbl <- res$stats$summary[["variant_id"]]

  row_t2 <- tbl[tbl$variant_id == "var_TIER2", ]

  # Should be the gene_symbol from annotation
  expect_equal(row_t2$target_gene, "NearGene2")
  expect_equal(row_t2$evidence_tier, "Tier 2 (Distal)")
  expect_equal(row_t2$n_target_genes, 0L)
})

test_that("Tier 2 applies exponential distance decay correctly", {
  obj <- .create_evidence_mock()
  half_life <- 50000
  res <- av_score_evidence(obj, decay_half_life = half_life)
  tbl <- res$stats$summary[["variant_id"]]

  row_t2 <- tbl[tbl$variant_id == "var_TIER2", ]

  # distance = 120000, max_abs_score = 0.90
  expected_decay <- exp(-log(2) * (120000 / half_life))
  expected_index <- 0.90 * expected_decay

  expect_equal(row_t2$alphavar_index, expected_index, tolerance = 1e-8)
  expect_equal(row_t2$distance_to_tss, 120000)
})

test_that("Tier 2 prefers gene_symbol over nearest_gene", {
  obj <- .create_evidence_mock()
  # Clear gene_symbol for var_TIER2 → should fallback to nearest_gene
  obj$data$gene_symbol[obj$data$variant_id == "var_TIER2"] <- NA_character_

  res <- av_score_evidence(obj)
  tbl <- res$stats$summary[["variant_id"]]
  row_t2 <- tbl[tbl$variant_id == "var_TIER2", ]

  expect_equal(row_t2$target_gene, "67890")  # Entrez ID fallback
})

# ===========================================================================
# Decay Mathematics
# ===========================================================================

test_that("decay formula at distance=0 gives index = max_abs_score", {
  obj <- .create_evidence_mock()
  # Set dist_to_tss=0 for Tier 2 to test formula edge case
  obj$data$dist_to_tss[obj$data$variant_id == "var_TIER2"] <- 0

  res <- av_score_evidence(obj)
  tbl <- res$stats$summary[["variant_id"]]
  row_t2 <- tbl[tbl$variant_id == "var_TIER2", ]

  # exp(-log(2) * 0 / any_half_life) = exp(0) = 1
  expect_equal(row_t2$alphavar_index, 0.90)
})

test_that("decay at half_life distance gives 50% of max_abs_score", {
  obj <- .create_evidence_mock()
  obj$data$dist_to_tss[obj$data$variant_id == "var_TIER2"] <- 50000

  res <- av_score_evidence(obj, decay_half_life = 50000)
  tbl <- res$stats$summary[["variant_id"]]
  row_t2 <- tbl[tbl$variant_id == "var_TIER2", ]

  expect_equal(row_t2$alphavar_index, 0.90 * 0.5, tolerance = 1e-8)
})

test_that("custom decay_half_life is respected", {
  obj <- .create_evidence_mock()
  # Use very small half-life → heavy penalty
  res_short <- av_score_evidence(obj, decay_half_life = 1000)
  tbl_short <- res_short$stats$summary[["variant_id"]]
  idx_short <- tbl_short$alphavar_index[tbl_short$variant_id == "var_TIER2"]

  # Use very large half-life → almost no penalty

  res_long <- av_score_evidence(obj, decay_half_life = 1e8)
  tbl_long <- res_long$stats$summary[["variant_id"]]
  idx_long <- tbl_long$alphavar_index[tbl_long$variant_id == "var_TIER2"]

  expect_true(idx_long > idx_short)
})

# ===========================================================================
# Gene Types Filter
# ===========================================================================

test_that("gene_types parameter filters non-qualifying gene types", {
  obj <- .create_evidence_mock_gene_types()
  # Default gene_types = c("protein_coding", "lncRNA")
  # PseudoGene (processed_pseudogene) should be excluded
  res <- av_score_evidence(obj)
  tbl <- res$stats$summary[["variant_id"]]

  row <- tbl[tbl$variant_id == "var_MIXED", ]
  # ProtGene mean abs of qualifying tracks: only those >= 0.95
  # ProtGene: 0.98, 0.97, 0.96 → all >= 0.95 → mean = 0.97
  # LncGene: 0.99, 0.95 → both >= 0.95 → mean = 0.97
  # PseudoGene: 0.50 → excluded by gene_types + below threshold
  # Tie between ProtGene and LncGene at 0.97
  # With tie, expect consistent behavior (first by gene alphabetically or by slice_max)
  expect_true(row$target_gene %in% c("LncGene", "ProtGene"))
  expect_equal(row$evidence_tier, "Tier 1 (Direct)")
})

test_that("restricting gene_types to protein_coding excludes lncRNA", {
  obj <- .create_evidence_mock_gene_types()
  res <- av_score_evidence(obj, gene_types = "protein_coding")
  tbl <- res$stats$summary[["variant_id"]]

  row <- tbl[tbl$variant_id == "var_MIXED", ]
  # LncGene excluded → only ProtGene qualifies
  expect_equal(row$target_gene, "ProtGene")
})

# ===========================================================================
# Merge & Sorting
# ===========================================================================

test_that("new columns are merged into existing summary", {
  obj <- .create_evidence_mock()
  res <- av_score_evidence(obj)
  tbl <- res$stats$summary[["variant_id"]]

  # Original columns preserved
  expect_true(all(c("max_abs_score", "n_tracks", "pleiotropy_index") %in% names(tbl)))
  # New columns added
  expect_true(all(c("target_gene", "n_target_genes", "evidence_tier",
                     "distance_to_tss", "alphavar_index") %in% names(tbl)))
})

test_that("merge does not duplicate rows", {
  obj <- .create_evidence_mock()
  n_before <- nrow(obj$stats$summary[["variant_id"]])
  res <- av_score_evidence(obj)
  n_after <- nrow(res$stats$summary[["variant_id"]])

  expect_equal(n_before, n_after)
})

test_that("result is sorted descending by alphavar_index", {
  obj <- .create_evidence_mock()
  res <- av_score_evidence(obj)
  tbl <- res$stats$summary[["variant_id"]]

  # Tier 1 (var_TIER1) index = 0.99 (no decay)
  # Tier 2 (var_TIER2) index = 0.90 * decay < 0.99
  # So var_TIER1 should be first
  expect_equal(tbl$variant_id[1], "var_TIER1")
  expect_true(tbl$alphavar_index[1] >= tbl$alphavar_index[2])
})

test_that("av_score_evidence returns an AlphaVarSet", {
  obj <- .create_evidence_mock()
  res <- av_score_evidence(obj)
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

  res <- av_score_evidence(obj)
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

  res <- av_score_evidence(obj)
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

  res <- av_score_evidence(obj)
  tbl <- res$stats$summary[["variant_id"]]
  row_t2 <- tbl[tbl$variant_id == "var_TIER2", ]

  expect_true(is.na(row_t2$alphavar_index))
})
