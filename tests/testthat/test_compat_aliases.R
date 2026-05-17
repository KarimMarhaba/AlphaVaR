# Tests for PHASE-1 compat shim (.av_add_compat_aliases).
# These tests will be deleted in Phase 2 alongside the helper itself.

test_that(".av_add_compat_aliases populates legacy aliases from canonical columns", {
  df <- data.frame(
    variant_id = "v1",
    quantile_score = 0.5,
    gene_name = "G1",
    output_type = "ATAC",
    scored_interval = "chr1:1-2",
    stringsAsFactors = FALSE
  )
  out <- .av_add_compat_aliases(df)
  expect_true(all(c("score", "gene", "modality", "coords") %in% names(out)))
  expect_equal(out$score, out$quantile_score)
  expect_equal(out$gene, out$gene_name)
  expect_equal(out$modality, out$output_type)
  expect_equal(out$coords, out$scored_interval)
})

test_that(".av_add_compat_aliases populates quantile_score from legacy 'score'", {
  df <- data.frame(
    variant_id = "v1",
    score = 0.5,
    gene = "G1",
    modality = "ATAC",
    coords = "chr1:1-2",
    stringsAsFactors = FALSE
  )
  out <- .av_add_compat_aliases(df)
  expect_true("quantile_score" %in% names(out))
  expect_equal(out$quantile_score, out$score)
  # Other canonical names are intentionally NOT created from legacy fixtures
  # (NSE collisions with function args like gene_name).
  expect_false("gene_name" %in% names(out))
  expect_false("output_type" %in% names(out))
  expect_false("scored_interval" %in% names(out))
})

test_that(".av_add_compat_aliases is idempotent when both names present", {
  df <- data.frame(
    variant_id = "v1",
    quantile_score = 0.5,
    score = 0.9,
    stringsAsFactors = FALSE
  )
  out <- .av_add_compat_aliases(df)
  expect_equal(out$score, 0.9)
  expect_equal(out$quantile_score, 0.5)
})

test_that("AlphaVarSet() constructor applies the shim transparently", {
  legacy_fixture <- tibble::tibble(
    variant_id = c("v1", "v2"),
    score = c(0.1, 0.9),
    modality = c("ATAC", "DNASE"),
    gene = c("G1", "G2")
  )
  obj <- AlphaVarSet(legacy_fixture, meta = list(filename = "fixture.csv"))
  expect_true("quantile_score" %in% names(obj$data))
  expect_true("score" %in% names(obj$data))
  expect_equal(obj$meta$active_score, "quantile_score")
})

test_that("av_import_csv adds compat aliases on real CSV import", {
  dummy_file <- tempfile(fileext = ".csv")
  write.csv(data.frame(
    variant_id = "v1",
    quantile_score = 0.5,
    raw_score = 1.2,
    output_type = "ATAC",
    gene_name = "G1",
    scored_interval = "chr1:1-2"
  ), dummy_file, row.names = FALSE)

  obj <- av_import_csv(dummy_file, verbose = FALSE)
  expect_true(all(c("score", "modality", "gene", "coords") %in% names(obj$data)))
  expect_equal(obj$data$score, obj$data$quantile_score)

  unlink(dummy_file)
})

test_that("validate_AlphaVarSet rejects legacy 'score'-only objects bypassing the constructor", {
  legacy_only <- structure(
    list(
      data = tibble::tibble(variant_id = "v1", score = 0.5),
      meta = list(active_score = "score"),
      stats = list()
    ),
    class = "AlphaVarSet"
  )
  expect_error(validate_AlphaVarSet(legacy_only), "quantile_score.*raw_score")
})
