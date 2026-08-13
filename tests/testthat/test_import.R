# The parser is exercised on genuine AlphaGenome rows, written back out to disk.
# Every value av_import_csv() sees here (variant_id "chr2:60490908:T>C",
# output_type "ATAC"/"DNASE"/"RNA_SEQ", ENCODE biosample names, the full
# CenterMaskScorer strings) is one the real tool emits. The earlier fixtures fed
# it output_type "Brain" and output_type "H3K27ac", neither of which can reach
# the importer in production, so they proved nothing about it.
#
# `cols` selects which canonical columns survive into the file. That is how the
# missing-column error paths are reached without inventing a schema.
.av_import_test_csv <- function(cols, modalities = "ATAC", n_each = 1L) {
  d <- av_test_data()
  rows <- unlist(lapply(modalities, function(m) {
    utils::head(which(as.character(d$output_type) == m), n_each)
  }))
  f <- tempfile(fileext = ".csv")
  utils::write.csv(dplyr::select(d[rows, ], dplyr::all_of(cols)), f, row.names = FALSE)
  f
}


test_that("Import creates a valid AlphaVarSet object", {
  dummy_file <- .av_import_test_csv(
    c("variant_id", "quantile_score", "output_type", "gene_name", "scored_interval"),
    modalities = c("ATAC", "RNA_SEQ")
  )

  obj <- av_import_csv(dummy_file, verbose = FALSE)

  expect_s3_class(obj, "AlphaVarSet")
  expect_true(is.numeric(obj$data$quantile_score))
  expect_true(is.numeric(obj$data$quantile_score))
  expect_equal(nrow(obj$data), 2)
  expect_equal(as.character(obj$data$output_type[1]), "ATAC")
  expect_equal(as.character(obj$data$output_type[1]), "ATAC")

  unlink(dummy_file)
})

test_that("Import fails gracefully when quantile_score columns are missing", {
  dummy_file <- .av_import_test_csv(c("variant_id", "output_type"))

  expect_error(
    av_import_csv(dummy_file, verbose = FALSE),
    "quantile_score.*raw_score"
  )

  unlink(dummy_file)
})

test_that("Import fails when variant_id is missing", {
  dummy_file <- .av_import_test_csv(c("quantile_score", "output_type"))

  expect_error(
    av_import_csv(dummy_file, verbose = FALSE),
    "variant_id"
  )

  unlink(dummy_file)
})

test_that("Import succeeds with only required columns", {
  dummy_file <- .av_import_test_csv(
    c("variant_id", "quantile_score"),
    modalities = c("ATAC", "DNASE")
  )

  obj <- av_import_csv(dummy_file, verbose = FALSE)
  expect_s3_class(obj, "AlphaVarSet")
  expect_equal(nrow(obj$data), 2)
  expect_true(is.numeric(obj$data$quantile_score))

  expect_false("output_type" %in% names(obj$data))
  expect_false("output_type" %in% names(obj$data))

  unlink(dummy_file)
})

test_that("Import preserves AlphaGenome column names verbatim", {
  # RNA_SEQ rather than ATAC because gene_name is populated only for the
  # gene-linked modalities, so the column arrives as real text, not all-NA.
  dummy_file <- .av_import_test_csv(
    c("variant_id", "quantile_score", "raw_score", "output_type",
      "gene_name", "scored_interval"),
    modalities = "RNA_SEQ"
  )

  obj <- av_import_csv(dummy_file, verbose = FALSE)

  for (canonical in c("quantile_score", "raw_score", "output_type",
                      "gene_name", "scored_interval")) {
    expect_true(canonical %in% names(obj$data), label = canonical)
  }

  unlink(dummy_file)
})

test_that("Import defaults meta$active_score to 'quantile_score'", {
  dummy_file <- .av_import_test_csv(c("variant_id", "quantile_score", "raw_score"))

  obj <- av_import_csv(dummy_file, verbose = FALSE)
  expect_equal(obj$meta$active_score, "quantile_score")

  unlink(dummy_file)
})

test_that("Import falls back to 'raw_score' when quantile_score absent", {
  dummy_file <- .av_import_test_csv(c("variant_id", "raw_score"))

  obj <- av_import_csv(dummy_file, verbose = FALSE)
  expect_equal(obj$meta$active_score, "raw_score")

  unlink(dummy_file)
})

test_that("Import with verbose = FALSE produces no inform messages", {
  dummy_file <- .av_import_test_csv(c("variant_id", "quantile_score"))

  expect_no_message(av_import_csv(dummy_file, verbose = FALSE))

  unlink(dummy_file)
})

test_that("Import does not write col_map_used to meta", {
  dummy_file <- .av_import_test_csv(c("variant_id", "quantile_score"))

  obj <- av_import_csv(dummy_file, verbose = FALSE)
  expect_null(obj$meta$col_map_used)

  unlink(dummy_file)
})

test_that("Import converts target metadata columns to factor", {
  dummy_file <- .av_import_test_csv(
    c("variant_id", "quantile_score", "output_type", "track_name",
      "biosample_name", "biosample_type", "data_source", "variant_scorer"),
    modalities = c("ATAC", "DNASE"),
    n_each = 3L
  )

  obj <- av_import_csv(dummy_file, verbose = FALSE)

  expect_true(is.factor(obj$data$output_type))
  expect_true(is.factor(obj$data$track_name))
  expect_true(is.factor(obj$data$biosample_name))
  expect_true(is.factor(obj$data$biosample_type))
  expect_true(is.factor(obj$data$data_source))
  expect_true(is.factor(obj$data$variant_scorer))
  expect_true(is.factor(obj$data$output_type))

  expect_true(is.numeric(obj$data$quantile_score))
  expect_setequal(levels(obj$data$output_type), c("ATAC", "DNASE"))

  unlink(dummy_file)
})

test_that("Factor columns work correctly with dplyr filter operations", {
  dummy_file <- .av_import_test_csv(
    c("variant_id", "quantile_score", "output_type"),
    modalities = c("ATAC", "DNASE"),
    n_each = 2L
  )

  obj <- av_import_csv(dummy_file, verbose = FALSE)
  expect_true(is.factor(obj$data$output_type))

  filtered <- obj$data |> dplyr::filter(output_type == "ATAC")
  expect_equal(nrow(filtered), 2)

  unlink(dummy_file)
})

test_that("Factor casting reduces memory footprint for redundant metadata", {
  skip_if_not_installed("lobstr")

  # Measured on the shipped file itself rather than a synthetic redundancy
  # pattern: the claim under test is that importing a real AlphaGenome table
  # costs less RAM than reading it with readr alone. The two objects differ only
  # in the factor cast, since av_import_csv() keeps every column.
  obj_factor <- av_test_obj()
  raw_data <- readr::read_delim(av_test_path(), delim = ",", show_col_types = FALSE)

  size_factor <- lobstr::obj_size(obj_factor$data)
  size_char <- lobstr::obj_size(raw_data)

  expect_true(size_factor <= size_char,
              label = paste0("Factor (", size_factor, ") should be <= Character (", size_char, ")"))
})
