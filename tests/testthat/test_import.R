test_that("Import creates a valid AlphaVarSet object", {
  dummy_file <- tempfile(fileext = ".csv")
  write.csv(data.frame(
    variant_id = c("var1", "var2"),
    quantile_score = c(0.5, 0.9),
    output_type = c("ATAC", "DNASE"),
    gene_name = c("GENE1", "GENE2"),
    scored_interval = c("chr1:100-200", "chr1:300-400")
  ), dummy_file, row.names = FALSE)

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
  dummy_file <- tempfile(fileext = ".csv")
  write.csv(data.frame(
    variant_id = c("var1"),
    output_type = c("Brain")
  ), dummy_file, row.names = FALSE)

  expect_error(
    av_import_csv(dummy_file, verbose = FALSE),
    "quantile_score.*raw_score"
  )

  unlink(dummy_file)
})

test_that("Import fails when variant_id is missing", {
  dummy_file <- tempfile(fileext = ".csv")
  write.csv(data.frame(
    quantile_score = 0.5,
    output_type = "ATAC"
  ), dummy_file, row.names = FALSE)

  expect_error(
    av_import_csv(dummy_file, verbose = FALSE),
    "variant_id"
  )

  unlink(dummy_file)
})

test_that("Import succeeds with only required columns", {
  dummy_file <- tempfile(fileext = ".csv")
  write.csv(data.frame(
    variant_id = c("var1", "var2"),
    quantile_score = c(0.5, 0.8)
  ), dummy_file, row.names = FALSE)

  obj <- av_import_csv(dummy_file, verbose = FALSE)
  expect_s3_class(obj, "AlphaVarSet")
  expect_equal(nrow(obj$data), 2)
  expect_true(is.numeric(obj$data$quantile_score))

  expect_false("output_type" %in% names(obj$data))
  expect_false("output_type" %in% names(obj$data))

  unlink(dummy_file)
})

test_that("Import preserves AlphaGenome column names verbatim", {
  dummy_file <- tempfile(fileext = ".csv")
  write.csv(data.frame(
    variant_id = "var1",
    quantile_score = 0.5,
    raw_score = 1.2,
    output_type = "ATAC",
    gene_name = "G1",
    scored_interval = "chr1:1-2"
  ), dummy_file, row.names = FALSE)

  obj <- av_import_csv(dummy_file, verbose = FALSE)

  for (canonical in c("quantile_score", "raw_score", "output_type",
                      "gene_name", "scored_interval")) {
    expect_true(canonical %in% names(obj$data), label = canonical)
  }

  unlink(dummy_file)
})

test_that("Import defaults meta$active_score to 'quantile_score'", {
  dummy_file <- tempfile(fileext = ".csv")
  write.csv(data.frame(
    variant_id = "var1",
    quantile_score = 0.5,
    raw_score = 1.2
  ), dummy_file, row.names = FALSE)

  obj <- av_import_csv(dummy_file, verbose = FALSE)
  expect_equal(obj$meta$active_score, "quantile_score")

  unlink(dummy_file)
})

test_that("Import falls back to 'raw_score' when quantile_score absent", {
  dummy_file <- tempfile(fileext = ".csv")
  write.csv(data.frame(
    variant_id = "var1",
    raw_score = 1.2
  ), dummy_file, row.names = FALSE)

  obj <- av_import_csv(dummy_file, verbose = FALSE)
  expect_equal(obj$meta$active_score, "raw_score")

  unlink(dummy_file)
})

test_that("Import with verbose = FALSE produces no inform messages", {
  dummy_file <- tempfile(fileext = ".csv")
  write.csv(data.frame(
    variant_id = "var1",
    quantile_score = 0.5
  ), dummy_file, row.names = FALSE)

  expect_no_message(av_import_csv(dummy_file, verbose = FALSE))

  unlink(dummy_file)
})

test_that("Import does not write col_map_used to meta", {
  dummy_file <- tempfile(fileext = ".csv")
  write.csv(data.frame(
    variant_id = "var1",
    quantile_score = 0.5
  ), dummy_file, row.names = FALSE)

  obj <- av_import_csv(dummy_file, verbose = FALSE)
  expect_null(obj$meta$col_map_used)

  unlink(dummy_file)
})

test_that("Import converts target metadata columns to factor", {
  dummy_file <- tempfile(fileext = ".csv")
  write.csv(data.frame(
    variant_id = paste0("var", 1:6),
    quantile_score = seq(0.1, 0.6, by = 0.1),
    output_type = rep(c("ATAC", "DNASE"), 3),
    track_name = rep(c("track_A", "track_B"), 3),
    biosample_name = rep("K562", 6),
    biosample_type = rep("cell_line", 6),
    data_source = rep("ENCODE", 6),
    variant_scorer = rep("AlphaGenome", 6)
  ), dummy_file, row.names = FALSE)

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
  dummy_file <- tempfile(fileext = ".csv")
  write.csv(data.frame(
    variant_id = paste0("var", 1:4),
    quantile_score = c(0.1, 0.5, 0.8, 0.9),
    output_type = c("ATAC", "DNASE", "ATAC", "DNASE")
  ), dummy_file, row.names = FALSE)

  obj <- av_import_csv(dummy_file, verbose = FALSE)
  expect_true(is.factor(obj$data$output_type))

  filtered <- obj$data |> dplyr::filter(output_type == "ATAC")
  expect_equal(nrow(filtered), 2)

  unlink(dummy_file)
})

test_that("Factor casting reduces memory footprint for redundant metadata", {
  skip_if_not_installed("lobstr")

  n <- 1000
  dummy_file_char <- tempfile(fileext = ".csv")
  write.csv(data.frame(
    variant_id = paste0("var", seq_len(n)),
    quantile_score = runif(n),
    output_type = sample(c("ATAC", "DNASE", "H3K27ac"), n, replace = TRUE),
    biosample_name = sample(c("K562", "GM12878", "HepG2"), n, replace = TRUE),
    track_name = sample(paste0("track_", 1:5), n, replace = TRUE)
  ), dummy_file_char, row.names = FALSE)

  obj_factor <- av_import_csv(dummy_file_char, verbose = FALSE)

  raw_data <- readr::read_delim(dummy_file_char, delim = ",", show_col_types = FALSE)

  size_factor <- lobstr::obj_size(obj_factor$data)
  size_char <- lobstr::obj_size(raw_data)

  expect_true(size_factor <= size_char,
              label = paste0("Factor (", size_factor, ") should be <= Character (", size_char, ")"))

  unlink(dummy_file_char)
})
