test_that("Import creates a valid AlphaVarSet object", {
  
  # 1. Create a dummy CSV file matches DEFAULT mapping
  # Default map expects: quantile_score, output_type, variant_id, gene_name
  dummy_file <- tempfile(fileext = ".csv")
  write.csv(data.frame(
    variant_id = c("var1", "var2"),
    quantile_score = c(0.5, 0.9),
    output_type = c("ATAC", "DNASE"),
    gene_name = c("GENE1", "GENE2"),
    scored_interval = c("chr1:100-200", "chr1:300-400")
  ), dummy_file, row.names = FALSE)
  
  # 2. Run Import (Using defaults)
  obj <- av_import_csv(dummy_file)
  
  # 3. Assertions
  expect_s3_class(obj, "AlphaVarSet")
  expect_true(is.numeric(obj$data$score))
  expect_equal(nrow(obj$data), 2)
  expect_equal(as.character(obj$data$modality[1]), "ATAC") 
  
  unlink(dummy_file)
})

test_that("Custom mapping works", {
  # CSV with weird names
  dummy_file <- tempfile(fileext = ".csv")
  write.csv(data.frame(
    my_id = "var1",
    my_val = 0.8,
    my_assay = "CAGE",
    my_gene = "G1"
  ), dummy_file, row.names = FALSE)
  
  # Import with explicit map
  obj <- av_import_csv(dummy_file, col_map = list(
    variant_id = "my_id", 
    score = "my_val", 
    modality = "my_assay",
    gene = "my_gene"
  ))
  
  expect_equal(obj$data$score[1], 0.8)
  expect_equal(as.character(obj$data$modality[1]), "CAGE")
  
  unlink(dummy_file)
})

test_that("Import fails gracefully with missing REQUIRED columns", {
  # CSV without 'quantile_score' (required) - only variant_id and score are mandatory
  dummy_file <- tempfile(fileext = ".csv")
  write.csv(data.frame(
    variant_id = c("var1"),
    output_type = c("Brain")  # has modality but missing score
  ), dummy_file, row.names = FALSE)
  
  # Should error because 'score' (quantile_score) is missing
  expect_error(av_import_csv(dummy_file), "Missing")
  
  unlink(dummy_file)
})

test_that("Import succeeds with only required columns (flexible architecture)", {
  # CSV with only variant_id and score - modality is now OPTIONAL
  dummy_file <- tempfile(fileext = ".csv")
  write.csv(data.frame(
    variant_id = c("var1", "var2"),
    quantile_score = c(0.5, 0.8)
  ), dummy_file, row.names = FALSE)
  
  # Should succeed - only variant_id and score are required
  obj <- av_import_csv(dummy_file)
  expect_s3_class(obj, "AlphaVarSet")
  expect_equal(nrow(obj$data), 2)
  expect_true(is.numeric(obj$data$score))
  
  # Modality should NOT be present
  expect_false("modality" %in% names(obj$data))
  
  unlink(dummy_file)
})


# ===========================================================================
# TASK_performance_optimization: Factor Casting Tests
# ===========================================================================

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

  obj <- av_import_csv(dummy_file)

  # All target columns that are present should be factors
  expect_true(is.factor(obj$data$modality))
  expect_true(is.factor(obj$data$track_name))
  expect_true(is.factor(obj$data$biosample_name))
  expect_true(is.factor(obj$data$biosample_type))
  expect_true(is.factor(obj$data$data_source))
  expect_true(is.factor(obj$data$variant_scorer))

  # Score must remain numeric

  expect_true(is.numeric(obj$data$score))

  # Factor levels should match unique values
  expect_setequal(levels(obj$data$modality), c("ATAC", "DNASE"))

  unlink(dummy_file)
})

test_that("Factor columns work correctly with dplyr filter operations", {
  dummy_file <- tempfile(fileext = ".csv")
  write.csv(data.frame(
    variant_id = paste0("var", 1:4),
    quantile_score = c(0.1, 0.5, 0.8, 0.9),
    output_type = c("ATAC", "DNASE", "ATAC", "DNASE")
  ), dummy_file, row.names = FALSE)

  obj <- av_import_csv(dummy_file)
  expect_true(is.factor(obj$data$modality))

  # dplyr filter must work on factor columns (character == factor comparison)
  filtered <- obj$data |> dplyr::filter(modality == "ATAC")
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

  # Import with factor casting (current implementation)
  obj_factor <- av_import_csv(dummy_file_char)

  # Manually import without factor casting for comparison
  raw_data <- readr::read_delim(dummy_file_char, delim = ",", show_col_types = FALSE)

  size_factor <- lobstr::obj_size(obj_factor$data)
  size_char <- lobstr::obj_size(raw_data)

  # Factor version should be smaller (or at minimum not larger)
  expect_true(size_factor <= size_char,
              label = paste0("Factor (", size_factor, ") should be <= Character (", size_char, ")"))

  unlink(dummy_file_char)
})