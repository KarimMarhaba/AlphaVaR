# Test file for TASK_01_SUBSETTING: Flexible Data Architecture & Subsetting Engine
# Following TDD principles - tests first

# ==============================================================================
# PART A: Flexible Data Ingestion Tests
# ==============================================================================

test_that("av_import_csv preserves ALL columns from input CSV", {
  # Create a CSV with extra columns beyond the standard mapping

csv_content <- "variant_id,quantile_score,output_type,gene_name,scored_interval,tissue,variant_scorer,custom_col
v1,0.5,Brain,GENE1,chr1:100-200,Cortex,scorer_A,extra1
v2,0.8,Heart,GENE2,chr2:300-400,Ventricle,scorer_B,extra2
v3,0.3,Brain,GENE1,chr1:150-250,Hippocampus,scorer_C,extra3"

  tmp_file <- tempfile(fileext = ".csv")
  writeLines(csv_content, tmp_file)

  obj <- av_import_csv(tmp_file)

  # Core columns should be mapped correctly
  expect_true("variant_id" %in% names(obj$data))
  expect_true("quantile_score" %in% names(obj$data))
  expect_true("output_type" %in% names(obj$data))

  # ALL additional columns should be preserved
  expect_true("tissue" %in% names(obj$data))
  expect_true("variant_scorer" %in% names(obj$data))
  expect_true("custom_col" %in% names(obj$data))

  unlink(tmp_file)
})

test_that("validator only requires variant_id and quantile_score (output_type is optional)",
{
  # This tests the updated validator behavior
  dat_minimal <- dplyr::tibble(
    variant_id = c("v1", "v2", "v3"),
    quantile_score = c(0.5, 0.8, 0.3)
  )

  # Should NOT error - output_type is now optional
  expect_no_error(new_AlphaVarSet(dat_minimal))
})

test_that("validator requires numeric quantile_score column", {
  dat_bad_score <- dplyr::tibble(
    variant_id = c("v1", "v2"),
    quantile_score = c("high", "low")  # non-numeric
  )

  expect_error(
    AlphaVarSet(dat_bad_score),
    "numeric"
  )
})

test_that("validator rejects missing required columns", {
  # Missing variant_id
  dat_no_id <- dplyr::tibble(
    quantile_score = c(0.5, 0.8),
    output_type = c("Brain", "Heart")
  )

  expect_error(
    AlphaVarSet(dat_no_id),
    "variant_id"
  )

  # Missing quantile_score
  dat_no_score <- dplyr::tibble(
    variant_id = c("v1", "v2"),
    output_type = c("Brain", "Heart")
  )

  expect_error(
    AlphaVarSet(dat_no_score),
    "quantile_score"
  )
})

# ==============================================================================
# PART B: Subsetting Engine Tests
# ==============================================================================

test_that("av_subset works with custom columns", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:20),
    quantile_score = c(rep(0.1, 10), rep(0.9, 10)),
    output_type = c(rep("Brain", 10), rep("Heart", 10)),
    tissue = c(rep("Cortex", 5), rep("Hippocampus", 5),
               rep("Ventricle", 5), rep("Atrium", 5)),
    variant_scorer = rep(c("scorer_A", "scorer_B"), 10)
  )
  obj <- AlphaVarSet(dat)

  # Filter by custom 'tissue' column
  cortex_obj <- av_subset(obj, tissue == "Cortex")
  expect_equal(nrow(cortex_obj$data), 5)
  expect_true(all(cortex_obj$data$tissue == "Cortex"))

  # Filter by custom 'variant_scorer' column
  scorer_a_obj <- av_subset(obj, variant_scorer == "scorer_A")
  expect_equal(nrow(scorer_a_obj$data), 10)
})

test_that("av_subset sets $stats to NULL (lazy stats pattern)", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:20),
    quantile_score = c(rep(0.1, 10), rep(0.9, 10)),
    output_type = c(rep("Brain", 10), rep("Heart", 10))
  )
  obj <- AlphaVarSet(dat)

  # Manually add fake stats in the new comparison architecture
  obj$stats$comparisons <- list(enrichment = list(fisher_tidy = data.frame(fake = TRUE)))
  expect_true(length(obj$stats) > 0)

  # After subset, stats MUST be NULL/empty
  subset_obj <- av_subset(obj, output_type == "Brain")
  expect_equal(length(subset_obj$stats), 0)
  expect_null(subset_obj$stats$comparisons)
})

test_that("av_subset appends to $meta$filter_history", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:20),
    quantile_score = runif(20),
    output_type = rep(c("A", "B"), 10)
  )
  obj <- AlphaVarSet(dat)

  # First filter
  obj1 <- av_subset(obj, output_type == "A")
  expect_equal(length(obj1$meta$filter_history), 1)

  # Second filter (chained)
  obj2 <- av_subset(obj1, quantile_score > 0.5)
  expect_equal(length(obj2$meta$filter_history), 2)

  # Verify structure
  expect_true("step" %in% names(obj2$meta$filter_history[[1]]))
  expect_true("n_before" %in% names(obj2$meta$filter_history[[1]]))
  expect_true("n_after" %in% names(obj2$meta$filter_history[[1]]))
})

# ==============================================================================
# PART C: Generalized Statistics Interface Tests
# ==============================================================================

test_that("av_calc_enrichment works with any grouping column", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:60),
    quantile_score = c(rep(0.9, 20), rep(0.5, 20), rep(0.1, 20)),
    output_type = rep(c("Brain", "Heart", "Liver"), each = 20),
    tissue = rep(c("Cortex", "Hippocampus", "Ventricle",
                   "Atrium", "Lobe_L", "Lobe_R"), each = 10),
    variant_scorer = rep(c("AlphaGenome_v1", "AlphaGenome_v2"), 30)
  )
  obj <- AlphaVarSet(dat)

  # Group by default (output_type)
  obj_mod <- av_calc_enrichment(obj, group_by = "output_type")
  expect_true("enrichment" %in% names(obj_mod$stats$comparisons))
  expect_equal(nrow(obj_mod$stats$comparisons[["enrichment"]]$fisher_tidy), 3)  # 3 modalities

  # Group by custom column 'tissue'
  obj_tissue <- av_calc_enrichment(obj, group_by = "tissue")
  expect_equal(nrow(obj_tissue$stats$comparisons[["enrichment"]]$fisher_tidy), 6)  # 6 tissues

  # Group by custom column 'variant_scorer'
  obj_scorer <- av_calc_enrichment(obj, group_by = "variant_scorer")
  expect_equal(nrow(obj_scorer$stats$comparisons[["enrichment"]]$fisher_tidy), 2)  # 2 scorers
})

test_that("av_calc_enrichment handles small/empty subsets gracefully", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:10),
    quantile_score = rep(0.1, 10),  # All low scores, no hits
    output_type = rep(c("A", "B"), 5)
  )
  obj <- AlphaVarSet(dat)

  # Should NOT error even with 0 hits
  expect_no_error(av_calc_enrichment(obj, group_by = "output_type", threshold = 0.5))
})

test_that("av_calc_enrichment errors on non-existent grouping column", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:10),
    quantile_score = runif(10),
    output_type = rep("A", 10)
  )
  obj <- AlphaVarSet(dat)

  expect_error(
    av_calc_enrichment(obj, group_by = "nonexistent_column"),
    "not found"
  )
})

# ==============================================================================
# PART D: End-to-End Workflow Tests
# ==============================================================================

test_that("full workflow: import -> subset -> calc_enrichment", {
  csv_content <- "variant_id,quantile_score,output_type,gene_name,scored_interval,tissue,variant_scorer
v1,0.9,Brain,GENE1,chr1:100-200,Cortex,scorer_A
v2,0.8,Brain,GENE1,chr1:150-250,Cortex,scorer_A
v3,0.7,Brain,GENE2,chr2:100-200,Hippocampus,scorer_B
v4,0.6,Heart,GENE3,chr3:100-200,Ventricle,scorer_A
v5,0.5,Heart,GENE3,chr3:150-250,Ventricle,scorer_B
v6,0.4,Liver,GENE4,chr4:100-200,Lobe,scorer_A
v7,0.3,Liver,GENE4,chr4:150-250,Lobe,scorer_B
v8,0.2,Liver,GENE5,chr5:100-200,Lobe,scorer_A
v9,0.1,Liver,GENE5,chr5:150-250,Lobe,scorer_B
v10,0.05,Liver,GENE5,chr5:200-300,Lobe,scorer_A"

  tmp_file <- tempfile(fileext = ".csv")
  writeLines(csv_content, tmp_file)

  # Import
  obj <- av_import_csv(tmp_file)

  # Check all columns preserved
  expect_true("tissue" %in% names(obj$data))
  expect_true("variant_scorer" %in% names(obj$data))

  # Subset by tissue
  cortex_obj <- obj |>
    av_subset(tissue == "Cortex", .description = "Cortex tissue")

  # Stats should be empty after subset
  expect_equal(length(cortex_obj$stats), 0)

  # Now calculate enrichment by gene_name
  cortex_obj <- av_calc_enrichment(cortex_obj, group_by = "gene_name")
  expect_true("enrichment" %in% names(cortex_obj$stats$comparisons))

  # Filter history should be tracked
  history <- av_get_filter_history(cortex_obj)
  expect_equal(nrow(history), 1)
  expect_equal(history$description[1], "Cortex tissue")

  unlink(tmp_file)
})

test_that("workflow: user can drill down by tissue then by gene_name", {
  dat <- dplyr::tibble(
    variant_id = paste0("v", 1:100),
    quantile_score = runif(100, 0, 1),
    output_type = rep(c("Brain", "Heart"), 50),
    tissue = rep(c("Cortex", "Hippocampus", "Ventricle", "Atrium"), 25),
    gene_name = rep(paste0("GENE", 1:10), 10)
  )
  obj <- AlphaVarSet(dat)

  # User workflow: subset by tissue, then calc enrichment by gene_name
  result <- obj |>
    av_subset(tissue == "Cortex") |>
    av_calc_enrichment(group_by = "gene_name")

  # Should have enrichment stats
  expect_true("enrichment" %in% names(result$stats$comparisons))

  # Should have filter history
  expect_equal(length(result$meta$filter_history), 1)

  # Breadcrumbs should work
  output <- capture.output(av_print_breadcrumbs(result))
  expect_true(grepl("Cortex", output))
})
