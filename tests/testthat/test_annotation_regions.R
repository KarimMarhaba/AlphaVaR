test_that("av_annotate_regions flags variants in custom regions", {
  # 1. Mock AlphaVarSet
  mock_data <- tibble::tibble(
    variant_id = c("chr1:100:A>C", "chr1:500:A>C"),
    quantile_score = c(0.9, 0.1),
    output_type = rep(av_real("output_type", n = 1), 2),
    gene_name = av_real("gene_name", n = 2),
    scored_interval = c("chr1:100-100", "chr1:500-500")
  )
  obj <- new_AlphaVarSet(mock_data)
  
  # 2. Mock Region Data (simulating a BED file import)
  # Region is chr1:50-150 (covers v1)
  # We use rtracklayer::import logic, but here we can pass a GRanges directly to test logic
  # or mock the file import if we want to be strict. 
  # For simplicity/speed in unit tests, we allow passing GRanges directly too.
  
  har_regions <- GenomicRanges::GRanges(seqnames = "chr1", ranges = IRanges::IRanges(50, 150))
  
  # 3. Run Function
  # We test the capability to accept a GRanges object to avoid file I/O in tests
  res <- av_annotate_regions(obj, regions = har_regions, label = "is_HAR")
  
  # 4. Assertions
  expect_true("is_HAR" %in% names(res$data))
  expect_true(res$data$is_HAR[1])  # v1 should be TRUE
  expect_false(res$data$is_HAR[2]) # v2 should be FALSE
  expect_true("is_HAR" %in% res$meta$custom_regions)
})

test_that("av_annotate_regions invalidates cached region comparison on re-run", {
  mock_data <- tibble::tibble(
    variant_id      = c("chr1:100:A>C", "chr1:500:A>C"),
    quantile_score  = c(0.9, 0.1),
    scored_interval = c("chr1:100-100", "chr1:500-500")
  )
  obj <- new_AlphaVarSet(mock_data, meta = list(active_score = "quantile_score"))

  region1 <- GenomicRanges::GRanges("chr1", IRanges::IRanges(50, 150))
  obj <- av_annotate_regions(obj, regions = region1, label = "is_HAR")

  # Plant a stale stats cache as a stand-in for what av_compare_target would write.
  obj$stats$comparisons <- list(is_HAR_vs_rest = list(p_value = 0.123, stale = TRUE))

  region2 <- GenomicRanges::GRanges("chr1", IRanges::IRanges(400, 600))
  res <- suppressWarnings(
    av_annotate_regions(obj, regions = region2, label = "is_HAR")
  )

  expect_null(res$stats$comparisons[["is_HAR_vs_rest"]])
  expect_true(res$data$is_HAR[2])
  expect_false(res$data$is_HAR[1])
})
