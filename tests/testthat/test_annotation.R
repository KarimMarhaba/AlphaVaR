test_that("av_annotate_genes adds correct columns and identifies regions", {
  # 1. Mock AlphaVarSet
  mock_data <- tibble::tibble(
    variant_id = c("v1", "v2"),
    score = c(0.9, 0.1),
    modality = c("H3K27ac", "H3K27ac"),
    gene = c(NA, NA),
    coords = c("chr17:7661779-7661779", "chr1:1-1") 
  )
  
  obj <- structure(list(data = mock_data, stats = list(), meta = list()), class = "AlphaVarSet")
  
  # 2. Dependency Check
  skip_if_not_installed("GenomicFeatures")
  skip_if_not_installed("GenomicRanges")
  
  # 3. Conditional Execution
  if (requireNamespace("TxDb.Hsapiens.UCSC.hg38.knownGene", quietly = TRUE)) {
    
    # Run the function
    res <- av_annotate_genes(obj, txdb_package = "TxDb.Hsapiens.UCSC.hg38.knownGene")
    
    # 4. Assertions
    expect_s3_class(res, "AlphaVarSet")
    
    # Check for structural integrity (new columns added — now includes gene_symbol)
    expected_cols <- c("nearest_gene", "gene_symbol", "dist_to_tss", "region_type")
    expect_true(all(expected_cols %in% names(res$data)))
    
    # Check logic validation for TP53 hit (Var1)
    tp53_hit <- res$data[1, ]
    # Fine-grained region types: cds, 5utr, 3utr, intron, promoter, intergenic
    expect_true(tp53_hit$region_type %in% c("cds", "5utr", "3utr", "intron", "promoter"))
    
    # Check logic for the random coordinate (Var2)
    random_hit <- res$data[2, ]
    expect_equal(random_hit$region_type, "intergenic")
    
  } else {
    # If the package is missing, ensure the function handles the error gracefully
    expect_error(av_annotate_genes(obj, "NonExistentPackage"), "is required but not installed")
  }
})