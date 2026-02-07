test_that("Coordinate parsing works", {
  # Test standard format
  vec <- c("chr1:100-200", "X:500-600")
  parsed <- parse_coords(vec)
  
  expect_equal(parsed$chrom[1], "chr1")
  expect_equal(parsed$start[1], 100)
  expect_equal(parsed$end[1], 200)
  expect_equal(parsed$chrom[2], "X")
  
  # Test format with strand
  vec_strand <- c("chr6:125225355-126273931:.", "chr1:100-200:+")
  parsed_strand <- parse_coords(vec_strand)
  
  expect_equal(parsed_strand$chrom[1], "chr6")
  expect_equal(parsed_strand$strand[1], ".")
  expect_equal(parsed_strand$strand[2], "+")
})

test_that("Variant position parsing works", {
  vec <- c("chr6:125749643:T>A", "chr1:12345:C>G")
  parsed <- parse_variant_position(vec)
  
  expect_equal(parsed$var_chrom[1], "chr6")
  expect_equal(parsed$var_pos[1], 125749643)
  expect_equal(parsed$ref[1], "T")
  expect_equal(parsed$alt[1], "A")
})

test_that("Locus plot generation works", {
  # Mock data with variant_id in chr:pos:ref>alt format
  dat <- dplyr::tibble(
    variant_id = c("chr1:1000:A>T", "chr1:1050:G>C"),
    score = c(0.8, 0.5),
    modality = c("ATAC", "ATAC"),
    gene = c("TargetGene", "TargetGene"),
    coords = c("chr1:900-1100:.", "chr1:900-1100:.")
  )
  
  obj <- AlphaVarSet(dat)
  
  p <- av_plot_locus(obj, gene_name = "TargetGene")
  expect_true(inherits(p, "ggplot"))
  
  # Test error if gene missing
  expect_error(av_plot_locus(obj, "WrongGene"), "No variants found")
})

test_that("Locus plot catches missing gene column", {
  # Mock data WITHOUT gene column
  dat <- dplyr::tibble(
    variant_id = "chr1:1000:A>T",
    score = 0.5,
    modality = "A"
  )
  obj <- AlphaVarSet(dat)
  
  expect_error(av_plot_locus(obj, "G"), "No 'gene' column found")
})

test_that("Locus plot catches unparseable variant_id", {
  # Mock data with old rsID format (not parseable)
  dat <- dplyr::tibble(
    variant_id = c("rs123", "rs456"),
    score = c(0.8, 0.5),
    modality = c("A", "A"),
    gene = c("G", "G")
  )
  obj <- AlphaVarSet(dat)
  
  expect_error(av_plot_locus(obj, "G"), "Could not parse variant positions")
})