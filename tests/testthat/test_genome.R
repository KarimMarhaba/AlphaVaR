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
    quantile_score = c(0.8, 0.5),
    output_type = c("ATAC", "ATAC"),
    gene_name = c("TargetGene", "TargetGene"),
    scored_interval = c("chr1:900-1100:.", "chr1:900-1100:.")
  )
  
  obj <- AlphaVarSet(dat)
  
  p <- av_plot_locus(obj, gene_name = "TargetGene")
  expect_true(inherits(p, "ggplot"))
  
  # Test error if gene_name missing
  expect_error(av_plot_locus(obj, "WrongGene"), "No variants found")
})

test_that("Locus plot catches missing gene_name column", {
  # Mock data WITHOUT gene_name column
  dat <- dplyr::tibble(
    variant_id = av_real("variant_id", n = 1),
    quantile_score = 0.5,
    output_type = av_real("output_type", n = 1)
  )
  obj <- AlphaVarSet(dat)

  expect_error(av_plot_locus(obj, av_real("gene_name", n = 1)),
               "No 'gene_name' column found")
})

test_that("Locus plot catches unparseable variant_id", {
  # Mock data with old rsID format (not parseable)
  dat <- dplyr::tibble(
    # rsIDs are the point here: they are deliberately not in chr:pos:ref>alt form.
    variant_id = c("rs123", "rs456"),
    quantile_score = c(0.8, 0.5),
    output_type = rep(av_real("output_type", n = 1), 2),
    gene_name = rep(av_real("gene_name", n = 1), 2)
  )
  obj <- AlphaVarSet(dat)

  # parse_variant_position warns on every unparseable entry; av_plot_locus then
  # stops with the message below. Assert both: the warning is part of the
  # contract, the error is the user-facing failure mode.
  expect_warning(
    expect_error(av_plot_locus(obj, av_real("gene_name", n = 1)),
                 "Could not parse variant positions"),
    "could not be parsed"
  )
})

# --- .av_get_gene_coords() ---

test_that(".av_get_gene_coords returns NULL for nonexistent gene_name", {
  # This test works regardless of TxDb availability:
  # - If TxDb IS installed: the lookup will fail and return NULL
  # - If TxDb is NOT installed: requireNamespace returns FALSE -> NULL
  result <- AlphaVaR:::.av_get_gene_coords("NOTAREALGENE12345")
  expect_null(result)
})

test_that(".av_get_gene_coords returns valid scored_interval for known gene_name", {
  skip_if_not_installed("TxDb.Hsapiens.UCSC.hg38.knownGene")
  skip_if_not_installed("org.Hs.eg.db")
  skip_if_not_installed("AnnotationDbi")

  result <- AlphaVaR:::.av_get_gene_coords("HEY2")
  expect_type(result, "list")
  expect_named(result, c("chrom", "start", "end"))
  expect_true(grepl("^chr", result$chrom))
  expect_true(result$start < result$end)
})

test_that("Locus plot subtitle reflects gene_name scored_interval when available", {
  skip_if_not_installed("TxDb.Hsapiens.UCSC.hg38.knownGene")
  skip_if_not_installed("org.Hs.eg.db")
  skip_if_not_installed("AnnotationDbi")

  # Build a minimal AlphaVarSet for HEY2
  dat <- dplyr::tibble(
    variant_id = c("chr6:125749643:T>A", "chr6:125749700:G>C"),
    quantile_score = c(0.8, 0.5),
    output_type = c("ATAC", "ATAC"),
    gene_name = c("HEY2", "HEY2"),
    scored_interval = c("chr6:125700000-125800000:.", "chr6:125700000-125800000:.")
  )
  obj <- AlphaVarSet(dat)

  p <- av_plot_locus(obj, gene_name = "HEY2")
  # Subtitle should contain the chr and scored_interval from TxDb, not variant positions
  subtitle <- p$labels$subtitle
  expect_true(grepl("^chr", subtitle))
  expect_false(grepl("unavailable", subtitle))
})

test_that("Locus plot subtitle says unavailable for unknown gene_name", {
  dat <- dplyr::tibble(
    variant_id = c("chr1:1000:A>T", "chr1:1050:G>C"),
    quantile_score = c(0.8, 0.5),
    output_type = c("ATAC", "ATAC"),
    gene_name = c("FAKEGENE999", "FAKEGENE999"),
    scored_interval = c("chr1:900-1100:.", "chr1:900-1100:.")
  )
  obj <- AlphaVarSet(dat)

  p <- av_plot_locus(obj, gene_name = "FAKEGENE999")
  subtitle <- p$labels$subtitle
  expect_true(grepl("unavailable", subtitle))
})
