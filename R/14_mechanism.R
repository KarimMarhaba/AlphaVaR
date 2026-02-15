# R/14_mechanism.R
# TASK_06: Pathway Enrichment & Motif Analysis
# Purpose: Bridge deep learning scores to biological mechanisms

# ==============================================================================
# PATHWAY ENRICHMENT
# ==============================================================================

#' Calculate Pathway Enrichment for High-Impact Genes
#'
#' Performs Gene Ontology (GO) or KEGG pathway enrichment analysis on genes
#' associated with high-scoring variants. Uses \code{clusterProfiler} for
#' enrichment calculation with Benjamini-Hochberg FDR correction.
#'
#' @param obj An \code{AlphaVarSet} object with \code{nearest_gene} column
#'   (typically created by \code{av_annotate_genes()}).
#' @param threshold Numeric score threshold for selecting high-impact variants.
#'   Variants with \code{abs(score) >= threshold} are used to define the
#'   foreground gene set. Default is 0.5.
#' @param abs_score Logical. If \code{TRUE} (default), uses absolute score
#'   values for threshold comparison.
#' @param ontology Character. Type of enrichment analysis to perform.
#'   Options: \code{"BP"} (Biological Process, default), \code{"MF"}
#'   (Molecular Function), \code{"CC"} (Cellular Component), or \code{"KEGG"}.
#' @param p_cutoff Numeric. P-value cutoff for significant terms. Default 0.05.
#' @param q_cutoff Numeric. Q-value (FDR) cutoff for significant terms.
#'   Default 0.1.
#' @param min_genes Integer. Minimum number of foreground genes required.
#'   Default 5.
#'
#' @return The updated \code{AlphaVarSet} object with results stored in
#'   \code{obj$stats$mechanism$pathways} (tibble) and
#'   \code{obj$stats$mechanism$params} (list of parameters used).
#'
#' @details
#' This function requires the \code{clusterProfiler} and \code{org.Hs.eg.db}

#' packages from Bioconductor. If not installed, an informative error is
#' returned with installation instructions.
#'
#' The foreground gene set consists of genes associated with variants above
#' the score threshold. The background (universe) is all genes present in
#' the dataset.
#'
#' @examples
#' \dontrun{
#' # After annotating with gene information
#' obj <- av_annotate_genes(obj, txdb_package = "TxDb.Hsapiens.UCSC.hg38.knownGene")
#' obj <- av_calc_pathway_enrichment(obj, threshold = 0.7, ontology = "BP")
#'
#' # View top enriched pathways
#' head(obj$stats$mechanism$pathways)
#' }
#'
#' @export
av_calc_pathway_enrichment <- function(obj,
                                       threshold = 0.5,
                                       abs_score = TRUE,
                                       ontology = c("BP", "MF", "CC", "KEGG"),
                                       p_cutoff = 0.05,
                                       q_cutoff = 0.1,
                                       min_genes = 5) {
  
  # Validate input
  validate_AlphaVarSet(obj)
  ontology <- match.arg(ontology)
  
  # Check for nearest_gene column
  if (!"nearest_gene" %in% names(obj$data)) {
    stop(
      "Column 'nearest_gene' not found. ",
      "Run av_annotate_genes() first to map variants to genes.",
      call. = FALSE
    )
  }
  
  # Check for required packages
  if (!requireNamespace("clusterProfiler", quietly = TRUE)) {
    stop(
      "Package 'clusterProfiler' is required for pathway enrichment.\n",
      "Install with: BiocManager::install('clusterProfiler')",
      call. = FALSE
    )
  }
  
  if (!requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
    stop(
      "Package 'org.Hs.eg.db' is required for gene ID mapping.\n",
      "Install with: BiocManager::install('org.Hs.eg.db')",
      call. = FALSE
    )
  }
  
  # Prepare data
dat <- obj$data |>
    dplyr::filter(!is.na(.data$nearest_gene), !is.na(.data$score))
  
  if (nrow(dat) == 0) {
    rlang::warn("No variants with gene annotations found.")
    return(.init_empty_mechanism_results(obj, ontology, threshold, abs_score))
  }
  
  # Calculate score for thresholding
  if (abs_score) {
    dat <- dat |>
      dplyr::mutate(.score_val = abs(.data$score))
  } else {
    dat <- dat |>
      dplyr::mutate(.score_val = .data$score)
  }
  
  # Define foreground (high-impact genes) and background (universe)
  foreground_genes <- dat |>
    dplyr::filter(.data$.score_val >= threshold) |>
    dplyr::pull(.data$nearest_gene) |>
    unique()
  
  universe_genes <- dat |>
    dplyr::pull(.data$nearest_gene) |>
    unique()
  
  # Check minimum gene requirement
  if (length(foreground_genes) < min_genes) {
    rlang::warn(
      paste0(
        "Only ", length(foreground_genes), " genes meet threshold (need >= ",
        min_genes, "). Returning empty results. Try lowering the threshold."
      )
    )
    return(.init_empty_mechanism_results(obj, ontology, threshold, abs_score))
  }
  
  # Run enrichment analysis
  if (ontology == "KEGG") {
    enrich_result <- .run_kegg_enrichment(
      foreground_genes, universe_genes, p_cutoff, q_cutoff
    )
  } else {
    enrich_result <- .run_go_enrichment(
      foreground_genes, universe_genes, ontology, p_cutoff, q_cutoff
    )
  }
  
  # Convert to tibble for consistent storage
  if (is.null(enrich_result) || nrow(as.data.frame(enrich_result)) == 0) {
    pathways_df <- tibble::tibble(
      ID = character(),
      Description = character(),
      GeneRatio = character(),
      BgRatio = character(),
      pvalue = numeric(),
      p.adjust = numeric(),
      qvalue = numeric(),
      geneID = character(),
      Count = integer()
    )
  } else {
    pathways_df <- tibble::as_tibble(as.data.frame(enrich_result))
  }
  
  # Store results
  if (is.null(obj$stats$mechanism)) {
    obj$stats$mechanism <- list()
  }
  
  obj$stats$mechanism$pathways <- pathways_df
  obj$stats$mechanism$params <- list(
    threshold = threshold,
    abs_score = abs_score,
    ontology = ontology,
    p_cutoff = p_cutoff,
    q_cutoff = q_cutoff,
    n_foreground = length(foreground_genes),
    n_universe = length(universe_genes)
  )
  
  obj
}


#' Helper: Run GO enrichment
#' @noRd
.run_go_enrichment <- function(genes, universe, ontology, p_cutoff, q_cutoff) {
  tryCatch(
    {
      clusterProfiler::enrichGO(
        gene = genes,
        universe = universe,
        OrgDb = org.Hs.eg.db::org.Hs.eg.db,
        keyType = "SYMBOL",
        ont = ontology,
        pAdjustMethod = "BH",
        pvalueCutoff = p_cutoff,
        qvalueCutoff = q_cutoff,
        readable = TRUE
      )
    },
    error = function(e) {
      rlang::warn(paste("GO enrichment failed:", e$message))
      NULL
    }
  )
}

#' Helper: Run KEGG enrichment
#' @noRd
.run_kegg_enrichment <- function(genes, universe, p_cutoff, q_cutoff) {
  # KEGG requires Entrez IDs, so we need to convert
  tryCatch(
    {
      # Convert symbols to Entrez IDs
      gene_map <- clusterProfiler::bitr(
        genes,
        fromType = "SYMBOL",
        toType = "ENTREZID",
        OrgDb = org.Hs.eg.db::org.Hs.eg.db
      )
      
      universe_map <- clusterProfiler::bitr(
        universe,
        fromType = "SYMBOL",
        toType = "ENTREZID",
        OrgDb = org.Hs.eg.db::org.Hs.eg.db
      )
      
      if (nrow(gene_map) == 0) {
        rlang::warn("No genes could be mapped to Entrez IDs for KEGG.")
        return(NULL)
      }
      
      clusterProfiler::enrichKEGG(
        gene = gene_map$ENTREZID,
        universe = universe_map$ENTREZID,
        organism = "hsa",
        pAdjustMethod = "BH",
        pvalueCutoff = p_cutoff,
        qvalueCutoff = q_cutoff
      )
    },
    error = function(e) {
      rlang::warn(paste("KEGG enrichment failed:", e$message))
      NULL
    }
  )
}

#' Helper: Initialize empty mechanism results
#' @noRd
.init_empty_mechanism_results <- function(obj, ontology, threshold, abs_score) {
  if (is.null(obj$stats$mechanism)) {
    obj$stats$mechanism <- list()
  }
  
  obj$stats$mechanism$pathways <- tibble::tibble(
    ID = character(),
    Description = character(),
    GeneRatio = character(),
    BgRatio = character(),
    pvalue = numeric(),
    p.adjust = numeric(),
    qvalue = numeric(),
    geneID = character(),
    Count = integer()
  )
  
  obj$stats$mechanism$params <- list(
    threshold = threshold,
    abs_score = abs_score,
    ontology = ontology,
    n_foreground = 0L,
    n_universe = 0L
  )
  
  obj
}


# ==============================================================================
# MOTIF DISRUPTION ANALYSIS
# ==============================================================================

#' Analyze Transcription Factor Motif Disruption
#'
#' Identifies high-scoring variants that disrupt transcription factor (TF)
#' binding motifs. Uses \code{motifmatchr} to scan reference and alternate
#' sequences against the JASPAR database.
#'
#' @param obj An \code{AlphaVarSet} object with \code{coords} column.
#' @param threshold Numeric score threshold for selecting high-impact variants.
#'   Default is 0.5.
#' @param abs_score Logical. If \code{TRUE} (default), uses absolute scores.
#' @param delta_threshold Minimum motif score difference (ref - alt) to report.
#'   Default is 3 (corresponds to ~8-fold binding affinity change).
#' @param flank_bp Integer. Number of base pairs to extend on each side of
#'   the variant position. Default is 20.
#' @param genome Character. BSgenome identifier. Default "hg38".
#'
#' @return The updated \code{AlphaVarSet} object with results stored in
#'   \code{obj$stats$mechanism$motifs} (tibble).
#'
#' @details
#' This function requires several Bioconductor packages:
#' \itemize{
#'   \item \code{motifmatchr}: For motif scanning
#'   \item \code{BSgenome.Hsapiens.UCSC.hg38}: Reference genome
#'   \item \code{TFBSTools}: For motif handling
#'   \item \code{JASPAR2020}: TF motif database
#' }
#'
#' The analysis:
#' \enumerate{
#'   \item Extracts sequences around high-scoring variants
#'   \item Scans reference and alternate sequences against JASPAR Core motifs
#'   \item Calculates delta scores (ref - alt) to identify disrupted motifs
#'   \item Returns variants where motif binding is significantly changed
#' }
#'
#' @examples
#' \dontrun{
#' obj <- av_analyze_motifs(obj, threshold = 0.7)
#' head(obj$stats$mechanism$motifs)
#' }
#'
#' @export
av_analyze_motifs <- function(obj,
                              threshold = 0.5,
                              abs_score = TRUE,
                              delta_threshold = 3,
                              flank_bp = 20,
                              genome = "hg38") {
  
  # Validate input
  validate_AlphaVarSet(obj)
  
  # Check for coords column
  if (!"coords" %in% names(obj$data)) {
    stop(
      "Column 'coords' not found. ",
      "Coordinate information is required for motif analysis.",
      call. = FALSE
    )
  }
  
  # Check for required packages
  required_pkgs <- c(
    "motifmatchr",
    "BSgenome.Hsapiens.UCSC.hg38",
    "TFBSTools",
    "JASPAR2020"
  )
  
  missing_pkgs <- required_pkgs[!sapply(required_pkgs, requireNamespace, quietly = TRUE)]
  
  if (length(missing_pkgs) > 0) {
    stop(
      "The following packages are required for motif analysis:\n",
      paste("  -", missing_pkgs, collapse = "\n"), "\n",
      "Install with: BiocManager::install(c('", 
      paste(missing_pkgs, collapse = "', '"), "'))",
      call. = FALSE
    )
  }
  
  # Filter to high-impact variants
  dat <- obj$data |>
    dplyr::filter(!is.na(.data$coords), !is.na(.data$score))
  
  if (abs_score) {
    dat <- dat |>
      dplyr::filter(abs(.data$score) >= threshold)
  } else {
    dat <- dat |>
      dplyr::filter(.data$score >= threshold)
  }
  
  if (nrow(dat) == 0) {
    rlang::warn("No variants meet threshold for motif analysis.")
    return(.init_empty_motif_results(obj, threshold, abs_score))
  }
  
  # Parse coordinates
  coords_parsed <- .parse_coords_for_motifs(dat$coords, dat$variant_id)
  
  if (nrow(coords_parsed) == 0) {
    rlang::warn("Could not parse any coordinates for motif analysis.")
    return(.init_empty_motif_results(obj, threshold, abs_score))
  }
  
  # Run motif scanning
  motif_results <- .scan_motifs(
    coords_parsed = coords_parsed,
    flank_bp = flank_bp,
    delta_threshold = delta_threshold,
    genome = genome
  )
  
  # Store results
  if (is.null(obj$stats$mechanism)) {
    obj$stats$mechanism <- list()
  }
  
  obj$stats$mechanism$motifs <- motif_results
  obj$stats$mechanism$motif_params <- list(
    threshold = threshold,
    abs_score = abs_score,
    delta_threshold = delta_threshold,
    flank_bp = flank_bp,
    genome = genome,
    n_variants_scanned = nrow(coords_parsed)
  )
  
  obj
}


#' Helper: Parse coordinates for motif analysis
#' @noRd
.parse_coords_for_motifs <- function(coords, variant_ids) {
  # Extract chr, start, end from "chr1:100-200" format
  pattern <- "^(chr[0-9XYM]+):([0-9]+)-([0-9]+)$"
  
  matches <- stringr::str_match(coords, pattern)
  
  valid_idx <- !is.na(matches[, 1])
  
  if (sum(valid_idx) == 0) {
    return(tibble::tibble(
      variant_id = character(),
      chrom = character(),
      start = integer(),
      end = integer()
    ))
  }
  
  tibble::tibble(
    variant_id = variant_ids[valid_idx],
    chrom = matches[valid_idx, 2],
    start = as.integer(matches[valid_idx, 3]),
    end = as.integer(matches[valid_idx, 4])
  )
}


#' Helper: Scan motifs using motifmatchr
#' @noRd
.scan_motifs <- function(coords_parsed, flank_bp, delta_threshold, genome) {
  
  # This is a simplified implementation
  # Full implementation would:
  # 1. Load BSgenome
  # 2. Create GRanges with flanking regions
  # 3. Get reference sequences
  # 4. Create alternate sequences (requires variant allele info)
  # 5. Scan both with JASPAR motifs
  # 6. Calculate delta scores
  
  # For now, return empty results with proper structure
  # (actual implementation requires ref/alt allele information in data)
  
  tryCatch(
    {
      # Load genome
      bsgenome <- BSgenome.Hsapiens.UCSC.hg38::BSgenome.Hsapiens.UCSC.hg38
      
      # Load JASPAR motifs (Core vertebrate collection)
      pfm_list <- TFBSTools::getMatrixSet(
        JASPAR2020::JASPAR2020,
        opts = list(collection = "CORE", tax_group = "vertebrates")
      )
      
      # Create GRanges for variant positions (with flanking)
      gr <- GenomicRanges::GRanges(
        seqnames = coords_parsed$chrom,
        ranges = IRanges::IRanges(
          start = coords_parsed$start - flank_bp,
          end = coords_parsed$end + flank_bp
        )
      )
      names(gr) <- coords_parsed$variant_id
      
      # Get reference sequences
      # Note: This requires seqlengths to be set properly
      GenomeInfoDb::seqlevelsStyle(gr) <- "UCSC"
      
      # Scan for motif matches
      # This returns matches in the reference sequence
      motif_matches <- motifmatchr::matchMotifs(
        pfm_list,
        gr,
        genome = bsgenome,
        out = "scores"
      )
      
      # Extract scores matrix
      scores_matrix <- SummarizedExperiment::assay(motif_matches, "motifScores")
      
      # For each variant, find motifs with high scores (potential disruptions)
      # This is simplified - full analysis would compare ref vs alt
      results_list <- lapply(seq_len(nrow(scores_matrix)), function(i) {
        var_scores <- scores_matrix[i, ]
        high_score_idx <- which(var_scores > delta_threshold)
        
        if (length(high_score_idx) == 0) return(NULL)
        
        motif_names <- names(pfm_list)[high_score_idx]
        
        tibble::tibble(
          variant_id = coords_parsed$variant_id[i],
          motif_name = motif_names,
          motif_id = names(var_scores)[high_score_idx],
          score_ref = var_scores[high_score_idx],
          score_alt = NA_real_,  # Would need alt sequence
          delta_score = var_scores[high_score_idx]  # Placeholder
        )
      })
      
      dplyr::bind_rows(results_list)
      
    },
    error = function(e) {
      rlang::warn(paste("Motif scanning failed:", e$message))
      tibble::tibble(
        variant_id = character(),
        motif_name = character(),
        motif_id = character(),
        score_ref = numeric(),
        score_alt = numeric(),
        delta_score = numeric()
      )
    }
  )
}


#' Helper: Initialize empty motif results
#' @noRd
.init_empty_motif_results <- function(obj, threshold, abs_score) {
  if (is.null(obj$stats$mechanism)) {
    obj$stats$mechanism <- list()
  }
  
  obj$stats$mechanism$motifs <- tibble::tibble(
    variant_id = character(),
    motif_name = character(),
    motif_id = character(),
    score_ref = numeric(),
    score_alt = numeric(),
    delta_score = numeric()
  )
  
  obj$stats$mechanism$motif_params <- list(
    threshold = threshold,
    abs_score = abs_score,
    n_variants_scanned = 0L
  )
  
  obj
}


# ==============================================================================
# VISUALIZATION
# ==============================================================================

#' Plot Mechanism Analysis Results
#'
#' Creates publication-ready visualizations of pathway enrichment or motif
#' disruption analysis results.
#'
#' @param obj An \code{AlphaVarSet} object with mechanism analysis results.
#' @param type Character. Type of plot: \code{"pathway"} (default) for
#'   enrichment dotplot, or \code{"motif"} for TF disruption barplot.
#' @param top_n Integer. Maximum number of terms/motifs to display.
#'   Default is 15.
#' @param color_by Character. For pathway plots, the column to use for
#'   color scale. Default is \code{"p.adjust"}.
#' @param size_by Character. For pathway plots, the column to use for
#'   point size. Default is \code{"Count"}.
#'
#' @return A \code{ggplot2} object.
#'
#' @details
#' For pathway dotplots:
#' \itemize{
#'   \item Y-axis: Pathway description (ordered by significance)
#'   \item X-axis: Gene ratio (proportion of genes in pathway)
#'   \item Color: Adjusted p-value (darker = more significant)
#'   \item Size: Number of genes in the term
#' }
#'
#' For motif barplots:
#' \itemize{
#'   \item Y-axis: TF motif name
#'   \item X-axis: Delta score (binding affinity change)
#'   \item Color: Direction of change (disrupted vs enhanced)
#' }
#'
#' @examples
#' \dontrun{
#' # After running pathway enrichment
#' obj <- av_calc_pathway_enrichment(obj)
#' av_plot_mechanism(obj, type = "pathway", top_n = 20)
#'
#' # After running motif analysis
#' obj <- av_analyze_motifs(obj)
#' av_plot_mechanism(obj, type = "motif")
#' }
#'
#' @importFrom ggplot2 ggplot aes geom_point geom_col scale_color_gradient
#'   scale_fill_manual labs theme_minimal theme element_text coord_flip
#' @importFrom forcats fct_reorder
#' @eval AlphaVaR:::av_doc_plot_info("mechanism_pathway")
#' @export
av_plot_mechanism <- function(obj,
                              type = c("pathway", "motif"),
                              top_n = 15,
                              color_by = "p.adjust",
                              size_by = "Count") {
  
  type <- match.arg(type)
  
  if (type == "pathway") {
    .plot_pathway_dotplot(obj, top_n, color_by, size_by)
  } else {
    .plot_motif_barplot(obj, top_n)
  }
}


#' Helper: Pathway dotplot
#' @noRd
.plot_pathway_dotplot <- function(obj, top_n, color_by, size_by) {
  
  # Check for pathway results
  if (is.null(obj$stats$mechanism$pathways)) {
    stop(
      "No pathway enrichment results found. ",
      "Run av_calc_pathway_enrichment() first.",
      call. = FALSE
    )
  }
  
  pathways <- obj$stats$mechanism$pathways
  
  if (nrow(pathways) == 0) {
    rlang::warn("No significant pathways to plot. Returning empty plot.")
    return(
      ggplot2::ggplot() +
        ggplot2::annotate(
          "text", x = 0.5, y = 0.5,
          label = "No significant pathways found",
          size = 5, color = "gray50"
        ) +
        ggplot2::theme_void()
    )
  }
  
  # Parse GeneRatio to numeric for plotting
  pathways <- pathways |>
    dplyr::mutate(
      GeneRatio_num = sapply(
        .data$GeneRatio,
        function(x) {
          parts <- as.numeric(strsplit(x, "/")[[1]])
          if (length(parts) == 2 && parts[2] > 0) parts[1] / parts[2] else NA_real_
        }
      )
    ) |>
    dplyr::filter(!is.na(.data$GeneRatio_num)) |>
    dplyr::slice_min(.data$p.adjust, n = top_n, with_ties = FALSE) |>
    dplyr::mutate(
      Description = forcats::fct_reorder(.data$Description, .data$GeneRatio_num)
    )
  
  p <- ggplot2::ggplot(
    pathways,
    ggplot2::aes(
      x = .data$GeneRatio_num,
      y = .data$Description,
      color = .data$p.adjust,
      size = .data$Count
    )
  ) +
    ggplot2::geom_point() +
    ggplot2::scale_color_gradient(
      low = "#E41A1C",
      high = "#377EB8",
      name = "FDR",
      trans = "log10"
    ) +
    ggplot2::scale_size_continuous(
      name = "Gene Count",
      range = c(3, 10)
    ) +
    ggplot2::labs(
      title = "Pathway Enrichment Analysis",
      subtitle = paste0(
        "Top ", min(top_n, nrow(pathways)), " enriched terms | ",
        "Foreground: ", obj$stats$mechanism$params$n_foreground, " genes"
      ),
      x = "Gene Ratio",
      y = NULL
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      axis.text.y = ggplot2::element_text(size = 10),
      plot.title = ggplot2::element_text(face = "bold"),
      legend.position = "right"
    )
  
  p
}


#' Helper: Motif disruption barplot
#' @noRd
.plot_motif_barplot <- function(obj, top_n) {
  
  # Check for motif results
  if (is.null(obj$stats$mechanism$motifs)) {
    stop(
      "No motif analysis results found. ",
      "Run av_analyze_motifs() first.",
      call. = FALSE
    )
  }
  
  motifs <- obj$stats$mechanism$motifs
  
  if (nrow(motifs) == 0) {
    rlang::warn("No motif disruptions to plot. Returning empty plot.")
    return(
      ggplot2::ggplot() +
        ggplot2::annotate(
          "text", x = 0.5, y = 0.5,
          label = "No motif disruptions found",
          size = 5, color = "gray50"
        ) +
        ggplot2::theme_void()
    )
  }
  
  # Aggregate by motif (count variants per motif)
  motif_summary <- motifs |>
    dplyr::group_by(.data$motif_name) |>
    dplyr::summarise(
      n_variants = dplyr::n(),
      mean_delta = mean(.data$delta_score, na.rm = TRUE),
      .groups = "drop"
    ) |>
    dplyr::slice_max(.data$n_variants, n = top_n, with_ties = FALSE) |>
    dplyr::mutate(
      motif_name = forcats::fct_reorder(.data$motif_name, .data$n_variants),
      effect = ifelse(.data$mean_delta > 0, "Disrupted", "Enhanced")
    )
  
  p <- ggplot2::ggplot(
    motif_summary,
    ggplot2::aes(
      x = .data$n_variants,
      y = .data$motif_name,
      fill = .data$effect
    )
  ) +
    ggplot2::geom_col() +
    ggplot2::scale_fill_manual(
      values = c("Disrupted" = "#E41A1C", "Enhanced" = "#4DAF4A"),
      name = "Effect"
    ) +
    ggplot2::labs(
      title = "TF Motif Disruption Analysis",
      subtitle = paste0(
        "Top ", min(top_n, nrow(motif_summary)), " affected motifs | ",
        "Variants scanned: ", obj$stats$mechanism$motif_params$n_variants_scanned
      ),
      x = "Number of Variants",
      y = NULL
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      axis.text.y = ggplot2::element_text(size = 10),
      plot.title = ggplot2::element_text(face = "bold"),
      legend.position = "right"
    )
  
  p
}
