# ===========================================================================
# Report Builder Engine (Phase A)
# ===========================================================================
# Declarative, YAML-based report specification system.
# Users compose reports from a registry of blocks; the rendering engine
# iterates over the spec and calls the corresponding av_* functions.
# ===========================================================================

# ---------------------------------------------------------------------------
# Block Registry
# ---------------------------------------------------------------------------

#' Report Block Registry
#'
#' Returns the canonical registry of all available report block types.
#' Each entry defines the block's type, backing function, label,
#' allowed parameters (with types and defaults), and required stats.
#'
#' @return A named list of block definitions.
#' @export
#' @examples
#' reg <- av_report_registry()
#' names(reg)
av_report_registry <- function() {
  list(

    # --- Section Headers & Text ---
    section_header = list(
      type = "section",
      function_name = NA_character_,
      label = "Section Header",
      params = list(
        title = list(type = "character", default = "Untitled Section"),
        level = list(type = "integer", default = 1L)
      ),
      requires_stats = character(0)
    ),

    text_markdown = list(
      type = "text",
      function_name = NA_character_,
      label = "Markdown Text Block",
      params = list(
        content = list(type = "character", default = "")
      ),
      requires_stats = character(0)
    ),

    # --- QC ---
    summary_qc = list(
      type = "table",
      function_name = "av_qc_summary",
      label = "QC Summary Table",
      params = list(),
      requires_stats = character(0)
    ),

    plot_qc_dist = list(
      type = "plot",
      function_name = "av_plot_qc_dist",
      label = "QC Score Distribution",
      params = list(
        type = list(type = "character", default = "histogram")
      ),
      requires_stats = character(0)
    ),

    # --- Distribution Plots ---
    plot_ridges = list(
      type = "plot",
      function_name = "av_plot_ridges",
      label = "Ridge Plot",
      params = list(
        abs_score  = list(type = "logical", default = TRUE),
        group_by   = list(type = "character", default = "modality"),
        filter_groups = list(type = "character", default = NULL)
      ),
      requires_stats = character(0)
    ),

    plot_ranking = list(
      type = "plot",
      function_name = "av_plot_ranking",
      label = "Ranking Boxplot",
      params = list(
        abs_score   = list(type = "logical", default = TRUE),
        group_by    = list(type = "character", default = "modality"),
        filter_groups = list(type = "character", default = NULL),
        orientation = list(type = "character", default = "horizontal"),
        add_jitter  = list(type = "logical", default = FALSE)
      ),
      requires_stats = character(0)
    ),

    plot_ecdf = list(
      type = "plot",
      function_name = "av_plot_ecdf",
      label = "Cumulative Distribution (ECDF)",
      params = list(
        abs_score     = list(type = "logical", default = TRUE),
        group_by      = list(type = "character", default = "modality"),
        filter_groups = list(type = "character", default = NULL)
      ),
      requires_stats = character(0)
    ),

    plot_directionality = list(
      type = "plot",
      function_name = "av_plot_directionality",
      label = "Effect Directionality",
      params = list(
        facet_by      = list(type = "character", default = "modality"),
        filter_groups = list(type = "character", default = NULL)
      ),
      requires_stats = character(0)
    ),

    plot_score_hybrid = list(
      type = "plot",
      function_name = "av_plot_score_hybrid",
      label = "Score Hybrid (Saturation) Plot",
      params = list(
        color_by          = list(type = "character", default = NULL),
        highlight_extreme  = list(type = "logical", default = TRUE),
        sat_threshold      = list(type = "numeric", default = 0.99)
      ),
      requires_stats = character(0)
    ),

    # --- Enrichment ---
    plot_volcano = list(
      type = "plot",
      function_name = "av_plot_volcano",
      label = "Enrichment Volcano Plot",
      params = list(
        label_top_n    = list(type = "integer", default = 15L),
        highlight      = list(type = "character", default = NULL),
        fdr_threshold  = list(type = "numeric", default = 0.05)
      ),
      requires_stats = "comparisons.enrichment"
    ),

    plot_enrichment_bar = list(
      type = "plot",
      function_name = "av_plot_enrichment_bar",
      label = "Enrichment Bar Chart",
      params = list(
        fdr_threshold = list(type = "numeric", default = 0.05),
        top_n         = list(type = "integer", default = 20L)
      ),
      requires_stats = "comparisons.enrichment"
    ),

    table_enrichment = list(
      type = "table",
      function_name = ".render_enrichment_table",
      label = "Enrichment Statistics Table",
      params = list(),
      requires_stats = "comparisons.enrichment"
    ),

    # --- Genomic ---
    plot_interval = list(
      type = "plot",
      function_name = "av_plot_interval",
      label = "Genome Browser View (Interval)",
      params = list(
        show_genes = list(type = "logical", default = TRUE)
      ),
      requires_stats = character(0)
    ),

    plot_locus = list(
      type = "plot",
      function_name = "av_plot_locus",
      label = "Locus Zoom Plot",
      params = list(
        gene_name = list(type = "character", default = NULL),
        flank_bp  = list(type = "numeric", default = 0),
        color_by  = list(type = "character", default = "modality")
      ),
      requires_stats = character(0)
    ),

    # --- Annotation ---
    plot_annotation_region = list(
      type = "plot",
      function_name = "av_plot_annotation",
      label = "Region Type Distribution",
      params = list(
        type = list(type = "character", default = "region")
      ),
      requires_stats = character(0)
    ),

    plot_annotation_tss = list(
      type = "plot",
      function_name = "av_plot_annotation",
      label = "TSS Distance Distribution",
      params = list(
        type = list(type = "character", default = "tss")
      ),
      requires_stats = character(0)
    ),

    plot_annotation_custom = list(
      type = "plot",
      function_name = "av_plot_annotation",
      label = "Custom Region Overlaps",
      params = list(
        type = list(type = "character", default = "custom")
      ),
      requires_stats = character(0)
    ),

    # --- Gene Analysis ---
    table_gene_impact = list(
      type = "table",
      function_name = "av_aggregate_genes",
      label = "Gene Impact Table",
      params = list(
        method    = list(type = "character", default = "max"),
        threshold = list(type = "numeric", default = 0.5)
      ),
      requires_stats = character(0)
    ),

    plot_gene_vs_background = list(
      type = "plot",
      function_name = "av_plot_gene_vs_background",
      label = "Gene vs Background Density",
      params = list(
        gene_name = list(type = "character", default = NULL),
        abs_score = list(type = "logical", default = TRUE),
        threshold = list(type = "numeric", default = 0.5)
      ),
      requires_stats = character(0)
    ),

    # --- Comparison ---
    plot_comparison = list(
      type = "plot",
      function_name = "av_plot_comparison",
      label = "Group Comparison Plot",
      params = list(
        label_top_n     = list(type = "integer", default = 10L),
        plot_type       = list(type = "character", default = "boxplot"),
        sig_threshold   = list(type = "numeric", default = 0.05),
        comparison_name = list(type = "character", default = NULL)
      ),
      requires_stats = character(0)
    ),

    # --- Prioritization ---
    plot_prioritization = list(
      type = "plot",
      function_name = "av_plot_prioritization",
      label = "Region Prioritization (Violin/ECDF)",
      params = list(
        region_col  = list(type = "character", default = NULL),
        plot_type   = list(type = "character", default = "violin"),
        abs_score   = list(type = "logical", default = TRUE),
        show_pvalue = list(type = "logical", default = TRUE)
      ),
      requires_stats = character(0)
    ),

    # --- Data Tables ---
    table_variant_data = list(
      type = "table",
      function_name = ".render_variant_table",
      label = "Interactive Variant Table",
      params = list(
        columns   = list(type = "character", default = NULL),
        max_rows  = list(type = "integer", default = 500L)
      ),
      requires_stats = character(0)
    ),

    # --- Gene Deep-Dive (composite block) ---
    gene_deep_dive = list(
      type = "composite",
      function_name = ".render_gene_deep_dive",
      label = "Gene Deep-Dive (Top N Genes)",
      params = list(
        top_n_genes = list(type = "integer", default = 5L),
        method      = list(type = "character", default = "mean")
      ),
      requires_stats = character(0)
    )
  )
}


# ---------------------------------------------------------------------------
# AlphaVarReportSpec class
# ---------------------------------------------------------------------------

#' Create a new AlphaVarReportSpec
#'
#' @param title Report title.
#' @param blocks A list of block definitions. Each block is a named list
#'   with at minimum `block_id` (a key from `av_report_registry()`).
#' @return An object of class \code{AlphaVarReportSpec}.
#' @noRd
new_report_spec <- function(title = "AlphaGenome Variant Analysis Report", blocks = list()) {
  spec <- list(
    title  = title,
    blocks = blocks
  )
  class(spec) <- c("AlphaVarReportSpec", "list")
  spec
}


#' Validate an AlphaVarReportSpec
#'
#' Checks that every block in the spec references a valid registry entry
#' and that required parameters are properly typed.
#'
#' @param spec An object to validate.
#' @return \code{TRUE} invisibly on success; throws an error on failure.
#' @export
#' @examples
#' spec <- av_report_template_default()
#' validate_report_spec(spec)
validate_report_spec <- function(spec) {
  if (!inherits(spec, "AlphaVarReportSpec")) {
    rlang::abort("Object is not an `AlphaVarReportSpec`.")
  }

  if (!is.character(spec$title) || length(spec$title) != 1L) {
    rlang::abort("`spec$title` must be a single character string.")
  }

  if (!is.list(spec$blocks)) {
    rlang::abort("`spec$blocks` must be a list.")
  }

  registry <- av_report_registry()
  valid_ids <- names(registry)

  for (i in seq_along(spec$blocks)) {
    blk <- spec$blocks[[i]]

    if (is.null(blk$block_id)) {
      rlang::abort(paste0("Block ", i, " is missing `block_id`."))
    }

    if (!blk$block_id %in% valid_ids) {
      rlang::abort(paste0(
        "Block ", i, ": `block_id` '", blk$block_id,
        "' is not in the registry. Available: ",
        paste(valid_ids, collapse = ", ")
      ))
    }

    # Validate params are a list (or NULL)
    if (!is.null(blk$params) && !is.list(blk$params)) {
      rlang::abort(paste0(
        "Block ", i, " ('", blk$block_id, "'): `params` must be a list or NULL."
      ))
    }
  }

  invisible(TRUE)
}


#' Print an AlphaVarReportSpec
#'
#' @param x An \code{AlphaVarReportSpec} object.
#' @param ... Additional arguments (ignored).
#' @return The object invisibly.
#' @export
print.AlphaVarReportSpec <- function(x, ...) {
  registry <- av_report_registry()

  cat("=== AlphaVarReportSpec ===\n")
  cat("Title:", x$title, "\n")
  cat("Blocks:", length(x$blocks), "\n\n")

  for (i in seq_along(x$blocks)) {
    blk <- x$blocks[[i]]
    reg_entry <- registry[[blk$block_id]]
    type_str <- if (!is.null(reg_entry)) reg_entry$type else "?"
    label_str <- if (!is.null(reg_entry)) reg_entry$label else blk$block_id

    cat(sprintf("  [%d] %-12s %s", i, paste0("[", type_str, "]"), label_str))

    if (!is.null(blk$title)) {
      cat(paste0(' -- "', blk$title, '"'))
    }
    cat("\n")
  }

  invisible(x)
}


# ---------------------------------------------------------------------------
# Console API
# ---------------------------------------------------------------------------

#' Default Report Template
#'
#' Returns an \code{AlphaVarReportSpec} that mirrors the structure of the
#' original static \code{report_master.Rmd}.
#'
#' @return An \code{AlphaVarReportSpec} object.
#' @export
#' @examples
#' spec <- av_report_template_default()
#' spec
av_report_template_default <- function() {
  new_report_spec(
    title = "AlphaGenome Variant Analysis Report",
    blocks = list(
      # --- 1. Executive Summary (QC) ---
      list(block_id = "section_header",
           params = list(title = "Executive Summary (QC)", level = 1L)),
      list(block_id = "text_markdown",
           params = list(content = paste0(
             'Summary of the imported dataset. Note that "Number of Entries" ',
             'refers to the total count of scored rows (variant-assay combinations), ',
             'not unique genomic variants.'
           ))),
      list(block_id = "summary_qc"),
      list(block_id = "plot_qc_dist",
           params = list(type = "histogram")),

      # --- 2. Scored Genomic Interval ---
      list(block_id = "section_header",
           params = list(title = "Scored Genomic Interval", level = 1L)),
      list(block_id = "text_markdown",
           params = list(content = paste0(
             "UCSC-style visualization of the genomic region analyzed by ",
             "AlphaGenome, showing gene transcripts and variant positions."
           ))),
      list(block_id = "plot_interval"),

      # --- 3. Global Score Distributions ---
      list(block_id = "section_header",
           params = list(title = "Global Score Distributions", level = 1L)),
      list(block_id = "plot_ecdf",
           params = list(abs_score = TRUE)),
      list(block_id = "plot_directionality",
           params = list(facet_by = "modality")),
      list(block_id = "plot_ridges"),

      # --- 4. Gene Deep-Dive ---
      list(block_id = "section_header",
           params = list(title = "Gene Deep-Dive", level = 1L)),
      list(block_id = "gene_deep_dive",
           params = list(top_n_genes = 5L, method = "mean")),

      # --- 5. Statistical Enrichment ---
      list(block_id = "section_header",
           params = list(title = "Statistical Enrichment", level = 1L)),
      list(block_id = "table_enrichment"),
      list(block_id = "plot_enrichment_bar"),
      list(block_id = "plot_volcano",
           params = list(label_top_n = 15L)),

      # --- 6. Gene Impact Analysis ---
      list(block_id = "section_header",
           params = list(title = "Gene Impact Analysis", level = 1L)),
      list(block_id = "table_gene_impact",
           params = list(method = "max")),

      # --- 7. Interactive Variant Table ---
      list(block_id = "section_header",
           params = list(title = "Interactive Variant Table", level = 1L)),
      list(block_id = "table_variant_data",
           params = list(max_rows = 500L))
    )
  )
}


#' Add a Block to a Report Spec
#'
#' Appends a new block to an existing \code{AlphaVarReportSpec}.
#'
#' @param spec An \code{AlphaVarReportSpec}.
#' @param block_id A key from \code{av_report_registry()}.
#' @param params A named list of parameter overrides. Defaults from the
#'   registry are used for any unspecified parameter.
#' @param title Optional custom title for this block instance.
#' @param position Integer position to insert at. \code{NULL} (default)
#'   appends to the end.
#' @return The updated \code{AlphaVarReportSpec}.
#' @export
#' @examples
#' spec <- av_report_template_default()
#' spec <- av_report_add_block(spec, "plot_ridges",
#'   params = list(group_by = "biosample_type"))
av_report_add_block <- function(spec, block_id, params = list(), title = NULL, position = NULL) {
  if (!inherits(spec, "AlphaVarReportSpec")) {
    rlang::abort("Input must be an `AlphaVarReportSpec`.")
  }

  registry <- av_report_registry()
  if (!block_id %in% names(registry)) {
    rlang::abort(paste0(
      "Unknown block_id '", block_id,
      "'. Available: ", paste(names(registry), collapse = ", ")
    ))
  }

  new_block <- list(
    block_id = block_id,
    params   = params
  )
  if (!is.null(title)) {
    new_block$title <- title
  }

  if (is.null(position)) {
    spec$blocks <- c(spec$blocks, list(new_block))
  } else {
    pos <- as.integer(position)
    n <- length(spec$blocks)
    if (pos < 1L || pos > n + 1L) {
      rlang::abort(paste0(
        "`position` must be between 1 and ", n + 1L,
        " (current block count: ", n, ")."
      ))
    }
    before <- if (pos > 1L) spec$blocks[seq_len(pos - 1L)] else list()
    after  <- if (pos <= n) spec$blocks[pos:n] else list()
    spec$blocks <- c(before, list(new_block), after)
  }

  spec
}


#' Remove a Block from a Report Spec
#'
#' Removes a block at the given position.
#'
#' @param spec An \code{AlphaVarReportSpec}.
#' @param position Integer index of the block to remove.
#' @return The updated \code{AlphaVarReportSpec}.
#' @export
#' @examples
#' spec <- av_report_template_default()
#' spec <- av_report_remove_block(spec, 1)
av_report_remove_block <- function(spec, position) {
  if (!inherits(spec, "AlphaVarReportSpec")) {
    rlang::abort("Input must be an `AlphaVarReportSpec`.")
  }

  pos <- as.integer(position)
  n <- length(spec$blocks)
  if (pos < 1L || pos > n) {
    rlang::abort(paste0(
      "`position` must be between 1 and ", n, "."
    ))
  }

  spec$blocks <- spec$blocks[-pos]
  spec
}


#' Save a Report Template to YAML
#'
#' Exports an \code{AlphaVarReportSpec} to a YAML file for sharing or
#' version control.
#'
#' @param spec An \code{AlphaVarReportSpec}.
#' @param file Path to the output YAML file.
#' @return The file path invisibly.
#' @export
#' @examples
#' \dontrun{
#' spec <- av_report_template_default()
#' av_report_save_template(spec, "my_template.yaml")
#' }
av_report_save_template <- function(spec, file) {
  validate_report_spec(spec)

  # Convert to plain list for serialization (strip class)
  plain <- unclass(spec)

  yaml::write_yaml(plain, file)

  invisible(file)
}


#' Load a Report Template from YAML
#'
#' Imports a YAML file and validates it against the block registry.
#'
#' @param file Path to a YAML file.
#' @return An \code{AlphaVarReportSpec} object.
#' @export
#' @examples
#' \dontrun{
#' spec <- av_report_load_template("my_template.yaml")
#' }
av_report_load_template <- function(file) {
  if (!file.exists(file)) {
    rlang::abort(paste0("File not found: ", file))
  }

  raw <- yaml::read_yaml(file)

  # Reconstruct class
  spec <- new_report_spec(
    title  = raw$title %||% "Untitled Report",
    blocks = raw$blocks %||% list()
  )

  # Validate against registry
  validate_report_spec(spec)

  spec
}


# ---------------------------------------------------------------------------
# Internal: Render helpers for the modular Rmd engine
# ---------------------------------------------------------------------------

#' Check that required stats exist in an AlphaVarSet
#'
#' @param obj An \code{AlphaVarSet}.
#' @param block_id The block identifier (for error messages).
#' @param requires_stats Character vector of dot-separated stat paths
#'   (e.g., \code{"comparisons.enrichment"}).
#' @return \code{TRUE} invisibly if all stats present; throws error otherwise.
#' @noRd
.check_required_stats <- function(obj, block_id, requires_stats) {
  if (length(requires_stats) == 0L) return(invisible(TRUE))

  for (path in requires_stats) {
    parts <- strsplit(path, ".", fixed = TRUE)[[1L]]
    current <- obj$stats
    for (p in parts) {
      current <- current[[p]]
      if (is.null(current)) {
        rlang::abort(paste0(
          "Block '", block_id, "' requires `obj$stats$",
          gsub("\\.", "$", path),
          "`, but it is missing. ",
          "Please run the appropriate av_* function first."
        ))
      }
    }
  }
  invisible(TRUE)
}


#' Generate an Rmd chunk string for a single block
#'
#' @param block A single block list from the spec.
#' @param block_index Integer index (for unique chunk labels).
#' @param registry The full registry (from \code{av_report_registry()}).
#' @return A character string of raw Rmd content.
#' @noRd
.render_block_rmd <- function(block, block_index, registry) {
  bid <- block$block_id
  reg <- registry[[bid]]
  block_params <- block$params %||% list()

  # Merge with defaults from registry
  for (pname in names(reg$params)) {
    if (!pname %in% names(block_params)) {
      block_params[[pname]] <- reg$params[[pname]]$default
    }
  }

  # --- Section Header ---
  if (bid == "section_header") {
    hdr_title <- block_params$title %||% "Untitled"
    hdr_level <- block_params$level %||% 1L
    hashes <- paste(rep("#", hdr_level), collapse = "")
    custom_title <- block$title
    display_title <- if (!is.null(custom_title)) custom_title else hdr_title
    return(paste0("\n", hashes, " ", display_title, "\n\n"))
  }

  # --- Markdown Text ---
  if (bid == "text_markdown") {
    content <- block_params$content %||% ""
    return(paste0("\n", content, "\n\n"))
  }

  # --- Plot / Table / Composite blocks ---
  chunk_label <- paste0("block_", block_index, "_", bid)

  # Build function call string
  fn_name <- reg$function_name

  # Determine fig dimensions
  fig_height <- if (reg$type == "plot") "6" else NULL
  fig_width  <- if (reg$type == "plot") "10" else NULL

  # Build chunk options
  opts <- paste0("```{r ", chunk_label, ", echo=FALSE, warning=FALSE, message=FALSE")
  if (!is.null(fig_height)) {
    opts <- paste0(opts, ", fig.height=", fig_height, ", fig.width=", fig_width)
  }
  opts <- paste0(opts, "}")

  # Build title line
  title_line <- ""
  if (!is.null(block$title)) {
    title_line <- paste0("\n**", block$title, "**\n\n")
  }

  # Special handling for internal render functions
  if (fn_name == ".render_enrichment_table") {
    code <- .build_enrichment_table_code()
  } else if (fn_name == ".render_variant_table") {
    code <- .build_variant_table_code(block_params)
  } else if (fn_name == ".render_gene_deep_dive") {
    return(.build_gene_deep_dive_rmd(block_params, block_index))
  } else {
    code <- .build_function_call_code(fn_name, block_params, reg$type)
  }

  paste0(title_line, opts, "\n", code, "\n```\n\n")
}


#' Build a standard function call code string
#' @noRd
.build_function_call_code <- function(fn_name, params, block_type) {
  # Filter out NULL params
  non_null_params <- Filter(Negate(is.null), params)

  # Build argument string
  args_str <- ""
  if (length(non_null_params) > 0L) {
    arg_parts <- vapply(names(non_null_params), function(pname) {
      val <- non_null_params[[pname]]
      paste0(pname, " = ", deparse(val))
    }, character(1))
    args_str <- paste(", ", paste(arg_parts, collapse = ", "))
  }

  call_str <- paste0("result <- ", fn_name, "(params$obj", args_str, ")")

  # For tables, wrap in DT or kable
  if (block_type == "table") {
    paste0(call_str, "\n",
           "if (inherits(result, 'data.frame')) {\n",
           "  DT::datatable(result, options = list(pageLength = 15, scrollX = TRUE))\n",
           "} else if (inherits(result, 'AlphaVarQC')) {\n",
           "  DT::datatable(result$overview, options = list(pageLength = 15, scrollX = TRUE))\n",
           "} else {\n",
           "  result\n",
           "}\n")
  } else {
    paste0(call_str, "\n")
  }
}


#' Build the enrichment table code block
#' @noRd
.build_enrichment_table_code <- function() {
  paste0(
    'res <- params$obj$stats$comparisons[["enrichment"]]$fisher_tidy\n',
    'DT::datatable(\n',
    '  res,\n',
    '  filter = "top",\n',
    '  caption = "Enrichment Statistics (Fisher\'s Exact Test, BH-adjusted)",\n',
    '  options = list(pageLength = 15)\n',
    ')\n'
  )
}


#' Build the variant table code block
#' @noRd
.build_variant_table_code <- function(params) {
  columns <- params$columns
  max_rows <- params$max_rows %||% 500L

  if (is.null(columns)) {
    col_code <- paste0(
      'display_cols <- intersect(\n',
      '  c("variant_id", "gene", "coords", "score", "modality",\n',
      '    "biosample_type", "tissue", "biosample_name"),\n',
      '  names(params$obj$data)\n',
      ')\n'
    )
  } else {
    col_code <- paste0(
      'display_cols <- intersect(\n',
      '  ', deparse(columns), ',\n',
      '  names(params$obj$data)\n',
      ')\n'
    )
  }

  paste0(
    col_code,
    'variant_display <- params$obj$data |>\n',
    '  dplyr::select(dplyr::all_of(display_cols)) |>\n',
    '  dplyr::arrange(dplyr::desc(abs(score))) |>\n',
    '  head(', max_rows, ')\n',
    'DT::datatable(\n',
    '  variant_display,\n',
    '  filter = "top",\n',
    '  options = list(pageLength = 25, scrollX = TRUE)\n',
    ')\n'
  )
}


#' Build the gene deep-dive composite Rmd
#' @noRd
.build_gene_deep_dive_rmd <- function(params, block_index) {
  top_n <- params$top_n_genes %||% 5L
  method <- params$method %||% "mean"

  setup_chunk <- paste0(
    '```{r gene_dd_setup_', block_index, ', echo=FALSE, warning=FALSE, message=FALSE}\n',
    'top_genes_df <- av_aggregate_genes(params$obj, method = "', method, '") |>\n',
    '  head(', top_n, ')\n',
    'top_gene_names <- top_genes_df$gene\n',
    '```\n\n'
  )

  loop_chunk <- paste0(
    '```{r gene_dd_loop_', block_index, ', results="asis", echo=FALSE, warning=FALSE, message=FALSE, fig.width=10, fig.height=5}\n',
    'for (i in seq_along(top_gene_names)) {\n',
    '  current_gene <- top_gene_names[i]\n',
    '  gene_stats <- top_genes_df |> dplyr::filter(gene == current_gene)\n',
    '  cat(paste0("\\n## ", i, ". ", current_gene, "\\n\\n"))\n',
    '  cat(paste0("**Mean Absolute Score:** ", round(gene_stats$gene_score, 3),\n',
    '             " | **N Entries:** ", gene_stats$n_variants, "\\n\\n"))\n',
    '  gene_subset <- tryCatch(\n',
    '    av_subset(params$obj, gene == current_gene,\n',
    '             .description = paste("Gene:", current_gene)),\n',
    '    error = function(e) NULL\n',
    '  )\n',
    '  if (is.null(gene_subset) || nrow(gene_subset$data) == 0) {\n',
    '    cat("*No data available for this gene.*\\n\\n")\n',
    '    next\n',
    '  }\n',
    '  p_box <- av_plot_ranking(gene_subset,\n',
    '    group_by = "modality", orientation = "horizontal", add_jitter = TRUE)\n',
    '  print(p_box)\n',
    '  cat("\\n\\n")\n',
    '  variant_table <- gene_subset$data |>\n',
    '    dplyr::select(dplyr::any_of(c("variant_id", "coords", "score", "modality"))) |>\n',
    '    dplyr::arrange(dplyr::desc(abs(score))) |>\n',
    '    head(20)\n',
    '  print(knitr::kable(variant_table, digits = 3,\n',
    '    caption = paste("Top 20 variants in", current_gene)))\n',
    '  cat("\\n\\n---\\n\\n")\n',
    '}\n',
    '```\n\n'
  )

  paste0(setup_chunk, loop_chunk)
}
