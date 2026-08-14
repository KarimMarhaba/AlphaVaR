#' Report Block Registry
#'
#' Returns the canonical registry of all available report block types.
#' Each entry defines the block's type, backing function, label,
#' allowed parameters (with types and defaults), and required stats.
#'
#' Three optional fields steer the render loop in `report_modular.Rmd`:
#' `requires_cols` lists the data columns a block cannot render without,
#' `compute_params` names parameters that configure the auto-computation of
#' `requires_stats` but are not arguments of the backing function, and both
#' `requires_stats` and `requires_cols` may carry `<param>` placeholders that
#' resolve against the block's own parameters (so a block over
#' `group_by = "biosample_name"` requires that column and its own stats slot).
#'
#' A parameter entry may carry `required = TRUE`. Those parameters have no
#' defensible default: either the backing function declares no default
#' (`av_plot_locus(gene_name)`, `av_plot_target(target_col)`), or its default
#' is meaningless in report context (`av_plot_target(target_value = TRUE)`
#' against a gene column, `av_plot_comparison(comparison_name = NULL)`, which
#' silently takes the first entry of `$stats$comparisons` and lands on the
#' Fisher `enrichment` entry, whose schema it cannot plot). Blocks with an
#' unset required parameter are rejected before rendering instead of aborting
#' the report mid-render.
#'
#' @return A named list of block definitions.
#' @export
#' @examples
#' reg <- av_report_registry()
#' names(reg)
av_report_registry <- function() {
  list(

    # layout blocks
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

    # QC blocks
    summary_qc = list(
      type = "table",
      function_name = "av_overview_summary",
      label = "QC Summary Table",
      params = list(),
      requires_stats = character(0)
    ),

    # score distributions
    plot_ridges = list(
      type = "plot",
      function_name = "av_plot_distribution",
      label = "Ridge Plot",
      params = list(
        style      = list(type = "character", default = "ridges"),
        abs_score  = list(type = "logical", default = TRUE),
        group_by   = list(type = "character", default = "output_type"),
        filter_groups = list(type = "character", default = NULL)
      ),
      requires_stats = character(0),
      requires_cols = "<group_by>"
    ),

    plot_ranking = list(
      type = "plot",
      function_name = "av_plot_distribution",
      label = "Ranking Boxplot",
      params = list(
        style       = list(type = "character", default = "boxplots"),
        abs_score   = list(type = "logical", default = TRUE),
        group_by    = list(type = "character", default = "output_type"),
        filter_groups = list(type = "character", default = NULL),
        orientation = list(type = "character", default = "horizontal"),
        add_jitter  = list(type = "logical", default = FALSE)
      ),
      requires_stats = character(0),
      requires_cols = "<group_by>"
    ),

    plot_ecdf = list(
      type = "plot",
      function_name = "av_plot_distribution",
      label = "Cumulative Distribution (ECDF)",
      params = list(
        style         = list(type = "character", default = "ecdf"),
        abs_score     = list(type = "logical", default = TRUE),
        group_by      = list(type = "character", default = "output_type"),
        filter_groups = list(type = "character", default = NULL)
      ),
      requires_stats = character(0),
      requires_cols = "<group_by>"
    ),

    plot_directionality = list(
      type = "plot",
      function_name = "av_plot_distribution",
      label = "Effect Directionality",
      params = list(
        style         = list(type = "character", default = "directionality"),
        group_by      = list(type = "character", default = "output_type"),
        filter_groups = list(type = "character", default = NULL)
      ),
      requires_stats = character(0),
      requires_cols = "<group_by>"
    ),

    plot_score_hybrid = list(
      type = "plot",
      function_name = "av_plot_distribution",
      label = "Score Calibration (Raw vs Quantile)",
      params = list(
        style = list(type = "character", default = "calibration")
      ),
      requires_stats = character(0)
    ),

    # enrichment
    # group_by is compute-only: it selects the column the Fisher test runs over
    # and thereby which slot `key` addresses, but av_plot_enrichment() uses its
    # own group_by for the threshold scan only.
    plot_volcano = list(
      type = "plot",
      function_name = "av_plot_enrichment",
      label = "Enrichment Volcano Plot",
      params = list(
        style          = list(type = "character", default = "volcano"),
        label_top_n    = list(type = "integer", default = 15L),
        highlight      = list(type = "character", default = NULL),
        fdr_threshold  = list(type = "numeric", default = 0.05),
        key            = list(type = "character", default = "enrichment"),
        group_by       = list(type = "character", default = "output_type")
      ),
      requires_stats = "comparisons.<key>",
      requires_cols = "<group_by>",
      compute_params = "group_by"
    ),

    plot_enrichment_bar = list(
      type = "plot",
      function_name = "av_plot_enrichment",
      label = "Enrichment Bar Chart",
      params = list(
        style         = list(type = "character", default = "bar"),
        fdr_threshold = list(type = "numeric", default = 0.05),
        top_n         = list(type = "integer", default = 20L),
        key           = list(type = "character", default = "enrichment"),
        group_by      = list(type = "character", default = "output_type")
      ),
      requires_stats = "comparisons.<key>",
      requires_cols = "<group_by>",
      compute_params = "group_by"
    ),

    table_enrichment = list(
      type = "table",
      function_name = ".render_enrichment_table",
      label = "Enrichment Statistics Table",
      params = list(
        key      = list(type = "character", default = "enrichment"),
        group_by = list(type = "character", default = "output_type")
      ),
      requires_stats = "comparisons.<key>",
      requires_cols = "<group_by>",
      compute_params = "group_by"
    ),

    # genomic browser
    plot_interval = list(
      type = "plot",
      function_name = "av_plot_interval",
      label = "Genome Browser View (Interval)",
      params = list(
        show_all_transcripts = list(type = "logical", default = FALSE)
      ),
      requires_stats = character(0)
    ),

    plot_locus = list(
      type = "plot",
      function_name = "av_plot_locus",
      label = "Locus Zoom Plot",
      params = list(
        gene_name = list(type = "character", default = NULL, required = TRUE),
        flank_bp  = list(type = "numeric", default = 0),
        color_by  = list(type = "character", default = "output_type")
      ),
      requires_stats = character(0),
      requires_cols = c("gene_name", "<color_by>")
    ),

    # annotation overlays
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

    # gene-level
    table_gene_impact = list(
      type = "table",
      function_name = "av_element_summary",
      label = "Gene Impact Table",
      params = list(
        element    = list(type = "character", default = "gene_name"),
        tests      = list(type = "character", default = "enrichment"),
        # Only consulted when "specificity" is among `tests`; av_element_summary()
        # warns and skips the block otherwise.
        specificity_across = list(type = "character", default = NULL),
        # NULL keeps av_element_summary() on its own hit threshold (0.95 for
        # quantile_score), so this table and the in-app gene leaderboard report
        # the same Fisher numbers. At 0.5 they disagreed: q = 4.2e-04 here
        # against q = 1 there, for the same genes.
        threshold  = list(type = "numeric", default = NULL),
        fdr_cutoff = list(type = "numeric", default = 0.05)
      ),
      requires_stats = character(0),
      requires_cols = c("<element>", "<specificity_across>")
    ),

    plot_gene_vs_background = list(
      type = "plot",
      function_name = "av_plot_target",
      label = "Gene vs Background Density",
      params = list(
        target_col   = list(type = "character", default = "gene_name"),
        # av_plot_target() falls back to target_value = TRUE, which builds the
        # lookup key "gene_name=TRUE". No such comparison can exist, so the
        # block needs the gene named explicitly.
        target_value = list(type = "character", default = NULL, required = TRUE),
        style        = list(type = "character", default = "density")
      ),
      requires_stats = "comparisons",
      requires_cols = "<target_col>"
    ),

    # group comparison
    plot_comparison = list(
      type = "plot",
      function_name = "av_plot_comparison",
      label = "Group Comparison Plot",
      params = list(
        label_top_n     = list(type = "integer", default = 10L),
        style           = list(type = "character", default = "effect_size"),
        sig_threshold   = list(type = "numeric", default = 0.05),
        # Unset, av_plot_comparison() takes names($stats$comparisons)[1]. With
        # enrichment auto-computed that is the Fisher entry, which carries
        # fisher_tidy instead of results_tidy and cannot be plotted here.
        comparison_name = list(type = "character", default = NULL, required = TRUE)
      ),
      requires_stats = "comparisons"
    ),

    # prioritization / target tests
    plot_prioritization = list(
      type = "plot",
      function_name = "av_plot_target",
      label = "Region Prioritization (Violin/ECDF)",
      params = list(
        target_col  = list(type = "character", default = NULL, required = TRUE),
        # Ignored for a logical target_col (key "<col>_vs_rest"). Without it the
        # block cannot address a categorical column, whose key is "<col>=<value>".
        target_value = list(type = "character", default = NULL),
        style       = list(type = "character", default = "violin"),
        abs_score   = list(type = "logical", default = TRUE),
        show_pvalue = list(type = "logical", default = TRUE)
      ),
      requires_stats = "comparisons",
      requires_cols = "<target_col>"
    ),

    plot_target_vs_background = list(
      type = "plot",
      function_name = "av_plot_target",
      label = "Target vs Background (Generic)",
      params = list(
        target_col   = list(type = "character", default = NULL, required = TRUE),
        target_value = list(type = "character", default = "TRUE"),
        style        = list(type = "character", default = "violin"),
        abs_score    = list(type = "logical", default = TRUE),
        show_pvalue  = list(type = "logical", default = TRUE)
      ),
      requires_stats = "comparisons",
      requires_cols = "<target_col>"
    ),

    plot_threshold_scan = list(
      type = "plot",
      function_name = "av_plot_enrichment",
      label = "Threshold-Scan Sensitivity",
      params = list(
        style      = list(type = "character", default = "threshold_scan"),
        thresholds = list(type = "numeric", default = NULL),
        group_by   = list(type = "character", default = "output_type"),
        scan_top_n = list(type = "integer", default = NULL)
      ),
      requires_stats = character(0),
      requires_cols = "<group_by>"
    ),

    # variant table
    table_variant_data = list(
      type = "table",
      function_name = ".render_variant_table",
      label = "Variant Table",
      params = list(
        columns   = list(type = "character", default = NULL),
        max_rows  = list(type = "integer", default = 500L)
      ),
      requires_stats = character(0)
    ),

    # specificity (Tau)
    # `per` is compute-only: av_calc_specificity() keys its result by `across`
    # alone and writes the unit column first, which is what the plot reads back.
    plot_specificity_tau = list(
      type = "plot",
      function_name = "av_plot_specificity",
      label = "Specificity (Tau) per Unit",
      params = list(
        style       = list(type = "character", default = "tau"),
        across      = list(type = "character", default = "biosample_name"),
        per         = list(type = "character", default = "variant_id"),
        top_n       = list(type = "integer", default = 20L),
        orientation = list(type = "character", default = "horizontal")
      ),
      requires_stats = "specificity.<across>",
      requires_cols = c("<per>", "<across>"),
      compute_params = "per"
    ),

    plot_specificity_top_element = list(
      type = "plot",
      function_name = "av_plot_specificity",
      label = "Dominant Element per Unit",
      params = list(
        style       = list(type = "character", default = "top_element"),
        across      = list(type = "character", default = "biosample_name"),
        per         = list(type = "character", default = "variant_id"),
        top_n       = list(type = "integer", default = 20L),
        orientation = list(type = "character", default = "horizontal")
      ),
      requires_stats = "specificity.<across>",
      requires_cols = c("<per>", "<across>"),
      compute_params = "per"
    ),

    # target genes (V2G)
    table_targets = list(
      type = "table",
      function_name = ".render_targets_table",
      label = "Target Gene Assignment Table",
      params = list(
        max_rows = list(type = "integer", default = 100L)
      ),
      requires_stats = "targets.variant_id"
    ),

    # composite: gene deep-dive
    gene_deep_dive = list(
      type = "composite",
      function_name = ".render_gene_deep_dive",
      label = "Per-Gene Detail (Top N Genes)",
      params = list(
        top_n_genes = list(type = "integer", default = 5L),
        method      = list(type = "character", default = "mean")
      ),
      requires_stats = character(0),
      requires_cols = "gene_name"
    )
  )
}


#' Create a new AlphaVarReportSpec
#'
#' @param title Report title.
#' @param blocks A list of block definitions. Each block is a named list
#'   with at minimum `block_id` (a key from `av_report_registry()`).
#' @param auto_compute Logical. If `TRUE`, the modular engine calls
#'   `.ensure_block_stats()` per block instead of hard-erroring on missing
#'   stats. Default `FALSE` (hard-error contract for user-built specs).
#' @return An object of class \code{AlphaVarReportSpec}.
#' @noRd
new_report_spec <- function(title = "AlphaGenome Variant Analysis Report",
                            blocks = list(),
                            auto_compute = FALSE) {
  spec <- list(
    title        = title,
    blocks       = blocks,
    auto_compute = auto_compute
  )
  class(spec) <- c("AlphaVarReportSpec", "list")
  spec
}


#' Parameters a block cannot be rendered without
#'
#' @param block_id A registry key.
#' @param registry The full registry.
#' @return Character vector of parameter names flagged \code{required}.
#' @noRd
.required_block_params <- function(block_id, registry) {
  reg_params <- registry[[block_id]]$params
  if (length(reg_params) == 0L) return(character(0))
  flagged <- vapply(reg_params, function(p) isTRUE(p$required), logical(1))
  names(reg_params)[flagged]
}


#' Names of required parameters left unset in a block
#'
#' @param block A single block list from the spec.
#' @param registry The full registry.
#' @return Character vector of unset required parameter names.
#' @noRd
.unset_required_params <- function(block, registry) {
  req <- .required_block_params(block$block_id, registry)
  if (length(req) == 0L) return(character(0))
  supplied <- Filter(Negate(is.null), block$params %||% list())
  setdiff(req, names(supplied))
}


#' Message for a block whose required parameters are unset
#'
#' @param block_id A registry key.
#' @param missing Character vector of unset required parameter names.
#' @param registry The full registry.
#' @return A single character string.
#' @noRd
.msg_unset_required <- function(block_id, missing, registry) {
  fn <- registry[[block_id]]$function_name
  paste0(
    "Block '", block_id, "': required param",
    if (length(missing) > 1L) "s " else " ",
    paste0("'", missing, "'", collapse = ", "),
    " not set. ", fn, "() has no usable default for ",
    if (length(missing) > 1L) "them" else "it",
    ", so the block would abort the render. Set ",
    if (length(missing) > 1L) "them" else "it",
    " with: av_report_add_block(spec, \"", block_id, "\", params = list(",
    paste0(missing, " = <value>", collapse = ", "), "))"
  )
}


#' Validate an AlphaVarReportSpec
#'
#' Checks that every block in the spec references a valid registry entry,
#' that its parameters are known and properly typed, and that every
#' parameter flagged \code{required} in the registry carries a value.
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

    if (!is.null(blk$params) && !is.list(blk$params)) {
      rlang::abort(paste0(
        "Block ", i, " ('", blk$block_id, "'): `params` must be a list or NULL."
      ))
    }

    if (!is.null(blk$params)) {
      reg_params <- registry[[blk$block_id]]$params
      for (pname in names(blk$params)) {
        if (!pname %in% names(reg_params)) {
          rlang::abort(paste0(
            "Block ", i, " ('", blk$block_id, "'): unknown param '", pname, "'."
          ))
        }
        val <- blk$params[[pname]]
        if (!is.null(val)) {
          dtype <- reg_params[[pname]]$type
          ok <- switch(dtype,
            integer   = is.numeric(val),
            numeric   = is.numeric(val),
            logical   = is.logical(val),
            character = is.character(val),
            TRUE
          )
          if (!ok) {
            rlang::abort(paste0(
              "Block ", i, " ('", blk$block_id, "'): param '", pname,
              "' declared type '", dtype, "' but got class '",
              paste(class(val), collapse = "/"), "'."
            ))
          }
        }
      }
    }

    unset <- .unset_required_params(blk, registry)
    if (length(unset) > 0L) {
      rlang::abort(paste0("Block ", i, ". ",
                          .msg_unset_required(blk$block_id, unset, registry)))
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


#' Default Report Template
#'
#' Returns an \code{AlphaVarReportSpec} that defines the standard analysis
#' report sections used by the unified modular engine.
#'
#' @return An \code{AlphaVarReportSpec} object.
#' @export
#' @examples
#' spec <- av_report_template_default()
#' spec
av_report_template_default <- function() {
  new_report_spec(
    title        = "AlphaGenome Variant Analysis Report",
    auto_compute = TRUE,
    blocks = list(
      # 1. exec summary (QC)
      list(block_id = "section_header",
           params = list(title = "Dataset Summary", level = 1L)),
      list(block_id = "text_markdown",
           params = list(content = paste0(
             "Completeness of the imported dataset per metadata column. The ",
             "`entries` row counts scored rows (one row per variant and track), ",
             "not unique genomic variants."
           ))),
      list(block_id = "summary_qc"),
      list(block_id = "plot_ridges",
           params = list(group_by = "output_type")),

      # 2. genomic interval
      list(block_id = "section_header",
           params = list(title = "Scored Genomic Interval", level = 1L)),
      list(block_id = "text_markdown",
           params = list(content = paste0(
             "Transcript models and variant positions across the scored ",
             "interval. The interval bounds the sequence context available to ",
             "AlphaGenome, so effects outside it are not predicted."
           ))),
      list(block_id = "plot_interval"),

      # 3. assay axis: which measurement types carry the effect
      list(block_id = "section_header",
           params = list(title = "Signal by Assay Type", level = 1L)),
      list(block_id = "text_markdown",
           params = list(content = paste0(
             "Enrichment here asks whether an assay type contains more ",
             "high-scoring entries than the rest of the dataset, at the hit ",
             "threshold stated in each figure. Track counts differ by orders of ",
             "magnitude between assays, so read the odds ratio alongside the ",
             "adjusted p-value."
           ))),
      list(block_id = "plot_ecdf",
           params = list(abs_score = TRUE, group_by = "output_type")),
      list(block_id = "plot_directionality",
           params = list(group_by = "output_type")),
      list(block_id = "table_enrichment",
           params = list(group_by = "output_type")),
      # The volcano carries this section rather than the significance bars: its
      # x-axis is the effect size, so a large but low-powered assay cannot outrank
      # a small one on coverage alone.
      list(block_id = "plot_volcano",
           params = list(group_by = "output_type", label_top_n = 15L)),
      list(block_id = "table_gene_impact",
           params = list(element = "output_type",
                         tests = c("enrichment", "shift"))),

      # 4. biosample axis: where the effect is measured
      list(block_id = "section_header",
           params = list(title = "Signal by Biosample", level = 1L)),
      list(block_id = "text_markdown",
           params = list(content = paste0(
             "The same one-vs-rest logic applied to biosamples. Entry counts per ",
             "biosample vary strongly, so effect size carries the reading. Tau ",
             "(Yanai et al. 2005) then asks the complementary question: is a ",
             "unit's signal concentrated on few biosamples or spread across many?"
           ))),
      list(block_id = "plot_volcano",
           params = list(key = "enrichment_by_biosample",
                         group_by = "biosample_name", label_top_n = 15L)),
      list(block_id = "table_enrichment",
           params = list(key = "enrichment_by_biosample",
                         group_by = "biosample_name")),
      # per = output_type, not variant_id: pooling all assays into one Tau per
      # variant averages a concentrated modality against a diffuse one.
      list(block_id = "plot_specificity_tau",
           params = list(per = "output_type", across = "biosample_name")),
      # plot_specificity_top_element is deliberately absent. It counts how often
      # each element wins across the `per` units, which needs many units to say
      # anything: at eleven assay types most bars sit at a single count and the
      # ranking is noise. The block stays in the registry for specs that group
      # over something numerous.
      list(block_id = "table_gene_impact",
           params = list(element = "biosample_name",
                         specificity_across = "output_type",
                         tests = c("enrichment", "shift", "specificity"))),

      # 5. gene axis: what the effect acts on
      list(block_id = "section_header",
           params = list(title = "Target Genes", level = 1L)),
      list(block_id = "table_targets"),
      list(block_id = "table_gene_impact",
           params = list(element = "gene_name",
                         tests = c("enrichment", "shift"))),
      # One figure over all genes rather than a per-gene series: the question at
      # a locus is which gene stands out against its neighbours, and that is only
      # readable when they share an axis. The per-gene deep-dive is still in the
      # registry for specs that want to walk individual genes.
      list(block_id = "plot_ranking",
           params = list(group_by = "gene_name", orientation = "horizontal")),
      list(block_id = "plot_ridges",
           params = list(group_by = "gene_name")),

      # 6. variant table
      list(block_id = "section_header",
           params = list(title = "Variant Table", level = 1L)),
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

  # Warn rather than abort: the Shiny builder adds blocks parameterless and
  # lets the user fill the widgets afterwards. The render-time guard and
  # validate_report_spec() enforce the same contract before anything renders.
  unset <- .unset_required_params(new_block, registry)
  if (length(unset) > 0L) {
    rlang::warn(.msg_unset_required(block_id, unset, registry))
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
#' example_file <- system.file("extdata", "bcl11a_rs1427407_example.csv",
#'                             package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#'
#' group_col <- intersect(c("biosample_type", "output_type"), names(obj$data))[1]
#'
#' spec <- av_report_template_default() |>
#'   av_report_add_block("plot_ranking",
#'     params = list(group_by = group_col),
#'     title = "Signal by biosample type")
#'
#' yaml_file <- file.path(tempdir(), "alphavar_template.yaml")
#' av_report_save_template(spec, yaml_file)
#'
#' writeLines(readLines(yaml_file, n = 6))
av_report_save_template <- function(spec, file) {
  validate_report_spec(spec)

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
#' example_file <- system.file("extdata", "bcl11a_rs1427407_example.csv",
#'                             package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#'
#' yaml_file <- file.path(tempdir(), "shared_template.yaml")
#' av_report_save_template(av_report_template_default(), yaml_file)
#'
#' spec <- av_report_load_template(yaml_file)
#' spec
#'
#' # A template travels between datasets, so its grouping columns are only
#' # guaranteed to exist in the dataset it was written for.
#' group_cols <- unique(unlist(lapply(spec$blocks, function(b) b$params$group_by)))
#' group_cols %in% names(obj$data)
av_report_load_template <- function(file) {
  if (!file.exists(file)) {
    rlang::abort(paste0("File not found: ", file))
  }

  raw <- yaml::read_yaml(file)

  spec <- new_report_spec(
    title        = raw$title %||% "Untitled Report",
    blocks       = raw$blocks %||% list(),
    auto_compute = raw$auto_compute %||% FALSE
  )

  validate_report_spec(spec)

  spec
}


#' Block parameters with registry defaults filled in
#'
#' @param block A single block list from the spec.
#' @param registry The full registry.
#' @return A named list of parameters, defaults applied for unset entries.
#' @noRd
.block_params <- function(block, registry) {
  reg <- registry[[block$block_id]]
  params <- block$params %||% list()
  for (pname in names(reg$params)) {
    if (!pname %in% names(params)) {
      params[[pname]] <- reg$params[[pname]]$default
    }
  }
  params
}


#' Substitute <param> placeholders in registry paths
#'
#' Entries whose placeholder has no single-string value resolve to \code{NA} and
#' are dropped: an unset optional parameter states no requirement.
#'
#' @param x Character vector, possibly containing \code{<param>} placeholders.
#' @param params A named list of block parameters.
#' @return Character vector with placeholders substituted, unresolved entries removed.
#' @noRd
.fill_placeholders <- function(x, params) {
  if (length(x) == 0L) return(character(0))
  filled <- vapply(x, function(s) {
    hits <- regmatches(s, gregexpr("<[^<>]+>", s))[[1L]]
    for (h in hits) {
      val <- params[[substr(h, 2L, nchar(h) - 1L)]]
      if (!is.character(val) || length(val) != 1L || is.na(val)) return(NA_character_)
      s <- sub(h, val, s, fixed = TRUE)
    }
    s
  }, character(1), USE.NAMES = FALSE)
  unique(filled[!is.na(filled)])
}


#' Value stored at a dot-separated stats path
#' @noRd
.stat_at <- function(obj, path) {
  current <- obj$stats
  for (p in strsplit(path, ".", fixed = TRUE)[[1L]]) {
    current <- current[[p]]
    if (is.null(current)) return(NULL)
  }
  current
}


#' Data columns a block declares but the dataset does not carry
#'
#' @param obj An \code{AlphaVarSet}.
#' @param block A single block list from the spec.
#' @param registry The full registry.
#' @return Character vector of missing column names (empty when the block fits).
#' @noRd
.block_missing_cols <- function(obj, block, registry) {
  reg <- registry[[block$block_id]]
  needed <- .fill_placeholders(reg$requires_cols %||% character(0),
                               .block_params(block, registry))
  setdiff(needed, names(obj$data))
}


#' Check that required stats exist in an AlphaVarSet
#'
#' @param obj An \code{AlphaVarSet}.
#' @param block_id The block identifier (for error messages).
#' @param requires_stats Character vector of dot-separated stat paths
#'   (e.g., \code{"comparisons.enrichment"}), possibly with \code{<param>}
#'   placeholders.
#' @param params A named list of block parameters resolving those placeholders.
#' @return \code{TRUE} invisibly if all stats present; throws error otherwise.
#' @noRd
.check_required_stats <- function(obj, block_id, requires_stats, params = list()) {
  for (path in .fill_placeholders(requires_stats, params)) {
    if (is.null(.stat_at(obj, path))) {
      rlang::abort(paste0(
        "Block '", block_id, "' requires `obj$stats$",
        gsub("\\.", "$", path),
        "`, but it is missing. ",
        "Please run the appropriate av_* function first."
      ))
    }
  }
  invisible(TRUE)
}


#' Auto-compute required stats for a block when possible
#'
#' Called by `report_modular.Rmd` when `spec$auto_compute` is `TRUE`. The first
#' path segment selects the writer: `comparisons.<key>` runs
#' `av_calc_enrichment()` over the block's own `group_by`, `specificity.<across>`
#' runs `av_calc_specificity()`, `targets.variant_id` runs `av_map_targets()`.
#' A bare `comparisons` path states no key and is left alone, as are paths whose
#' key the block does not own; those produce the same hard error as
#' `.check_required_stats()` once the block renders.
#'
#' @param obj An \code{AlphaVarSet}.
#' @param block_id The block identifier (unused by the computation, kept for
#'   call-site symmetry with \code{.check_required_stats()}).
#' @param requires_stats Character vector of dot-separated stat paths.
#' @param params A named list of block parameters.
#' @return The (possibly updated) \code{AlphaVarSet}.
#' @noRd
.ensure_block_stats <- function(obj, block_id, requires_stats, params = list()) {
  for (path in .fill_placeholders(requires_stats, params)) {
    if (!is.null(.stat_at(obj, path))) next

    parts <- strsplit(path, ".", fixed = TRUE)[[1L]]
    if (length(parts) < 2L) next

    obj <- switch(parts[1L],
      comparisons = if (identical(parts[2L], params$key %||% "enrichment")) {
        av_calc_enrichment(obj, group_by = params$group_by %||% "output_type",
                           key = parts[2L])
      } else {
        obj
      },
      specificity = av_calc_specificity(obj, across = parts[2L],
                                        per = params$per %||% "variant_id"),
      targets = av_map_targets(obj),
      obj
    )
  }

  obj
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

  # The default template skips validate_report_spec(), so this is the only
  # gate an unset required param passes through on every render path.
  unset <- .unset_required_params(block, registry)
  if (length(unset) > 0L) {
    rlang::abort(.msg_unset_required(bid, unset, registry))
  }

  block_params <- .block_params(block, registry)

  if (bid == "section_header") {
    hdr_title <- block_params$title %||% "Untitled"
    hdr_level <- block_params$level %||% 1L
    hashes <- paste(rep("#", hdr_level), collapse = "")
    custom_title <- block$title
    display_title <- if (!is.null(custom_title)) custom_title else hdr_title
    return(paste0("\n", hashes, " ", display_title, "\n\n"))
  }

  if (bid == "text_markdown") {
    content <- block_params$content %||% ""
    return(paste0("\n", content, "\n\n"))
  }

  chunk_label <- paste0("block_", block_index, "_", bid)

  fn_name <- reg$function_name

  fig_height <- if (reg$type == "plot") "6" else NULL
  fig_width  <- if (reg$type == "plot") "10" else NULL

  opts <- paste0("```{r ", chunk_label, ", echo=FALSE, warning=FALSE, message=FALSE")
  if (!is.null(fig_height)) {
    opts <- paste0(opts, ", fig.height=", fig_height, ", fig.width=", fig_width)
  }
  opts <- paste0(opts, "}")

  title_line <- ""
  if (!is.null(block$title)) {
    title_line <- paste0("\n**", block$title, "**\n\n")
  }

  if (fn_name == ".render_enrichment_table") {
    code <- .build_enrichment_table_code(block_params$key %||% "enrichment")
  } else if (fn_name == ".render_targets_table") {
    code <- .build_targets_table_code(block_params)
  } else if (fn_name == ".render_variant_table") {
    code <- .build_variant_table_code(block_params)
  } else if (fn_name == ".render_gene_deep_dive") {
    return(.build_gene_deep_dive_rmd(block_params, block_index))
  } else {
    call_params <- block_params[setdiff(names(block_params), reg$compute_params)]
    code <- .build_function_call_code(fn_name, call_params, reg$type)
  }

  paste0(title_line, opts, "\n", code, "\n```\n\n")
}


#' Render an interactive table for a report block
#'
#' The table blocks call this instead of writing `DT::datatable()` into the
#' generated Rmd. Two reasons: a call inside a generated string is invisible to
#' `R CMD check`, which then reports DT as a declared but unused import; and the
#' table defaults lived in five emitters that had already drifted apart.
#'
#' @param x A data frame.
#' @param caption Table caption, or `NULL` for none.
#' @param filter Column filter placement passed to DT, `"none"` to omit it.
#' @param page_length Rows per page.
#' @param order_by Column to open the table on, sorted descending. Ignored when
#'   the column is absent, so a caller may name one that only some inputs carry.
#' @return A `datatables` htmlwidget.
#' @noRd
.av_report_table <- function(x, caption = NULL, filter = "none",
                             page_length = 15, order_by = NULL) {
  opts <- list(pageLength = page_length, scrollX = TRUE)

  if (!is.null(order_by)) {
    idx <- which(names(x) == order_by)
    # DT counts columns from zero but prepends the rownames column, so a data
    # column's zero-based DT index equals its one-based position in x. Passing
    # idx - 1 sorted the table on the column to the left of the requested one.
    if (length(idx) == 1L) opts$order <- list(list(idx, "desc"))
  }

  # List columns (multi-gene, multi-TF evidence) have no DT representation.
  x[] <- lapply(x, function(col) {
    if (is.list(col)) {
      vapply(col, function(v) paste(v, collapse = ", "), character(1))
    } else {
      col
    }
  })

  DT::datatable(x, filter = filter, caption = caption, options = opts)
}


#' Build a standard function call code string
#' @noRd
.build_function_call_code <- function(fn_name, params, block_type) {
  non_null_params <- Filter(Negate(is.null), params)

  args_str <- ""
  if (length(non_null_params) > 0L) {
    arg_parts <- vapply(names(non_null_params), function(pname) {
      val <- non_null_params[[pname]]
      paste0(pname, " = ", deparse(val))
    }, character(1))
    args_str <- paste(", ", paste(arg_parts, collapse = ", "))
  }

  call_str <- paste0("result <- ", fn_name, "(params$obj", args_str, ")")

  if (block_type == "table") {
    paste0(call_str, "\n",
           "if (inherits(result, 'data.frame')) {\n",
           # An element summary carries both a descriptive column (max_abs_score,
           # deliberately unbalanced) and a test result. Left in source order the
           # table opens on the descriptive ranking, which can contradict the
           # enrichment figure printed directly above it: on the shipped locus the
           # biosample table then opens with six cardiac entries under a volcano
           # showing haematopoietic enrichment. Open on the effect size where one
           # exists; the reader can still sort by any column.
           "  AlphaVaR:::.av_report_table(result, order_by = 'fisher_log2OR')\n",
           "} else if (inherits(result, 'AlphaVarOverview')) {\n",
           "  AlphaVaR:::.av_report_table(result$summary)\n",
           "} else {\n",
           "  warning(\"Table block '", fn_name,
           "' returned unexpected class: \", paste(class(result), collapse = '/'), \". Rendering raw.\")\n",
           "  result\n",
           "}\n")
  } else {
    # The call assigns, and knitr prints nothing for an assignment. Without the
    # bare `result` every plot block rendered as an empty section: the figure was
    # built and then dropped. Table blocks never showed it because they end on a
    # DT::datatable() expression.
    paste0(call_str, "\nresult\n")
  }
}


#' Build the enrichment table code block
#' @noRd
.build_enrichment_table_code <- function(key = "enrichment") {
  paste0(
    'entry <- params$obj$stats$comparisons[[', deparse(key), ']]\n',
    'AlphaVaR:::.av_report_table(\n',
    '  entry$fisher_tidy,\n',
    '  filter = "top",\n',
    '  caption = paste0("Enrichment Statistics (Fisher\'s Exact Test, BH-adjusted) | ',
    'Grouped by: ", entry$params$group_by)\n',
    ')\n'
  )
}


#' Build the target-gene table code block
#' @noRd
.build_targets_table_code <- function(params) {
  max_rows <- params$max_rows %||% 100L

  paste0(
    'targets <- params$obj$stats$targets[["variant_id"]] |>\n',
    '  head(', max_rows, ')\n',
    'AlphaVaR:::.av_report_table(\n',
    '  targets,\n',
    '  filter = "top",\n',
    '  caption = "Target gene per variant (two-tier V2G: gated direct evidence, else nearest gene)"\n',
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
      'score_col <- get_sc(params$obj)\n',
      'display_cols <- intersect(\n',
      '  c("variant_id", "gene_name", "scored_interval", score_col, "output_type",\n',
      '    "biosample_type", "tissue", "biosample_name"),\n',
      '  names(params$obj$data)\n',
      ')\n'
    )
  } else {
    col_code <- paste0(
      'score_col <- get_sc(params$obj)\n',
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
    '  dplyr::arrange(dplyr::desc(abs(.data[[score_col]]))) |>\n',
    '  head(', max_rows, ')\n',
    'AlphaVaR:::.av_report_table(\n',
    '  variant_display,\n',
    '  filter = "top",\n',
    '  page_length = 25\n',
    ')\n'
  )
}


#' Build the gene deep-dive composite Rmd
#' @noRd
.build_gene_deep_dive_rmd <- function(params, block_index) {
  top_n <- params$top_n_genes %||% 5L
  method <- params$method %||% "max"
  rank_col <- switch(method,
    max  = "max_abs_score",
    mean = "mean_score",
    "max_abs_score"
  )

  setup_chunk <- paste0(
    '```{r gene_dd_setup_', block_index, ', echo=FALSE, warning=FALSE, message=FALSE}\n',
    'has_balance <- "output_type" %in% names(params$obj$data)\n',
    'balance_arg <- if (has_balance) "output_type" else NULL\n',
    'top_genes_df <- av_summarize(params$obj, group_by = "gene_name", ',
    'balance_by = balance_arg)$stats$summary[["gene_name"]] |>\n',
    # Rows without a gene assignment aggregate into a group literally named NA,
    # which outranks real genes and renders as a deep-dive section for "NA".
    '  dplyr::filter(!is.na(.data[["gene_name"]])) |>\n',
    '  dplyr::arrange(dplyr::desc(abs(.data[["', rank_col, '"]]))) |>\n',
    '  head(', top_n, ')\n',
    'top_gene_names <- top_genes_df$gene_name\n',
    'score_col <- get_sc(params$obj)\n',
    '```\n\n'
  )

  loop_chunk <- paste0(
    '```{r gene_dd_loop_', block_index,
    ', results="asis", echo=FALSE, warning=FALSE, message=FALSE, fig.width=10, fig.height=5}\n',
    'for (i in seq_along(top_gene_names)) {\n',
    '  current_gene <- top_gene_names[i]\n',
    '  gene_stats <- top_genes_df |> dplyr::filter(.data$gene_name == .env$current_gene)\n',
    '  cat(paste0("\\n## ", i, ". ", current_gene, "\\n\\n"))\n',
    '  cat(paste0("**Max Absolute Score:** ", round(gene_stats$max_abs_score, 3),\n',
    '             " | **N Variants:** ", gene_stats$n_variants, "\\n\\n"))\n',
    '  gene_subset <- tryCatch(\n',
    '    av_subset(params$obj, gene_name == current_gene,\n',
    '             .description = paste("Gene:", current_gene)),\n',
    '    error = function(e) NULL\n',
    '  )\n',
    '  if (is.null(gene_subset) || nrow(gene_subset$data) == 0) {\n',
    '    cat("*No data available for this gene.*\\n\\n")\n',
    '    next\n',
    '  }\n',
    '  p_box <- av_plot_distribution(gene_subset, style = "boxplots",\n',
    '    group_by = "output_type", orientation = "horizontal", add_jitter = TRUE)\n',
    '  print(p_box)\n',
    '  cat("\\n\\n")\n',
    '  variant_table <- gene_subset$data |>\n',
    '    dplyr::select(dplyr::any_of(c("variant_id", "scored_interval", score_col, "output_type"))) |>\n',
    '    dplyr::arrange(dplyr::desc(abs(.data[[score_col]]))) |>\n',
    '    head(20)\n',
    '  print(knitr::kable(variant_table, digits = 3,\n',
    '    caption = paste0("Top ", nrow(variant_table), " variants in ", current_gene)))\n',
    '  cat("\\n\\n---\\n\\n")\n',
    '}\n',
    '```\n\n'
  )

  paste0(setup_chunk, loop_chunk)
}
