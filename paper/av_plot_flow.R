# Recovered from an earlier Claude session (task: "Build flow diagram function for
# cross-column element relationships"). av_plot_flow() was removed from the package;
# this standalone copy is sourced by make_figure1_options.R to render the alluvial
# candidate. Depends on package internals via devtools::load_all(): get_sc,
# av_theme_alpha, .balanced_unit_means, .av_scaled_size, validate_AlphaVarSet.

# Columns safe to use as flow axes (low, bounded cardinality). Used only to
# build a helpful pointer in the cardinality error; not an enforced allow-list.
.av_flow_safe_axes <- c(
  "output_type", "biosample_type", "biosample_life_stage", "data_source",
  "gene_type", "gene_strand", "endedness", "genetically_modified"
)

# A column with more distinct values than this cannot be collapsed into a
# readable set of strata: top_n would lump everything but a handful into
# "Other", which carries no signal. Variant-, track- and biosample-level
# columns hit this and are rejected with a pointer to safer axes.
.AV_FLOW_MAX_LEVELS <- 50L

# A single output_type contributing more than this fraction of rows means
# ribbon widths report assay design, not biology (CHIP_HISTONE alone is ~30x
# CAGE in standard AlphaGenome outputs). Triggers the imbalance warning.
.AV_FLOW_IMBALANCE_FRAC <- 0.4


#' Collapse one axis to its top levels, with a warning
#'
#' @keywords internal
#' @noRd
.av_flow_lump <- function(x, axis_name, top_n, min_flow) {
  n_lev <- dplyr::n_distinct(x, na.rm = TRUE)

  if (n_lev > .AV_FLOW_MAX_LEVELS) {
    stop(sprintf(
      paste0(
        "Axis '%s' has %d distinct values, too many for a readable flow ",
        "diagram. Use a low-cardinality column instead (e.g. %s)."
      ),
      axis_name, n_lev, paste(.av_flow_safe_axes, collapse = ", ")
    ), call. = FALSE)
  }

  if (n_lev == 1L) {
    rlang::warn(sprintf("Axis '%s' has a single level; it adds no structure.", axis_name))
  }

  lumped <- if (!is.null(min_flow)) {
    forcats::fct_lump_min(factor(x), min = min_flow, other_level = "Other")
  } else {
    forcats::fct_lump_n(factor(x), n = top_n, other_level = "Other")
  }

  n_after <- dplyr::n_distinct(lumped)
  if (n_after < n_lev) {
    rlang::warn(sprintf(
      "Axis '%s': collapsed %d of %d levels into 'Other'.",
      axis_name, n_lev - n_after + 1L, n_lev
    ))
  }
  lumped
}


#' Reshape obj$data into aggregated flow tuples
#'
#' Returns one row per full axis tuple (the alluvium granularity) carrying the
#' ribbon width (\code{flow_count}), the per-tuple score aggregate
#' (\code{score_val}), and any anchor / first-axis colour column. Aggregating
#' over the full tuple, not pairwise, is what preserves a ribbon's identity
#' across non-adjacent axes.
#'
#' @keywords internal
#' @noRd
.av_prep_flow_data <- function(obj, axes, anchor, color_by, score_stat,
                               abs_score, weight, balance_by, top_n, min_flow,
                               drop_na, na_label) {
  dat <- obj$data
  score_col <- get_sc(obj)

  needed <- unique(c(axes, anchor, balance_by))
  missing <- setdiff(needed, names(dat))
  if (length(missing) > 0L) {
    stop(sprintf(
      "Column(s) not found in data: %s. Available: %s",
      paste(missing, collapse = ", "), paste(names(dat), collapse = ", ")
    ), call. = FALSE)
  }
  if (!is.null(balance_by) && (balance_by %in% axes || identical(balance_by, anchor))) {
    stop("balance_by must differ from the axes and the anchor column.", call. = FALSE)
  }

  rows <- dat |>
    dplyr::mutate(
      .score_val = .data[[score_col]],
      val = if (abs_score) abs(.score_val) else .score_val
    )

  axis_chr <- lapply(axes, function(a) as.character(rows[[a]]))
  names(axis_chr) <- axes

  if (drop_na) {
    n_before <- nrow(rows)
    keep <- !is.na(rows$val)
    for (a in axes) keep <- keep & !is.na(axis_chr[[a]])
    if (!is.null(anchor)) keep <- keep & !is.na(rows[[anchor]])
    rows <- rows[keep, , drop = FALSE]
    for (a in axes) axis_chr[[a]] <- axis_chr[[a]][keep]
    n_dropped <- n_before - nrow(rows)
    if (n_dropped > 0L) {
      rlang::warn(sprintf(
        "Dropped %d of %d rows with NA in an axis, the anchor, or the score.",
        n_dropped, n_before
      ))
    }
  } else {
    for (a in axes) axis_chr[[a]][is.na(axis_chr[[a]])] <- na_label
  }

  if (nrow(rows) == 0L) {
    stop("No data remaining after NA handling.", call. = FALSE)
  }

  for (a in axes) {
    rows[[a]] <- .av_flow_lump(axis_chr[[a]], a, top_n, min_flow)
  }

  if (!is.null(anchor) && anchor %in% axes) {   # NULL-guard added on recovery: original errored with anchor = NULL
    rows[[anchor]] <- droplevels(rows[[anchor]])
  }

  .av_flow_imbalance_warn(rows, balance_by)

  # Each alluvium must carry a single anchor value, so split tuples by the
  # anchor when it is colour-mapped but is not already an axis.
  group_cols <- axes
  if (identical(color_by, "anchor") && !is.null(anchor) && !(anchor %in% axes)) {
    group_cols <- c(axes, anchor)
  }

  flow <- .av_flow_counts(rows, group_cols, weight, balance_by)
  scores <- .av_flow_scores(rows, group_cols, score_stat, balance_by)
  counts <- dplyr::left_join(flow, scores, by = group_cols)

  if (identical(color_by, "first_axis")) {
    counts$first_axis_val <- counts[[axes[1L]]]
  }

  list(counts = counts, score_col = score_col, n_rows = nrow(rows))
}


#' Per-tuple ribbon width (raw, balanced, or score-weighted)
#'
#' @keywords internal
#' @noRd
.av_flow_counts <- function(rows, group_cols, weight, balance_by) {
  if (identical(weight, "score")) {
    return(
      rows |>
        dplyr::group_by(dplyr::across(dplyr::all_of(group_cols))) |>
        dplyr::summarize(flow_count = sum(val, na.rm = TRUE), .groups = "drop")
    )
  }

  if (identical(weight, "balanced_count")) {
    # Two-step count analog of .balanced_unit_means: count within each
    # balance level, then average those counts so every level weighs equally.
    return(
      rows |>
        dplyr::count(dplyr::across(dplyr::all_of(c(group_cols, balance_by))), name = "inner_n") |>
        dplyr::group_by(dplyr::across(dplyr::all_of(group_cols))) |>
        dplyr::summarize(flow_count = mean(inner_n), .groups = "drop")
    )
  }

  rows |>
    dplyr::count(dplyr::across(dplyr::all_of(group_cols)), name = "flow_count")
}


#' Per-tuple score aggregate for ribbon colour
#'
#' @keywords internal
#' @noRd
.av_flow_scores <- function(rows, group_cols, score_stat, balance_by) {
  if (!is.null(balance_by)) {
    bal <- .balanced_unit_means(rows, unit_col = group_cols,
                                balance_col = balance_by, value_col = "val")
    bal$score_val <- if (identical(score_stat, "mean")) bal$mean_score else bal$median_score
    return(bal[c(group_cols, "score_val")])
  }

  fun <- if (identical(score_stat, "mean")) mean else stats::median
  rows |>
    dplyr::group_by(dplyr::across(dplyr::all_of(group_cols))) |>
    dplyr::summarize(score_val = fun(val, na.rm = TRUE), .groups = "drop")
}


#' Warn when one assay dominates the track count
#'
#' @keywords internal
#' @noRd
.av_flow_imbalance_warn <- function(rows, balance_by) {
  col <- if (!is.null(balance_by)) balance_by else if ("output_type" %in% names(rows)) "output_type" else NULL
  if (is.null(col) || !is.null(balance_by)) return(invisible())

  frac <- prop.table(table(rows[[col]]))
  top <- which.max(frac)
  if (frac[top] > .AV_FLOW_IMBALANCE_FRAC) {
    rlang::warn(sprintf(
      paste0(
        "Track counts are imbalanced: '%s' = %d%% of rows. Ribbon widths ",
        "reflect assay representation, not biological prevalence. Consider ",
        "balance_by = '%s'."
      ),
      names(frac)[top], round(100 * frac[top]), col
    ))
  }
  invisible()
}


#' Stratum node layers: slim nodes with rounded label chips (or classic bars)
#'
#' Strata narrow as the axis count grows so a many-column flow stays legible.
#'
#' @keywords internal
#' @noRd
# Truncate over-long stratum labels so many-column flows stay overlap-free
# (some columns, e.g. variant_scorer, carry 80-character config strings).
.av_flow_trunc <- function(s, n = 24L) {
  s <- as.character(s)
  ifelse(nchar(s) > n, paste0(substr(s, 1L, n - 1L), "…"), s)
}

.av_flow_node_layers <- function(node_style, n_axes) {
  strat_width <- if (n_axes > 6L) 0.16 else 0.26

  if (identical(node_style, "bar")) {
    return(list(
      ggalluvial::geom_stratum(width = strat_width, fill = "grey88",
                               color = "grey40", decreasing = FALSE),
      ggplot2::geom_text(
        stat = ggalluvial::StatStratum, decreasing = FALSE,
        ggplot2::aes(label = .av_flow_trunc(ggplot2::after_stat(stratum))),
        size = .av_scaled_size(2.9)
      )
    ))
  }

  list(
    ggalluvial::geom_stratum(width = strat_width, fill = "grey94",
                             color = "white", linewidth = 0.6, decreasing = FALSE),
    ggplot2::geom_label(
      stat = ggalluvial::StatStratum, decreasing = FALSE,
      ggplot2::aes(label = .av_flow_trunc(ggplot2::after_stat(stratum))),
      size = .av_scaled_size(2.6), label.size = 0,
      label.r = ggplot2::unit(0.45, "lines"), label.padding = ggplot2::unit(0.2, "lines"),
      fill = ggplot2::alpha("white", 0.8), color = "grey15"
    )
  )
}


#' Static alluvial renderer
#'
#' @keywords internal
#' @noRd
#' @importFrom ggplot2 ggplot aes labs
.av_flow_alluvial <- function(counts, axes, color_by, score_col, abs_score,
                              score_stat, anchor, node_style, subtitle_text) {
  lodes <- ggalluvial::to_lodes_form(
    as.data.frame(counts), axes = match(axes, names(counts)), id = "alluvium"
  )

  fill_var <- switch(color_by,
    score      = "score_val",
    anchor     = "anchor_val",
    first_axis = "first_axis_val",
    flow_count = "flow_count"
  )

  n_axes <- length(axes)
  strat_width <- if (n_axes > 6L) 0.16 else 0.26

  p <- ggplot2::ggplot(
    lodes,
    ggplot2::aes(x = x, stratum = stratum, alluvium = alluvium, y = flow_count)
  ) +
    ggalluvial::geom_alluvium(
      ggplot2::aes(fill = .data[[fill_var]]),
      width = strat_width, alpha = 0.72,
      color = "white", linewidth = 0.12, decreasing = FALSE
    ) +
    .av_flow_node_layers(node_style, n_axes) +
    ggplot2::scale_x_discrete(limits = axes, expand = ggplot2::expansion(mult = c(0.06, 0.06))) +
    ggplot2::labs(
      title = "Categorical Flow",
      subtitle = subtitle_text,
      x = NULL, y = "Tracks"
    ) +
    av_theme_alpha() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))

  p + .av_flow_fill_scale(color_by, score_col, abs_score, score_stat)
}


#' Fill scale dispatch for the alluvial renderer
#'
#' @keywords internal
#' @noRd
.av_flow_fill_scale <- function(color_by, score_col, abs_score, score_stat) {
  if (color_by %in% c("anchor", "first_axis")) {
    return(ggplot2::scale_fill_viridis_d(option = "turbo", name = NULL))
  }
  if (identical(color_by, "flow_count")) {
    return(ggplot2::scale_fill_viridis_c(option = "mako", name = "Tracks"))
  }

  stat_lbl <- if (identical(score_stat, "mean")) "mean" else "median"
  if (score_col == "quantile_score") {
    ggplot2::scale_fill_viridis_c(option = "viridis", name = sprintf("Quantile (%s)", stat_lbl))
  } else if (abs_score) {
    ggplot2::scale_fill_viridis_c(option = "magma", name = sprintf("|Raw| (%s)", stat_lbl))
  } else {
    # Diverging around 0: mixed-sign tracks in one ribbon cancel, so the
    # directional view must be read against the magnitude view (abs_score=TRUE).
    ggplot2::scale_fill_gradient2(
      low = "#B22222", mid = "grey90", high = "#2E8B57", midpoint = 0,
      name = sprintf("Raw (%s)", stat_lbl)
    )
  }
}


#' Interactive networkD3 Sankey renderer
#'
#' networkD3 is an edge list of adjacent stages, so it cannot preserve a
#' ribbon's identity across non-adjacent axes the way the static renderer
#' does. Use it for hover inspection of adjacent flows.
#'
#' @keywords internal
#' @noRd
.av_flow_networkd3 <- function(counts, axes) {
  if (!requireNamespace("networkD3", quietly = TRUE)) {
    stop(
      "interactive = TRUE requires the 'networkD3' package. ",
      "Install it with install.packages('networkD3').",
      call. = FALSE
    )
  }

  links <- dplyr::bind_rows(lapply(seq_len(length(axes) - 1L), function(i) {
    a <- axes[i]
    b <- axes[i + 1L]
    counts |>
      dplyr::group_by(
        source = paste0(a, ": ", .data[[a]]),
        target = paste0(b, ": ", .data[[b]])
      ) |>
      dplyr::summarize(value = sum(flow_count), .groups = "drop")
  }))

  nodes <- data.frame(name = unique(c(links$source, links$target)), stringsAsFactors = FALSE)
  links$IDsource <- match(links$source, nodes$name) - 1L
  links$IDtarget <- match(links$target, nodes$name) - 1L

  networkD3::sankeyNetwork(
    Links = as.data.frame(links), Nodes = nodes,
    Source = "IDsource", Target = "IDtarget", Value = "value",
    NodeID = "name", fontSize = 12, nodeWidth = 28, sinksRight = FALSE
  )
}


#' Flow Diagram Across Categorical Columns
#'
#' Draws an alluvial (Sankey-style) flow diagram showing how rows (AlphaGenome
#' tracks) connect the values of one categorical column to the next across the
#' chosen \code{axes}. Each ribbon's width is the number of tracks taking that
#' path; its colour encodes the per-path score aggregate. Because every ribbon
#' keeps its identity across all axes, a relationship between non-adjacent
#' columns is traceable: map \code{color_by = "anchor"} with an \code{anchor}
#' column to follow one column's groups by colour through the whole diagram.
#'
#' Ribbon width and colour answer different questions and are never conflated:
#' width is volume (how many tracks), colour is intensity (how strong or rare
#' the effect). For the directional raw score (\code{abs_score = FALSE}),
#' ribbons pooling mixed-sign tracks cancel towards zero; cross-check against
#' the default magnitude view (\code{abs_score = TRUE}).
#'
#' @param obj An \code{AlphaVarSet} object.
#' @param axes Character vector (length >= 2) of low-cardinality columns, in
#'   draw order. Default \code{c("biosample_type", "output_type")}.
#' @param anchor Optional column whose value colours each ribbon when
#'   \code{color_by = "anchor"}; used to trace non-adjacent relationships.
#' @param color_by What to map to ribbon colour: \code{"score"} (default, the
#'   per-path score aggregate), \code{"anchor"}, \code{"first_axis"}, or
#'   \code{"flow_count"}.
#' @param score_stat Per-path score aggregate: \code{"median"} (default) or
#'   \code{"mean"}.
#' @param abs_score Logical. Use absolute scores (default \code{TRUE}); set
#'   \code{FALSE} for the directional raw-score view.
#' @param weight Ribbon width source: \code{"count"} (default),
#'   \code{"balanced_count"} (auto-selected when \code{balance_by} is set), or
#'   \code{"score"} (summed magnitude; requires \code{abs_score = TRUE}).
#' @param balance_by Optional column to correct track imbalance via a two-step
#'   weighted mean. Must differ from \code{axes} and \code{anchor}.
#' @param top_n Integer. Per-axis cap on strata before the rest collapse into
#'   "Other" (default \code{8}).
#' @param min_flow Optional integer. If set, collapse levels below this row
#'   count into "Other" instead of using \code{top_n}.
#' @param drop_na Logical. Drop rows with NA in an axis, the anchor, or the
#'   score (default \code{TRUE}); otherwise NA becomes \code{na_label}.
#' @param na_label Character label for NA when \code{drop_na = FALSE}.
#' @param interactive Logical. \code{FALSE} (default) returns a static
#'   \code{ggplot2} alluvial; \code{TRUE} returns an interactive networkD3
#'   Sankey (requires the suggested \code{networkD3} package).
#'
#' @return A \code{ggplot2} object, or a \code{networkD3} htmlwidget when
#'   \code{interactive = TRUE}.
#'
#' @eval AlphaVaR:::av_doc_plot_info("flow")
#' @export
#' @examples
#' example_file <- system.file("extdata", "bcl11a_rs1427407_example.csv", package = "AlphaVaR")
#' obj <- av_import_csv(example_file)
#' av_plot_flow(obj, axes = c("biosample_type", "output_type"))
#' av_plot_flow(obj, axes = c("biosample_type", "output_type", "data_source"),
#'              color_by = "anchor", anchor = "biosample_type")
av_plot_flow <- function(obj,
                         axes = c("biosample_type", "output_type"),
                         anchor = NULL,
                         color_by = c("score", "anchor", "first_axis", "flow_count"),
                         score_stat = c("median", "mean"),
                         abs_score = TRUE,
                         weight = c("count", "balanced_count", "score"),
                         balance_by = NULL,
                         top_n = 8L,
                         min_flow = NULL,
                         node_style = c("label", "bar"),
                         drop_na = FALSE,
                         na_label = "(missing)",
                         interactive = FALSE) {
  validate_AlphaVarSet(obj)
  color_by <- match.arg(color_by)
  score_stat <- match.arg(score_stat)
  weight <- match.arg(weight)
  node_style <- match.arg(node_style)

  if (length(axes) == 1L && identical(axes, "all")) {
    axes <- .av_flow_auto_axes(obj)
  }

  if (length(axes) < 2L) {
    stop("av_plot_flow() needs at least two axes.", call. = FALSE)
  }
  if (identical(color_by, "anchor") && is.null(anchor)) {
    stop("color_by = 'anchor' requires an 'anchor' column.", call. = FALSE)
  }
  if (identical(weight, "score") && get_sc(obj) == "raw_score" && !abs_score) {
    stop("weight = 'score' needs abs_score = TRUE; summing signed scores is not meaningful.",
         call. = FALSE)
  }
  if (!is.null(balance_by)) weight <- "balanced_count"

  prep <- .av_prep_flow_data(
    obj, axes = axes, anchor = anchor, color_by = color_by,
    score_stat = score_stat, abs_score = abs_score, weight = weight,
    balance_by = balance_by, top_n = top_n, min_flow = min_flow,
    drop_na = drop_na, na_label = na_label
  )

  if (identical(color_by, "score") && all(is.na(prep$counts$score_val))) {
    rlang::warn("Score is all NA; colouring ribbons by flow size instead.")
    color_by <- "flow_count"
  }

  if (interactive) {
    return(.av_flow_networkd3(prep$counts, axes))
  }

  score_mode <- if (prep$score_col == "raw_score") "raw" else "quantile"
  width_mode <- switch(weight,
    count = "track count", balanced_count = "balanced count", score = "summed |score|"
  )
  subtitle_text <- sprintf(
    "%s tracks | width: %s | colour: %s%s",
    format(prep$n_rows, big.mark = ","), width_mode,
    if (color_by == "score") paste0(score_mode, " score") else color_by,
    if (color_by == "score" && abs_score && score_mode == "raw") " (absolute)" else ""
  )

  .av_flow_alluvial(
    prep$counts, axes = axes, color_by = color_by, score_col = prep$score_col,
    abs_score = abs_score, score_stat = score_stat, anchor = anchor,
    node_style = node_style, subtitle_text = subtitle_text
  )
}


#' Auto-select categorical columns usable as flow axes (for axes = "all")
#'
#' Keeps columns with real structure: 2 to \code{.AV_FLOW_MAX_LEVELS} distinct
#' values, under half missing, not numeric. Sorted by ascending cardinality so
#' the flow funnels from few to many strata.
#'
#' @keywords internal
#' @noRd
.av_flow_auto_axes <- function(obj) {
  dat <- obj$data
  cand <- setdiff(names(dat), c("raw_score", "quantile_score"))

  info <- lapply(cand, function(col) {
    x <- dat[[col]]
    nd <- dplyr::n_distinct(x, na.rm = TRUE)
    usable <- !is.numeric(x) && nd >= 2L && nd <= .AV_FLOW_MAX_LEVELS && mean(is.na(x)) < 0.5
    list(col = col, nd = nd, usable = usable)
  })

  keep <- vapply(info, function(i) i$usable, logical(1))
  kept <- vapply(info[keep], function(i) i$col, character(1))
  kept <- kept[order(vapply(info[keep], function(i) i$nd, integer(1)))]
  dropped <- vapply(info[!keep], function(i) i$col, character(1))

  if (length(kept) < 2L) {
    stop(
      "Auto axis selection found fewer than two usable categorical columns. ",
      "Pass 'axes' explicitly.",
      call. = FALSE
    )
  }

  rlang::inform(sprintf(
    "Flow over %d auto-selected columns: %s.%s",
    length(kept),
    paste(kept, collapse = ", "),
    if (length(dropped) > 0L) sprintf(" (%d columns not usable as axes)", length(dropped)) else ""
  ))

  kept
}
