# AlphaVaR - Copilot Instructions

## Project Overview
**AlphaVaR** is an R package for analyzing variant effect scores from AlphaGenome (deep learning models). It transforms raw CSV outputs into biological insights through annotation, validation, visualization, and clinical integration.

## Core Data Structure: `AlphaVarSet`

All functions operate on a single S3 class object. This is the "contract" that must be respected.

### Structure
```r
AlphaVarSet <- list(
  data = tibble,      # Main data storage

data = tibble,      # Main data storage
  stats = list(),     # Cached statistics (enrichment, wilcoxon)
  meta = list()       # Metadata (filename, filter_history, etc.)
)
```

### Required Columns in `$data`
| Column | Type | Description |
|--------|------|-------------|
| `variant_id` | chr | Unique identifier |
| `score` | num | Numeric effect score |
| `modality` | chr | Assay or tissue type |

### Optional/Annotation Columns
- `gene` (chr): Target gene name
- `coords` (chr): Genomic interval ("chr:start-end")
- `nearest_gene`, `dist_to_tss`, `region_type`: Gene annotation
- `clinvar_id`, `clinical_significance`, `is_pathogenic`: ClinVar annotation

### Critical Behavior
- **Stats Clearing**: Functions that filter data (`av_subset`, `av_get_top`) MUST clear `$stats` to prevent stale statistics.
- **Filter History**: Filtering functions MUST append to `$meta$filter_history` for analysis tracking.
- **Immutability**: Functions return a new/modified `AlphaVarSet`; they do not modify the original in place.

## File Architecture

```
R/
├── 00_classes.R      # AlphaVarSet constructor, validator, print method
├── 01_import.R       # av_import_csv
├── 02_qc.R           # av_qc_summary, av_plot_qc_dist
├── 03_core_stats.R   # av_calc_enrichment (Fisher, Wilcoxon)
├── 04_gene_analysis.R# av_aggregate_genes, av_get_variants_in_gene
├── 05_annotation.R   # av_annotate_genes, av_annotate_regions
├── 06_viz_*.R        # Distribution & enrichment plots
├── 07_viz_genome.R   # av_plot_locus (genomic visualization)
├── 08_validation.R   # av_compare_scores, av_analyze_overlap
├── 09_report.R       # av_create_report, av_export_pdf
├── 10_exports.R      # av_export_browser_track (BedGraph)
├── 11_shiny.R        # av_explore, av_run_shiny
├── 12_clinical.R     # av_annotate_clinvar
├── 13_exploration.R  # av_subset, av_get_top, filter history utils
├── 99_utils.R        # Shared utilities
└── globals.R         # Global variable declarations (for R CMD Check)
```

## Key Patterns

### 1. Function Signature Pattern
All analysis functions follow this pattern:
```r
av_function_name <- function(obj, ...) {
  validate_AlphaVarSet(obj)  # Always validate input
  # ... processing ...
  obj$data <- result         # Update data slot
  obj                        # Return the object
}
```

### 2. Stats-Clearing Pattern (for filtering functions)
```r
av_subset <- function(obj, ...) {
  validate_AlphaVarSet(obj)
  n_before <- nrow(obj$data)
  
  obj$data <- dplyr::filter(obj$data, ...)
  obj$stats <- list()  # CRITICAL: Clear cached stats
  
  # Record filter history
  obj$meta$filter_history <- append(obj$meta$filter_history, list(
    list(step = length(obj$meta$filter_history) + 1,
         description = "...",
         n_before = n_before,
         n_after = nrow(obj$data),
         timestamp = Sys.time())
  ))
  
  obj
}
```

### 3. Column Mapping Pattern (Import)
```r
default_col_map <- list(
  score = "quantile_score",
  modality = "output_type",
  variant_id = "variant_id",
  gene = "gene_name",
  coords = "scored_interval"
)
# Merge with user overrides
col_map <- utils::modifyList(default_col_map, user_col_map)
```

### 4. On-Demand Stats Pattern
```r
if (is.null(obj$stats$enrichment)) {
  obj <- av_calc_enrichment(obj)
}
```

## Coding Standards

### Do
- Use `package::function()` for external dependencies
- Use `@importFrom` in roxygen for frequently used functions
- Follow tidyverse style (pipe `|>`, dplyr verbs)
- Write tests for every new function in `tests/testthat/`
- Use `validate_AlphaVarSet(obj)` at the start of every function
- Document with roxygen2 (`@param`, `@return`, `@export`, `@examples`)

### Don't
- Never use `library()` inside functions
- Never modify the input object in place without returning it
- Never assume `$stats` is populated—check and compute on demand
- Never add new required columns to `$data` without updating the validator

## Testing Requirements

### Required Test Coverage
```r
test_that("function handles edge cases", {

  # 1. Valid input returns valid output

  result <- av_function(valid_obj)
  expect_s3_class(result, "AlphaVarSet")
  
  # 2. Stats are cleared (for filtering functions)
  obj_with_stats$stats$enrichment <- list(test = TRUE)
  result <- av_subset(obj_with_stats, score > 0)
  expect_null(result$stats$enrichment)
  
  # 3. Filter history is updated
  expect_length(result$meta$filter_history, 1)
  
  # 4. Empty results handled gracefully
  expect_warning(av_function(empty_obj))
})
```

### Running Tests
```r
devtools::test()           # Run all tests
devtools::test_file("tests/testthat/test_exploration.R")  # Single file
```

## R CMD Check Requirements

Must pass with **0 Errors, 0 Warnings, 0 Notes**.

Common issues to avoid:
- **"no visible binding"**: Add variables to `R/globals.R`
- **Undocumented parameters**: Check all `@param` tags
- **Missing imports**: Use `@importFrom` or `package::function()`

```r
devtools::check()  # Full check
```

## Shiny App Architecture (`inst/shiny/AlphaVaR/app.R`)

### Layout
- **Sidebar**: Dynamic filter builder (add/remove filter cards)
- **Main Panel**: 
  - Top: QC summary section
  - Bottom: Tabbed stats (Distributions, Enrichment, Gene Burden, Data)

### Filter Builder Flow
1. User adds filter card (column, type, value)
2. On "Apply", filters chain via `av_subset()` / `av_get_top()`
3. Stats recompute via `av_calc_enrichment()`
4. Breadcrumbs update to show analysis path

### Pre-loaded Object Pattern
```r
# In av_run_shiny():
shiny::shinyOptions(av_preloaded_obj = obj)

# In app.R server:
preloaded <- shiny::getShinyOption("av_preloaded_obj")
if (!is.null(preloaded)) {
  current_obj(preloaded)
}
```

## Common Tasks

### Adding a New Analysis Function
1. Create function in appropriate `R/XX_*.R` file
2. Follow the function signature pattern
3. Add roxygen documentation with `@export`
4. Add tests in `tests/testthat/test_*.R`
5. Run `devtools::document()` and `devtools::check()`

### Adding a New Annotation Column
1. Add to annotation function (e.g., `R/05_annotation.R`)
2. Document in ARCHITECTURE.md under "Annotation Columns"
3. Add tests verifying column creation
4. Update Shiny filter builder if column should be filterable

### Extending the Shiny App
1. Edit `inst/shiny/AlphaVaR/app.R`
2. Use reactive values for state (`current_obj`, `filters`)
3. Re-compute stats after any data modification
4. Update breadcrumbs via `av_print_breadcrumbs()`

## Dependencies

### Required (Imports)
- `dplyr`, `ggplot2`, `readr`, `rlang`, `stringr`, `tibble`, `tidyr`
- `ggridges`, `ggrepel`, `shiny`
- `GenomicRanges`, `GenomicFeatures`, `IRanges`, `S4Vectors`

### Optional (Suggests)
- `TxDb.Hsapiens.UCSC.hg38.knownGene` (gene annotation)
- `rtracklayer` (BED file import)
- `VariantAnnotation`, `Rsamtools` (ClinVar annotation)
- `pagedown` (PDF export)

## Quick Reference

### Entry Points
```r
av_explore("file.csv")           # One-liner: import -> stats -> Shiny
av_import_csv("file.csv")        # Just import
av_run_shiny(obj)                # Launch app with existing object
```

### Analysis Pipeline
```r
obj |>
  av_calc_enrichment() |>
  av_annotate_genes(txdb_package = "TxDb.Hsapiens.UCSC.hg38.knownGene") |>
  av_annotate_clinvar(vcf_file = "clinvar.vcf.gz") |>
  av_create_report(output_file = "report.html")
```

### Exploration (Drill-Down)
```r
obj |>
  av_subset(modality == "Brain") |>
  av_get_top(n = 10, group_by = "gene", method = "max") |>
  av_print_breadcrumbs()
```
