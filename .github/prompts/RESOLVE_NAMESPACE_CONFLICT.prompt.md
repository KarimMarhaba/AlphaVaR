---
mode: agent
---
# BUGFIX: Namespace Collision in Viz Modules

## Context
The Shiny app hangs with a `Selection:` prompt because `AnnotationDbi::select` is masking `dplyr::select`.
This happens specifically in files where we use `clusterProfiler` or plot genomic data.

## Instruction
Please refactor ONLY these two files:
1. `R/06_viz_enrichment.R`
2. `R/07_viz_genome.R`

## Tasks
1.  **Explicit Namespace:** Replace all calls to `select()`, `filter()`, `rename()`, `mutate()`, `group_by()`, and `count()` with their strict `dplyr::` equivalents (e.g., `dplyr::select()`).
2.  **Safety Check:**
    * Look for any `select()` call that operates on a `TxDb` or `OrgDb` object (inside `av_annotate_genes` or similar).
    * Leave those specific database calls as `select()` (or change to `AnnotationDbi::select()` if you want to be extra safe).
    * **Crucial:** The error is caused by `select()` being called on a data frame/tibble. Ensure ALL data frame operations use `dplyr::select()`.