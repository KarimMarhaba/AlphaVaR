---
mode: agent
---
<!-- STATUS: APPROVED -->
# TASK_24_backend_purge

## Objective
Execute a radical and complete purge of non-core modules (`08_validation.R`, `12_clinical.R`, `12_clinical_validation.R`, and `14_mechanism.R`) to eliminate feature creep. The package must be stripped down to its core AlphaGenome tensor synthesis strategy. Ensure absolute package stability by resolving all downstream dependencies, updating documentation, and removing orphaned package imports.

## Context & Motivation  
According to `MISSION.md`, AlphaVaR must not act as a generic bioinformatics wrapper. Functions that wrap standard Bioconductor tools (e.g., motif matching, pathway enrichment) or correlate external databases (ClinVar, CADD, PhyloP) dilute our unique value proposition. 
During the architecture audit, it was determined that `av_analyze_discordance()` relies on external score benchmarking rather than internal AlphaGenome track discordance, making it redundant. Consequently, the entire mechanism, clinical, and validation modules will be removed.

## Requirements

1. **Execution Method (Git)**:
   - Do NOT move files to an `ARCHIVE` folder. Use `git rm` to permanently delete files. Git history serves as our archive.

2. **Delete Validation Module**: 
   - Delete `R/08_validation.R`.
   - Delete `tests/testthat/test_validation.R`.

3. **Delete Clinical Modules**: 
   - Delete `R/12_clinical.R` and `R/12_clinical_validation.R`.
   - Delete `tests/testthat/test_clinical.R` and `tests/testthat/test_clinical_validation.R`.
   - Delete test fixtures: `inst/extdata/mock_clinvar.vcf` (or similar).

4. **Delete Mechanism Module**: 
   - Delete `R/14_mechanism.R` completely.
   - Delete `tests/testthat/test_mechanism.R`.

5. **Resolve Downstream Code Dependencies**:
   - **Shiny App (`inst/shiny/AlphaVaR/app.R`)**: Remove all UI tabs, sidebars, and Server logic blocks that reference Clinical, Validation, or Mechanism functions.
   - **Metadata (`R/00_metadata.R`)**: Remove orphaned plot info entries associated with the deleted modules.

6. **Documentation & Artifact Cleanup**:
   - **Reports & Vignettes**: Delete references/chunks in `inst/rmd/report_master.Rmd` and `vignettes/AlphaVaR.Rmd` (e.g., `av_calc_pathway_enrichment`).
   - **README**: Remove deleted functions (like `av_annotate_clinvar()`) from the Mermaid diagram in `README.md` and `README.Rmd`.
   - **Manuals**: Run `devtools::document()` to automatically remove the ~16-18 orphaned `.Rd` files in the `man/` directory.
   - **Strategy Docs**: Update `ARCHITECTURE.md` (remove the 4 sections relating to these modules) and `MISSION.md` (update §3B, §3D, and roadmap items to reflect the removal of Clinical/Mechanism modules).

7. **Dependency & Namespace Hygiene**:
   - Strip all orphaned packages from the `Suggests` or `Imports` fields in the `DESCRIPTION` file (e.g., `VariantAnnotation`, `Rsamtools`, `clusterProfiler`, `org.Hs.eg.db`, `motifmatchr`, `TFBSTools`, `JASPAR2020`, `BSgenome.*`, `pROC`).
   - Ensure `NAMESPACE` is clean (automatically handled by `devtools::document()` if roxygen tags are removed).

## Constraints
- **Strict Separation**: Do not accidentally move calculation logic into `app.R` while refactoring.
- **Hybrid Scoring**: Do not alter `get_sc()` or the core `AlphaVarSet` class structure.
- **R CMD Check**: The package MUST pass `devtools::check()` with 0 Errors, 0 Warnings, and 0 Notes after the purge.

## Affected Files (estimated)
- `R/08_validation.R` (Delete)
- `R/12_clinical.R` (Delete)
- `R/12_clinical_validation.R` (Delete)
- `R/14_mechanism.R` (Delete)
- `tests/testthat/test_validation.R` (Delete)
- `tests/testthat/test_clinical.R` (Delete)
- `tests/testthat/test_mechanism.R` (Delete)
- `inst/extdata/mock_clinvar.vcf` (Delete)
- `inst/shiny/AlphaVaR/app.R` (Modify)
- `inst/rmd/report_master.Rmd` (Modify)
- `vignettes/AlphaVaR.Rmd` (Modify)
- `README.Rmd` / `README.md` (Modify)
- `ARCHITECTURE.md` (Modify)
- `MISSION.md` (Modify)
- `R/00_metadata.R` (Modify)
- `DESCRIPTION` & `NAMESPACE` (Modify)
- `man/*.Rd` (Delete orphaned files via `devtools::document()`)

## Test Expectations
- `devtools::test()` runs successfully with all remaining tests passing.
- `av_run_shiny()` launches successfully without UI/Server crash loops.
- `devtools::check()` throws exactly 0 errors, 0 warnings, and 0 notes. 