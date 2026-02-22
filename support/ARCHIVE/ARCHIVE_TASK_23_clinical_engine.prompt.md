### TASK: Refactor R/12_clinical.R (Clinical Engine Sprint A - FINAL)

**Context:** Implement a production-grade clinical prioritization engine. Focus on idempotency, performance, and discovery logic (Paper 3).

**Requirements:**

0. **Idempotency (Clean Slate):**
    * Identify and remove clinical columns (`is_pathogenic`, `is_vus`, `is_high_interest`, `clinical_significance`, `clinvar_trait`, `clinvar_id`) from `obj$data` before starting to prevent join-duplicates.

1. **Soft Genome Check:**
    * Compare the `genome` parameter (default "hg38") against the VCF header info.
    * Since `AlphaVarSet` currently lacks a genome slot, focus on validating that the VCF matches the user-provided parameter.
    * Use `GenomeInfoDb::seqlevelsStyle()` to harmonize chromosome naming (e.g., 'chr1' vs '1') between `obj$data` and the VCF.

2. **Non-Destructive Tabix Engine:**
    * Use `VariantAnnotation::readVcf(TabixFile(...), param = ScanVcfParam(which = gr_query))` for targeted queries.
    * If the file is unindexed, create a temporary index in `tempdir()`. Never overwrite the user's source file.

3. **Clinical Logic (Modern ClinVar):**
    * `is_pathogenic`: (Pathogenic/Likely_pathogenic) AND NOT (Conflicting/Benign).
    * `is_vus`: (Uncertain_significance).
    * Parse `CLNSIG` directly for these strings to stay future-proof against deprecated fields.

4. **The Discovery Flag (The "Story" for Paper 3):**
    * Create `is_high_interest` (Boolean).
    * Logic: `TRUE` if `quantile_score > threshold` AND (`is_pathogenic == FALSE` or missing).
    * Default `threshold = 0.95`. Use the explicit `quantile_score` column.

5. **Dual Storage:**
    * Store collapsed results in `obj$data`.
    * Store the full, raw GRanges/Tibble of all overlaps in `obj$stats$clinical_full` for downstream enrichment analysis.

6. **Robust Testing:**
    * Create a 5-line physical VCF file in `inst/extdata/mock_clinvar.vcf` with appropriate headers.
    * Add unit tests in `tests/testthat/test_clinical.R` covering:
        * Prefix mismatch handling.
        * `is_high_interest` logic.
        * Idempotency (repeated calls).

**Constraint:** Absolute Namespace discipline (`dplyr::`, `VariantAnnotation::`). No logic in UI.