---
mode: agent
---
<!-- STATUS: APPROVED -->
<!-- PHASE: IMPLEMENTATION -->

# TASK: Publication-Readiness Code Audit for AlphaVaR Package

## Objective

Systematically review every R function in the AlphaVaR package (∼110 functions across 23 files) to assess whether the statistical logic, code quality, and integration are ready for inclusion in a medical doctoral thesis. The review follows a structured checklist with 8 quality dimensions per function.

## Context & Motivation

AlphaVaR is an R package for analyzing AlphaGenome variant effect predictions. It is the core deliverable for a Dr. med. thesis. Before the thesis can be submitted, every function that contributes to statistical results, plots, or reports must be audited for:
- **Scientific correctness** (are the statistics right?)
- **AI-generated code quality** (hallucinated variables? magic numbers?)
- **Integration health** (dead code? broken connections?)
- **Hybrid Score Support** (does it respect the quantile/raw score duality?)

The package was largely co-developed with AI assistants (GitHub Copilot, Gemini). This audit catches errors that slipped through.

## Supporting Files

| File | Purpose | Location |
|------|---------|----------|
| **Checklist** | Master tracking spreadsheet — one row per function, 8 quality columns | `support/check/publication_readiness_checklist.md` |
| **Check Log** | Detailed notes, questions, and findings per function | `support/check/check_log.md` |
| **Feedback Inbox** | Current round's analysis + user feedback | `support/TASK_CHECK_FILES_feedback.md` |
| **History Log** | Append-only archive of all rounds | `support/TASK_CHECK_FILES_history.md` |

## Quality Dimensions (Columns in Checklist)

| Column | Full Name | What to Check |
|--------|-----------|---------------|
| **SC** | Scientific Correctness | Stats methodology correct? Formulas accurate? Assumptions valid? BH correction? Min sample size n≥5? |
| **RT** | Red Teaming | Logic/reasoning sound? Would a domain expert challenge the approach? Hidden flaws? |
| **AI** | AI Error Check | Hallucinated variable names? Impossible defaults? Hardcoded magic numbers? Copy-paste artifacts? |
| **INT** | Integration | Used in Shiny? Used in Report? Used by other functions? Or dead code? |
| **RED** | Redundancy | Duplicates logic in another function? Could be consolidated? |
| **CQ** | Code Quality | Idiomatic R? Elegant? Bioinformatics best practices? Unnecessary complexity? |
| **HSS** | Hybrid Score Support | Uses `get_sc(obj)` instead of hardcoded `"score"`? Respects active score? ➖ = N/A |
| **MVC** | Manual/Visual Check | User-filled after running function in console and visually inspecting output |

## Review Order (Bottom-Up Dependency)

Files are reviewed in dependency order — foundations first, consumers last:

| Phase | Files | Status |
|-------|-------|--------|
| 1. Foundation | `R/00_classes.R`, `R/99_utils.R`, `R/globals.R`, `R/utils_stats.R` | 00_classes ✅, rest ✅ |
| 2. Import | `R/01_import.R` | ✅ |
| 3. Stats Core | `R/02_qc.R`, `R/03_core_stats.R`, `R/04_gene_analysis.R` | ✅ |
| 4. Annotation | `R/05_annotation.R` | ✅ |
| 5. Comparison | `R/10_comparison.R` | ✅ |
| 6. Prioritization | `R/15_prioritization.R`, `R/16_pleiotropy.R`, `R/17_evidence.R` | ✅ |
| 7. Exploration | `R/13_exploration.R` | ✅ |
| 8. Visualization | `R/06_viz_distribution.R` ✅ , `R/06_viz_enrichment.R`, `R/07_viz_genome.R`, `R/09_plots_annotation.R` | ⬜ |
| 9. Report Engine | `R/09_report_builder.R`, `R/09_report.R` | ⬜ |
| 10. Shiny | `R/11_shiny.R`, `R/11_shiny_report_builder.R` | ⬜ |
| 11. Metadata/UI | `R/00_metadata.R` | ⬜ |
| 12. Exports | `R/10_exports.R` | ⬜ |

## Review Procedure (Per File)

For each R file, the assistant MUST:

### Step 1: Read the File
- `read_file` the complete R source file

### Step 2: Review Each Function
For every function in the file, evaluate all 8 quality dimensions (SC, RT, AI, INT, RED, CQ, HSS, MVC). Write the assessment in a table format:

```markdown
### #N `function_name` (type: internal/export/S3)

| Check | Verdict | Notes |
|-------|---------|-------|
| **SC** | ✅/⚠️/❌ | [specific finding] |
| **RT** | ✅/⚠️/❌ | [specific finding] |
| ... | ... | ... |

**Verdict: ✅ Pass / ⚠️ Minor Issue / ❌ Needs Fix**
```

### Step 3: Integration Verification
For each function marked with INT ✅, verify the claim:
- Use `grep_search` to confirm the function is actually called where claimed
- For exported functions: verify they appear in NAMESPACE
- For internal functions: verify at least one caller exists

### Step 4: Write to Feedback Inbox
Write the complete file review into `support/TASK_CHECK_FILES_feedback.md`.

### Step 5: Manual/Visual Check Instructions
At the end of each file review, provide **console commands** the user can run to manually test each function. These should be copy-paste-ready R code that:
- Creates a minimal test object (or loads the example CSV)
- Calls each function with representative arguments
- Shows the output for visual inspection

Example format:
```r
# --- Manual Check: av_theme_alpha ---
library(ggplot2)
p <- ggplot(mtcars, aes(mpg, hp)) + geom_point() + av_theme_alpha()
p  # Inspect: black text, clean grids, bold title?
```

### Step 6: Wait for User Feedback
Issue `cat support/TASK_CHECK_FILES_feedback.md` gate. User will:
- Run the manual checks
- Fill in MVC column (✅/⚠️/❌)
- Optionally add notes or questions
- Accept (= feedback written) or Skip (= file accepted, move to next)

### Step 7: Update Tracking Files
After a file is accepted:
1. **Update `check_log.md`** — append findings, questions, known issues
2. **Update `publication_readiness_checklist.md`** — fill in verdict columns for reviewed functions
3. Archive inbox → history

## Constraints

- **No code changes during review.** This is an audit, not a fix-it task. Issues found are logged, not fixed.
- **Fixes go into separate tasks.** If a blocking issue is found, create a new task in `support/admin/tasklist.md`.
- **The user controls the MVC column.** The assistant never fills in MVC — only the user does after manual testing.
- **Gemini co-reviews.** The user may paste Gemini feedback into the inbox. The assistant must read it and take a position (agree/disagree with reasoning).

## Test Expectations

- No code is written → no `devtools::test()` expectations
- Success = all ~110 functions reviewed, checklist fully populated, all ❌ items have corresponding tasks in tasklist

## Execution Protocol

For each file:
1. Read file
2. Review all functions (write to _feedback.md)
3. Provide manual check commands
4. Gate: `cat support/TASK_CHECK_FILES_feedback.md`
5. Process user feedback (MVC results, questions)
6. Update checklist + check_log
7. Gate: `cat support/TASK_CHECK_FILES_feedback.md` (confirm updates)
8. User Skips → next file

After ALL files reviewed → Phase 3 (Completion Protocol from PROCEDURE.instructions.md)

## 🔴 THE CARDINAL RULE
> Every response MUST end with a `cat` gate command.
> Accept = continue. Skip = next phase.
