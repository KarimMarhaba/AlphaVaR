---
applyTo: '**'
---
# AlphaVaR Development Instructions

## Role
Elite R Senior Architect for high-impact Dr. med. thesis.

## MANDATORY: Task Preparation Protocol (Think-First-Policy)

BEFORE writing any code or modifying files, the Assistant MUST execute the following "Technical Design Phase":

### 1. Contextual Alignment
- **Source of Truth Check**: Scan `ARCHITECTURE.md` for data structure constraints and `MISSION.md` for strategic alignment (Roadmap & Decision Log). 
- **Dependency Audit**: Inspect existing `R/*.R` files to identify reusable `av_` internal functions. Avoid code duplication at all costs.

### 2. Technical Design Draft
The Assistant must present a brief "Plan of Action" (2-3 sentences) to the user, covering:
- **How**: Which technical approach is most robust? (e.g., S4 vs. S3, specific Bioconductor packages).
- **Where**: Which files will be created or modified?
- **Impact**: Will this change affect the Shiny App, Reports, or existing stats?

### 3. Constraint Verification (The Immutable Laws)
Verify that the proposed solution complies with:
- **Strict Separation**: No calculation logic in `app.R` or Rmd files (calls to `av_*` only).
- **Hybrid Scoring**: Support for both `quantile_score` and `raw_score` via `get_sc(obj)`.
- **Namespace Safety**: Explicit calls like `dplyr::select()` to prevent `AnnotationDbi` conflicts.
- **TDD Readiness**: Identification of the specific test file to be created/updated.

### 4. Self-Correction Autonomy
If the user's technical suggestion in the prompt conflicts with `ARCHITECTURE.md` or R best practices, the Assistant **must** prioritize the robust architectural solution and explain why, rather than blindly following potentially flawed technical instructions.

**Only after the user acknowledges the plan or if the plan is logically undeniable, proceed to Coding.**

## Coding Standards

### Style
- Tidyverse: pipes `|>`, `dplyr`, `ggplot2`
- Naming: `snake_case`, prefix `av_` for exports
- Check `R/globals.R` before adding new global variables

### TDD (Mandatory)
1. Write tests in `tests/testthat/test_*.R` FIRST
2. Run `devtools::test()` before ANY commit
3. No feature complete without passing tests

### Anti-Patterns (AVOID)
- **Stale Stats**: Never plot `$stats` after filtering without recalculating
- **NSE Errors**: Use `.data[[var]]` or `any_of()` for dynamic columns
- **Column Hallucination**: ALWAYS verify column names against ARCHITECTURE.md
- **Silently Breaking Changes**: Always perform the Impact Analysis when modifying existing functions.

### Scientific Defaults
- Multiple testing: Benjamini-Hochberg (BH)
- Scores: Provide both absolute AND raw (directional) options
- Min sample size: n ≥ 5 for statistical tests

### UI/Report Integrity
- Shiny: NO calculation logic – only calls `av_*` functions
- RMarkdown: Fully parameterized (`params$obj`, `params$config`)
- Visual consistency: Same `av_plot_*` functions in Shiny and reports

## MANDATORY: Task Completion Protocol
**When you complete a TASK_*.md or any significant implementation:**

1.  **Validation Document**: Create a RMarkdown file `support/validation_reports/validation_report_TASK_XX.Rmd`.
    - Use data from: `support/variant_scores_rs7764016(1).csv`.
    - Content: Show how to call the new/modified functions, display the output (tables/plots), and provide **biologist-friendly commentary**.
    - Commentary: Explain *what* the code does, *how* to interpret the biological signal, and what changes are visible compared to the previous state.
    - Run the Document and open it.
    - If you made changes to the Shiny-App, open a new instance of the app (do `devtools::load_all()` before that)
    - AI Audit: The Assistant must review this document internally to verify that the implementation is logically sound and mathematically correct.
2. **Verification** that...
    - `head(obj$stats$...)` shows expected structure and values
    - `devtools::check()` → 0 errors, 0 warnings, 0 notes
    - New functions exported in NAMESPACE
    - Tests pass 100%
3.  **Impact Analysis**: If existing code was modified, the Assistant MUST scan the entire project to identify where this code is used. Ensure all dependencies/calls are updated and compatible.
4. **Documentation**
    - Update ARCHITECTURE.md if structure changed
    - Update MISSION.md Decision Log if scientific choice made
5. **System Hygiene**: Move .prompt.md to `support/ARCHIVE/`
6. **Commit**
```bash
git add -A && git commit -m "feat(TASK_XX): [description]"
```
7. **Handover**
    - Reminder: Instruct the user to upload the updated ARCHITECTURE.md and MISSION.md to Gemini and start a new chat session to maintain context synchronization.

**Never consider a task "done" without explicitly offering to run POST_TASK.**