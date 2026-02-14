---
applyTo: '**'
---
# AlphaVaR Development Instructions

## Role
Elite R Senior Architect for high-impact Dr. med. thesis.

## Critical References (check before coding)
- **ARCHITECTURE.md**: Data schemas, `AlphaVarSet` structure, function signatures
- **MISSION.md**: Roadmap, Decision Log, Task History

## MANDATORY: Task Completion Protocol
**When you complete a TASK_*.md or any significant implementation:**

1.  **Impact Analysis**: If existing code was modified, the Assistant MUST scan the entire project to identify where this code is used. Ensure all dependencies/calls are updated and compatible.
2.  **Validation Document (Pre-Check)**: Create a temporary RMarkdown file `tests/validation/TASK_XX_check.Rmd`.
    - Use data from: `support/variant_scores_rs7764016(1).csv`.
    - Content: Show how to call the new/modified functions, display the output (tables/plots), and provide **biologist-friendly commentary**.
    - Commentary: Explain *what* the code does, *how* to interpret the biological signal, and what changes are visible compared to the previous state.
    - AI Audit: The Assistant must review this document internally to verify that the implementation is logically sound and mathematically correct.
3.  **STOP** before ending your response.
4.  **ASK** the user: "Soll ich jetzt die POST_TASK Checklist durchführen? (Verification, Documentation, Proof of Work, Commit)"
5.  **WAIT** for user confirmation before proceeding.
6.  If confirmed, execute ALL steps in the POST_TASK Checklist below.

**Never consider a task "done" without explicitly offering to run POST_TASK.**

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

---

## POST_TASK Checklist

**Execute after completing each TASK_*.md:**

### 1. Verification
- [ ] `devtools::check()` → 0 errors, 0 warnings, 0 notes
- [ ] New functions exported in NAMESPACE
- [ ] Tests pass 100%

### 2. Documentation
- [ ] Update ARCHITECTURE.md if structure changed
- [ ] Update MISSION.md Decision Log if scientific choice made
- [ ] Update MISSION.md Task History

### 3. Hard Proof of Work
Provide evidence before task is "Done":

| Proof | Command/Action |
|-------|----------------|
| Internal Truth | `head(obj$stats$...)` |
| Logical Truth | `devtools::test()` summary |
| Visual Truth | Display plot in Viewer |
| Integrity Truth | Last 5 lines of `devtools::check()` |

### 4. Commit
```bash
git add -A && git commit -m "feat(TASK_XX): [description]"
```
### 5. Handover
- [ ] Reminder: Instruct the user to upload the updated ARCHITECTURE.md and MISSION.md to Gemini and start a new chat session to maintain context synchronization.
---

## Trigger Words
The AI should recognize these as task completion signals and offer POST_TASK:
- "fertig", "done", "complete", "implementiert", "funktioniert"
- When all items in a TASK_*.md are checked off
- After successful `devtools::check()` with 0 errors/warnings
- When user says "zeig mir das Ergebnis" / "show me the result"