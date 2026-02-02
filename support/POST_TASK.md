# POST_TASK: Quality Assurance Checklist

**To be executed after every finish of a Task (a task is a whole TASK_*.md document):**

1. **Integrity Check:**
    * [ ] Does `devtools::check()` pass with 0 errors/warnings?
    * [ ] Are all new functions exported in `NAMESPACE`?
2. **Comparison:**
    * [ ] Does the code follow `PROCEDURE.md` (Redundancy, TDD)?
    * [ ] Does the implementation match the `DATA_SCHEMA.md`?
3. **Documentation:**
    * [ ] Update `ARCHITECTURE.md` if the object structure or phase-logic changed.
    * [ ] Update the `DECISION_LOG.md` for any scientific parameters changed.
4. **Final Step:** * Git Commit with descriptive message. 
    * Return brief summary of architectural changes to Gemini.
5. **HARD PROOF OF WORK (Evidence-based Verification)**
The AI must provide the following evidence in the chat before the task is considered "Done":
    A. The "Internal Truth" (Object Inspection)
    * **Proof:** Show the output of `str(obj$data)` and `head(obj$data)`.
    * **Verify:** Are all expected columns present (e.g., from the AlphaGenome CSV)? Is the class of `score` still numeric?

    B. The "Logical Truth" (Unit Test Log)
    * **Proof:** Paste the summary of `devtools::test()`.
    * **Verify:** Did the specific test file for this task (e.g., `test_subsetting.R`) pass 100%?

    C. The "Visual Truth" (Plot Rendering)
    * **Proof:** Generate and display the plot directly in the RStudio/Positron Viewer. Do not use print().
    * **Verify:** Does the "Directionality" look right? Does the Locus plot show the correct coordinates?

    D. The "Integrity Truth" (Package Health)
    * **Proof:** Paste the last 5 lines of `devtools::check()`.
    * **Verify:** Does it say `0 errors, 0 warnings, 0 notes`?