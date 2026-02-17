---
mode: agent
---
### Task: Robust File Upload Scaling for AlphaVaR

**Context:**
AlphaGenome CSV files frequently exceed the default Shiny upload limit of 5MB. We need to implement a scalable and safe way to handle large uploads within the `av_run_shiny()` and `av_explore()` functions, adhering to the AlphaVaR architecture (no logic in UI, clean environment handling).

**Objectives:**
1. **Modify `av_run_shiny()`:** - Add an argument `max_upload_mb` with a default value of 500.
   - Inside the function, use `options(shiny.maxRequestSize = max_upload_mb * 1024^2)`.
   - **CRITICAL:** Use `on.exit()` to restore the original `shiny.maxRequestSize` value when the function terminates to avoid polluting the user's global environment.
2. **Update `av_explore()`:**
   - Pass the `max_upload_mb` argument through to `av_run_shiny()`.
3. **Documentation:** - Update the Roxygen documentation for both functions to explain the upload limit handling.

**Technical Constraint:**
- Follow `PROCEDURE.instructions.md`.
- Ensure `package::function` syntax is used if any external helpers are needed.
- No changes to `inst/shiny-app/app.R` logic; this is a wrapper-level configuration.

**Verification:**
- Provide a small snippet to verify that the option is correctly set and reset after closing the app.