---
mode: agent
---
# TASK: Implement Prioritization Engine `av_summarize` & Variant Wrapper

## Context (The WHY)
We are building the "Causal Variant Prioritization" engine for AlphaVaR. We need a modular architecture: A powerful, generic backend engine (`av_summarize`) that handles two-step weighted aggregations to solve the "track-imbalance" problem, combined with a semantic frontend wrapper for medical users (`av_summarize_regulatory_impact`).
*Architectural Decision:* We will NOT refactor the legacy `av_aggregate_genes` function. It serves a different biological purpose (absolute Gene Burden) and shall remain completely untouched to preserve separation of concerns and downstream API stability.

## Objectives (The WHAT)

### 1. The Core Engine: `av_summarize`
Create `R/15_prioritization.R` and implement the exported function:
`av_summarize(obj, group_by, balance_by = NULL, lead_by = NULL, q_threshold = 0.95)`

**Mathematical Requirements (Compute-All Policy):**
Group by `group_by` and calculate the following metrics simultaneously:
- `max_abs_score`: Maximum absolute value of the active score (`get_sc(obj)`).
- `mean_score`: Average of the active score.
- `median_score`: Median of the active score.
- `n_tracks`: Total number of tracks for this entity.
- `n_tissues`: Number of unique tissues (using `biosample_name` if it exists in data, otherwise `NA`).
- `n_sig_tracks`: Count of tracks where `abs(quantile_score) >= q_threshold`. *Crucial: This must be the absolute sum (unbalanced) across all tracks, bypassing any `balance_by` smoothing.*
- `direction_consistency`: Calculate the proportion of tracks that share the dominant sign of the `raw_score` (0.5 to 1.0) and store the dominant sign (+1 or -1). *Fallback: If `raw_score` does not exist in `obj$data`, this must gracefully return `NA`.*
- *(If `lead_by` is provided)* `lead_category`: The name of the category that produced the **single individual track** with the `max_abs_score` (Do NOT derive this from an intermediate aggregate).

**The `balance_by` Logic:**
If `balance_by` is provided (e.g., `"output_type"`):
1. Group by `c(group_by, balance_by)` and compute intermediate means/medians.
2. Group by `group_by` and aggregate again to prevent track-imbalance. Note: `max_abs_score`, `lead_category`, and `n_sig_tracks` must completely bypass this `balance_by` smoothing and reflect the absolute raw data.

**Data Storage & Return:** Store the resulting tibble in `obj$stats$summary[[group_by]]` and **return the updated `AlphaVarSet` object**.

### 2. The Medical Wrapper
Implement the specific variant-level wrapper Ich will nun überlegen, in welcher Reihenfolge ich welche Aufgaben abarbeite. Einerseits will ich das Paper publikationsreif machen und mich beeilen, damit mir niemand zuvorkommt und zum anderen will ich auch etwas großartiges bauen. Ggf werde ich getrennt AlphaVaR und dann noch das Python Package publizieren (und danach noch Paper 3 + 4 aus der Mission), wenn es zu lange dauern würde beide zusammen zu bauen oder zu publizieren.


Neben der Features, die wir oben besprochen haben und implementiert werden müssen, will ich unten stehende Aufgaben implementieren (keine besondere Reihenfolge.). Bitte erstelle eine Reihenfolge, wie ich all diese Dinge machen soll.


- Grouping und statistical engine sauber überarbeiten (ein Gemini Chat hat da kleine Verbesserungsmöglichkeiten bei der Trennung gesehen

- Grouping in shiny App und reporting möglich machen

- Validation (Vergleich mit anderen PhyloPP Scores) in der shiny app und dem report sichtbar machen (oder einfach lassen)

- general report template überarbeiten

- customized report builder in der shiny app erstellen

- Mögliche falsche x-achse beim Hybrid Score comparison plot überprüfen

- lade zeit der shiny app optimieren

- speicher management optimieren

- Alle plots interaktiv machen

- Info über Gen beim genomic interval view bei hover erscheinen lassen

- reihenfolge der plots und tabs in report und shiny überdenken

- Umgang der shiny app und des reports mit berechnungen, die noch nicht erfogt sind oder fehlen, aber nötig sind für diesen Tab (zB biological landscape) (anfordern, machen auf button oder automatische berechnung?)

- überprüfen, dass überall get active score genutzt wird

- korrektur, dass überall die richtige “entries” statt “variants” genutzt wird (wenn nötig)

- genomic locus view etwas kompakter machen

- pop-up Schritt für Schritt Erklärung zur Benutzung der shiny App, Hilfe Tab, R Dokumentation mit pkgdown

- Report a Bug / give feedback button

- Knöpfe im Dashboard oben sollt bei Hover oder Klick auch eine Funktionalität haben

- AI Check aller Dateien und Tests auf Anforderungen

- Paper-Manuskript erstellen

- R package als pip übersetzen

- Ai plot analysis einbauen

- compatibility mit anderen variant scoring functions von AlphaGenome überprüfenthat calls `av_summarize`:

- **`av_summarize_regulatory_impact(obj, q_threshold = 0.95)`**
  *Implementation:* Calls `av_summarize(obj, group_by = "variant_id", balance_by = "output_type", lead_by = "output_type", q_threshold = q_threshold)`.
  *Return:* Returns the **updated `AlphaVarSet` object**.

### 3. Testing (`tests/testthat/test_prioritization.R`)
Write rigorous tests verifying:
- `av_summarize_regulatory_impact` correctly returns exactly one row per `variant_id` in its summary list.
- `direction_consistency` returns `NA` if `raw_score` is missing.
- `n_sig_tracks` represents the true absolute sum even when `balance_by` is active.
- The `balance_by` logic accurately equalizes the weight of sparse vs. dense modalities for the `mean_score`.

## Architectural Constraints
- **PROCEDURE.instructions.md**: Follow Think-First-Policy.
- **Namespace Discipline**: Strict use of `dplyr::`, `rlang::`, etc.
- **Do not modify `av_aggregate_genes`**.

Please present your Technical Design Draft before executing the code changes.