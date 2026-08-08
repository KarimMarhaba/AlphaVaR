# Report Content & Layout — Design Ideas (for the next undertaking)

> Parked proposal from the 2026-06-15 session. The **engine** unification
> (`hew/report-engine`) is done; this concerns the **content/layout** of the standard
> report and the organization of the configurable report. To be taken up in a fresh
> `/hew:design` session off the updated `master` (the content layers on the finished
> engine = the `av_report_template_default()` block list + block catalog). User will
> comment / I propose.

## A) Standard report — a narrative arc for both audiences

Today the default spec mirrors ~8 loose tabset sections. Proposal: one clear story axis,
each section opened by 1-2 plain-language sentences (for non-technical readers), with the
plots/tables underneath (for bioinformaticians):

1. **What was loaded** — overview/QC, score distribution, metadata breakdown.
2. **Where the signal is** — genomic context (interval + locus) + annotation (region/TSS).
3. **How strong & how spread** — score distributions (calibration raw×quantile, effect-size ranking, directionality).
4. **What stands out statistically** — enrichment (bar + volcano + table).
5. **Group comparison** — only when groups/comparisons are defined.
6. **Prioritization** — only when the AlphaVaR index is computed (index plot, specificity, top variants).

Open points to resolve with the user:
- Section order acceptable?
- Plain-language intros wanted (costs words, helps non-technical readers)?
- Should sections 5/6 be strictly conditional, or always present with a "not computed" hint?

## B) Configurable report — same themes + presets

1. **Group the block catalog by the same themes** (Overview / Genomic / Distributions /
   Enrichment / Comparison / Prioritization / Layout-Text) — as categories in the Shiny
   add-block menu and as documented groups in the console API.
2. **2-3 presets as a starting point** instead of a blank slate: "Standard" (= default spec),
   "Minimal/QC", "Causal-Prioritization". Non-technical users start from a preset and remove
   what they don't need.
3. **Power users:** export/version YAML + the `.Rmd` escape hatch (both already exist).

Open points to resolve with the user:
- Presets sensible, and which ones?
- Is a first-class plain-text block needed so non-technical users insert their own
  explanations? (`text_markdown` block already exists — may just need surfacing in the UI.)

## Engine facts the content work can rely on (post-merge)
- `av_create_report(obj, custom_template = NULL)` → default spec, zero-setup (auto-computes
  missing stats via `auto_compute = TRUE` + `.ensure_block_stats`).
- Custom spec / `.yaml` → strict (hard-error on missing stats). `.Rmd` path → direct passthrough.
- Block catalog + registry live in `R/15_report_builder.R`; default spec is
  `av_report_template_default()`. One engine: `inst/rmd/report_modular.Rmd`.
