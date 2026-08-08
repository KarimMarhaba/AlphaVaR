# Paper revision: address Pouria Dasmeh's 17.05.2026 feedback

This branch addresses every annotation Pouria left on `application_note_17.05_PD.pdf` (6 pages, 20 distinct comments). One commit per item, in the order below, so each PD point maps to a reviewable diff.

The source of truth from here on is `paper/application_note.Rmd` (and `paper/references.bib`). The annotated PDF is the input to this revision round; future rounds happen entirely as inline PR comments.

---

## 1. Metadata (page 1)

- [ ] **Author list:** expand to `Karim Marhaba*, Carlo Maj, Johannes Schumacher, Pouria Dasmeh*` — both Marhaba and Dasmeh as co-corresponding.
- [ ] **Affiliation:** `Center for Human Genetics, Philipps University of Marburg, Marburg, Germany` for all authors. Replace placeholder footnote affiliations.

## 2. Abstract + Introduction (pages 1–2)

- [ ] Tighten abstract opening (currently flagged: "AlphaGenome … predicts variant effects … No standardised downstream framework exists for…"). Sharpen the gap statement, drop redundant schema description.
- [ ] Delete `thousands of` in the Introduction line "predicts thousands of functional tracks across eleven modalities" — inconsistent with the abstract's "tens of thousands" framing.
- [ ] Delete the long descriptive sentence at end of page 1 / start of page 2 ("For each scored variant, the model emits a long-format table … raw effect score … quantile score …"). The output-schema description belongs in Implementation, not Introduction.
- [ ] Delete the sweeping claim "None of these treat the AlphaGenome output schema as a typed object … and no equivalent tooling exists for the R ecosystem." Replace with a softer, defensible gap statement.
- [ ] Rewrite the "AlphaVaR fills this gap" paragraph to follow naturally from the softened gap statement above.
- [ ] Review the rhetorical-question style at the end of that paragraph (*Which tissue is most affected? Which modality drives the signal? …*). Likely reword to declarative scientific tone.

## 3. Implementation section (pages 2–3)

- [ ] **Create the missing architecture figure.** Currently `(Figure ??)` — needs an actual schematic of the four layers (Data contract → Statistical engine → Causal evidence pipeline → Interfaces). PD explicitly confirmed: *"we indeed need a figure for this."*
- [ ] Revise the **Causal evidence pipeline** paragraph (PD flagged it). Likely needs clearer prose around the two-tier gene-assignment procedure and justification of the `alphavar_index` formula.
- [ ] Revise the **Interfaces** paragraph. Probably trim Shiny tab enumeration; clarify what "Modular Report Builder" delivers to a reader.

## 4. BCL11A Application section — text (pages 3–5)

- [ ] **Add explicit biological framing of rs1427407** at the start of Section 3 (PD's placeholder: "variant in the gene XXX, that encodes for YYY"). Name the gene context and what it encodes before invoking the enhancer mechanism.
- [ ] **Rewrite the analytical narrative** so it walks the reader through the reasoning chain step by step (PD: *"You are not walking your readers through the steps. First, you mention that the enrichment shows chromatin accessibility. But then you jump into K562 without mentioning how you got there. Then you go to read the scores for GATA1, TAL1, …"*). Must demonstrate AlphaVaR's added value over just reading AlphaGenome's predictions.
- [ ] **Add explicit panel cross-references** in the prose (`Figure 1A`, `Figure 1B`, etc.) and order the text to follow the panel layout. Currently no panels are cited inline.
- [ ] **Nomenclature pass:** consistent precise names — cell lines spelled out with "cells" (e.g., `K562 cells`), genes italicised throughout.

## 5. Figure 1 — panels (page 4)

- [ ] **Panel A (Gene Locus: BCL11A):** redesign — currently effectively empty (a single RNA_SEQ point on a sparse scatter). Show multiple modalities / the variant position / something informative.
- [ ] **Panel B (Enrichment bar):** fix overlapping biosample labels (rotate, filter to top-N, or increase spacing).
- [ ] **Panel B — GM12878 anomaly:** the bar chart ranks GM12878 (B-lymphoblastoid) above erythroid lines but the text never addresses it. Either (a) discuss the artefact in the prose, (b) filter it with rationale, or (c) reframe the enrichment scope. Currently inconsistent with the erythroid-lineage narrative.
- [ ] **Panel C (TF Effect Size Ranking):** declutter — currently unreadable. Top-N TFs only, or restructure the visualisation.
- [ ] **Caption + prose:** apply the nomenclature pass (`K562` → `K562 cells`, italicise gene names).

## 6. Post-revision

- [ ] Knit `paper/application_note.Rmd` cleanly (PDF + HTML) and verify all `\ref{}` cross-references resolve (no more `??`).
- [ ] Set up GitHub Action that auto-knits on every push so Pouria sees the rendered PDF directly from the PR (deferred — set up after first revision pass).

---

## Process going forward

This file is the seed of the PR description. Once merged, future PD feedback comes as **inline comments on the PR diff** — no more PDF round-trips. The PR review cycle is:

1. Pouria adds line comments / suggestions on github.com.
2. Karim `git pull` → reads comments in VSCode (GitHub PR extension) or browser → edits `.Rmd` → commits → pushes.
3. New commits appear live in the PR; threads resolved as addressed.
4. When approved → squash-merge → branch deleted.
