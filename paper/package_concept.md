# AlphaVaR Package Conceptual Framework

## Overview: AlphaGenome as a Multivariate Function

AlphaGenome (Avsec et al. 2026, *Nature*) implements a deep learning model that scores variant effects across ~11 regulatory modalities at single-base resolution. For a given variant, the model evaluates its effect on thousands of functional tracks (assay × cell-type combinations) in an exhaustive manner.

This document formalizes the mathematical and biological structure of AlphaVaR's design philosophy.

---

## I. AlphaGenome Output as a Multivariate Function

### Mathematical Model

AlphaGenome's `scoreVariant()` outputs a function sampled on a discrete grid. The CSV export represents this function as a relational table:

```
Variable 1 (Input):     scored_interval     [genomic context window, 1Mb default]
Variable 2 (Argument):  variant_id          [specific mutation: chr:pos:ref>alt]
Variable 3 (Parameter): output_type         [regulatory modality: ATAC, CHIP_TF, CHIP_HISTONE, CAGE, SPLICE_SITE, CONTACT]
Variable 4 (Parameter): biosample_name      [cell type or tissue: K562, liver, neural progenitor, ...]
Variable 5+ (Sub-Param, partial): transcription_factor, histone_mark, gene_name, ...
                               [only defined for specific values of output_type or biosample]

Output:             raw_score           [effect magnitude and direction; signed, scorer-dependent scale]
                    quantile_score      [signed rarity rank; |q| = extremeness, sign = direction; ~[-1, 1]]
```

**Core function (fully sampled):**
$$f(\text{interval}, \text{variant}, \text{output\_type}, \text{biosample\_name}) \rightarrow (\text{raw\_score}, \text{quantile\_score})$$

**Sub-functions (partially sampled):**
- If `output_type = "CHIP_TF"`: $f(\ldots, \text{transcription\_factor}) \rightarrow (\ldots)$
- If `output_type = "CHIP_HISTONE"`: $f(\ldots, \text{histone\_mark}) \rightarrow (\ldots)$
- If `output_type ∈ \{\text{RNA, SPLICE\_SITE}\}$: $f(\ldots, \text{gene\_name}) \rightarrow (\ldots)$
- If `biosample ∈ GTEx-derived`: $f(\ldots, \text{gtex\_tissue}) \rightarrow (\ldots)$

### Column Taxonomy (25 total)

All 23 non-score columns are AlphaGenome's **metadata columns** (`tidy_scores` output = metadata columns + 2 score columns); the categories below are AlphaVaR's finer analytical split of all 25.

| Category | Columns | Rank | AlphaGenome Role |
|---|---|---|---|
| **Input** | `scored_interval` | — | Genomic context window (1 Mb centered on variant) |
| **Argument** (perturbation) | `variant_id` | — | How the input is perturbed (the mutation being scored) |
| **Parameters (full-rank)** | `output_type`, `biosample_name` + variants (`biosample_type`, `biosample_life_stage`, `data_source`, `ontology_curie`) | Defined for all rows | Track descriptors: which assay × cell type to evaluate |
| **Sub-Parameters (partial-rank)** | `transcription_factor` (CHIP_TF only), `histone_mark` (CHIP_HISTONE only), `gene_id/name/strand` (RNA_SEQ / splice only), `junction_Start/End` (splice only), `gtex_tissue` (`data_source == "gtex"` only) | Sparse; NA outside context | Modality- or source-specific context: which TF, histone, gene, or GTEx tissue is measured |
| **Technical identifiers** | `track_name`, `Assay title`, `variant_scorer`, `track_strand`, `endedness`, `genetically_modified` | — | Track/scorer identifiers; not analysis variables |
| **Output** | `raw_score`, `quantile_score` | — | Effect magnitude (raw) and signed rarity (quantile) |

**Key insight:** The parameter columns (`output_type`, `biosample_name`) are **not user-selected inputs**. AlphaGenome exhaustively evaluates the variant against all tracks in its training set (BCL11A example: 32,898 rows spanning 3,883 distinct tracks and 714 biosamples). AlphaVaR then explores which combinations show the largest effects.

The full set of `output_type` values observed in real exports: `ATAC`, `CAGE`, `CHIP_HISTONE`, `CHIP_TF`, `CONTACT_MAPS`, `DNASE`, `PROCAP`, `RNA_SEQ`, plus splice variants (`SPLICE_JUNCTIONS`, `SPLICE_SITES`, `SPLICE_SITE_USAGE`).

### Nested Structure (Partial-Rank Parameters)

```
output_type
├─ CHIP_TF                          ← populated: transcription_factor
├─ CHIP_HISTONE                     ← populated: histone_mark
├─ RNA_SEQ / SPLICE_*               ← populated: gene_id, gene_name, gene_strand, junction_*
└─ ATAC / DNASE / CAGE / PROCAP /
   CONTACT_MAPS                     ← no modality sub-parameters

data_source
└─ "gtex"                           ← populated: gtex_tissue  (parallel tissue variable to biosample_name)
```

This nesting is **mathematically asymmetric**: Full-rank parameters (`output_type`, `biosample_name`) are always defined; partial-rank parameters require filtering by their parent (`output_type` for the modality entities, `data_source` for `gtex_tissue`).

---

## II. Two Generic Operations + One Special-Purpose Tool

Biological queries about variant effects map to **two generic statistical
operations** (Types A and B) plus **one special-purpose tool** (Type C, the
AlphaVaR Index).

**Types A and B** work on any variable — together they form AlphaVaR's
**(per, across) engine**, each operation parameterized by two variables:

- `per`  — the variable that defines the unit summarised (which group of rows): one
  variant, one locus/interval, one modality, one cohort, or the whole dataset.
- `across` — the variable being analysed:
  tissue, modality, variant, TF, gene, …

"Variant" is the most common choice of `per` in practice (because the typical use
case is variant interpretation), but locus, modality, or cohort are equally valid
choices of `per`. The current AlphaVaR API hardcodes `per = variant_id` in several places;
the snoopy-prism Nachtrag's `per` parameter generalizes this.

**Type C** is not a third member of this family. It is a heuristic causal-variant
ranker — a specific answer to one specific question (which variant is the most
likely causal driver?), with feature choices and weights that encode
*causality-relevant priors*, not generic aggregations. See § II.C for why it does
not generalize.

### Type A — Inferential: Localization

**Question:** For a given `per`, which elements of `across` carry
significantly higher/lower scores than the background?

**Statistical approach:** rank-based, non-parametric.
- 2 groups: Wilcoxon-Mann-Whitney $U$-test
- ≥3 groups: Kruskal-Wallis $H$ omnibus + post-hoc pairwise Wilcoxon (BH-adjusted)
- Enrichment: Fisher's exact test (one-vs-rest)

**(per, across) examples:**

| per | across | Question answered |
|---|---|---|
| one variant | `biosample_name` | Which tissues are significant for this variant? |
| one variant | `output_type` | Which modalities? |
| one locus / interval | `variant_id` | Which variants in this locus are significant? (ISM scan) |
| cohort (many variants) | `biosample_name` | Which tissues are enriched across the cohort? |
| `output_type` == "CHIP_TF" | `transcription_factor` | Which TFs (after subset)? |

**Functions:** `av_calc_enrichment()` (1-variable, one-vs-rest), `av_compare_groups()`
(2-variable, interaction), `av_compare_against_reference()` (2-variable, many-to-one). For
`av_compare_groups`, both `group_by` and `compare_by` are required — it is
inherently 2-variable.

### Type B — Descriptive: Specificity

**Question:** For a given `per`, how concentrated is the score distribution
across the elements of `across`?

**Statistical approach:** distribution concentration. Both metrics operate on a
per-element **magnitude** = max(|score|) within each element of `across`, which is
non-negative by construction regardless of the active score's sign.

- **Tau (τ) — Yanai et al. 2005, *Bioinformatics*:**
  $$\tau = \frac{\sum_{i=1}^{N} (1 - \hat{x}_i)}{N-1}, \quad \text{where} \; \hat{x}_i = \frac{x_i}{\max_j x_j}, \; x_i = \max(|\text{score}|) 	ext{ in element } i \text{ of across}$$
  - Range: $\tau \in [0, 1]$
  - $\tau → 0$: effect uniform across all elements (poly-)
  - $\tau → 1$: effect concentrated on one element (uni-)
  - **Why Tau, not CV** (the metric it replaced): the choice is *not* about sign —
    the old CV also operated on max(|score|) per element, so both are well-defined on
    non-negative input. Tau is preferred because it is **bounded to [0, 1]
    independent of N**, whereas CV's maximum is $\sqrt{N-1}$ (≈ 27 for 714
    biosamples) — so CV is **not comparable across variants or variables with
    different element counts**. Tau is also **directly interpretable** as a
    specificity index and is the **established literature standard** for
    tissue/expression specificity.
  - Intended on `quantile_score` (a comparable rarity rank across modalities). On
    `raw_score` the per-element max mixes incomparable magnitude scales across
    modalities, so the code emits a warning.

- **n_active:** Count of elements of `across` whose magnitude max(|score|) reaches a
  threshold (e.g., $\geq 0.95$ on `quantile_score`, the package-wide top-5% rarity
  tail). Discrete companion to Tau: how many elements carry a strong signal?

**(per, across) examples:**

| per | across | Question answered |
|---|---|---|
| one variant | `biosample_name` | Tissue specificity of the variant |
| one variant | `output_type` | Modality specificity of the variant |
| one variant within `output_type` == "ATAC" | `biosample_name` | Tissue specificity *within* a single modality (avoids cross-modality dilution — the case where rs1427407 appears broad on the mixed-modality Tau but is in fact erythroid-specific within ATAC) |
| one locus / interval | `biosample_name` | How tissue-concentrated is the locus signal? |
| cohort | `output_type` | How modality-concentrated is the cohort's effect? |

**Functions:** `av_calc_specificity(across = <variable>)` currently fixes `per = variant_id`
implicitly (it requires `obj$stats$summary[["variant_id"]]`). The planned `per`
parameter (snoopy-prism Nachtrag) generalizes this to any `per`.

### Type C — Special-purpose: Causal-variant ranking

Unlike Types A and B, Type C does **not** work on any variable: it does not
generalize across `(per, across)` choices. It is a **special-purpose tool for one
specific biological question**: among many candidate variants in a region, which is
the most likely causal driver of a phenotype?

**Why it is special-purpose, not generalizable.** The variant-causality question
has a long methodological tradition (CADD, REVEL, AlphaMissense, polygenic risk
scores) of combining multiple lines of evidence — effect magnitude, regulatory
annotation, tissue/modality priors, distance to gene. The AlphaVaR Index extends
this tradition with AlphaGenome's modality-resolved evidence. The features it
aggregates (TSS distance, region annotation, modality and biosample priors)
encode *causality-relevant priors*, not just summaries.

For other variables, the analogous "which X is the most credible" question either
collapses back into Types A and B, or steps outside AlphaGenome's scope:

| Question | Why it does not need a new Type-C generalization |
|---|---|
| "Which tissue is most likely the causal tissue?" | AlphaGenome predicts *where* the variant acts epigenomically, not which tissue mediates the phenotype. Phenotype-tissue inference requires external resources (GTEx eQTLs, FUMA/MAGMA). "Rank by aggregated effect magnitude" reduces to Type A enrichment / Type B `top_element`. |
| "Which modality is most likely the causal mechanism?" | Same asymmetry: AlphaGenome localizes the effect, the causal-mechanism claim needs phenotype-mechanism knowledge. The localization question is already a Type A. |
| "Which TF is most likely disrupted?" | Type A enrichment over `transcription_factor` (after CHIP_TF subset) is the right answer; no separate aggregator needed. |
| "Which gene is the most credible target?" | `av_element_summary(element = "gene_name")` (per-gene `av_summarize` + Fisher/Wilcoxon one-vs-rest) already answers this; it is a per-element ranking, useful but not a full Type-C analogue. |

So Type C, properly framed, is the AlphaVaR Index for variant ranking — full stop.
Q1 ("which variant is causal?") is its question; other "ranking" questions live
in Types A and B.

**Function:** `av_score_evidence()` (`across = variant_id`)

**Scope of the Index — what it does and does not claim.** The Index is a
*conditional* prioritization: it assumes the user has identified a candidate
locus and target gene (typically from GWAS / fine-mapping), and asks "among the
candidate variants in this locus, which has the strongest predicted regulatory
effect on the target gene?". It **does not** establish that the locus or gene is
the right one for the phenotype, nor that the top-ranked variant is causal for
the phenotype. Trait-level colocalization or functional validation is required
to bridge from prioritization to causality. Comparable tools (CADD, REVEL,
AlphaMissense) sit in the same conditional-prioritization category.

**Methods.** Two modes, chosen via `method = c("data_driven", "weighted")`:

- **`data_driven` (default; recommended for the paper's primary result).** Three
  data-derived multiplicative factors, no user-chosen priors:
  $$\text{Index} = \underbrace{\text{max\_abs\_score}}_{\text{strongest single signal}} \times \underbrace{\frac{\text{n\_sig\_tracks}}{\text{n\_tracks}}}_{\text{signal breadth / consistency}} \times \underbrace{\text{decay\_factor}}_{\text{gene proximity}}$$
  where:
  - `max_abs_score` = max(|score|) over all tracks. Rewards "best single track" —
    biologically sensible (disrupting one critical regulatory site can be the
    causal event) but rauschanfällig: with ~3883 tracks, some high-quantile
    values arise by chance.
  - `n_sig_tracks / n_tracks` (`confidence_modifier`) = fraction of tracks where
    `abs(quantile_score) ≥ 0.95`. Measures signal breadth. Multiplied with
    `max_abs_score`, it protects against single-track flukes: a fluke gives high
    `max` but low fraction, so the product stays small.
  - `decay_factor = exp(-ln(2) · |distance_to_tss| / decay_half_life)` (default
    half-life 50 kb). At 50 kb: 0.5; at 100 kb: 0.25; at 500 kb: ~0.001. **Can
    dominate the Index for distal variants** — a strong but distant effect is
    penalized severely. 50 kb is reasonable on average (median
    enhancer-promoter distance per ENCODE-cCRE) but underweights known long-range
    regulators (e.g. SHH/ZRS at ~1 Mb).

  Each factor individually is critique-able; the product is more robust because
  a variant must score reasonably on **all three** factors (effect strength, signal
  breadth, gene-anatomical relevance) to rank high.

  Used by `paper/run_pipeline.R`. **Sensitivity analysis recommended before
  submission**: vary `decay_half_life` over {25, 50, 100, 200} kb and confirm the
  top-ranked variant is stable; optionally compare `max_abs_score` to a top-k
  mean aggregator.

- **`weighted` (exploratory).** Same data signals plus multiplicative
  `region_weight × modality_weight × biosample_weight` priors. The priors
  are literature-backed (see `.default_evidence_weights`, with the
  `@references` block: ENCODE-cCRE, AlphaGenome, physiological biosample
  reasoning). Surfaced in the Shiny app as sliders for **sensitivity exploration**,
  not as result tuning.

**Scientific defensibility.** A composite score with user-tunable weights has
three known risks: researcher degrees of freedom, lack of falsifiability, and
reproducibility drift. They are mitigated by:

1. `data_driven` as the rigorous default (no priors).
2. Literature-backed `weighted` defaults, fixed before seeing the data.
3. Framing the Index as **prioritization heuristic**, not statistical inference
   (no p-values, no significance claims).
4. Sensitivity analysis when `weighted` is used — show ranking stability under
   ±20 % weight perturbation.
5. The Shiny slider must be framed explicitly as a sensitivity tool, not a
   tuning tool, to prevent p-hacking.

Comparable field scores (CADD etc.) derive their weights from machine learning
on labelled data; the AlphaVaR `weighted` mode is a hand-tuned heuristic. That
positioning must be honest in the paper.

### Composing operations: chaining versus joint

Operations from Section II can be combined in two genuinely distinct ways. They
answer different biological questions and are not equivalent.

**Sequential (marginal):** Run operations independently, accumulating outputs in
`$stats`. Each gives a separate, marginal answer.

```
av_calc_specificity(obj, per = interval, across = variant_id)   # Step 1: which variant dominates the locus?
av_calc_specificity(obj, per = variant_id, across = output_type)  # Step 2: which modality dominates that variant?
```

**Joint (compound across)** — a hypothetical alternative that treats
`across = (variant × modality)` as a single compound variable and asks
"is one cell of the cross-product dominant?". Considered and **rejected**: it
collapses two biologically distinct concentration questions into one
hard-to-interpret number, and no clear scientific question favours it over the
sequential decomposition. Not on the roadmap.

Sequential composition with the upcoming `per` parameter is the practical pattern.
There is no real speed gain from packaging the two calls into one (two grouping
passes are needed regardless), so a chain-wrapper is not pursued either.

---

## III. Biological Interpretation: Five Levels of Zoom

The same variables answer different biological questions depending
on which level is being examined. Each level can serve as **either variable** (`per`
or `across`) of the two generic operations (Types A and B) from Section II — what
changes is the biological reading, not the mathematics. Type C is variant-specific
and does not enter this matrix.

| Level | Metadata column(s) | Biological role |
|---|---|---|
| **0. Locus** | `scored_interval` | Where in the genome? (ISM use case; usually constant per variant, but variable in a locus-scan design) |
| **1. Mutation** | `variant_id` | Which specific perturbation? |
| **2a. Mechanism** | `output_type` | Via which regulatory mechanism? (chromatin, TF binding, transcription, splicing, …) — ⊥ to Tissue |
| **2b. Tissue** | `biosample_name`, `biosample_type` (`gtex_tissue` for GTEx tracks) | In which cell type / tissue? — ⊥ to Mechanism |
| **3. Entity** | `transcription_factor`, `histone_mark`, `gene_name` | Which specific molecular player? — nested in 2a (requires subset) |

Levels 2a and 2b are **orthogonal** (same zoom level) — a variant can affect ATAC
in liver AND ChIP in K562 independently. Level 3 is **nested within** level 2a.

**Typical (per, across) usage by level:**

- *Level 0 as `per`*: locus-wide specificity / locus-wide enrichment scans
- *Level 0 as `across`*: ISM — rank loci by aggregated effect
- *Level 1 as `per`*: the dominant variant-interpretation pattern (per variant, across tissue / modality / entity)
- *Level 1 as `across`*: the AlphaVaR Index (rank variants over a cohort)
- *Level 2a as `per`*: specificity within a modality (e.g., tissue specificity within ATAC) — avoids cross-modality dilution
- *Level 2b as `per`*: how do scores in K562 distribute across modalities?
- *Levels 2a/2b as `across`*: the localization / specificity questions Q2–Q3
- *Level 3 as `across`*: which TF / histone mark / gene drives the signal (after subset to the parent modality)
- *Level 3 as `per`*: rare — "per-TF" or "per-gene" view across variants; usually better expressed as Type A enrichment with Level 3 as `across` (after subsetting to the parent modality)

---

## IV. Mathematical vs. Biological Equivalence

### What's Mathematically Symmetric
`output_type` and `biosample_name` are **full-rank parameters** — both are populated for every row, and the comparison engine treats them identically:
- `av_compare_groups(group_by = "output_type", compare_by = X)` and `av_compare_groups(group_by = "biosample_name", compare_by = X)` use the same Wilcoxon/KW machinery (recall both `group_by` and `compare_by` are required).
- The two arguments can be **swapped** (`group_by` ↔ `compare_by`) to reverse the biological question.
- Symmetric here means *handled identically by the function*, not *interchangeable in meaning*: `output_type` and `biosample_name` partition the data along orthogonal variables.

### What's Not Symmetric
`transcription_factor`, `histone_mark`, `gene_name` are **partial-rank** — they're only populated within specific subsets:
- `transcription_factor` only exists where `output_type == "CHIP_TF"` (~8% of rows)
- Using them as `group_by` without first filtering silently drops NAs, introducing bias
- They are **nested sub-parameters**, not full-rank parameters

### Paper Argument
For the localization and specificity questions (Types A and B), the package's
design achieves **mathematical unification** — one statistical machinery (the
**(per, across) engine**) applies across all biological variables (variant, locus,
tissue, modality, TF, gene), parameterized by a `(per, across)` pair. Changing the
biological question is a matter of swapping the `per` and `across` variables, not
switching to a different statistical apparatus. The AlphaVaR Index (Type C) sits
alongside this generic framework as a special-purpose causal-variant prioritizer,
deliberately not generalized to other variables because the analogous questions on
tissues or
mechanisms cross into phenotype-causal inference, which is outside AlphaGenome's
scope.

---

## V. Current State: Gaps and Proposed Solutions

| Gap | Current | Proposed | Rationale |
|---|---|---|---|
| Type B (specificity) is limited | ~~`av_calc_pleiotropy()` hardcoded to `tissue_col="biosample_name"`~~ | **Done:** `av_calc_specificity(across = <variable>)` | All metadata columns deserve specificity analysis (modality, TF, gene), not just tissue |
| CV is a poor specificity index | ~~CV used for pleiotropy~~ | **Done:** Tau (Yanai 2005) + n_active | Tau is bounded [0,1], interpretable, mean-insensitive, literature-standard; CV is unbounded and explodes near zero mean. (Not a sign issue: both operate on max(\|score\|) per element.) |
| `per` parameter hardcoded to variant | ~~`av_calc_specificity` implicitly fixed `per = variant_id`; biosample special-case summary merge~~ | **Done (2026-05-28):** `av_calc_specificity(per, across)` — explicit `per` parameter; biosample special case removed; output table keyed by `per`. All consumers (`av_score_evidence`, `av_plot_pleiotropy_impact`, `paper/run_pipeline.R`, `inst/rmd/report_master.Rmd`, `inst/shiny/AlphaVaR/app.R`) already read from `$stats$specificity[[across]]` and required no changes. Backward compat verified: default `per = "variant_id"` reproduces pre-refactor Tau exactly. | Type B is now fully parametrized over both `per` and `across`. **Empirical finding from BCL11A smoke test**: per-modality Tau does *not* expose the expected erythroid signal — even within ATAC alone, tissue Tau is low (0.043) and the top tissue is "sciatic nerve". This is a methodologically important confirmation that erythroid selectivity for rs1427407 is captured by *enrichment* (Type A, Panel B), not by *concentration* (Type B). |
| Limit of Type C: it is variant-specific by design | `av_score_evidence` (`across = variant_id`) + `av_element_summary(element = "gene_name")` (a per-element aggregator over `av_summarize` + one-vs-rest tests) | **Not a gap to close.** Generalizing Type C to tissues, modalities, or TFs either reduces to Types A/B (which already answer it) or steps outside AlphaGenome's epigenomic-localization scope into phenotype-tissue or phenotype-mechanism inference, which requires external resources (GTEx eQTLs, FUMA/MAGMA). The paper should state this scope boundary explicitly | Honest scope, not feature debt |
| Type A exploration is manual | `av_compare_groups()` requires repeated calls to scan all variable pairs | `av_scan_variables(variables = [...])` automates pairwise & comparative scans | Portfolio overview for exploratory analysis |
| Application note lacks framework | Paper describes functions layer-by-layer | Reorganize intro/methods around the 3-operation × (per, across) framework + zoom hierarchy | Clearer biological logic; simpler for readers to map questions → functions |
| Gene_name treated as universal | Code assumes `gene_name` works like `output_type` | Explicit guidance: `gene_name` requires `av_subset(output_type ∈ {RNA, SPLICE})` first | Prevents silent errors from NAs |

---

## VI. Proposed Paper Structure

### Introduction
1. AlphaGenome background + the interpretive challenge (thousands of tracks across many variables)
2. Five biological zoom levels (Locus → Mutation → Mechanism ↔ Tissue → Entity)
3. AlphaVaR's unifying principle: two generic operations (Localization, Specificity) × two variables (`per`, `across`) for localization questions on any variable, plus one special-purpose tool (the AlphaVaR Index) for the well-defined causal-variant ranking question

### Methods / Implementation
1. The mathematical model (multivariate function, full vs. partial-rank parameters)
2. The (per, across) parameterization and its (currently partial) realization in the API
3. Type A statistics (Wilcoxon/KW, Fisher)
4. Type B statistics (Tau, n_active) — including the cross-modality dilution caveat
5. Type C: the AlphaVaR Index as the `across = variant_id` ranking instance
6. AlphaVaR software architecture (S3 AlphaVarSet, function layers)

### Application
1. BCL11A / rs1427407 as walkthrough (demonstrate Types A and B at multiple zoom levels, plus the AlphaVaR Index for the variant-causality claim)
2. Figures: modality enrichment (Type A), tissue enrichment (Type A), TF drill-down (Type A after subset), specificity (Type B; include modality-restricted specificity if `per` parameter is in by submission), AlphaVaR Index (Type C)
3. Conditioning example: does the modality result change across tissues? (Type A, 2-variable `av_compare_groups`)

### Discussion
1. Comparison to other tools
2. Limitations (discrete sampling; max-aggregation track-count bias; ISM not yet in examples; AlphaVaR Index intentionally not generalized beyond variants — phenotype-tissue and phenotype-mechanism causal inference are explicitly outside scope)
3. Scope boundaries: AlphaVaR localizes epigenomic variant effects (Types A and B over any variable); phenotype-tissue or phenotype-mechanism causal inference is outside scope and requires external resources (GTEx, FUMA/MAGMA)
4. Future: snoopy-prism `per` parameter (Type B generalization), `av_scan_variables()` (Type A automation)

---

## VII. References & Terminology

- **AlphaGenome:** Avsec et al. (2026). *Nature*. https://github.com/google-deepmind/alphagenome
- **Tau (tissue specificity):** Yanai et al. (2005). *Bioinformatics* 21(5): 650–659. https://doi.org/10.1093/bioinformatics/bti042
- **Rank-biserial correlation:** https://en.wikipedia.org/wiki/Rank-biserial_correlation (effect size for Mann-Whitney)
- **Benjamini-Hochberg FDR:** Benjamini & Hochberg (1995). *J. Royal Stat. Soc.* 57(1): 289–300
