# Bioinformatics Application Note style rules

Derived from 54 Oxford *Bioinformatics* App Notes (2022-2025). Tags: **STRICT** (>=80 % of corpus), **COMMON** (50-80 %), **OPTIONAL** (<50 %).

## Hard numeric targets

| Section | Median wc | Q1-Q3 | Frequency | Tag |
|---|---|---|---|---|
| Abstract (SUMMARY + AVAILABILITY) | 144 | 112-184 | 54/54 | STRICT |
| Introduction | 429 | 297-670 | 52/54 | STRICT |
| Implementation | 685 | 362-937 | 47/54 | STRICT |
| Application / Results | 286 | 0-747 | 32/54 | COMMON |
| Discussion / Conclusion | 112 | 0-273 | 38/54 | COMMON |
| **Total body** | **1981** | **1372-2518** | 54/54 | STRICT, cap ~2000 |

Mean sentence ~33 words. First-person "we" 7x in body. Hedge words ~2x. Abstract carries **zero** citations.

## Argumentation archetypes (pick one spine)

1. **Scales-known-method** (n=17). *"X is the standard but breaks at modern scale; we re-engineer it N-fold faster."* Document wall-clock numbers in body.
2. **Fills-language-or-ecosystem-gap** (n=14). *"X dominates in L1; we deliver an L2-native port that plugs into [scverse/Bioconductor]."* Match canonical results, add ergonomic wins.
3. **Fixes-statistical-or-methodological-flaw** (n=9). *"X is widely used but [defect]; we [replace step | quantify damage]."* Quote the cost of the original bias.
4. **First-tool-for-class** (n=8). *"New assay/community X has no purpose-built tool; we present the first."* Cite tangential precursors.
5. **Integration-or-wrapper-pipeline** (n=11). *"Doing X currently requires assembling A+B+C; we wrap them in one CLI / Shiny / Nextflow."* No new algorithm needed.
6. **Maintenance-and-update** (n=6, subset of 1). *"X is widely adopted; here we document the major rewrite."* May skip Discussion.

## Citation density rules

- Introduction: **2.85 cites / 100w** (cluster the gap-claim here). STRICT.
- Implementation: **0.78 / 100w** (cite algorithm and dependencies, nothing else). STRICT.
- Discussion: **0.40 / 100w** (near cite-free). COMMON.
- "Cite-but-don't-benchmark" is conventional: 41/54 papers enumerate competitors in the Intro without a head-to-head table.

## Figure conventions

- **1 figure** per paper, multi-panel composite (workflow schematic + 1-2 result panels). STRICT.
- Caption length **107 words median** (IQR 65-157). Methodological details (parameters, dataset IDs, statistical test) live in the caption. COMMON.
- Tables in body rare (9/54). Reserve for tool-comparison feature matrices.

## What to put in supplements (44/54 ship one)

| Component | Frequency | When required |
|---|---|---|
| Code repository link | 52/54 STRICT | Always |
| Extended methods | 40/54 COMMON | Algorithmic novelty overflowing body |
| Benchmark tables / extra figures | 31/54 COMMON | Many conditions or competitors |
| Vignette / tutorial | 18/54 OPTIONAL | More frequent for R/Bioc packages |
| No supplement attached | 10/54 OPTIONAL | Simplest tools; GitHub docs only |

## Prose patterns to copy

- *"Here, we present X, a Y that Z"* — contribution announcement. STRICT.
  Example: "here we created Pharokka as a one-line tool tailored to phages" [36453861].
- *"X is widely used but [defect]"* — correctness-fix lead. COMMON.
  Example: "However, STAMP has not been updated since 2015" [37527009].
- *"To the best of our knowledge, no [language]-native X exists for Y"* — gap claim [37669147]. COMMON.
- *"We anticipate that X will [facilitate/enable] Y"* — forward-looking closer. COMMON.
  Example: AlphaPulldown [36413069], Admix-kit [38490256].
- *"Currently, X handles [restriction]"* — explicit non-goal sentence (14/54). COMMON.
  Example: survex right-censored single-event only [38039146].

## What App Notes do NOT do (negative-space permissions)

Tolerated absences — **OPTIONAL omissions, not requirements to add**:

- No head-to-head benchmark against every competitor named in the Intro (41/54 skip).
- No runtime / memory benchmark in body (33/54 omit; only speed-up archetype documents it).
- No real biological discovery (27/54 ship only a demo on a published dataset).
- No GUI for non-coders (14/54 are CLI-only).
- No separate Discussion / Limitations (16/54 fold into Conclusion).
- Methods derivations relegated to Supplement (22/54).

If the writer omits all six, the draft still matches corpus convention. If any are included, defend against the 2000-word cap.

## Quotable moves

- Gap-by-enumeration: *"Per-reference coverage is typically calculated in an ad-hoc manner, with each software package providing its own implementation."* [40193404]
- Stale incumbent: *"However, STAMP has not been updated since 2015, indicating that it is unable to integrate the most recent advances in DA analysis."* [37527009]
- Contribution beat: *"Unlike stand-alone genome browsers such as JBrowse, the igv.js viewer is a component designed explicitly to be embedded in and controlled by enclosing web applications."* [36562559]
- Correctness fix: *"There is no statistical justification for doing this, and the sampling error introduced during this process yields lower accuracy coefficients."* [39585730]
- Quantified speed-up: *"In practice, using PyHMMER to annotate a large protein set on a six-core machine reduced the runtime by 72%."* [37074928]
- Forward-looking closer: *"Importantly, this approach now opens up the application of several popular haplotype-based selection statistics to more species where phase information is challenging to know or infer."* [38180866]

## How to use this skill

Look up rules by section name. STRICT rules describe >=80 % corpus convention; override only with explicit reviewer-facing justification. COMMON rules are the safe default but the writer may invert with a one-sentence rationale. OPTIONAL rules depend on tool type (R/Bioc vs CLI, novel algorithm vs wrapper). Fix one archetype as the through-line; rewrite drafts that mix archetypes. Quotable moves are starter sentences — adapt, do not copy. Numerics trace to `aggregate_stats.md`; quotes to `synthesis.md` §9.
