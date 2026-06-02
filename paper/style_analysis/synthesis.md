# Bioinformatics Application Note: corpus synthesis

## 1. Corpus snapshot

**N = 54 analyzable App Notes** (25 Stratum A theme-similar + 29 Stratum B stylistic exemplars; 55 records, one stub excluded — see §10). PubMed query: `"Bioinformatics"[Journal] AND ("2022/01/01":"2025/12/31"[PDAT])`, restricted to PII prefix `bta*` and abstracts containing a `SUMMARY` label. Stratum A = top 25 by Relative Citation Ratio (RCR) among hits for variant-effect / genome-annotation / regulatory keywords; Stratum B = top 30 by RCR among the rest. Date of search: 2026-05-29.

For each paper an LLM agent extracted: argument skeleton (problem, gap, contributions, non-goals, validation), through-line (`rote_faden`), conspicuous absences (`negative_space`), 1-3 quotable sentences, and supplement metadata. Section word counts, citation density, and figure/table counts were measured deterministically by XML/regex (see `preprocess_papers.py`); those numbers are taken verbatim from `references/aggregate_stats.md`.

Twelve high-visibility papers anchor the corpus and recur in this synthesis:

| PMID | Tool | One-line |
|---|---|---|
| 36525368 | YaHS | Hi-C scaffolder; novel normalized contact matrix |
| 40193404 | CoverM | Unified per-contig and per-genome coverage |
| 36453861 | Pharokka | One-line phage genome annotation |
| 36562559 | igv.js | Embeddable JavaScript IGV |
| 37527009 | ggpicrust2 | R wrapper for PICRUSt2 downstream DA |
| 37669147 | PyDESeq2 | Pure-Python DESeq2 reimplementation |
| 37713472 | AFsample | Dropout + massive sampling for AF-Multimer |
| 38180866 | selscan 2.0 | Unphased reformulations of iHS/nSL/XP-EHH |
| 37171891 | NanoPack2 | Rust rewrite of long-read QC suite |
| 36645249 | Cytoscape.js | Seven-year update note |
| 38970377 | InstaPrism | Derandomized BayesPrism deconvolution |
| 37021934 | SAI-10k-calc | Classifies SpliceAI delta scores into aberration types |

## 2. Section structure and word counts

| Section | Median wc [Q1-Q3] | Frequency |
|---|---|---|
| Abstract | 144 [112-184] | 54/54 |
| Introduction | 429 [297-670] | 52/54 |
| Implementation | 685 [362-937] | 47/54 |
| Application | 286 [0-747] | 32/54 (59%) |
| Discussion | 112 [0-273] | 38/54 (70%) |
| Availability | 0 (inline in Abstract) | 2/54 as own section |
| **TOTAL body** | **1981 [1372-2518]** | 54/54 |

Abstract is universal and structured (`SUMMARY` + `AVAILABILITY AND IMPLEMENTATION` was the inclusion filter). Introduction is near-universal. Implementation, Application, and Discussion are **optional**: 13 % of papers fold implementation into other sections, 41 % omit a separate Application/Results section, and 30 % skip Discussion altogether. snipit (PMID 39137137) even omits the Introduction. The journal enforces a body cap around 2000 words; the upper-Q3 of 2518 reflects journals allowing longer App Notes for major releases (Cytoscape.js, NanoPack2, MIDAS2). Stratum A papers run ~17 % longer than B, mainly via larger Implementation sections.

## 3. Argumentation archetypes (rote_faden clusters)

Manual clustering of the 54 through-lines yields five recurring archetypes. Numbers sum to >54 because seven papers blend two archetypes (e.g. lefser is both a *language port* and a *correctness fix*).

### A. **Scales-known-method** (n = 17)
A widely used method is correct but too slow, memory-bound, or otherwise non-deployable at modern data scale. Re-implement, vectorize, or move to a faster language; keep the algorithm. Template: *"X is accepted as the standard but Y workload exceeds its capacity; we re-engineer X to do the same thing N-fold faster on contemporary data."* Examples: YaHS (36525368), NanoPack2 (37171891), ABodyBuilder3 (39363504), grenedalf (39185959), InstaPrism (38970377), PyHMMER (37074928), OLS4 (40323307), MIDAS2 (36321886), JAX-RNAfold (40279486), AFsample (37713472), NMRtist (36723167), Plassembler (37369026), Pharokka (36453861), POCP-nf (38561180), CoverM (40193404), MacFrag (36637187), PanKmer (37846049).

### B. **Fills-language-or-ecosystem-gap** (n = 14)
Method X exists in language/environment L1, but the user base now works in L2 (typically Python -> R/Bioc, or web-only -> CLI/R/Python). Port faithfully, then add ergonomic improvements. Template: *"X is dominant but unavailable in L2; we deliver an L2-native implementation that integrates with the L2 ecosystem."* Examples: PyDESeq2 (37669147), lefser (39585730), PyHMMER (37074928), ggpicrust2 (37527009), FungiFun3 (39576688), rGREAT (36394265), doubletrouble (39862387), semla (37846051), ggkegg (37846038), AlphaPulldown (36413069), survex (38039146), itol.toolkit (37225402), DEP2 (37624922), circularMT (39002115).

### C. **Fixes-statistical-or-methodological-flaw** (n = 9)
The community uses a tool whose default pipeline embeds an avoidable error (missing multiple-testing correction, biased estimator, brittle thresholding). The new tool either rebuilds with the fix or audits the field and quantifies the damage. Template: *"X is widely used but [specific defect]; we replace the flawed step with [correction] and demonstrate the magnitude of the original bias."* Examples: lefser (39585730, bootstrap+noise removal), grenedalf (39185959, unbiased Pool-seq estimators), panqc / Mtb pan-genome audit (40341387), actifpTM (40080667, ipTM reweighting), selscan 2.0 (38180866, unphased reformulations), Codetta (36511586), argNorm (40238188), SAI-10k-calc (37021934), PICRUSt2-SC (40293718, stale database).

### D. **First-tool-for-class** (n = 8)
The problem class itself is new — driven by a new assay, a new data modality, or an underserved community — and no prior tool fits. Cite tangential precursors, then position as the first proper solution. Template: *"New data modality / underserved problem X has no purpose-built tool; we present the first."* Examples: NcPath (36525367, integrated miRNA+lncRNA+mRNA pathway DB), bin2cell (39250728, Visium HD 2 µm reconstruction), Admix-kit (38490256, admixed-population toolkit), scFates (36394263, bifurcation statistics), tidk (39891350, de novo telomeric repeat discovery), tttrlib (39836627, unified FIS+SMS framework), GSLab (40233242, post-SimFCS phasor), JAX-RNAfold (40279486, scalable differentiable folding for mRNA design).

### E. **Integration-or-wrapper-pipeline** (n = 11)
The components exist but are fragmented; the contribution is glue plus opinionated defaults plus a single-command UX. No new algorithm. Template: *"Doing X currently requires assembling A, B, C; we wrap them in one Nextflow / Shiny / CLI with sensible defaults."* Examples: POCP-nf (38561180), SpectroPipeR (39985446), aPEAR (37935424), IntelliGenes (38096588), P-DOR (37701995), igv.js (36562559), snipit (39137137), itol.toolkit (37225402), AlphaPulldown (36413069), PICRUSt2-SC (40293718), ggpicrust2 (37527009).

### F. **Maintenance-and-update release** (n = 6, subset of A)
A version-N+1 paper for an established package. Coverage is the "what changed since vN", not a new claim. Template: *"X is widely adopted; here we document the major rewrite/expansion and its rationale."* Examples: Cytoscape.js 2023 (36645249), NanoPack2 (37171891), OLS4 (40323307), FungiFun3 (39576688), DEP2 (37624922), PICRUSt2-SC (40293718), ReMASTER (38195927). These papers often skip a Discussion and stretch the Implementation section.

## 4. Negative space: what App Notes do NOT do

A clear pattern emerges from the 54 `negative_space` fields: App Notes consistently omit material that journal-length papers would require, and the journal tolerates it. Six recurring absences:

| Absence | Count | Why tolerated | Example PMIDs |
|---|---|---|---|
| **No head-to-head benchmark against all named competitors** | 41/54 | Long competitor lists in the Intro routinely never resolve to a comparison table; one or two head-to-heads is the convention | 36525367, 36883694, 39891350, 38039146, 40193404, 37624922, 38195927, 39836627 |
| **No runtime / memory benchmark** | 33/54 | Speed claims are accepted on assertion when a faster language is named (Rust, C++); only the "speed-up" archetype documents wall-clock numbers | 36883694, 38096588, 37527009, 39576688, 37624922, 40323307, 37846038, 36645249 |
| **No real biological discovery** | 27/54 | The contribution is the tool; a demo figure on a published dataset is sufficient. Discovery is left to downstream users | 40293718, 36394263, 36321886, 37624922, 37527009, 38195927, 37935424, 37225402, 37846051 |
| **No GUI / non-coder UI** | 14/54 | The reviewer base is presumed bioinformatics-literate; CLI + R/Python is the default deliverable | 39891350, 36321886, 36413069, 36453861, 39585730 |
| **No Discussion / Limitations paragraph** | 16/54 | A 2000-word cap forces choice; "future work" sentences in the Conclusion absorb most limitations | 36321886, 36453861, 36562559, 37713472, 39137137 |
| **Methods or benchmark relegated to Supplement** | 22/54 | The Supplement is the safety valve: derivations, parameter sweeps, additional comparisons live there without inflating the body | 36525368, 36394263, 36394265, 39185959, 39250728, 37846051, 36413069 |

These are **permissions, not deficiencies**. A writer producing an App Note can omit these and still match corpus convention. Conversely, including all of them risks exceeding the body cap.

## 5. Citation patterns

| Section | Cites/100w (all) | Stratum A | Stratum B |
|---|---|---|---|
| Abstract | 0.0 | 0.0 | 0.0 |
| Introduction | **2.85** | 2.97 | 2.72 |
| Implementation | 0.78 | 0.89 | 0.59 |
| Application | 0.88 | 0.61 | 1.06 |
| Discussion | 0.40 | 0.37 | 0.92 |

Citations cluster three-fold in the Introduction, where the gap-claim is built. Implementation cites methods used (algorithm references, library dependencies). Discussion is nearly cite-free. The Abstract carries zero citations by Oxford convention.

**Cite-but-don't-benchmark** is endemic. Tools listed as competitors in the Intro are routinely absent from any quantitative comparison: NGenomeSyn cites Jcvi/SynVisio/plotsr but compares to none; NcPath names MIENTURNET/miRNet/DIANA-mirPath without a comparison table; survex cites DALEX/iml as direct comparators but benchmarks neither; tttrlib names PAM/FRETBursts/FLIMfit and benchmarks none. The convention is *establish the gap by enumeration, not by head-to-head*.

## 6. Figure and caption conventions

- **1 figure** per paper (median, IQR 1-1); 54/54 papers have at least one figure
- **0 tables** in the body (median); 9/54 papers include a table
- **107-word captions** (median, IQR 65-157) across 66 captions
- Multi-panel composite is the dominant figure format. A typical figure pairs a schematic of the workflow with one or two result panels (benchmark curve, demonstration output, network/locus view). Caption text often carries methodological details (parameter values, dataset identifiers, statistical test) that did not fit the body.
- Single tables, when present, are typically tool-comparison feature matrices (Stratum B convention).

## 7. Supplement typology

44/54 papers (81 %) ship supplementary material; format distribution is zip × 20, pdf × 19, docx × 4, xlsx × 1 (papers may have multiple).

| Component | Count | Typical content |
|---|---|---|
| Code repository link (GitHub / Bioconda / Zenodo) | 52/54 | Always present; counted as supplement by convention |
| Extended methods | 40/54 | Derivations, parameter sensitivity, full pipeline diagrams |
| Benchmark tables / extra figures | 31/54 | Per-dataset breakdowns, additional competitors, scaling curves |
| Vignette / tutorial / worked example | 18/54 | More frequent in R/Bioconductor packages |
| No supplement attached | 10/54 | Smallest / simplest tools; documentation on GitHub only |

A supplement becomes **required** when the paper claims (a) algorithmic novelty whose details overflow the body (YaHS contact matrix, JAX-RNAfold derivations, grenedalf estimators), (b) a parameter sweep or benchmark across many conditions (selscan 2.0 power curves, panqc cross-species tables), or (c) reproducibility code for a non-trivial pipeline (Plassembler Snakemake, PICRUSt2-SC builds). PMC's Proof-of-Work challenge blocked programmatic download of the supplement files themselves; characterization here is from JATS caption metadata only.

## 8. Prose patterns

Mean sentence length: **33.6 words** (IQR 30.4-36.9). This is high for general scientific prose and reflects information-dense compound sentences typical of App Notes. First-person "we/our/us" appears a median **7 times** in the body (Stratum A 10, Stratum B 7); the journal accepts first-person. Hedge words ("may", "could", "appears", "suggests") are sparse — median 2 per body — consistent with the assertion-heavy voice. Passive constructions appear 16 times (median).

**Recurring formulae:**
- *"Here, we present X, a Y that Z"* — the standard contribution announcement. Variants: "Here we introduce circularMT..." (39002115), "we developed AlphaPulldown..." (36413069), "here we created Pharokka..." (36453861).
- *"We anticipate that X will [accelerate / facilitate / enable] Y"* — the forward-looking closer. Examples: AlphaPulldown (36413069), Admix-kit (38490256), NMRtist (36723167).
- *"To the best of our knowledge, no [existing | python-native | open-source] X exists that Y"* — the gap claim. Examples: PyDESeq2 (37669147), tttrlib (39836627).
- *"X is widely used but [defect]"* — the correctness-fix lead. Examples: lefser (39585730), grenedalf (39185959), Codetta (36511586).

## 9. Quote bank

Clustered by rhetorical move. Each quote is verbatim from the corpus, attributed `[PMID]` with DOI suffix `10.1093/bioinformatics/`.

### Gap-by-enumeration (open the Intro)
- "Each of these has its own limitations, and the results are affected by various factors such as genome complexity and repeat content, Hi-C library preparation and sequencing coverage." [36525368] btac808
- "Despite their importance, few tools exist to identify telomeric repeats bioinformatically, and most only search for known or user-specified single telomeric repeats." [39891350] btaf049
- "Yet, to the best of our knowledge, there is currently no available python-native package for DEA with generalized linear models on bulk RNA-seq data." [37669147] btad547
- "Per-reference coverage is typically calculated in an ad-hoc manner, with each software package providing its own implementation and specific definition of coverage." [40193404] btaf147

### Stale-incumbent (justify a maintenance release)
- "However, STAMP has not been updated since 2015, indicating that it is unable to integrate the most recent advances in DA analysis." [37527009] btad470
- "However, MCScanX is no longer actively maintained, and its classification scheme does not include transposon-derived duplications." [39862387] btaf043
- "However, maintenance and updates for this software were discontinued in 2021, prompting developers to create alternative phasor analysis tools." [40233242] btaf162

### Contribution announcement (the "here we present" beat)
- "Inspired by Prokka, here we created Pharokka as a one-line tool tailored to phages that provides annotations in a fast, scalable and consistent fashion." [36453861] btac776
- "Here we introduce circularMT, a desktop and command line application for producing high-quality circular and linear maps of mitochondrial genomes." [39002115] btae450
- "Unlike stand-alone genome browsers such as JBrowse, the igv.js viewer is a component designed explicitly to be embedded in and controlled by enclosing web applications." [36562559] btac830

### Correctness fix (the methodological intervention)
- "There is no statistical justification for doing this, and the sampling error introduced during this process yields lower accuracy coefficients." [39585730] btae707
- "If conclusions of studies depend on numerical values of Tajima's D computed with PoPoolation, we recommend reanalyzing the data." [39185959] btae508
- "Despite analyzing an identical population of 151 Mtb isolates, results across parameter combinations varied widely, with accessory gene estimates ranging from 277-3602 and core genes from 2868-3833." [40341387] btaf219

### Scope hedge (the "non-goal" sentence)
- "If the genome contains very long telomeric repeat units (as in some fungi) or the telomeres are composed of alternative structures as in Drosophila and most flies, or HORs, tidk will not be able to find the canonical repeat unit in most cases." [39891350] btaf049
- "Note that this method only produces equal scores when predictions have similar confidence levels; it cannot boost an overall low-confidence prediction to a high-confidence one." [40080667] btaf107
- "Currently, 'survex' handles the most common case of right-censored data with a single type of event." [38039146] btad723
- "PICRUSt2-generated functional predictions are therefore recommended as a hypothesis-generating tool and not as the sole piece of evidence for associations between a function and biological phenomena." [40293718] btaf269

### Quantified speed-up (the headline result for archetype A)
- "Plassembler was faster than Unicycler for every sample for the 20 simulated isolates and six real read sets samples for all thread counts, yielding a 3- to 10-fold speed improvement." [37369026] btad409
- "In practice, using PyHMMER to annotate a large protein set on a six-core machine reduced the runtime by 72%." [37074928] btad214
- "OLS4 dataloads for the complete set of ontologies take on average 6% of the time used by OLS3." [40323307] btaf279

### Forward-looking closer
- "We anticipate it will help the structural biology community unlock the full potential of artificial intelligence-based structure prediction." [36413069] btac749
- "We anticipate that our software package and workflows will facilitate greater inclusion of admixed individuals in future genetic studies." [38490256] btae148
- "Importantly, this approach now opens up the application of several popular haplotype-based selection statistics to more species where phase information is challenging to know or infer." [38180866] btae006

## 10. Limitations of this analysis

- **Corpus skew toward recently cited tools.** Stratum A and B were both ranked by RCR; very recent papers (2025) have lower RCR and are under-represented, despite being included by date.
- **Supplement Proof-of-Work block.** PMC blocked programmatic download of supplement files; §7 is grounded only in JATS caption metadata, not file contents. Vignette/benchmark booleans rely on the LLM agent's reading of supplement notes, not full file inspection.
- **Single-pass LLM extraction.** Each paper was processed by one of eight extractor agents (`_source: agent_1..agent_8`); inter-annotator variance was not measured. The qualitative clusters in §3 and §4 reflect one researcher's grouping of those extractions.
- **One paper unprocessable.** PMID 36370083 (Paragraph, antibody paratope prediction) had no PMC-XML full text and was excluded; all numerics in §2 and §5 are over N=54.
- **Bias against pure-NLP / pure-imaging notes.** The corpus filter required the `SUMMARY` abstract label, which is universal in Oxford App Notes but rare in Letters and Original Papers; this is intentional but means findings should not be extrapolated outside the App Note format.
- **No discriminative analysis between archetypes.** §3 clusters are descriptive; no test of whether section-length distributions differ across archetypes was performed.
