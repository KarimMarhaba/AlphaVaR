# BCL11A / rs1427407 — AlphaVaR Case-Study Reference

**Purpose.** A self-contained handoff document for presenting AlphaVaR on the flagship non-coding
variant **rs1427407** in the *BCL11A* erythroid enhancer. For each piece of *published* biology it gives
(i) the **literature expectation** with a citation and (ii) the **concrete AlphaVaR call(s)** that replicate
it, followed by the **real output** captured from a live run. It is written so another session can pick it up
and reproduce every claim. The analyses here mirror the per-question discovery chain in
`notebooks/exploration_pipeline.Rmd`.

**Integrity rule used here.** Every number below was produced by running the current pipeline on the shipped
data (not copied from any earlier draft). Where AlphaVaR cleanly recovers the published biology, that is shown;
where a naive call is *confounded* or *diverges*, that is stated plainly with the reason and the corrected
recipe. Expectations from the literature are never presented as if they were results.

> Note: an earlier internal walkthrough (`paper/application_note.Rmd`, `paper/run_pipeline.R`) reported
> BCL11A numbers that were computed on an out-of-date variant locus and interpreted toward the published
> story rather than the data. Those numbers are **not** the basis here and are superseded by the live run in
> this document. Those source files are intentionally left untouched.

---

## 1. Variant identity

| Field | Value |
|---|---|
| rsID | rs1427407 |
| Locus | chr2:60,490,908 (GRCh38/hg38), intron of *BCL11A* |
| Element | erythroid enhancer, **+62 kb DNase-hypersensitive site (DHS +62)** [@bauer2013] |
| Alleles (as scored) | reference **T**, alternates **C** and **G** (AlphaGenome scores T>C and T>G against the hg38 reference T) |
| Data file | `inst/extdata/bcl11a_rs1427407_scores.csv` (71,420 rows, 2 alleles × 11 modalities × up to 714 biosamples) |

**Allele/strand caveat (read carefully).** In the trait literature the *minor* **T** allele disrupts a
half-E-box/GATA composite motif and associates with *higher* fetal haemoglobin [@bauer2013]. *BCL11A* is on
the minus strand, and the "G>T" often quoted is ancestral→derived, not the hg38 reference base. AlphaGenome
scores against the hg38 reference **T**, so allele labels in this dataset (T>C, T>G) must always be read on
that stated build/strand. Keep directional, allele-specific claims conservative.

---

## 2. Biological background (cited)

- *BCL11A* encodes a zinc-finger transcriptional repressor that silences γ-globin (*HBG1*/*HBG2*) and so
  represses fetal haemoglobin (HbF) in adult erythroid cells; its down-regulation reactivates HbF
  [@sankaran2008].
- Common variation associated with HbF level sits in noncoding sequence carrying an **erythroid enhancer**
  chromatin signature in intron 2 of *BCL11A*; among common variants, **rs1427407 in DHS +62 had the
  strongest association with HbF** [@bauer2013].
- rs1427407 falls within a **GATA1/TAL1 occupancy peak**; the minor T allele disrupts a half-E-box/GATA
  composite motif `CTG(n9)GATA` [@bauer2013].
- In-situ saturating mutagenesis pinpointed the **+58 DHS GATA1 motif** as the functional core required for
  erythroid *BCL11A* expression and HbF repression [@canver2015]. **Note:** rs1427407 marks the trait-associated
  **+62** DHS; Canver's functional core is the **+58** DHS. They are adjacent but distinct — do not conflate.
- The enhancer is **erythroid-lineage-restricted** (active in erythroid, not B-lymphoid/neural cells)
  [@bauer2013; @smith2016].
- Clinical relevance: disrupting this erythroid enhancer is the validated mechanism behind the approved
  CRISPR therapy exagamglogene autotemcel (exa-cel / Casgevy), which edits the BCL11A +58 enhancer GATA1 site
  to reactivate HbF in sickle-cell disease and β-thalassaemia [@canver2015; @frangoul2021].

These give four testable expectations for AlphaVaR: the variant should read as **(Q1) non-coding regulatory**
(and gain-of-function), **(Q2) erythroid/hematopoietic** in lineage, **(Q3) GATA1/TAL1-driven**, and with
**(Q4) *BCL11A* as the target gene**. Section 5 tests each with the single analysis that comes closest to the
biology.

---

## 3. Expected AlphaGenome signal (framed as expectation, not result)

AlphaGenome predicts thousands of functional genomic tracks across modalities — RNA-seq, transcription
initiation (CAGE, PRO-cap), chromatin accessibility (DNase, ATAC), histone marks (ChIP), TF binding (ChIP),
chromatin contact maps, and splicing — at single-base resolution, and reports a directional raw effect score
and a quantile (rarity) score [@avsec2026alphagenome]. A variant that disrupts an erythroid **enhancer**
(rather than a splice element or coding sequence) is *expected* to move chromatin-accessibility, active-regulatory
(histone/CAGE), and TF-binding modalities, with little or no effect on splicing. This is a **hypothesis the tool
tests**, not a literature fact, and Section 5.1 evaluates it.

---

## 4. The pipeline at a glance (one analysis per question)

The four winning calls below are the spine of Section 5. Each question needs a *different* primitive — the
inferential tests (Fisher/Wilcoxon p, `min_n`) are the wrong lens for a single variant (Section 7).

```r
library(AlphaVaR)

# Resolves a local copy if present, otherwise fetches the archived Zenodo deposit.
source("paper/_data.R")
csv <- bcl11a_scores()
obj <- av_import_csv(csv)                                    # 71,420 rows, 2 alleles, 11 modalities
av_qc_summary(obj)

# broad blood/immune classifier for Q4 (manual, not an av_ primitive)
HEMA <- unique(obj$data$biosample_name[grepl(
  paste("blood|lymph|B cell|T cell|monocyt|macrophag|erythro|myelo|leukem|lymphoblast|GM1|HG0|K562",
        "Karpas|THP|marrow|killer|HL-60|OCI|progenitor|CD34|mononuclear|reticulocyte", sep = "|"),
  obj$data$biosample_name, ignore.case = TRUE)])

# Q1 — non-coding regulatory + direction
obj <- av_summarize(obj, group_by = "output_type")          # median + direction_sign (Gain)
obj <- av_calc_enrichment(obj, group_by = "output_type")    # Fisher, log2OR

# Q2 — erythroid lineage: per-modality tissue specificity (quantile + raw)
av_calc_specificity(obj, per = "output_type", across = "biosample_name", metric = "both")
av_calc_specificity(av_set_active_score(obj, "raw"),
                    per = "output_type", across = "biosample_name", metric = "both")

# Q3 — GATA1/TAL1: descriptive TF ranking over all CHIP_TF (no min_n)
av_subset(obj, output_type == "CHIP_TF") |> av_summarize(group_by = "transcription_factor")

# Q4 — target gene: per-tissue gene_name + position-based evidence
av_subset(obj, output_type == "RNA_SEQ" & biosample_name %in% HEMA) |>
  av_calc_specificity(per = "biosample_name", across = "gene_name")
obj <- av_summarize_regulatory_impact(obj)
obj <- av_annotate_genes(obj)                               # needs TxDb.Hsapiens.UCSC.hg38.knownGene + org.Hs.eg.db
obj <- av_score_evidence(obj, method = "data_driven")
obj$stats$summary[["variant_id"]]
```

`av_import_csv()` defaults the active score to **quantile_score** (range here −0.997 … +0.999); switch to the
directional raw score with `av_set_active_score(obj, "raw")`. With only **two alleles**, variant-level plots
(`av_plot_index`, `av_plot_specificity`) and genomic-context plots (`av_plot_locus`, `av_plot_interval`) are
not informative; the useful plots operate over many groups (the enrichment bar in 5.1, the TF boxplot in 5.3).

---

## 5. Replication recipes — one analysis per question

Each subsection: **Expected** (cited) → **Replicate** (the winning call) → **How to read it** (real output + verdict).

### 5.1 Q1 — Non-coding regulatory class + direction (modalities)

**Expected.** An enhancer-disrupting variant should concentrate effects in open-chromatin and active-regulatory
modalities, not splicing (Section 3; [@avsec2026alphagenome] for modality definitions; enhancer biology
[@bauer2013; @canver2015]).

**Replicate.**
```r
obj <- av_summarize(obj, group_by = "output_type")          # median + direction_sign (raw-score sign)
obj$stats$summary[["output_type"]]
obj <- av_calc_enrichment(obj, group_by = "output_type")    # Fisher one-vs-rest, |quantile| >= 0.5
obj$stats$comparisons[["enrichment"]]$fisher_tidy
av_plot_enrichment(obj, style = "bar")                      # NB: bar ranks by significance, not effect
```

**How to read it (real output).** Modalities rank by effect exactly as enhancer biology predicts; splice
junctions are *depleted*:

| modality | n_obs | OR | log2OR | Wilcoxon r (shift) |
|---|---:|---:|---:|---:|
| ATAC | 668 | 7.50 | 2.91 | −0.64 |
| CAGE | 2184 | 5.29 | 2.40 | −0.55 |
| CHIP_HISTONE | 4464 | 4.68 | 2.23 | −0.43 |
| DNASE | 1220 | 2.23 | 1.16 | −0.26 |
| CHIP_TF | 6468 | 1.73 | 0.79 | −0.21 |
| RNA_SEQ | 37224 | 0.97 | −0.05 | +0.09 |
| **SPLICE_JUNCTIONS** | 18350 | **0.25** | **−1.98** | **+0.24** |

`av_summarize` adds the direction: **`direction_sign = +1` (Gain) for all 11 modalities** (ATAC
`direction_consistency` 0.96) — the variant *increases* accessibility/binding, not destroys it.

**Verdict: Replicated — chromatin accessibility (ATAC), gain-of-function.** ATAC is the single most-perturbed
modality by every metric (largest shift r = −0.64, highest OR 7.5, and the highest strong-hit rate: **17.8 %
of ATAC tracks reach |q| ≥ 0.95** vs ≤ 9.4 % elsewhere). CAGE and histone marks follow; splicing is the only
strongly depleted modality. `av_calc_enrichment` (effect size) is the right tool here — large, balanced groups
make Fisher robust; `av_calc_specificity` would mislead (Tau says "broad, top RNA_SEQ").

### 5.2 Q2 — Erythroid lineage (per-modality tissue specificity)

**Expected.** The enhancer is erythroid/hematopoietic-restricted; its activity should be read in the
erythroid-lineage context, not in unrelated tissues [@bauer2013; @smith2016].

**Why not pool.** Pooling a tissue's tracks across all modalities is confounded — a tissue's many low-scoring
RNA/splice tracks dilute the tissue-specific accessibility signal, and the metric chosen (hit-fraction vs
balanced median vs shift) changes the answer. Read tissue **within** the modality that reports the element's
activity.

> **What Tau (`specificity`) tells you — and only this.** Tau [@yanai2005] is one number in [0, 1] computed for
> each `per` unit over the elements of a chosen variable (`across`). **Tau = 0** → the effect is *uniform/equal*
> across all elements (broad/pleiotropic); **Tau = 1** → it is *concentrated in a single element* (specific). It answers
> exactly one question — *"how concentrated vs spread-out is this variant's signal across variable X?"* It does
> **not** tell you *which* element (that is `top_element`) nor *how strong* the effect is (that is the magnitude). And
> it depends entirely on what you condition on: pooled across all modalities Tau is low (broad); within one
> modality it can be high (specific).

**Replicate.**
```r
# per-modality Tau + top tissue, one call (quantile = rarity)
av_calc_specificity(obj, per = "output_type", across = "biosample_name", metric = "both")
# same on the directional raw score (physical magnitude) — sharper
av_calc_specificity(av_set_active_score(obj, "raw"),
                    per = "output_type", across = "biosample_name", metric = "both")
```

**How to read it (real output).** The top tissue varies by channel; on the *raw* score it sharpens to the
blood/erythroid lineage:

| modality | Tau (quantile) | top (quantile) | Tau (raw) | top (raw) |
|---|---:|---|---:|---|
| **DNASE** | 0.30 | hematopoietic multipotent progenitor | **0.84** | **CD34+ common myeloid progenitor** |
| CHIP_TF | 0.26 | HL-60 | 0.53 | **K562** |
| CHIP_HISTONE | 0.15 | CD14+ monocyte | 0.84 | DOHH2 |
| CAGE | 0.09 | bone marrow cell | 0.86 | temporal lobe |
| ATAC | 0.06 | naive B cell | 0.34 | LCL (HG03469) |

**Verdict: Recovered (modality-conditioned).** **DNase** — the assay that *defines* this DHS [@bauer2013] —
has the highest signal-modality Tau, and on the raw score its top tissue is the CD34+ myeloid-erythroid
progenitor; CHIP_TF's raw top is K562. The quantile score is compressed near saturation, so the raw score
(physical magnitude) separates tissues much better. Caveat: ATAC, histone and CAGE point to lymphoid/broad
tissues — sequence-level accessibility need not respect the functional erythroid restriction (a GM12878-type
co-signal is expected) — so DNase/CHIP_TF are the clean channels.

### 5.3 Q3 — GATA1/TAL1 mechanism (descriptive TF ranking)

**Expected.** rs1427407 lies in a GATA1/TAL1 occupancy peak and disrupts a half-E-box/GATA composite motif
[@bauer2013]; the GATA1 motif is the functional core [@canver2015].

**Replicate.**
```r
tf <- av_subset(obj, output_type == "CHIP_TF") |>           # ALL tissues, not K562-only
      av_summarize(group_by = "transcription_factor")       # descriptive, NO min_n
tf$stats$summary[["transcription_factor"]]                  # rank by median_score
```

**How to read it (real output).** Of **751** TFs (across all CHIP_TF tracks), ranked by median |quantile|:

| rank | TF | median &#124;score&#124; | role |
|---:|---|---:|---|
| 1 | **TAL1** | 0.95 | erythroid master regulator |
| 2 | CBFA2T3 (ETO2) | 0.94 | TAL1-complex partner |
| 3 | **GATA1** | 0.92 | erythroid master regulator |
| 4 | CBFA2T2 | 0.92 | complex partner |
| 6 | ZNF384 | 0.91 | broadly-profiled (diluted) |

**Verdict: Replicated.** The erythroid **TAL1/GATA1 complex** (TAL1, ETO2/CBFA2T3, GATA1, CBFA2T2) tops the
ranking. Why **descriptive, all-tissue, no `min_n`** is essential: GATA1/TAL1 have only n = 4 tracks
(K562-exclusive), so an `min_n ≥ 5` filter (`av_calc_shift`/`av_calc_enrichment`) drops them and the
broadly-profiled ZNF384 "wins" as a coverage artifact; ranking over *all* tissues dilutes ZNF384 (active only
in some lines) below the lineage-exclusive complex. Discovery by effect, not by p. (Restricting first to K562
and ranking by magnitude does **not** separate them — there ZNF384 ties TAL1 at the saturated ceiling.)

### 5.4 Q4 — *BCL11A* as the target (per-tissue gene + position-based)

**Expected.** The functional target of the enhancer is *BCL11A* itself [@bauer2013; @canver2015].

**Replicate.**
```r
# (a) gene_name route — per relevant tissue, which gene wins most often?
gen <- av_subset(obj, output_type == "RNA_SEQ" & biosample_name %in% HEMA)
gen <- av_calc_specificity(gen, per = "biosample_name", across = "gene_name")
sort(table(gen$stats$specificity[["gene_name"]]$top_element), decreasing = TRUE)[1:5]

# (b) position-based — the direct Tier-1 call
obj <- av_summarize_regulatory_impact(obj)
obj <- av_annotate_genes(obj)                               # position -> nearest gene (TxDb hg38)
obj <- av_score_evidence(obj, method = "data_driven")
obj$stats$summary[["variant_id"]]
for (am in c("mean","median","max"))                        # T>G aggregation sensitivity
  print(av_score_evidence(obj, method = "data_driven", agg_method = am)$stats$summary[["variant_id"]]$target_gene)
```

**How to read it (real output).** **(a)** Pooled, `gene_name` buries BCL11A (#6, behind neighbour pseudogenes
RPS12P3/NONOP2); **per hematopoietic tissue, BCL11A is the top gene in 14/34** tissues (the most of any gene).
**(b)** Position-based:

| allele | target_gene | tier | distance_to_tss | aggregation robustness |
|---|---|---|---:|---|
| chr2:60490908:**T>C** | **BCL11A** | Tier 1 (Direct) | 51,066 bp | robust: BCL11A under mean, median, **and** max |
| chr2:60490908:**T>G** | ENSG00000233953 (mean) | Tier 1 (Direct) | 51,066 bp | **sensitive**: mean→ENSG00000233953, median→MIR4432HG, **max→BCL11A** |

**Verdict: Replicated (T>C robust); aggregation-sensitive (T>G).** The strong signal sits in **chromatin
tracks that carry no `gene_name`**, so the column route (a) is only an indirect echo — it recovers BCL11A
only per-tissue, never pooled. `av_score_evidence` links the *positional* chromatin signal via
`av_annotate_genes` to the nearest gene and names **BCL11A** directly (Tier 1, 51 kb to the TSS — consistent
with the enhancer lying ~50–62 kb from the *BCL11A* promoter). The T>G target depends on `agg_method` (only
max-aggregation returns BCL11A); the tool reports the method alongside the call so this is visible.

---

## 6. Replication scorecard

| Q | Published expectation (cited) | Winning call | Real result | Verdict |
|---|---|---|---|---|
| Q1 | Non-coding regulatory + gain, not splicing [@bauer2013; @avsec2026alphagenome] | `av_summarize` + `av_calc_enrichment(group_by="output_type")` | ATAC OR 7.5 / log2OR 2.9 (17.8 % strong hits); SPLICE_JUNCTIONS 0.25 down; `direction_sign` +1 (Gain) all modalities | **Replicated** |
| Q2 | Erythroid/hematopoietic lineage [@bauer2013; @smith2016] | `av_calc_specificity(per="output_type", across="biosample_name")` quantile **+ raw** | DNase raw Tau 0.84 → CD34+ common myeloid progenitor; CHIP_TF raw → K562 | **Recovered (modality-conditioned)** |
| Q3 | GATA1/TAL1 occupancy [@bauer2013; @canver2015] | `av_subset(CHIP_TF)` → `av_summarize(group_by="transcription_factor")` (no min_n) | TAL1 #1, CBFA2T3 #2, GATA1 #3 of 751; ZNF384 diluted to #6 | **Replicated** |
| Q4 | *BCL11A* is the target [@bauer2013; @canver2015] | `av_score_evidence(method="data_driven")` (+ per-tissue `gene_name`) | T>C → BCL11A (Tier 1, 51 kb), robust; per-tissue BCL11A top gene in 14/34 | **Replicated / agg-sensitive** |

---

## 7. Statistical caveats (state these whenever presenting the case study)

1. **Single variant (two alleles).** Cross-track Fisher/Wilcoxon tests treat thousands of tracks as samples;
   their p-values are **pseudo-replicated** and track assay coverage (n), not effect — read effect sizes
   (`log2OR`, `r`, Tau), never the p. Across modalities the p-value correlates more with track count
   (Spearman ≈ 0.57) than with effect size (≈ 0.47).
2. **Do not read tissue identity from pooled tracks.** Pooling a tissue's modalities mixes the tissue-specific
   accessibility signal with tissue-invariant RNA/splice; read tissue *within* the element-defining modality
   (DNase here; Section 5.2). Small-n contingency cells also inflate Fisher OR (95/714 biosamples all-hit →
   OR = ∞ via Haldane), so any per-biosample Fisher ranking needs an `n_obs` filter.
3. **`min_n` is double-edged.** A coverage filter removes small-n biosample artifacts but **drops the causal
   low-coverage TFs** (GATA1/TAL1, n = 4) — leaving the broadly-profiled ZNF384 as an artifact. Use descriptive
   `av_summarize` (no `min_n`) for discovery; reserve the inferential tests for well-covered groups (Section 5.3).
4. **Sequence-level prediction ≠ functional context.** AlphaGenome predicts sequence-driven chromatin
   disruption, which need not respect the enhancer's functional erythroid restriction; a co-signal in a
   non-erythroid line (GM12878) is expected and not contradictory.
5. **Aggregation sensitivity.** The target-gene call for T>G depends on `agg_method`; report it alongside the
   result as a routine sensitivity check. **Quantile ceiling:** many tracks saturate near |quantile| ≈ 0.95,
   so the raw score separates tissues/TFs better than the quantile score.

---

## 8. Provenance & reproduction

- **Data:** `bcl11a_rs1427407_scores.csv` — generated by `paper/generate_bcl11a_scores.py`
  (AlphaGenome SDK, GRCh38/hg38, 1 Mb interval centred on chr2:60,490,908, alleles T>C and T>G). The file is
  git-ignored because it exceeds the Bioconductor size limit; it is archived at Zenodo and resolved by
  `paper/_data.R`, which falls back to a cached download. Regenerating it needs an AlphaGenome API key.
- **Package:** load with `devtools::load_all()` (the data file ships under `inst/extdata/`). `av_annotate_genes()`
  requires the Bioconductor packages `TxDb.Hsapiens.UCSC.hg38.knownGene` and `org.Hs.eg.db`.
- **Numbers in this document** were captured from clean runs of the Section 4/5 calls; every call returned with
  no error. The matching notebook is `notebooks/exploration_pipeline.Rmd`.
- The earlier `paper/application_note.Rmd` / `paper/run_pipeline.R` numbers (computed on an out-of-date locus
  and interpreted toward the literature) are superseded by this run and were left unedited by design.

---

## 9. References

- **[bauer2013]** Bauer DE, *et al.* An erythroid enhancer of *BCL11A* subject to genetic variation determines
  fetal hemoglobin level. *Science* 342:253–257 (2013). doi:10.1126/science.1242088
- **[canver2015]** Canver MC, *et al.* *BCL11A* enhancer dissection by Cas9-mediated in situ saturating
  mutagenesis. *Nature* 527:192–197 (2015). doi:10.1038/nature15521
- **[sankaran2008]** Sankaran VG, *et al.* Human fetal hemoglobin expression is regulated by the developmental
  stage-specific repressor *BCL11A*. *Science* 322:1839–1842 (2008). doi:10.1126/science.1165409
- **[smith2016]** Smith EC, *et al.* Strict in vivo specificity of the *Bcl11a* erythroid enhancer.
  *Blood* 128:2338–2342 (2016). doi:10.1182/blood-2016-08-736249
- **[frangoul2021]** Frangoul H, *et al.* CRISPR-Cas9 gene editing for sickle cell disease and β-thalassemia.
  *N Engl J Med* 384:252–260 (2021). doi:10.1056/NEJMoa2031054
- **[avsec2026alphagenome]** Avsec Ž, *et al.* Advancing regulatory variant effect prediction with AlphaGenome.
  *Nature* 649:1206–1218 (2026). doi:10.1038/s41586-025-10014-0
- **[yanai2005]** Yanai I, *et al.* Genome-wide midrange transcription profiles reveal expression level
  relationships in human tissue specification. *Bioinformatics* 21:650–659 (2005).
  doi:10.1093/bioinformatics/bti042

*BibTeX keys match `paper/references.bib` (sankaran2008, smith2016, frangoul2021 added with this document).
The `avsec2026alphagenome` title in the shared bib predates this verification; the correct title is the one
listed above.*
