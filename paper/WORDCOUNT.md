# Word counts against the *Bioinformatics* Application Note limit

Measured on `paper/application_note.Rmd` after the submission-readiness pass
(2026-08-13). Markup, citation keys and R chunks are stripped before counting;
inline maths counts as one word.

**Nothing here has been cut.** This file measures and names candidates; the
editorial decision is the authors'.

## The two yardsticks

**The journal**, verbatim from the author guidelines:

> Application Notes (Up to 4 pages; this is approx. 2,600 words or 2,000 words plus
> one figure)

The manuscript carries **three** figures, so the applicable target is nearer 2,000
than 2,600 words of body text.

**The corpus** — 54 App Notes published 2022–2025, measured in
`paper/style_analysis/` (see `synthesis.md` and `references/aggregate_stats.md`):

| Section | This manuscript | Corpus median | Corpus IQR | Verdict |
| --- | ---: | ---: | ---: | --- |
| Abstract | 201 | 144 | 112–184 | **over Q3** by ~17 |
| Introduction | 263 | 429 | 297–670 | **under Q1** by ~34 |
| Implementation | 880 | 685 | 362–937 | within IQR |
| Application | 612 | 286 | 0–747 | within IQR, well over median |
| Discussion | 434 | 112 | 0–273 | **over Q3** by ~161 |
| Body (Introduction–Discussion) | **2189** | 1981 | 1372–2518 | within IQR, over median |

Back matter (Availability 239, Acknowledgements 34, Funding/COI 14 = 287 words) is
not counted in the body figure above; published App Notes carry it outside the body
cap.

## Where the words are, if they need to come out

Ranked by how much can go for how little loss.

### 1. Discussion — the clearest candidate (434 w, corpus Q3 is 273)

| Para | Words | Content | If cut |
| --- | ---: | --- | --- |
| P3 | **199** | Limitations: pseudo-replication, `balance_by`, the min-n floor, what the model does and does not predict | Largest single block in the manuscript relative to its corpus norm. Reviewers value a limitations paragraph, but ~199 words is long for an App Note; roughly half could move to a Supplementary Note without losing the substance. **Best single source of ~80–100 words.** |
| P1 | 143 | Frames the interpretation problem: not *whether* a variant has an effect but *where* and *how specific* | Restates the framing already made in the Introduction (P2) and the Abstract. **~40–60 words are recoverable** by cutting the restatement and keeping the conclusion. |
| P2 | 69 | Scope statement: what AlphaVaR does and does not do | The corpus treats an explicit non-goal sentence as a recognised move (14/54 papers). Keep. |
| P4 | 23 | Forward-looking closer | Corpus-standard closing formula. Keep. |

### 2. Application (612 w, corpus median 286)

Within the IQR, so not a formal violation, but more than twice the median. This is
the six-panel walkthrough of Figure 3. The corpus convention is that methodological
detail belongs in the figure caption rather than the body — the caption here is
already dense, but panels described in both places could be described only once.
**Recoverable: ~50–80 words**, at the cost of making the reader move between text
and caption.

### 3. Implementation (880 w, corpus Q3 937)

Within the IQR and the longest section, which is normal for this section. The
corpus explicitly permits relegating method detail to the Supplement (22/54 papers
do). If more is needed after the two sections above, the prioritization subsection
with Equation (1) is the natural candidate. **Not recommended first** — this is the
section that carries the contribution.

### 4. Abstract (201 w, corpus IQR 112–184)

Already cut from 269 in this pass. The remaining ~17 words over Q3 sit in the
methods enumeration ("localization tests with multiple-testing correction and effect
sizes, a specificity index …, and a transparent prioritization …"). Shortening it
further would mean naming fewer of the three capabilities, which is a real loss for
a tool paper. **Recommendation: leave as is** — 201 is inside the observed corpus
range (56–242).

## What not to cut

The **Introduction is already below the corpus Q1** (263 against 297). If the body
needs to shrink, it should not shrink here; the corpus puts the highest citation
density (2.85 per 100 words) and the gap-claim in this section, and a thin
Introduction weakens the case for the tool before a reviewer reaches it.

## Summary

Removing ~150 words from the Discussion and ~60 from the Application brings the body
to roughly 1,980 words — the corpus median, and inside the journal's "2,000 words
plus figures" reading. Neither cut touches a result, a method or a claim.
