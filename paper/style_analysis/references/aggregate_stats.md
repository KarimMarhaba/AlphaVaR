# Aggregate numeric statistics — Bioinformatics App Note corpus

Computed from 54 papers (Stratum A theme-similar: 25, Stratum B stylistic exemplars: 29). Source: `paper/style_analysis/corpus/*/preproc.json`.

All numbers are deterministic (regex+XML parse); see `preprocess_papers.py` for the exact rules.

## Section word counts

App Notes have no formally fixed structure beyond Abstract + Availability. The implementation section is by far the largest; introductions sit around 400 words; discussions are short when present at all. The `other` bucket holds idiosyncratic top-level sections that don't fit the five canonical labels.

| Section | All papers (median [Q1-Q3]) | Stratum A | Stratum B | non-zero (all) |
|---|---|---|---|---|
| abstract | 144 [112-184] | 158 [119-185] | 139 [109-180] | 54/54 |
| introduction | 429 [297-670] | 449 [304-703] | 429 [271-633] | 52/54 |
| implementation | 685 [362-937] | 780 [225-1045] | 628 [377-822] | 47/54 |
| application | 286 [0-747] | 294 [0-1090] | 269 [0-651] | 32/54 |
| discussion | 112 [0-273] | 147 [0-403] | 89 [0-237] | 38/54 |
| availability | 0 [0-0] | 0 [0-0] | 0 [0-0] | 2/54 |
| other | 0 [0-0] | 0 [0-0] | 0 [0-32] | 12/54 |
| **TOTAL** | **1981 [1372-2518]** | **2171 [1505-2920]** | **1854 [1353-2394]** | 54/54 |

## Citation density

Per-100-word citation density tells you where evidence is expected to cluster. Densities computed only for sections with ≥50 words.

| Section | Median cites | Median wc | Cites per 100w (median) | Stratum A 100w | Stratum B 100w |
|---|---|---|---|---|---|
| abstract | 0 | 144 | 0.0 | 0.0 | 0.0 |
| introduction | 12 | 429 | 2.85 | 2.97 | 2.72 |
| implementation | 5 | 685 | 0.78 | 0.89 | 0.59 |
| application | 2 | 286 | 0.88 | 0.61 | 1.06 |
| discussion | 0 | 112 | 0.4 | 0.37 | 0.92 |
| other | 0 | 0 | 1.46 | 1.49 | 0.99 |

## Figures and tables

- **Figure count per paper**: median 1 [1-1] · 54/54 papers have at least one
- **Table count per paper**: median 0 [0-0] · 9/54 have at least one
- **Figure-caption word count**: median 107 [65-157] words across 66 captions


## Prose statistics

Computed over the concatenated body text (sections excluding abstract).

| Metric | Median [Q1-Q3] | Stratum A median | Stratum B median |
|---|---|---|---|
| Mean sentence length (words) | 33.6 [30.4-36.9] | 33.6 | 32.2 |
| First-person 'we/our/us' count (body) | 7 [3-14] | 10 | 7 |
| Hedge-word count (body) | 2 [1-5] | 4 | 2 |
| Passive-voice hits (body) | 16 [9-25] | 20 | 15 |

## Supplementary material

- **Papers with supplementary material**: 44/54
- **Format distribution** (papers may have multiple supplements): zip×20, pdf×19, docx×4, xlsx×1
- Note: PMC's Proof-of-Work challenge blocks programmatic download of the supplement files themselves; characterization is limited to file format and JATS caption metadata.
