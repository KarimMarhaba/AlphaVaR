# AlphaGenome variant-effect scores for rs1427407 (BCL11A erythroid enhancer)

This deposit contains the AlphaGenome variant-effect predictions analysed in the
*Bioinformatics* application note describing the R package **AlphaVaR**, together
with the scripts that regenerate them and the package's shipped example subset.

## Variant

| Field | Value |
|---|---|
| rsID | rs1427407 |
| Assembly | GRCh38 / hg38 |
| Position | chr2:60,490,908 |
| Reference base | T |
| Alternate bases | C and G (both dbSNP alternates, scored separately) |
| Context window | 1,048,576 bp (1 Mb), centred on the variant |
| Model | AlphaGenome (Google DeepMind), accessed via the AlphaGenome Python SDK |
| Scorers | All entries of `variant_scorers.RECOMMENDED_VARIANT_SCORERS` |

rs1427407 is the lead GWAS variant of the BCL11A erythroid enhancer (Bauer et al.
2013, *Science*; Canver et al. 2015, *Nature*). The "G>T" often quoted in the
literature is ancestral-to-derived, not the hg38 reference base, so both
alternates are scored against the hg38 reference T. The earlier hg19 coordinate
(60,718,043) points to a locus roughly 227 kb away from the enhancer and is not
used here.

## Files

| File | Size | Rows | Description |
|---|---|---|---|
| `bcl11a_rs1427407_scores.csv` | 20,634,739 bytes | 71,420 | Full scoring run. The table analysed in the manuscript and used to build every figure. |
| `bcl11a_rs1427407_example.csv` | 794,886 bytes | 2,676 | Stratified subset distributed with the R package as example data, so that examples, vignette and tests run offline. Not synthetic: every row is a verbatim row of the full run. |
| `generate_bcl11a_scores.py` | — | — | Regenerates the full run from the AlphaGenome API. Requires an API key. |
| `make_example.R` | — | — | Regenerates the example subset from the full run. Seeded (`set.seed(20260605)`), so the output is byte-reproducible. |

### Checksums (SHA-256)

```
c519fdff573575f3d931547b417d4c9ab7450837e3499ca709aec32fe2aeab30  bcl11a_rs1427407_scores.csv
a2b750d2ab8ef1475cabe6d76fbe1e701a89685c1c3060fd3304a0aae2355e83  bcl11a_rs1427407_example.csv
```

## Schema

Both CSVs are long-format with the same 25 columns, as returned by
`variant_scorers.tidy_scores()`. One row is one scored track.

The example subset is drawn from the full run by `make_example.R`, capping each
(`variant_id`, `output_type`) stratum at 160 rows and keeping rare strata whole,
so all 11 modalities, all 6 `biosample_type` levels and both alleles survive. It
contains no generated, imputed or perturbed values. The subset differs from the
full run only in row count and in CSV formatting conventions: the R writer
renders empty fields as `NA` and booleans as `TRUE`/`FALSE`, where the pandas
writer leaves fields empty and writes `True`/`False`.

| Column | Content |
|---|---|
| `variant_id` | `chr2:60490908:T>C` or `chr2:60490908:T>G` |
| `scored_interval` | The 1 Mb window the score was computed over |
| `gene_id`, `gene_name`, `gene_type`, `gene_strand` | Gene annotation, populated for gene-linked modalities |
| `junction_Start`, `junction_End` | Splice-junction coordinates, populated for splicing modalities |
| `output_type` | Modality (see distribution below) |
| `variant_scorer` | The scorer that produced the row, including its aggregation type |
| `track_name`, `track_strand` | Track identity |
| `Assay title`, `ontology_curie` | Assay descriptor and its ontology term |
| `biosample_name`, `biosample_type`, `biosample_life_stage` | Biological sample descriptors |
| `data_source`, `endedness`, `genetically_modified` | Provenance of the underlying experiment |
| `transcription_factor`, `histone_mark`, `gtex_tissue` | Modality-specific descriptors, blank where not applicable |
| `raw_score` | Magnitude of the predicted change; directional |
| `quantile_score` | Percentile rank of that magnitude against a genome-wide background of common variants |

Columns that do not apply to a modality are empty; the table is intentionally
sparse rather than split into per-modality files.

### Track counts per modality (full run, both alleles)

| `output_type` | Rows |
|---|---|
| RNA_SEQ | 37,224 |
| SPLICE_JUNCTIONS | 18,350 |
| CHIP_TF | 6,468 |
| CHIP_HISTONE | 4,464 |
| CAGE | 2,184 |
| DNASE | 1,220 |
| SPLICE_SITE_USAGE | 734 |
| ATAC | 668 |
| CONTACT_MAPS | 56 |
| PROCAP | 48 |
| SPLICE_SITES | 4 |

The spread from 4 to 37,224 tracks is why the analysis in the application note
balances across modalities rather than pooling tracks.

## Reproducing the files

```bash
# Full run: needs an AlphaGenome API key from
# https://deepmind.google.com/science/alphagenome
pip install alphagenome
export ALPHA_GENOME_API_KEY="..."
python generate_bcl11a_scores.py
```

```bash
# Example subset, derived from the full run
Rscript make_example.R
```

Scores depend on the AlphaGenome model version served by the API at the time of
the call. The files in this deposit are the exact ones the manuscript figures
were built on; regenerating against a later model version may not reproduce them
byte-for-byte.

## Reproducing the manuscript figures

The figure scripts live in the AlphaVaR repository under `paper/` and resolve
this deposit automatically through `paper/scripts/_data.R`. See the software record for
the archived package version.

## Licence

The scores are model outputs generated through the AlphaGenome API and are
released here under CC BY 4.0. AlphaGenome itself is subject to Google DeepMind's
own terms; see https://deepmind.google.com/science/alphagenome. The accompanying
scripts are MIT-licensed, as is the AlphaVaR package.
