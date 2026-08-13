# Zenodo archiving checklist (pre-submission)

What *Bioinformatics* requires, verbatim from the author guidelines, section
**Software**:

> ensure that the submitted software version **and test data** are also archived
> at dedicated repositories such as Zenodo, Figshare, Software Heritage, CRAN,
> and Bioconductor and provide the corresponding URL **in the availability
> section of the abstract**

section **Data Citation**:

> all publicly available datasets be fully referenced **in the reference list**
> with an accession number or unique identifier such as a digital object
> identifier (DOI)

and section **ORCiD**:

> Submitting authors are required to provide an ORCiD iD (Open Researcher and
> Contributor iD) at submission.

Code Ocean is encouraged, not required, and is not needed to satisfy any of
these.

**Two separate Zenodo records are needed, not one:** the software and the test
data are archived independently and get one DOI each.

| Record | Contents | How it is created |
|---|---|---|
| Software | The package at the released tag | Automatically, from a GitHub release, once the repository is linked |
| Dataset | Both score CSVs plus both generator scripts | Manually, via `upload_dataset.sh` |

---

## Part 0 — Prerequisites

- [x] **ORCID iDs.** All four are filled in and were verified against the public
      ORCID API (`https://pub.orcid.org/v3.0/<id>/person`), not taken from a web
      search: Karim Marhaba `0009-0006-3451-6752`, Carlo Maj
      `0000-0002-9559-1725`, Johannes Schumacher `0000-0001-9217-6457`,
      Pouria Dasmeh `0000-0002-4527-5302`.

      The submitting author's iD is recorded in four places, which must stay in
      agreement: `DESCRIPTION` (`comment = c(ORCID = ...)`), `CITATION.cff`,
      `.zenodo.json`, and `paper/zenodo/dataset_metadata.json`. The manuscript
      itself carries no iD; it is entered in the submission system.

- [x] **`data-raw/make_example.R` restored.** It is the seeded derivation of the
      shipped example data from the full run, and belongs in the dataset deposit
      as the reproducibility record.

- [ ] **Push to GitHub and confirm a third party can install and use it.** This
      is the gate for assigning a release version:
      ```bash
      # in a clean directory, as an outside user would
      Rscript -e 'remotes::install_github("KarimMarhaba/AlphaVaR")'
      Rscript -e 'library(AlphaVaR); example(av_calc_enrichment)'
      ```
      Note that the Bioconductor dependencies in `Remotes:` must resolve for an
      outside user, not just locally.

## Part 1 — Software DOI (GitHub release → Zenodo)

Only after Part 0 succeeds, and **after Part 2**. The order below used to run the
other way round. `.zenodo.json` tells the reader to find the data "in the related
identifiers", and Zenodo reads that file at the moment of the release, so the
dataset DOI has to exist and be committed before the tag is pushed. Otherwise the
software record ships with a promise it does not keep.

1. **Link the repository — done 2026-08-13.** Log in at <https://zenodo.org> with GitHub, open
   <https://zenodo.org/account/settings/github/>, and flip the switch for
   `KarimMarhaba/AlphaVaR`. Zenodo only sees releases created *after* the switch
   is on. Done 2026-08-13.
2. **Set the version to `1.0.0`.** Bump `DESCRIPTION` from `0.0.0.9000` and set
   the same value in `CITATION.cff` (`version:`) and in `paper/references.bib`
   (`version = {VVVVVVV}`). Decided 2026-08-13: an application note describes a
   finished tool, so the accompanying release is 1.0.0, not a 0.x. If the
   package is later submitted to Bioconductor, that submission carries its own
   `0.99.x` series on a separate branch and does not renumber this record.
3. **Run the full check:** `tools/check_full.sh` must exit 0.
4. **Commit `.zenodo.json` before tagging** — Zenodo reads it at release time, so
   an untagged change to it has no effect on the record.
5. **Tag and release** the exact commit the manuscript results came from:
   ```bash
   git tag -a v1.0.0 -m "AlphaVaR 1.0.0"
   git push origin v1.0.0
   gh release create v1.0.0 --title "AlphaVaR 1.0.0" --notes "..."
   ```
   `gh` is installed at `~/.local/bin/gh`. Zenodo reacts to the *release*, not to
   the tag, so pushing the tag alone mints nothing.
6. Zenodo mints two DOIs within minutes: a **concept DOI** (always resolves to
   the newest version) and a **version DOI**. Put the concept DOI in
   `CITATION.cff`; cite the version DOI in the manuscript, because a paper must
   point at what was actually run.

## Part 2 — Dataset DOI — DONE 2026-08-13

Published as record 21920988: **version DOI `10.5281/zenodo.21920988`**, concept
DOI `10.5281/zenodo.21920987`. All six files verified against the local bundle by
size and MD5 after upload, and the published `bcl11a_rs1427407_scores.csv` was
downloaded again and its SHA-256 matched `BCL11A_SHA256` in `paper/scripts/_data.R`, so
the resolution path in that file works for someone who only has the repository.

The sandbox rehearsal (step 2) was skipped deliberately: `dataset_metadata.json`
was validated offline instead (JSON well-formed, `upload_type`, `access_right`,
all four ORCIDs present, licence slug `cc-by-4.0` checked against Zenodo's live
licence vocabulary), and the upload script stops at a draft, which is deletable
without registering a DOI. Rehearse on the sandbox anyway if the metadata ever
changes substantially.

1. **Assemble the bundle:**
   ```bash
   bash paper/zenodo/make_deposit.sh
   ```
   Produces `paper/zenodo/dist/` with the full run, the example subset, both
   generator scripts, `README.md` and `SHA256SUMS`. Needs a local copy of
   `inst/extdata/bcl11a_rs1427407_scores.csv`.

2. **Rehearse on the sandbox** (separate account and token, throwaway DOIs):
   ```bash
   export ZENODO_TOKEN="<sandbox token>"
   bash paper/zenodo/upload_dataset.sh --sandbox
   ```

3. **Create the real draft:**
   ```bash
   export ZENODO_TOKEN="<production token>"
   bash paper/zenodo/upload_dataset.sh
   ```
   The script stops at the draft. Review it in the browser and press **Publish**
   yourself; a published DOI cannot be withdrawn, only tombstoned.

## Part 3 — Fill in the identifiers

`YYYYYYY` (dataset DOI) is filled in everywhere. Still open until the release:
`XXXXXXX` (software DOI) and `VVVVVVV` (release version).

| File | Dataset DOI | Software DOI / version |
|---|---|---|
| `paper/scripts/_data.R` | done — `BCL11A_ZENODO_URL` points at the **version-specific** record, so figures reproduce from the exact file | n/a |
| `CITATION.cff` | done — `doi:` under `references:` | uncomment `doi:` and `date-released:`, bump `version:` |
| `paper/references.bib` | done — `@dataset{alphavar_dataset}` | `@software{alphavar_software}`: `doi` and `version` |
| `paper/application_note.Rmd` | done — availability line | same line, software DOI |
| `paper/supplementary.Rmd` | done — input-data section | n/a |
| `.zenodo.json` | done — `isSupplementedBy`, so the software record points at the data | n/a |

Then re-render and confirm nothing is left unfilled:

```bash
Rscript -e 'rmarkdown::render("paper/application_note.Rmd")'
grep -rn "XXXXXXX\|YYYYYYY\|VVVVVVV" paper/ CITATION.cff   # must return nothing
```

## Authorship, as set

- **Software record** (`.zenodo.json`, `CITATION.cff`, `@misc{alphavar_software}`):
  Karim Marhaba alone, following `DESCRIPTION`.
- **Dataset record** (`dataset_metadata.json`, `@misc{alphavar_dataset}`): all
  four manuscript authors, since the dataset is the material the manuscript
  analyses.

Software authorship and manuscript authorship legitimately differ; this split is
deliberate. Confirm it with the co-authors before publishing either record, as a
published author list is awkward to correct.

## Still open

- **Dataset licence** is set to CC BY 4.0, the usual choice for open research
  data and compatible with the MIT-licensed code. AlphaGenome's own terms govern
  the underlying model; check them if in doubt.
