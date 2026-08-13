# paper/zenodo — archiving the software and the test data

Everything needed to satisfy the *Bioinformatics* requirement that the submitted
software version and test data be archived at a DOI-issuing repository.

| Path | Contents |
|---|---|
| `RELEASE_CHECKLIST.md` | The procedure, start to finish: software DOI via the GitHub release hook, dataset DOI via the API, and where every DOI placeholder must be filled in afterwards. Start here. |
| `DATASET_README.md` | The README shipped inside the dataset deposit: variant identity, file manifest, checksums, the 25-column schema, per-modality track counts, and how to regenerate both CSVs. |
| `dataset_metadata.json` | Zenodo deposition metadata for the dataset record (title, authors, licence, keywords, related identifiers). Consumed by `upload_dataset.sh`. |
| `make_deposit.sh` | Assembles `dist/` from the local score tables and generator scripts, then writes `SHA256SUMS`. Offline. |
| `upload_dataset.sh` | Creates a Zenodo **draft** deposition and uploads `dist/`. Deliberately does not publish. Supports `--sandbox` for a rehearsal. |
| `dist/` | Generated upload bundle, git-ignored. |

Related files outside this directory:

- `/.zenodo.json` — metadata for the **software** record, read by Zenodo when a GitHub release is created.
- `/CITATION.cff` — citation metadata for GitHub and Zenodo.
- `/paper/scripts/_data.R` — resolves the 20 MB score table for every figure script: local copy, else cache, else Zenodo download with checksum verification.
