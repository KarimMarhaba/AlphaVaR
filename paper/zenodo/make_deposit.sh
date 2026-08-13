#!/usr/bin/env bash
# Assemble the dataset deposit bundle. Run from the repository root:
#
#     bash paper/zenodo/make_deposit.sh [outdir]
#
# Default outdir is paper/zenodo/dist (git-ignored). The bundle is what gets
# uploaded to Zenodo; nothing here contacts the network.
set -euo pipefail

OUTDIR="${1:-paper/zenodo/dist}"
FULL="inst/extdata/bcl11a_rs1427407_scores.csv"
EXAMPLE="inst/extdata/bcl11a_rs1427407_example.csv"

[[ -f "$FULL" ]] || { echo "ERROR: $FULL not found. It is git-ignored, so it must be present in this working copy or regenerated with paper/scripts/generate_bcl11a_scores.py." >&2; exit 1; }
[[ -f "$EXAMPLE" ]] || { echo "ERROR: $EXAMPLE not found." >&2; exit 1; }

mkdir -p "$OUTDIR"
cp "$FULL" "$EXAMPLE" "$OUTDIR/"
cp paper/scripts/generate_bcl11a_scores.py "$OUTDIR/"
cp paper/zenodo/DATASET_README.md "$OUTDIR/README.md"

# The subset script reproduces the example CSV from the full run. It is not in
# the working tree at the moment, so take the committed version.
if [[ -f data-raw/make_example.R ]]; then
  cp data-raw/make_example.R "$OUTDIR/"
else
  git show HEAD:data-raw/make_example.R > "$OUTDIR/make_example.R"
  echo "NOTE: data-raw/make_example.R is absent from the working tree; used the copy from HEAD."
fi

( cd "$OUTDIR" && sha256sum ./* > SHA256SUMS )

echo
echo "Bundle assembled in $OUTDIR:"
ls -lh "$OUTDIR"
echo
echo "Verify the checksums in README.md match SHA256SUMS before uploading."
