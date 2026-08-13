#!/usr/bin/env bash
# Create a Zenodo DRAFT deposition for the dataset bundle and upload its files.
#
# This script deliberately stops short of publishing. A published DOI cannot be
# withdrawn, only tombstoned, so the final "Publish" click stays with a human in
# the Zenodo web interface after reviewing the draft.
#
# Usage, from the repository root:
#
#     export ZENODO_TOKEN="..."            # scopes: deposit:write, deposit:actions
#     bash paper/zenodo/upload_dataset.sh --sandbox    # rehearse first
#     bash paper/zenodo/upload_dataset.sh              # the real record
#
# Create the token at https://zenodo.org/account/settings/applications/tokens/new/
# (or https://sandbox.zenodo.org/... for the sandbox; sandbox tokens are separate).
set -euo pipefail

HOST="https://zenodo.org"
if [[ "${1:-}" == "--sandbox" ]]; then
  HOST="https://sandbox.zenodo.org"
  echo "Sandbox mode: nothing here touches the production DOI namespace."
fi

: "${ZENODO_TOKEN:?ZENODO_TOKEN is not set. Export it before running.}"

BUNDLE="paper/zenodo/dist"
META="paper/zenodo/dataset_metadata.json"

[[ -d "$BUNDLE" ]] || { echo "ERROR: $BUNDLE not found. Run paper/zenodo/make_deposit.sh first." >&2; exit 1; }

echo "Creating draft deposition on $HOST ..."
RESPONSE=$(curl -sS -X POST "$HOST/api/deposit/depositions" \
  -H "Authorization: Bearer $ZENODO_TOKEN" \
  -H "Content-Type: application/json" \
  -d @"$META")

DEPOSITION_ID=$(echo "$RESPONSE" | jq -r '.id // empty')
BUCKET=$(echo "$RESPONSE" | jq -r '.links.bucket // empty')

if [[ -z "$DEPOSITION_ID" || -z "$BUCKET" ]]; then
  echo "ERROR: Zenodo did not return a deposition. Response:" >&2
  echo "$RESPONSE" | jq . >&2
  exit 1
fi

echo "Draft deposition $DEPOSITION_ID created."

for f in "$BUNDLE"/*; do
  name=$(basename "$f")
  echo "  uploading $name ($(du -h "$f" | cut -f1)) ..."
  curl -sS --progress-bar -o /dev/null -X PUT "$BUCKET/$name" \
    -H "Authorization: Bearer $ZENODO_TOKEN" \
    --upload-file "$f"
done

echo
echo "Done. Review the draft, then publish it yourself:"
echo "  $HOST/uploads/$DEPOSITION_ID"
echo
echo "After publishing, take the minted DOI and fill it in at:"
echo "  paper/scripts/_data.R              (BCL11A_ZENODO_URL, version-specific record)"
echo "  CITATION.cff               (references: dataset DOI)"
echo "  paper/references.bib       (@misc bcl11a_dataset)"
echo "  paper/application_note.Rmd (abstract availability line + data availability)"
