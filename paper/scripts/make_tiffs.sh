#!/usr/bin/env bash
# Render the submission figures from their vector PDFs into the raster formats the
# Bioinformatics author guidelines ask for, under paper/submission/.
#
#   "Prepare your figures at publication quality resolution, using applications
#    capable of generating high-resolution .tif files (1200 d.p.i. for line drawings
#    and 350 d.p.i. for colour and half-tone artwork). [...] please also prepare a
#    second version of your figures at low-resolution for use in the review process;
#    these versions of the figures can be saved in .jpg, .gif, .tif or .eps format."
#
# 1200 d.p.i. is the line-drawing figure, not the 350 d.p.i. colour one: both figures
# are vector charts and a hand-drawn schematic, with no photographic or continuous-tone
# content, and their smallest type is around 6 pt, where the coarser grid is what
# would show. Colour costs nothing here because LZW compresses flat fills.
#
# Run from the repository root: bash paper/scripts/make_tiffs.sh
set -euo pipefail

cd "$(dirname "$0")/../.."
src=paper/figures
out=paper/submission
mkdir -p "$out"

render() {
  local pdf=$1 name=$2
  pdftoppm -tiff -tiffcompression lzw -r 1200 -singlefile "$src/$pdf" "$out/$name"
  pdftoppm -jpeg -jpegopt quality=90 -r 150 -singlefile "$src/$pdf" "$out/${name}_lowres"
  printf '%-16s %8s tif   %8s jpg\n' "$name" \
    "$(du -h "$out/$name.tif" | cut -f1)" "$(du -h "$out/${name}_lowres.jpg" | cut -f1)"
}

render figure1_workflow_case.pdf Figure1
render figure1_intro.pdf          FigureS1

echo "wrote $out/"
