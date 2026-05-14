"""Generate AlphaGenome variant scores for the BCL11A demo (rs1427407).

The output CSV is consumed by ``paper/application_note.Rmd`` and by the
AlphaVaR demo pipeline. The schema matches what ``av_import_csv()``
expects (25 columns, long format, ``raw_score`` + ``quantile_score``
plus all standard metadata).

Setup
-----
1. Install the AlphaGenome Python SDK (one of):

       pip install alphagenome
       # or
       git clone https://github.com/google-deepmind/alphagenome.git
       pip install ./alphagenome

2. Request an API key at https://deepmind.google.com/science/alphagenome
   and export it before running this script:

       export ALPHA_GENOME_API_KEY="..."

3. From the repository root:

       python paper/generate_bcl11a_scores.py

Variant identity
----------------
rs1427407 is the lead GWAS variant of the BCL11A erythroid enhancer
(Bauer et al. 2013, Science; Canver et al. 2015, Nature). dbSNP records
the reference / alternate alleles in hg38 as G > T. Verify against the
strand convention of your study and override below if needed.
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

# ---------------------------------------------------------------------------
# Variant configuration
# ---------------------------------------------------------------------------
VARIANT_RSID       = "rs1427407"
VARIANT_CHROM      = "chr2"
VARIANT_POSITION   = 60_718_043          # hg38
VARIANT_REF        = "G"
VARIANT_ALT        = "T"

# AlphaGenome accepts only specific sequence lengths exposed as constants on
# dna_client (SEQUENCE_LENGTH_16KB / _100KB / _500KB / _1MB). We use the max
# (1 Mb = 1_048_576 bp) and let Interval.resize() centre it on the variant.

# ---------------------------------------------------------------------------
# Output
# ---------------------------------------------------------------------------
REPO_ROOT   = Path(__file__).resolve().parents[1]
OUTPUT_PATH = REPO_ROOT / "inst" / "extdata" / "archive" / "bcl11a_rs1427407_scores.csv"


def _load_env_file(env_path: Path) -> None:
    """Minimal .env loader (KEY=VALUE per line, no quoting). Populates os.environ."""
    if not env_path.is_file():
        return
    for line in env_path.read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        key, _, val = line.partition("=")
        os.environ.setdefault(key.strip(), val.strip().strip('"').strip("'"))


def main() -> int:
    _load_env_file(Path(__file__).resolve().parent / ".env")
    api_key = os.environ.get("ALPHA_GENOME_API_KEY")
    if not api_key:
        sys.stderr.write(
            "ERROR: ALPHA_GENOME_API_KEY is not set. "
            "Obtain a key at https://deepmind.google.com/science/alphagenome "
            "and put it in paper/.env or export it before running.\n"
        )
        return 1

    try:
        from alphagenome.data import genome
        from alphagenome.models import dna_client, variant_scorers
    except ImportError as exc:
        sys.stderr.write(
            f"ERROR: AlphaGenome SDK is not installed ({exc}). "
            "Run: pip install alphagenome\n"
        )
        return 1

    print(f"Scoring {VARIANT_RSID} ({VARIANT_CHROM}:{VARIANT_POSITION} "
          f"{VARIANT_REF}>{VARIANT_ALT})")

    variant = genome.Variant(
        chromosome       = VARIANT_CHROM,
        position         = VARIANT_POSITION,
        reference_bases  = VARIANT_REF,
        alternate_bases  = VARIANT_ALT,
    )

    interval = genome.Interval(
        chromosome = VARIANT_CHROM,
        start      = VARIANT_POSITION,
        end        = VARIANT_POSITION + 1,
    ).resize(dna_client.SEQUENCE_LENGTH_1MB)

    print("  Connecting to AlphaGenome API...")
    model = dna_client.create(api_key)

    scorers = list(variant_scorers.RECOMMENDED_VARIANT_SCORERS.values())
    print(f"  Loaded {len(scorers)} recommended scorers across all modalities.")

    print("  Submitting prediction request (this can take a minute)...")
    scores = model.score_variant(
        interval         = interval,
        variant          = variant,
        variant_scorers  = scorers,
    )

    print("  Tidying scores to long-format DataFrame...")
    df = variant_scorers.tidy_scores(scores)
    print(f"  Got {len(df):,} rows across {df['output_type'].nunique()} modalities.")

    OUTPUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUTPUT_PATH, index=False)
    print(f"Wrote {OUTPUT_PATH}")
    print(f"Columns: {list(df.columns)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
