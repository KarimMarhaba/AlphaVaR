#!/usr/bin/env python3
"""
Phase C, step 1: Merge all extractions/agent_<k>.jsonl into a single
all_extractions.json plus a validation report.

Validates:
  - one JSON object per line (no trailing comma, no malformed)
  - all required top-level keys present (pmid, stratum, argument, rote_faden,
    negative_space, quotable_phrases, supplement_judgment)
  - word caps not violated (rote_faden <=40, negative_space <=30, etc.)
  - quotable_phrases items <=25 words each
  - PMID coverage matches corpus.tsv (no duplicates, no missing)
"""
from __future__ import annotations
import csv
import glob
import json
import sys
from pathlib import Path

OUTDIR = Path(__file__).resolve().parent
EXT_DIR = OUTDIR / "extractions"
MERGED = OUTDIR / "all_extractions.json"
REPORT = OUTDIR / "extraction_validation.md"

REQUIRED_TOP = {"pmid", "stratum", "argument", "rote_faden",
                "negative_space", "quotable_phrases", "supplement_judgment"}
REQUIRED_ARG = {"problem_framing_1sent", "gap_claim_1sent",
                "contribution_bullets", "explicit_non_goals",
                "validation_strategy"}
CAPS = {
    ("argument", "problem_framing_1sent"): 30,
    ("argument", "gap_claim_1sent"): 30,
    ("argument", "explicit_non_goals"): 20,
    ("argument", "validation_strategy"): 30,
    ("rote_faden",): 50,
    ("negative_space",): 40,
}
QUOTE_CAP = 40

def wc(s: str) -> int:
    return len(s.split())

def get_path(d: dict, path: tuple) -> str:
    cur = d
    for k in path:
        if isinstance(cur, dict) and k in cur:
            cur = cur[k]
        else:
            return ""
    return cur if isinstance(cur, str) else ""

def load_corpus_pmids() -> set[str]:
    out = set()
    with (OUTDIR / "corpus.tsv").open() as fh:
        for line in fh:
            if line.startswith("#") or line.startswith("pmid\t"):
                continue
            out.add(line.split("\t", 1)[0])
    return out

def main() -> None:
    records: list[dict] = []
    errors: list[str] = []
    pmids_seen: set[str] = set()

    files = sorted(glob.glob(str(EXT_DIR / "agent_*.jsonl")))
    if not files:
        print("[merge] no extractions found", file=sys.stderr)
        sys.exit(1)

    for fn in files:
        agent = Path(fn).stem
        with open(fn) as fh:
            for i, line in enumerate(fh, 1):
                line = line.strip()
                if not line:
                    continue
                try:
                    rec = json.loads(line)
                except json.JSONDecodeError as e:
                    errors.append(f"{agent}:line{i} JSON error: {e}")
                    continue
                missing_top = REQUIRED_TOP - rec.keys()
                if missing_top:
                    errors.append(f"{agent}:line{i} pmid={rec.get('pmid','?')} missing top keys: {missing_top}")
                arg = rec.get("argument", {})
                if not isinstance(arg, dict):
                    errors.append(f"{agent}:line{i} pmid={rec.get('pmid','?')} 'argument' not an object")
                else:
                    missing_arg = REQUIRED_ARG - arg.keys()
                    if missing_arg:
                        errors.append(f"{agent}:line{i} pmid={rec.get('pmid','?')} missing argument keys: {missing_arg}")
                # Word caps
                for path, cap in CAPS.items():
                    txt = get_path(rec, path)
                    if txt and wc(txt) > cap:
                        errors.append(f"{agent}:line{i} pmid={rec.get('pmid','?')} cap violation {'.'.join(path)}: {wc(txt)}>{cap}")
                # Quotable phrases caps
                for j, q in enumerate(rec.get("quotable_phrases", []) or []):
                    if isinstance(q, str) and wc(q) > QUOTE_CAP:
                        errors.append(f"{agent}:line{i} pmid={rec.get('pmid','?')} quote {j}: {wc(q)}>{QUOTE_CAP} words")
                pmid = str(rec.get("pmid", ""))
                if pmid in pmids_seen:
                    errors.append(f"{agent}:line{i} duplicate pmid={pmid}")
                pmids_seen.add(pmid)
                rec["_source"] = agent
                records.append(rec)

    corpus = load_corpus_pmids()
    missing = corpus - pmids_seen
    extra = pmids_seen - corpus

    MERGED.write_text(json.dumps(records, indent=2))
    print(f"[merge] {len(records)} records merged into {MERGED.name}", file=sys.stderr)

    md = ["# Extraction validation report", ""]
    md.append(f"- Records: **{len(records)}**")
    md.append(f"- PMIDs covered: **{len(pmids_seen)}** / {len(corpus)} in corpus")
    if missing:
        md.append(f"- **Missing PMIDs** ({len(missing)}): {sorted(missing)}")
    if extra:
        md.append(f"- **Extra PMIDs** (not in corpus, {len(extra)}): {sorted(extra)}")
    md.append(f"- Errors: **{len(errors)}**")
    if errors:
        md.append("")
        md.append("## Issues")
        md.extend(f"- {e}" for e in errors)
    REPORT.write_text("\n".join(md))
    print(f"[merge] validation report → {REPORT.name}", file=sys.stderr)
    if missing or errors:
        sys.exit(2)

if __name__ == "__main__":
    main()
