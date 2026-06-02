#!/usr/bin/env python3
"""
Walk corpus/<pmid>/pmc.xml; pull every supplementary-material element's metadata.

Writes corpus/<pmid>/meta.json with enriched supplement fields:
  supp_count      int
  supp_formats    sorted unique list of file extensions
  supp_entries    list of dicts: {filename, ext, label, caption, content_type, sec_id}

Does not download supplement files (PMC PoW blocks). Characterization runs off
XML metadata, which is the actual signal the skill cares about (what TYPE of
content goes in App Note supplements: code, benchmarks, parameter tables, ext.
methods, additional figures).
"""
from __future__ import annotations
import json
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

OUTDIR = Path(__file__).resolve().parent
CORPUS_DIR = OUTDIR / "corpus"
XLINK = "{http://www.w3.org/1999/xlink}href"

def text_of(el) -> str:
    if el is None:
        return ""
    return " ".join(el.itertext()).strip()

def extract_one(xml_path: Path) -> list[dict]:
    try:
        root = ET.parse(xml_path).getroot()
    except (ET.ParseError, FileNotFoundError):
        return []
    out = []
    for sup in root.iter("supplementary-material"):
        sec_id = sup.attrib.get("id", "")
        content_type = sup.attrib.get("content-type", "")
        label = text_of(sup.find("label"))
        caption = text_of(sup.find("caption"))
        # Filenames live on <media>, <graphic>, or directly on the element
        fns = []
        for tag in ("media", "graphic"):
            for sub in sup.iter(tag):
                h = sub.attrib.get(XLINK)
                if h: fns.append(h)
        direct = sup.attrib.get(XLINK)
        if direct: fns.append(direct)
        for fn in fns or [""]:
            ext = fn.rsplit(".", 1)[-1].lower() if "." in fn else ""
            out.append({"filename": fn, "ext": ext, "label": label,
                        "caption": caption, "content_type": content_type,
                        "sec_id": sec_id})
    return out

def main() -> None:
    n_papers = 0
    n_with_supp = 0
    fmt_tally: dict[str, int] = {}
    for paper_dir in sorted(CORPUS_DIR.iterdir()):
        if not paper_dir.is_dir():
            continue
        meta_path = paper_dir / "meta.json"
        xml_path = paper_dir / "pmc.xml"
        if not meta_path.exists():
            continue
        meta = json.loads(meta_path.read_text())
        entries = extract_one(xml_path)
        meta["supp_entries"] = entries
        meta["supp_count"] = len(entries)
        meta["supp_formats"] = sorted({e["ext"] for e in entries if e["ext"]})
        meta_path.write_text(json.dumps(meta, indent=2))
        n_papers += 1
        if entries:
            n_with_supp += 1
            for e in entries:
                fmt_tally[e["ext"]] = fmt_tally.get(e["ext"], 0) + 1
    print(f"[supp] {n_papers} papers; {n_with_supp} have supplements", file=sys.stderr)
    print(f"[supp] format tally: {sorted(fmt_tally.items(), key=lambda x: -x[1])}",
          file=sys.stderr)

if __name__ == "__main__":
    main()
