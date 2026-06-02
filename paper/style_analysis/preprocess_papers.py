#!/usr/bin/env python3
"""
Pre-compute deterministic numeric fields and clean per-section text per paper.

For each corpus/<pmid>/pmc.xml:
  - Parse JATS XML
  - Identify Abstract, Introduction, Methods/Implementation, Results/Application,
    Discussion, and Availability sections via <title> heuristics
  - Strip XML tags, normalize whitespace, count words and sentences
  - Count citations (<xref ref-type="bibr">) per section
  - Count figures/tables; collect caption text
  - Write corpus/<pmid>/preproc.json with:
      sections: {name: {wc, sentences, citations, text}}
      figures: [{label, wc, has_methods_words}]
      tables: [{label, wc}]
      totals: {wc, sentences, citations}
      meta: {n_subheads, first_person_count, hedge_count, passive_pct}

Agents read preproc.json (small) instead of pmc.xml (large) for qualitative
extraction; numeric fields go straight into the aggregate.
"""
from __future__ import annotations
import json
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

OUTDIR = Path(__file__).resolve().parent
CORPUS_DIR = OUTDIR / "corpus"

SECTION_PATTERNS = [
    # Order matters: availability matched first so "Implementation and availability" goes there
    ("availability", re.compile(r"\b(availab\w*|software\s+access|code\s+access|distribution|licensing)\b", re.I)),
    ("abstract",     re.compile(r"\babstract\b", re.I)),
    ("introduction", re.compile(r"\b(introduction|background|motivation|preface)\b", re.I)),
    ("discussion",   re.compile(r"\b(discussion|conclusion\w*|future\s+work|limitation\w*|summary|outlook|perspective\w*)\b", re.I)),
    ("application",  re.compile(r"\b(result\w*|application\w*|case\s+stud\w*|example\w*|use\s+case\w*|benchmark\w*|evaluation|performance|comparison\w*|validation|illustration\w*)\b", re.I)),
    ("implementation", re.compile(r"\b(implementation|method\w*|approach\w*|algorithm\w*|design\w*|workflow\w*|software|architecture|overview|description\w*|feature\w*|usage|package\w*|module\w*|pipeline\w*|engine|framework\w*|material\w*\s+and\s+method\w*)\b", re.I)),
]
SUPP_TITLE = re.compile(r"^supplementary", re.I)

HEDGE_WORDS = re.compile(r"\b(may|might|could|possibly|perhaps|suggest(?:s|ed)?|likely|appears?|seems?|tend(?:s|ed)?|potentially|presumably|arguably|relatively)\b", re.I)
FIRST_PERSON = re.compile(r"\b(we|our|us|I)\b")
PASSIVE_HINT = re.compile(r"\b(is|are|was|were|been|being)\s+\w+ed\b", re.I)

def text_of(el) -> str:
    if el is None:
        return ""
    return "".join(el.itertext())

def clean(s: str) -> str:
    return re.sub(r"\s+", " ", s).strip()

def count_words(s: str) -> int:
    return len(re.findall(r"\b\w+\b", s))

def count_sentences(s: str) -> int:
    return max(1, len(re.findall(r"[.!?]+(?=\s+[A-Z]|\s*$)", s)))

def count_citations(el) -> int:
    return sum(1 for x in el.iter("xref") if x.attrib.get("ref-type") == "bibr")

def classify_section(title: str) -> str | None:
    t = clean(title).lower()
    t = re.sub(r"^[\d\.]+\s*", "", t)
    if SUPP_TITLE.match(t):
        return "__skip__"
    for name, pat in SECTION_PATTERNS:
        if pat.search(t):
            return name
    return None

def walk_sections(body, depth: int = 0) -> list[tuple[int, str, ET.Element]]:
    out = []
    for sec in body.findall("sec"):
        title_el = sec.find("title")
        title = clean(text_of(title_el)) if title_el is not None else ""
        out.append((depth, title, sec))
        out.extend(walk_sections(sec, depth + 1))
    return out

def collect_floats(root, tag: str) -> list[dict]:
    out = []
    for f in root.iter(tag):
        label = clean(text_of(f.find("label")))
        cap = f.find("caption")
        cap_text = clean(text_of(cap)) if cap is not None else ""
        out.append({"label": label, "caption_wc": count_words(cap_text),
                    "caption_text": cap_text[:500]})
    return out

def process_one(xml_path: Path) -> dict:
    try:
        root = ET.parse(xml_path).getroot()
    except (ET.ParseError, FileNotFoundError) as e:
        return {"error": str(e)}

    article = root.find(".//article") if root.tag != "article" else root
    if article is None:
        article = root

    # Abstract is usually under front/article-meta/abstract
    abstract_el = article.find(".//abstract")
    abstract_text = clean(text_of(abstract_el)) if abstract_el is not None else ""
    abstract_words = count_words(abstract_text)
    abstract_cites = count_citations(abstract_el) if abstract_el is not None else 0

    sections = {n: {"wc": 0, "sentences": 0, "citations": 0,
                    "text": "", "raw_titles": []}
                for n in ("abstract", "introduction", "implementation",
                          "application", "discussion", "availability", "other")}
    sections["abstract"]["wc"] = abstract_words
    sections["abstract"]["sentences"] = count_sentences(abstract_text)
    sections["abstract"]["citations"] = abstract_cites
    sections["abstract"]["text"] = abstract_text
    sections["abstract"]["raw_titles"] = ["(structured abstract)"]

    body = article.find(".//body")
    n_subheads = 0
    body_word_total = 0
    if body is not None:
        all_secs = walk_sections(body)
        n_subheads = sum(1 for d, _, _ in all_secs if d >= 1)
        for depth, title, sec in all_secs:
            if depth != 0:
                continue
            klass = classify_section(title)
            if klass == "__skip__":
                continue
            if klass is None:
                klass = "other"
            sec_text = clean(text_of(sec))
            wc = count_words(sec_text)
            body_word_total += wc
            sections[klass]["wc"] += wc
            sections[klass]["sentences"] += count_sentences(sec_text)
            sections[klass]["citations"] += count_citations(sec)
            sections[klass]["text"] += ("\n\n" if sections[klass]["text"] else "") + sec_text
            sections[klass]["raw_titles"].append(title)

    full_body_text = " ".join(s["text"] for s in sections.values())
    figures = collect_floats(article, "fig")
    tables = collect_floats(article, "table-wrap")

    return {
        "sections": {n: {"wc": d["wc"], "sentences": d["sentences"],
                         "citations": d["citations"], "raw_titles": d["raw_titles"]}
                     for n, d in sections.items()},
        "section_texts": {n: d["text"][:8000] for n, d in sections.items()},
        "figures": figures,
        "tables": tables,
        "totals": {
            "wc": sum(d["wc"] for d in sections.values()),
            "sentences": sum(d["sentences"] for d in sections.values()),
            "citations": sum(d["citations"] for d in sections.values()),
            "n_subheads": n_subheads,
            "n_figures": len(figures),
            "n_tables": len(tables),
        },
        "prose": {
            "first_person_count": len(FIRST_PERSON.findall(full_body_text)),
            "hedge_count": len(HEDGE_WORDS.findall(full_body_text)),
            "passive_hits": len(PASSIVE_HINT.findall(full_body_text)),
            "mean_sentence_len": (
                count_words(full_body_text) / max(1, count_sentences(full_body_text))
            ),
        },
    }

def main() -> None:
    n_ok = 0
    n_err = 0
    for paper_dir in sorted(CORPUS_DIR.iterdir()):
        if not paper_dir.is_dir():
            continue
        xml_path = paper_dir / "pmc.xml"
        if not xml_path.exists():
            n_err += 1
            continue
        out = process_one(xml_path)
        (paper_dir / "preproc.json").write_text(json.dumps(out, indent=2))
        if "error" in out:
            print(f"  {paper_dir.name}: {out['error']}", file=sys.stderr)
            n_err += 1
        else:
            n_ok += 1
    print(f"[preproc] ok={n_ok} err={n_err}", file=sys.stderr)

if __name__ == "__main__":
    main()
