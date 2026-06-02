#!/usr/bin/env python3
"""
Build corpus.tsv for the paper-style skill.

Phase A pipeline:
  1. esearch  "Bioinformatics"[Journal] for 2022-2025  (history-backed)
  2. efetch   in batches of 500, parse PubmedArticle XML
  3. Filter   PII prefix "bta" (Oxford Bioinformatics) AND abstract Label="SUMMARY"
              (App Note format, distinguishes from Original Paper "MOTIVATION/RESULTS")
  4. iCite    pull relative_citation_ratio for the filtered PMIDs
  5. Stratify A (theme-similar via title/abstract keyword hit)
              B (top RCR not in A)
  6. Resolve  Oxford article URL from DOI (academic.oup.com pattern)
  7. Write    paper/style_analysis/corpus.tsv

Polite to NCBI: 3 req/s without API key, single-threaded, 0.4s sleep between calls.
"""
from __future__ import annotations
import csv
import json
import re
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from datetime import date
from pathlib import Path

NCBI = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
ICITE = "https://icite.od.nih.gov/api/pubs"
TOOL = "alphavar-paper-style"
EMAIL = "ka.marhaba@gmx.de"
SLEEP = 0.4

OUTDIR = Path(__file__).resolve().parent
TSV = OUTDIR / "corpus.tsv"
APPNOTE_CACHE = OUTDIR / ".appnotes_cache.json"

# Keywords that flag a paper as Stratum A (theme-similar to AlphaVaR).
THEME_KEYWORDS = re.compile(
    r"\b("
    r"variant|variant.effect|missense|noncoding|non.coding|enhancer|"
    r"regulatory|chromatin|atac.seq|chip.seq|"
    r"alphagenome|alphamissense|enformer|cadd|revel|vep|deepsea|basenji|"
    r"deep.learning|neural.network|"
    r"genom\w*|fine.mapping|colocalization|eqtl|"
    r"functional.annotation|prioritiz\w+|"
    r"rna.seq|single.cell"
    r")\b",
    re.IGNORECASE,
)

def http_get(url: str, params: dict | None = None) -> bytes:
    if params:
        url = f"{url}?{urllib.parse.urlencode(params)}"
    req = urllib.request.Request(url, headers={"User-Agent": f"{TOOL} (mailto:{EMAIL})"})
    with urllib.request.urlopen(req, timeout=60) as r:
        return r.read()

def http_post(url: str, params: dict) -> bytes:
    data = urllib.parse.urlencode(params).encode()
    req = urllib.request.Request(url, data=data, headers={"User-Agent": f"{TOOL} (mailto:{EMAIL})"})
    with urllib.request.urlopen(req, timeout=120) as r:
        return r.read()

def esearch_history(term: str) -> tuple[str, str, int]:
    params = {
        "db": "pubmed", "term": term, "retmax": 0, "usehistory": "y",
        "retmode": "json", "tool": TOOL, "email": EMAIL,
    }
    j = json.loads(http_get(f"{NCBI}/esearch.fcgi", params))["esearchresult"]
    return j["webenv"], j["querykey"], int(j["count"])

def efetch_batch(webenv: str, querykey: str, start: int, n: int) -> ET.Element:
    params = {
        "db": "pubmed", "WebEnv": webenv, "query_key": querykey,
        "retstart": start, "retmax": n, "retmode": "xml",
        "tool": TOOL, "email": EMAIL,
    }
    xml = http_post(f"{NCBI}/efetch.fcgi", params)
    return ET.fromstring(xml)

def parse_records(root: ET.Element) -> list[dict]:
    out = []
    for art in root.findall("PubmedArticle"):
        pmid = art.findtext("MedlineCitation/PMID") or ""
        title = (art.findtext("MedlineCitation/Article/ArticleTitle") or "").strip()
        year = (art.findtext("MedlineCitation/Article/Journal/JournalIssue/PubDate/Year") or "")
        # DOI + PII via ELocationID
        doi = pii = ""
        for loc in art.findall("MedlineCitation/Article/ELocationID"):
            t = loc.attrib.get("EIdType", "")
            if t == "doi":
                doi = (loc.text or "").strip()
            elif t == "pii":
                pii = (loc.text or "").strip()
        # Backup via PubmedData/ArticleIdList
        for aid in art.findall("PubmedData/ArticleIdList/ArticleId"):
            t = aid.attrib.get("IdType", "")
            if t == "doi" and not doi:
                doi = (aid.text or "").strip()
            elif t == "pii" and not pii:
                pii = (aid.text or "").strip()
        # Abstract labels
        labels = []
        abstract_parts = []
        for ab in art.findall("MedlineCitation/Article/Abstract/AbstractText"):
            lab = ab.attrib.get("Label", "")
            if lab:
                labels.append(lab.upper())
            abstract_parts.append((ab.text or "").strip())
        abstract = " ".join(p for p in abstract_parts if p)
        out.append({
            "pmid": pmid, "title": title, "year": year,
            "doi": doi, "pii": pii,
            "labels": labels, "abstract": abstract,
        })
    return out

def is_oxford_appnote(rec: dict) -> bool:
    # Oxford Bioinformatics PII prefix is btaX (Adv uses vbaX)
    if not rec["pii"].lower().startswith("bta"):
        return False
    # App Note abstract format: SUMMARY + AVAILABILITY AND IMPLEMENTATION
    # Original Papers use MOTIVATION + RESULTS
    labs = set(rec["labels"])
    if "MOTIVATION" in labs or "RESULTS" in labs:
        return False
    return "SUMMARY" in labs

def fetch_icite(pmids: list[str]) -> dict[str, float]:
    # Limit ~100 PMIDs per request keeps URL under iCite's 4 KB cap.
    out: dict[str, float] = {}
    for i in range(0, len(pmids), 100):
        chunk = pmids[i:i + 100]
        params = {"pmids": ",".join(chunk)}
        j = json.loads(http_get(ICITE, params))
        for d in j.get("data", []):
            rcr = d.get("relative_citation_ratio")
            if rcr is not None:
                out[str(d["pmid"])] = float(rcr)
        time.sleep(SLEEP)
    return out

def oxford_url(doi: str) -> str:
    # Resolve via doi.org -- academic.oup.com handles redirects. Store doi.org URL.
    if not doi:
        return ""
    return f"https://doi.org/{doi}"

def main() -> None:
    today = date.today().isoformat()
    term = '"Bioinformatics"[Journal] AND ("2022/01/01"[PDAT] : "2025/12/31"[PDAT])'

    if APPNOTE_CACHE.exists():
        print(f"[{today}] loading cached appnotes from {APPNOTE_CACHE.name}", file=sys.stderr)
        appnotes = json.loads(APPNOTE_CACHE.read_text())
        print(f"  → {len(appnotes)} cached App Notes", file=sys.stderr)
    else:
        print(f"[{today}] esearch: {term}", file=sys.stderr)
        webenv, qkey, total = esearch_history(term)
        print(f"  → {total} candidate records", file=sys.stderr)
        BATCH = 500
        appnotes = []
        for start in range(0, total, BATCH):
            print(f"  efetch {start}/{total}", file=sys.stderr)
            root = efetch_batch(webenv, qkey, start, BATCH)
            recs = parse_records(root)
            appnotes.extend(r for r in recs if is_oxford_appnote(r))
            time.sleep(SLEEP)
        print(f"  → {len(appnotes)} Oxford App Notes after PII+abstract filter", file=sys.stderr)
        APPNOTE_CACHE.write_text(json.dumps(appnotes))

    # iCite RCR
    pmids = [r["pmid"] for r in appnotes]
    print(f"iCite RCR for {len(pmids)} PMIDs", file=sys.stderr)
    rcr = fetch_icite(pmids)

    # Stratify
    for r in appnotes:
        r["rcr"] = rcr.get(r["pmid"], 0.0)
        hay = (r["title"] + " " + r["abstract"]).lower()
        r["theme_hit"] = bool(THEME_KEYWORDS.search(hay))

    stratum_a = sorted(
        (r for r in appnotes if r["theme_hit"]),
        key=lambda r: r["rcr"], reverse=True,
    )[:25]
    a_pmids = {r["pmid"] for r in stratum_a}
    stratum_b = sorted(
        (r for r in appnotes if r["pmid"] not in a_pmids),
        key=lambda r: r["rcr"], reverse=True,
    )[:30]
    selected = [(r, "A") for r in stratum_a] + [(r, "B") for r in stratum_b]
    print(f"  → Stratum A = {len(stratum_a)}, Stratum B = {len(stratum_b)}, total = {len(selected)}", file=sys.stderr)

    # Write TSV
    with TSV.open("w", newline="") as fh:
        fh.write(f"# corpus built {today} from PubMed query: {term}\n")
        fh.write(f"# filter: PII prefix 'bta' (Oxford Bioinformatics) AND abstract Label SUMMARY (App Note format)\n")
        fh.write(f"# stratum A (theme-similar): top {len(stratum_a)} by RCR among theme-keyword hits\n")
        fh.write(f"# stratum B (stylistic): top {len(stratum_b)} by RCR among the rest\n")
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["pmid", "doi", "pii", "stratum", "year", "rcr", "title", "html_url"])
        for r, s in selected:
            w.writerow([r["pmid"], r["doi"], r["pii"], s, r["year"],
                        f"{r['rcr']:.3f}", r["title"], oxford_url(r["doi"])])
    print(f"wrote {TSV} ({len(selected)} rows)", file=sys.stderr)

if __name__ == "__main__":
    main()
