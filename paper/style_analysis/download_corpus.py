#!/usr/bin/env python3
"""
Phase A.4: Download PMC XML + supplementary files for every paper in corpus.tsv.

For each PMID:
  - resolve PMCID via esummary (one batch call for all PMIDs)
  - efetch PMC XML to corpus/<pmid>/pmc.xml
  - parse <supplementary-material> entries; download each to corpus/<pmid>/supplement/
  - write corpus/<pmid>/meta.json: {pmid, pmcid, doi, pii, n_supplements, supp_files}

PMC supplement URLs follow:
  https://www.ncbi.nlm.nih.gov/pmc/articles/{PMCID}/bin/{filename}
The XML `<media xlink:href="..."/>` or `<supplementary-material xlink:href="..."/>` carries the filename.

Polite: 0.4 s between requests. Failures are logged to download_errors.tsv.
"""
from __future__ import annotations
import csv
import json
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

NCBI = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
PMC_BIN = "https://www.ncbi.nlm.nih.gov/pmc/articles/{pmcid}/bin/{fn}"
TOOL = "alphavar-paper-style"
EMAIL = "ka.marhaba@gmx.de"
SLEEP = 0.4

OUTDIR = Path(__file__).resolve().parent
TSV = OUTDIR / "corpus.tsv"
CORPUS_DIR = OUTDIR / "corpus"
ERR_LOG = OUTDIR / "download_errors.tsv"

XLINK = "{http://www.w3.org/1999/xlink}href"

def http_get(url: str, params: dict | None = None, binary: bool = False) -> bytes:
    if params:
        url = f"{url}?{urllib.parse.urlencode(params)}"
    req = urllib.request.Request(url, headers={"User-Agent": f"{TOOL} (mailto:{EMAIL})"})
    with urllib.request.urlopen(req, timeout=120) as r:
        return r.read()

def load_corpus() -> list[dict]:
    rows = []
    with TSV.open() as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if parts[0] == "pmid":
                continue
            rows.append({"pmid": parts[0], "doi": parts[1], "pii": parts[2],
                         "stratum": parts[3], "year": parts[4], "rcr": parts[5],
                         "title": parts[6]})
    return rows

def resolve_pmcids(pmids: list[str]) -> dict[str, str | None]:
    params = {"db": "pubmed", "id": ",".join(pmids), "retmode": "json",
              "tool": TOOL, "email": EMAIL}
    j = json.loads(http_get(f"{NCBI}/esummary.fcgi", params))
    result = j.get("result", {})
    out: dict[str, str | None] = {}
    for uid in result.get("uids", []):
        rec = result.get(uid, {})
        pmcid = None
        for a in rec.get("articleids", []):
            if a.get("idtype") == "pmc":
                pmcid = a.get("value")
                break
        out[uid] = pmcid
    return out

def fetch_pmc_xml(pmcid: str) -> bytes:
    pmcid_num = pmcid.replace("PMC", "")
    params = {"db": "pmc", "id": pmcid_num, "retmode": "xml",
              "tool": TOOL, "email": EMAIL}
    return http_get(f"{NCBI}/efetch.fcgi", params)

def parse_supplements(xml_bytes: bytes) -> list[str]:
    # Returns list of supplementary-material filenames (xlink:href values).
    try:
        root = ET.fromstring(xml_bytes)
    except ET.ParseError:
        return []
    fns = []
    for sup in root.iter("supplementary-material"):
        href = sup.attrib.get(XLINK)
        if href:
            fns.append(href)
        for media in sup.iter("media"):
            mh = media.attrib.get(XLINK)
            if mh and mh not in fns:
                fns.append(mh)
        for graphic in sup.iter("graphic"):
            gh = graphic.attrib.get(XLINK)
            if gh and gh not in fns:
                fns.append(gh)
    # Dedupe preserving order, drop empties
    seen = set()
    out = []
    for f in fns:
        if f and f not in seen:
            seen.add(f)
            out.append(f)
    return out

def download_supplement(pmcid: str, filename: str, target: Path) -> tuple[bool, str]:
    url = PMC_BIN.format(pmcid=pmcid, fn=filename)
    try:
        data = http_get(url, binary=True)
        target.write_bytes(data)
        return True, f"{len(data)} bytes"
    except Exception as e:
        return False, str(e)

def main() -> None:
    rows = load_corpus()
    print(f"[download] {len(rows)} papers to fetch", file=sys.stderr)
    pmcid_map = resolve_pmcids([r["pmid"] for r in rows])
    print(f"[download] PMC coverage: {sum(1 for v in pmcid_map.values() if v)}/{len(rows)}",
          file=sys.stderr)

    err_rows: list[tuple[str, str, str, str]] = []  # pmid, what, fn, err
    summary: list[dict] = []
    for i, r in enumerate(rows, 1):
        pmid = r["pmid"]
        pmcid = pmcid_map.get(pmid)
        paper_dir = CORPUS_DIR / pmid
        paper_dir.mkdir(parents=True, exist_ok=True)
        supp_dir = paper_dir / "supplement"
        supp_dir.mkdir(exist_ok=True)
        rec = {"pmid": pmid, "pmcid": pmcid, "doi": r["doi"], "pii": r["pii"],
               "stratum": r["stratum"], "year": r["year"], "title": r["title"],
               "supp_files": []}

        if not pmcid:
            print(f"[{i:>2}/{len(rows)}] {pmid}: no PMC ID — skip", file=sys.stderr)
            err_rows.append((pmid, "no_pmcid", "", "skipped"))
            (paper_dir / "meta.json").write_text(json.dumps(rec, indent=2))
            continue

        xml_path = paper_dir / "pmc.xml"
        if xml_path.exists() and xml_path.stat().st_size > 1000:
            xml_bytes = xml_path.read_bytes()
            cached = True
        else:
            try:
                xml_bytes = fetch_pmc_xml(pmcid)
                xml_path.write_bytes(xml_bytes)
                cached = False
                time.sleep(SLEEP)
            except Exception as e:
                print(f"[{i:>2}/{len(rows)}] {pmid} ({pmcid}): pmc fetch failed: {e}",
                      file=sys.stderr)
                err_rows.append((pmid, "pmc_xml", "", str(e)))
                (paper_dir / "meta.json").write_text(json.dumps(rec, indent=2))
                continue

        fns = parse_supplements(xml_bytes)
        rec["supp_files"] = fns
        marker = "[cache]" if cached else "       "
        print(f"[{i:>2}/{len(rows)}] {pmid} {pmcid} {marker} XML {len(xml_bytes)//1024} kB, {len(fns)} supplements",
              file=sys.stderr)

        for fn in fns:
            target = supp_dir / fn
            if target.exists() and target.stat().st_size > 0:
                continue
            ok, info = download_supplement(pmcid, fn, target)
            if ok:
                print(f"           supp ok: {fn} ({info})", file=sys.stderr)
            else:
                print(f"           supp FAIL: {fn} ({info})", file=sys.stderr)
                err_rows.append((pmid, "supplement", fn, info))
            time.sleep(SLEEP)

        (paper_dir / "meta.json").write_text(json.dumps(rec, indent=2))
        summary.append(rec)

    if err_rows:
        with ERR_LOG.open("w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["pmid", "what", "filename", "error"])
            w.writerows(err_rows)
        print(f"[download] {len(err_rows)} errors logged to {ERR_LOG.name}", file=sys.stderr)
    print(f"[download] done. {len(summary)} papers have full text.", file=sys.stderr)

if __name__ == "__main__":
    main()
