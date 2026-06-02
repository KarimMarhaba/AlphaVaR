#!/usr/bin/env python3
"""
Aggregate deterministic numeric fields across all corpus/<pmid>/preproc.json
and corpus/<pmid>/meta.json. Writes references/aggregate_stats.md.

Numerics covered:
  - per-section word counts, citation counts, sentence counts
  - total paper word count
  - prose: mean sentence length, first-person count, hedge count, passive hits
  - figures: count, caption word count
  - tables: count
  - citations: density per 100 words (overall + per section)
  - supplements: format distribution, count distribution

All stratified by Stratum A (theme-similar) vs B (stylistic exemplars) and
shown as median [Q1-Q3] with n (papers with non-zero value).
"""
from __future__ import annotations
import glob
import json
import statistics
from pathlib import Path

OUTDIR = Path(__file__).resolve().parent
REFDIR = OUTDIR / "references"
REFDIR.mkdir(exist_ok=True)
OUT = REFDIR / "aggregate_stats.md"

SECTIONS = ["abstract", "introduction", "implementation",
            "application", "discussion", "availability", "other"]

def load_all() -> list[dict]:
    out = []
    for fn in sorted(glob.glob(str(OUTDIR / "corpus" / "*" / "preproc.json"))):
        p = json.loads(Path(fn).read_text())
        if "error" in p:
            continue
        pmid = Path(fn).parent.name
        meta = json.loads((Path(fn).parent / "meta.json").read_text())
        p["pmid"] = pmid
        p["stratum"] = meta.get("stratum", "?")
        p["supp_formats"] = meta.get("supp_formats", [])
        p["supp_count"] = meta.get("supp_count", 0)
        out.append(p)
    return out

def quartiles(vals: list[float]) -> tuple[int, int, int]:
    if not vals:
        return (0, 0, 0)
    if len(vals) < 4:
        m = int(statistics.median(vals))
        return (m, m, m)
    q = statistics.quantiles(vals, n=4)
    return (int(q[0]), int(q[1]), int(q[2]))

def section_table(papers: list[dict]) -> str:
    lines = ["| Section | All papers (median [Q1-Q3]) | Stratum A | Stratum B | non-zero (all) |",
             "|---|---|---|---|---|"]
    for s in SECTIONS:
        all_v = [p["sections"][s]["wc"] for p in papers]
        a_v = [p["sections"][s]["wc"] for p in papers if p["stratum"] == "A"]
        b_v = [p["sections"][s]["wc"] for p in papers if p["stratum"] == "B"]
        q_all = quartiles(all_v); q_a = quartiles(a_v); q_b = quartiles(b_v)
        nz = sum(1 for v in all_v if v > 0)
        lines.append(f"| {s} | {q_all[1]} [{q_all[0]}-{q_all[2]}] | {q_a[1]} [{q_a[0]}-{q_a[2]}] | {q_b[1]} [{q_b[0]}-{q_b[2]}] | {nz}/{len(papers)} |")
    # Total
    total = [p["totals"]["wc"] for p in papers]
    ta = [p["totals"]["wc"] for p in papers if p["stratum"] == "A"]
    tb = [p["totals"]["wc"] for p in papers if p["stratum"] == "B"]
    q = quartiles(total); qa = quartiles(ta); qb = quartiles(tb)
    lines.append(f"| **TOTAL** | **{q[1]} [{q[0]}-{q[2]}]** | **{qa[1]} [{qa[0]}-{qa[2]}]** | **{qb[1]} [{qb[0]}-{qb[2]}]** | {len(papers)}/{len(papers)} |")
    return "\n".join(lines)

def citation_density_table(papers: list[dict]) -> str:
    lines = ["| Section | Median cites | Median wc | Cites per 100w (median) | Stratum A 100w | Stratum B 100w |",
             "|---|---|---|---|---|---|"]
    for s in SECTIONS:
        if s == "availability":
            continue
        cites = [p["sections"][s]["citations"] for p in papers]
        wcs = [p["sections"][s]["wc"] for p in papers]
        densities = [(c / w) * 100 if w >= 50 else None
                     for c, w in zip(cites, wcs)]
        densities = [d for d in densities if d is not None]
        dens_a = [(p["sections"][s]["citations"] / p["sections"][s]["wc"]) * 100
                  for p in papers if p["stratum"] == "A" and p["sections"][s]["wc"] >= 50]
        dens_b = [(p["sections"][s]["citations"] / p["sections"][s]["wc"]) * 100
                  for p in papers if p["stratum"] == "B" and p["sections"][s]["wc"] >= 50]
        med_c = int(statistics.median(cites)) if cites else 0
        med_w = int(statistics.median(wcs)) if wcs else 0
        med_d = round(statistics.median(densities), 2) if densities else 0
        med_a = round(statistics.median(dens_a), 2) if dens_a else 0
        med_b = round(statistics.median(dens_b), 2) if dens_b else 0
        lines.append(f"| {s} | {med_c} | {med_w} | {med_d} | {med_a} | {med_b} |")
    return "\n".join(lines)

def figure_table(papers: list[dict]) -> str:
    n_figs = [p["totals"]["n_figures"] for p in papers]
    n_tabs = [p["totals"]["n_tables"] for p in papers]
    cap_wcs = [f["caption_wc"] for p in papers for f in p.get("figures", [])]
    q_f = quartiles(n_figs); q_t = quartiles(n_tabs); q_c = quartiles(cap_wcs)
    has_fig = sum(1 for n in n_figs if n > 0)
    has_tab = sum(1 for n in n_tabs if n > 0)
    return (
        f"- **Figure count per paper**: median {q_f[1]} [{q_f[0]}-{q_f[2]}] · {has_fig}/{len(papers)} papers have at least one\n"
        f"- **Table count per paper**: median {q_t[1]} [{q_t[0]}-{q_t[2]}] · {has_tab}/{len(papers)} have at least one\n"
        f"- **Figure-caption word count**: median {q_c[1]} [{q_c[0]}-{q_c[2]}] words across {len(cap_wcs)} captions\n"
    )

def prose_table(papers: list[dict]) -> str:
    lines = ["| Metric | Median [Q1-Q3] | Stratum A median | Stratum B median |",
             "|---|---|---|---|"]
    for key, label in [
        ("mean_sentence_len", "Mean sentence length (words)"),
        ("first_person_count", "First-person 'we/our/us' count (body)"),
        ("hedge_count", "Hedge-word count (body)"),
        ("passive_hits", "Passive-voice hits (body)"),
    ]:
        all_v = [p["prose"][key] for p in papers]
        a_v = [p["prose"][key] for p in papers if p["stratum"] == "A"]
        b_v = [p["prose"][key] for p in papers if p["stratum"] == "B"]
        if "len" in key:
            q = (round(statistics.quantiles(all_v)[0], 1), round(statistics.median(all_v), 1), round(statistics.quantiles(all_v)[2], 1))
            ma = round(statistics.median(a_v), 1); mb = round(statistics.median(b_v), 1)
        else:
            q = quartiles(all_v); ma = int(statistics.median(a_v)); mb = int(statistics.median(b_v))
        lines.append(f"| {label} | {q[1]} [{q[0]}-{q[2]}] | {ma} | {mb} |")
    return "\n".join(lines)

def supplement_summary(papers: list[dict]) -> str:
    has = sum(1 for p in papers if p["supp_count"] > 0)
    fmts: dict[str, int] = {}
    for p in papers:
        for f in p["supp_formats"]:
            fmts[f] = fmts.get(f, 0) + 1
    fmt_str = ", ".join(f"{f}×{n}" for f, n in sorted(fmts.items(), key=lambda x: -x[1]))
    return (
        f"- **Papers with supplementary material**: {has}/{len(papers)}\n"
        f"- **Format distribution** (papers may have multiple supplements): {fmt_str or '—'}\n"
        f"- Note: PMC's Proof-of-Work challenge blocks programmatic download of the supplement files themselves; characterization is limited to file format and JATS caption metadata.\n"
    )

def main() -> None:
    papers = load_all()
    n_a = sum(1 for p in papers if p["stratum"] == "A")
    n_b = sum(1 for p in papers if p["stratum"] == "B")

    md = []
    md.append("# Aggregate numeric statistics — Bioinformatics App Note corpus\n")
    md.append(f"Computed from {len(papers)} papers (Stratum A theme-similar: {n_a}, Stratum B stylistic exemplars: {n_b}). Source: `paper/style_analysis/corpus/*/preproc.json`.\n")
    md.append("All numbers are deterministic (regex+XML parse); see `preprocess_papers.py` for the exact rules.\n")

    md.append("## Section word counts\n")
    md.append("App Notes have no formally fixed structure beyond Abstract + Availability. The implementation section is by far the largest; introductions sit around 400 words; discussions are short when present at all. The `other` bucket holds idiosyncratic top-level sections that don't fit the five canonical labels.\n")
    md.append(section_table(papers) + "\n")

    md.append("## Citation density\n")
    md.append("Per-100-word citation density tells you where evidence is expected to cluster. Densities computed only for sections with ≥50 words.\n")
    md.append(citation_density_table(papers) + "\n")

    md.append("## Figures and tables\n")
    md.append(figure_table(papers))

    md.append("\n## Prose statistics\n")
    md.append("Computed over the concatenated body text (sections excluding abstract).\n")
    md.append(prose_table(papers) + "\n")

    md.append("## Supplementary material\n")
    md.append(supplement_summary(papers))

    OUT.write_text("\n".join(md))
    print(f"wrote {OUT}", file=__import__("sys").stderr)

if __name__ == "__main__":
    main()
