# Extraction Brief — Bioinformatics Application Note Style Audit

You are one of 8 parallel agents extracting qualitative patterns from a corpus
of 55 published *Bioinformatics* (Oxford) Application Notes. Your output joins
the others' to build a reusable style skill that future paper-drafting can
follow.

## Your shard

A list of papers is provided to you as a TSV slice (`shards/shard_<k>.tsv`).
For each row, read its PMC full-text and produce **one JSON object per paper**,
appended to `extractions/agent_<k>.jsonl` (one line per paper, `\n`-separated).

## Per-paper inputs

For paper PMID `<pmid>` read these files under `paper/style_analysis/`:
- `corpus/<pmid>/preproc.json` — pre-computed section text + numeric fields
- `corpus/<pmid>/meta.json` — DOI, PII, stratum, supplement metadata
- `corpus/<pmid>/pmc.xml` — full JATS XML if you need richer context (raw refs,
  figure captions, table content); usually `preproc.json` is enough.

`preproc.json` already contains, per section
(`abstract`, `introduction`, `implementation`, `application`, `discussion`,
`availability`, `other`):
- word count, sentence count, citation count
- the cleaned text body (`section_texts[<name>]`)
- raw section titles seen in this paper

You do NOT recompute numeric fields. Only fill the qualitative ones.

## The schema (exactly these keys per paper)

```json
{
  "pmid": "string",
  "stratum": "A" or "B",
  "argument": {
    "problem_framing_1sent": "<=25 words: how does the paper frame the problem in its first 1-2 paragraphs?",
    "gap_claim_1sent":       "<=25 words: what gap does the paper claim to fill? quote-paraphrase from intro",
    "contribution_bullets":  ["<=3 bullets, each <=15 words, in the paper's own framing"],
    "explicit_non_goals":    "<=15 words; '' if none stated (rare)",
    "validation_strategy":   "<=25 words: what does the paper do to show its tool works?"
  },
  "rote_faden":          "<=40 words: the through-line connecting intro -> implementation -> application -> discussion. NOT a summary; the *argumentative spine*.",
  "negative_space":      "<=30 words: what's *conspicuously absent* given the topic? e.g. 'no benchmark vs. existing tools', 'no runtime numbers', 'no biological validation', 'no UI mentioned'",
  "quotable_phrases":    ["1-3 short verbatim sentences (each <=25 words) that exemplify how this paper writes — pick *moves* (transitions, claims, hedges, conclusions), not generic content"],
  "supplement_judgment": {
    "has_vignette":   true/false  (tutorial-style supplement?),
    "has_benchmark":  true/false  (comparison tables, runtime/memory figures?),
    "has_code_repo":  true/false  (paper text references a public repo: github/bitbucket/zenodo?),
    "has_extended_methods": true/false  (additional algorithmic detail beyond main paper?),
    "supp_notes":     "<=20 words on what the supplement appears to contain (from caption + filename hints)"
  }
}
```

### Hard rules

- Strict word caps. If you exceed, trim.
- Free text in English. Use the *paper's own framing*, not your paraphrase
  unless paraphrasing is necessary to fit the cap.
- `quotable_phrases` must be **verbatim** sentences from the paper body.
  Pick sentences that exemplify the App Note voice (declarative, terse,
  evidence-anchored). Avoid quoting the abstract.
- `negative_space` is the most important judgment field. Read the introduction
  and discussion carefully. What would a reviewer *expect* this paper to have
  done that it didn't? Examples: no comparison to existing tools, no error
  bars, no real-data application, no UI for non-coders.
- `rote_faden` should expose the spine: e.g. "Existing X is slow on Y →
  we propose Z using new technique W → demonstrate on benchmark B → outperforms
  by N%." NOT a summary.

## Output format

Write to `paper/style_analysis/extractions/agent_<k>.jsonl`, where `<k>` is
your shard number (told to you in the launch prompt). One JSON object per line.
Use `json.dumps(...)` with no indent. Append; don't overwrite previous lines.

After the file is written, reply to me with:
1. Your shard number and how many papers you processed.
2. The 3 most surprising patterns you noticed across your shard
   (e.g. "all 7 papers explicitly state the runtime", "5 of 7 lack any
   methods comparison", "abstract structure varies between …").
3. Any paper PMID that you couldn't process (missing files, malformed XML)
   and why.

Keep the reply under 250 words. The findings will inform the synthesis pass.

## Working directory

All paths are relative to `/home/karim/Documents/AlphaVaR/paper/style_analysis/`.
You should `cd` there or use absolute paths.
