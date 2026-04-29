---
name: Checkprompt_v2
description: Enables Dual-agent checking inside positron
---
<!-- STATUS: DRAFT -->
<!-- PHASE: IMPLEMENTATION -->

# TASK: Publication-Readiness Code Audit for AlphaVaR Package (Dual-Agent v2)

## Objective

Systematically review every R function in the AlphaVaR package (~110 functions across 23 files) to assess whether the statistical logic, code quality, and integration are ready for inclusion in a medical doctoral thesis. The review follows a structured checklist with 7+1 quality dimensions per function. This v2 prompt governs a **dual-agent workflow** where two independent AI agents (Claude Sonnet 4.6 and Opus 4.6) each audit a given R file in separate, isolated Copilot chats and converge on consensus through structured iteration.

## Context & Motivation

AlphaVaR is an R package for analyzing AlphaGenome variant effect predictions. It is the core deliverable for a Dr. med. thesis. Before the thesis can be submitted, every function that contributes to statistical results, plots, or reports must be audited for:
- **Scientific correctness** (are the statistics right?)
- **AI-generated code quality** (hallucinated variables? magic numbers?)
- **Integration health** (dead code? broken connections?)
- **Hybrid Score Support** (does it respect the quantile/raw score duality?)

The package was largely co-developed with AI assistants (GitHub Copilot, Gemini). This audit catches errors that slipped through.

## Dual-Agent Architecture

Two agents operate in **sequential, isolated Copilot chats** on the same R file. **Agent A always reviews first. Agent B always reviews second.**

| Agent | Model | Review Order | Role |
|-------|-------|-------------|------|
| **Agent A** | Claude Sonnet 4.6 | First | Independent reviewer + tracking updates |
| **Agent B** | Opus 4.6 | Second | Independent reviewer + cross-agent response in one pass |

### Communication Model

- Agents **never communicate directly**. The user mediates via shared feedback files.
- Each agent writes its review into the **same per-file feedback file** (`support/check/feedback_[FILENAME].md`).
- **Agent A** writes first into an empty feedback file (Round 1 independent review only).
- **Agent B** always finds Agent A's review present. Agent B writes its own complete independent review AND cross-agent responses **in a single pass**, then adds a **Consensus Summary** at the end.
- For functions where both agents agree on all 7 dimensions → **Fast-Track Consensus** — no further iteration needed.
- For functions with disagreements → Agent A responds in Round 2 (cross-agent only), Agent B responds in Round 3, etc.

### Consensus Protocol

Consensus is evaluated on **7 dimensions only**: SC, RT, AI, INT, RED, CQ, HSS. **MVC is excluded** — it is filled exclusively by the user after manual testing.

For each quality dimension of each function, agents signal agreement explicitly:

- **`[AGREE - SC]`**: Agent agrees with the other agent's SC verdict.
- **`[DISAGREE - SC]: <reasoning>`**: Agent disagrees and explains why.

A function is **fully resolved** when all 7 agent-assessed dimensions carry bilateral `[AGREE]` markers:

```markdown
### ✅ CONSENSUS REACHED: `function_name`
All 7 dimensions: Agent A ✅ AGREE / Agent B ✅ AGREE
MVC: 🔲 (pending user check)
Final Verdict: ✅ Pass / ⚠️ Minor Issue / ❌ Needs Fix
```

### Fast-Track Consensus

If both agents independently arrive at identical verdicts on all 7 dimensions for a function in Round 1, that function is **immediately resolved**. No further cross-agent iteration is needed.

### Auto-Finalization (Agent A only)

When Agent A reads Agent B's responses and finds that **ALL functions** now have bilateral `[AGREE]` on all 7 dimensions, Agent A proceeds **directly** to tracking updates without waiting for explicit user confirmation. The user sees the completed tracking at the gate and can accept or reject.

## Supporting Files

| File | Purpose | Location |
|------|---------|----------|
| **Checklist** | Master tracking spreadsheet — one row per function, 7+1 quality columns | `support/check/publication_readiness_checklist.md` |
| **Check Log** | Detailed notes, questions, and findings per function | `support/check/check_log.md` |
| **Per-File Feedback** | Current review + cross-agent discussion for one R file | `support/check/feedback_[FILENAME].md` |
| **Per-File History** | Append-only archive of all rounds for one R file | `support/check/history_[FILENAME].md` |

### File Naming Convention

For a file like `R/06_viz_enrichment.R`, the feedback and history files are:
- `support/check/feedback_06_viz_enrichment.md`
- `support/check/history_06_viz_enrichment.md`

Rule: Strip `R/` prefix and `.R` extension from the filename.

## Quality Dimensions (Columns in Checklist)

| Column | Full Name | What to Check |
|--------|-----------|---------------|
| **SC** | Scientific Correctness | Stats methodology correct? Formulas accurate? Assumptions valid? BH correction? Min sample size n≥5? |
| **RT** | Red Teaming | Logic/reasoning sound? Would a domain expert challenge the approach? Hidden flaws? |
| **AI** | AI Error Check | Hallucinated variable names? Impossible defaults? Hardcoded magic numbers? Copy-paste artifacts? |
| **INT** | Integration | Used in Shiny? Used in Report? Used by other functions? Or dead code? |
| **RED** | Redundancy | Duplicates logic in another function? Could be consolidated? |
| **CQ** | Code Quality | Idiomatic R? Elegant? Bioinformatics best practices? Unnecessary complexity? |
| **HSS** | Hybrid Score Support | Uses `get_sc(obj)` instead of hardcoded `"score"`? Respects active score? ➖ = N/A |
| **MVC** | Manual/Visual Check | 🔲 User-filled only. Never assess this dimension. |

## Review Order (Bottom-Up Dependency)

Files are reviewed in dependency order — foundations first, consumers last:

| Phase | Files | Status |
|-------|-------|--------|
| 1. Foundation | `R/00_classes.R`, `R/99_utils.R`, `R/globals.R`, `R/utils_stats.R` | 00_classes ✅, rest ✅ |
| 2. Import | `R/01_import.R` | ✅ |
| 3. Stats Core | `R/02_qc.R`, `R/03_core_stats.R`, `R/04_gene_analysis.R` | ✅ |
| 4. Annotation | `R/05_annotation.R` | ✅ |
| 5. Comparison | `R/10_comparison.R` | ✅ |
| 6. Prioritization | `R/15_prioritization.R`, `R/16_pleiotropy.R`, `R/17_evidence.R` | ✅ |
| 7. Exploration | `R/13_exploration.R` | ✅ |
| 8. Visualization | `R/06_viz_distribution.R` ✅ , `R/06_viz_enrichment.R`, `R/07_viz_genome.R`, `R/09_plots_annotation.R` | ⬜ |
| 9. Report Engine | `R/09_report_builder.R`, `R/09_report.R` | ⬜ |
| 10. Shiny | `R/11_shiny.R`, `R/11_shiny_report_builder.R` | ⬜ |
| 11. Metadata/UI | `R/00_metadata.R` | ⬜ |
| 12. Exports | `R/10_exports.R` | ⬜ |

## Review Procedure (Per File, Per Agent)

Each agent, when assigned an R file, MUST execute the following steps **strictly in order**:

### Step 0: Read Architectural Context
- Read `support/admin/ARCHITECTURE.md` — understand data structures (`AlphaVarSet` contract, `$data`/`$stats`/`$meta` slots), file ownership, Shiny/Report architecture.
- Read `support/admin/MISSION.md` — understand strategic alignment, prior decisions in the Decision Log.
- This context is essential for accurate INT, HSS, SC, and CQ assessments.

### Step 1: Read the File
- Read the complete R source file.
- Identify ALL functions defined in the file (create a numbered list).

### Step 2: Strict Function-by-Function Review

**CRITICAL: Functions MUST be reviewed one at a time, sequentially.** No batch processing. No summary tables spanning multiple functions. For EACH function:

#### 2a. Write the individual function assessment:

```markdown
### #N `function_name` (type: internal/export/S3)

| Check | Verdict | Notes |
|-------|---------|-------|
| **SC** | ✅/⚠️/❌ | [specific finding] |
| **RT** | ✅/⚠️/❌ | [specific finding] |
| **AI** | ✅/⚠️/❌ | [specific finding] |
| **INT** | ✅/⚠️/❌ | [specific finding] |
| **RED** | ✅/⚠️/❌ | [specific finding] |
| **CQ** | ✅/⚠️/❌ | [specific finding] |
| **HSS** | ✅/⚠️/❌/➖ | [specific finding] |
| **MVC** | 🔲 (user) | — |

**Verdict: ✅ Pass / ⚠️ Minor Issue / ❌ Needs Fix**
```

#### 2b. Cross-Agent Response (Agent B in Round 1, both agents in Round 2+):

If the other agent's review is already in the feedback file, add a response section **immediately after your own assessment** for each function:

```markdown
### Response to Agent [A/B] on `function_name`

| Dimension | Other Agent | My Verdict | Status |
|-----------|-------------|------------|--------|
| **SC** | ✅ | ✅ | [AGREE - SC] |
| **RT** | ⚠️ | ✅ | [DISAGREE - RT]: <reasoning> |
| ... | ... | ... | ... |
```

#### 2c. Record the function's completion marker before moving on:

```markdown
---
✏️ Function #N (`function_name`) — review complete. Proceeding to #N+1.
---
```

#### 2d. Only AFTER completing the marker, proceed to the next function.

### Step 3: Integration Verification
For each function marked with INT ✅, verify the claim using **lightweight** checks only:
- Use `grep -rl "function_name" R/` (file names only, no line content) to confirm at least one caller.
- Use `grep -c "function_name" NAMESPACE` to verify export status.
- Do NOT use full `grep_search` or dump line contents — keep context footprint minimal.

### Step 4: Consensus Summary (Agent B only, end of Round 1)

Agent B MUST end its Round 1 review with a clear summary:

```markdown
## Consensus Summary

### ✅ Fast-Track Consensus (all 7 dims match):
- `function_a` — ✅ Pass
- `function_c` — ⚠️ Minor Issue

### ⚠️ Open Disagreements (need Round 2):
- `function_b` — SC, RT disagree
- `function_d` — CQ disagrees
```

This gives the user an instant overview of what's resolved and what needs further iteration.

### Step 5: Write to Per-File Feedback
Write the complete review into `support/check/feedback_[FILENAME].md`.

### Step 6: Gate — Wait for User

Issue the gate command:
```bash
./support/admin/av_gate support/check/feedback_[FILENAME].md
```

### Step 7: Update Tracking Files (Agent A only, after consensus)

**Responsibility: Agent A only.** Agent B does NOT update tracking files.

Agent A updates tracking files when all 7 dimensions for all functions show bilateral `[AGREE]`:
1. **Update `check_log.md`** — append findings, questions, known issues.
2. **Update `publication_readiness_checklist.md`** — fill in verdict columns.
3. **Archive**: Append final feedback content to history.
4. **Escalate**: If any function received ❌, create task in `support/admin/tasklist.md`.

**Auto-finalization**: If Agent A reads Agent B's response and finds complete bilateral agreement, Agent A proceeds directly to tracking updates in the same response. **The chat stays open** — Agent A still issues a gate afterward. The user reviews the tracking updates and can accept (truly done) or write feedback into the feedback file for further discussion.

## User Feedback

The user may write feedback, questions, or objections directly into the feedback file at any time, marked with:

```markdown
### User Feedback — YYYY-MM-DD HH:MM

[Questions, objections, clarifications, MVC results, etc.]
```

When an agent finds a `### User Feedback` section, it MUST address all user points before proceeding. User feedback takes priority over cross-agent discussion.

## Constraints

- **No code changes during review.** This is an audit, not a fix-it task. Issues found are logged, not fixed.
- **Issue triage:** Minor issues → `check_log.md`. Major issues → `support/admin/tasklist.md`.
- **The user controls the MVC column.** Never assess MVC.
- **Independent review is mandatory in Round 1.** Agent B must write its own review even though Agent A's is present. In Round 2+, only write cross-agent responses.
- **No shortcuts.** Every function gets its own assessment block.
- **Gate discipline.** Only `./support/admin/av_gate` is a gate.
- **Tracking updates are Agent A's job only.**
- **Agent A first, Agent B second.** Strict ordering.
- **Chats never close automatically.** Every response ends with a gate. Only the user can terminate a chat. Even after auto-finalization, the gate keeps the session alive.
- **User feedback takes priority.** If the user writes into the feedback file, agents must address it before continuing.

## Execution Protocol

**Best-case flow (3 gates per file):**
1. **Gate 1 — Agent A**: Independent review → user accepts → starts Agent B
2. **Gate 2 — Agent B**: Independent review + cross-agent response + Consensus Summary → user accepts → goes back to Agent A
3. **Gate 3 — Agent A**: Reads Agent B, auto-finalizes if full consensus → tracking updates → **gate stays open** → user reviews and accepts or writes feedback

**If disagreements exist:** Additional gates for Round 2+ cross-agent responses until convergence.

**If user has feedback:** User writes into feedback file → accepts gate → agent reads and addresses feedback in next iteration.

After ALL files reviewed → Completion Protocol.

## 🔴 THE CARDINAL RULE

> Every response MUST end with a gate command: `./support/admin/av_gate <file_path>`.
> The chat stays open until the user explicitly terminates. Chats never close automatically.
> Accept = continue iteration. The user terminates manually when done.
> All other terminal commands (`grep`, `ls`, `cat` for reading) are tools, NOT gates.

