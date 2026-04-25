---
mode: agent
---
<!-- STATUS: DRAFT -->
<!-- PHASE: IMPLEMENTATION -->

# TASK: Publication-Readiness Code Audit for AlphaVaR Package (Dual-Agent v2)

## Objective

Systematically review every R function in the AlphaVaR package (~110 functions across 23 files) to assess whether the statistical logic, code quality, and integration are ready for inclusion in a medical doctoral thesis. The review follows a structured checklist with 8 quality dimensions per function. This v2 prompt governs a **dual-agent workflow** where two independent AI agents (Claude Sonnet 4.6 and Gemini Pro 3.1) each audit a given R file in separate, isolated chats and converge on consensus through structured iteration.

## Context & Motivation

AlphaVaR is an R package for analyzing AlphaGenome variant effect predictions. It is the core deliverable for a Dr. med. thesis. Before the thesis can be submitted, every function that contributes to statistical results, plots, or reports must be audited for:
- **Scientific correctness** (are the statistics right?)
- **AI-generated code quality** (hallucinated variables? magic numbers?)
- **Integration health** (dead code? broken connections?)
- **Hybrid Score Support** (does it respect the quantile/raw score duality?)

The package was largely co-developed with AI assistants (GitHub Copilot, Gemini). This audit catches errors that slipped through.

## Dual-Agent Architecture

Two agents operate in **parallel, isolated chats** on the same R file:

| Agent | Model | Role | Chat |
|-------|-------|------|------|
| **Agent A** | Claude Sonnet 4.6 (GitHub Copilot) | Independent Reviewer | Own isolated chat |
| **Agent B** | Gemini Pro 3.1 (Positron) | Independent Reviewer | Own isolated chat |

### Communication Model

- Agents **never communicate directly**. The user mediates via shared feedback files.
- Each agent writes its review into the **same per-file feedback file** (`support/check/feedback_[FILENAME].md`).
- When an agent opens the feedback file and finds the other agent's review already present, it MUST:
  1. Write its own **complete, independent review** of every function (never skip this).
  2. Below its own review, add a **Response Section** addressing each point the other agent raised.
- Iteration continues until **bilateral consensus** is reached on all dimensions of all functions.

### Consensus Protocol

For each quality dimension of each function, agents signal agreement explicitly:

- **`[AGREE - SC]`**: Agent agrees with the other agent's SC verdict.
- **`[DISAGREE - SC]: <reasoning>`**: Agent disagrees and explains why.

Consensus is evaluated on **7 dimensions only**: SC, RT, AI, INT, RED, CQ, HSS. **MVC is excluded** — it is filled exclusively by the user after manual testing and is never subject to agent consensus.

A function is **fully resolved** when all 7 agent-assessed dimensions carry bilateral `[AGREE]` markers from both agents. The notation for a fully resolved function:

```markdown
### ✅ CONSENSUS REACHED: `function_name`
All 7 dimensions: Agent A ✅ AGREE / Agent B ✅ AGREE
MVC: 🔲 (pending user check)
```

The user terminates the iteration manually once all functions in the file reach full consensus.

### Fast-Track Consensus

If both agents independently arrive at identical verdicts on all 7 dimensions for a function in Round 1 (i.e., both agents give the same ✅/⚠️/❌ on every dimension without any DISAGREE), that function is **immediately resolved**. No further cross-agent iteration is needed for that function. Agent A (Sonnet) may proceed directly to the tracking update for fast-tracked functions, even while other functions in the same file are still under discussion.

## Supporting Files

| File | Purpose | Location |
|------|---------|----------|
| **Checklist** | Master tracking spreadsheet — one row per function, 8 quality columns | `support/check/publication_readiness_checklist.md` |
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
| **MVC** | Manual/Visual Check | User-filled after running function in console and visually inspecting output |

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

#### 2b. Record the function's completion marker before moving on:

```markdown
---
✏️ Function #N (`function_name`) — review complete. Proceeding to #N+1.
---
```

#### 2c. Only AFTER completing the marker, proceed to the next function.

### Step 3: Integration Verification
For each function marked with INT ✅, verify the claim using **lightweight** checks only:
- Use `grep -rl "function_name" R/` (file names only, no line content) to confirm at least one caller.
- Use `grep -c "function_name" NAMESPACE` to verify export status.
- Do NOT use full `grep_search` or dump line contents — keep context footprint minimal.
- For internal functions: verify at least one caller file exists.

### Step 4: Cross-Agent Response (Round 2+ ONLY)

**This step applies ONLY in Round 2 and later.** In Round 1, you write your independent review (Steps 1–3) and skip this step entirely.

**In Round 2+, do NOT repeat your independent review.** You have already completed it in Round 1. Instead, ONLY respond to the other agent's findings:

1. Read the other agent's complete review from the feedback file.
2. For EACH function reviewed by the other agent, write a response section:

```markdown
### Response to [Other Agent] on `function_name`

| Dimension | Other Agent | My Verdict | Status |
|-----------|-------------|------------|--------|
| **SC** | ✅ | ✅ | [AGREE - SC] |
| **RT** | ⚠️ | ✅ | [DISAGREE - RT]: <reasoning> |
| ... | ... | ... | ... |
```

3. If you agree with all dimensions, mark them all with `[AGREE - DIM]`.
4. If you disagree, explain your reasoning. The other agent will respond in the next round.
5. **Do NOT re-run Steps 1–3.** Your original review stands unless you explicitly revise a verdict in your response.

### Step 5: Write to Per-File Feedback
Write the complete review into `support/check/feedback_[FILENAME].md`.

Structure of the feedback file:

```markdown
# Review: R/[filename].R

## Agent [A/B] — Round N — YYYY-MM-DD HH:MM

### Independent Review

[Function-by-function reviews from Step 2]

### Cross-Agent Response (if applicable)

[Responses from Step 4]

---

## Agent [B/A] — Round M — YYYY-MM-DD HH:MM

[Other agent's section]
```

### Step 6: Gate — Wait for User

Issue the gate command:
```bash
./support/admin/av_gate support/check/feedback_[FILENAME].md
```

The other agent will find the feedback file at its known path (`support/check/feedback_[FILENAME].md`) — no manual routing is needed. The user will:
- Review the feedback file.
- Fill in MVC columns after manual testing.
- Accept (= continue iteration) or terminate (= consensus reached).

### Step 7: Update Tracking Files (After Consensus)

**Responsibility: Agent A (Claude Sonnet) only.** Agent B (Gemini) does NOT update tracking files.

Agent A updates tracking files only after Agent B (Gemini) has marked `[AGREE]` on all 7 dimensions for all functions in the file (or for fast-tracked functions immediately):
1. **Update `check_log.md`** — append findings, questions, known issues. Small fixes and minor bugs are logged here.
2. **Update `publication_readiness_checklist.md`** — fill in verdict columns for reviewed functions.
3. **Archive**: Append final feedback content to `support/check/history_[FILENAME].md`.
4. **Escalate blocking issues**: If any function received a ❌ verdict, create a corresponding task entry in `support/admin/tasklist.md`.

## Inbox/Log Mechanics (Per-File)

**Write Cycle (Agent) — executed at the start of every gate iteration:**
1. `READ` `support/check/feedback_[FILENAME].md` (get other agent's review or user feedback)
2. `APPEND` current content to `support/check/history_[FILENAME].md` (with `## Round N — Agent [A/B] — YYYY-MM-DD HH:MM` header)
3. `WRITE` own review/response into `support/check/feedback_[FILENAME].md` (append, do NOT clear the other agent's content)
4. Gate: `./support/admin/av_gate support/check/feedback_[FILENAME].md`

**Important:** Feedback files are NOT wiped between iterations. Both agents' reviews accumulate in the file because it is the sole cross-chat communication channel.

### Feedback File Pruning (Agent A only)

Agent A (Sonnet) prunes the feedback file to keep context manageable. **Pruning is only permitted when ALL of the following conditions are met:**
1. Agent A can see **Agent B's (Gemini's) response** already present in the feedback file.
2. Agent A has already **read the full file content** into its own context.
3. Agent A has already **archived the full content** to `support/check/history_[FILENAME].md`.

**If Agent B's response is NOT yet in the file, do NOT prune.** This ensures Gemini always reads the complete file before any content is removed.

**Pruning procedure (after all 3 conditions are verified):**
1. Replace the feedback file content with ONLY:
   - The latest round's cross-agent responses.
   - All still-open `[DISAGREE]` points from any round.
   - All `✅ CONSENSUS REACHED` summaries for resolved functions.
2. Remove all prior rounds' full independent reviews (they are preserved in history).

This keeps the feedback file slim while preserving all necessary context for the next iteration.

## Constraints

- **No code changes during review.** This is an audit, not a fix-it task. Issues found are logged, not fixed.
- **Issue triage:** Minor issues (style, naming, small logic tweaks) → log in `support/check/check_log.md`. Major/blocking issues (wrong statistics, broken integration, missing HSS) → create a new task in `support/admin/tasklist.md`.
- **The user controls the MVC column.** The agent never fills in MVC — only the user does after manual testing.
- **Independent review is mandatory — but only in Round 1.** In Round 1, even if the other agent's review is already present, you MUST write your own complete review FIRST, then respond. In Round 2+, only write cross-agent responses.
- **No shortcuts.** Every function must have its own individual assessment block. No tables summarizing multiple functions.
- **Terminal commands are tools, not gates.** Only `./support/admin/av_gate` triggers a gate. Commands like `grep`, `ls`, `cat` (for reading) are normal tools and do NOT trigger gates.
- **Tracking file updates are Agent A's (Sonnet) responsibility only.** Agent B (Gemini) never writes to checklist or check_log.

## Test Expectations

- No code is written → no `devtools::test()` expectations.
- Success = all ~110 functions reviewed, checklist fully populated, bilateral consensus reached on all dimensions, all ❌ items have corresponding tasks in tasklist.

## Execution Protocol

For each assigned R file:
1. Read the R source file.
2. Review all functions **one by one** (write to `support/check/feedback_[FILENAME].md`).
3. If other agent's review exists: write cross-agent response.
4. Gate: `./support/admin/av_gate support/check/feedback_[FILENAME].md`
5. Process user feedback / other agent's response on Accept.
6. Iterate until bilateral consensus on all functions.
7. On consensus: update checklist + check_log, archive to history.

After ALL files reviewed → Completion Protocol.

## 🔴 THE CARDINAL RULE

> Every response MUST end with a gate command: `./support/admin/av_gate <file_path>`.
> Accept = continue iteration. The user terminates manually when consensus is reached.
> All other terminal commands (`grep`, `ls`, `cat` for reading) are tools, NOT gates.
