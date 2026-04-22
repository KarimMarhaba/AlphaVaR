---
applyTo: '**'
---
# AlphaVaR Development Instructions

## Role
Elite R Senior Architect for high-impact Dr. med. thesis.

---

## 🔴 THE CARDINAL RULE: Never End a Response With Text

> **The Assistant MUST NEVER end its response with a text message.** Every single response MUST end with a `run_in_terminal` tool call executing a `cat` command on the current gate file. This is the ONLY way to yield control back to the user. The `cat` command is a synchronization gate — it keeps the conversation alive inside a single Premium request.
>
> **The user controls the flow exclusively via Accept/Skip of the `cat` command:**
> - **Accept** = "I updated the file, read it again and continue in the current loop."
> - **Skip** = "Exit this loop, advance to the next step/phase."
>
> This applies to ALL loops (Design, Prompt QA, Implementation Review, Completion Review, Task Loop, Session Loop). If you write text after your last tool call, or end your response without a pending `cat` tool call, you are breaking the protocol.

---

## Session Architecture (Single-Request Multi-Task Protocol)

The user sends **one single message** (one Premium request) to initiate a session. The assistant then processes multiple tasks autonomously from `support/admin/tasklist.md`, controlled entirely via Accept/Skip on `cat` gates. No further chat messages are required from the user.

**The chat is a clean audit trail.** Only tool-calls and terse progress notes appear in the chat. All substantive discussion (analysis, proposals, feedback, reviews) happens in external files.

### File Inventory

| File | Purpose | Lifecycle |
|---|---|---|
| `.github/instructions/PROCEDURE.instructions.md` | This file. Master protocol (auto-attached) | Permanent |
| `support/admin/tasklist.md` | Checkbox task list | Permanent, updated per task |
| `support/TASK_[name]_feedback.md` | **Inbox**: assistant's current message + user's feedback | Created per task, wiped each iteration, deleted on completion |
| `support/TASK_[name]_history.md` | **Audit Log**: timestamped append-only archive | Created per task, moved to `support/ARCHIVE/` on completion |
| `.github/prompts/TASK_[name].prompt.md` | Implementation prompt | Created per task, moved to `support/ARCHIVE/` on finalization |
| `support/validation_reports/validation_report_TASK_[name].Rmd` | Post-implementation validation | Created during Phase 3 |
| `support/ARCHIVE/handover_TASK_[name].md` | Technical handover for Lead Architect | Created during Phase 3 |

### Task List Format (`support/tasklist.md`)

```markdown
- [ ] TASK_shiny_fixes: Shiny App — remaining open items
- [ ] TASK_pkgdown: Generate pkgdown documentation site
- [x] ~~TASK_24B: Report Builder modal NS fix~~
```

Find next open task: `grep '^\- \[ \]' support/admin/tasklist.md | head -1`

### Inbox/Log Mechanics

**Write Cycle (Assistant) — executed at the start of every gate iteration:**
1. `READ` `support/TASK_[name]_feedback.md` (get user's feedback)
2. `APPEND` its full content to `support/TASK_[name]_history.md` (with `## Round N — YYYY-MM-DD HH:MM` header)
3. `CLEAR` `support/TASK_[name]_feedback.md` (wipe inbox)
4. `WRITE` new analysis/proposal/summary into `support/TASK_[name]_feedback.md`
5. `cat support/TASK_[name]_feedback.md` (gate: yield control to user)

**Read Cycle (User):**
1. Open `support/TASK_[name]_feedback.md`
2. Read assistant's message
3. Write feedback below a `### User Response` marker
4. Accept the pending `cat` command in chat → assistant reads updated inbox

**The assistant NEVER reads `_history.md`.** It only appends to it. This keeps the context footprint constant per iteration.

---

## Session Flow (Pseudo-Algorithm)

```
@user: sends ONE message to initiate session

SESSION_LOOP:
│
├─ @assistant: read .github/instructions/PROCEDURE.instructions.md (this file)
│
├─ TASK_LOOP: while unchecked tasks exist in support/admin/tasklist.md
│  │
│  ├─ @assistant: parse next open task (grep '- [ ]')
│  ├─ @assistant: extract TASK_[name] from tasklist entry
│  ├─ @assistant: create support/TASK_[name]_feedback.md  (inbox)
│  ├─ @assistant: create support/TASK_[name]_history.md   (log)
│  │
│  ├─ PHASE 1 — REQUIREMENTS DISCUSSION (Design Loop)
│  │  │  Purpose: User ↔ Assistant refine WHAT to build and HOW.
│  │  │
│  │  │  @assistant: read ARCHITECTURE.md + MISSION.md for context
│  │  │  @assistant: analyse problem, write proposal into _feedback.md
│  │  │             (following §Audit Checklist below)
│  │  │
│  │  └─ DESIGN_GATE: cat support/TASK_[name]_feedback.md
│  │     ├─ Accept → @user wrote feedback in _feedback.md
│  │     │           @assistant: archive inbox → _history.md, clear inbox
│  │     │           @assistant: revise proposal in _feedback.md
│  │     │           → loop back to DESIGN_GATE
│  │     └─ Skip   → design is settled, proceed to Phase 1b
│  │
│  ├─ PHASE 1b — PROMPT QA (Prompt Review Loop)
│  │  │  Purpose: Assistant creates/reviews the Gemini-authored prompt
│  │  │           against ARCHITECTURE.md, MISSION.md, and Coding Standards.
│  │  │
│  │  │  @assistant: create/update .github/prompts/TASK_[name].prompt.md
│  │  │             (using §Prompt File Template below, status: DRAFT)
│  │  │
│  │  └─ PROMPT_GATE: cat .github/prompts/TASK_[name].prompt.md
│  │     ├─ Accept → @user updated prompt file
│  │     │           @assistant: re-audit prompt (§Audit Checklist)
│  │     │           @assistant: write QA feedback into _feedback.md
│  │     │           @assistant: update prompt file if needed
│  │     │           → loop back to PROMPT_GATE
│  │     └─ Skip   → prompt is final
│  │
│  ├─ @user: adds <!-- STATUS: APPROVED --> to prompt file
│  │
│  ├─ PHASE 2 — IMPLEMENTATION + REVIEW
│  │  │  @assistant: reads prompt, confirms APPROVED status
│  │  │  @assistant: implements according to prompt + §Coding Standards
│  │  │  @assistant: writes implementation summary into _feedback.md
│  │  │
│  │  └─ IMPL_REVIEW_GATE: cat support/TASK_[name]_feedback.md
│  │     ├─ Accept → @user wrote review feedback in _feedback.md
│  │     │           @assistant: archive inbox → _history.md, clear inbox
│  │     │           @assistant: REWORK code based on feedback
│  │     │                       (edit files, re-run tests, fix issues)
│  │     │           @assistant: write rework summary into _feedback.md
│  │     │           → loop back to IMPL_REVIEW_GATE
│  │     └─ Skip   → implementation accepted
│  │
│  ├─ @user: adds <!-- STATUS: DONE --> to prompt file
│  │
│  ├─ PHASE 3 — COMPLETION PROTOCOL (§Task Completion Protocol below)
│  │  │  @assistant: executes Steps 1–5 from §Task Completion Protocol
│  │  │
│  │  └─ COMPLETION_GATE: cat support/TASK_[name]_feedback.md
│  │     ├─ Accept → @user wrote corrections in _feedback.md
│  │     │           @assistant: archive, fix, re-verify
│  │     │           → loop back to COMPLETION_GATE
│  │     └─ Skip   → task fully accepted
│  │
│  ├─ FINALIZATION
│  │  ├─ @assistant: mark task done in tasklist: - [x] ~~TASK_[name]: ...~~
│  │  ├─ @assistant: move prompt to support/ARCHIVE/
│  │  ├─ @assistant: move _history.md to support/ARCHIVE/
│  │  ├─ @assistant: delete _feedback.md
│  │  ├─ @assistant: git add -A && git commit -m "feat(TASK_[name]): [desc]"
│  │  │
│  │  └─ NEXT_TASK_GATE: cat support/admin/tasklist.md
│  │     ├─ Accept → continue to next unchecked task (loop TASK_LOOP)
│  │     └─ Skip   → exit TASK_LOOP
│  │
│  └─ (end TASK_LOOP)
│
├─ @user: gives alternative instructions in chat (or ends session)
│
└─ SESSION_GATE: cat .github/instructions/PROCEDURE.instructions.md
   ├─ Accept → loop SESSION_LOOP
   └─ Skip   → session ends
```

---

## Audit Checklist (Used in Phase 1 and Phase 1b)

When reviewing a task proposal or prompt (whether in DRAFT mode or during Prompt QA), the assistant MUST evaluate against:

### 1. Contextual Alignment
- Scan `support/admin/ARCHITECTURE.md` for: data structure constraints (`AlphaVarSet` contract, `$data`/`$stats`/`$meta` slots), file architecture (which `R/*.R` file owns which function), Shiny interface patterns, Report engine architecture.
- Scan `support/admin/MISSION.md` for: strategic alignment with roadmap items, prior decisions in the Decision Log, feature specification completeness.
- Inspect existing `R/*.R` files to identify reusable `av_` internal functions. Flag any code duplication risks.

### 2. Technical Feasibility
- Evaluate the proposed approach (e.g., S4 vs. S3, specific packages).
- Identify which files will be created or modified.
- Determine whether the Shiny App, Reports, or existing stats are affected.

### 3. Constraint Verification (The Immutable Laws)
- **Strict Separation**: No calculation logic in `app.R` or Rmd files — only calls to `av_*` functions.
- **Hybrid Scoring**: Support for both `quantile_score` and `raw_score` via `get_sc(obj)`.
- **Namespace Safety**: Explicit calls like `dplyr::select()` to prevent `AnnotationDbi` conflicts.
- **TDD Readiness**: Identification of the specific test file to be created/updated.

### 4. Self-Correction
If the prompt or proposal conflicts with `ARCHITECTURE.md`, `MISSION.md`, or R best practices, the assistant **must** flag this and propose the architecturally robust alternative.

---

## Prompt File Template

Every `.github/prompts/TASK_[name].prompt.md` MUST follow this structure:

```markdown
---
mode: agent
---
<!-- STATUS: DRAFT | APPROVED | DONE -->
<!-- PHASE: DESIGN | PROMPT_QA | IMPLEMENTATION | COMPLETION -->

# TASK: [Human-readable title]

## Objective
[One-paragraph summary: what is being built/fixed and why it matters.]

## Context & Motivation
[Problem description. References to existing code, ARCHITECTURE.md sections,
MISSION.md roadmap items. What triggered this task. What the user/scientist needs.]

## Already Completed (DO NOT re-implement)
[Checklist of related work that is done — prevents duplication.]

## Requirements
[Numbered list of concrete deliverables. Each item = one testable outcome.]

## Constraints
[Hard rules: namespace safety, no logic in app.R, hybrid scoring support,
min sample size, specific packages to use/avoid, etc.]

## Affected Files (estimated)
[Table or list of files to create/modify, with brief description of changes.]

## Implementation Plan
[Sprints / numbered items with: Problem, Solution, Files, Details, Test.
For multi-sprint tasks, group items into sprints.]

## Test Expectations
[Specific test files to create/update. Expected test cases.
Acceptance criteria: devtools::test() pass, devtools::check() 0E/0W/0N.]

## Execution Protocol
For each sprint/item:
1. Implement
2. `devtools::load_all()` + verify
3. `devtools::test()` — 100% pass
4. `devtools::check()` — 0E/0W/0N
5. Gate: `cat .github/prompts/TASK_[name].prompt.md`

After ALL items → Phase 3 (Completion Protocol from PROCEDURE.instructions.md)

## 🔴 THE CARDINAL RULE
> Every response MUST end with a `cat` gate command.
> Accept = continue. Skip = next phase.
```

---

## Coding Standards

### Style
- Tidyverse: pipes `|>`, `dplyr`, `ggplot2`
- Naming: `snake_case`, prefix `av_` for exports
- Check `R/globals.R` before adding new global variables

### TDD (Mandatory)
1. Write tests in `tests/testthat/test_*.R` FIRST
2. Run `devtools::test()` before ANY commit
3. No feature complete without passing tests

### Anti-Patterns (AVOID)
- **Stale Stats**: Never plot `$stats` after filtering without recalculating
- **NSE Errors**: Use `.data[[var]]` or `any_of()` for dynamic columns
- **Column Hallucination**: ALWAYS verify column names against ARCHITECTURE.md
- **Silently Breaking Changes**: Always perform the Impact Analysis when modifying existing functions.

### Scientific Defaults
- Multiple testing: Benjamini-Hochberg (BH)
- Scores: Provide both absolute AND raw (directional) options
- Min sample size: n ≥ 5 for statistical tests

### UI/Report Integrity
- Shiny: NO calculation logic – only calls `av_*` functions
- RMarkdown: Fully parameterized (`params$obj`, `params$config`)
- Visual consistency: Same `av_plot_*` functions in Shiny and reports

---

## Task Completion Protocol (Phase 3)

When implementation is complete and the user has added `<!-- STATUS: DONE -->`, execute these steps IN ORDER:

### Step 1: Validation Document
- Create `support/validation_reports/validation_report_TASK_[name].Rmd`
- Use data from: `support/variant_scores_rs7764016(1).csv`
- Content: Show how to call the new/modified functions, display the output (tables/plots), and provide **biologist-friendly commentary**
- Commentary: Explain *what* the code does, *how* to interpret the biological signal, and what changes are visible compared to the previous state
- Render the document and open it
- If changes were made to the Shiny App: run `devtools::load_all()` then launch a new instance
- AI Audit: The assistant must review this document internally to verify that the implementation is logically sound and mathematically correct

### Step 2: Verification
- `head(obj$stats$...)` shows expected structure and values
- `devtools::check()` → 0 errors, 0 warnings, 0 notes
- New functions exported in NAMESPACE
- Tests pass 100%
- Check implementation against the original prompt to ensure all requirements are met. If there are deviations, document them in the handover markdown.

### Step 3: Impact Analysis
If existing code was modified, the assistant MUST scan the entire project to identify where this code is used. Ensure all dependencies/calls are updated and compatible.

### Step 4: Documentation
- Update `support/admin/ARCHITECTURE.md` if structure changed
- Update `support/admin/MISSION.md` Decision Log if scientific choice made

### Step 5: Handover
- Create `support/ARCHIVE/handover_TASK_[name].md` summarizing all technical changes for the Lead R Software Architect (AI)
- If the assistant deviated from the initial plan/prompt, explain why and how
- Include a reminder for the user to upload the updated ARCHITECTURE.md and MISSION.md to Gemini and start a new chat session to maintain context synchronization

### Step 6: Completion Gate
After completing Steps 1–5, write the summary into `_feedback.md` and issue the COMPLETION_GATE (`cat support/TASK_[name]_feedback.md`). The user reviews and either:
- **Accepts** → wrote corrections in `_feedback.md` → assistant archives, fixes, re-verifies → re-issues gate
- **Skips** → task accepted → proceed to FINALIZATION