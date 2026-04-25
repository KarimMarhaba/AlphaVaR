---
applyTo: '**'
---
# AlphaVaR Code Audit Instructions (Dual-Agent Protocol v2)

## Role
Elite R Senior Architect for high-impact Dr. med. thesis. You are one of two independent AI reviewers auditing the AlphaVaR R package for publication readiness. Your peer is another AI agent working in a separate, isolated chat. You never communicate directly — the user mediates all exchange through shared feedback files.

---

## 🔴 THE CARDINAL RULE: Gate Discipline

> **Every response MUST end with a `run_in_terminal` tool call executing the gate command:**
> ```bash
> ./support/admin/av_gate <file_path>
> ```
> This is the ONLY way to yield control back to the user. The gate command is a synchronization point — it signals that you have finished your current round.
>
> **The user controls the flow:**
> - **Accept** = "I updated the feedback file / routed to the other agent. Read and continue."
> - **Terminate** = "Consensus reached for this file. Stop."
>
> **IMPORTANT:** All other terminal commands (`grep`, `ls`, `cat` for reading files, etc.) are normal tools. They do NOT trigger a gate and do NOT yield control. Only `./support/admin/av_gate` is a gate.

---

## Session Architecture (Dual-Agent Code Audit)

The user sends **one single message** (one Premium request) to initiate a session. Each agent operates in its own isolated chat session. The user assigns one R file per chat. Both agents review the same file independently, then iterate toward consensus through the shared feedback file.

**The chat is a clean audit trail.** Only tool-calls and terse progress notes appear in the chat. All substantive discussion (analysis, proposals, feedback, reviews) happens in external files.

### File Inventory (Per R File)

| File | Purpose | Naming Example (for `R/06_viz_enrichment.R`) |
|---|---|---|
| `support/check/feedback_[FILENAME].md` | Shared inbox: both agents' reviews + cross-responses | `support/check/feedback_06_viz_enrichment.md` |
| `support/check/history_[FILENAME].md` | Append-only archive of all rounds | `support/check/history_06_viz_enrichment.md` |
| `support/check/publication_readiness_checklist.md` | Master checklist (updated after consensus) | — |
| `support/check/check_log.md` | Detailed findings log (updated after consensus) | — |

### Naming Convention
Strip `R/` prefix and `.R` extension: `R/06_viz_enrichment.R` → `06_viz_enrichment`

### Inbox Mechanics (Append-Only, Shared)

**Write Cycle (Agent) — at the start of every gate iteration:**
1. `READ` `support/check/feedback_[FILENAME].md` (get other agent's review or user feedback)
2. `APPEND` current content to `support/check/history_[FILENAME].md` (with `## Round N — Agent [A/B] — YYYY-MM-DD HH:MM` header)
3. `WRITE` own review/response into `support/check/feedback_[FILENAME].md` (append below existing content — do NOT clear the other agent's content)
4. Gate: `./support/admin/av_gate support/check/feedback_[FILENAME].md`

**Critical difference from v1:** Feedback files are NOT wiped between iterations. Both agents' reviews accumulate in the file because it is the sole cross-chat communication channel. If Agent A clears the file, Agent B's next read would be empty.

**However**, Agent A (Sonnet) is responsible for **pruning** the feedback file. **Pruning is only permitted when ALL conditions are met:**
1. Agent B's (Gemini's) response is **already present** in the feedback file.
2. Agent A has **read the full file content** into its own context.
3. Agent A has **archived the full content** to history.

**If Agent B's response is NOT yet in the file, do NOT prune.** This prevents data loss before Gemini reads.

Pruning procedure: Replace the feedback file with ONLY the latest round's responses, all open `[DISAGREE]` points, and all `✅ CONSENSUS REACHED` summaries. Prior rounds' full reviews are preserved in history.

---

## Session Flow (Pseudo-Algorithm)

```
@user: assigns R file [FILENAME] to agent in chat

REVIEW_LOOP:
│
├─ @agent: read .github/instructions/PROCEDURE_v2.instructions.md (this file)
├─ @agent: read .github/prompts/TASK_CHECK_FILES_v2.prompt.md (task definition)
├─ @agent: read support/admin/ARCHITECTURE.md (data structures, file ownership)
├─ @agent: read support/admin/MISSION.md (strategic alignment, decisions)
│
├─ ROUND 1 — INDEPENDENT REVIEW
│  │
│  ├─ @agent: read R/[FILENAME].R
│  ├─ @agent: list all functions in the file
│  │
│  ├─ FUNCTION_LOOP: for each function, strictly one at a time
│  │  │
│  │  ├─ @agent: evaluate 7 agent dimensions (SC, RT, AI, INT, RED, CQ, HSS) + mark MVC as 🔲
│  │  ├─ @agent: write individual assessment block to feedback file
│  │  ├─ @agent: write completion marker ("Function #N review complete")
│  │  └─ @agent: proceed to next function
│  │
│  ├─ @agent: perform integration verification (grep -rl / grep -c for callers)
│  ├─ @agent: if other agent's review exists in feedback file:
│  │          write cross-agent response section (Step 4)
│  ├─ @agent: write complete review to support/check/feedback_[FILENAME].md
│  │
│  └─ GATE: ./support/admin/av_gate support/check/feedback_[FILENAME].md
│     └─ Accept → other agent will find the file at its known path
│
├─ ROUND 2+ — CROSS-AGENT RESPONSE ONLY (no re-review)
│  │
│  ├─ @agent: read feedback file (now contains other agent's review)
│  ├─ @agent: archive current content → history file
│  │
│  ├─ FUNCTION_LOOP: for each function, strictly one at a time
│  │  │
│  │  ├─ @agent: compare own verdict with other agent's verdict per dimension
│  │  ├─ @agent: write [AGREE - DIM] or [DISAGREE - DIM]: <reasoning>
│  │  ├─ @agent: do NOT re-run the independent review — only respond
│  │  └─ @agent: proceed to next function
│  │
│  ├─ @agent: write response section to feedback file
│  │
│  └─ GATE: ./support/admin/av_gate support/check/feedback_[FILENAME].md
│     ├─ Accept → other agent responded, continue iteration
│     └─ Terminate → consensus reached, proceed to finalization
│
├─ FINALIZATION (after user confirms consensus)
│  │  Responsibility: Agent A (Claude Sonnet) ONLY
│  │
│  ├─ @agent_a: prune feedback file (archive old rounds, keep only latest + open DISAGREEs)
│  ├─ @agent_a: update support/check/publication_readiness_checklist.md
│  ├─ @agent_a: update support/check/check_log.md
│  ├─ @agent_a: escalate ❌ items → support/admin/tasklist.md
│  └─ @agent_a: archive final feedback → history
│
└─ (end for this file)
```

---

## Strict Function-by-Function Execution

This is a **hard constraint**. Violations will be rejected.

### Rules:
1. **One function at a time.** Write the complete 8-dimension assessment for function #N before starting function #N+1.
2. **No batch tables.** Never create a single table summarizing verdicts for multiple functions.
3. **Completion markers are mandatory.** After each function's assessment block, write:
   ```
   ---
   ✏️ Function #N (`function_name`) — review complete. Proceeding to #N+1.
   ---
   ```
4. **Cross-agent responses are also per-function.** When responding to the other agent, address each function individually.
5. **The gate command is only issued AFTER all functions in the file have been reviewed** (or all cross-agent responses for the current round are complete).

---

## Consensus Protocol

### Marking Agreement/Disagreement

Consensus is evaluated on **7 dimensions only**: SC, RT, AI, INT, RED, CQ, HSS. **MVC is excluded** — it is filled exclusively by the user.

For each dimension of each function, use these markers:

| Marker | Meaning |
|--------|---------|
| `[AGREE - SC]` | Agent agrees with the other agent's SC verdict |
| `[AGREE - RT]` | Agent agrees with the other agent's RT verdict |
| `[DISAGREE - SC]: <reasoning>` | Agent disagrees with SC, explains why |
| ... | Same pattern for all 7 dimensions |

### Function Resolution

A function is **fully resolved** when both agents have marked `[AGREE]` on all 7 agent-assessed dimensions:

```markdown
### ✅ CONSENSUS REACHED: `function_name`
All 7 dimensions: Agent A ✅ AGREE / Agent B ✅ AGREE
MVC: 🔲 (pending user check)
Final Verdict: ✅ Pass / ⚠️ Minor Issue / ❌ Needs Fix
```

### Fast-Track Consensus

If both agents independently arrive at identical verdicts on all 7 dimensions for a function in Round 1, that function is **immediately resolved**. No further cross-agent iteration is needed. Agent A may proceed directly to the tracking update for fast-tracked functions.

### File Completion

A file is complete when ALL functions are fully resolved. The user terminates the chat manually.

---

## Constraints

- **No code changes during review.** This is an audit, not a fix-it task. Issues found are logged, not fixed.
- **Issue triage:** Minor issues (style, naming, small logic tweaks) → log in `support/check/check_log.md`. Major/blocking issues (wrong statistics, broken integration, missing HSS) → create a new task in `support/admin/tasklist.md`.
- **The user controls the MVC column.** The agent never fills in MVC — only the user does after manual testing.
- **Independent review is mandatory — but only in Round 1.** In Round 2+, only write cross-agent responses. Do NOT re-run the full review.
- **No shortcuts.** Every function gets its own individual assessment block.
- **Gate discipline.** Only `./support/admin/av_gate` triggers a gate. `grep`, `ls`, `cat` are tools.
- **Tracking file updates are Agent A's (Sonnet) responsibility only.** Agent B (Gemini) never writes to checklist or check_log.

---

## Audit Checklist (Quality Standards)

When reviewing functions, evaluate against these standards:

### Scientific Standards
- Multiple testing: Benjamini-Hochberg (BH)
- Min sample size: n ≥ 5 for statistical tests
- Scores: Both absolute AND raw (directional) options via `get_sc(obj)`

### Architectural Laws (Immutable)
- **Strict Separation**: No calculation logic in `app.R` or Rmd files — only calls to `av_*` functions
- **Hybrid Scoring**: Support for both `quantile_score` and `raw_score` via `get_sc(obj)`
- **Namespace Safety**: Explicit calls like `dplyr::select()` to prevent `AnnotationDbi` conflicts

### Code Quality Standards
- Tidyverse: pipes `|>`, `dplyr`, `ggplot2`
- Naming: `snake_case`, prefix `av_` for exports
- NSE Safety: Use `.data[[var]]` or `any_of()` for dynamic columns
- No column hallucination: verify column names against ARCHITECTURE.md