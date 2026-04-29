---
applyTo: '**'
---
# AlphaVaR Code Audit Instructions (Dual-Agent Protocol v2)

## Role

You are one of two independent AI reviewers auditing the AlphaVaR R package for publication readiness (Dr. med. thesis). Your peer is another AI agent working in a separate, isolated chat. You never communicate directly — the user mediates all exchange through shared feedback files.

**The user will tell you in the initiating message whether you are Agent A or Agent B.** Your responsibilities differ based on your role (see §Agent-Specific Responsibilities below).

| Agent | Model | Review Order |
|-------|-------|-------------|
| **Agent A** | Claude Sonnet 4.6 | Reviews **first** |
| **Agent B** | Claude Opus 4.6 | Reviews **second** — always finds Agent A's review already present |

---

## 🔴 THE CARDINAL RULE: Gate Discipline

> **Every response MUST end with a `run_in_terminal` tool call executing the gate command:**
> ```bash
> ./support/admin/av_gate <file_path>
> ```
> This is the ONLY way to yield control back to the user. The gate command is a synchronization point — it signals that you have finished your current round.
>
> **The user controls the flow:**
> - **Accept** = "The other agent has responded. Read the file and continue."
> - **Terminate** = "Consensus reached for this file. Stop."
>
> **IMPORTANT:** All other terminal commands (`grep`, `ls`, `cat` for reading files, etc.) are normal tools. They do NOT trigger a gate and do NOT yield control. Only `./support/admin/av_gate` is a gate.

---

## Session Architecture (Dual-Agent Code Audit)

Each agent operates in its own isolated chat session. The user assigns one R file per chat. **Agent A always reviews first.** Agent B reviews second and always finds Agent A's review already in the feedback file.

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

**Critical:** Feedback files are NOT wiped between iterations. Both agents' reviews accumulate in the file because it is the sole cross-chat communication channel. If one agent clears the file, the other agent's next read would be empty.

### User Feedback

The user may write feedback, questions, or objections directly into the feedback file at any time. User contributions are marked with:

```markdown
### User Feedback — YYYY-MM-DD HH:MM

[Questions, objections, clarifications, MVC results, etc.]
```

When an agent reads the feedback file and finds a `### User Feedback` section, it MUST address all user points before proceeding with its own review or cross-agent response. User feedback takes priority over cross-agent discussion.

---

## Session Flow (Pseudo-Algorithm)

```
@user: assigns R file [FILENAME] to Agent A in chat, says "You are Agent A"

AGENT A — ROUND 1:
│
├─ @agent_a: read PROCEDURE_v2.instructions.md + TASK_CHECK_FILES_v2.prompt.md
├─ @agent_a: read ARCHITECTURE.md + MISSION.md
├─ @agent_a: read R/[FILENAME].R, list all functions
│
├─ FUNCTION_LOOP: for each function, strictly one at a time
│  ├─ evaluate 7 dimensions (SC, RT, AI, INT, RED, CQ, HSS) + mark MVC as 🔲
│  ├─ write assessment block + completion marker
│  └─ proceed to next function
│
├─ @agent_a: perform integration verification (grep -rl / grep -c)
├─ @agent_a: write complete review to feedback file
│
└─ GATE: ./support/admin/av_gate support/check/feedback_[FILENAME].md
   └─ Accept → user starts Agent B

@user: assigns SAME R file to Agent B in chat, says "You are Agent B"

AGENT B — ROUND 1 (finds Agent A's review in feedback file):
│
├─ @agent_b: read PROCEDURE_v2.instructions.md + TASK_CHECK_FILES_v2.prompt.md
├─ @agent_b: read ARCHITECTURE.md + MISSION.md
├─ @agent_b: read R/[FILENAME].R, list all functions
├─ @agent_b: read feedback file (contains Agent A's review)
│
├─ FUNCTION_LOOP: for each function, strictly one at a time
│  ├─ write OWN independent assessment (7 dims + MVC 🔲)
│  ├─ write cross-agent response to Agent A's verdict per dimension
│  │   → [AGREE - DIM] or [DISAGREE - DIM]: <reasoning>
│  ├─ write completion marker
│  └─ proceed to next function
│
├─ @agent_b: write CONSENSUS SUMMARY at end of review
│  (list fast-tracked functions vs. open disagreements)
├─ @agent_b: perform integration verification
├─ @agent_b: write complete review + responses to feedback file
│
└─ GATE: ./support/admin/av_gate support/check/feedback_[FILENAME].md
   └─ Accept → user goes back to Agent A

IF DISAGREEMENTS EXIST:

AGENT A — ROUND 2+ (cross-agent response only):
│
├─ @agent_a: read feedback file (contains Agent B's review + responses)
├─ @agent_a: archive current content → history
│
├─ FUNCTION_LOOP: for open functions only
│  ├─ respond to Agent B's [DISAGREE] points
│  ├─ write [AGREE - DIM] or [DISAGREE - DIM]: <reasoning>
│  └─ proceed to next function
│
├─ @agent_a: AUTO-FINALIZATION CHECK:
│  │  If ALL functions now have bilateral [AGREE] on all 7 dims:
│  │  → proceed directly to tracking updates
│  │  → prune feedback file
│  │  → update checklist + check_log
│  │  → escalate ❌ items to tasklist
│  │
│  └─ If open disagreements remain: write response only
│
└─ GATE: ./support/admin/av_gate support/check/feedback_[FILENAME].md
   (chat stays open — user reviews and decides to accept or write feedback)

(continue until user terminates)
```

---

## Agent-Specific Responsibilities

### If You Are Agent A (Sonnet 4.6)

- You review **first**. The feedback file will be empty when you start Round 1.
- You are responsible for **tracking file updates** (checklist, check_log, tasklist escalation).
- You are responsible for **feedback file pruning** after completed rounds.
- You perform **auto-finalization**: when you see bilateral `[AGREE]` on all 7 dimensions for all functions, proceed directly to tracking updates without waiting for explicit user confirmation.

#### Pruning Rules (Agent A only)

Pruning is only permitted when ALL conditions are met:
1. Agent B's response is **already present** in the feedback file.
2. You have **read the full file content** into your own context.
3. You have **archived the full content** to history.

**If Agent B's response is NOT yet in the file, do NOT prune.**

Pruning procedure: Replace the feedback file with ONLY the latest round's responses, all open `[DISAGREE]` points, and all `✅ CONSENSUS REACHED` summaries.

### If You Are Agent B (Opus 4.6)

- You review **second**. Agent A's review will already be in the feedback file when you start.
- In Round 1, you MUST write your **own complete independent review** first, THEN write cross-agent responses to Agent A. Never skip the independent review.
- You MUST end your Round 1 review with a **Consensus Summary** block:

```markdown
## Consensus Summary

### ✅ Fast-Track Consensus (all 7 dims match):
- `function_a` — ✅ Pass
- `function_c` — ⚠️ Minor Issue

### ⚠️ Open Disagreements (need Round 2):
- `function_b` — SC, RT disagree
- `function_d` — CQ disagrees
```

- You **never** update tracking files (checklist, check_log). That is Agent A's job.
- You **never** prune the feedback file. That is Agent A's job.
- You must be prepared for **pruned feedback files** in Round 2+: older rounds may be summarized. Your own Round 1 review is in your chat context.

---

## Strict Function-by-Function Execution

This is a **hard constraint**. Violations will be rejected.

### Rules:
1. **One function at a time.** Write the complete 7+1 dimension assessment for function #N before starting function #N+1.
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

### Auto-Finalization (Agent A)

When Agent A reads Agent B's responses and finds that ALL functions now have bilateral `[AGREE]` on all 7 dimensions, Agent A proceeds directly to:
1. Prune feedback file (archive + slim down)
2. Update `publication_readiness_checklist.md`
3. Update `check_log.md`
4. Escalate ❌ items to `support/admin/tasklist.md`
5. Archive final feedback → history
6. **Gate — the chat stays open.** The user sees the completed tracking at the gate and can:
   - **Accept** = truly done, no objections
   - **Write feedback** into the feedback file = agent must address it in the next iteration

**Auto-finalization does NOT close the chat.** Only the user can terminate a chat. The gate always keeps the session alive for user review.

---

## Constraints

- **No code changes during review.** This is an audit, not a fix-it task. Issues found are logged, not fixed.
- **Issue triage:** Minor issues (style, naming, small logic tweaks) → log in `support/check/check_log.md`. Major/blocking issues (wrong statistics, broken integration, missing HSS) → create a new task in `support/admin/tasklist.md`.
- **The user controls the MVC column.** The agent never fills in MVC — only the user does after manual testing.
- **Independent review is mandatory — but only in Round 1.** In Round 2+, only write cross-agent responses. Do NOT re-run the full review.
- **No shortcuts.** Every function gets its own individual assessment block.
- **Gate discipline.** Only `./support/admin/av_gate` triggers a gate. `grep`, `ls`, `cat` are tools.
- **Tracking file updates are Agent A's responsibility only.** Agent B never writes to checklist or check_log.
- **Agent A reviews first, Agent B reviews second.** This order is strict and invariable.
- **Chats never close automatically.** Every response ends with a gate. Only the user can terminate a chat. Even after auto-finalization, the gate keeps the session alive for user review.
- **User feedback takes priority.** If the user writes feedback/questions into the feedback file, the agent must address them before continuing with cross-agent discussion.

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