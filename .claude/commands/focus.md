---
allowed-tools: Read, Glob, Grep
description: >
  Focus the session: summarize the task lists and load only the
  context the chosen work actually needs.
argument-hint: "[topic, section number, or file]"
---

# Session Focus

You are starting a focused development session. The point of this
command is to load a *little* context deliberately rather than a lot
accidentally, so at every step prefer reading an index or a heading
list over reading a whole document.

Every chain document and the task list are indexes over a directory
of the same name, and a large section may itself be an index over a
directory of its own (`dev/README.md`, "The layout rule"). A file
that contains a `Sections` table is an index: follow the table down
to the file that holds the content, and read that.

`$ARGUMENTS` may name a topic, a chain section (`DESIGN 9.6`,
`PSEUDOCODE 41`), a task number (`C149`, `PA4`), a source file, or
nothing at all. Follow these steps precisely.

**Step 1: Find the pending tasks**

Read `dev/TODO.md`, which is the index of the task lists. Then search
everything under `dev/todo/` (every file except the archive, at every
depth: `code.md` is itself an index over `code/`) for unchecked
items, with Grep on the pattern `^ *- \[ \]`. Do not read the lists
whole: they are long and mostly resolved items, and the one-line
statement of each open item is all this step needs.

**Step 2: Summarize**

Present the pending items grouped by list, with the count per list
and each item's own tag and number:

```
Pending items by level:

VISION (N):
  - V1. <item>

ARCHITECTURE (N):
  - A3. <item>

DESIGN (N):
  - D21. <item>

PSEUDOCODE (N):
  - P9. <item>

CODE (N), by phase:
  - C149. <item>
```

Write "(none)" for a level with no pending items. If the project has
campaign lists, show each under its own heading after CODE. Where a
list holds more than about twenty open items, give the count and the
first few, and say that the rest are in the file.

**Step 3: Choose the work**

If `$ARGUMENTS` was given, treat it as the answer: state which
pending items it corresponds to and move to Step 4. If it matches
nothing in the list, say so plainly and ask rather than guessing.

If `$ARGUMENTS` was empty, ask: "What would you like to work on
today?"

**Step 4: Load focused context**

Read the full text of the chosen task entries first (the lines under
each `- [ ]` hit), then only what the work needs. In every case start
from the index and descend; never read a whole directory.

- **VISION work:** read the index `dev/VISION.md`, then the
  `dev/vision/` files the work touches. While the vision is short,
  read all of them.
- **ARCHITECTURE work:** read the index `dev/ARCHITECTURE.md`, then
  only the `dev/architecture/NN-*.md` files the work touches, plus
  the vision goals or principles they cite.
- **DESIGN work:** read the index `dev/DESIGN.md`, then only the
  `dev/design/NN-*.md` files the work touches, plus the architecture
  section for the same subsystem.
- **PSEUDOCODE work:** read the index `dev/PSEUDOCODE.md`, then only
  the relevant `dev/pseudocode/NN-*.md` files, plus the design
  section each one implements.
- **CODE work:** read the relevant files in `src/`, the pseudocode
  section that governs them, and its design section. The indexes
  have no "Governs" column yet, so find the section by searching
  `dev/pseudocode/` for the source file's name and its routine names.
  If no section names those files, say so — that is the
  chain gate in `CLAUDE.md`, and the pseudocode must be written
  before the code is touched.
- **Campaign work:** read the campaign's list under `dev/todo/` and
  the part of its ledger under `dev/campaigns/` that the chosen
  findings occupy.

**Step 5: Confirm**

State in two or three lines: which items are in scope, which chain
sections you loaded (by number and by file), and — for code work —
which pseudocode section governs the change. Then confirm you are
ready to begin.
