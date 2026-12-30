# Task List — Index

> **Document hierarchy:** Tasks are organized by the level of
> the design chain they affect. Each item cites the relevant
> document section. This is a work queue, not a level of the chain.

---

**This file is an index, not the task list.** Each level of the
chain, and each campaign, has its own file under `dev/todo/`. The
layout rule that governs this file and its directory is stated once,
in `README.md`.

To see what is open without reading the lists whole, search them for
unticked boxes: `grep -n '^ *- \[ \]' dev/todo/*.md`.

## Lists by chain level

| File | Tags | Holds tasks that change |
| --- | --- | --- |
| [`vision.md`](todo/vision.md) | V | Goals and principles |
| [`architecture.md`](todo/architecture.md) | A | Layout, modules, build |
| [`design.md`](todo/design.md) | D | Algorithms and data structures |
| [`pseudocode.md`](todo/pseudocode.md) | P | Algorithm specifications |
| [`code.md`](todo/code.md) | C | The implementation, by phase A to L |

## Lists by campaign

A campaign cuts across the levels: it is one bounded body of work
followed from VISION down to code, or one hunt through the whole
code base.

| File | Tags | Campaign |
| --- | --- | --- |
| [`optical-properties.md`][optical] | O | Imported OLCAO optical code |
| [`performance-parallelization.md`][perf] | PF, PA | Speed and MPI |
| [`berry-phase-polarization.md`][berry] | M | Electric polarization |
| [`relativistic-corrections.md`][rel] | R | Relativistic corrections |
| [`atomic-basis.md`][basis] | AB | A stable basis for every element |
| [`forces-and-stress.md`][forces] | F | Forces and stress |
| [`charged-cells.md`][charged] | Q | Cells with net charge |
| [`tooling.md`](todo/tooling.md) | T | The lint helpers |
| [`chain-layout.md`](todo/chain-layout.md) | CL | Repairs after the split |

[optical]: todo/optical-properties.md
[perf]: todo/performance-parallelization.md
[berry]: todo/berry-phase-polarization.md
[rel]: todo/relativistic-corrections.md
[basis]: todo/atomic-basis.md
[forces]: todo/forces-and-stress.md
[charged]: todo/charged-cells.md

## Archive

[`archive.md`](todo/archive.md) is where resolved items go.

<!-- Add a row here in the SAME edit that creates the file. -->

## Irregularities carried from the single-file document

- **Resolved items are still in place.** Most ticked entries sit
  beside the open ones in their original lists rather than in the
  archive, so the lists are long and mostly history.
- **Each list opens with its original heading** and carries no
  `Parent:` line pointing back at this index.

## How to write an entry

Give each entry its tag and number (`C151.`, `PA7.`), a one-line
statement of what must be true when it is done, and the chain section
it touches. Tags and numbers are cited from the chain documents, from
commit messages, and from source comments, so a number is never
reused.

**Keep entries short on purpose.** When a task's plan grows detailed
enough to implement from — naming the functions, the files, and the
call sequence — that specificity belongs in a `pseudocode/` section,
not here. A detailed TODO entry looks like a specification and is
not one: `/refine` never checks it against DESIGN, and once its box
is ticked nobody reads it again. Move the detail up and leave the
entry pointing at the section. See "Chain Discipline" in
`../CLAUDE.md`.

**A list that outgrows one file splits by topic.** `code.md` becomes
an index over `code/`, with one file per phase.
