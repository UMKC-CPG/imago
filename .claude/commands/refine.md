---
allowed-tools: Read, Glob, Grep
description: Check consistency across the document chain and flag drift.
---

# Refine: Design Chain Consistency Check

Walk the VISION → ARCHITECTURE → DESIGN → PSEUDOCODE → Code chain,
checking that each level faithfully implements the one above it and
that no level has drifted out of sync.

If `$ARGUMENTS` names a subsystem, a section number, or a path,
restrict the whole check to the part of the chain that covers it. A
full-chain pass on a mature project is expensive; a scoped pass is
the normal case.

**Step 1: Check the indexes first**

`dev/VISION.md`, `dev/ARCHITECTURE.md`, `dev/DESIGN.md`,
`dev/PSEUDOCODE.md`, and `dev/TODO.md` are indexes over the
directories of the same name, and any section file may itself be an
index over a directory named after it (`dev/README.md`, "The layout
rule"). Before anything else, verify, for each index at every depth:

- Every file in the directory has a row in the index directly above
  it, and in no other index.
- Every index row points at a file that exists.
- Section numbers in filenames match the numbers in the rows, and
  the heading inside each file carries the full number its path
  implies (`design/05-topic/02-sub.md` is headed Design 5.2).
- A directory named after a section file exists only if that file
  holds a `Sections` table, and the reverse.
- An index holds no section content: nothing below its table but
  what is true of all its children.
- Each index's "Irregularities carried" list is still true. Report
  an entry that has since been repaired, so it can be removed, but do
  not report the irregularities themselves again: they are known and
  each has a task.
- The top of `dev/` holds only the four chain documents, `TODO.md`,
  and `README.md`. Report any other file there as misplaced.

Also report any file that has passed roughly 1,500 lines and has
numbered subsections to split along. That is not drift, but it is
the point at which the layout rule says to split.

Index drift is the failure mode the split layout introduces, it is
cheap to check, and everything below depends on the indexes being
trustworthy. Report any drift before continuing.

**Step 2: Read the chain**

Read the index tables of all four chain documents. In a scoped pass,
then read in full only the section files in scope at each level: the
design and pseudocode sections named, the architecture section for
the same subsystem, and the vision goals and principles those cite.
In a full pass, read every section file. Read the source files the
in-scope pseudocode sections govern.

**Step 3: Check each boundary**

Work top-down, one boundary at a time. At each, ask: "Does the lower
level faithfully implement what the upper level claims?"

```
VISION → ARCHITECTURE
  Does the architecture serve the stated goals and principles? Are
  there architectural choices that contradict a vision principle, or
  that quietly re-admit something listed as a non-goal?

ARCHITECTURE → DESIGN
  Does the design reference the correct modules and layouts? Are
  there design sections describing structures not in the
  architecture, or architectural components with no design coverage?

DESIGN → PSEUDOCODE
  Does the pseudocode match the algorithms the design describes? Are
  there design decisions the pseudocode silently ignores or
  contradicts? Does every design section have a pseudocode section,
  and does each pseudocode section still cite a live design section?

PSEUDOCODE → Code
  Does the source implement the pseudocode? Are there source files
  under src/ that no pseudocode section claims to govern? Are there
  pseudocode steps absent from the implementation?
```

Also check upward: does the code reveal something that should be
documented at a higher level but is not?

**Step 4: Check the notation and naming conventions**

Verify that a symbol means the same thing in every design section in
scope that uses it, and that pseudocode variable
names match the names actually used in `src/`. Divergence here is
what makes a chain unreviewable by eye.

**Step 5: Check TODO.md alignment**

Read the lists under `dev/todo/` that cover the scope (all of them
except the archive, in a full pass). Verify that every unchecked item
carries its tag and number and cites a chain section, that no
completed work is still listed as pending, that no pending work is
missing, and — importantly — that no entry has grown into a
de facto specification that belongs in `pseudocode/`.

**Step 6: Report findings**

Present each inconsistency as a numbered item:

```
1. [BOUNDARY] DESIGN → PSEUDOCODE
   [FILE] dev/pseudocode/03-scattering.md, §3.2
   [ISSUE] design/03-scattering.md §3.6 specifies the susceptibility
   as S = sigma * (1 - cos(theta)), but the pseudocode omits sigma.
   [SUGGESTION] Add the full formula to pseudocode §3.2.
```

State explicitly where a boundary is clean: "VISION → ARCHITECTURE:
consistent."

**Step 7: Propose resolution**

For each finding, ask the programmer whether to fix the lower level
(bring it into line with the level above), fix the upper level
(update the doc to reflect what is actually built), or defer (add a
TODO item at the appropriate level).

Note the one asymmetry: fixing *upward* is legitimate only where the
code has first been verified to implement DESIGN faithfully.
Everywhere else, a disagreement between pseudocode and code means the
code is wrong. Do not offer the upward fix as if it were symmetric.

Do NOT make changes without the programmer's decision on direction.
