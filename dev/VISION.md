# Vision — Index

> **Document hierarchy:** **VISION** -> ARCHITECTURE -> DESIGN
> -> PSEUDOCODE -> Code. This is the top of the chain; it cites
> nothing above it, and every level below must be consistent with it.

---

**This file is an index, not the vision.** Each section lives in its
own file under `dev/vision/`. The layout rule that governs this file
and its directory is stated once, in `README.md`.

The vision is short enough to read whole, and a reader starting work
should do exactly that: read every file in the table.

## Sections

| Section | Holds |
| --- | --- |
| [Purpose](vision/purpose.md) | What Imago is and the current focus |
| [Goals](vision/goals.md) | Goals 1 to 10 |
| [Design Principles](vision/design-principles.md) | Principles 1 to 18 |

<!-- Add a row here in the SAME edit that creates the file. -->

## Irregularities carried from the single-file document

- **The three sections carry no section numbers.** Their files are
  named and not numbered. Nothing cites a VISION section by number;
  the citations are to goals and principles.
- **Each section file opens with its original heading** and carries
  no `Parent:` line pointing back at this index.

## Conventions

**Goals and principles are cited by number.** Lower levels write
"VISION Goal 4" or "VISION Principle 12" when a choice is motivated
by one. Renumbering a goal or a principle breaks every such citation
silently, so append rather than renumber, and mark a withdrawn item
as withdrawn in place rather than deleting it.

**A change here is the most expensive change in the chain.** Every
level below was written to be consistent with this one. When a
section changes, name in the same edit which ARCHITECTURE and DESIGN
sections now need checking.

**A section that grows large becomes a directory.** When `goals.md`
passes roughly 1,500 lines, it becomes an index over `goals/`, with
one file per goal.
