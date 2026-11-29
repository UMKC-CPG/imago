## CHAIN LAYOUT (repairs after the split of dev/)

> The chain documents were split into directories as pure moves:
> every section kept its text and its number, and each flaw found on
> the way was written down here instead of being repaired in passing.
> `dev/README.md` states the layout rule. The cut lists are in
> `dev/notes/layout-migration/`. Each index lists the irregularities
> it carries; when a task here repairs one, remove it from that list
> in the same edit.

- [x] CL1. Repair the ten comment lines under `src/` that still name
  the old ledger paths (`dev/DEBUG.md`, `DEBUG.md`,
  `dev/SECURITY_TODO.md`): `src/imago/field.F90`, `integrals.F90`,
  `potentialUpdate.F90` (2), `secularEqn.F90` (3), and
  `src/scripts/expand_manifest.py`, `graspElems.py`, `makegroups.py`.
  Comment text only; the ledgers are now `dev/campaigns/debug.md`
  and `dev/campaigns/security.md`. Done 2026-11-29 on the
  programmer's ruling that a comment-only path repair is outside the
  pseudocode gate.

- [ ] CL2. Give the two sections numbered PSEUDOCODE 3a distinct
  numbers. First find every citation of "PSEUDOCODE 3a" in `src/`
  and `dev/` and decide which of the two each one means; only then
  renumber one of them and update its citations in the same change.

- [ ] CL3. Add a "Governs" column to the PSEUDOCODE index and its
  three sub-indexes (11, 13, 15), naming the source files each
  section specifies. Fill it from the sections' own text and from the
  citations in `src/`; write `unknown` rather than guess. This is
  what lets the gate be answered from a source file upward.

- [ ] CL4. Add a `Parent:` line under the heading of every section
  file, pointing at the index directly above it, in the form the
  project template's stub files show.

- [ ] CL5. Decide whether resolved tasks move to `todo/archive.md`.
  The lists are mostly ticked entries (about 220 resolved against 80
  open), which is why `/focus` greps for open items. Moving them
  reorders text that other entries cite by tag, so settle the rule
  first: move all, move by age, or leave in place.

- [ ] CL6. Sort `todo/code/phase-l-resource-cost-dataspace.md`. It
  is 1,655 lines with no sub-headings, and most of its entries from
  C128 onward concern the run-reuse cache, the guidance dataspace,
  LAT, and PDOS rather than the resource and cost dataspace. Re-file
  them under the phase each belongs to; the tags do not change.

- [ ] CL7. `todo/code/phase-i-initial-potential-db.md` is an index
  that also holds the 130 lines of tasks filed directly under the
  Phase I heading. Move those into a file of their own in
  `phase-i-initial-potential-db/` so the index holds no tasks.

- [ ] CL8. PSEUDOCODE 11.4 (build pipeline, 1,793 lines) has no
  numbered subsections to split along. Give it numbered parts
  (11.4.1 onward) where its content already falls into steps, then
  split it by the layout rule.

- [ ] CL9. The three campaign ledgers are each past 1,500 lines
  (`campaigns/debug.md` is 3,163). Split each by the layout rule
  along its own top-level headings: methodology, phases, findings.

- [ ] CL10. Decide where DESIGN's `references.md` belongs. It stood
  between sections 7 and 8 and cites sources for sections 1 to 3.
  Either keep one reference list for all of DESIGN and say so in the
  index, or move each citation into the section that uses it.

- [ ] CL11. Carry what this migration taught back to the project
  template (`MIGRATING.md`): index rows need reference-style links to
  stay within 80 characters once titles are real; a heading lost in
  an earlier edit must be restored, as its own commit, before the
  cut; and a sub-index's head may hold content that needs a file of
  its own (CL7).
