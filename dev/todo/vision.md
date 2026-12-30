## VISION

- [ ] V1. Confirm design principles against additional test
  cases beyond KNbO3 (VISION Principles.1)
- [x] V2. Add Goal 5 (historical-guidance dataspace),
  Principle 11 (experience as a curated artifact, not tribal
  knowledge), and Principle 12 (the flight layer stays
  dumb; flight description lives in Python) to VISION.
  Done 2026-05-28 as part of the original DESIGN 7 / ARCH 10
  chain landing (categorical signature shape); revised
  2026-05-29 (Path B) when Goal 5 was rewritten to frame
  the artifact as a regression-trained dataspace rather than
  a categorical lookup -- a small k-NN predictor learns
  composition -> electronic-character -> k-density from a
  curated set of converged calculations, and verifies its
  prediction with a small grid whose width tracks the
  predictor's uncertainty.  Principle 11 generalises this
  curation discipline back to the initial-potential DB
  (Goal 3) so both Goals share one philosophy.  Principle 12
  promotes the no-DSL strategic decision out of memory and
  governs DESIGN 6.2 and 7.
- [x] V3. Add Goal 6 (resource & cost guidance dataspace) to
  VISION.  Done 2026-05-29.  A hardware-aware sibling of Goal
  5: records per-run cost (peak memory, disk, walltime) vs
  problem size, parallel configuration, and build/toolchain so
  the flight layer provisions SLURM requests instead of
  guessing.  Kept separate from Goal 5 because cost is
  hardware-specific where convergence guidance is portable
  (ARCHITECTURE 11, DESIGN 8).
- [x] V4. Add Principle 15 (attribution is a non-negotiable,
  not a formality) to VISION.  Done 2026-07-27 alongside the
  licensing chain landing (A10): the architecture had grown a
  convention governing every shipped source file while the top
  of the chain recorded no principle motivating it.  States the
  two obligations that follow -- cite the work Imago derives
  from, and build so that Imago's own credit survives
  redistribution -- and fixes the copyright-versus-authorship
  distinction the file header convention rests on
  (VISION Principles.15).
- [x] V5. Add Goal 10 (forces on the atoms and stress on the
  cell as exact derivatives of the reported energy) to VISION.
  ACCEPTED by the programmer 2026-12-29, with both
  recommendations below accepted (direct second derivatives to
  be explored later: F20 of `forces-and-stress.md`) and four
  changes made the same day: the free energy for states partly
  filled by smearing; a paragraph on the numerical mesh as the
  limit of "exact"; the second-derivative sentence; and the
  paragraph on what exists, rewritten with what was found.
  History of the entry follows.
  Drafted 2026-12-25; awaits the programmer's review. Two
  points in the draft are recommendations not yet ruled on:
  that a force from the unfitted density may appear only as a
  labelled comparison, and that second derivatives are reached
  by differences of forces and stresses. Sections that need
  checking once the goal is accepted: a new ARCHITECTURE
  section for forces and stress (none exists); ARCHITECTURE
  15.2 and DESIGN 16.9, which say the scalar-relativistic
  layer leaves the forces untouched; DESIGN 9.6 and PSEUDOCODE
  29 and 36, which keep a force-computing iteration on the
  serial path; candidate D in `dev/campaigns/debug.md`
  (`-force` runs and computes nothing). Each of those sections
  now has its own task in `forces-and-stress.md` (F3, F9, F10,
  F12), and the work below the goal is tracked there. Ruled
  2026-12-29 after a `/refine` of the force work: the goal
  points to Goal 4 for molecular dynamics, which stays with ASE
  for now, relaxation being the nearer need; and its paragraph
  on cost was reworded to claim only what is known. Both edits
  are in the draft. A sentence on the electron-count correction
  waits for F1.
- [x] V6. Add Goal 11 (a cell with net charge as a calculation
  in its own right, whose energy and levels are a stated,
  consistent pair) to VISION. ACCEPTED by the programmer
  2026-12-30 as drafted. Drafted the same day at the
  programmer's direction, so that work on charged cells is
  done inside the chain from the start. Points in the draft
  that were recommendations: that the charge is stated
  by name where the input is made; that the cell is completed
  by a uniform background and the older practice of
  fractional nuclear charges is not adopted; that combining
  several runs into the energy of a defect belongs to the
  Python layers; and that the quantities deep level transient
  spectroscopy reports beyond the level itself are left to
  goals of their own. Sections written with the goal:
  ARCHITECTURE 21, DESIGN 46, PSEUDOCODE 74. Sections that
  still need checking: ARCHITECTURE 20.4
  and task F1 of `forces-and-stress.md` (the electron-count
  correction now serves two goals); the "Purpose" section of
  VISION, which counts the prongs of current work; DESIGN 42
  and PSEUDOCODE 71 (the force is the derivative of the
  energy DESIGN 46 defines; no position-dependent term is
  added). The work below the goal is tracked in
  `charged-cells.md` (tag Q).

---

