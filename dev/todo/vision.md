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

---

