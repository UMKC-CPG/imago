### 5.9 Open Design Questions

Two of the three Phase-2 questions from the original draft
of this section are resolved by the Phase-2 selection
algorithm (5.6), the manifest schema bump (5.2), and the
matcher protocol (ARCHITECTURE 8.9).  The remaining
question is parked for Phase 3; one new follow-up is
filed under Phase 2.

**Resolved by Phase 2:**

- **Per-site label selection** -- resolved.  The
  fingerprint-driven matcher dispatch in 5.6.5 picks a
  manifest entry per species (and therefore per atom)
  from the species-centroid fingerprint compared
  against curated reference fingerprints.  No global
  one-label-fits-all assumption remains.
- **Descriptor computation** -- resolved.  Each
  matcher (`reduce`, `bispectrum`, future
  `bispectrum-by-element`, future `soap`) defines its
  own descriptor in its `sub_spec` block plus the
  payload it stores in the manifest's fingerprint
  records.  Adding a new descriptor is a new matcher
  in the registry (8.9) plus a new
  `[[potential.fingerprint]]` shape -- no schema
  rewrite.

**Phase 2 follow-up:**

- **Element-aware bispectrum.**  The current
  `computeBispectrumComponent` in `loen.f90` does not
  account for neighbor element identity: a C atom
  surrounded by six O neighbors produces the same
  fingerprint as one surrounded by six C neighbors.
  Making it element-aware is real new Fortran work
  -- a new input parameter in `O_Input` (e.g.,
  `bispecByElement`), a per-neighbor-element
  accumulation in `computeBispectrumComponent`, an
  extended `fort.21` output format that labels the
  per-element vector slices, and a matcher-distance
  update that zips by neighbor-element symbol on the
  Python side.  Until then, the element-agnostic
  bispectrum is the only `bispectrum` matcher
  variant.  Scheduled in TODO under the Phase-2
  follow-up chain.

**Parked for Phase 3:**

- **Interpolation when no fingerprint match clears
  the floor.**  Phase 2 falls back to the
  default-tagged entry with a warning when the best
  fingerprint match exceeds the matcher's
  similarity floor (5.6.5 step 3).  A Phase-3 design
  could replace that fallback with a numerical
  blend: e.g., distance-weighted average across the
  K-nearest manifest entries in descriptor space,
  with weights derived from the matcher's distance
  metric, or a learned predictor over a corpus of
  reference fingerprints.  Postponed because the
  default-tag fallback is acceptable for the
  initial Phase-2 deliverable, and a sensible
  blending scheme requires accumulated experience
  with how often the floor is exceeded in practice.

