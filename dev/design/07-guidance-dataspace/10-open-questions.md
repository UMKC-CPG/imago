### 7.10 Open Design Questions

- **Metals contribute nothing to the collection.**  The
  harvest skips them outright (7.8), which is correct as far
  as it goes -- a metal has no converged k-density to claim --
  but it also means that running one teaches the predictor
  nothing, and that a query for a metal draws its neighbors
  entirely from insulators whose densities are not the right
  answer for it.  The richer treatment records the metal's
  gap and its *absence* of a density claim, so the
  predictor's first stage learns to recognise the case and
  the second stage declines to predict rather than
  predicting badly.  That needs a v2 measured field and a
  predictor branch, and is deferred until metals are more
  than an occasional member of a seed collection.
- **Antiferromagnets are invisible to the spin feature.**
  The predictor's second character feature is the intensive
  magnetization `|M| / N_atoms` (7.6), built from the cell's
  net moment because that is what imago surfaces (the
  iteration file's column 6).  An antiferromagnet has zero
  net moment yet ordered local moments and can need careful
  BZ sampling, so this feature reads it as non-magnetic.
  Capturing it would require a sum of *absolute local*
  moments (`sum |m_i|`), which imago does not currently
  report per atom; a v2 schema could add an
  `abs_local_moment` measured field and switch the spin
  feature to it.  The verification grid is the day-1 safety
  net (an AFM whose density is mispredicted is still caught
  by the sweep), so this is a sharpness limitation, not a
  correctness one.
- **Metalloid assignment in `elemental_groups.toml`.**  The
  canonical metalloids (Si, B, Ge, As, Sb, Te) are also
  members of group_iv (Si, Ge), group_iii (B), pnictogen
  (As, Sb), and chalcogen (Te) by their column.  Each
  element must live in exactly one bucket (rule 4
  enforces the composition vector sums to 1.0 without
  double-counting).  Day-1 we keep them in their
  column-based groups and leave `metalloid` empty,
  documenting the choice in `elemental_groups.toml`'s
  comments.  Real seed-flight data will tell us
  whether metalloid-as-a-group meaningfully separates
  borderline-band semiconductors from their column
  neighbors; if yes, a curator moves them on a v2
  schema bump.
- **k-NN tuning knobs after the seed flight.**  All of
  `k_neighbors`, the distance weights (`w_comp`,
  `w_latt`, `w_gap`, `w_spin`), and the confidence
  normalizations (`sigma_gap_ref`, `sigma_kpd_ref`) are
  named constants in `guidance_db.py` (7.6).  Their
  defaults are educated guesses.  Calibration after the
  seed flight should pick values that minimize the
  predict-then-verify miss rate (how often does the
  verification grid land its converged point at an
  endpoint rather than the middle?).  The calibration
  procedure itself is open: either a one-shot post-seed
  analysis the curator runs, or a recurring auto-tune
  that watches harvest patterns over time.
- **Polytype confusion within the predictor.**
  Composition + lattice_family does not fully separate
  polymorphs that share a Bravais class (e.g.
  alpha-quartz SiO2 vs beta-quartz SiO2, both
  hexagonal).  The k-NN distance metric weights
  composition heavily; close polymorphs may smear into
  one another's predictions.  The verification grid is
  the safety net, but a recurring problem here would
  motivate adding a space-group integer as a side
  feature or extending lattice_family to a finer
  taxonomy.  Deferred until seed flight reveals
  whether this matters in practice.
- **Spin-polarization interpretation across magnetic
  orderings.**  `total_magnetization` is recorded per
  formula unit; an antiferromagnet sums to ~0 even
  though it has substantial local moments.  The
  predictor's stage-2 distance uses total
  magnetization, so AFM systems look like non-magnetic
  systems to it.  A future schema bump may add
  `local_moment_per_atom` (the max local moment
  Imago reports on any site) as a separate field.
- **Cell-size guidance for defect supercells.**
  Adding cell-size guidance to the schema is a
  meaningful future extension.  Most likely shape: a
  separate `defect_cell_size` measured quantity
  recorded when the calculation was a defect-in-host
  supercell (host_lattice and defect_species side
  features identifying the family).  Deferred until
  k-density predictor has proven out.
- **Multi-metric verification.**  Day-1's `metric` is
  `total_energy`.  Future flights may need forces
  or density-change.  The schema's `metric` field is
  registry-keyed (rule 10) so adding new metrics is a
  registry addition.  Open: how to record a *vector*
  of metric thresholds when multiple are required.
- **Functional / basis as sub-model dimensions vs k-NN
  features.**  The predictor conditions on
  (basis, functional) by running separate sub-models
  per pair.  Alternative: treat them as additional
  k-NN features.  The split approach is cleaner (no
  spurious cross-functional interpolation) but
  proliferates sub-models.  Calibration data may
  motivate revisiting.
- **Decay or staleness.**  Should entries from old
  imago commits carry a confidence penalty?  Argument
  for: imago itself evolves; settings that worked at
  commit X may not be optimal at commit Y.  Argument
  against: convergence settings are physical
  properties of the system, not of the code.  Deferred
  until real divergence is observed.

**Closed by decision (2026-05-28, user):** the historical-
guidance dataspace does *not* cross-reference into the
initial-potential database.  Once considered: a future
`pot_label` parameter that would let a guidance entry
say "for this family, use initial-potential DB entry
'default_solid'."  Decided against: the two artifacts
serve different audiences with different update cadences,
and entangling their schemas would couple their lifetimes.
Each artifact stands alone and shares only the curation
discipline (Principle 11), not its contents.

**Closed by decision (2026-05-29, user):** chemistry is
not used as a *signature axis* in v1.  Considered: a
categorical signature shape with `(system_type,
gap_type)` as a discrete partition and chemistry-Jaccard
as a soft refinement.  Replaced by the continuous
feature-space + k-NN design above because (a) gap is a
continuous variable, not a category, and binning it
costs prediction accuracy at the boundaries; (b) the
chemistry-to-electronic-character map is smooth enough
for k-NN regression to learn it, and (c) the resulting
predictor naturally produces a variance-based confidence
score that drives the verification-grid width.
Categorical lookup remains a fall-back option if the
regression approach fails to deliver, but is not the
primary day-1 design.

---

