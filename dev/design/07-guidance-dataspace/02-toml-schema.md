### 7.2 TOML Schema (version 1)

The dataspace is a directory of TOML files, one per
converged calculation, partitioned by `system_type`
(ARCH 10.1).  The top-level marker file `SCHEMA_VERSION`
records the current schema version; readers refuse files
whose `schema_version` field disagrees with the marker.

**Per-entry top-level keys (required):**

  Field           Type    Description
  --------------------------------------------------------
  schema_version  int     Currently 1.  Must equal the
                          top-level marker file's
                          contents.
  entry_id        string  Unique within entries/.
                          Conventionally the slug used
                          in the filename (7.5 emitter
                          contract), e.g.
                          `"crystalline-a1b2c3"`.
  generated_at    string  ISO-8601 UTC timestamp of the
                          flight that produced this
                          entry.
  source          string  Either `"flight"` (the entry
                          came from an automated harvest)
                          or `"manual"` (a curator wrote
                          it by hand).

**Signature block, under `[entry.signature]` (required):**

This is the predictor's feature input.

  Field                Type    Description
  --------------------------------------------------------
  system_type          string  One of `"crystalline"`,
                               `"amorphous"`,
                               `"nanostructure"`,
                               `"molecular"`.  Hard
                               partition: the predictor
                               uses a separate sub-model
                               per system_type.
  composition_vector   inline  13-key inline table.  Each
                       table   key is one of the element-
                               group names listed below;
                               each value is the
                               atom-fraction of that
                               group in the system, in
                               [0.0, 1.0].  The 13
                               values sum to 1.0
                               (rule 4).
  lattice_family       string  REQUIRED iff
                               `system_type ==
                               "crystalline"`.  One of
                               `"cubic"`, `"hex"`,
                               `"tet"`, `"ortho"`,
                               `"mono"`, `"tri"`.  Forbidden
                               otherwise.

The 13 element-group names that key
`composition_vector` (lower-case, underscore-separated):

```
alkali           Li, Na, K, Rb, Cs, Fr
alkali_earth     Be, Mg, Ca, Sr, Ba, Ra
halide           F, Cl, Br, I, At
chalcogen        O, S, Se, Te, Po
pnictogen        N, P, As, Sb, Bi
group_iv         C, Si, Ge, Sn, Pb
group_iii        B, Al, Ga, In, Tl
transition_metal Sc..Zn, Y..Cd, Hf..Hg  (lumped 3d/4d/5d)
lanthanide       La..Lu
actinide         Ac..Lr
metalloid        Si and B already in group_iv/iii;
                 metalloid covers the diagonal -- Ge, As,
                 Sb, Te (the canonical metalloids).
                 Si and B are NOT double-counted here;
                 see 7.4 for the assignment rules.
noble_gas        He, Ne, Ar, Kr, Xe, Rn
hydrogen         H  (its own bucket per discussion)
```

The exact element-to-group assignment table lives in
`share/historicalGuidanceDB/elemental_groups.toml` (a checked-
in data file, not code -- Principle 11).  7.4 describes
its layout and how the library consumes it; 7.10 records
the open ambiguity around metalloids and how it is
resolved.

**Measured-quantities block, under `[entry.measured]`
(required):**

These are the values harvested from the converged
calculation -- both the target the predictor learns to
produce (`kpoint_density`) and the intermediate
electronic-structure quantities that drive it (`gap_ev`,
`spin_polarization`).

  Field              Type    Description
  --------------------------------------------------------
  gap_ev             real    Band gap in electron volts.
                             >= 0.  0.0 indicates a metal
                             (no gap).
  gap_kind           string  One of `"direct"`,
                             `"indirect"`, `"none"`.
                             `"none"` if and only if
                             `gap_ev == 0.0` (a metal).
  spin_polarization  real    Dimensionless fractional
                             polarization at the Fermi
                             level (relevant for
                             metals); 0.0 for closed-
                             shell non-magnetic systems.
  total_magnetization  real  Total magnetic moment in
                             Bohr magnetons per formula
                             unit.  Signed real (negative
                             for the opposite spin
                             convention).  0.0 for
                             non-magnetic systems.
  kpoint_density     real    The converged k-point
                             density that produced this
                             entry.  Units: k-points per
                             Bohr^-3 of reciprocal-cell
                             volume (matching the
                             DESIGN 3 convention).
                             This is the predictor's
                             target.

**Context block, under `[entry.context]` (required):**

  Field                       Type    Description
  --------------------------------------------------------
  basis                       string  `"mb"`, `"fb"`, or
                                      `"eb"`.
  functional                  string  The DFT functional
                                      under which the
                                      calculation was
                                      converged (e.g.
                                      `"lda"`, `"gga-
                                      pbe"`).  Free-form
                                      string; the
                                      predictor groups by
                                      this value into
                                      sub-models.
  kpoint_integration          string  The Brillouin-zone integration method
                                      (e.g. `"tetrahedral"`,
                                      `"gaussian-0.1"`).  Part of the
                                      predictor sub-model key with basis and
                                      functional, because the gap and the
                                      converged k-density depend on it.
  scf_threshold               real    The SCF threshold
                                      used (e.g.
                                      `1.0e-6`).
  cell_atom_count             int     Number of atoms in
                                      the unit cell that
                                      was converged.
  cell_volume_per_formula_unit  real  Cell volume divided
                                      by formula units
                                      per cell, in Bohr^3.

**Verification block, under `[entry.verification]`
(required for `source = "flight"`, optional for
`source = "manual"`):**

Records the verification grid that produced the converged
kpoint_density.  Distinct from the parameter-blocks shape
the earlier draft used (one verification per parameter);
v1 has exactly one verified target (kpoint_density), so
the verification block sits at the entry level.

  Field                        Type    Description
  --------------------------------------------------------
  grid_values                  array   The full list of
                                       k-density values
                                       swept by the
                                       verification grid,
                                       sorted ascending.
  grid_energies                array   The total energy
                                       (Hartree) at each
                                       grid point, parallel
                                       to grid_values (same
                                       length, same order).
                                       Recorded so the
                                       curator's auto-promote
                                       rule (7.8) can judge
                                       the converged region's
                                       flatness from the
                                       staging file alone,
                                       without re-reading the
                                       flight workspace.
  converged_at                 real    The value at which
                                       the convergence
                                       metric was first
                                       satisfied.  Must
                                       equal
                                       `measured.kpoint_density`.
  converged_mesh               ints    The resolved axial
                                       counts [n_a,n_b,n_c] of
                                       the converged rung (3.7
                                       / 3.12.4), kept beside
                                       converged_at so the
                                       exact calculation is
                                       auditable where a
                                       density round-trips
                                       only up to rounding.
                                       Optional: absent on
                                       curator-authored or
                                       pre-mesh entries.
  gap_spread                   real    How far `measured.gap_ev`
                                       still moves with the mesh
                                       AT the converged rung: the
                                       largest relative change
                                       between that rung's gap
                                       and its neighbours two
                                       ladder positions away, as
                                       a fraction.  Small means
                                       the gap has settled; large
                                       means the recorded gap is
                                       an accident of where the
                                       ENERGY converged.  See
                                       below.  Optional: absent
                                       when the ladder is too
                                       short to measure it, or on
                                       curator-authored entries.
  metric                       string  Currently
                                       `"total_energy"`.
                                       Reserved:
                                       `"forces"`,
                                       `"density_change"`.
  metric_threshold             real    The threshold the
                                       metric had to cross
                                       to count as
                                       converged.
  predictor_confidence         real    The confidence
                                       score in [0.0, 1.0]
                                       the predictor
                                       returned at the
                                       time this flight
                                       was launched, or
                                       0.0 if launched
                                       without a
                                       prediction (e.g.,
                                       seed flight).
                                       Records the
                                       strength of the
                                       prior that
                                       produced this
                                       verification.
  predictor_neighbor_ids       array   List of entry_id
                                       strings of the
                                       k nearest neighbors
                                       the predictor used,
                                       empty if no
                                       prediction was
                                       made.

**`gap_spread`: how far the recorded gap can be trusted.**

`measured.gap_ev` is read off whichever rung converged the
ENERGY.  Nothing has ever argued that a mesh chosen to flatten
the energy also flattens the gap, and measurement says it often
does not.  Since `gap_ev` is a predictor key -- stage 1's
regression target and confidence source, stage 2's distance
metric (7.6) -- and since nothing downstream re-converges it the
way a consuming SCF re-converges a potential, an entry that
cannot say how settled its gap was is asking to be trusted
further than it has earned.  `gap_spread` is that statement.

**It is a measurement, not a verdict, and deliberately so.**  A
stored boolean would freeze a tolerance we have not chosen, and
entries written under one tolerance would then silently disagree
with entries written under another -- the exact failure
`metric_threshold` exists to prevent for the energy.  A raw
fraction leaves the choice to the consumer and keeps every entry
comparable.  Nothing in the producer or the harvest acts on this
value today: it is recorded so that the decision of what to do
about an unsettled gap can be taken later, from data, rather
than guessed at now.

**Measured against neighbours TWO ladder positions away, not
one.**  This is forced by the data.  A k-point ladder carries a
strong parity sawtooth in the gap: on diamond silicon, adjacent
rungs disagree by 19% (`[11,11,11]` reads 0.9572 eV against
`[12,12,12]`'s 0.8046) even where the gap is settled to about 1%
within a single parity family.  Odd and even meshes sample the
zone differently near the band edges and converge to the same
limit at different rates.  Comparing a rung to its immediate
neighbours would therefore report every ladder as unsettled and
discriminate nothing.

**Relative, not absolute**, for a reason the same data supplies.
Near the top of its ladder si_ia-3's gap moves by 0.010-0.014 eV
per two rungs, which is *smaller* in absolute terms than diamond
silicon's mid-ladder movement -- yet si_ia-3's gap is collapsing
toward zero while silicon's has settled.  As fractions the two
separate cleanly, about 20% against about 1%.

Absent when the ladder holds no rung two positions either side
of the converged one, which a short climb or a metal
short-circuit can leave.  Absent is "not measured", never
"settled".

**Provenance block, under `[entry.provenance]`
(required):**

  Field             Type    Description
  --------------------------------------------------------
  flight_id         string  The kaleidoscope flight
                            identifier that produced
                            this entry.  For `source =
                            "manual"`, the curator
                            records a free-form tag.
  source_structure  string  The structure that the
                            flight converged.  Free-
                            form: a COD id, a Materials
                            Project id, or a relative
                            path under `share/skl/`.
  imago_commit      string  Git SHA of imago at the time
                            of the flight run.
  curator           string  For `source = "manual"`:
                            the curator's name or
                            handle.  For `source =
                            "flight"`: the name of
                            the harvest script.

**The top-level `SCHEMA_VERSION` marker file format.**
The marker is a single line containing a bare decimal
integer followed by a newline (e.g., `1\n`).  No TOML,
no key, no surrounding whitespace.  Simplest possible
form so the reader does not need a TOML parser just to
decide whether to refuse a file.  Day-1 contents:

```
1
```

**Validation rules** (enforced at load time):

1. `schema_version` must equal 1, and must agree with the
   top-level `SCHEMA_VERSION` marker file (parsed as a
   bare decimal integer per the format above).
2. `entry_id` must be unique across all entry files in
   the entries directory.  Collisions are a hard error
   with both filenames listed.
3. `system_type` must be one of the four valid values
   (`"crystalline"`, `"amorphous"`, `"nanostructure"`,
   `"molecular"`).  An entry's file must live under the
   matching `entries/<system_type>/` subdirectory; a
   mismatch is a hard error.
4. `composition_vector` must have exactly the 13 keys
   listed above.  Each value must be in [0.0, 1.0].
   The sum of all 13 values must be `1.0 +/- 1e-6`.
5. If `system_type == "crystalline"`,  `lattice_family`
   must be present and must equal one of `"cubic"`,
   `"hex"`, `"tet"`, `"ortho"`, `"mono"`, `"tri"`.  If
   `system_type != "crystalline"`, `lattice_family`
   must be absent (or empty string).
6. `gap_ev` must be `>= 0`.  `gap_kind` must be one of
   `"direct"`, `"indirect"`, `"none"`.  `gap_kind ==
   "none"` if and only if `gap_ev == 0.0` (a metal).
7. `kpoint_density` must be `> 0`.
8. `basis` must equal one of `"mb"`, `"fb"`, `"eb"`.
   `functional` and `kpoint_integration` must be non-empty.
9. `cell_atom_count` must be `> 0`;
   `cell_volume_per_formula_unit` must be `> 0`.
10. If `[entry.verification]` is present (required for
    `source = "flight"`): `converged_at` must equal
    `measured.kpoint_density`; `grid_values` must be
    sorted ascending and contain `converged_at`;
    `grid_energies`, when present, must have the same
    length as `grid_values` (the two arrays are parallel
    and share an order);
    `metric` must appear in the metric registry
    (initially `{"total_energy"}`);
    `predictor_confidence` must be in [0.0, 1.0];
    `predictor_neighbor_ids` must be a (possibly empty)
    array of strings that refer to existing entry_ids
    (referential integrity is not enforced at load --
    a neighbor entry may have been promoted out --
    but the field is recorded for forensics).
11. `source` must equal `"flight"` or `"manual"`.  For
    `source = "flight"`, the provenance fields
    `flight_id`, `source_structure`, and `imago_commit`
    must all be non-empty; `[entry.verification]` is
    required.  For `source = "manual"`, the curator's
    `flight_id` may be free-form;
    `[entry.verification]` is optional.
12. Every required field listed in the field tables
    above must be present.  A missing field is a hard
    error whose message names the file path, the
    offending block, and the missing field name.  This
    rule mirrors DESIGN 5.2 rule 3: the schema is
    checked before the dataclass is constructed so
    omissions surface as validation failures with full
    context, not as bare TypeError backtraces from the
    constructor.

