## 7. Historical Guidance Dataspace

### 7.1 Overview and Motivation

This section pins down the schema, data structures, and
algorithms for the historical-guidance dataspace introduced
in VISION Goal 5 and architected in ARCHITECTURE section 10.
The dataspace records, for each converged calculation imago
has run, a feature vector describing the system's chemistry
and structure, the electronic-structure character that
resulted (band gap, spin polarization), and the convergence
settings that worked (initially: k-point density).  A small
two-stage k-nearest-neighbor predictor learns from this
dataspace: given a new system's feature vector, it predicts
the converged operating point and an uncertainty.  New
calculations then run a verification grid around the
prediction whose width tracks the predictor's uncertainty.

**The motivating workflow.**  Today, converging a new
system means deciding on a set of candidate k-point
densities (say 5-7 values), running them all (with all
other knobs fixed at sensible guesses), inspecting the
resulting energy-vs-density curve, and picking the
cheapest density at which the energy has stopped moving.
If the curve has not converged at the top of the range,
the user extends the range and re-runs.  This is correct,
but wasteful: most systems within a chemical family
converge at similar densities, and a researcher who has
worked with the family for years carries that knowledge
in their head.  When a new student takes over -- or when
an automated pipeline (like the C48.3 initial-potential-
database build) tries to converge many systems unattended
-- the embodied knowledge is lost and the wasteful full
scan returns.

**Why a dataspace and a predictor, not a categorical
lookup.**  The first instinct is a categorical database
keyed on the system's elements, stoichiometry, or some
discrete classification (insulator / semiconductor /
metal).  We considered and rejected that shape (DESIGN
7.10).  The driver of converged k-density is *electronic-
structure character* -- gap width, spin polarization,
Fermi-surface complexity -- which is a continuous
quantity, not a category, and which depends on chemistry
in ways smooth enough that a regression / nearest-
neighbor predictor can learn it.  Binning gap into
discrete classes loses signal at the boundaries (a 0.1 eV
narrow-gap semiconductor binned as "metal" predicts wrong
densities); k-NN over a continuous feature space does not.

**The predict-then-verify workflow.**  Given a new
structure:

  1.  Compute the structure's feature vector: composition
      (atom-fraction weighted across 13 element groups),
      lattice family (one-hot, crystalline only), and the
      4-way system_type (crystalline / amorphous /
      nanostructure / molecular) declared by the user.
  2.  Query the predictor for the predicted converged
      k-density and an uncertainty measure (variance of
      the k nearest neighbors at each stage).
  3.  Build a verification grid around the predicted
      point.  Width scales inversely with the predictor's
      confidence: high confidence -> tight 3-point grid;
      low confidence -> wider 5-7 point grid; an
      under-trained predictor -> wide-grid fallback
      (7.9).
  4.  Dispatch the grid through kaleidoscope (DESIGN 6.2)
      using the flight-builder helper (DESIGN 6.2.8).
  5.  Harvest the converged grid point and the measured
      electronic-structure quantities back into the
      dataspace through staging + curator promotion
      (7.8).

**Why a separate artifact from the initial-potential
database (DESIGN 5).**  Both honor Principle 11
(experience as a curated artifact), and both share the
library/producer/consumer discipline.  But they store
different *kinds* of experience -- DESIGN 5 stores
numerical potential coefficients per element; DESIGN 7
stores convergence-settings advice plus the electronic-
structure character that produced it -- with different
lifetimes (DESIGN 5 grows entry-by-entry under
deliberate curation; DESIGN 7 accumulates from every
successful flight) and different consumers (DESIGN 5
feeds `makeinput.py`; DESIGN 7 feeds kaleidoscope's
flight builder).  The two artifacts share only the
curation discipline, not their contents.  Considered and
rejected: cross-referencing them via a `pot_label`
parameter (closed by decision, 7.10).

**Why a separate artifact from kaleidoscope itself.**
Kaleidoscope (DESIGN 6.2) is the dispatch layer that
runs flights; it is domain-agnostic.  The guidance
dataspace is domain-aware (it understands element
groups, lattice families, electronic-structure
characters).  Putting the dataspace inside kaleidoscope
would violate Principle 9 (kaleidoscope stays dumb) and
would couple two artifacts with very different rates of
change.  The clean separation: kaleidoscope dispatches;
the dataspace + predictor advise; the client glues them
together via the flight-builder helper (DESIGN 6.2.8).

**Why this accelerates the initial-potential-database
build (Goal 3).**  The C48.3 producer is itself a
kaleidoscope client.  It must converge SCF calculations
on many reference solids.  Without the dataspace, every
reference solid requires a from-scratch convergence
study, multiplying the cost of populating the potential
DB.  With a seeded dataspace, every reference solid in a
chemistry family the predictor has trained on inherits a
predicted operating point and needs only a small
verification grid.  The accelerator compounds: every
reference solid the producer converges contributes back
into the dataspace, sharpening the predictor for the
next.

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

### 7.3 Sketch (gold, single entry)

This entry is the harvest from a converged TiO2-rutile
calculation, captured at the time the dataspace was being
seeded.  It lives at `share/historicalGuidanceDB/entries/
crystalline/crystalline-a1b2c3.toml`.

```toml
schema_version = 1
entry_id       = "crystalline-a1b2c3"
generated_at   = "2026-05-28T10:30:00Z"
source         = "flight"

[entry.signature]
system_type    = "crystalline"
lattice_family = "tet"

[entry.signature.composition_vector]
alkali           = 0.0000000000000000e+00
alkali_earth     = 0.0000000000000000e+00
halide           = 0.0000000000000000e+00
chalcogen        = 6.6666666666666663e-01
pnictogen        = 0.0000000000000000e+00
group_iv         = 0.0000000000000000e+00
group_iii        = 0.0000000000000000e+00
transition_metal = 3.3333333333333331e-01
lanthanide       = 0.0000000000000000e+00
actinide         = 0.0000000000000000e+00
metalloid        = 0.0000000000000000e+00
noble_gas        = 0.0000000000000000e+00
hydrogen         = 0.0000000000000000e+00

[entry.measured]
gap_ev              = 3.0500000000000000e+00
gap_kind            = "indirect"
spin_polarization   = 0.0000000000000000e+00
total_magnetization = 0.0000000000000000e+00
kpoint_density      = 5.0000000000000000e+01

[entry.context]
basis                        = "fb"
functional                   = "gga-pbe"
kpoint_integration           = "gaussian-0.1"
scf_threshold                = 1.0000000000000000e-06
cell_atom_count              = 6
cell_volume_per_formula_unit = 4.6253846153846157e+02

[entry.verification]
grid_values = [
    2.5000000000000000e+01,
    3.5000000000000000e+01,
    5.0000000000000000e+01,
    7.5000000000000000e+01,
    1.0000000000000000e+02,
]
grid_energies = [
    -1.9512340000000000e+03,
    -1.9512378000000000e+03,
    -1.9512389000000000e+03,
    -1.9512389400000000e+03,
    -1.9512389500000000e+03,
]
converged_at           = 5.0000000000000000e+01
metric                 = "total_energy"
metric_threshold       = 1.0000000000000000e-04
predictor_confidence   = 0.0000000000000000e+00
predictor_neighbor_ids = []

[entry.provenance]
flight_id        = "guidance_seed_2026_05_28"
source_structure = "COD-1530819"
imago_commit     = "6e17c33"
curator          = "guidance_harvest.py"
```

The sketch uses 16-significant-digit float formatting per
the emitter contract in 7.5.  Note that the float values
above are shown in their idealized decimal form for
readability; the bytes the emitter actually writes are the
exact binary64 `%.16e` expansion, so a value like
`gap_ev = 3.05` appears on disk as
`3.0499999999999998e+00`, and `scf_threshold = 1e-6` as
`9.9999999999999995e-07`.  Exactly-representable values
(`0.0`, `5.0000000000000000e+01`, the 2/3 and 1/3
composition weights) are byte-identical either way.
Reading this entry:

- The composition vector says TiO2 = 2/3 chalcogen (O,
  oxygen) + 1/3 transition metal (Ti).  Exactly two
  groups carry non-zero weight; the other eleven are
  0.0.
- `lattice_family = "tet"` is rutile's tetragonal
  Bravais class.
- `gap_ev = 3.05` (eV) and `gap_kind = "indirect"`
  identify TiO2-rutile as a wide-gap indirect
  semiconductor.
- `kpoint_density = 50.0` is the converged density.
- `predictor_confidence = 0.0` and
  `predictor_neighbor_ids = []` record that this
  flight was launched without any prior to lean on --
  a seed run, no prediction was made.  A later
  flight that *did* consult the predictor would
  record a non-zero confidence and a non-empty
  neighbor list (the IDs of the k nearest neighbors
  the prediction interpolated from).

### 7.4 In-Memory Representation

**Purpose of `guidance_db.py`.**  This is the file-format
**and predictor** library: a small, passive helper module
that knows exactly two things -- how to read/validate/write
the per-entry TOML files under
`share/historicalGuidanceDB/entries/`, and how to run the
k-NN predictor over the in-memory dataspace those entries
form.  It contains no orchestration, no kaleidoscope
dispatch, and no harvest logic.  Its only runtime
dependencies are `tomllib` (Python stdlib) and the
existing `structure_control.py` (to compute composition
vectors and lattice families from a `StructureControl`).

It is imported by the flight-builder helper (consumer,
DESIGN 6.2.8), by `guidance_harvest.py` (producer), and
by `guidance_promote.py` (curator helper).  The
library / producer / consumer split keeps read-only
callers from pulling in harvest or curator code they do
not use, and isolates any future schema bump to a single
file (per ARCHITECTURE 10.6).

The module's docstring must capture this purpose
explicitly, per the project's documentation policy.

**Element-group classification table.**  The composition-
vector computation needs an element-to-group lookup.  Per
Principle 11, that table is a checked-in data file rather
than code:

```
share/historicalGuidanceDB/elemental_groups.toml
```

Format:

```toml
schema_version = 1

[groups]
alkali           = ["Li", "Na", "K", "Rb", "Cs", "Fr"]
alkali_earth     = ["Be", "Mg", "Ca", "Sr", "Ba", "Ra"]
halide           = ["F", "Cl", "Br", "I", "At"]
chalcogen        = ["O", "S", "Se", "Te", "Po"]
pnictogen        = ["N", "P", "As", "Sb", "Bi"]
group_iv         = ["C", "Si", "Ge", "Sn", "Pb"]
group_iii        = ["B", "Al", "Ga", "In", "Tl"]
transition_metal = ["Sc", "Ti", "V", "Cr", "Mn", "Fe",
                    "Co", "Ni", "Cu", "Zn",
                    "Y", "Zr", "Nb", "Mo", "Tc", "Ru",
                    "Rh", "Pd", "Ag", "Cd",
                    "Hf", "Ta", "W", "Re", "Os", "Ir",
                    "Pt", "Au", "Hg"]
lanthanide       = ["La", "Ce", "Pr", "Nd", "Pm", "Sm",
                    "Eu", "Gd", "Tb", "Dy", "Ho", "Er",
                    "Tm", "Yb", "Lu"]
actinide         = ["Ac", "Th", "Pa", "U", "Np", "Pu",
                    "Am", "Cm", "Bk", "Cf", "Es", "Fm",
                    "Md", "No", "Lr"]
metalloid        = []   # see DESIGN 7.10
noble_gas        = ["He", "Ne", "Ar", "Kr", "Xe", "Rn"]
hydrogen         = ["H"]
```

The library loads this table at first use and caches it
process-wide.  Every element symbol that the library is
asked to classify must appear in exactly one group; an
unclassified element is a hard error (so a typo in a
structure file fails loudly).  The `metalloid` group is
present in the schema but starts empty pending the
ambiguity resolution recorded in 7.10 (Si, B, Ge already
sit in group_iv / group_iii; whether Ge / As / Sb / Te
should move to metalloid is an open call).

**Canonical orderings.**  Two module-level constants in
`guidance_db.py` pin the index order of the
predictor's feature vectors so every consumer (load(),
save_entry(), compute_signature(), predict()) agrees on
which slot means what.  Schema rule 4 (composition vector
sums to 1.0) and the on-disk TOML representations in 7.2
both use these orderings.

```python
CANONICAL_GROUP_ORDER = (
    "alkali",
    "alkali_earth",
    "halide",
    "chalcogen",
    "pnictogen",
    "group_iv",
    "group_iii",
    "transition_metal",
    "lanthanide",
    "actinide",
    "metalloid",
    "noble_gas",
    "hydrogen",
)   # 13 element groups, the composition-vector slot order

CANONICAL_LATTICE_ORDER = (
    "cubic",
    "hex",
    "tet",
    "ortho",
    "mono",
    "tri",
)   # 6 Bravais classes, the lattice_onehot slot order
```

**Public surface (dataclasses):**

```python
@dataclass(frozen=True)
class Signature:
    """Predictor feature input for one entry."""
    system_type:        str               # "crystalline"
                                          #   / "amorphous"
                                          #   / "nanostructure"
                                          #   / "molecular"
    composition_vector: tuple[float, ...] # 13 floats,
                                          #   ordered by
                                          #   CANONICAL_GROUP_ORDER
    lattice_family:     str               # "" for non-
                                          #   crystalline;
                                          #   one of
                                          #   CANONICAL_LATTICE_ORDER
                                          #   for crystalline
    lattice_onehot:     tuple[float, ...] # 6 floats: the
                                          #   one-hot encoding
                                          #   of lattice_family
                                          #   in CANONICAL_LATTICE_ORDER.
                                          #   All zeros for
                                          #   non-crystalline.
                                          #   Derived field --
                                          #   compute_signature()
                                          #   sets it from
                                          #   lattice_family
                                          #   so the predictor
                                          #   (7.6) can use it
                                          #   directly without
                                          #   re-encoding.

@dataclass(frozen=True)
class Measured:
    """Quantities harvested from the converged calc."""
    gap_ev:              float
    gap_kind:            str             # "direct" | "indirect"
                                         #   | "none"
    spin_polarization:   float
    total_magnetization: float
    kpoint_density:      float

@dataclass(frozen=True)
class Context:
    """Calculation context recorded with each entry."""
    basis:                        str     # "mb" | "fb" | "eb"
    functional:                   str     # e.g. "gga-pbe"
    kpoint_integration:           str     # e.g. "gaussian-0.1"
    scf_threshold:                float
    cell_atom_count:              int
    cell_volume_per_formula_unit: float   # Bohr^3

@dataclass(frozen=True)
class Verification:
    """The grid that validated this entry's k-density."""
    grid_values:            tuple[float, ...]
    grid_energies:          tuple[float, ...] | None  # total
                                          #   energy (Hartree)
                                          #   per grid point,
                                          #   parallel to
                                          #   grid_values; None
                                          #   for a manual
                                          #   entry with no
                                          #   recorded sweep
    converged_at:           float
    converged_mesh:         tuple[int, ...] | None
    #                                      # resolved axial
    #                                      #   counts of the
    #                                      #   converged rung
    #                                      #   (3.12.4); None on
    #                                      #   pre-mesh or
    #                                      #   curator entries
    metric:                 str            # "total_energy"
    metric_threshold:       float
    predictor_confidence:   float          # [0.0, 1.0]
    predictor_neighbor_ids: tuple[str, ...]

@dataclass(frozen=True)
class Provenance:
    """Where this entry came from."""
    flight_id:        str
    source_structure: str
    imago_commit:     str
    curator:          str

@dataclass(frozen=True)
class GuidanceEntry:
    """One datapoint in the dataspace."""
    entry_id:     str
    generated_at: str             # ISO-8601 UTC
    source:       str             # "flight" | "manual"
    signature:    Signature
    measured:     Measured
    context:      Context
    verification: Verification | None   # None permitted
                                        #   only for
                                        #   source = "manual"
    provenance:   Provenance

@dataclass
class Dataspace:
    """The whole dataspace, loaded into memory.

    The predictor (7.6) operates on this object.  Entries
    are partitioned by system_type so the per-system_type
    sub-models can scan only their relevant subset; an
    in-memory dict keyed by system_type makes that O(1).
    """
    schema_version:           int
    entries_by_system_type:   dict[str, list[GuidanceEntry]]
    group_table:              dict[str, str]   # symbol -> group
                                               #   (cached from
                                               #    elemental_groups.toml)

@dataclass(frozen=True)
class PredictionResult:
    """What predict() returns to the flight-builder
    helper (DESIGN 6.2.8).
    """
    predicted_kpoint_density: float
    confidence:               float        # [0.0, 1.0]
    is_under_trained:         bool         # True when the
                                           #   dataspace is
                                           #   too thin for
                                           #   the predictor
                                           #   to trust its
                                           #   own answer
                                           #   (7.6 / 7.9)
    neighbor_entry_ids:       tuple[str, ...]
    predicted_gap:            float | None # None for
                                           #   non-crystalline
    predicted_magnetization:  float | None # intensive moment
                                           #   (muB/atom); None
                                           #   for non-crystalline
```

**Public surface (top-level functions):**

```python
def load(root: Path) -> Dataspace:
    """Read every entry TOML under root/entries/<system_type>/
    and the elemental_groups.toml table.  Validate per 7.2
    rules 1-12, return the loaded Dataspace.  Raises
    GuidanceDataspaceError on any validation failure
    with the filename and the failed rule cited.
    """

def save_entry(entry: GuidanceEntry, root: Path) -> Path:
    """Emit `entry` as TOML into
    root/staging/<system_type>/ using the deterministic
    hand-formatter (7.5).  Returns the written path.
    Raises if a file with the same `entry_id` already
    exists.
    """

def compute_signature(
    structure:   StructureControl,
    system_type: str,
    group_table: dict[str, str],
) -> Signature:
    """Compute the Signature for a given StructureControl.
    Atom-fraction across the 13 element groups using
    group_table; the lattice_family for crystalline is
    read off the StructureControl's Bravais lattice
    detection.  Raises GuidanceDataspaceError if any
    element symbol is missing from group_table (rule
    enforced at compute time so the failure point names
    the structure, not the dataspace load).
    """

def predict(
    dataspace:           Dataspace,
    query:               Signature,
    basis:               str,
    functional:          str,
    kpoint_integration:  str,
) -> PredictionResult:
    """Run the predictor (7.6) for a given query signature
    within the (basis, functional, kpoint_integration)
    sub-model.  The three settings select the sub-model
    (7.6 step 2) so a prediction never interpolates across
    incompatible settings -- in particular a tetrahedral-
    integration density is never mixed with a Gaussian-
    smeared one.  Always returns a PredictionResult; the
    `is_under_trained` flag plus the `confidence` score
    tell the caller how seriously to take the prediction.
    Never returns None: the caller (DESIGN 6.2.8) must
    decide whether to verify-around the prediction, fall
    back to the wide-grid default (7.9), or refuse to
    proceed.
    """
```

### 7.5 Hand-Formatted TOML Emitter

The emitter is hand-written -- not delegated to a third-
party TOML writer -- for the same reasons as DESIGN 5.5:
bit-deterministic output (so version-control diffs are
meaningful), tight control over float formatting (so
numerical comparisons are unambiguous), and freedom from a
third-party dependency.

**Emitter contract:**

- Floats are written with the format string `"%.16e"`,
  yielding 16 significant digits in scientific notation.
- Integers are written as bare decimals.
- Strings are written in TOML basic-string form
  (double-quoted).  Quotes and backslashes inside strings
  are escaped per TOML spec.
- The key order within a block is fixed (per the field-
  list order in 7.2), so the same in-memory entry always
  produces byte-identical TOML output.
- The top-level block sequence is fixed:
  `[entry.signature]` (with its sub-block
  `[entry.signature.composition_vector]` written as
  multi-line inline-table-like form -- one key per line,
  the 13 group keys in canonical order),
  `[entry.measured]`, `[entry.context]`,
  `[entry.verification]` (when present),
  `[entry.provenance]`.
- Arrays of floats are written one element per line, with
  4 leading spaces of indent and a trailing comma after
  every element (including the last), to make per-element
  diffs minimal.  Arrays of strings or integers stay
  inline.
- A blank line separates top-level blocks; no blank lines
  inside a block.

**Slug derivation for entry filenames** (and `entry_id`):

```
slug = system_type + "-" + short_sha
short_sha = first 6 hex digits of SHA-256 over the bytes
            (flight_id || source_structure || generated_at)
```

Two virtues of putting `system_type` in the slug rather
than chemistry: (1) it reflects the on-disk partition
(`entries/<system_type>/<system_type>-<sha>.toml`), so a
human glancing at a single file path can tell what kind
of system it describes; (2) it removes the variable-
length elements_part of the previous design, so every
slug is exactly the same length (about 20 chars).

The `short_sha` is the collision guard discussed in
ARCH 10.8: two flights harvesting an entry at the same
instant produce different hashes (because either
`flight_id` or `source_structure` will differ), so
their files do not collide.  If by extreme coincidence
they do, `save_entry` raises a hard error (rule 2) and
the harvest script retries with a fresh `generated_at`.

### 7.6 Predictor Algorithm

The predictor answers: "given a target system's feature
vector and the (basis, functional) it will be run under,
predict the converged k-density and tell the caller how
confident the prediction is."

The predictor is **k-nearest-neighbor regression with
inverse-distance weighting**, run in **two stages for
crystalline** systems and as a simple per-bucket
canonical for non-crystalline.  The two-stage split for
crystalline exploits the transferability argument from
7.1: chemistry maps to electronic character (stage 1);
electronic character maps to k-density (stage 2).  Each
stage is a separate k-NN, with its own neighbor set,
distance metric, and variance.

**Step 1 -- partition by system_type.**  The Dataspace
(7.4) is partitioned by system_type at load time.  The
predictor first switches on the query's system_type:

- `crystalline`: run the two-stage regression below.
- `amorphous` / `nanostructure` / `molecular`: return the
  canonical entry for that system_type (typically a
  Gamma-floor density driven by the cell-volume
  convention; see 7.9 for the exact day-1 canonical
  values).  Chemistry plays little role here -- the
  density convention dominates -- so the predictor's
  job collapses to a constant.

The rest of this section describes the crystalline path.

**Step 2 -- sub-model selection by (basis, functional,
kpoint_integration).**
The predictor maintains a sub-model per (basis,
functional, kpoint_integration) triple: the k-NN draws only
on entries whose context matches.  Justification: changing
the basis, the functional, or the Brillouin-zone integration
method can shift the converged k-density and the measured
gap meaningfully, and we do not want
interpolation across them to wash out that signal -- a
density converged under analytic tetrahedral integration is
not interchangeable with one converged under Gaussian
smearing.

If the queried (basis, functional, kpoint_integration)
sub-model has fewer than `k_min = 3` entries, the predictor:

- Falls back to the most-populous sub-model under the
  same functional family (e.g. `(mb, gga-pbe, *)` ->
  `(fb, gga-pbe, *)` if mb is sparse).  This degraded
  fallback ignores basis and integration; it is the
  best-effort path when an exact sub-model is too thin.
- If no functional-family fallback exists, falls back
  to the system_type's overall pool (ignoring context).
- If the overall pool also has fewer than `k_min`
  entries, returns
  `PredictionResult(is_under_trained = True, ...)`.

**Step 3 -- Stage 1, chemistry -> electronic character.**
For each entry `E` in the sub-model, define the stage-1
distance to the query `Q`:

```
d1(Q, E) = sqrt(
    w_comp * || Q.composition_vector
              - E.composition_vector ||^2
  + w_latt * || Q.lattice_onehot
              - E.lattice_onehot ||^2 / 2.0
)
```

Both `Q.composition_vector` and `E.composition_vector`
are 13-vectors summing to 1.0 (per schema rule 4), so the
squared Euclidean distance is a well-defined chemistry
similarity in [0.0, 2.0].  Both `Q.lattice_onehot` and
`E.lattice_onehot` are 6-vectors in canonical Bravais
order (cubic, hex, tet, ortho, mono, tri), with exactly
one entry equal to 1.0 and the others 0.0 -- derived from
the entry's `lattice_family` string at
`compute_signature` time (7.4).  The squared Euclidean
distance between two one-hot vectors is 0.0 if they match
and 2.0 if they differ; the `/2.0` normalizes that term
to the same [0.0, 1.0] dynamic range as the
composition-distance contribution, so the `w_latt`
default of 0.25 reads as "lattice contributes up to 25%
of the composition-term weight on a full mismatch."

**Why one-hot for lattice_family rather than a string-
equality test.**  Operationally equivalent for the
single-feature case, but materially more extensible:
adding a second categorical feature later (space-group
class, defect-host indicator, ...) is just a longer
concatenated vector and one more weight, and swapping
the predictor for a fancier model (learned distance,
random forest) treats the one-hot directly as numpy
features without bespoke preprocessing.

Default weights: `w_comp = 1.0`, `w_latt = 0.25`.  These
make composition the dominant signal and let lattice
family separate polytypes (rutile-TiO2 from anatase-TiO2)
without dominating.  Both are tunable; calibration after
the seed flight may shift them.

Find the `k = 5` nearest neighbors by `d1`.  Stage-1
predictions are inverse-distance-weighted means:

```
weights:      w_i = 1.0 / (d1(Q, E_i) + epsilon)
              normalized so sum(w_i) = 1.0
predicted_gap        = sum(w_i * E_i.measured.gap_ev)
predicted_magnetization =
    sum(w_i * |E_i.measured.total_magnetization|
              / E_i.context.cell_atom_count)
```

with `epsilon = 1e-6` to avoid division by zero on an
exact match.

**Why the intensive magnetization (`|M| / N_atoms`) and not
`spin_polarization`.**  The second character feature is a
proxy for "is this a magnetic metal whose Fermi surface needs
a denser mesh."  imago surfaces the magnetic *moment* (the
iteration file's column 6, always written), never a
spin-polarization fraction, so `measured.spin_polarization` is
structurally 0.0 for every harvested entry -- keying on it
would be keying on a dead feature.  The moment itself is
*extensive* (a primitive cell and its N-fold supercell of the
same magnet report N-fold-different totals while needing the
same k-density), so it is divided by the cell atom count to
make it intensive, and taken in magnitude because the up/down
spin labeling is an arbitrary SCF choice.  v1 limitation: an
antiferromagnet has `M = 0` total yet is locally
spin-polarized, so this feature reads it as non-magnetic
(7.10).

Stage-1 **confidence** is derived from the weighted
variance of the neighbors' gap values:

```
gap_variance = sum(w_i * (E_i.measured.gap_ev
                           - predicted_gap)^2)
gap_spread   = sqrt(gap_variance)
confidence_1 = exp(-gap_spread / sigma_gap_ref)
```

with `sigma_gap_ref = 1.0` eV (the gap range over which
the predictor is "comfortably confident").  This gives
`confidence_1` in (0.0, 1.0]: 1.0 when the neighbors
agree perfectly on gap, decaying as they disagree.

**Step 4 -- Stage 2, electronic character -> k-density.**
For each entry `E` in the same sub-model, define a
stage-2 distance over the predicted electronic character:

```
d2(Q, E) = sqrt(
    w_gap  * (predicted_gap - E.measured.gap_ev)^2
              / sigma_gap^2
  + w_spin * (predicted_magnetization
              - |E.measured.total_magnetization|
                / E.context.cell_atom_count)^2
              / sigma_spin^2
)
```

with `sigma_gap = 1.0` eV and `sigma_spin = 0.5` (Bohr
magnetons per atom).  Note the asymmetry: stage 2's
distance uses the **predicted** character (from stage 1),
not the query's chemistry, because the goal is "find
calculations whose gap-and-magnetization look like what
this query is likely to produce."  Default weights:
`w_gap = 1.0`, `w_spin = 0.5`.

Find the `k = 5` nearest neighbors by `d2`.  Predicted
k-density is the inverse-distance-weighted mean:

```
predicted_kpoint_density =
    sum(w_i * E_i.measured.kpoint_density)
```

Stage-2 **confidence** is derived analogously:

```
kpd_variance = sum(w_i * (E_i.measured.kpoint_density
                           - predicted_kpoint_density)^2)
kpd_spread   = sqrt(kpd_variance)
confidence_2 = exp(-kpd_spread / sigma_kpd_ref)
```

with `sigma_kpd_ref = 50.0` (k-points/Bohr^-3 over
which the predictor is "comfortably confident" about
density).

**Combined confidence.**  The two stages compound:

```
confidence = confidence_1 * confidence_2
```

both in (0.0, 1.0], product also in (0.0, 1.0].

**Returning the result.**  The predictor returns a
`PredictionResult` (7.4) carrying
`predicted_kpoint_density`, `confidence`,
`is_under_trained = False`, the union of the stage-1
and stage-2 neighbors' `entry_id`s (deduplicated), and
the intermediate `predicted_gap` and
`predicted_magnetization` for forensics.

**Tuning knobs and their defaults.**  All of these are
named module-level constants in `guidance_db.py`, so
calibration after the seed flight is a one-file
change:

```
k_min         = 3      # below this many entries, refuse
                      #   the sub-model
k_neighbors   = 5      # neighbors used at each stage
epsilon       = 1e-6   # numerical floor on distance
w_comp        = 1.0    # composition weight in d1
w_latt        = 0.25   # lattice-family weight in d1
w_gap         = 1.0    # gap weight in d2
w_spin        = 0.5    # spin weight in d2
sigma_gap     = 1.0    # gap normalization (eV) in d2
sigma_spin    = 0.5    # spin normalization in d2
sigma_gap_ref = 1.0    # gap-spread -> confidence_1
sigma_kpd_ref = 50.0   # kpd-spread -> confidence_2
```

**Why this shape and not something more sophisticated.**
k-NN with inverse-distance weighting is the simplest
predictor that handles sparse, non-stationary, low-
dimensional data well; produces a natural variance-based
confidence; degrades gracefully (with fewer than `k`
neighbors, predict-then-verify just widens the grid via
low confidence rather than failing); and stays auditable
(every prediction is "the weighted average of these 5
listed neighbors").  Linear regression would assume
smoothness we cannot defend across polytypes; neural
networks would obscure the audit trail and require more
data than the seed flight produces.  Calibration after
the seed flight will tell us whether k-NN's accuracy
floor is acceptable or whether a more sophisticated
model is warranted.

### 7.7 Predict-then-Verify Flight Construction

This subsection covers the bridge from a single prediction
to a concrete kaleidoscope flight.  The flight-builder
helper that lives in `src/scripts/kaleidoscope/` (DESIGN
6.2.8) is what calls into this design rung; the algorithm
below is what it executes.

**The verify search itself is specified in 3.12.**  Choosing
the rungs and dispatching them is no longer a single fixed
density grid: it is the adaptive mesh climb (3.12), which
searches in mesh space and stops when the energy is flat.  A
confident prediction instead dispatches a small *fixed mesh*
grid around the predicted rung in one parallel round (3.12.5);
a cold or under-trained prediction climbs from a low start.
What stays in this subsection is the surrounding flow: computing
the query signature, calling the predictor, selecting the sub-
model, and attaching the per-structure `PredictionRecord` the
harvest recovers later (7.8).  Where the algorithm below
constructs a fixed density grid, read that as the density-grid
special case the climb generalizes -- the predicted density is
still what seeds the search, per 3.12.4.

**Inputs:**

- `target`: a `StructureControl` for the system to converge.
- `options`: a dict of `makeinput` options (everything
  *but* the swept knob).
- `system_type`: one of the four valid values, declared by
  the caller.
- `basis`, `functional`, `kpoint_integration`: the
  (basis, functional, kpoint_integration) sub-model under
  which the flight will run; the triple selects the
  predictor's sub-model (7.6 step 2) and is the same triple
  the per-structure record carries (step 5) and the harvest
  reads back (7.8 step 3f).
- `dataspace`: the loaded `Dataspace` (7.4).
- `verify`: optional bool, default True; False triggers
  trust mode (6.2.1) -- a length-1 grid at the predicted
  point.

**Outputs:**

- A `Flight` of `CalcUnit`s (DESIGN 6.2.1) ready to
  dispatch.
- A `PredictionRecord` (7.4-derived) the harvest hook
  recovers later.

**Algorithm:**

```
1.  query_sig = compute_signature(target, system_type,
                                  dataspace.group_table)

2.  prediction = predict(dataspace, query_sig, basis,
                         functional, kpoint_integration)

3.  if not verify:
        # trust mode (DESIGN 6.2.1).
        grid_values = [prediction.predicted_kpoint_density]
        policy      = "trust_no_verify"

    elif prediction.is_under_trained:
        # the dataspace is too thin for the predictor to
        # trust its own answer -- fall back to the wide-
        # grid default (7.9).
        grid_values = default_wide_kpoint_density_grid()
        policy      = "wide_grid_no_prior"

    else:
        grid_values = build_verification_grid(
                          prediction.predicted_kpoint_density,
                          prediction.confidence,
                      )
        policy = "verify_around_prediction"

4.  Round each grid value to an integer k-density and
    dedupe (so the 6.2.4 tag parses back to exactly the
    swept value; the 7.9 wide-grid defaults are already
    integers, and build_verification_grid's logspace
    floats round here -- a degenerate grid where rounding
    merged two close points collapses):

        kpd_grid = sorted(set(round(v) for v in grid_values))
        units = [
            build_calc_unit(target, options, kpd = kpd_int)
            for kpd_int in kpd_grid
        ]

    Two-name convention worth pinning here:
    - `kpd` is the makeinput options-dict key (matches
      makeinput.py's argparse dest for `-kpd`).  Used
      anywhere the value is passed to makeinput.
    - `kpt-density` is the display name used inside
      the calc-tag tree (per 6.2.4's tag convention)
      and inside Flight.sweep.varied_axes.  Used
      anywhere the axis appears as a directory level
      or as a sweep-axis name humans inspect.
    The flight-builder helper (6.2.8) is the
    translation point between the two names.

5.  prediction_record = PredictionRecord(
        policy                   = policy,
        predicted_kpoint_density =
            prediction.predicted_kpoint_density
                              if prediction is not None else None,
        confidence               = prediction.confidence
                              if prediction is not None else 0.0,
        is_under_trained         = (prediction.is_under_trained
                              if prediction is not None
                              else True),
        neighbor_entry_ids       = prediction.neighbor_entry_ids
                              if prediction is not None else [],
        predicted_gap            = prediction.predicted_gap
                              if prediction is not None else None,
        predicted_magnetization  =
            prediction.predicted_magnetization
                              if prediction is not None else None,
        system_type              = system_type,
        feature_vector           = query_sig,
        basis                    = basis,
        functional               = functional,
        kpoint_integration       = kpoint_integration,
    )

    The last three fields -- the (basis, functional,
    kpoint_integration) sub-model the prediction was made
    under -- are recorded ONLY here, on the per-structure
    record; they are deliberately NOT also copied into the
    flight-level `sweep.fixed_axes` (6.2.9).  This is the
    single home for the sub-model, which both lets a producer
    fold many structures into one combined flight even when
    they do NOT share a sub-model -- each structure's harvest
    reads its own sub-model back from its own record (7.8
    step 3f) -- and avoids the confusion of the same fact
    living in two places.

6.  flight = Flight(
        units = units,
        sweep = SweepRecord(
            varied_axes = ("kpt-density",),
            fixed_axes  = {},
        ),
        ...
    )
    attach_prediction_record(flight, prediction_record)
    The `sweep` field (DESIGN 6.2.1) makes
    serialize_flight emit [flight.sweep], so harvest
    (7.8 step 3a) recovers the varied axis without parsing
    run-dir paths.  `fixed_axes` is left empty: the sub-model
    that used to live here now rides on the per-structure
    record (above), so a single-structure and a combined
    multi-structure flight share one shape and the sub-model
    is never duplicated (6.2.9).  (`fixed_axes` remains a
    general SweepRecord field for any future axis a flight
    genuinely holds constant across every unit; it simply has
    no v1 occupant.)

7.  return flight, prediction_record
```

**The verification-grid widening function.**  Now driven
by the predictor's `confidence` rather than a chemistry-
similarity score.  Same shape as before; the semantic
input is different:

```
def build_verification_grid(center: float,
                            confidence: float) -> list[float]:
    """Return a list of k-density values to sweep around
    `center`, with grid width scaling inversely with
    predictor confidence.
    """
    # Width is the multiplicative span: 1.5 means values
    #   from center/1.5 to center*1.5.
    width    = 1.2 + 1.5 * (1.0 - confidence)
    # Number of points scales similarly.
    n_points = round(3 + 4 * (1.0 - confidence))

    # Logarithmically spaced for symmetric coverage.
    lo, hi = center / width, center * width
    return logspace(lo, hi, n_points)
```

Behavior at the extremes:

- `confidence = 1.0` (perfect match, neighbors agree):
  width = 1.2, 3 points, span [center/1.2, center*1.2].
  Tight verification that the prior still holds.
- `confidence = 0.7` (good match, modest spread):
  width = 1.65, ~4 points.
- `confidence = 0.3` (neighbors disagree significantly):
  width = 2.25, 6 points, span [center/2.25, center*2.25].
  Wide enough that if the prediction was a poor guide,
  the true converged point is still likely in range.

The exact constants (`1.2`, `1.5`, `3`, `4`) are starting
heuristics; calibration after the seed flight may
adjust them.  They are tunable knobs in
`src/scripts/kaleidoscope/`, kept in the one function so
calibration is a one-file change.

**The prediction record** is persisted alongside the
flight (in `flight.toml` as `[flight.predictions.<id>]`,
keyed by structure id so one flight can carry many; 6.2.9)
so the harvest hook (7.8) can recover the predicting
neighbors and the confidence score that drove the grid
choice.  Without it, the harvested
`predictor_confidence` and `predictor_neighbor_ids`
fields would be unrecoverable.

**Dispatching the climb: from a mesh to a run.**  The climb
searches in mesh space (3.12), so the unit it dispatches names an
explicit mesh, not a density.  makeinput already accepts one: the
`scfkp = [a, b, c]` option writes a style-code-1 k-point file
(axial counts, shift, and point operations), and imago resolves its
own symmetry shift and irreducible-wedge reduction from those counts
exactly as it would for a density-selected mesh (2.4).  The
requested axial counts therefore ARE the resolved full mesh -- there
is no density-to-mesh rounding to invert -- which is the whole
reason the climb can search in mesh space (3.12.1).

Two-name convention, mirroring the density path's `kpd` /
`kpt-density` above:

- `scfkp` is the makeinput options-dict key (its argparse dest),
  carrying the three counts wherever the value reaches makeinput.
- `kpt-mesh` is the display name in the calc-tag tree (6.2.4) and in
  `Flight.sweep.varied_axes`.  A unit's swept value renders as the
  single tag component `kpt-mesh-<a>-<b>-<c>` (e.g. `kpt-mesh-4-4-4`)
  and reads back to the count triple by the inverse; the
  hyphen-separated counts stay slug-safe because axial counts are
  always positive integers.

Reading a rung back needs two facts from each completed run's
`result.toml` (6.1.2): `total_energy` is the rung's energy (the
basis the flatness test normalizes to eV per atom, 7.8 step 3c) and
`kpoint_mesh` is the resolved axial counts.  Because an explicit
mesh is honoured exactly, `kpoint_mesh` must equal the requested
mesh; the adapter asserts this, so a makeinput or imago change that
silently altered the mesh is caught rather than mis-recorded.  (It
is the same resolved-mesh line whose companion `RESOLVED_KP_CLASSES`
emit validates the producer's axis-class port, 2.7.)

**The climb dispatcher.**  The climb's dispatcher (3.12.5) is a
thin producer-side adapter over the ordinary dispatch layer,
exposing two calls the climb loop drives (4e.5).  `send(mesh_lists)`
takes `{material: [mesh, ...]}`, builds one CalcUnit per mesh
(below), appends them to the one Flight that spans the whole climb,
runs the driver-side prepare pass on just those new units, and
launches them without waiting (`send_off`, 6.2.3).  `next_rung()`
blocks until the next rung lands (`collect_next`, 6.2.3), reads its
completed unit's `(mesh, total_energy)` into a rung, and returns
`(material, rung)` -- or `(material, FAILED)` for a unit that did
not complete.  Because one Flight spans the climb and its unit list
accretes as rungs are decided, `flight.toml` records every rung
asked for; the dispatch core stays domain-ignorant (Principle 12),
running whatever units it is handed.  A mesh already run is a cache
hit (6.2.5), so re-launching it costs nothing and the climb never
has to track what it has already run.

**Splitting the builder.**  The density-era flight builder (6.2.8;
the algorithm above) does prediction AND grid-laying in one call.
The climb separates the two, because it seeds from the prediction
but lays its own rungs:

- `predict_kpoint_density` runs steps 1-2 and 5 above -- the query
  signature, the predictor call, and the per-structure
  `PredictionRecord` -- and returns the predicted density,
  confidence, under-trained flag, and record.  The producer uses the
  density to seed the climb (3.12.4) and the confidence to pick the
  dispatch mode and the persistence (3.12.6); the record travels to
  the harvest as a plain dict the producer stamps per solid (7.8).
- `build_mesh_unit` builds one explicit-mesh CalcUnit -- the `scfkp`
  option, the `kpt-mesh` tag, and the same cache identity (6.2.1)
  the density units used -- and the dispatcher calls it once per
  mesh as the climb sends it.

The single-call grid builder was the density-era special case the
climb generalizes: its confidence-widened grid becomes the confident
mode's small fixed grid (3.12.5).  The producer now drives the climb,
so that builder is retired; `predict_kpoint_density` and
`build_mesh_unit` are the two pieces that remain.

**A rung that fails to run.**  A unit that does not complete has no
`result.toml`, hence no energy, so the adapter returns only the rungs
that completed.  A still-active material that asked to run a mesh and
did not get it back cannot climb further, so the producer stops it as
NON_CONVERGED with a run-failure reason -- distinct from a ceiling
stop (3.12.3) -- and the round loop moves on.  This keeps the loop
from re-dispatching a failing mesh forever.  It is deliberately not a
retry: recovering a flaky run is the runner's and the custodian's
job, above the domain-ignorant dispatch layer (Principle 12), not the
climb's.

### 7.8 Harvest Pipeline (Staging and Promotion)

The harvest hook turns a finished flight into a staged
guidance entry rich enough to feed the predictor.  It
runs after the verification grid has finished (or as a
separate post-step the user invokes).

This is the *guidance* harvest specifically, and it is
distinct from the producer's own potential harvest (5.7).
A guidance entry's whole content is the claim "for a
structure like this, this k-density is converged," and the
predictor's training target *is* that converged k-density.
Convergence is a statement about a neighborhood -- the
total energy has stopped moving as the mesh is refined --
so it is only established by a grid (the two-sided rule of
step 3c needs at least three points).  This is why the
harvest needs a flight that declared a sweep with a varied
k-density axis.

A single one-off calculation -- a curator who does not want
to sweep variants -- is *not* blocked by this.  Such a run
is built as a length-1 sweep (trust mode, or a pinned
`kpoint_spec` override; 6.2.1 / 5.7); the producer's own
harvest (5.7) still extracts its converged potential for
the initial-potential database, and the guidance harvest
simply does not auto-stage a guidance entry from it (step
3a) -- one point is weaker evidence than a grid.  When the
curator already knows a good k-density and wants it in the
guidance dataspace from a one-off, the manual seed path
(7.9, `source = "manual"`) records it directly, with a
human vouching for the convergence claim the automation
could not establish.

**Inputs:**

- A finished flight's workspace directory.
- The flight's `[flight.predictions.<id>]` tables recovered
  from `flight.toml` (7.7), one per structure.

**The three-source rule (Model 1).**  Every entry field is
filled from exactly one of three on-disk inputs, so the
information flow stays simple and homogeneous:

- **`flight.toml`** -- the *plan*: the unit list, the
  `[flight.sweep]` block (the varied axis the swept value is
  read along), and the `[flight.predictions.<id>]` tables
  (one per structure, each carrying that structure's
  prediction *and* the (basis, functional,
  kpoint_integration) sub-model it ran under; 6.2.9).
  Each grid point's swept k-density is read out of its calc
  tag (`kpt-density-<int>`) via the sweep's ordered
  `varied_axes`; the makeinput `options` are not persisted
  in `flight.toml`, so the calc tag is the on-disk source of
  the swept value.
- **each converged run's `result.toml`** -- the *per-run
  facts* the imago callable API (DESIGN 6.1) exposes:
  - `gap_ev`, `gap_kind` (read off the eigenvalue spectrum;
    TODO C76 for the imago-side wire-up).
  - `total_magnetization` (always written; closed-shell runs
    report 0.0).  `spin_polarization` is NOT surfaced -- the
    iteration file carries the magnetic *moment*, not a
    polarization -- so the entry records `spin_polarization =
    0.0` and the predictor keys its spin character on
    `total_magnetization` (DESIGN 7.6).
  - the SCF total energy (used to pick the converged grid
    point).
  - `scf_threshold` -- the SCF criterion the run converged
    to, recorded in the entry's context.  It is a distinct
    criterion from the grid-flatness `metric_threshold`
    (below): one governs a single SCF run, the other judges
    energy versus k-density.
- **the structure `.skl`** -- the *structural facts*: the
  harvest loads it anyway for `compute_signature`, and the
  same load yields `cell_atom_count` (`num_atoms`) and
  `cell_volume_per_formula_unit` (the cell volume in Bohr^3,
  formula-unit count Z = 1 in v1; curator-facing metadata
  the predictor never reads).

When a per-run quantity is absent (a closed-shell run, an
older imago version), the harvest records 0.0 for the
measured value and falls back to `"unknown"` for an absent
`imago_commit` (non-empty, so the schema's rule-11 check
still passes and the curator can spot it on review).

*Where `imago_commit` comes from.*  It is a recorded fact, not a
measured one, and it reaches `result.toml` because the wingbeat
echoes it there out of the unit's `record` mapping (6.2.2 /
6.2.4).  Reading it beside the measured quantities is what keeps
this harvest on three sources rather than four -- it never opens
the dispatch core's `status.toml`.  The build is deliberately not
part of the cache key (6.2.5) and not part of the claim key
(below); recording it and partitioning on it are different acts,
and only the first is wanted.  Until TODO C84 has the binary
report its own build, the value is what the *producer believed*
it launched, which is worth strictly more than `"unknown"` and
strictly less than the engine's own word; C84 replaces it in
place, in this same field.

**Algorithm** (`guidance_harvest.py`):

```
1.  Load the flight report (DESIGN 6.2.6) and the
    [flight.predictions.<id>] tables from flight.toml
    (one per structure).

2.  Keep only the convergence-sweep runs
    (`kind == "convergence"`, 6.2.9) -- other kinds (e.g.
    "fingerprint" loen runs) share a structure id but
    belong to a different harvester -- then group those
    CalcUnits by id (one group per structure).

3.  For each structure group (let `prediction` be its
    entry in the predictions mapping).  If the structure
    has no `prediction` record, SKIP it: the record is now
    the sole source of both `system_type` (step e) and the
    (basis, functional, kpoint_integration) sub-model (step
    f), so a record-less structure cannot be staged.  A
    flight built by the helper (6.2.8) always carries a
    record per structure; a record-less convergence sweep is
    a hand-built flight outside the predict-then-verify path,
    and guidance entries are earned only along that path
    (7.9 covers the by-hand seed route instead).  Otherwise:
      a. Sort the grid by k-density ascending.  A
         single-point grid (trust mode, or a single-point
         curator override) harvests deliverables but is
         NOT staged as a guidance entry -- one converged
         calc is weaker evidence than a grid (6.2.1) --
         and is skipped here before the convergence test.
      b. For each CalcUnit's run, parse result.toml for
         total_energy, gap_ev, gap_kind,
         total_magnetization, scf_threshold, and
         kpoint_mesh (the resolved axial counts, 6.1.2 /
         PSEUDOCODE 4c.6); read the swept k-density out of
         the CalcUnit's calc tag.

         **DROP a point whose SCF did not converge.**  A run
         that finished is not the same as a run that
         converged, and the two questions are answered in
         different places: the flight entry's status says
         whether the job completed, while `converged` in
         result.toml says whether the SCF reached its own
         fixed point.  A non-converged run finishes normally
         and writes a total energy, so nothing distinguishes
         it downstream -- its energy is simply wherever the
         iteration happened to stop.  Feeding that into a
         flatness test is worse than useless: the test asks
         whether the energy has stopped moving with the mesh,
         and this energy was not finished moving for reasons
         that have nothing to do with the mesh.  It can read
         flat by accident and it can break a genuine plateau.
         Only an EXPLICIT `converged = false` drops a point.
         A result.toml carrying no such field cannot be
         judged, and is kept -- the same side this design
         takes on a missing `gap_ev` (3.12.3), and for the
         same reason: a missing reading must never silently
         discard evidence a real run earned.  Dropping is
         reported, never silent.
      c. Collapse duplicate-mesh rungs, then pick the
         converged grid point.  A requested k-density does
         not map one-to-one onto the mesh imago integrates:
         the density-to-mesh map (3.7) is a step function,
         so a finer density can resolve to a mesh already
         seen.  Two rungs with an equal `kpoint_mesh` are
         the same calculation run twice; their energy delta
         is exactly zero, and the two-sided test below would
         read that manufactured zero as convergence
         (DESIGN 3.11).  So first reduce the density-sorted
         grid to one rung per distinct `kpoint_mesh`,
         keeping the lowest-density member -- the cheapest
         request that reaches that mesh, and the right
         convergence density to record.  Because the mesh is
         monotone in density (3.7), equal meshes occupy a
         contiguous density range, so this simply merges
         neighbours.  Equal meshes give equal energies, so
         nothing is lost; a total-energy disagreement
         between two runs of the same `kpoint_mesh` is not
         averaged away but surfaced as an error, since it
         means the runs were not in fact identical.
         Then pick the converged grid point on the collapsed
         grid: the smallest k-density at which the PER-ATOM
         energy change to both neighbours is below the
         k-point threshold -- |E_i - E_{i+1}| /
         cell_atom_count < metric_threshold AND
         |E_i - E_{i-1}| / cell_atom_count < metric_threshold
         for i in (1, len(collapsed_grid)-1), the deltas
         taken in eV.  Requiring both consecutive-pair
         deltas to be small mitigates a single-grid-point
         numerical fluke, and collapsing first guarantees
         those deltas compare genuinely distinct meshes
         rather than a mesh with itself.  Collapsing can
         shrink the grid below the three points the interior
         test needs; when it does, there is no interior
         point and step (d) applies.  `metric_threshold` is
         the k-point convergence threshold in eV/atom,
         resolved from the solid's
         `kpoint_convergence_threshold` (its own value, else
         the manifest `[harvest]` block, else the built-in
         1 meV/atom = 1e-3 eV/atom default; 5.7) --
         separate from `scf_threshold`, which governs one SCF
         run, not the flatness of energy versus k-density.
      d. If no point satisfies the criterion (energy
         still moving at the top of the grid), log a
         warning, tag the flight with
         `prediction_mismatch = true`, and SKIP this
         structure.  Non-converged sweeps do not earn
         an entry.  The user must widen the grid and
         re-run.
      d'. If the structure reads as a metal, log it and
         SKIP: a metal stages no guidance entry.  See
         below.  TWO independent readings can say so, and
         EITHER is sufficient.  The first is the chosen
         run's own gap (`gap_ev` at or below
         `metal_gap_threshold`, the same test the climb's
         metal short-circuit applies, 3.12.3).  The second
         is the caller's LADDER reading: whether any rung
         it computed came back gapless, which this step
         receives as an argument rather than re-deriving.
         Each caller supplies it from the multi-rung
         evidence it has -- the producer from the climb's
         verdict (3.12.3), this standalone harvest from the
         gaps of every point in its own grid.
         **Why one reading is not enough.**  A metal on a
         discrete mesh shows a small artificial gap whose
         size depends on where the mesh points fall (1.6),
         so a SINGLE rung's reading is close to a coin
         toss: fcc Al reads zero at several meshes and
         0.124 eV at another.  The chosen rung alone is
         therefore weak evidence, and the ladder taken
         whole is strong.  Taking either as sufficient
         means neither reading can be outvoted by a worse
         one, and nothing currently caught stops being
         caught.  The threshold
         rides on this structure's `prediction` record,
         the same channel `kpoint_convergence_threshold`
         uses and for the same reason: it is a manifest
         knob (`[kpoint_climb]`, 5.7) and this harvest is
         a standalone tool pointed at a finished
         workspace, so it never sees a manifest.  The
         producer stamps the resolved value onto the
         record when it builds the flight.  An ABSENT
         `gap_ev` is not metallic: a missing reading must
         not silently suppress an entry a real insulator
         earned (3.12.3 takes the same side).
      e. Compute the structure's signature: system_type
         from this structure's `prediction` record
         (which carries it from 7.7); composition_vector
         and lattice_family via compute_signature().
      f. Build a GuidanceEntry (per the three-source rule):
            - signature: from step (e)
            - measured: gap/magnetization from the chosen
              run's result.toml; kpoint_density = the
              chosen calc tag's k-density
            - context: basis/functional/kpoint_integration
              from this structure's `prediction` record
              (which carries the sub-model it ran under;
              7.7 / 6.2.9), NOT from the flight-level
              fixed_axes, so a combined mixed-sub-model
              flight harvests each structure correctly;
              scf_threshold from result.toml; cell_atom_count
              and cell_volume_per_formula_unit from the
              loaded structure (step e)
            - verification: grid_values,
              grid_energies (the parallel total-energy
              array over the COLLAPSED distinct-mesh grid
              of step c, so the auto-promote rule judges
              flatness on genuinely distinct calculations
              and never re-encounters the duplicate-mesh
              zero the harvest already removed),
              converged_at = chosen k-density,
              metric, and metric_threshold -- the
              resolved kpoint_convergence_threshold,
              read from this structure's `prediction`
              record.  That record is the channel: the
              harvest is a standalone tool pointed at a
              finished workspace (7.8) and never sees the
              manifest, so the producer stamps the
              resolved value onto the record when it
              builds the flight, exactly as it does
              system_type, the sub-model, and the
              `metal_gap_threshold` step 3d' applies;
              predictor_confidence and
              predictor_neighbor_ids from this
              structure's `prediction` record.
            - provenance: flight_id, source_structure,
              imago_commit, curator = "guidance_harvest.py".
      g. Write the entry to
         share/historicalGuidanceDB/staging/<system_type>/
         via save_entry().

4.  Print a one-line summary per structure
    (converged / skipped / staged path).
```

**Two thresholds, not one.**  The grid-flatness
`metric_threshold` is deliberately separate from the SCF's
`scf_threshold`.  A single SCF converges its own iteration
residual to `scf_threshold`; a total energy of order tens of
hartree, though, cannot flatten to that same figure versus
k-density -- 1e-6 hartree is ~1e-8 relative, far below real
k-point sampling noise -- so binding the two lets only
accidentally-flat structures harvest while genuinely slow
ones (their energy still moving at the 1e-4 hartree level)
are reported non-converged even though every SCF converged
cleanly.  The threshold is *per atom* because the database
mixes cells of very different size (2 to 16+ atoms), and a
fixed absolute total-energy tolerance would demand
ever-tighter relative convergence as the cell grows.

The 1 meV/atom default is the textbook bar, arrived at from
below rather than chosen for its familiarity: 3.12.3 sets it as
a floor above the scatter of the ladders the test actually
judges.  A purely local flatness test cannot both reject a
low-density false plateau and converge a genuinely slow
structure with a single threshold: a small high-symmetry cell
can sit on a plateau flat to a few hundredths of a meV/atom yet
a few tenths of a meV/atom above its true asymptote, while a
larger cell only truly flattens at a few tenths of a meV/atom.
Since a seed potential is a starting point that every
downstream run re-converges, the choice is to accept a
modestly loose plateau rather than complicate the detector --
a threshold near 1 meV/atom converges the well-behaved and
the slow structures alike, while a genuinely pathological
sweep (an energy swinging by tens of meV/atom across the
grid) is still correctly left unharvested for the curator.
Sharpening the detector to tell a false plateau from a true
asymptote is a deferred refinement, not a v1 concern.

**Metals stage no guidance entry (a held decision).**  A guidance
entry's entire content is the claim "for a structure like this,
this k-density is converged."  A metal cannot make that claim: its
energy does not converge in k-points at any mesh worth paying for,
which is the whole difficulty, and the climb acknowledges this by
short-circuiting at the first gapless rung and settling there as a
deliberately rough potential (3.12.3).  The rung it settles on is
a stopping point, not a converged density, and an entry recording
it as one would be read by the predictor as evidence -- worse,
disproportionate evidence, since a metal is often the only member
of its lattice family in a young collection and would then
dominate every prediction for that family through the distance
weighting of 7.6.  So the harvest skips it.  The producer's own
potential harvest (5.7) is unaffected: the rough potential is
still extracted, because a rough starting potential is exactly
what that database is for.

This is deliberately the small version of the fix.  The richer
one -- record the metal's gap and its lack of a density claim, and
let the predictor's first stage learn to expect a metal -- is the
natural upgrade once metals are more than an occasional member of
a seed collection, and is held until then (7.10).

**Promotion** (`guidance_promote.py`):

A curator helper.  Four modes of operation:

- *Interactive review* (default).  Lists all files
  under `staging/<system_type>/`; for each, prints the
  signature, measured quantities, verification grid,
  and provenance, and asks the curator to PROMOTE,
  SKIP, or DELETE.  Promoted files move to
  `entries/<system_type>/`.  Skipped files stay in
  staging for later review.  Deleted files are
  removed.  On a claim the collection already holds,
  REPLACE joins that list -- the one way an entry ever
  leaves `entries/`, and only by hand (below).
- *Auto-promote rule* (`--auto-promote`).  Promotes
  every staging file that satisfies an objective
  acceptance test:
  - The converged k-density landed in the middle 60%
    of the verification grid (not at either endpoint).
    A converged-at-endpoint result is suspicious: the
    grid may not have been wide enough.
  - The total-energy spread over the top three grid
    points -- their maximum minus their minimum, read
    from the entry's `grid_energies` array (7.2), which
    is why harvest records it -- is below
    `metric_threshold * 10` (the converged region is
    convincingly flat, not just one delta below
    threshold).  The spread is taken per atom and in
    eV, the basis `metric_threshold` is expressed in;
    because `grid_energies` are stored as raw
    total-cell hartree, the test divides by the cell's
    atom count and converts, the same normalization
    `pick_converged` applies (7.8 step c).  A spread --
    a like-for-like linear quantity -- is used rather
    than a variance, whose energy-squared units would
    not match the linear threshold.  A staging entry
    that lacks `grid_energies` (a hand-written manual
    entry) is never auto-promoted on this criterion; it
    falls to interactive review.
  - `gap_ev` and `gap_kind` are consistent
    (`gap_kind == "none"` iff `gap_ev == 0.0`).
  Files failing the rule stay in staging for the
  curator's review.  In practice this auto-promotes
  ~80% of seed-flight entries with the curator
  reviewing only the ~20% outliers.
- *Batch promote all* (`--all`).  Promotes every
  staging file without checking the rule.  Intended
  for one-off cases where the curator has manually
  reviewed the staging directory and decided the lot
  is good.
- *Dry run* (`--dry-run`).  Lists what would happen
  without moving files.

Promotion is a `mv` operation -- the file's contents
do not change.  This keeps provenance intact across
the staging boundary.

**One record per structure per settings.**  This is the whole
uniqueness rule the collection enforces, and promotion is where it
is applied, because promotion is the only stage that sees both the
incoming entry and the promoted corpus.  The harvest cannot: it
writes one entry per converged non-metal solid (metals stage none,
above) and has no view of what a curator accepted months ago.  Nor
does any existing guard
fire -- a re-run mints a fresh `entry_id` by construction,
since the slug hashes the flight id, structure, and
timestamp (7.5), so the collision refusal in `save_entry`
and `move_to_entries` never sees a collision at all.

Without this check a solid run ten times contributes ten
entries the predictor counts as ten independent
observations.  That is worse than untidy.  With
`neighbor_count = 5` (7.6), five copies of one calculation
fill the entire neighbor set; the weighted variance
collapses to zero and the confidence comes out near 1.0.
A single observation is then delivered as certainty, and
that certainty drives the flight builder into its
narrowest, least skeptical search (3.12.4) -- including
past the crystalline opening floor, which the confident
mode skips on the assumption that a real prediction sits
above it.

*What counts as the same claim.*  Two entries are re-runs
of one another when they agree on

    (system_type, basis, functional, kpoint_integration,
     basename(provenance.source_structure))

Each part earns its place.  The three settings fields are
already the predictor's sub-model partition (7.6): a
`gaussian` and a `gaussian-0.1` run of one solid are
different physics and must both survive.  The structure's
*basename* is used rather than its full path, because the
path records only where the structure cache happened to
sit and that location has moved (ARCHITECTURE 8.1); the
basename is `<reference_id>-<cell>.skl` (5.7), which is
the identity actually wanted, since a `full` and a `prim`
run of one COD entry are genuinely different structures.
The engine build is deliberately *not* in the key.  It is a fact
the report prints so a person can weigh it, not a dimension the
collection is partitioned along -- the same stance the run-reuse
cache takes (6.2.5): recorded, never compared.

*The check is an existence test, not a comparison.*  Either the
collection already holds a record for that claim or it does not.
That is the whole question, and it has two answers:

- **Occupied.**  The promoted entry stands untouched, the staged
  one is retired to `superseded/<system_type>/`, and both are
  printed side by side with their converged meshes, their dates,
  and the builds behind them.  Promotion therefore only ever
  *adds* to `entries/` on its own initiative; an entry a curator
  reviewed stays byte-identical for as long as it lives there.
- **Free.**  The ordinary path; the acceptance rule above decides
  it.

The `converged_mesh` (7.2) appears in that report and is never
tested by a branch.  An earlier draft compared the two meshes and
split the occupied case in three -- agreement retired the
newcomer, disagreement refused to act in any mode, and an absent
mesh (a manual entry, 7.9, carries no verification block and so no
mesh) counted as disagreement.  The split bought nothing.  The
tool's action was the same either way, because it has no verb for
retracting a reviewed entry; all the comparison decided was
whether the newcomer was archived or left in `staging/` to be
re-examined and re-reported by every later pass.  Archiving it
always is simpler and kinder to `staging/`, and the report still
shows the person both meshes -- which is where a disagreement was
going to be resolved in any case (VISION 16).

*The curator gets a verb.*  Interactive review therefore offers
**REPLACE** on an occupied claim, alongside PROMOTE / SKIP /
DELETE: retire the promoted entry to `superseded/` and promote the
newcomer in its place.  This is the only route by which anything
leaves `entries/`, and it exists solely behind a per-record prompt
a person answers by hand.  The standing objection -- a tool that
can retract a reviewed entry can do so by accident -- is an
argument against an *automatic* retraction and does not reach an
explicit one.  Without the verb, the report names a situation the
curator can act on only by moving files themselves, which is a
worse place to leave them than a prompt.

*Every mode applies the existence test, `--all` included.*
Refusing to store one claim twice is a correctness guard, not a
quality judgment, and `--all` waives only the latter -- it means
"I have reviewed these," not "store them however many times they
appear."  What the unattended modes do not offer is REPLACE:
`--all` and `--auto-promote` never retract.

*Within one staging batch nothing special happens*, which is the
point.  Two staged files can share a claim before either is
promoted -- the ordinary shape of a re-run harvested twice.
Promotion adds each entry to its in-memory index of the promoted
corpus as it promotes it, so the second file finds the claim
occupied and takes the branch above.  There is no separate
batch-resolution pass and no tie-break on `generated_at`; an
earlier draft carried both, and both were machinery for saving one
rule from having to apply twice in a row.  One consequence is
worth stating because it reverses an older contract: promotion no
longer judges each staged file in isolation, and `staging/` *is* a
uniqueness namespace.

*One documented property is amended.*  The acceptance rule
is specified above as reading the staged file alone, which
is why harvest records `grid_energies` at all.  The existence
test needs the promoted corpus as well.  The intent of
the original rule survives: what it avoided was depending
on the *flight workspace*, which is large, remote, and
reclaimable (6.2.12).  `entries/` is small, local, and
already the thing being written into.

**Why staging exists.**  An automated harvest is not
the same as scientific endorsement.  Bugs in the
harvest script, a verification grid that converged at
an unphysical artifact (e.g., near a numerical
instability), or a structure that was wrongly
classified by the curator could all produce entries
that should not propagate.  Staging gives the curator
a checkpoint to catch these before they influence
future predictions.  The friction is the point; the
`--auto-promote` rule lets the friction scale to a
500-entry seed flight without overwhelming the
curator.

### 7.9 Bootstrap and Day-1 Behavior

The dataspace starts empty.  Several things must work
gracefully in that state and as the dataspace fills.

**Empty-dataspace prediction.**  `predict(dataspace,
query, basis, functional, kpoint_integration)` over an
empty Dataspace returns
`PredictionResult(is_under_trained = True, ...)`.  The
flight-builder helper (DESIGN 6.2.8) then falls back to
the wide-grid default per 7.7 step 3.  The under-trained
path is unified with the no-sub-model and the sparse-
sub-model paths -- 7.6's step 2 fallback decides under
which conditions `is_under_trained` is set.

**Canonical entries for non-crystalline system_types.**
For amorphous, nanostructure, and molecular system_types,
the dataspace ships with one or two **canonical entries
seeded by hand** at day-1 (`source = "manual"`) so the
predictor can return something useful immediately.
Justification: k-density for these system_types is set
by the cell-volume convention to ~Gamma-only regardless
of chemistry, so a single canonical entry per non-
crystalline system_type captures essentially all the
information the predictor needs.  The canonical entries
are committed to git as part of the day-1 deliverable:

```
share/historicalGuidanceDB/entries/amorphous/
  amorphous-canonical.toml      # kpd = 25.0
share/historicalGuidanceDB/entries/nanostructure/
  nanostructure-canonical.toml  # kpd = 25.0
share/historicalGuidanceDB/entries/molecular/
  molecular-canonical.toml      # kpd = 1.0 (Gamma-only)
```

These manual entries carry empty composition_vector
(all zeros) and empty lattice_family -- the predictor
treats them as "the canonical answer for this
system_type."  Day-1 the predictor's non-crystalline
path simply returns the matching canonical entry
verbatim; future evidence may refine them.

**The wide-grid default** (crystalline only, used when
no usable predictor exists):

```
default_wide_kpoint_density_grid() = [
    25.0, 50.0, 100.0, 150.0, 200.0,
    250.0, 300.0, 400.0,
]
```

Eight points spanning a factor of 16, chosen to bracket
the k-density range commonly seen across published OLCAO
results.  This is deliberately broader than any "verify
around a prediction" grid: with no usable predictor, the
flight has to find the converged point unaided.  The
list lives in the flight-builder helper, not in the
dataspace itself (an empty crystalline subtree means no
dataspace content to consult).

**On the chicken-and-egg with Principle 11.**  Hardcoding
the wide-grid default is in mild tension with Principle
11 ("scripts must never silently encode 'experience' as
hardcoded constants").  The justification is that this
list is the *seed* the dataspace starts from, not a knob
meant to encode operating experience: by definition it
cannot itself live in the dataspace when the dataspace
is what is empty.  The list is documented here, kept
short and inspectable, and is *not* updated by
harvested entries.  Once the dataspace's crystalline
subtree holds even a few entries the predictor can use,
the wide-grid path becomes the rare under-trained
fallback rather than the dominant code path -- and the
moment a curator finds the bracket inadequate they can
edit the list explicitly with full audit trail.

**Non-convergence at the top of the grid -- failure mode
and recovery.**  Both the wide-grid default and the
verify-around-prediction grid can fail to converge within
their swept bounds.  Two distinct shapes:

- *Wide-grid default fails to converge.*  The candidate
  system requires a k-density above 400.0.  Diagnostic:
  the energy is still moving between the top two grid
  points.  The harvest hook (7.8) logs a warning, tags
  the flight with `prediction_mismatch = true`, and
  SKIPs the structure -- no entry is staged.  The user
  re-runs with a manually-extended grid (e.g., adds
  `kpoint_density = 600.0` to the flight builder's
  options), the second flight converges, and the
  staged entry then carries the higher value as the
  canonical k-density for that signature.  No automatic
  retry is built in for v1: silent re-dispatch with
  widened bounds would couple kaleidoscope to a notion
  of "still exploring" that Principles 9 and 12
  deliberately avoid.
- *Verify-around-prediction fails to converge.*  The
  prediction was wrong enough that the converged point
  fell outside the widened grid (7.7's
  `build_verification_grid`).  Same diagnostic: energy
  still moving at one end.  Same recovery: harvest hook
  SKIPs and tags `prediction_mismatch = true`.  Many
  such mismatches against the same neighbor set (the
  predictor keeps pointing at neighbors whose value is
  wrong for the queries that follow) signal that one or
  more of those neighbors is misleading and may warrant
  manual attention (delete-and-re-seed) on review.

The principle: **kaleidoscope dispatches once per
CalcUnit and reports.**  Multi-attempt convergence-finding
loops live in Python on the client side, not inside
kaleidoscope.  A researcher (or future tier-3 custom
wingbeat) wraps the dispatch in a re-run loop when needed;
the core stays single-shot.

**The seed flight (TODO C75).**  The first useful
entries for the crystalline subtree come from a
deliberate stratified seed run: ~150-250 calculations
spanning element-group pairs and common stoichiometry
patterns (binary AB, A2B, ABO3 perovskite, etc.) so the
predictor has broad chemistry coverage from day-2 on.
The seed flight uses the wide-grid default per
structure, runs through kaleidoscope, and feeds into the
`--auto-promote` rule of `guidance_promote.py` (7.8)
which lets the curator review only the ~20% outliers
rather than all 250.  Once the seed lands, the C48.3
producer (the first major consumer) sees confident
predictions for most reference solids it converges and
contributes its own entries on top.

**Manual seeding.**  Curators may write entries by hand
(`source = "manual"`) at any point: a researcher who has
converged TiO2-rutile in past work may seed it directly.
Manual entries are subject to the same schema validation
as harvested entries.  They are written directly to
`entries/<system_type>/`, skipping the staging step.

**Schema-version migration.**  When the schema bumps to
v2, `guidance_migrate.py` reads every v1 entry, applies
the v1 -> v2 transformation, and writes the v2 form back
in place.  Old entries are not discarded.  Parallel to
the DESIGN 5.7 build discipline.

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

