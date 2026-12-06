### 5.7 Build Pipeline Algorithm

**Purpose of `build_initial_potentials.py`.**  This
is the script that **produces** the augmented
per-element database files
(`share/atomicPDB/<elem>/s_gaussian_pot.toml`).  It
takes a curated set of reference solids as input,
**delegates each solid's SCF run to kaleidoscope**
(section 6.2) as a small *predict-then-verify*
flight, harvests the converged potential at each
named atom site, and writes the results into
per-element database files via
`initial_potential_db.save()`.  It is the
**producer** half of the library / producer /
consumer split documented in 5.4, and a *client* of
kaleidoscope in the sense of ARCHITECTURE 9.7: it
decides *what* to compute, while kaleidoscope owns
*running*, *caching*, and *tracking* the batch.

**The curation manifest -- what it is, what it
contains, why.**  The pipeline's primary input is
a human-readable **curation manifest**.  It
declares *which solids, under which labels, with
which SCF settings*.  A build may take more than
one manifest -- each is a batch of reference
solids, and the curated set is their union (the
database grows incrementally, 5.2.3) -- so no
single file need ever list every solid.  A
manifest's job is threefold:

1. **Declare the curation set.**  The manifest
   *is* the curation strategy made explicit.
   Adding a reference solid means adding a
   manifest entry and running the producer;
   reviewing the curation set means reading the
   manifest(s).  (Removing a solid from the
   database is a deferred capability, 5.2.3 --
   dropping its manifest entry stops re-adding
   it but does not retract what it already
   contributed.)
2. **Tell the pipeline what to harvest.**  The
   harvest is automatic -- one representative per
   distinct environment (5.2.2, 5.2.3) -- so the
   manifest need not enumerate atom sites.  An
   entry, when present, only *annotates* an
   auto-discovered environment (its default tag,
   its description, or a pinned representative).
3. **Record the SCF settings used.**  k-points,
   convergence threshold, etc., recorded into
   the provenance fields of 5.2 so every
   database entry carries the conditions of its
   reference run.

VISION Principle 5 ("the database must be
regeneratable from the curated set, not a
hand-edited artifact") rules out hardcoding the
curation set inside the pipeline script and rules
out folder-of-files conventions that lose
metadata.  The manifest is the smallest piece of
structured data that closes the gap: every
curation choice captured in version-controlled
files alongside the structure files they point
at, so growing the database stays a scripted
operation on (manifests, structure files, Imago
build), not a hand-edit.  (An *exact* wholesale
rebuild from those inputs is a deferred
capability, 5.2.3; the leaner build grows the
database in place and treats the database file
itself as the artifact to keep.)

The producer grows the database with an *idempotent*
insert-or-skip (5.2.3): it loads each affected element
file that already exists (seeding a fresh `"isolated"`
baseline from the current `pot1`/`coeff1` only when no
file is there yet), harvests this run's solids, appends
the environments new to the file, and skips those already
present.  Re-running an unchanged manifest therefore moves
nothing, and a manifest of new solids folds in only their
new environments -- so the build is safe to repeat and
safe to extend, one batch at a time, without any count
drifting.  What it does *not* do is reconcile a duplicate
(the first representative stands) or retract a solid; a
statistical merge across duplicates, removal, and an exact
wholesale rebuild are the deferred upgrade of 5.2.3.

**What it contains** (per the schema sketched
below): a database-wide `[characterization]`
recipe (the fingerprint sub_specs, 5.2 rule 11);
per-solid fields the SCF run needs
(`structure_path`, `kpoint_spec`,
`scf_threshold`) plus a stable `reference_id` and
an optional `source_description`; and optional
per-entry customizations (`default`, `description`,
`label`, or a pinning `atom_site`) that annotate
auto-discovered environments -- the harvest takes
one representative per environment (5.2.2) and
needs no enumerated sites.

**What it deliberately omits**: the numerical
potentials themselves (those are SCF outputs);
iteration counts and convergence metrics (those go
in `share/curation/run_log.toml`); any executable
logic.  The manifest is data driving a script,
not behavior.

**Build analogy.**  The manifest is the **build
configuration** for the database.  The structure
files are the source.  The Imago build is the
toolchain.  `build_initial_potentials.py` is the
build script.  The augmented database is the
compiled output.  Same role `pyproject.toml`
plays for a Python package, or a Makefile plays
for a binary.

The script's module-level docstring must carry
this purpose, manifest rationale, and build
analogy explicitly so future students reading the
source can build the mental model from the file
itself.

**Where the schema lives, and how a manifest is
authored.**  The manifest schema -- the dataclasses
a parsed manifest becomes, the strict reader
`load_manifest_v2`, the relaxed structure-only
reader `load_structure_sources`, and the writer
`format_manifest` -- lives in its own neutral leaf
library, `curation_manifest.py`, so the producer and
the authoring tools share one definition: the
producer imports it to *run* a manifest, while
`cod_fish.py` and `expand_manifest.py` import it to
*write* one (and to source the default recipe and run
settings), and the library itself depends only on the
lower libraries it validates against
(`initial_potential_db`, `guidance_db`).  A curator
does not hand-write a complete manifest from nothing:
`cod_fish.py` discovers and pins structures from COD
and, by default, prints a *complete, runnable*
manifest -- a `schema_version` header, the shared
`[characterization]` recipe and `[defaults]` run
settings (their values taken from the shared library,
not hardcoded in cod_fish), and one
`[[reference_solid]]` stub per structure, each with a
`reference_id` auto-derived from the CIF metadata
(`<formula>_<symbol>_<number>_<year>`).  Its
`--sketch-only` mode instead prints the bare stubs
(no recipe, no defaults), for the cases that still
want `expand_manifest.py`: a manifest of local
(non-COD) structures, a non-default recipe, or
interactive per-structure customization.
`expand_manifest.py` reads such a sketch -- from a
file, or from standard input when none is named -- and
fills in the `[characterization]` recipe and the
`[defaults]` run settings (the same shared-library
values); entry customizations are optional, added
interactively or left for the curator to write by
hand.  Each sketch stub also carries discovery hints
cod_fish read from the CIF.  The composition
(``elements``) is a non-schema hint the producer
ignores and the finished manifest omits; the
``source_description`` is persisted as a
`reference_solid` field, from which the harvest
composes each environment's description (5.2.1).  The
writer emits human-readable TOML -- shortest
round-trippable floats, inline `sub_spec` tables in
their authored order, `label` only when present and
`preferred` only when true -- and its output
round-trips through `load_manifest_v2`.

**Reproducibility (layered).**
`build_initial_potentials.py` reproducibility is
layered, with each layer's guarantee matched to what
the inputs can actually support:

- **Emitter determinism (bit-level, strict).**  The
  TOML emitter (5.5) writes byte-identical bytes for
  a fixed in-memory `ElementDatabase`.  Formatting,
  key order, and numeric printing never themselves
  introduce diff churn.
- **Pipeline numerical output (precision-level,
  loose).**  Given the same manifest, same `pot1` /
  `coeff1` files, and same Imago build, the
  pipeline's numerical outputs (`coefficients`,
  `alphas`, `num_gaussians`, `alpha_min`,
  `alpha_max`) should agree across runs at the
  precision the SCF / Gaussian-fit chain can reach.
  Bit-identity is not promised: floating-point
  accumulation order, threading, and external
  library versions can shift the last few bits.
  Development changes to the SCF or fit code that
  legitimately produce better-converged potentials
  are expected and welcome -- the database is a
  build artifact the producer grows, not an
  archival hand-curated table.
- **Provenance metadata (free).**  Timestamps,
  commits, and similar fields refresh on every run
  and are exempt from any reproducibility
  guarantee.

**Inputs:**

- A curation manifest (TOML; schema v2 specified below).  Default
  location is `share/atomicBDB/manifest.toml`; alternate via the
  `--manifest` flag.
- The historical guidance dataspace (`share/historicalGuidanceDB/`,
  DESIGN 7).  Consulted per reference solid to predict the
  converged k-point density and to size the verification grid
  around that prediction.  When the dataspace cannot predict for a
  solid (too few neighbors), the producer falls back to the wide
  default grid defined in the flight builder (DESIGN 6.2.8).
- The existing `share/atomicPDB/` tree -- the `pot1` and `coeff1`
  files (read when refreshing each element's `"isolated"` baseline
  entry) and any existing `s_gaussian_pot.toml` (loaded so the
  build grows it incrementally rather than replacing it, 5.2.3).
- An Imago build location.  The producer does not invoke it
  directly; kaleidoscope drives it through the wingbeat seam when
  dispatching the verification flights (and the follow-on
  `imago.py -loen -scf no` runs for Fortran-side fingerprint
  matchers).
- Network access to the Crystallography Open Database (COD).  Used
  only by the structure-materialization step (below) for
  `[[reference_solid]]` entries that declare a `cod_id`, to fetch
  the pinned revision once to a local file.  `structure_path`
  entries need no network.

**Manifest schema (version 2).**

The manifest is TOML.  Schema v2 adds two fields per
`[[reference_solid.entry]]`: a required `default`
boolean (which entry becomes the database file's
default-tagged entry per per-element-database rule 7),
and an optional list of `[[reference_solid.entry.fingerprint]]`
records declaring which fingerprints to harvest
during the reference run.  The Phase-1 v1 manifest is
not loaded by the v2 reader; curators must add the
`default` tag explicitly during the bump.

```toml
schema_version = 2

# The characterization recipe is a database-wide constant: one
# preferred sub_spec per method, applied to every harvested
# environment (5.2 rule 11).  Declared once here, never repeated
# on an entry.
[characterization]
  [[characterization.fingerprint]]
  method   = "bispectrum"
  sub_spec = { twoj1 = 8, twoj2 = 8 }
  [[characterization.fingerprint]]
  method   = "reduce"
  sub_spec = { level = 2, thick = 0.5, cutoff = 5.0,
               tolerance = 0.05 }

# The run settings shared by every reference solid -- declared
# once here and inherited by each [[reference_solid]] that does
# not override them (validation rule 2).
[defaults]
kpoint_spec        = { density = 60.0, shift = [0.0, 0.0, 0.0] }
scf_threshold      = 1.0e-6
basis              = "fb"
functional         = "wigner"
kpoint_integration = "linear-tetrahedral"

# Harvest settings shared by every reference solid.  Unlike the
# [defaults] run settings above, these do not feed any single
# calculation -- they govern how the finished runs are read back
# into the database.  Optional block: a solid inherits these when
# it does not name its own, and an omitted setting falls back to
# the producer's built-in value (validation rule 2).
[harvest]
kpoint_convergence_threshold = 1.0e-3   # eV/atom; 1 meV/atom

[[reference_solid]]
reference_id          = "au_fcc"
system_type           = "crystalline"
# Exactly one of (cod_id, cod_revision) or structure_path is set
# per [[reference_solid]] (validation rule 4 below).
cod_id                = 9008463
cod_revision          = "2023-04-12"
# structure_path      = "au_fcc.skel"     # alternative form
# Run settings inherit from [defaults]; name any of kpoint_spec /
# scf_threshold / basis / functional / kpoint_integration here
# only to override this one solid's value.
source_description    = "Au in fcc bulk (Fm-3m), COD 9008463."

  # Entries are OPTIONAL customizations on the auto-harvested
  # environments, not the harvest list.  This one designates the
  # element default and gives a hand-written description; an
  # environment no entry mentions is still harvested, taking
  # default = false and an auto-composed description.
  [[reference_solid.entry]]
  element     = "Au"          # optional; cross-checked at harvest
  atom_site   = 1             # optional handle: a representative
                              #   atom of the target environment
  label       = "default_solid"
  default     = true
  description = "Au in fcc bulk (Fm-3m)."

    # A per-entry fingerprint is a RARE override: an extra,
    # non-preferred sub_spec to harvest for this environment
    # alongside the database-wide preferred ones above.  The
    # common entry carries none.
    [[reference_solid.entry.fingerprint]]
    method   = "bispectrum"
    sub_spec = { twoj1 = 6, twoj2 = 4 }

[[reference_solid]]
# ... another solid ...
```

**Per-solid fields.**  The five run settings -- `kpoint_spec`,
`scf_threshold`, `basis`, `functional`, `kpoint_integration` --
may be given per solid or omitted to inherit the `[defaults]`
block (below); each must be *resolvable* one way or the other
(rule 2).  The one harvest setting,
`kpoint_convergence_threshold`, may likewise be given per solid
or omitted to inherit the `[harvest]` block -- but it carries a
built-in default, so unlike the run settings it need not be
resolvable from the manifest at all.  The rest are per solid.

- `reference_id` (string): stable, human-readable identifier for
  the reference solid.  Used as the kaleidoscope flight/run stable
  id (DESIGN 6.2.4) and as the filename stem of the materialized
  local structure; must match `[A-Za-z0-9_-]+` and be unique
  across the manifest.
- `system_type` (string): one of `"crystalline"`, `"amorphous"`,
  `"nanostructure"`, `"molecular"`.  Required field: the producer
  must declare this so the guidance-dataspace predictor (DESIGN
  7) can switch to the correct sub-model when called with the
  reference solid's feature vector.  The bulk of curation
  entries are crystalline (the canonical reference-solid case);
  amorphous and molecular references are rare in this manifest
  but supported for completeness.
- `source_description` (string, optional): a one-line, structure-
  level description of the reference solid, persisted from the
  hint cod_fish reads from the CIF.  The harvest composes each
  environment's auto-description from it, qualified by the species
  and site it discovers (5.2.1); a curator entry customization can still
  replace any environment's description by hand.
- `cod_id` (positive integer, optional iff `structure_path` is
  set): Crystallography Open Database entry ID.  The
  structure-materialization step fetches the structure once, at
  the pinned `cod_revision`, to a local file before the solid's
  flight is dispatched.
- `cod_revision` (non-empty string, required iff `cod_id` is set):
  pinned COD revision token (an ISO date or COD-supplied revision
  identifier).  Pinning keeps the build deterministic against
  upstream COD edits: re-running months later fetches the same
  bytes by construction.
- `structure_path` (string, optional iff `cod_id` is set):
  relative path under the manifest's directory.  Hand-authored
  escape hatch for materials not in COD (a new polymorph, a
  hypothetical structure, an unpublished result).
- `kpoint_spec` (inline table): k-point mesh specification using
  Imago's k-point style code 2 (minimum-density mode; see
  `src/imago/kpoints.f90:60-67`).  Fields:
    - `density` (real, units Bohr^-3): `minKPointDensity`, the
      minimum number of k-points per unit reciprocal-space
      volume.  Imago picks the per-axis counts needed to meet
      this density given the lattice.  Style 2 over style 1
      (explicit axial counts) because style 2 stays correct when
      the lattice is tweaked; explicit counts would silently
      under- or over-sample.
    - `shift` (array of three reals): fractional shift along the
      a, b, c reciprocal axes.
- `scf_threshold` (real): SCF convergence threshold for
  the reference run.  Recorded in provenance.
- `basis` (string): the basis set the reference SCF run uses --
  one of `"mb"` (minimal), `"fb"` (full), `"eb"` (extended).
  The initial-potential producer uses the full basis (`"fb"`)
  for reference-quality potentials.  Together with `functional`
  and `kpoint_integration` it selects the guidance predictor's
  sub-model (DESIGN 7.6) and is recorded on the produced
  guidance entry's context.  At present the basis differs from
  `functional` and `kpoint_integration` in *where* it takes
  effect: it is not currently a makeinput setting -- makeinput
  writes all three basis sets into `imago.dat` and the basis is
  chosen at the imago run itself (`scf_basis`, coded `fb -> 2`).
  This may change: a future makeinput could own the basis
  selection directly.  The seam does not depend on the present
  arrangement -- the producer translates each manifest field
  into the tools' own settings and the wingbeat routes each to
  whichever tool recognises it (6.2.10), so the basis can move
  to makeinput later without reworking the seam.
- `functional` (string): the exchange-correlation functional
  token.  `"wigner"` is the Imago default (the Wigner
  interpolation method, makeinput `-xccode` 100).  A predictor
  sub-model selector: a prediction never mixes data converged
  under different functionals.
- `kpoint_integration` (string): the Brillouin-zone integration
  method, as a sub-model-selecting token.
  `"linear-tetrahedral"` (the producer's default; makeinput
  `-scfkpint` 1, the linear analytic tetrahedron) is
  parameter-free, while a Gaussian-smeared method carries its
  smearing width in the token (e.g. `"gaussian-0.1"`, makeinput
  `-scfkpint` 0).  The producer maps this token to makeinput's
  integer integration code and, when the token names a width,
  forwards that width as makeinput's thermal smearing sigma (the
  `-thermsmear` option, written into `THERMAL_SMEARING_SIGMA`, in
  eV).  A bare `"gaussian"` names no width, so makeinput keeps its
  rc-sourced default (no smearing).

  **The tetrahedron method is this path's default, and the reason
  is metals.**  The producer cannot know whether a reference solid
  is a metal before it runs one: that is what the k-point ladder
  discovers, and often not until several rungs up.  So the
  integration scheme has to be chosen while the answer is still
  unknown, which means choosing the one that is safe under both
  outcomes rather than the one that suits the commoner case.

  Unsmeared Gaussian integration assigns each state to the
  occupied set or the empty set by where its eigenvalue falls
  relative to the Fermi level, one mesh point at a time.  In a
  metal the Fermi level cuts through a partly filled band, so a
  small refinement of the mesh can move a state across it and
  change the total energy by a full state's worth.  Refining the
  mesh therefore does not settle the energy smoothly; it rattles
  it, and the rattle does not shrink in proportion to the mesh
  spacing.  That is the mechanism behind the noise floor the
  convergence threshold has to sit above (3.12.3).  The
  tetrahedron method instead interpolates the bands linearly
  between mesh points and integrates over the occupied volume, so
  the occupied fraction of a tetrahedron straddling the Fermi
  level varies continuously as the mesh moves, and the Blochl
  correction removes the leading curvature error of that linear
  interpolation (1.6).

  **The choice costs an insulator nothing.**  Where a real gap
  sits at the Fermi level every tetrahedron is wholly occupied or
  wholly empty, the Blochl weights reduce to one quarter per
  corner, summing over the tetrahedra that share a k-point returns
  the uniform mesh weight, and the tetrahedron method reproduces
  the Gaussian answer exactly.  This is measured, not argued:
  `si_fd-3m_227_2001` at mesh 6-6-6 returns the same total energy
  under both schemes.  So the default is not a trade -- it is free
  where it does not matter and load-bearing where it does, which
  is what lets it be set before the metal question is answered.

  **The default belongs to the ground state, not to every
  calculation.**  A core-level spectroscopy run (XANES/ELNES)
  names `"gaussian"` and gets it: `populateLAT` stops with a
  message naming Gaussian integration as the supported path,
  because the core-hole correction is written against the flat
  sorted occupation array and its band arithmetic does not carry
  over to the `(band, kpoint, spin)` array unexamined.  A wrong
  correction there misplaces exactly one electron, which presents
  as a convergence problem and is never traced back.  That
  refusal is deliberate and is tracked with the rest of the
  occupation work; it does not qualify the ground-state default,
  it scopes it.
- `cell` (string): which cell the reference run computes in --
  `"prim"` (the primitive reduction of the structure's space
  group, the default) or `"full"` (its conventional cell).  It
  becomes the
  `full` / `prim` token in the materialized `imago.skl`, which
  `structure_control` reads to decide whether to reduce; the
  reduction is performed by the space-group operations already
  in hand, not by re-deriving symmetry, and runs one way only
  (`full -> prim`, since the atoms a full cell adds come from
  those operations).

  This setting changes **cost, not physics**.  The harvested
  quantity is a per-species, per-environment potential, and a
  fingerprint is a local descriptor evaluated under periodic
  boundary conditions, so both are cell-invariant: the same
  structure yields the same entries either way.  What changes is
  the size of the problem.  A primitive cell of an n-fold centred
  lattice holds n times fewer atoms and, at a fixed k-point
  density, takes n times more k-points.

  **The primitive cell is the default, on measured evidence.**  A
  scaling argument suggests the saving should be large -- both
  dominant cost terms carry atom count cubed against one factor
  of k-point count, so `1/n^2`, or sixteen-fold for an F-centred
  cubic cell.  The measurement does not bear that out: at these
  system sizes the cubic term does not dominate, and the same
  structure converged in both cells costs

      diamond Si (8 atoms -> 2)   5.1 s -> 2.7 s   1.9x
      Si III BC8 (16 atoms -> 8)  43.6 s -> 22.8 s  1.9x

  at its converged mesh.  So the honest figure is about **twice**,
  not sixteen times, and it should improve for larger cells where
  the cubic term does begin to tell.  Across a whole seeding
  campaign the advantage is smaller again -- about 1.33x -- because
  the primitive cell's larger reciprocal cell makes the mesh climb
  walk further before the energy flattens (eleven rungs against
  seven for diamond).  The campaign figure is the pessimistic one:
  a climb is a one-time cost per material, while a production run
  reads its k-point density from the guidance dataspace and pays
  only the single converged calculation.

  Two independent checks say the choice costs nothing in
  correctness.  Converged energies agree to **0.002 meV/atom** on
  every insulator tested (0.8 meV/atom on the one metal, which
  settles at a deliberately rough mesh anyway).  And the axis
  classes the climb depends on -- which reciprocal axes must share
  a k-point count -- agree between this design's Python port and
  imago's own runtime computation for every cell and centring
  tested, including the case where the reduction genuinely changes
  them: a C-centred orthorhombic cell has three independent axes
  conventionally and only two primitively, because its primitive
  vectors `(a +/- b)/2` have equal length.  That is the conjugation
  of 2.7 being exercised and confirmed, not merely unexercised and
  assumed.

  Two consequences follow from *cost, not physics*.  First,
  `cell` is **not** a predictor sub-model selector, unlike
  `basis` / `functional` / `kpoint_integration`: a prediction may
  freely mix entries converged in either cell, because the
  quantity being predicted -- a k-point *density*, defined per
  unit reciprocal volume (3.7) -- is itself cell-invariant.
  Second, the `converged_mesh` an entry records is **not**
  invariant: it counts points along that cell's own reciprocal
  axes, so a `prim` mesh and a `full` mesh are not comparable as
  bare triples and must be read against the cell that produced
  them.

  `cell` governs only structures the producer *materializes*.  A
  curator-supplied `structure_path` skeleton already carries its
  own `full` / `prim` token, and that token stands: the producer
  writes a curator's file, never rewrites it.

  Alone among the run settings, `cell` is **exempt from the
  resolvability rule** (rule 2) and carries a built-in default of
  `"full"`.  The rule exists so that nothing the producer
  *emits* rides on an implicit default (VISION Principle 11), and
  the other five are each recorded on the entries a run produces
  -- they select the predictor's sub-model, or they land in
  provenance.  `cell` is recorded nowhere: it selects no
  sub-model, and no harvested value depends on it.  A manifest
  that never mentions a cell is therefore not leaving a
  provenance gap, only accepting the conventional cell.

  That exemption has a precise expiry.  The moment `cell` is
  recorded on an entry -- the natural next step, since a database
  otherwise cannot say which cell produced a given potential --
  it becomes emitted knowledge, Principle 11 applies in full, and
  it must join the other five as a required, resolvable setting.
  Because recording it also adds a required provenance field,
  that change is a schema version bump (5.2.5) carrying an
  honestly derivable migration: every file written before the
  default moved to `"prim"` was produced from a conventional
  cell, so the missing field fills with `"full"`.

  Moving the default gives recording it a concrete purpose, though
  a narrower one than it might first appear.  **It does not affect
  dedup, and must never be allowed to.**  The dedup keys on the
  preferred bispectrum descriptor (5.2.3), which the engine
  computes from a periodic neighbour list at seven significant
  figures and which is identical in both cells -- measured, not
  assumed -- so two harvests of one environment in different cells
  collapse to one entry exactly as they should.  Were `cell` ever
  folded into the dedup or the match, it would manufacture
  distinctions the physics does not have: the same environment
  stored twice because a curator drew a different cell, inflating
  the database with redundancy and teaching a learned predictor
  (5.2.4) that cell choice is a feature of an environment.  It is
  not.  `cell` belongs beside `commit` and `generated_at` -- it
  says where a number came from, never what the number means.

  What it does buy is **reconstruction**.  The Imago provenance
  fields exist so the originating SCF can be identified and re-run
  on demand, and the cell is now part of what defines that run: it
  fixes the atom count, and through the reciprocal cell the mesh
  the climb converges on.  Given a database entry and no recorded
  cell, that run cannot be reproduced.  The same fact serves the
  resource-and-cost dataspace (section 8), whose size signature is
  built on `atom_count` and `secular_dimension` -- both halved or
  doubled by this one setting, so a cost model fitted across mixed
  cells without knowing which would be fitting the cell choice as
  noise.

The one *harvest* setting a solid may carry is not a run setting
and resolves against the `[harvest]` block, not `[defaults]`:

- `kpoint_convergence_threshold` (real, units eV/atom): the
  per-atom energy-flatness tolerance the solid's k-point-density
  ladder must reach before its converged rung is harvested
  (DESIGN 7.8).  Given per solid to override just that solid's
  value, else inherited from the top-level `[harvest]` block,
  else the producer's built-in default of 1e-3 (1 meV/atom).
  It never enters a calculation -- it is consulted only when the
  finished runs are read back -- and the resolved value is
  recorded on each guidance entry the solid contributes.

The adaptive mesh climb's tuning knobs (3.12.6) live in an
optional `[harvest.kpoint_climb]` sub-table.  Unlike
`kpoint_convergence_threshold`, they are **database-wide** -- they
tune how the whole seed campaign searches, not one solid's physics
-- so they resolve `[harvest.kpoint_climb]` -> built-in default,
with no per-solid override.  Each knob is optional; an omitted one
takes the producer's provisional default (3.12.6), so a manifest
that names neither the sub-table nor any knob searches with the
built-in policy.  The knobs are:

- `max_count` (positive int): the fixed per-axis count ceiling the
  climb never exceeds, the backstop that guarantees termination
  when the energy never quite goes flat (3.12.3).
- `confidence_high` (real, [0,1]): the predictor-confidence at or
  above which a prediction is trusted enough to dispatch a small
  fixed mesh grid in one round rather than climb (3.12.5).
- `grid_width` (int >= 0): how many rungs to each side of the
  predicted rung the confident mode's fixed grid spans (3.12.5).
- `start_offset_moderate`, `start_offset_cold` (int >= 0): how
  many rungs below the predicted seed the climb mode begins -- the
  moderate offset for a low-confidence prediction, the larger cold
  offset for an under-trained one, since a weaker guide starts
  lower (3.12.4).
- `flat_needed_confident`, `flat_needed_cold` (positive int): how
  many consecutive flat interior rungs the stop test must see
  before it accepts convergence -- one when confident, two when
  cold, so a single lucky flat step cannot end a cold climb early
  (3.12.3).
- `max_stride` (positive int): the cap on the bracket phase's
  geometric stride growth, which keeps the interval a refine must
  then fill short (3.12.3).
- `climb_shape` (one of `bracket-refine`, `unit-step`): which
  search the low and under-trained cases run -- the bracket-then-
  refine climb by default, or the fine unit-step walk when a
  curator pins the most conservative reading (3.12.3 / 3.12.5).
- `stride_flatness_multiple` (real >= 1): the multiple by which
  the bracket phase's flatness threshold is looser than the
  convergence threshold, setting how eagerly a nearly-settled
  stride is bracketed and so how much top-end overshoot is shaved
  (3.12.3).
- `metal_gap_threshold` (real, eV): the band-gap value below
  which a rung is read as gapless, so the climb declares the
  material a metal and settles at once on a rough, floor-level
  mesh; low enough that no real insulator crosses it, high enough
  to catch a true metal's near-zero gap (3.12.3).  Applies to
  every climb shape.  A NEGATIVE value turns the test off, since
  no band gap can be negative -- the way a curator asks for every
  rung of a known metal to be computed, for a diagnostic ladder
  (3.12.3).  This needs no special case in the rule itself, which
  is why it is stated here as a use rather than coded as one.
- `crystalline_floor_axis_count` (positive int): the per-axis cap
  on a crystalline climb's opening floor mesh -- the most points
  any one axis of the coarsest starting mesh may carry, `4` by
  default, so a cubic cell floors at `[4,4,4]` and an anisotropic
  one lower per axis (3.12.4).  Holding the climb above this floor
  is what lets the metal test read a trustworthy gap at every
  rung, with no separate coarse-mesh guard (3.12.3).

**Per-entry fields (`[[reference_solid.entry]]`).**  An entry
is an *optional customization* on an auto-discovered environment, not
a harvest instruction (5.2.2, 5.2.3).  Every field is optional;
an entry exists only to override what the harvest would
otherwise produce, and an environment no entry mentions is
harvested all the same.

- `atom_site` (positive integer, *optional*): the handle that
  addresses the target environment -- a representative atom of
  it, 1-based into the structure (Imago's site-indexing
  convention).  The species number cannot be the handle because
  it is unknown until the run's grouping pass; a representative
  atom is known up front, or chosen after an exploratory run.
  When given, it also *pins* that exact atom as the
  environment's representative instead of the computed
  order-independent one.
- `element` (string, *optional*): element symbol the customization
  targets.  Cross-checked against the species at `atom_site`
  after Imago loads the structure.
- `label` (string, *optional*): the label this environment is
  written under in the element's `s_gaussian_pot.toml`.  When
  omitted, the producer derives it at harvest per 5.2.1
  (`<reference_id>-<element><species>-t<type>-a<site>`); when
  present it overrides that derived default.  An explicit
  `(element, label)` must be unique across the entire manifest;
  a derived label's `(reference_id, element, atom_site)` must be
  unique (rule 6).
- `default` (bool, *optional*): marks this environment the
  element's default.  At most one environment per element
  carries `default = true` (rule 7); when no customization does, the
  producer falls back to the element's `"isolated"` baseline,
  so each per-element file still gets its required-single
  default entry per 5.2 rule 7.  An environment with no customization
  is `default = false`.
- `description` (string, *optional*): one-sentence prose
  explanation of the chemical environment, copied verbatim into
  the database entry's `description` field (5.2).  When omitted,
  the producer auto-composes one from the reference solid's
  `source_description`, qualified by the species and site
  (5.2.1).

**The `[characterization]` block (database-wide recipe).**  The
fingerprint recipe -- one preferred `sub_spec` per method,
applied to every harvested environment -- is a constant of the
whole database, so it is declared once in a top-level
`[characterization]` block rather than repeated on every entry.
Each `[[characterization.fingerprint]]` carries a `method` and
its `sub_spec`.  Lifting the recipe here makes rule 11
structural: a single declaration per method cannot diverge
between elements.  Every harvested environment computes these
fingerprints, and the producer stamps the preferred flag onto
each matching record in the per-element files.

**The `[defaults]` block (shared run settings).**  The five run
settings -- `kpoint_spec`, `scf_threshold`, `basis`,
`functional`, `kpoint_integration` -- are typically identical
across a manifest's solids, so they may be declared once in a
top-level `[defaults]` block and inherited by every
`[[reference_solid]]`.  A solid may still name any of them
itself to override its own value; an omitted setting resolves to
the `[defaults]` value.  The block is *optional*: a manifest that
spells out all five on every solid needs none.  Each setting must
be *resolvable* for every solid -- present on the solid or in
`[defaults]` -- or the load is refused (rule 2).  Nothing the
producer emits depends on an implicit default (VISION Principles
5 and 11): the value is always written down, just possibly once
for the whole manifest rather than once per solid.

**The `[harvest]` block (shared harvest settings).**  A separate
optional block for the settings that govern how finished runs
are *read back* into the database, as opposed to how the
calculations are *run*.  Keeping the two apart is deliberate:
the `[defaults]` settings each feed an individual calculation
(they become makeinput/imago options baked into the run),
whereas a harvest setting is consulted only afterward, when the
producer interprets results that already exist on disk.  In v1
the block holds a single setting, `kpoint_convergence_threshold`
(real, units eV/atom): the per-atom energy flatness a solid's
k-point-density ladder must reach before its converged rung is
harvested (DESIGN 7.8).  Like the run settings it may be named
per solid to override just that solid's value, resolving to the
`[harvest]` block when the solid is silent; unlike them it also
carries a built-in producer default (1e-3 eV/atom = 1 meV per
atom), so a manifest may omit the block entirely.  The
*resolved* value -- whether authored or defaulted -- is recorded
on every guidance entry the run contributes (its
`metric_threshold`, 7.8), so the threshold actually used stays
recoverable even when it was never written in the manifest.  The
`[characterization]` block above is a harvest-configuration
block in the same spirit (it declares which fingerprints to
compute at harvest); it stays a sibling of `[harvest]` rather
than folding in, because it is database-wide and already fully
specified on its own terms.

**Per-entry fingerprint declarations
(`[[reference_solid.entry.fingerprint]]`).**  A per-entry
declaration is a *rare override*: it asks the producer to
harvest one *extra*, non-preferred fingerprint for this
environment alongside the database-wide preferred ones above.
The common entry carries none.  The record is written into the
database entry's `[[potential.fingerprint]]` array per 5.2.

- `method` (string): matcher name.  Must be a method known
  to the matcher registry in `matchers.py` (8.9).
- `sub_spec` (inline table): method-specific parameters.
  Two declarations on the same entry with the same `method`
  and the same `sub_spec` keys-and-values are a hard error
  (rule 8); same `method` with differing `sub_spec` is
  explicitly allowed -- the database stores as many sub_specs
  per family as the curator wants.
- A per-entry declaration may not be marked `preferred`: the
  preferred record of each family is fixed database-wide by the
  `[characterization]` block (rule 11), so per-entry overrides
  are always non-preferred alternates, stored for validation or
  comparison.

**Canonical-sub_spec convention (the `preferred` record).**  A
file-dictated match (5.6.5 step 2) needs one unambiguous
`sub_spec` per family to query at, so that a multi-element
structure costs a single loen run rather than one per distinct
sub_spec.  The `preferred` flag supplies it: across the whole
database, exactly one bispectrum `sub_spec` and one reduce
`sub_spec` are marked preferred, and every element's preferred
record sits at that same sub_spec.  The consumer reads the
preferred record straight off each element's database and never
searches across sub_specs.  Non-preferred records (alternate
sub_specs harvested for validation or comparison) ride along in
the same files without affecting the consumer -- they are
simply never the one it picks.  This keeps the runtime analysis
a simple best-effort lookup that never steps outside the
convention, while leaving the database free to accumulate
alternate descriptors over time.

Producing a fingerprint requires the matcher's compute step.
For Python-side matchers (`reduce`), this runs in-process
from the reference structure.  For Fortran-side matchers
(`bispectrum`), the producer runs `imago.py -loen -scf no`
on the reference structure with `method`/`sub_spec` mapped
into the loen-side input parameters; the output (`fort.21`)
is parsed and the row for `atom_site` becomes the
fingerprint record's payload.

**Validation rules.**  The manifest loader refuses to proceed if
any rule below fails — strict refusal, no last-wins fallback, no
warning-and-continue.  Behavior mirrors the per-element database
file (5.2):

1. `schema_version` is 2 or 3.  Version 3 adds one thing, the
   optional `[reference_solid.basis_development]` table of rule
   12, and changes the meaning of nothing else, so a version 2
   file loads without being edited.  The writer writes 3.
2. Every `[[reference_solid]]` carries `reference_id`,
   `system_type`, and *exactly one* of
   `{(cod_id, cod_revision), structure_path}` (see rule 4 for
   details).  `system_type` must be one of the four allowed
   values `{"crystalline", "amorphous", "nanostructure",
   "molecular"}`; any other value is a hard error, since the
   guidance predictor (DESIGN 7) switches its sub-model on it and
   the produced entry records it for forensics.  The five run
   settings -- `basis`, `functional`, `kpoint_integration`,
   `kpoint_spec`, `scf_threshold` -- must each be *resolvable*
   for the solid: present on the solid itself or supplied by the
   top-level `[defaults]` block.  They select the predictor
   sub-model (DESIGN 7.6) and are recorded on every produced
   entry's context, so nothing the producer emits depends on an
   implicit default (VISION Principles 5 and 11) -- the value is
   always written down, once per solid or once in `[defaults]`.
   The harvest setting `kpoint_convergence_threshold` is exempt
   from this resolvability requirement: it carries a built-in
   producer default (1e-3 eV/atom), so a solid that names neither
   it nor a `[harvest]` block is not refused -- the default
   applies and its resolved value is still recorded in provenance
   (the guidance entry's `metric_threshold`, 7.8).
   A top-level `[characterization]` block
   declaring at least one fingerprint is required (rule 10): it
   sets the database-wide preferred recipe, so a manifest without
   one is refused rather than silently producing a database with
   no preferred descriptors for the consumer to match against.
   The relaxed `--materialize-only` reader does not apply this --
   it only materializes structures and never harvests.
3. `[[reference_solid.entry]]` blocks are *optional* customizations
   (5.2.2): a reference solid may carry none.  When an entry is
   present, all its fields are optional; `atom_site`, when given,
   is the representative-atom handle that addresses the target
   environment, and the species and type numbers (unknown until
   the grouping pass runs) are never authored.  `label`, when
   present, is an explicit curator override (5.2.1); when absent
   the producer derives it at harvest from the run's site
   identity.
4. Exactly one of `cod_id` or `structure_path` is set on each
   `[[reference_solid]]`.  If `structure_path`, it resolves to
   an existing file under the manifest's directory.  If `cod_id`,
   it parses as a positive integer *and* `cod_revision` is
   present as a non-empty string.
5. `reference_id` is unique across the manifest *and* label-safe
   (lowercase letters, digits, `-`, `_`): it is embedded verbatim
   in every derived entry label and typed into `-pot`, so a
   non-conforming id is a hard error (5.2.1).
6. No two database entries may collide on a label.  A
   customization with an explicit `label` must be unique on `(element, label)`
   across the manifest — two solids cannot both produce, e.g.,
   `("Au", "default_solid")`.  Derived labels are unique by
   construction: each auto-discovered environment mints
   `<reference_id>-<element><species>-t<type>-a<site>` (5.2.1)
   from its own run identity, so two environments differ in
   species, type, or site within a solid and in the
   `reference_id` prefix across solids.  A silent overwrite that
   would mask a curation mistake is refused.
7. At most one harvested environment per element carries
   `default = true`, set by a `default = true` customization.  At
   load time no element may carry two such customizations.  At
   harvest, an element whose harvested environments include
   no default customization is not an error: the producer tags that
   element's `"isolated"` baseline as the default
   (`is_isolated_default_for`, PSEUDOCODE 11.4), so a
   hand-free element still yields exactly one default entry
   (5.2 rule 7).  When a customization does designate a
   default the manifest is the single source of truth; the
   isolated
   baseline is only the no-designation fallback.
8. Within any one `[[reference_solid.entry]]`'s fingerprint
   declarations, `(method, sub_spec)` is unique.  Same
   `(method, sub_spec)` declared twice on the same entry is
   a hard error.  Same `method` with differing `sub_spec`
   coexists on the same entry by design.  A per-entry
   declaration may not carry `preferred = true` (rule 10).
9. Every `method`, in `[characterization]` or in a
   `[[reference_solid.entry.fingerprint]]` declaration, must be
   a name known to the matcher registry in `makeinput.py` (8.9).
   Unknown methods are a hard error rather than a silent skip.
10. The `[characterization]` block declares *at most one*
    fingerprint per `method`, and that single declaration is the
    family's database-wide preferred record (its `sub_spec` is
    the one the consumer queries, 5.6.5 step 2).  A `method`
    named twice in `[characterization]`, or a per-entry
    declaration marked `preferred = true`, is a hard error: the
    preferred recipe has exactly one home.
11. Rule 11 -- the preferred `sub_spec` for a family is uniform
    across the whole database -- holds *structurally*: because
    the preferred recipe is the single `[characterization]`
    declaration per method, it cannot diverge between elements.
    Non-preferred per-entry overrides may use any `sub_spec`;
    only the global preferred one is constrained, and it is
    constrained by construction.
12. A `[[reference_solid]]` may carry one
    `[reference_solid.basis_development]` table, which tags it as
    a reference system for developing the basis of an element
    (ARCHITECTURE 16.7; the names and what they were chosen
    against are DESIGN 22.3).  It is allowed only at
    `schema_version` 3.  When present it holds exactly four keys,
    and a missing or an unlisted key is a hard error:

    ```toml
    [reference_solid.basis_development]
    role             = "calibration"   # or "validation"
    cost_tier        = 1               # 1, 2 or 3
    tests_basis_of   = ["Si", "O"]
    chemical_setting = ["oxide"]
    ```

    - `role` is `"calibration"` (the system may influence how a
      basis is made) or `"validation"` (it only checks a finished
      one).
    - `cost_tier` is the integer 1, 2 or 3: how costly the system
      is to run, and so when it is run.  A validation system is
      tier 3 and a calibration system is tier 1 or 2.
    - `tests_basis_of` is a non-empty list of element symbols
      without repeats: the elements whose basis the system is
      evidence for.  That each is an element of the structure
      cannot be checked at load, when the structure may not have
      been fetched; the program that uses the tags checks it once
      the structure exists.
    - `chemical_setting` is a non-empty list without repeats,
      each word from the closed list of DESIGN 22.3: the kind of
      surroundings the system puts an atom in.  `molecule`
      requires `system_type = "molecular"`.

    The table only selects.  The producer of the potential
    database does not read it, and no value in it enters a run's
    options or its cache identity.  Both readers read and check
    it, the relaxed `--materialize-only` reader included, because
    `expand_manifest` completes a sketch from that reader's view
    and would otherwise write the manifest back without its tags.

**Structure materialization.**

Before a reference solid can be handed to kaleidoscope its
structure must exist as a local file, because kaleidoscope keys
its run-reuse cache on the structure file's contents (DESIGN
6.2.5).  `materialize_structure(ref)` produces that file and
returns its path:

- For a `structure_path` entry it reads the on-disk file named by
  the manifest (resolved under the manifest's directory).  No
  network.  The file is an `imago.skl` (the run consumes skl);
  for a crystal the curator authors or converts it with the
  space group preserved (see `cif2skl`, ARCHITECTURE 9.5).
- For a `cod_id` entry it fetches the structure once from the
  Crystallography Open Database at the pinned `cod_revision`
  (`cod_fish.py get`, the canonical fetch this step imports) and
  converts the fetched CIF to an `imago.skl` with `cif2skl`,
  which preserves the CIF's space group -- recovering the
  asymmetric unit and the `spaceDB` setting rather than
  flattening to P1, because the Brillouin-zone integration
  samples the irreducible wedge using that space group
  (ARCHITECTURE 9.5).  A CIF whose space group cannot be
  resolved to a `spaceDB` setting is a hard error (no silent P1
  fallback for a crystal); the curator then supplies a
  pre-converted `structure_path` skl instead.

Both artifacts -- the fetched CIF and the converted skeleton --
are cached on disk under `share/curation/structures/`, beside
the producer's other reconstructible working artifacts
(ARCHITECTURE 8.1), and a converted skeleton is reused when it
is already present rather than rewritten.  **The cached
skeleton's
name must therefore carry every manifest setting that changes
what the conversion writes**, or a later run under different
settings will silently be handed the earlier run's file.  Today
that is exactly one setting, `cell`, so the skeleton is named
`<reference_id>-<cell>.skl`; the fetched CIF needs no such
qualifier, since `cod_id` and `cod_revision` already pin its
bytes and no manifest setting alters them.

The rule matters more than the present instance.  A cache keyed
too coarsely does not fail loudly -- it returns a stale artifact
that is perfectly well-formed, so the run succeeds and reports
the wrong thing.  A comparison of two settings would then find
them identical *because* the second never happened, which reads
as a confirmation rather than an error.  Any future setting that
reaches the conversion joins the name for that reason.

This step is the producer's only network access and is
**deliberately decoupled from any run cache**: its sole job is to
guarantee a local structure file and hand back its path.  It
carries no SCF results, no convergence state, and no
hit/miss comparison logic — those now belong to kaleidoscope's
run-reuse cache.  Pinning `cod_revision` keeps the build
deterministic against upstream COD edits: re-running months later
fetches the same bytes by construction.

*COD-fetch is strict.*  Fetch failures (network down, COD outage,
the pinned revision missing) error out, name the failing fetch,
and refuse to fall back to any other revision.  A silent fallback
would produce a structure inconsistent with the pinned manifest —
exactly the failure mode pinning exists to prevent.

**Run-reuse caching is kaleidoscope's job, not the producer's.**

The producer keeps no SCF cache of its own.  Because it
delegates every SCF run to kaleidoscope, the avoid-recompute
responsibility sits with kaleidoscope's run-reuse cache (DESIGN
6.2.5), which keys each run on the structure file's contents
together with the makeinput options and the Imago build
identity.  A single mechanism supplies every property a
producer-side cache would have had to provide:

- *Edits to harvest declarations stay cheap.*  Adding or changing
  a `[[reference_solid.entry]]` changes neither the structure nor
  the flight options, so the run is a cache hit and only the
  harvest step (`extract_potential`, PSEUDOCODE 11.4) re-runs.
- *Content, not path.*  The cache compares structure file
  *contents*, so renaming a `structure_path` file on disk does
  not force a re-run.
- *Threshold-sensitive, build-insensitive.*  Changing the SCF
  convergence limit or the k-point grid invalidates the cached run,
  as it must.  Rebuilding the engine does not: the build identity is
  recorded beside each run and never compared (6.2.5, VISION 16), so
  a re-run after a rebuild is something a curator asks for with
  `--force` rather than something the cache decides for them.

The reason the old design preferred direct comparison over a
content hash still holds — at ~100 reference solids run by hand,
naming the exact field that changed beats a bare "different hash"
— and DESIGN 6.2.5 carries that reasoning for the kaleidoscope
cache.

**Procedure.**

The pipeline runs in three phases — *build*, *converge*,
*harvest*.  The build phase predicts and seeds every solid; the
converge phase walks each solid's k-point mesh upward in adaptive
parallel rounds until its energy flattens; the harvest phase
reads each converged run.  Convergence is no longer a static grid
guessed up front and dispatched in one batch: it is the adaptive
mesh climb (DESIGN 3.12), which searches in *mesh* space -- so
every rung is a genuinely distinct calculation, never several
densities collapsing onto one symmetric mesh -- while it *keys*
and *records* its result in the transferable k-point *density*.
Predict in density, search in mesh, record in density.

1. Load and validate the manifest (the rules above).  Resolve the
   climb policy once for the run: merge the manifest's optional
   `[harvest.kpoint_climb]` knobs over the provisional defaults
   into the confidence thresholds and the per-axis `max_count`
   ceiling the climb reads (3.12.6).
2. For every element with a directory in `share/atomicPDB/`,
   load the element's existing `s_gaussian_pot.toml` if it is
   present (preserving every environment harvested by earlier
   runs), or start a new in-memory database if it is not; then
   refresh (or create) its `"isolated"` entry directly from the
   current `pot1` and `coeff1` files.  Loading rather than
   resetting is what makes the build incremental (5.2.3);
   refreshing the baseline guarantees it is always present
   (rule 6 of 5.2) and tracks any changes in atomSCF output.
3. **Build.**  For each `[[reference_solid]]` in the manifest:
   a. `materialize_structure(ref)` → a local structure file
      (read from disk for `structure_path`, or fetched once from
      COD at the pinned `cod_revision` for `cod_id`).
   b. Predict and seed.  `options = make_run_options(ref)`
      translates the manifest physics into each tool's coded
      settings (`functional` → `xccode`, `kpoint_integration` →
      `scfkpint`, `basis` → `scf_basis`, `scf_threshold` →
      `converg`, `kpoint_spec.shift` → `kpshift`; 6.2.10), while
      `submodel = {basis, functional, kpoint_integration}` keeps
      the human names the predictor and record speak.  Then
      `predict_kpoint_density(structure, options, dataspace,
      system_type, submodel, center)` (DESIGN 7.7) consults the
      guidance dataspace and returns the **seed density**, the
      prediction's `confidence` and under-trained flag, and the
      `PredictionRecord` the harvest later recovers.  It lays *no*
      grid: the climb (step 4) searches outward from the seed.  A
      manifest `kpoint_spec.density` is passed as `center` -- a
      curator override that pins the seed and bypasses the
      predictor.  From that confidence and the run's resolved
      climb policy, build the solid's `ClimbConfig`: the dispatch
      mode (`PARALLEL_GRID` when confident, `CLIMB` when cold or
      under-trained), the flatness persistence `flat_needed`, and
      the reciprocal-cell geometry the rung mechanics read
      (3.12.4 / 3.12.5): the reciprocal magnitudes and cell
      volume from the loaded cell, and the axis classes
      recomputed in Python from the cell's conventional-abc
      space-group operations -- read through the same shared
      `symmetry.read_conv_abc_point_ops` the kp writer uses, so
      the classes the climb seeds from are derived from the very
      operations imago will run under (2.7).
   c. Emit one structure-only `imago.py -loen -scf no` unit per
      declared Fortran-side fingerprint (the bispectrum
      fingerprint depends on geometry alone, not on SCF
      convergence, so it need not wait for a converged mesh).
      These loen units are geometry-only and mesh-independent, so
      they belong to no climb round: they are dispatched once,
      together, in a small pre-flight batch before the climb, and
      their run dirs persist for the harvest's fingerprint step.
      The *convergence* units are not built here -- the climb
      builds each round's meshes as it runs (step 4).
4. **Converge.**  Drive every solid through the climb
   (`converge_by_climb`, DESIGN 3.12.5): serial within a solid,
   concurrent across, and no solid waiting on another.  Every
   solid's seed mesh(es) launch at once (`initial_meshes` from the
   seed density and mode -- a small grid when confident, one
   starting rung when cold).  Thereafter the producer collects
   rungs as they land, one at a time: each landing advances the
   single solid it belongs to -- reading that solid's rungs so far
   and either accepting a converged rung, stopping at the
   `max_count` ceiling, or launching one more mesh -- and leaves
   every other solid untouched.  Each mesh rides an explicit
   axial-count k-point file (`build_mesh_unit`, DESIGN 7.7)
   launched through kaleidoscope's wingbeat seam and run-reuse
   cache (DESIGN 6.2.5), so a mesh re-run later is a cache hit.  A
   solid leaves the climb the moment it converges or ceilings, and
   because a solid climbs on the instant its own rung lands, a
   late, expensive solid never holds back the ones already done.
   The producer runs no SCF itself.  Each solid's
   outcome is either its **settled rung** (the mesh, its
   energy, and the ascending distinct-mesh ladder below it) or
   `NON_CONVERGED` -- a ceiling, or a rung that failed to run.  A
   non-converged solid is flagged, never retried here: retries are
   the runner's job (Principle 12).

   **A rung whose SCF did not converge never joins the ladder.**
   Finishing and converging are different things, answered in
   different places: the flight entry's status says the job
   completed, while `converged` in the run's own result.toml says
   the SCF reached its fixed point.  A `NOT_CONVERGED` run exits
   cleanly and writes a total energy (6.2's run statuses already
   say its outputs "must not be harvested as a reference
   potential"), so nothing marks that energy as unfinished once it
   is a number on a ladder.  It is wherever the iteration
   happened to stop.  Handing it to a flatness test inverts what
   the test is asking: the test wants to know whether the energy
   has stopped moving with the MESH, and this one stopped moving
   for a reason that has nothing to do with the mesh.  It can read
   flat by coincidence, and it can break a plateau that was real.

   Such a rung is treated as a rung that did not run, which stops
   that material.  The alternative -- drop the rung and keep
   climbing -- was rejected: the climb chooses its next mesh FROM
   the ladder, so a ladder that does not grow yields the same
   request again, forever.  Stopping surfaces the problem to the
   curator, which is what a run that would not converge deserves.

   **The reason for the stop travels with the rung.**  Two
   different reasons yield a settled rung: the energy went flat
   (a k-converged insulator) or the material read gapless (a
   metal settled on a deliberately rough potential, 3.12.3).
   They are not interchangeable downstream, so the climb reports
   which one it was rather than leaving each later stage to work
   it out again from whatever evidence it happens to hold. Three
   verdicts, then: `converged`, `metal`, `not_converged`.

   This matters because a *classification* the system already
   made should not be re-derived from weaker evidence later. The
   climb reads the whole ladder; a later stage looking at one
   rung sees an artificial gap whose size depends on where the
   mesh points fell (1.6), and can reach the opposite conclusion
   with nothing to warn it. Carrying the verdict makes the metal
   path a decision taken once and remembered, which is also what
   lets the run log say what actually happened.
5. **Harvest.**  For each `[[reference_solid]]`:
   a. If the solid is `NON_CONVERGED`, flag it in the run log and
      harvest no potential (a non-converged sweep earns neither a
      potential nor a guidance entry).  Otherwise its converged
      rung names the mesh whose `kpt-mesh-<a>-<b>-<c>` run dir --
      the run the climb already dispatched -- carries the
      converged potential, and the steps below read that run.
   b. Record that run's SCF iteration count and convergence
      metrics in the run log.
   c. Discover the run's environments: every atom carries a
      species after the grouping pass (5.6.4), and the assigning
      method's partition defines the distinct environments
      (5.2.2).  For each distinct environment take one
      order-independent representative (5.6.5), unless a curator
      customization pins an `atom_site` for it, in which case that atom
      is the representative:
      i.   `extract_potential` for the representative's
           `atom_site` from the converged run.  The converged
           `scfV` output lists every potential type (a
           `NUM_TYPES` header + per-type Gaussian blocks under a
           `TOTAL__OR__SPIN_UP` channel); the harvest selects the
           site's type block -- its type number read from
           `datSkl.map` (ARCH 9.7) -- and takes each term's
           coefficient and alpha (columns 1 and 2) together.
      ii.  Compute the `[characterization]` fingerprints (and any
           per-entry override) at the representative.  Python-side
           matchers (e.g., `reduce`) compute in-process from the
           run's *expanded* structure -- `outputs["structure"]`,
           makeinput's `imago.fract-mi` full cell -- not the
           materialized source file, which for a space-grouped
           reference is only the asymmetric unit and carries
           neither the full-cell geometry the shells need nor the
           run's numbering.  Because that expanded skeleton is
           ordered by the run's sorted (dat) numbering while
           `atom_site` is a skeleton index, the harvest maps
           `atom_site` to the structure row through the same
           `datSkl.map` used in step i.  Fortran-side matchers
           (e.g., `bispectrum`) read the matching `-loen` unit
           that kaleidoscope already dispatched in step 3c and
           parse the row for `atom_site` from `fort.21`.  Build a
           `FingerprintRecord` (5.4) per method; the record at a
           `[characterization]` method's `sub_spec` is marked
           `preferred = true`.
      iii. Build the entry.  Its `label`, `default`, and
           `description` come from a curator customization when one
           addresses this environment; otherwise `label` is
           derived and `description` auto-composed (5.2.1), and
           `default = false`.  Carry the run-supplied numerical
           fields (the harvested coefficients, 5.2.3), the
           provenance (recording the solid's `system_type` for
           forensics, per rule 2), and the `FingerprintRecord`
           list from step ii.
      iv.  Insert-or-skip the entry into the in-memory
           `ElementDatabase` for its element (5.2.3).  If the
           environment duplicates one already present under the
           dedup rule, skip it -- the stored representative
           stands; otherwise append it.  An explicit
           customization `label` naming an existing entry
           replaces it.
   d. **Guidance contribution.**  The climb already holds the
      solid's converged rung and its ladder in memory, so the
      guidance entry is built *in place* -- no re-read of the
      workspace.  `record_converged(rung, rungs, config)` (DESIGN
      3.12.4) turns the converged rung into the entry's k-point
      density and the ascending flatness ladder; those chosen
      facts, together with the converged run's `result.toml` (gap,
      magnetization, SCF threshold, exact mesh, commit), feed the
      one entry builder `build_entry` -- the *same* builder the
      standalone density harvest uses, so the two paths cannot
      diverge -- and `save_entry` stages the result under
      `share/historicalGuidanceDB/staging/<system_type>/`.
      `build_entry` reads the exact converged mesh from
      `result.toml`, the same source in both harvest paths, so the
      mesh stored beside the density cannot differ between them.
      Every reference solid the producer converges thus becomes
      training data that sharpens the predictor for the next
      solid.  A climb that stops on its *two-sided* test carries
      at least the three distinct rungs that test required
      (3.12.3), so the stored flatness ladder is long enough for
      the curator's `auto_promote_ok` to re-judge, and a
      curator-pinned seed is verified by the climb like any other
      (there is no unverified single-point "trust" harvest here,
      unlike the density-era helper, DESIGN 7).  The metal
      short-circuit is the exception and the reason this is not
      stated as "every converged solid contributes an entry": it
      stops at the *first* gapless rung, so its ladder can be a
      single point and its settled density is not a convergence
      claim at all.  Metals therefore stage no guidance entry
      (7.8); their potential is still harvested, which is what
      this database wanted from them.
6. Save each affected `ElementDatabase` to disk via
   `initial_potential_db.save()` (5.5).
7. Write `share/curation/run_log.toml` capturing the manifest
   snapshot, per-run iteration counts, the settled mesh and its
   k-density chosen for each solid, and the Imago commit.  The
   validation harness (5.8) reads this log.

   Each row carries the climb's `verdict` verbatim -- one of
   `converged`, `metal`, `not_converged` -- and a `converged`
   boolean that means what it says: k-point converged, and so
   FALSE for a metal.  The two fields are not redundant, because
   they answer different questions.  `converged` answers "is
   this energy a converged one?", which the validation harness
   needs before it treats a row as a reproducible target.
   `verdict` answers "why did it stop?", which is what
   distinguishes the two false cases from each other: a metal
   row names a mesh and DID yield a potential, a not_converged
   row yielded nothing at all.  Collapsing them would force a
   reader to guess which kind of false it was looking at.

**Reporting: outcomes and problems, not progress.**  A run says
what it achieved and what went wrong with it.  It does not
narrate what it is doing.  This is VISION Principle 10 read at
the level of a single run: failures are to be *surfaced*, and a
failure printed among two hundred lines reporting that nothing
went wrong has not been surfaced in any sense that matters.

A pre-flight in which every reference structure arrives intact
prints nothing at all, because there is nothing the curator has
to act on; a structure that fails to materialize is named, with
its reason, whether or not anyone asked for detail.  The same
split governs the in-flight tidying of 6.2.12: a scratch tree
that will not remove is a broken assumption and is always
reported, while a tree pruned or refused according to policy is
the mechanism working and is not.

The narration is worth keeping for the occasions when a fetch or
a prune misbehaves and the question is *which* one, so
`--verbose` restores it rather than deleting it.  This is the
split `tidy_scratch.py` already draws between its summary and
its per-item listing, and the reason is the same: output printed
on every successful run stops being read, and real failures then
hide inside it.

Verbosity is deliberately **not** threaded through the build's
signatures.  It is a property of how the process talks to its
user, not of how a flight converges, and passing it down through
`converge_by_climb` into the prune hook would put a reporting
concern into four functions that are otherwise about physics and
dispatch.  It is instead one module-level setting, established
once from the parsed flags before any work begins and read by
the reporting helpers alone.

**Flags:**

- `--verbose`: print the per-item narration that is otherwise
  suppressed -- each reference solid as it is fetched and
  converted, and each scratch tree as it is pruned or refused.
  Failures and warnings appear with or without it, as does the
  closing summary of a completed build.  The pre-flight's own
  tally is not a closing summary and follows the rule above: it
  is printed when something failed, because it then says how much
  of the set survived, and when this flag asks for it.
- `--force`: forward a cache-bypass to kaleidoscope so every
  dispatched unit re-runs from scratch instead of reusing the
  run-reuse cache (DESIGN 6.2.5).  Fresh results are still written
  into that cache afterwards, so the next ordinary run is a
  warm-cache hit.
- `--manifest PATH`: alternate manifest location (default:
  `share/atomicBDB/manifest.toml`).
- `--element ELEM`: restrict the build to a single element's
  `s_gaussian_pot.toml`.  Reference solids whose entries
  contribute only to other elements are still dispatched (so the
  run-reuse cache is warmed and a follow-up run without
  `--element` benefits) but are skipped at the harvest step.

