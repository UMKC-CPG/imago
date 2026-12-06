## 8. Initial SCF Potential Database

The third active prong (VISION Goal 3) augments today's
isolated-atom potential database with potentials extracted
from converged Imago runs on curated reference solids. This
section covers on-disk layout, file format, the lookup path
through `makeinput.py`, the build pipeline, and the
validation harness. Algorithmic details (interpolation across
nearby labels, environment-descriptor computation) are
deferred to DESIGN.

### 8.1 Layout

The augmented database lives inside the existing per-element
directories under `share/atomicPDB/`. Each element keeps its
own unique store, into which additional files may be added
over time without disturbing the rest of the tree.

```
share/
  atomicPDB/         Per-element database directory
    au/
      pot1               Existing: nuclear/electronic metadata
      coeff1             Existing: Gaussian coefficients + alphas
      s_gaussian_pot.toml  New: augmented database, multiple
                           labeled potentials per element
    o/
      pot1
      coeff1
      s_gaussian_pot.toml
    ti/
      pot1
      coeff1
      s_gaussian_pot.toml
    ...
```

`pot1` and `coeff1` remain the canonical `atomSCF` output
for the isolated-atom potential. The new per-element file is
a *derived* artifact regenerated from `atomSCF` output plus
converged Imago runs on curated reference solids (8.5). It
contains the same isolated-atom data as one labeled entry,
plus one or more additional labeled entries from the
solid-state runs.

The producer's own working artifacts live apart from the
databases, under a `share/curation/` tree:

```
share/
  curation/          Producer working artifacts.  Every
                     file here is reconstructible by
                     re-running the producer.
    structures/        Materialized reference structures:
                       the CIF fetched from COD and the
                       skeleton converted from it, keyed
                       by reference_id (DESIGN 5.7)
    workspace/         The kaleidoscope flight workspace
                       the producer dispatches into (9.6);
                       its run-reuse cache persists across
                       producer runs
    run_log.toml       One record per reference solid of
                       the last run -- converged mesh,
                       k-point density, SCF iteration
                       count -- read by the validation
                       harness (8.6)
    reference_systems.toml
                       The manifest of the basis reference
                       systems, and beside it
    hand_built/        the structures written by hand.
                       Both are copied by the install from
                       `src/data/curation/` (16.7) and are
                       made again by an install, not by
                       the producer
```

The split is along *reconstructibility*.  A harvested entry
in `s_gaussian_pot.toml` is the product of cluster time and
cannot be recovered by re-running a script; everything under
`curation/` can.  Keeping the two apart means the campaign
footprint can be cleared wholesale, in one gesture, without
anyone having to reason about which files were expensive.

**Why the structure cache is not under `atomicBDB/`.**  It
once was, at `share/atomicBDB/cache/structures/`, placed
beside a per-solid SCF cache that DESIGN 5.7 later dropped
in favour of kaleidoscope's run-reuse cache (9.6).  Once
that sibling was gone, the surviving directory left
downloaded crystal structures sitting inside the atomic
*basis* database, where they are neither per-element nor
basis data and where no reader would look for them.
Grouping them with the producer's other working artifacts
keeps `atomicBDB/` purely per-element.

### 8.2 File Format

The augmented database uses TOML.  Files are small (well
under 1 MB per element), human inspection of checked-in
files is a hard requirement, and TOML reads via the Python
stdlib (`tomllib`).  Writes are hand-formatted from inside
the helper module (`initial_potential_db.py`) -- the subset
of TOML emitted is small enough that a focused emitter is
simpler than pulling in a third-party writer dependency.

Architectural invariants the format enforces:

- **`schema_version` on every file.**  Lets the reader
  refuse unknown versions and lets future schema changes
  be additive without breaking older files.  Bumped from
  v1 (Phase 1) to v2 (Phase 2) to carry the per-entry
  default tag and the per-entry fingerprint sub-blocks.
- **Provenance is required, not optional.**  Every
  numerical-potential entry must carry enough information
  to retrace its origin -- source structure, atom site,
  Imago commit, convergence parameters, SCF iteration
  count.  Non-negotiable per VISION Principle 5 and feeds
  the validation harness (8.6).
- **Geometric-alpha layout preserved but explicit.**
  `alpha_min`, `alpha_max`, and `num_gaussians` define an
  implicit geometric series; `alphas[]` is written
  explicitly to allow future non-geometric layouts
  without a format change.
- **Numerical content is the same as the legacy
  `pot1` + `coeff1` pair** (radial Gaussian fit of the
  nuclear and electronic potentials); the TOML file wraps
  it in a metadata envelope.

Full schema (top-level keys, per-entry keys, fingerprint
sub-blocks, provenance, validation rules), the
deterministic emitter contract, and a worked sketch live
in DESIGN §5.2, §5.3, and §5.5.  This section names the
architectural choice; DESIGN owns the bytes.

A future arrays-grow-long-enough-to-hurt-readability
contingency (hybrid TOML metadata + sidecar columnar
block referenced by relative path) is the format-level
escape hatch.  The reader/writer abstraction in §8.7 is
designed so that swap is local.

### 8.3 Data Flow

```
share/atomicPDB/<elem>/{pot1,coeff1}   (atomSCF output;
                                        canonical
                                        isolated-atom data)
            |
            | ingested at regeneration time (8.5)
            v
share/atomicPDB/<elem>/s_gaussian_pot.toml
                                       (augmented database;
                                        "isolated" entry
                                        mirrors atomSCF;
                                        extra labeled
                                        entries from
                                        curated Imago runs)
            |
            | makeinput.py reads, picks a label per atom
            | site, emits the chosen coefficients into the
            | Imago input file in the existing on-the-wire
            | format
            v
Imago input file (unchanged format)
            |
            v
Imago SCF (Fortran consumes input identically regardless of
           database source)
```

The Fortran side does not change. All format awareness lives
in `makeinput.py`. The augmentation is a Python-side feature
end to end.

### 8.4 Labeling and Lookup

A "label" is an arbitrary string key under which one
numerical potential entry lives within an element's
database file.  The format imposes no naming convention
on labels beyond one reserved value: `"isolated"`, which
is the atomSCF-derived baseline and must be present per
DESIGN §5.2 rule 6.  Every other label is curator-chosen
(`"default_solid"`, `"fcc_bulk_metal"`, `"tetrahedral_O"`,
etc.) and conveys meaning only to humans reading the file.

Selection -- the question of *which labeled entry to use
for each atom* -- happens through two cooperating
mechanisms:

- **The `default` tag (DESIGN §5.2 rule 7).**  Exactly
  one entry per file carries `default = true`.  This is
  the entry picked for any atom that no scheme grouped
  by local environment.
- **Fingerprint records (DESIGN §5.2 fingerprint
  sub-blocks).**  Each entry optionally carries one or
  more `[[potential.fingerprint]]` records keyed by
  `(method, sub_spec)`.  When the user requests an
  environment-based grouping (`-reduce`, `-bispec`), the
  matcher protocol (§8.9) computes a per-atom fingerprint,
  buckets atoms into species by descriptor similarity,
  and picks the manifest entry whose recorded fingerprint
  best matches each species.

**Phase 1** ships only the literal-label override
(`-pot LABEL` applied uniformly across the structure)
plus the `default` tag fallback.  No fingerprint records
are required in Phase-1 files; entries that lack them
simply don't participate in fingerprint matching.

**Phase 2** layers the matcher-driven path on top of
Phase 1 without changing the legacy override: `-pot LABEL`
still wins when given.  The matcher protocol is the
extension point for new descriptor families (element-
aware bispectrum, SOAP, future schemes) -- adding one is
a new matcher class in `makeinput.py` plus a new
`[[potential.fingerprint]]` shape, with no schema
rewrite.

Full algorithm (CLI surface, mutual-exclusion rules,
spatial scoping, per-species pick, type inheritance) is
in DESIGN §5.6.  The Phase-3 interpolation question --
what to do when the best fingerprint match exceeds the
matcher's similarity floor -- is parked in DESIGN §5.9.

### 8.5 Curation and Regeneration

The augmented database is a build product, not a
hand-edited artifact (VISION Principle 5).

```
src/scripts/
  build_initial_potentials.py    Curates and regenerates the
                                 augmented per-element files
                                 under share/atomicPDB/<elem>/
```

**The producer is a kaleidoscope client.**  It does not
run reference SCFs itself.  For each curated reference
solid it builds a small *predict-then-verify* flight,
hands that flight to kaleidoscope to dispatch and track,
and then harvests the converged potential from the run
directories.  This is the relationship set out in 9.7:
the producer is a *what-to-compute* script, while
kaleidoscope owns running, caching, and tracking the
batch.

The producer keeps no cache of its own.  Kaleidoscope's run-reuse cache
(9.6) serves it, keyed on `structure.dat` -- makeinput's resolved
output, which bakes in the type/species assignment, basis, functional,
and potential -- plus the SCF convergence limit.  Because an entry
customization touches none of those, editing one re-triggers no SCF:
only the cheap harvest step re-runs.  The engine build is recorded
alongside each run but is not part of the key (9.6, VISION 16), so
rebuilding the engine costs nothing until a curator asks for the re-run.

**Prepare runs in the driver, not the worker.**  Keying
on `structure.dat` means makeinput must run before the
hit-test can read it (DESIGN 6.2.5).  So the producer
prepares each unit itself, in the driver: it runs
makeinput into a per-unit *staging* area -- separate from
the run directory, so the prior run's `structure.dat`
survives untouched for the byte-compare -- and points the
unit's key-file source at the staged copy.  Kaleidoscope's
cache core is unchanged: it still byte-compares the unit's
key-file source against the run directory's copy, knowing
nothing about makeinput.  The unit carries the staging
reference as opaque domain data the core round-trips but
never interprets (Principle 9), exactly as it does the
prediction record and the makeinput options.  On a cache
hit the decision is made in the driver from local files,
so the unit never reaches the scheduler; on a miss the
wingbeat commits the staged inputs into the run directory
and runs the prepared directory (no rebuild).  Where the
driver itself runs -- a login node or its own batch job --
is settled in DESIGN 6.2.11.

**Open item: decoupling the potential harvest from the
producer.**  Running the calculations is already a
separate concern from the producer (kaleidoscope owns
it, above).  Reading the results back is only *partly*
separated.  The convergence-detection helper and the
guidance-staging step already live in a standalone
script (`guidance_harvest.py`, DESIGN 7.8), which points
at a finished workspace and produces staged output
without re-running anything.  The *potential* harvest --
walking each converged run directory to extract the
per-environment potential and its fingerprints into the
per-element database -- is not separated: it runs
in-process inside `build_initial_potentials.py` (DESIGN
5.7 step 5).  Giving that harvest the same standalone
shape (a tool that reads a finished workspace and writes
or updates the database) would let a finished result set
be re-read by different or newer harvest tools without
re-invoking the producer.  This is a genuine
architecture change, deliberately **not** undertaken
yet; it is recorded here so the trade-off is visible
before anyone acts on it.

- *For.*  Re-harvest a finished result set with a new or
  different tool without touching the producer.  Symmetry
  with `guidance_harvest.py`, which already demonstrates
  the standalone-post-processor shape works.  A cleaner
  split of concerns -- producer = "make the calculations
  exist and converge," harvester = "read results into a
  database" -- each testable on its own.  The
  `[harvest]` manifest block (DESIGN 5.7) is exactly the
  interface such a standalone harvester would read, so it
  is already in place.
- *Against (the stronger case, hence no action yet).*
  The potential harvest reads far more context than the
  guidance harvest does -- entry customizations, derived
  labels, the dedup rule, the `datSkl.map` site mapping,
  the resolved per-solid settings -- all of which the
  producer already holds in memory while it dispatches.
  A standalone harvester must reconstruct every one of
  those from the workspace plus the manifest, which is
  real work and a real surface for drift.  And the
  urgent need it would serve is *already met*: because of
  the run-reuse cache and the regenerate model (9.6), a
  producer re-run over a warm workspace skips every
  calculation and goes straight to harvest, so
  "re-harvest with a new recipe" works today -- it is
  simply expressed as re-running the producer, not as a
  separate tool.  Decoupling is therefore an ergonomics
  and separation-of-concerns improvement, not a missing
  capability, and it is not worth the reconstruction cost
  or the drift risk until a concrete need pushes past
  the warm-cache path.

Inputs:
- A curation manifest in TOML, schema v2 or v3 (full spec in
  DESIGN 5.7; v3 adds only the optional tags by which basis
  development selects its reference systems, 16.7, which the
  producer does not read).  It declares the reference solids,
  each solid's
  `system_type`, a database-wide `[characterization]` fingerprint
  recipe, and optional per-entry customizations.  The harvest is
  automatic -- one representative per distinct environment (DESIGN
  5.2.2/5.2.3) -- so the manifest does not enumerate atom sites;
  a customization, when present, only annotates an auto-discovered
  environment (its `default` tag, description, label, or a pinning
  `atom_site`).
- The historical guidance dataspace (section 10), consulted
  per reference solid to predict the converged k-point density
  and the width of the verification grid around it.  When the
  dataspace is too sparse to predict, the producer falls back
  to a wide default grid.
- The existing `pot1` / `coeff1` files (for `"isolated"`
  entries).
- An Imago build, used *through kaleidoscope* to run the
  verification flights and, for Fortran-side fingerprint
  matchers, the follow-on `imago.py -loen -scf no` runs per
  Fortran-side characterization fingerprint.

**Structure materialization.**  A reference solid is named
either by a local `structure_path` or by a `cod_id` pinned to
a `cod_revision`.  A thin materialization step turns either
form into one local structure file: a `structure_path` is read
from disk; a `cod_id` is fetched once from the Crystallography
Open Database at its pinned revision and written to a plain
local location.  This is the producer's only network access,
and it is deliberately decoupled from any cache -- its sole
job is to hand kaleidoscope a local structure file for its
run-reuse cache to key on.  Fetch failures are strict (named
error, no silent fallback to another revision).  The step is a
leaf library of its own, `src/scripts/reference_structures.py`,
because the basis test runner needs it as well (9.7, 16.7).

**Manifest authoring.**  A complete manifest is not
hand-written from scratch.  `cod_fish.py` (9.5) discovers and
pins structures from COD and, by default, prints a *complete,
runnable* manifest -- a `schema_version` header, the shared
`[characterization]` recipe and `[defaults]` run settings, and
one `[[reference_solid]]` stub per structure whose `reference_id`
is auto-derived from each CIF's metadata -- so `cod_fish.py pin
<ids> > manifest.toml` is the whole authoring step for the common
COD case; the recipe and default values come from the shared
library, not hardcoded in cod_fish.  Its `--sketch-only` mode
prints the bare stubs instead, for the cases that still want
`expand_manifest.py`: local (non-COD) structures, a non-default
recipe, or interactive per-structure customization.
`expand_manifest.py` reads such a sketch (from a file, or from
standard input when none is named) and fills in the
`[characterization]` recipe and `[defaults]` run settings -- the
same shared-library values -- writing the finished manifest
(per-structure customizations optional, added interactively or by
hand).  The producer reads only a finished manifest.  The schema
-- the dataclasses, the strict and relaxed readers, and the
writer plus its default-recipe and default-run-setting helpers --
lives in the shared leaf library `curation_manifest.py`, imported
by both authoring tools (to write a manifest) and the producer
(to read one), so they cannot drift.  The relaxed
reader (`load_structure_sources`) also backs the producer's
`--materialize-only` pre-flight, which fetches and converts every
reference structure before the run and harvest fields are filled
in.

Outputs:
- Updated augmented database file in each affected
  `share/atomicPDB/<element>/` directory (grown in place;
  see the Incremental property below).
- A guidance contribution.  The same converged grid point that
  feeds a potential entry is also harvested into the historical
  guidance dataspace's staging area (section 10), so every
  reference solid the producer converges sharpens the predictor
  for the next one.
- A run log capturing SCF iteration counts and convergence
  metrics per reference run (input to 8.6).

Properties:
- **Reproducible at supported precision.** The TOML
  emitter is deterministic at the bit level: given a
  fixed in-memory database, it always writes the same
  bytes.  The pipeline's numerical outputs are
  reproducible only to within SCF / Gaussian-fit
  precision -- not bit-identical -- because
  floating-point accumulation order, threading, and
  external library versions can shift the last few
  bits, and development changes to the SCF or fit
  code that improve converged potentials are expected
  to perturb the numbers.  Provenance metadata (e.g.,
  `generated_at` timestamps) refreshes on each run
  and is exempt from any reproducibility guarantee.
- **Incremental, on two levels.** The *database* grows
  in place: the producer loads each existing per-element
  file, appends the environments new to it, and skips
  those already present (DESIGN 5.2.3), so several
  manifests accrete into one database and re-running an
  unchanged manifest changes nothing.  The *compute* is
  incremental too: reusing kaleidoscope's run-reuse cache
  (9.6), a run re-executes SCF only for reference solids
  whose structure, options, or build identity changed,
  and adding harvest declarations to an unchanged solid
  re-runs only the harvest.
- **Scriptable.** Invokable from CI or a developer
  workstation without manual intervention.

### 8.6 Validation Harness

VISION Principle 7 sets the headline metric: improved-
initial runs must average at least 20% fewer iterations
than isolated-initial runs across a representative
benchmark.

```
src/scripts/
  bench_initial_potential.py    Runs the benchmark set
                                under both "isolated" and
                                "default_solid" labels,
                                records iteration counts,
                                emits a comparison report.
```

The benchmark set should partially overlap with the
curation manifest (validating that the database performs
on the solids that produced it) and partially extend
beyond it (guarding against overfitting). Both sets are
checked into the repo as part of the deliverable. The
harness report is the artifact that decides whether the
20% target has been met; it is regenerated whenever the
augmented database is regenerated.

### 8.7 Module and Script Impact

Python:
- `makeinput.py`: gains a database reader (the format
  helper from below), a CLI argument that selects the
  global default label, and the augmented-vs-legacy
  lookup path. Legacy `pot1`/`coeff1` lookup remains for
  backward compatibility but is no longer the default
  once the augmented database is populated.
- `build_initial_potentials.py`: new (8.5).
- `bench_initial_potential.py`: new (8.6).

The database reader/writer is encapsulated in a small
helper module (proposed `src/scripts/initial_potential_db.py`)
so that any future format swap or schema-version bump is a
one-file change rather than a spread of edits across the
three scripts above.  The version table and the per-bump
field derivations that DESIGN 5.2.5 specifies live there
too, for the same reason.

- `src/scripts/potential_migrate.py`: future bulk
  schema-migration tool, rewriting an installed
  `share/atomicPDB/` tree in place.  Mirrors
  `guidance_migrate.py` (10) and `resource_migrate.py`
  (11), and like them is not in day-1 scope: the reader's
  in-memory migration plus the producer's next save
  already carries forward every file a run touches
  (DESIGN 5.2.5), so this tool is only needed for files
  no producer run will revisit.

The curation-manifest schema -- its dataclasses, the strict
`load_manifest_v2` and relaxed `load_structure_sources` readers,
and the `format_manifest` writer -- is likewise encapsulated in a
small leaf library, `src/scripts/curation_manifest.py`, imported
by the producer and both authoring tools; it depends only on
the lower libraries it validates against (`initial_potential_db`,
`guidance_db`) and carries the shared default-recipe and
default-run-setting helpers the authoring tools emit.  New
scripts: `curation_manifest.py` (the schema library) and
`expand_manifest.py` (the sketch-to-manifest authoring tool,
8.5); `cod_fish.py` gains complete-manifest emission (8.5).

Fortran: no changes for the Phase-1 chain or the Phase-2
base chain.  Imago consumes the same input file format;
the choice of initial potential is opaque to it.  The
Phase-2 follow-up (element-aware bispectrum, TODO C62)
requires extensions to `O_Input` (a new `bispecByElement`
parameter) and `loen.f90` (per-neighbor-element
accumulation in `computeBispectrumComponent` plus an
extended `fort.21` output format).  Those extensions are
scoped under DESIGN §5.9 and TODO D10 / C62 -- they are
not part of the Phase-2 base deliverable.

Shared modules: no changes. The new files live inside the
existing `share/atomicPDB/<elem>/` directories alongside
`pot1` and `coeff1`; no new top-level directory is
introduced.

### 8.8 Open Architectural Questions

Flagged here so DESIGN can pick them up rather than
litigating them inline:

- **Curation manifest format.** *Resolved (2026-05-11).* TOML,
  schema v1 (Phase 1), bumped to v2 in Phase 2 to carry the
  default tag, the database-wide `[characterization]` fingerprint
  recipe, and optional per-entry customizations.  Full schema,
  validation rules, cache layout, and COD-fetch contract are
  specified in DESIGN 5.7.  TOML was chosen so the manifest
  reader uses the same `tomllib` stdlib machinery as the
  per-element database file.
- **Phase 2 selection / interpolation method.** *Selection
  resolved (2026-05-19; decoupled from grouping 2026-06-17,
  C93); interpolation parked for Phase 3.*  The per-species
  database pick (DESIGN 5.6.5) runs for *every* species,
  independent of how it was grouped -- crystallographic,
  position-based (`-target`/`-block`), or environment-based
  (`-reduce`/`-bispec`) -- and is default-on, with
  `-nofingerprint` the opt-out.  The pick forms one
  order-independent representative per species and matches it
  against the element database: when the user chose an
  environment scheme it matches that family at the user's
  `sub_spec`; otherwise it reads the database's `preferred`
  record per family (5.2.2, the `[characterization]`
  convention).  The interpolation question (what to do when
  the best match exceeds the similarity floor) is parked for
  Phase 3; Phase 2 falls back to the default-tagged entry with
  a warning.  Full algorithm in DESIGN 5.6, parameter mapping
  in 5.10.

### 8.9 Matcher Protocol

The Phase-2 selection algorithm dispatches on a small
abstraction called a **matcher**.  Each matcher knows
exactly one descriptor family (e.g., reduce shell-codes,
bispectrum components) and exposes a uniform interface
so the species pass and the producer can call it without
caring which family it is.

**Location.**  The matcher protocol and its concrete
implementations live in `src/scripts/matchers.py`, a
neutral *library* module (not a CLI script, so it does not
add to script proliferation).  The protocol first lived
inside `makeinput.py`, but moved here once `makegroups.py`
needed `BispecMatcher`: keeping it in `makeinput` would
have forced `makeinput` to import upward from `makegroups`
(a cycle).  Every caller now imports it downward --
`makeinput.py` (`ReduceMatcher` / `ReduceStructureView`
for the reduce grouping), `makegroups.py` (`BispecMatcher`
for the sequential loen flow), and
`build_initial_potentials.py` (the `MATCHERS` registry).
This also stages the eventual split in which `makegroups`
owns all environment-based grouping.

**Protocol surface.**  Each matcher class exposes:

  Member                          Purpose
  -----------------------------------------------------
  name                            Matcher identifier
                                  (the string written
                                  into manifest
                                  `method` fields).
                                  E.g., `"reduce"`,
                                  `"bispectrum"`.
  needs_loen_run (bool)           True for matchers
                                  whose descriptor is
                                  computed by Imago
                                  (loen path), false
                                  for matchers that
                                  compute in Python.
                                  True means the
                                  descriptor is obtained
                                  by the sequential loen
                                  flow that `makegroups`
                                  orchestrates (DESIGN
                                  5.10), not in-process.
  default_similarity_floor (float) Per-matcher default
                                  distance threshold
                                  used by the
                                  fingerprint-match
                                  step (DESIGN 5.6.5).
                                  Atoms whose nearest
                                  manifest fingerprint
                                  is farther than this
                                  fall back to the
                                  default tag.  Users
                                  can override per
                                  scheme on the CLI.
  to_loen_input(sub_spec)         Translates a
                                  `sub_spec` inline
                                  table into the
                                  parameter dict the
                                  LOEN block of
                                  `imago.dat`
                                  expects.  Only
                                  meaningful when
                                  `needs_loen_run` is
                                  true.
  parse_loen_output(path,         Reads the enriched,
    sub_spec)                     self-describing
                                  `fort.21` of a loen run
                                  (DESIGN 5.10.3) into
                                  per-site records --
                                  each carrying the row's
                                  identity (element,
                                  species, type) plus its
                                  fingerprint vector.
                                  Only meaningful when
                                  `needs_loen_run` is
                                  true.
  compute_query(structure,        Python-side matchers
    sub_spec)                     only: computes
                                  per-atom fingerprint
                                  vectors from
                                  `StructureControl`
                                  in-process.  Loen-side
                                  matchers do not
                                  implement it -- their
                                  vectors come from the
                                  sequential loen flow
                                  (DESIGN 5.10), read off
                                  `fort.21` by
                                  `parse_loen_output`.
  distance(vec_a, vec_b)          Symmetric scalar
                                  distance in the
                                  matcher's descriptor
                                  space, used for both
                                  species bucketing
                                  and manifest-entry
                                  selection.
  representative(members)         Reduces a list of
                                  member-atom
                                  fingerprints into one
                                  representative
                                  fingerprint per
                                  species (DESIGN
                                  5.6.5 step 2).
                                  `BispecMatcher`
                                  returns the
                                  element-wise mean;
                                  `ReduceMatcher`
                                  returns the first
                                  member's shell-code;
                                  future matchers may
                                  use a medoid or any
                                  scheme appropriate
                                  to their descriptor
                                  space.  The protocol
                                  does not pin the
                                  choice, only the
                                  shape (members in,
                                  one fingerprint
                                  out).
  build_payload(vector)           Wraps one fingerprint
                                  into the dict stored
                                  as a
                                  `FingerprintRecord`
                                  payload (DESIGN 5.2,
                                  5.4): `BispecMatcher`
                                  emits `{values: ...}`,
                                  `ReduceMatcher` emits
                                  `{shell_code: ...}`
                                  (element-only, so the
                                  descriptor transfers
                                  across structures).
                                  The producer (the
                                  fingerprint harvest)
                                  calls it.
  extract_query_vector(payload)   The inverse: reads a
                                  stored payload back
                                  into the form this
                                  matcher's `distance`
                                  expects, so producer
                                  and consumer agree on
                                  field naming.

**Registry.**  `matchers.py` defines a module-level dict
mapping matcher names to matcher classes (imported by every
caller -- `makeinput.py`, `makegroups.py`, and
`build_initial_potentials.py`):

```python
MATCHERS = {
    "reduce":     ReduceMatcher,
    "bispectrum": BispecMatcher,
}
```

Adding a new descriptor family (e.g., element-aware
bispectrum, SOAP) is a new class plus a new dict
entry; no other code needs to change.  The
`initial_potential_db.load()` validator consults
`MATCHERS.keys()` to enforce per-element-database
rule 9 (unknown `method` is a hard error).

**Concrete Phase-2 matchers.**

- `ReduceMatcher` (`needs_loen_run = false`).  Wraps
  the existing reduce algorithm (DESIGN 5.6.4); the
  current in-place implementation in `group_reduce`
  is refactored to live behind this class so producer
  and consumer reach it through the same surface.
- `BispecMatcher` (`needs_loen_run = true`).  Maps
  `sub_spec = {twoj1, twoj2}` to the LOEN input
  block; parses `fort.21` rows into per-site records
  whose vector has `twoj2 + 1` components (the coupling
  channels `j` in `|j1 - j2| <= j <= j1 + j2`, with
  `twoj1 >= twoj2`).  Element-aware mode is gated by an
  optional `by_element` key in `sub_spec`, currently
  ignored (Phase-2 follow-up; DESIGN 5.9 and
  TODO).

**The pick is a per-species step, decoupled from
grouping.**  The fingerprint-based potential pick is not a
side effect of an environment grouping flag: it runs for
*every* species, however that species was grouped --
crystallographic, position-based, or environment-based
(the C93 decoupling; DESIGN 5.6.4/5.6.5).  It is on by
default and disabled per run by `-nofingerprint`.  Which
matcher and parameters the pick uses split by regime:

- *User grouped with an environment scheme* (reduce in
  makeinput; bispectrum is grouped upstream by
  `makegroups`).  That family and the user's `sub_spec`
  drive the match, reusing the per-atom descriptors the
  grouping pass already computed.  The database never
  overrules the user: a database lacking that `sub_spec` is
  a silent best-effort miss to the default entry, never an
  error.

- *Species are file-dictated* (crystalline or pre-assigned).
  The matcher carries no user `sub_spec`, so the database
  supplies it: each element's database marks one
  `preferred` fingerprint record per family, and the
  preferred `sub_spec` for a family is uniform across the
  whole database (the curation convention, DESIGN 5.7).  The
  pick reads the preferred record -- bispectrum if present,
  else reduce -- computes exactly one query, and matches.
  No search across families or sub_specs, and at most one
  loen run per structure.

This adds one protocol obligation beyond grouping: a
`needs_loen_run` matcher must be able to produce a query
for the pick's file-dictated branch.  It does so through
the same loen seam used for grouping (`to_loen_input` ->
loen run -> `parse_loen_output`), reusing a `makegroups`
run when one exists and otherwise paying one fast loen run.
The bispectrum compute is cheap enough that the consumer
simply pays it; optimizing it away is not warranted unless
it ever becomes a measured problem.

**Why this is architectural, not just design.**  The
matcher abstraction is what isolates the Imago Fortran
side from the manifest schema's growth.  Adding a
descriptor family does not touch `imago.f90` unless
the family needs new loen capability; conversely,
adding loen capability (element-aware bispectrum, a
SOAP path) does not touch the manifest schema or the
selection algorithm.  Listing the protocol here pins
that contract down before code lands.

---

