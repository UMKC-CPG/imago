## 9. High-Throughput Calculation Flights

This section specifies the infrastructure of VISION
Goal 4: shared machinery for submitting, tracking, and
harvesting batches of Imago calculations.  Its purpose
is that the scripts which decide *what* to compute --
the initial-potential database build (Section 8.5),
convergence sweeps, validation harnesses, and future
ab-initio molecular dynamics and high-throughput
screening -- do not each reinvent *how* to submit and
watch jobs on a cluster.  The flight dispatcher is named
**kaleidoscope**.

The layers and the four scripts/packages that realize
them:

- `imago.py` -- runs one calculation per invocation;
  both a CLI and a callable Python API (9.2).
- `ase_imago.py` -- an ASE Calculator,
  `ImagoCalculator`, adapting Imago to the
  materials-simulation community (9.3).
- `kaleidoscope/` -- a Parsl-based flight dispatcher that
  drives many calculations in parallel and/or series
  batches (9.4).
- `cod_fish.py` + `cif2skl.py` -- the structure-
  acquisition front-end: pull CIFs from the
  Crystallography Open Database, convert them to
  `imago.skl` (9.5).

Three VISION principles are the load-bearing
constraints.  Principle 8 (decouple adapter from
orchestrator) keeps 9.3 and 9.4 independent.  Principle
9 (domain-specific machinery lives at the adapter
layer; the flight layer is ordinary scientific
Python) keeps kaleidoscope free of materials-specific
coupling.  Principle 10 (complete-and-report at the
flight level) means one failed calculation never
fails the whole flight by default.

### 9.1 Layering and dependency direction

The dependency arrows point in one direction only, so
each layer can be replaced without disturbing the
others:

```
cod_fish.py --> cif2skl.py --> imago.skl
                                   |
   kaleidoscope/  --drives-->  makeinput.py --> inputs
        |                                          |
        +----------------- calls ---------> imago.py (API)
                                                   ^
                                                   |
                                   ase_imago.py (ImagoCalculator)
```

`imago.py` is the foundation: it has no dependency on
ASE, on Parsl, or on the flight layer.  The ASE
adapter and kaleidoscope both sit *above* it and call
*down* into it.  This is what lets the cluster jobs and
kaleidoscope run without ASE installed, and lets a
future orchestrator (Snakemake on top, a different
dispatch backend) slot in without touching `imago.py`
or the adapter.

### 9.2 imago.py: CLI and callable API

Today `imago.py` is a command-line driver: it stages
prepared input files, selects the gamma vs. non-gamma
executable, runs the Fortran binaries, collects and
renames outputs, checkpoints completed work, and
manages a lock file.  `imago.py` on its own performs a
plain SCF.

The refactor exposes that same orchestration as a
callable Python API, with the existing CLI reduced to a
thin wrapper over it.  The name stays `imago.py` (not a
separate `run.py`): the module is new, so there is no
namespace collision to avoid, and one obvious name for
"run an Imago calculation" is better than two.

The API offers two entry granularities, so a caller can
join at whichever level it already has inputs for:

- *Prepared-directory mode* -- given a run directory
  that already holds the Imago inputs (`imago.dat`,
  `structure.dat`, `scfV.dat`, kp files), run it as-is.
  No makeinput call; the caller (or a prior step)
  produced the inputs.
- *Structure-and-options mode* -- given a structure and
  a set of makeinput options, drive `makeinput.py` to
  build the run directory first, then run it.

Both return the same small result object
(success/failure, SCF iteration count, paths to the
output files such as the converged
`gs_scfV-<basis>.dat`).  Input *preparation* still lives
in `makeinput.py`; structure-and-options mode simply
calls it on the caller's behalf.

This API is the single seam every higher layer reaches
through, so its contract is deliberately Imago-native
and dependency-free.

### 9.3 ase_imago.py: the ASE Calculator adapter

`ImagoCalculator` subclasses ASE's `Calculator`.  It
translates between ASE conventions (an `Atoms` object,
a results dict keyed by ASE property names, eV/Angstrom
units) and Imago's native world (an `imago.skl`
structure, makeinput options, Hartree/Bohr), and runs
the calculation by calling the 9.2 API.

It is a *separate* module, not folded into `imago.py`,
for three reasons.  (1) Dependency isolation: `ase` is
a third-party package; keeping it out of `imago.py`
means the callable API, the cluster jobs, and
kaleidoscope do not require ASE to be installed.  (2)
VISION Principles 8 and 9 treat ASE as a swappable
adapter, with domain-specific machinery confined to
this layer.  (3) Contract mismatch: the native API is
Imago-shaped while a `Calculator` must be ASE-shaped;
separating them lets each stay clean.

The module is named `ase_imago.py`, *not* `ase.py`: a
flat module named `ase.py` on the scripts path would
shadow the real `ase` package on import.  It stays a
single flat module: `ImagoCalculator` is one class that
exposes many ASE properties (energy, forces, stress,
charges, dipole, and Imago specialties such as DOS,
bands, and bond order as custom result keys) and plugs
into ASE's optimizer, MD, and analysis ecosystem -- all
of which is *one* calculator, not many entry points.
It would be promoted to an `imago_ase/` package only if
auxiliary adapter modules later accrete (a dedicated
DOS/bands adapter, an `ase.db` writer), the same
trigger-based split policy as Section 7.

Committing to ASE buys the materials-community
interoperability VISION Goal 4 describes -- LAMMPS,
ASE's MD integrators for future AIMD, and acceptance by
ASE-consuming workflow tools.

The `Atoms` -> Imago structure translation splits along
the ASE boundary, so that no ASE dependency leaks into
the core:

- `structure_control.py` gains an **ASE-free factory**
  that builds a `StructureControl` from plain arrays
  (lattice vectors, fractional coordinates, element
  symbols).  This is the genuinely shared, broadly
  reused primitive; it has no knowledge of ASE.
- The small **ASE-specific step** -- reading those
  arrays off an `Atoms` object -- stays here at the
  adapter layer.

This matters because `structure_control.py` is imported
by nearly every script (Section 7); putting ASE-domain
machinery there would risk making the whole toolchain
ASE-dependent the first time someone added an `import
ase` for an `isinstance` check or to *construct* an
`Atoms`.  Keeping the factory ASE-free and the
`Atoms`-reading glue at the adapter layer honors
Principle 9 and keeps `import ase` confined to the
modules that genuinely need it.  `cif2skl.py` (9.5)
reuses the same factory.

### 9.4 kaleidoscope: the flight dispatcher

`kaleidoscope/` is a Parsl-based package that drives a
*set* of calculations.  Given a flight specification
(which structures, with which makeinput options), it
dispatches the per-structure work -- makeinput to build
inputs, then the 9.2 `imago.py` API to run -- across
SLURM via Parsl, handling both embarrassingly parallel
sweeps (thousands of independent SCFs) and tightly
iterative inner loops (adaptive convergence, future
AIMD) under one model.

Kaleidoscope dispatches a *unit of work* through a
pluggable wingbeat seam.  The default wingbeat is the
`imago.py` API directly -- the flight layer is
ordinary scientific Python (Principle 9), and most
flights (the database build, convergence sweeps) need
nothing more.  But a unit may also be dispatched
*through the ASE adapter* (for ASE-MD or ASE relaxation
semantics), or through a future adapter, and a single
flight may blend wingbeats -- some units plain Imago
SCF, others adapter-wrapped -- so that Imago
calculations can be mixed with other ASE-compatible
calculations and dispatch activities under one flight.
Keeping the wingbeat pluggable is what lets new adapters
and new blends slot in without changing kaleidoscope's
dispatch core (Principle 8).

Per Principle 10, kaleidoscope records and surfaces
per-job outcomes (converged, non-converged,
cluster-side loss, post-processing error) but does not
abort the flight on a single failure; the client
script decides whether the aggregate result is
acceptable for its scientific purpose.  It is a package
(not a flat module) because it carries real substance:
dispatch, status tracking, harvest hooks, and workspace
management (9.6).

**Cluster dispatch is configuration, not code.**  The
mapping onto SLURM lives entirely in the flight's Parsl
`Config` (DESIGN 6.2.3): the same dispatch core serves a
laptop, an interactive node, and a batch allocation, and
only the `Config` changes.  Two cluster topologies are
both supported because they suit opposite regimes (VISION
Goals 4 and 7):

- **One shared allocation (pooled).**  Parsl requests one
  (optionally auto-scaled) block of nodes and streams many
  units through its workers.  Best for many small, similar
  units -- the convergence sweeps and the database seed.
- **One scheduler job per unit.**  Each unit is its own
  SLURM submission.  Best for large or heterogeneous units
  -- future MPI/GPU solves of differing size -- where a
  single uniform worker slice would waste resources.

No client hand-writes a SLURM script.  A `Config` is
assembled from three layers: a per-site resource-control
file (queues, account, per-node cores and accelerators,
and the commands a worker runs to bring up the imago
environment), a few per-run choices (topology, partition,
nodes, walltime), and the per-unit resource request that
the resource-and-cost dataspace (section 11) predicts.  A
generator fills the defaults and surfaces only the
decisions that are genuinely the user's.  Right-sizing
*heterogeneous* parallel units -- routing each to a block
sized for it -- needs per-size executors keyed on a cost
hint and is staged with section 11, not built up front.
How those layers are settled -- the rc-file home, the CLI choices,
the right-sizing deferral, and the generator's home -- is recorded
in DESIGN 6.2.11, resolving the questions once gathered in 9.8.

**The resource-control file is about the cluster, plus a bounded
set of job-class defaults.**  Most of the per-site file is cluster
fact -- the queues, account, per-node cores and memory capacity,
and the environment bring-up -- true no matter what runs.  The
remaining settings size a *job*, and there are only three job
CLASSES on the cluster, not one per builder: a **worker** (a
single calculation), an **orchestrator** (a driver that
prepares units and fans them out to workers, DESIGN 6.2.11), and
an **md** job (an external molecular-dynamics program run under
MPI as many ranks on one node).  A future producer that runs as a
driver is an instance of the orchestrator class -- it reuses the
one orchestrator shape, overriding on the command line if it
differs -- so the file grows by job class (bounded), never by
orchestrator instance.  Each class carries a single site-default
resource shape (the worker sizing, and small `orchestrator` and
`md` groups), overridable per run.  These hand-set shapes are
transitional: as the resource-and-cost dataspace (section 11)
learns to predict a job's memory and walltime from its problem
size, the per-job *requests* migrate out of the file toward
prediction, leaving it closer to pure cluster fact -- which is
why per-node memory is a capacity ceiling, not a request.

**The file is the site's scheduler truth, not kaleidoscope's
alone.**  The md class exists because `condense.py` writes a
LAMMPS submission file, and a script that emits a batch job needs
the same queues, account and per-node facts a flight does.
Recording those separately in each script's own `*rc.py` would
leave one fact written down in several places with nothing to say
which copy had gone stale, so every Imago script that submits
work reads the cluster facts from this one file, and keeps in its
own `*rc.py` only what is not about the cluster.

The reader that performs that load sits in kaleidoscope beside
the dispatch builders, and imports no Parsl: the flight layer
defers that import to the point of use.  A script may therefore
share the reader without taking on the dispatcher's
requirements, and a LAMMPS input builder reads the site file
without depending on a flight layer it never calls.  That is a
property to keep deliberately rather than an accident to rely on
-- it is what lets the two submission-file generators live
together, where a reader looking for one will find the other.

The md class carries its own bring-up rather than reusing
`worker_init`, because `worker_init` starts imago and an external
MD program does not need it.  That separation is what keeps the
install location of a program Imago merely *launches* out of
`src/` entirely: a site points the md bring-up at wherever it put
LAMMPS, and no path to it appears anywhere in the source.

### 9.5 Structure acquisition: cod_fish.py + cif2skl.py

Structure acquisition is a front-end, separate from the
flight dispatcher, in two small CLI tools.  Both lean on
existing services rather than reinventing them: COD's own
HTTP query endpoint for search, ASE for CIF parsing, and
Imago's own `apply_space_group` for symmetry expansion.
Neither tool adds a dependency beyond `urllib` (standard
library) and `ase` (already required to read CIF).

**`cod_fish.py` -- COD acquisition front-end.**  Four
verbs, all thin wrappers over COD endpoints; it keeps no
local database and writes no SQL of its own:

- `get <cod_id> [--revision REV]` fetches one structure's
  CIF via `urllib` and is **strict**: with `--revision`
  it verifies the CIF's `$Revision:$` and refuses on a
  mismatch; a network/COD failure or a missing pinned
  revision errors rather than silently substituting a
  different revision (the reproducible path the producer
  and a manifest `cod_id` use; matches DESIGN 5.7).
- `search --elements E [E ...] [--text AUTHOR]
  [--max-extra K]` queries COD's `result.php` and prints
  a **numbered** candidate table (cod_id, formula /
  mineral / common name, spacegroup + number, the six
  cell parameters, volume).  Exact composition is the
  default: the query sets the distinct-element count
  bounds to the length of the element list
  (`strictmin = strictmax = len`), so `--elements Si`
  returns single-element Si phases, not every
  Si-containing compound; `--max-extra K` loosens the
  upper bound to admit up to K further elements.  Search
  also writes the result set to a small session file in
  the working directory so later verbs can refer to rows
  by their **index** rather than their eight-digit id.
- `pin <index|id> [...]` resolves the chosen rows'
  revisions (fetching only those few) and prints a complete,
  ready-to-read sketch manifest: a `schema_version` header
  plus one `[[reference_solid]]` stub per structure, each
  with `cod_id`/`cod_revision` filled in and a `reference_id`
  derived from that CIF's own metadata --
  `<formula>_<H-M symbol>_<IT number>_<year>`, e.g.
  `si_fd-3m_227_2010`.  The year both dates the entry and
  separates phases that share a space group (4H and hcp
  silicon are both P 6_3/m m c); a residual name clash gets
  a trailing counter so every id stays unique (manifest rule
  5).  Each stub also carries two discovery hints read from
  the same CIF -- the composition (`elements`) and a
  `source_description` (chemical name + space group + year) --
  which the authoring tool uses to auto-fill each
  customization's element and description so the curator
  invents neither.  The two part ways in the finished
  manifest: `elements` is a transient, non-schema hint the
  producer ignores and the finished manifest omits, while
  `source_description` is *persisted* as a `reference_solid`
  field (DESIGN 5.7), the structure-level description the
  harvest qualifies per environment.  So `cod_fish.py pin
  <ids> > sketch.toml` writes a sketch the authoring tool reads
  directly.  This is the bridge from browsing to a reproducible
  pull; indices come from the saved search, so a student never
  retypes long ids, and the auto-named id makes a wrong pick
  obvious.
- `rank` (or `search --rank`) is **advisory triage**, not
  validation: when a composition has many COD entries it
  annotates and orders them by interpretable signals
  drawn only from the returned metadata -- ambient vs
  high-P/T conditions, presence of a mineral/common name,
  spacegroup consensus across the candidates, and
  cell-volume-per-formula-unit outliers -- and prints the
  reasons so the curator decides.  It narrows "which of
  these is the real phase," it does not answer it.

Discovery (`search`/`rank`/the index session) is kept
strictly separate from acquisition (`get`/`pin` by pinned
id+revision): a manifest only ever pins an id and a
revision, so reproducibility never depends on a search.

**`cif2skl.py` -- CIF to `imago.skl`, preserving the
space group.**  An `imago.skl` is *not* a flat P1 list of
atoms: it stores the asymmetric unit plus a space-group
token, and `read_imago_skl`'s `apply_space_group`
regenerates the full cell.  Preserving the space group
matters for correctness, not just compactness -- the
Brillouin-zone integration samples the irreducible wedge
*using that space group*, so flattening a crystal to P1
would silently corrupt every k-point-dependent result
(the same hazard `makegroups.py` guards against).  So the
converter recovers the CIF's space group rather than
discarding it:

1. ASE parses the CIF (`ase.io.cif`), which yields the
   authored asymmetric unit (the raw `_atom_site_*`
   list), the cell, the IT number and origin setting, and
   -- read the ordinary way -- the fully symmetry-expanded
   cell.  This is the only step that touches `ase`, and it
   spares us a hand-written CIF parser (CIF's `loop_`
   blocks and symmetry expansion are exactly what ASE
   already handles).  Genuine partial/mixed occupancy is
   refused for now; a refined occupancy within a small
   tolerance of 1 (e.g. 0.9999, a rounding on a physically
   full site) counts as full.
2. The space group is resolved by **verification, not by
   parsing operation tables**.  The `spaceDB` entries for
   the CIF's IT number are the candidate settings (the
   `<IT#>_a`, `<IT#>_b`, ... variants, ordered by ASE's
   reported origin setting so the likely one is tried
   first).  For each candidate the authored asymmetric
   unit is written with that `space` token and run through
   `apply_space_group`; the variant whose regenerated cell
   matches ASE's full expansion (atom count and positions,
   up to lattice translation and permutation, within a
   tolerance) is the answer.  This reuses Imago's own
   symmetry engine as the judge, so no `spaceDB` operation
   set is ever parsed or canonicalized, and the origin
   choice falls out of the match (translations are
   origin-dependent).  It is the automated form of the
   established manual practice -- default to `_a`, check
   the resulting structure, try the others if it is wrong.
3. On a unique match the skeleton is written as the
   asymmetric unit plus that token.  No candidate
   verifying is a **hard error** that names the IT number
   and the tried variants; a `--space <token>` override
   forces a specific setting (still verified).  P1
   fallback is deliberately *not* offered for a crystal,
   since it would reintroduce the corruption above.

No symmetry library (e.g. `spglib`) is added: the CIF's
symmetry is taken as authored (ASE reports it) and
checked against Imago's expansion, rather than
re-derived.  The ASE-free `StructureControl` factory
(9.3) remains the shared primitive for genuinely P1
inputs and the ASE adapter; `cif2skl`'s symmetric path
writes the asymmetric unit and token directly and
verifies through `apply_space_group`.

Splitting acquisition from kaleidoscope keeps the flight
layer agnostic about *where* a structure came from:
kaleidoscope consumes `imago.skl` files, whether they
came from COD via this front-end, from a hand-authored
`structure_path`, or from any other source.

### 9.6 Organizational layout (flight workspace)

A flight that touches hundreds or thousands of
structures needs a directory and naming scheme so the
inputs and outputs do not become an unnavigable mess.
A flight owns a workspace rooted at a single
directory, keyed throughout by a stable per-structure
id (e.g., a COD id or a curation `reference_id`).
The layout is pinned in DESIGN 6.2.4 (the id
charset/uniqueness rule, the `<calc>` tag format, and
the `status.toml` schema); the shape is:

```
<flight_root>/
  flight.toml            What to run + global options.
  structures/<id>/       Acquired inputs.
      <id>.cif
      <id>.skl
  wingbeats/<id>[/<calc>]/     One working dir per calculation:
      <makeinput inputs: imago.dat, structure.dat,
       scfV.dat, kp-*>
      <run outputs: gs_scfV-<basis>.dat, imago.out>
      cache_key.toml      Cache identity snapshot.
      result.toml         Wingbeat-persisted native result.
      status.toml         queued / running / done / failed /
                          lost, plus detail and timings.
  results/               Harvested / aggregated outputs.
  logs/
```

A single structure may host more than one calculation
(e.g., different bases or property runs), hence the
optional `<calc>` level under `wingbeats/<id>/`.

This layout also serves as the producer's content-keyed SCF
cache, so the producer needs none of its own (DESIGN 5.7): a
kaleidoscope `wingbeats/<id>/` directory *is* a cached run,
so cache-hit/miss logic becomes "is there a completed
run directory for this id whose inputs still match?"

The cache is a **general kaleidoscope feature**, split
into mechanism and policy so that generality does not
cost correctness:

- *Mechanism (kaleidoscope).*  Write a key snapshot into
  the run directory, compare it on the hit-test, skip a
  run whose snapshot still matches, and resume a
  flight over already-completed runs.
- *Policy (client).*  The client supplies the *key fields* -- only it
  knows which inputs define identity for its calculations.  The
  database producer declares its key as the SCF convergence limit plus
  the resolved `structure.dat` bytes (DESIGN 5.7): the inputs that
  settle *which calculation this is*.  Each swept k-density is its own
  unit with its own run directory, so the mesh never enters the key.

This keeps kaleidoscope from guessing input identity (a too-broad key
risks false hits and wrong results; a too-narrow key risks needless
re-runs) while still giving every flight one cache implementation.  The
boundary with `imago.py`'s existing checkpointing is clean: `imago.py`
resumes *within* a run directory; kaleidoscope decides whether to
*launch* the run directory at all.

**The key asks "the same calculation?", not "still good?" (VISION 16).**
The engine build stays out of it.  A rebuilt engine does not make a
stored potential wrong -- that potential is a starting point every later
SCF re-converges -- while keying on the build would discard every stored
result each time the code was touched, which is an expensive answer to a
question nobody asked.  So the build identity is *recorded* -- a field
in the `status.toml` each run directory already carries, where a curator
can read later what produced a number -- and it is never *compared*.
It is not a run option either: it reaches neither makeinput nor imago,
so it rides on the unit rather than in the options dictionary those
tools are handed (DESIGN 6.2.10).  What stands in for the automatic
guard is a
report: the driver prints its reuse plan before it spends anything --
which units it will reuse, which it will run, and why -- and re-running
is requested outright rather than inferred from a file that changed.

**Two tiers, and reclaiming the larger one.**  A run
directory spans two filesystems.  The *kept* tier is the
directory itself -- staged inputs, `result.toml`,
`status.toml`, `cache_key.toml`, the SCF potential, the
log.  The *scratch* tier sits behind the `intermediate`
symlink that `imago.py` creates, pointing at a temporary
area, and holds the engine's working files.  Scratch
dominates: measured at seed scale it was 99.7% of the
bytes, almost entirely the HDF5 that carries the
wavefunctions, against a couple of hundred kilobytes of
kept files per calculation.

Reclaiming it is split exactly as the cache is, and for
the same reason -- only the client knows when a finished
run is finished *with*:

- *Mechanism (the reclamation tool).*  Walk a root,
  resolve each run's scratch, preview it, and remove what
  a policy marks reclaimable.
- *Policy (client).*  Decide when a unit's scratch is
  spent.  The k-point producer is done with a rung once
  its `result.toml` lands; a client that post-processes
  wavefunctions is not done until that step has run.

Unlike the cache, the mechanism sits *beside* kaleidoscope
rather than inside it.  Reclamation reads imago's own names
-- the `intermediate` link, the lock file, the completion
marker -- out of `imago.py`, and within kaleidoscope the
one place engine knowledge belongs is the wingbeat (9.4),
the pluggable piece that knows how to run a unit
(Principle 9: domain-specific machinery lives at the
adapter layer).  Reclamation is not a way of running a
unit, and the dispatch core beneath the wingbeat names no
imago file at all.  So the tool stands on its own, and all
three layers reach it from the client side.

Scratch is not only a flight's problem, though.  An
ordinary `imago.py` run plants the same `intermediate`
link and leaves the same tens of megabytes behind, and
those runs -- a student's job directory, a hand-driven
convergence test -- are the common case rather than the
exception.  Reclamation therefore recognizes two kinds of
root and handles exactly one per call: a *workspace*,
whose units prove completion in `status.toml`, and a *job
tree*, whose runs prove it by holding no `imagoLock` and
ending their `runtime` log with the completion marker.

- `src/scripts/tidy_scratch.py`: the standalone
  reclamation tool -- the home of the logic, which the
  producer's `--clean-after` (sweep once the harvest is
  written) and `--tidy-run` (prune each unit as it lands)
  both call rather than reimplementing.  The in-flight
  prune reaches it through the `on_outcome` hook a flight
  already fires, so it is a producer wiring and adds
  nothing to kaleidoscope.  Design in DESIGN 6.2.12,
  including the
  five refusals that hold for every root (never the run
  directory, never an unfinished unit, never a link out of
  the scratch area, never a symlink descended while
  walking, and never a tree that holds another run's
  scratch -- scratch mirrors the run path, so a nested run
  directory nests its scratch too), the two the job tree
  adds (never a run that has not declared completion, never
  descending into a workspace from a job tree), and the
  dry-run-by-default rule.

### 9.7 Clients, and the producer relationship

Kaleidoscope's clients are the *what-to-compute*
scripts: `build_initial_potentials.py` (the
initial-potential producer, C48),
`bench_initial_potential.py` (the validation harness,
C50), `basis_tests.py` (the runner of candidate bases over
the reference systems, 16.7 / DESIGN 22), and the future
AIMD and screening flights.

**What two clients share moves into a library when the
second one needs it.**  The producer was the first client
and holds routines that are not about the potential
database at all: turning a manifest declaration into a
structure file is one.  When another client needs such a
routine it is moved, with its tests, into a leaf library
that both import (`curation_manifest.py` left the producer
in this way; `reference_structures.py` is the second).  No
client imports another client.  The other course --
turning the producer round, so that the potential database
is one use of a general program underneath -- was
considered on 2026-12-05 and deferred: with one client the
shape of a general program is a guess.  The basis test
runner is the second client, and what it had to copy or
imitate from the producer is the evidence to decide on
(task AB17).

This reshapes the producer.  As currently written,
DESIGN 5.7 / PSEUDOCODE 11.4 / ARCHITECTURE 8.5 have
`build_initial_potentials.py` run reference SCFs itself,
with its own COD fetch and its own per-solid cache.
Under this section the producer instead becomes a
kaleidoscope *client*: it hands kaleidoscope the curated
structures and the makeinput options, lets kaleidoscope
run and track the batch, and then harvests the converged
potentials from the run directories.  The converged `scfV`
output carries every potential type in the material (a
`NUM_TYPES` header + per-type Gaussian blocks under a
`TOTAL__OR__SPIN_UP` channel); the harvest selects each named
site's type block and takes its coefficients and alphas
together (the site's type number comes from the `datSkl.map`
described below; the producer runs non-spin, so the
`TOTAL__OR__SPIN_UP` channel is the total potential -- spin
handling is deferred; see DESIGN 5.7 / PSEUDOCODE 11.4).
Those three
producer sections will be revised to delegate to
kaleidoscope once this section stabilizes; that
revision is tracked as follow-up work, not performed
here.

The harvest contract reads one companion output beyond the
converged `scfV`.  Because the producer-derived entry label
encodes the OLCAO `(species, type)` of each harvested site
(DESIGN 5.2.1), and those numbers are assigned by makeinput
during input preparation rather than known at manifest
time, the harvest stage needs them back at storage time.
Rather than add a new output, the producer co-opts the
`datSkl.map` file makeinput already writes (the sorted-dat
to skeleton atom-number mapping): it gains three columns
carrying each site's element, `atom_species_id`, and
`atom_type_id`.  The harvester looks up the manifest
entry's `atom_site` (a skeleton-numbering index) and reads
its `(species, type)` straight off the map.  The assigner
thus records its own verdict where the run lives, and the
harvest stage reads it back to mint the storage label
without re-parsing the run's Imago input.  This keeps the
makeinput/harvest interface explicit: the run produces the
numbers, the producer only consumes them.  The
producer-side change is tracked as TODO C87.

One seam this section once left open -- how the producer
*supplies* the dispatch `Config` (9.4) -- is now closed by
C100.  The producer no longer forces a local executor: it
turns its dispatch choice into a flight `Config` through
kaleidoscope's shared generator and lets the driver
auto-select Local versus Parsl (9.4; DESIGN 6.2.11), so the
seed and database builds reach the scheduler rather than
running one calculation at a time on a login node.
Scheduler dispatch is the default -- a run with no site rc
file present is a configuration error, not a quiet local
fall-back -- and an in-process local run is the deliberate
opt-out that tests, a laptop, and the materialize pre-flight
request explicitly (DESIGN 6.2.11, decision 2).  The wiring is
settled in DESIGN 6.2.11 -- the tiered site rc file, the
per-run CLI choices, the `Config` generator's home in
kaleidoscope, and the uniform-slice deferral of right-sizing --
and the code is C100 (done).

The producer's interaction with kaleidoscope is not always a
single fan-out.  The predict-then-verify convergence search
(DESIGN 3.12) runs the k-point rungs as an adaptive climb: the
producer launches every material's seed rung (a small grid for
a confident prediction) at once, then collects rungs as they
land and, for each landing, reads that one material's energies
back, decides its next mesh, and launches it -- so a material
climbs on the instant its own rung lands and no material waits
on another, until each converges or hits a ceiling.  This makes
the producer an *iterative* kaleidoscope client -- a running
stream of sends and collects -- rather than a single-batch one.
Its only addition to the flight layer is a small, additive one:
the dispatch's two phases, send-off and collect, exposed as
separately callable steps (DESIGN 6.2.3).  It adds no dispatch-
side domain machinery -- each unit is still a flat, independent
`CalcUnit`, and the loop that reads energies and chooses the
next mesh lives entirely in the producer's Python.  That is
precisely the division Principle 12 draws -- dependent, per-unit
iteration in client code, the dispatcher dumb -- so the climb
needs only the producer driving kaleidoscope one rung at a time.
The verify step of the guidance dataspace (section 10) is
correspondingly a confidence-gated grid-or-climb, not a single
fixed grid.

### 9.8 Open architectural questions

Most of the early questions are resolved and recorded
in the subsections above: the callable API offers both
a prepared-directory and a structure-and-options entry
(9.2); the run-reuse cache is a general kaleidoscope
*mechanism* with client-supplied *key fields* (9.6);
the ASE adapter stays a flat `ase_imago.py` (9.3); the
`Atoms`-to-`StructureControl` translation splits into
an ASE-free factory in `structure_control.py` plus
adapter-layer glue (9.3, 9.5); and kaleidoscope
dispatches through a pluggable wingbeat seam, defaulting
to `imago.py` but able to use the ASE adapter or future
adapters (9.4).

The **workspace scheme (9.6)** was deferred here and is
now resolved: the stable-id convention, the `<calc>`
tag format, and the `status.toml` schema are pinned in
DESIGN 6.2.4 (with each `wingbeats/<id>[/<calc>]/` cache
directory carrying `cache_key.toml`, `result.toml`, and
`status.toml`).

What remains open:

- **Producer-section revisions (9.7) -- RESOLVED (C69).**
  DESIGN 5.7, PSEUDOCODE 11.4, and ARCHITECTURE 8.5 have
  been rewritten so the producer delegates SCF to
  kaleidoscope: it materializes each reference structure
  (a thin local read, or a one-shot fetch of the pinned
  COD revision), builds a predict-then-verify flight,
  dispatches one flat batch, harvests each solid's
  converged grid point, and contributes that point back to
  the guidance dataspace (section 10).  The bespoke
  per-solid SCF cache is gone; kaleidoscope's run-reuse
  cache (9.6) subsumes it.  The matching code is TODO C74.

- **Cluster dispatch configuration (9.4) -- RESOLVED
  (DESIGN 6.2.11).**  The four decisions are settled:
  - **Site-config home.**  A dedicated, tiered `*rc.py`
    resource-control file (pure data, like every other
    `*rc.py`) -- a tiny required core (queues, `worker_init`,
    and account where the cluster demands one) with every
    performance and advanced knob optional and defaulted --
    rather than a section of `imagorc`.  A separate tool,
    `cluster_probe.py`, reads the discoverable tiers off the
    scheduler and node hardware (`sinfo`, `scontrol`,
    `lscpu`) and emits a starter file, leaving the
    non-discoverable required core as blanks to complete.
  - **Per-run choices.**  CLI flags (`--dispatch`,
    `--partition`, `--nodes`, `--walltime`) defaulting from
    the rc file, with an optional resolved-config file
    written beside the run for a reproducible record.  The
    command-line default is `slurm-per-job`: on a cluster the
    producer and seed reach the scheduler with no flags, and
    a run with no settings file is a configuration error
    rather than a quiet local fall-back.  `local` is the
    deliberate opt-out (no settings file, no `Config`), which
    the test suite and laptop sessions request explicitly.
  - **Per-unit right-sizing.**  Deferred: both shapes give
    every unit a uniform slice now; right-sizing waits for
    a parallel imago and the section-11 cost predictor that
    would feed it.
  - **Generator sharing.**  The `Config` generator lives in
    `kaleidoscope`, the dispatcher every flight already
    imports, so the producer and future clients share one
    copy.

  Recorded at VISION Goals 4/6/7 and DESIGN 6.2.11; the
  producer change-over and the generator are TODO C100.

- **Reclaiming a retired chain's workers -- DESIGNED,
  deferred (DESIGN 6.2.11).**  As the k-point climb retires
  materials, the pooled block goes on holding cores whose
  workers now have no work; handing those freed cores to the
  chains still climbing lets a late, expensive chain finish
  on several cores instead of one.  It is distinct from the
  per-unit right-sizing above -- it predicts nothing, merely
  handing out what retirement has demonstrably freed -- and,
  like right-sizing, waits on a parallel imago.  The producer
  keeps the core count itself (Parsl counts busy workers, not
  cores), so it needs no dispatch-side machinery; the design,
  the safety argument, and the three disciplines that keep
  the climb's wait-for-any code able to grow it are all in
  DESIGN 6.2.11.

