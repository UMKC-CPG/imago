## 6. High-Throughput Calculation Flights

This section holds the algorithm- and contract-level
designs for VISION Goal 4, whose architecture is laid
out in ARCHITECTURE 9 (the layering, the four
scripts/packages, and the load-bearing VISION
principles).  Where ARCHITECTURE 9 says *what* each
layer is and *why* the boundaries fall where they do,
this section says *how* each one behaves in enough
detail to implement.

The designs land incrementally, one subsection per
TODO item, in dependency order: 6.1 is the `imago.py`
callable API (TODO D11), the foundation every higher
layer reaches through; the kaleidoscope dispatcher (D13),
the ASE adapter (D12), and structure acquisition (D14)
follow in later subsections.  Note the section-number
offset from ARCHITECTURE: DESIGN 6 corresponds to
ARCHITECTURE 9, just as DESIGN 5 corresponds to
ARCHITECTURE 8.  The mapping is by name and
cross-reference, not by number.

### 6.1 imago.py callable API

This subsection designs the refactor of ARCHITECTURE
9.2: turning today's command-line-only `imago.py`
driver into a callable Python API, with the CLI reduced
to a thin wrapper over it.  The API is the single seam
every higher layer (the ASE adapter, kaleidoscope, and
through it the database producer and the bench harness)
reaches through, so its contract is designed first and
deliberately Imago-native and dependency-free.

#### 6.1.1 What the first client needs

The API's first real client is the initial-potential
database producer (`build_initial_potentials.py`, C48,
running *through* kaleidoscope, ARCHITECTURE 9.7).
Designing the result object against that client's
concrete needs keeps the contract shaped by use rather
than by guesswork.  The producer, per the harvest
contract settled in 5.7 and ARCHITECTURE 9.7, needs the
API to tell it:

1. **Did the SCF converge?**  A clear converged /
   not-converged / failed verdict.  A non-converged or
   crashed reference run must never be harvested into
   the database, and per VISION Principle 10 the
   flight must learn this as *data* (a result it can
   record and skip), not as an exception that aborts
   the whole batch.
2. **Where is the converged potential?**  An absolute
   path to the converged `scfV` output file (the
   `<edge>_scfV-<basis>.dat` that today's `manage_output`
   writes from `fort.8`).  That file carries the potential
   for *every* OLCAO potential type in the material, not one
   bare coefficient block: a `NUM_TYPES` header, then a
   `TOTAL__OR__SPIN_UP` channel listing each type as a count
   line plus that many Gaussian-term lines (a redundant
   `SPIN_DN` channel follows -- the producer runs non-spin,
   so the `TOTAL__OR__SPIN_UP` channel *is* the total
   potential and the `SPIN_DN` copy is ignored; spin handling
   is deferred).  The harvest selects the named site's type
   block -- its type number read from `datSkl.map` (9.7) --
   and takes columns 1 and 2 of each term as the coefficient
   and its alpha.  Those alphas equal the basis input the
   producer fed makeinput -- the consistency "converged
   `scfV` matches input `scfV`" (5.7) names -- so coefficients
   and alphas are read together from the one converged block.
3. **Under what conditions did it run?**  The SCF
   settings actually used -- basis, k-point spec,
   convergence threshold, Imago build commit -- so the
   producer can fill the provenance fields of 5.2, and so
   kaleidoscope can form its run-reuse cache key (the SCF
   convergence limit plus the resolved structure bytes;
   ARCHITECTURE 9.6).  The build commit is wanted here for
   the provenance record only -- it is written down beside
   each run and never compared (6.2.5).
4. **How much work did it take?**  The SCF iteration
   count, both for the producer's run log and for the
   20%-iteration-reduction validation harness (5.8).

These four needs map directly onto the result object's
fields (6.1.2).  Nothing here is producer-specific in a
way that pollutes the contract: every field is a
plain fact about an Imago run that any client (a
convergence sweep, the ASE adapter reporting `energy`,
a future AIMD step) would also want.

#### 6.1.2 The result object

A single small, immutable result object is returned by
both entry modes (6.1.3).  It is a plain dataclass with
no ASE, Parsl, or makeinput dependency -- an
Imago-native record of one run's outcome.

```
ImagoResult
  status            RunStatus enum (see below)
  success           bool: True iff status is CONVERGED
  run_dir           absolute path to the run directory
                      (the project home, where named
                       outputs are written)
  temp_dir          absolute path to the intermediate
                      (IMAGO_TEMP-mirrored) working dir
  scf_iterations    int | None: SCF cycles to reach the
                      convergence threshold; None when
                      no SCF ran (e.g. -scf no) or when
                      the count could not be parsed
  converged         bool: SCF reached its threshold
                      (distinct from "ran without
                       crashing"; see status)
  reused_checkpoint bool: True if within-run-dir
                      checkpointing short-circuited some
                      or all of the work (6.1.5)
  total_energy      float | None: harvested total energy
                      in Hartree, when available; the
                      ASE adapter (D12) converts to eV
  measured          MeasuredQuantities | None: scalar
                      electronic-structure quantities plus
                      the resolved k-point mesh, harvested
                      from the converged SCF output (see
                      below).  None for
                      runs that did not converge or for
                      job types that do not compute
                      them.  Used by the guidance-
                      dataspace harvest (DESIGN 7.8)
  outputs           dict[str, str]: logical name ->
                      absolute path for each output file
                      produced (e.g. "scfV", "energy",
                      "iteration", plus property-specific
                      keys like "tdos", "bond"); the
                      producer reads outputs["scfV"].  Also
                      "structure" -> the run's expanded
                      full-cell skeleton (makeinput's
                      imago.fract-mi: every atom explicit,
                      space group 1, at the run's sorted
                      numbering), and "datSkl_map" -> the
                      sorted<->skeleton atom map.  The
                      reduce fingerprint harvest (5.7) reads
                      this pair: the expanded skeleton gives
                      the geometry its shells need, and the
                      map turns a manifest atom_site
                      (skeleton numbering) into the row of
                      that structure.  Both are present only
                      when the run went through makeinput
  job               echo of identity: edge, job_name,
                      basis_scf, basis_pscf
  runtime_seconds   float: wall-clock time of the run,
                      for kaleidoscope's status.toml
  message           human-readable summary or error text

MeasuredQuantities
  gap_ev               float | None: band gap in eV,
                         read from the eigenvalue
                         spectrum; 0.0 for metals; None
                         when not computed (closed-shell
                         molecular runs that skipped the
                         analysis, unsupported job types)
  gap_kind             str | None: "direct" / "indirect" /
                         "none"; "none" iff gap_ev == 0.0
  spin_polarization    float | None: fractional spin
                         polarization at the Fermi
                         level for metals; 0.0 for
                         closed-shell non-magnetic
                         systems
  total_magnetization  float | None: total magnetic
                         moment per formula unit in Bohr
                         magnetons; 0.0 for non-magnetic
  kpoint_mesh          list[int] | None: the resolved
                         axial k-point counts
                         [n_a, n_b, n_c] that imago
                         selected for this run
                         (PSEUDOCODE 4c.6).  This is the
                         mesh's identity: two runs with an
                         equal kpoint_mesh integrated over
                         the same k-points and are the
                         same calculation.  The k-density
                         ladder guard (7.8 step 3c) keys
                         on it.  None for job types that
                         build no mesh
  kpoint_count         int | None: the number of k-points
                         actually computed -- the IBZ size
                         for a symmetry-reduced run, the
                         full-mesh size otherwise
                         (PSEUDOCODE 4c.6).  The resource
                         dataspace's size signature (8.2).
                         None when no mesh was built
```

The `measured` block is the C76 follow-up: a small
extension to imago.py's post-SCF analysis path that
exposes these quantities through the callable API.
Their primary consumer is the guidance-dataspace harvest
(DESIGN 7.8), but they are also of general interest to
any client that wants to inspect what the calculation
produced without re-parsing Imago's native output files.
Every field is optional so a job type that does not
compute it (e.g. a band-structure-only run) cleanly
omits it.

`RunStatus` is an enum with four members, chosen so the
flight layer can branch on outcome without parsing
`message`:

- `CONVERGED` -- the run completed and the SCF reached
  its convergence threshold.  The only status for which
  `success` is True and `outputs["scfV"]` is safe to
  harvest.
- `NOT_CONVERGED` -- the run completed (the Fortran
  binary exited cleanly, the `fort.2` success file was
  written) but the SCF hit its iteration ceiling
  without converging.  Outputs exist but must not be
  harvested as a reference potential.
- `FAILED` -- the run did not complete: the Fortran
  binary aborted, the `fort.2` success file was absent,
  or a required input was missing at run time.  This is
  an *expected* run-level failure, returned (not
  raised) so the flight can record-and-continue.
- `SKIPPED` -- there was nothing to do because
  within-run-dir checkpointing found the requested work
  already complete (6.1.5).  `success` is True;
  `outputs` point at the pre-existing files.

The `CONVERGED`-vs-`NOT_CONVERGED` verdict needs a signal
the current driver does not produce: today it checks only
the `fort.2` success file, which certifies the binary ran
without an abortive error, *not* that the SCF converged.
The P6 pseudocode pass surfaced this gap and resolved it
with no new Fortran signal (PSEUDOCODE 12.5): read the
iteration file's last data row and compare its
convergence metric (column 4) against the
`CONVERGENCE_TEST` criterion in the run's own `imago.dat`;
converged iff it is below the criterion.  The same row
also yields the last iteration's total energy (column 5)
and -- because column 1 is a per-run cycle counter that
resets each SCF invocation -- the `scf_iterations` count
robust to the file's append-on-rerun behavior.

C76 widens this same row to a fixed eight columns so a
plain SCF run also surfaces the electronic-structure
signal the guidance harvest (C72) needs: column 6 is the
magnetization (0.0 and always emitted for a non-spin run,
the total magnetic moment otherwise), column 7 the raw
band gap in Hartree, and column 8 an integer gap-kind
code (0 = metal/no gap, 1 = direct, 2 = indirect) that
the parser maps via `GAP_KIND_BY_CODE`.  The writer
prefixes every field with an explicit blank so adjacent
values can never abut even when one fills its full field
width, keeping the columns whitespace-delimited for the
`split()`-based reader.  Metal detection uses a dedicated
cutoff `metalGapThresh = 1.0e-3` a.u. (about 0.027 eV, of
order room-temperature kT), deliberately far larger than
the 1e-8 numerical-degeneracy threshold: a true metal
sampled on a discrete k-point mesh shows a small finite
gap on the order of the level spacing at the Fermi energy
(~1e-4 to 1e-2 a.u.), and the kT-scale cutoff collapses
these mesh artifacts to a zero-gap metal while staying
well below any genuine semiconductor gap.  A coarse-mesh
metal whose artificial gap exceeds the cutoff is a
k-point convergence problem to cure with a denser mesh,
not a reason to raise the threshold.

The boundary on error handling is deliberate and
important for Principle 10.  *Run-level* failures
(non-convergence, a Fortran abort, a missing input
file) are reported as a returned `ImagoResult` with the
appropriate status -- they are normal outcomes of
running real calculations and must not abort a
flight.  *Contract* failures (the environment is not
configured: `$IMAGO_RC`/`$IMAGO_TEMP`/`$IMAGO_BIN`
unset; the named run directory does not exist or holds
no inputs; the lock file is already held by another
process, 6.1.4) raise an `ImagoError`.  These are
programmer or environment errors that no per-job retry
can fix, so they propagate.  Today's `imago_exit`
(which prints to the runtime log and calls `sys.exit`)
is replaced inside the API path: it must never call
`sys.exit`, because that would kill the long-lived
kaleidoscope worker driving many runs.  The thin CLI
wrapper (6.1.3) is the only place a process actually
exits.

#### 6.1.3 The two entry granularities

The API offers two entry points, so a caller joins at
whichever level it already has inputs for (ARCHITECTURE
9.2).  Both funnel into one private core (6.1.4) and
both return an `ImagoResult`.

- **`run_prepared(run_dir, *, settings=None) ->
  ImagoResult`** -- *prepared-directory mode.*  The
  given `run_dir` already holds the staged Imago inputs
  (`imago.dat`, `structure.dat`, `scfV.dat`, kp files),
  produced by makeinput or a prior step.  No makeinput
  call is made.  `settings` carries the run options
  (job type, bases, edge) that today come off the
  command line; when omitted, the same resource-control
  defaults apply as for a bare CLI `imago` invocation.
  This is the mode kaleidoscope's default wingbeat uses,
  because kaleidoscope (or makeinput, dispatched by it)
  has already built the directory.
- **`run_structure(structure, options, run_dir, *,
  settings=None) -> ImagoResult`** --
  *structure-and-options mode.*  Given a structure and
  a set of makeinput options, the API drives
  `makeinput.py` to build `run_dir` first, then calls
  `run_prepared` on it.  Input *preparation* still
  lives in makeinput; this mode simply calls it on the
  caller's behalf.  `structure` is, at this design
  stage, a path to an `imago.skl`; whether it may also
  be an in-memory `StructureControl` is deferred to
  D12/C64 (the ASE-free factory), so this contract does
  not yet commit to it -- see 6.1.6.

The **CLI wrapper** is the third, outermost layer and
the only one that touches `sys.argv` or exits the
process.  Today's `main()` (and the argv-bound
`ScriptSettings` it constructs) is split into three
responsibilities:

1. Parse `sys.argv` into run options (the existing
   argparse surface and `reconcile` logic, unchanged in
   meaning).
2. Decide the entry mode.  A bare `imago ...` on a
   directory that already has inputs is
   prepared-directory mode -- the overwhelmingly common
   case and today's only behavior -- so the CLI calls
   `run_prepared` on the current working directory.
   (A future CLI surface for structure-and-options mode
   is possible but is not required by D11; the CLI's
   job here is simply to keep doing what it does today,
   now through the API.)
3. Translate the returned `ImagoResult` into a process
   exit code: `CONVERGED`/`SKIPPED` -> 0;
   `NOT_CONVERGED`/`FAILED` -> non-zero, with `message`
   written to the runtime log; an uncaught `ImagoError`
   -> a non-zero exit with its message.

This split is what lets `ScriptSettings` stop being
constructed from `sys.argv` unconditionally.  Its
`reconcile` method already takes an `args` namespace
and contains all the job-type/edge/basis resolution;
the refactor separates *building* that namespace (from
argv, in the CLI; or from a plain options mapping, in
the API) from *reconciling* it into a settings object.
The argv-only side effects in today's constructor --
`recordCLP`, which appends the literal `sys.argv` to a
`command` file -- become CLI-only: in API mode there is
no meaningful argv to record, so the API instead
records the equivalent call provenance (entry mode,
run_dir, options) or skips the `command` file
entirely.  This is flagged as an open detail in 6.1.6.

#### 6.1.4 The private run core, and cwd discipline

Both entry modes converge on one private core that
performs the sequence today's `main()` runs inline:
resolve directories, acquire the lock, stage inputs,
build the job command line, execute the Fortran binary
(plus any immediate secondary jobs -- SYBD post-pass,
Kramers-Kronig for optical properties), collect and
rename outputs, parse the result fields, release the
lock, and return the `ImagoResult`.  The behavior is
identical to today's flow; the change is that it
returns a value instead of falling off the end of
`main()`, and reports failure by status instead of
`sys.exit`.

One genuine behavioral difference from the CLI must be
designed in: **current-working-directory discipline.**
Today `imago.py` is a one-shot process: `main()` does
`os.chdir(temp)` and never restores the cwd, which is
harmless because the process exits immediately after.
A kaleidoscope worker, by contrast, is a long-lived
process that may drive many run directories in
sequence.  The API core therefore must treat cwd as a
resource to acquire and release: it takes `run_dir`
explicitly (rather than implicitly trusting the
caller's cwd), changes into the working directory for
the duration of the run, and **restores the original
cwd on exit, including on failure** (a `try/finally` or
context manager).  Without this, one failed run would
leave a flight worker stranded in a stale temp
directory and corrupt every subsequent run's relative
path resolution.  This is the single most important
correctness difference between the CLI's one-shot
assumption and the API's reentrant requirement.

#### 6.1.5 Lock-file and checkpoint behavior preserved

Both existing robustness mechanisms carry over
unchanged in *meaning*; the design only clarifies how
they behave under concurrent, in-process use.

**The lock file is already per-run-directory, so
flight concurrency is safe by construction.**  Today
the lock (`imagoLock`) lives in the `temp` directory,
which `get_temp_dir` derives by mirroring the run
directory's path under `$IMAGO_TEMP`.  Two different run
directories therefore mirror to two different temp
directories and two different lock files.  A
kaleidoscope flight running thousands of independent
SCFs in parallel -- each in its own run directory --
takes thousands of independent locks that never
collide.  The API keeps the exact same acquire / mark /
release lifecycle (create on entry, stamp with the run
label, remove in the cleanup step).  The one contract
change: encountering an *already-held* lock is a
contract failure in API mode and raises `ImagoError`
(another process owns this run directory -- the caller
must not have dispatched two runs into the same
directory), whereas the CLI prints its existing
"Is another imago script running?" message and exits
non-zero.  The lock guards a single run directory; it
is never a process-global or flight-global lock.

**Checkpointing stays within the run directory and is
orthogonal to kaleidoscope's coarser cache.**  Imago's
internal checkpointing -- skipping completed SCF
integrals on restart, skipping a basis SCF that is
already complete when another job needs the same basis
-- is driven by `manage_input`'s staging logic plus the
Fortran binaries, and is untouched by this refactor.
The API runs the same `manage_input`, so a re-entered
run directory resumes exactly as a re-run CLI invocation
would.  The result object surfaces this with
`reused_checkpoint` (some work was short-circuited) and,
in the limiting case where *all* requested work was
already complete, `status = SKIPPED`.  This is a
deliberately different and finer-grained thing from
kaleidoscope's run-reuse cache (ARCHITECTURE 9.6): the
API/`imago.py` decides whether to redo work *within* a
run directory; kaleidoscope decides whether to *launch*
the run directory at all.  The clean statement of the
boundary: `imago.py` resumes within a run; kaleidoscope
launches or skips runs.  Designing kaleidoscope's
side of that boundary is D13's job, not D11's.

#### 6.1.6 Open details (for PSEUDOCODE / implementation)

These are deliberately deferred to the PSEUDOCODE pass
for D11 or to C63 implementation; none of them changes
the contract above.

- **Output-key enumeration.**  `manage_output` renames
  `fort.*` files by a job-type-specific (`jobID % 100`)
  scheme.  The exact set of logical keys in
  `outputs{}` per job type must be enumerated in
  pseudocode, factored out of the existing per-property
  `_manage_*_output` helpers so the API and the file
  layout cannot drift apart.
- **Parsing `scf_iterations` and `total_energy`.**
  Whether to count iterations and read the energy from
  the named output files (`<edge>_iter<basis>.dat`,
  `<edge>_energy<basis>.dat`) after the run, or to
  capture them from the Fortran stdout already written
  to the runtime log, is an implementation choice.
  Reading the settled output files is the more robust
  default and is the working assumption.
- **`run_structure` structure type.**  Whether
  `structure` may be an in-memory `StructureControl` in
  addition to an skl path depends on the ASE-free
  factory of D12/C64; D11 commits only to the skl-path
  form and leaves the richer signature to land with
  that work.
- **Call-provenance recording in API mode.**  What
  replaces `recordCLP`'s `command`-file append when
  there is no `sys.argv` (record the API call shape, or
  skip the file) is an implementation detail with no
  bearing on the returned contract.

### 6.2 kaleidoscope flight dispatcher

This subsection designs ARCHITECTURE 9.4 and 9.6: the
Parsl-based package that drives a *set* of Imago
calculations, tracks their outcomes, and resumes over
work already done.  It builds directly on 6.1 -- the
default unit of work is an `imago.py` callable-API call,
and the result it persists is the 6.1.2 `ImagoResult`.
It also **resolves the workspace-scheme open question of
ARCHITECTURE 9.8** (the stable-id convention, the
`<calc>` tag format, and the `status.toml` schema are
pinned in 6.2.4).

The governing constraint is VISION Principle 9:
kaleidoscope is *ordinary scientific Python* and stays
free of materials-specific coupling.  It dispatches,
tracks, and caches; it does not know what an SCF or a
potential is.  Everything domain-specific lives either
below it (the wingbeat, 6.2.2) or above it (the client,
6.2.6).  Three other load-bearing principles shape this
design.  Principle 8 keeps the wingbeat seam independent of
the execution adapter.  Principle 10 (complete-and-report)
ensures one failed unit never aborts the flight.  And
Principle 12 (the flight layer stays dumb; flight
description lives in Python) is the choice that
kaleidoscope never grows a flight description language
-- no DSL, no workflow grammar, no DAG engine.  The
`Flight` data model (6.2.1) is a flat list of
independent units; higher-order flight shape (multi-axis
sweeps, dependent phases, per-unit iteration) is composed
in client Python that builds the flat list, or absorbed
inside a custom wingbeat that owns one unit's internal
iteration (6.2.2).

A practical corollary of Principle 12 is the
**flight-builder split**.  Domain-agnostic *option-axis*
sweeps (sweep k-density values, sweep target atoms for
XANES, sweep basis sizes) live as helpers inside
kaleidoscope -- 6.2.8 is the first such helper, the
k-point-density convergence constructor for DESIGN 7
(predict-then-verify is its default strategy).  These
builders live in a `kaleidoscope/builders/` subpackage (one
module per builder, each named for the axis it sweeps: the
first is `builders/kpoint_convergence.py`), imported by a
client so the dumb core's import graph never pulls the
physics layer (`guidance_db`, `structure_control`) that a
builder depends on.  Domain-aware
*structure-axis* sweeps (supercell expansion, LAMMPS-
snapshot per-frame splitting, defect-site enumeration)
generate skl files and therefore live in
`structure_control` and acquisition; kaleidoscope only
consumes the resulting structure paths.  Both halves
ultimately produce flat lists of `CalcUnit`s; neither
grows a DSL.

#### 6.2.1 The unit of work and the flight

Kaleidoscope's data model is two plain, domain-agnostic
records.

```
CalcUnit
  id            stable per-structure key (6.2.4); the
                  curation reference_id for the producer,
                  a COD id for an acquisition flight
  calc          tuple[str, ...] of per-axis directory
                  components (6.2.4).  The empty tuple
                  means "no second level"; a single-
                  element tuple is one calc tag; a multi-
                  element tuple is a nested-axis sweep
                  (one element per varied axis, in
                  Flight.sweep.varied_axes order)
  structure     path to an imago.skl (or a structure
                  handle the chosen wingbeat understands)
  options       makeinput options for this unit
  wingbeat      which Wingbeat executes it (6.2.2);
                  defaults to the flight default
  kind          run role (6.2.9): a short label the core
                  stores and round-trips but never
                  interprets.  Default "convergence"; each
                  harvester reads only the kinds it knows
                  (e.g. "fingerprint" for loen runs)
  key_fields    client-declared cache identity (6.2.5):
                  scalar fields + names of key files

Flight
  root          workspace root directory (6.2.4)
  units         list[CalcUnit]
  default_wingbeat  Wingbeat used when a unit names none
  parsl_config  the Parsl Config (deployment, 6.2.3)
  sweep         SweepRecord | None: records varied_axes
                  order + fixed_axes when the flight
                  was built by the predict-then-verify
                  helper (6.2.8); None for hand-built
                  flights that did not declare a sweep
  on_outcome    optional per-unit callback (6.2.6)
  metadata      dict[str, dict]: opaque per-key tables the
                  dispatch core round-trips verbatim into
                  flight.toml as [flight.<key>] blocks but
                  never interprets (Principle 9).  Default
                  empty; the k-point convergence builder
                  (6.2.8/6.2.9) stashes its per-structure
                  PredictionRecords as
                  metadata["predictions"][<id>]

SweepRecord
  varied_axes   tuple[str, ...]: axis names in the
                  canonical order they appear at each
                  level of CalcUnit.calc
  fixed_axes    dict[str, str]: axis -> value for axes
                  that take the same value across every
                  unit in the flight (recorded as
                  context, not as a calc-tag level)
```

The `CalcUnit.calc` tuple is the on-disk path
representation of the unit's sweep position.  Each
element is a `<axis>-<value>` directory component per the
6.2.4 naming rules; iterating the tuple gives the levels
top-to-bottom.  `pathlib.Path(unit.id, *unit.calc)` builds
the unit's run-dir relative to `root/wingbeats/`; reading
an existing path back, split on `/` to recover the tuple.
The shape is deliberately a tuple of strings rather than
a dict of (axis -> value): the flight's `sweep` field
already records the axis order canonically, and
duplicating the axis names per unit would invite drift
between them.  Future extensions (per-axis annotations,
floats with units) become a `tuple[CalcAxis, ...]` swap
without changing the path-building code.

A client builds a `Flight` in process -- kaleidoscope
is a library first (Principle 9), not a CLI -- and hands
it to the dispatch entry point.  Kaleidoscope serializes
the flight to `flight.toml` in the workspace root so
a flight is inspectable and a resume has an
authoritative record of *what was asked for*, separate
from `status.toml`'s record of *what happened* (6.2.4).
Whether `flight.toml` may also be hand-authored as the
primary surface, rather than always generated from the
in-process `Flight`, is left open (6.2.7).

The producer (C48.3) is the worked example throughout the
rest of 6.2.  Under DESIGN 7's predict-then-verify
workflow, the producer's relationship to kaleidoscope
changes shape: rather than launching one `CalcUnit` per
curated reference solid, the producer asks the
flight-builder helper (6.2.8) to expand each reference
solid into a small **verification sub-grid** of
`CalcUnit`s -- one per k-density value chosen by the
predict-then-verify algorithm of 7.7.  Every unit in that
sub-grid shares `id = reference_id`, the curated skl as
`structure`, the default (Imago) wingbeat, and the same
`key_fields` (the SCF convergence limit as the one scalar,
the structure file as a key file -- 6.2.5); they
differ in `calc` (the per-grid-point tag per 6.2.4) and in
the swept k-density value carried in `options`.

The harvest step (6.2.6) then walks each reference solid's
sub-grid, picks the converged grid point per 7.8 (the
smallest k-density at which consecutive grid points'
energy delta falls below a threshold), and reads its
converged potential from that one run dir.  A reference
solid whose sub-grid fails to converge at the top of the
range is skipped -- no potential harvested, no guidance
entry staged -- per 7.9's non-convergence recovery.  This
is the shape that replaces the single-`CalcUnit`-per-solid
sketch the earlier draft of 6.2 carried: the producer is
now a **predict-then-verify client** of both kaleidoscope
and the historical-guidance DB.

**Trust mode for nearly-identical families.**  Not every
flight warrants the verification sub-grid.  When the
curator already knows -- from prior work, from a recent
seed flight on a sibling solid, or from a high-similarity
match they trust -- that a particular k-density value is
the right operating point for an entire family of
nearly-identical reference solids, requiring every solid
to re-verify it is wasted compute.  The flight-builder
helper (6.2.8) therefore exposes a `verify=False` mode
that collapses the sub-grid to a single `CalcUnit` at the
trusted predicted k-density.  In that mode the producer
still harvests the converged potential from the one run
dir, but does *not* auto-stage a new guidance entry: a
single converged calculation is weaker evidence than a
converged grid (it confirms the value works, but does not
demonstrate that smaller values would not have worked
too), so the harvest path treats trusted runs as
contributing potentials but not new guidance.  A curator
who wants the trusted value reinforced into the DB can
stage it manually via a `source = "manual"` entry per
7.4 / 7.8.  This is a deliberate asymmetry: trust mode
*consumes* the guidance DB without *amending* it.

#### 6.2.2 The pluggable wingbeat seam

A *wingbeat* is the seam (Principle 8) that isolates
kaleidoscope's dispatch core from how a unit actually
executes.  It is a small protocol:

```
Wingbeat.run(unit, wingbeat_dir) -> WingbeatOutcome
```

The wingbeat receives a unit and the prepared run
directory, executes the calculation however it likes,
and returns a **domain-agnostic** `WingbeatOutcome`:

```
WingbeatOutcome
  ok        bool: did the unit complete (not "succeed
              scientifically" -- see detail)
  detail    short opaque string the wingbeat chooses and
              kaleidoscope records but never interprets
              (e.g. "converged", "not_converged")
  runtime_seconds  float
  message   human-readable text
```

The crucial layering decision: kaleidoscope tracks a
generic lifecycle status (6.2.4) and stores `detail`
verbatim *without interpreting it*.  ARCHITECTURE 9.4's
list of surfaced outcomes ("converged, non-converged,
cluster-side loss, post-processing error") is therefore
a deliberate split -- cluster-side loss is
kaleidoscope's own (a Parsl task that vanished, 6.2.3),
while converged / non-converged are wingbeat-supplied
`detail` strings.  This is what lets kaleidoscope
surface convergence in `status.toml` *and* stay ignorant
of what convergence means.

- The **default wingbeat** (`ImagoWingbeat`) drives the 6.1
  API.  It first **stages the run directory**, which has three
  cases because the wingbeat is generic and only *some* clients
  prepare.  When the unit names a staging area -- the producer,
  whose driver-side prepare step (6.2.5) already built the
  inputs there -- the wingbeat does not build: it **commits the
  staged inputs** into the run directory.  When the run
  directory already holds staged inputs (a re-launch of a
  directory a prior run built) there is nothing to do.  Only
  when neither holds -- a client that never prepared -- does the
  wingbeat **build** the inputs itself with makeinput, from the
  unit's structure and its makeinput-side options.  In every
  case it then runs the prepared directory with
  `imago.run_prepared`.  It
  STILL **re-applies the unit's imago-side settings** on that
  run -- it partitions the unit's options (6.2.10) and passes
  the imago-side ones (`job` / `edge` / `scf_basis`) to
  `run_prepared`, because those are imago *runtime* options,
  not baked into the staged `imago.dat`.  A pre-staged
  directory carries no memory of the job it was built for, so
  the settings must travel with every invocation.  The job
  type and the SCF suppression live only in these settings, so
  if they are dropped imago no longer sees the unit's
  `-loen -scf no` request and falls back to its default job, a
  ground-state SCF.  (`-loen -scf no` never runs an SCF itself;
  the unwanted SCF is purely the dropped-settings fallback.)
  It maps the returned `ImagoResult`
  into a `WingbeatOutcome`: `ok =
  status in {CONVERGED, NOT_CONVERGED, SKIPPED}` (the binary
  *ran*), `detail = status.name.lower()`.  It also **persists
  the full `ImagoResult` into the run directory** as
  `result.toml` (6.2.6), so the Imago-native detail
  survives for the client to reload without
  kaleidoscope ever parsing it.  Alongside the measured
  fields it echoes one recorded fact into that file: the build
  identity from the unit's `record` mapping (6.2.4), written as
  `imago_commit`.  A guidance entry's provenance reads it there
  (7.8), which keeps that harvest on the one per-run file it
  already reads instead of opening the core's `status.toml`.
  The echo is where TODO C84 lands: once the binary reports its
  own build, the wingbeat prefers the engine's word and the
  recorded value becomes the fallback.
- An **ASE wingbeat** wraps `ImagoCalculator` (D12) for
  units that need ASE-MD or ASE-relaxation semantics; it
  too ultimately calls the 6.1 API underneath.
- A single flight may **blend wingbeats** per unit, so
  plain SCFs and adapter-wrapped calculations dispatch
  under one flight (ARCHITECTURE 9.4).  New adapters
  slot in by implementing the protocol; the dispatch
  core never changes (Principle 8).

#### 6.2.3 Parsl dispatch and complete-and-report

Each unit becomes one Parsl app: a `python_app` that
runs `unit.wingbeat.run(unit, wingbeat_dir)` on a worker.
Kaleidoscope's `parsl_config` (a Parsl `Config`, supplied
by the client/deployment) maps those apps onto SLURM via
a `HighThroughputExecutor` and a SLURM provider, so the
same dispatch code serves a laptop, an interactive node,
and a batch allocation -- only the `Config` changes.

That same `Config` also selects the *cluster topology*,
and both shapes are supported (VISION Goals 4, 7,
ARCHITECTURE 9.4): a single shared allocation whose
workers stream many units (pooled), or one scheduler job
per unit (for large or heterogeneous runs).  These are
`Config` shapes, not changes to the dispatch core.  Who
assembles that `Config` for the producer, and right-sizing
heterogeneous parallel units, are open (6.2.7,
ARCHITECTURE 9.8); the per-unit size such sizing needs is
what section 8 predicts.

The two workload shapes ARCHITECTURE 9.4 calls out are
both expressed in this one model:

- **Embarrassingly parallel sweeps** (thousands of
  independent SCFs): each unit is an independent app
  future; Parsl schedules them across the executor's
  workers.
- **Tightly iterative inner loops** (adaptive
  convergence, future AIMD): the *iteration* lives
  inside the unit's wingbeat (it calls the 6.1 API in a
  loop, or drives ASE's optimizer), so kaleidoscope still
  dispatches one unit; it does not need to model the
  inner loop as a DAG.  If a future client genuinely
  needs cross-unit data flow, Parsl's own futures compose
  -- but that is not required by D13.  The k-point
  convergence climb takes the *other* shape this one
  model allows: a producer-side control loop that sends
  and collects one rung at a time (3.12.5), not a wingbeat
  inner loop.  That is a deliberate choice -- Principle
  12 keeps the energy-reading, next-mesh logic in client
  Python -- and 3.12.5 records the reasoning; both shapes
  are valid, and the dispatch core is neutral between
  them.

**Complete-and-report (Principle 10)** is the dispatch
core's contract.  Kaleidoscope gathers all futures and
**catches exceptions per future** rather than letting
one propagate: a unit whose app raised, or whose Parsl
task was lost cluster-side, is recorded with the
appropriate status (6.2.4) and the flight continues.
No single unit failure aborts the batch.  When all
futures have resolved, kaleidoscope returns a
`FlightReport` (6.2.6); deciding whether the aggregate
is scientifically acceptable is the client's job, never
kaleidoscope's.

**Two phases, separately callable.**  Dispatch is two
steps in sequence: a *send-off* that walks the units,
reports the cache hits, and hands each miss to the
executor -- returning one future per unit -- and a
*collect* that resolves a single future, writes its
terminal status, and builds its report entry.  The
ordinary `dispatch` runs send-off and then collects every
future in unit order, which is the right shape for a
one-shot fan-out.  But a control-loop client cannot use
that shape: the climb (3.12.5) must react to *whichever*
rung lands first, not wait out a whole batch in unit
order, so it needs to send one rung, wait on that rung
alone, and send its successor the instant it lands.  Both
phases are therefore public.  The client sends the units
it has decided so far, then repeatedly collects the next
future to finish and decides what to send next; a future
exposes `done()` -- true once its result is ready -- so
the client can find which of several outstanding rungs has
landed without blocking on a particular one.  `dispatch`
itself is nothing more than send-off followed by
collecting all, in order: the convenience form of the two
public steps, kept identical so every existing one-shot
caller is unchanged.  The domain stays out of the core
throughout (Principles 9, 12): kaleidoscope moves units
and reports outcomes; which rung to send after an energy
lands is the producer's decision alone.

**No error correction in the core -- the custodian
boundary.**  A natural question is whether kaleidoscope
should auto-correct a failing run the way custodian (the
pymatgen job-babysitter for VASP and friends) does:
detect a known error signature, edit the inputs, and
rerun the job in place until it succeeds or hits a retry
ceiling.  It must not.  custodian's value *is* its
embedded domain knowledge -- it knows what a given solver
error means and how to repair it -- which is exactly the
coupling Principle 9 keeps out of the dispatch core (the
same reason `detail` is opaque, 6.2.2).  So a failure
here is terminal (`failed` or `lost`, 6.2.4): kaleidoscope
records it and the client decides acceptance.  Where
custodian-style correction *does* belong is one layer
down -- inside imago.py's own iterate-to-convergence
logic, or inside a smarter wingbeat that loops on the 6.1
API, precisely the "tightly iterative inner loop" shape
above.  In that arrangement custodian's true analog is
the wingbeat plus imago.py's intra-run resume, not
kaleidoscope: the layering mirrors VASP's own
`FireWorks/jobflow -> custodian -> VASP` as `kaleidoscope
-> wingbeat -> imago.py`.  kaleidoscope still dispatches one
unit and sees one outcome; recovery within a run lives
below it, and whole-run reuse on resume lives in the
cache (6.2.5).

#### 6.2.4 Workspace layout (resolves ARCHITECTURE 9.8)

This pins the strawman of ARCHITECTURE 9.6 into a
committed scheme.

```
<root>/
  flight.toml             generated from the Flight
                          (6.2.1): what to run.
  structures/<id>/        acquired/curated inputs.
  wingbeats/<id>[/<calc>]/      one working dir per calc:
      <staged makeinput inputs + run outputs>
      cache_key.toml      identity snapshot (6.2.5).
      result.toml         wingbeat-persisted native result
                            (6.2.6); Imago for ImagoWingbeat.
      status.toml         lifecycle + outcome (below).
  results/                client-aggregated outputs.
  logs/
```

**Stable-id convention.**  `<id>` is the client-supplied
stable per-structure key.  Kaleidoscope requires it to
be filesystem-safe and unique within the flight:
lowercased, restricted to `[a-z0-9_-]`, with any other
character rejected at `Flight` build time (not
silently rewritten -- a surprising rewrite would break
the cache hit-test, 6.2.5).  The producer uses the
curation `reference_id`; an acquisition flight uses the
COD id.  Uniqueness collisions abort the build with the
two offending units named.

**`<calc>` slot format.**  The optional second level
exists only when one structure hosts more than one
calculation (different bases, a property run vs. its SCF,
a sweep over a varied axis).  A unit with no calc tags
runs directly in `wingbeats/<id>/` with no second level.  When
present, every directory component obeys the
`[a-z0-9_-]` rule and must be unique among the calcs
sharing an `id`.  For the legacy single-calc-per-id case,
kaleidoscope derives a default tag from the wingbeat's job
identity (for the Imago wingbeat,
`"<job_name>-<basis_scf>"`, e.g. `"scf-mb"`), and errors
only if that derived tag still collides.

**Sweep flights: one directory level per varied axis.**
A *sweep* flight -- the Principle-12 shape where one
structure hosts a list of units that differ only by one
or more swept option values -- needs more than the
single-string tag above.  The convention is a **directory
tree, one level per varied axis**, in a stable order the
flight-builder helper (6.2.8) declares.  Concrete
examples for a graphite host with successive levels of
sweep complexity:

```
Single-axis (k-density sweep over 3 values):
  wingbeats/graphite/kpt-density-100/
  wingbeats/graphite/kpt-density-150/
  wingbeats/graphite/kpt-density-200/

Two-axis (cell x k-density):
  wingbeats/graphite/cell-2x2x2/kpt-density-100/
  wingbeats/graphite/cell-2x2x2/kpt-density-150/
  wingbeats/graphite/cell-2x2x2/kpt-density-200/
  wingbeats/graphite/cell-3x3x3/kpt-density-100/
  wingbeats/graphite/cell-3x3x3/kpt-density-150/
  wingbeats/graphite/cell-3x3x3/kpt-density-200/

Three-axis (basis x cell x k-density):
  wingbeats/graphite/basis-mb/cell-2x2x2/kpt-density-100/
  ...
```

The flight's `flight.toml` records the axis ordering
and the *fixed* axes (axes that take the same value for
every unit), so harvest and re-judging do not have to
recover them from the path:

```toml
[flight.sweep]
varied_axes = ["basis", "cell", "kpt-density"]
fixed_axes  = { functional = "lda" }
```

**Naming rules** that keep the convention bidirectional
(tags are recoverable into `(axis, value)` pairs by
parsing the path):

1. Every axis name and every value uses only
   `[a-z0-9-]` (lower-case, digits, hyphen); underscores
   are reserved for future use and are not permitted
   inside a level.
2. The first hyphen of a level splits axis from value:
   `kpt-density-200` parses as
   `("kpt-density", "200")`.  Multi-token axis names
   (`kpt-density`) are therefore allowed; multi-token
   values are not.
3. Decimal points in numeric values become `p`:
   `200.5` is recorded as `200p5`, parsed back as the
   real number `200.5`.  Negative numbers prefix `m`:
   `-0.3` becomes `m0p3`.
4. The flight's chosen `varied_axes` order is
   authoritative -- all units in the flight produce
   the same tree shape (no missing levels mid-tree),
   even when one unit happens to share a value with
   another at some level.

**Why a tree rather than one flat tag.**  Two reasons.
First, flat tags balloon: a 4-axis sweep at typical value
widths produces 60-80 character names that wrap and
break tab-completion.  Second, the tree mirrors how
humans actually navigate the data -- `ls
wingbeats/graphite/cell-3x3x3/` shows every k-density value
swept at that cell size, a natural slice.  `find wingbeats
-name 'kpt-density-200' -type d` finds the same
swept-value across cell sizes, the orthogonal slice.
Neither slice is convenient under a flat string.

**Kaleidoscope itself stays domain-agnostic about the
convention.**  Its dispatch core stores whatever string
(or sequence of strings, walked as nested directories) the
client set on the unit and only validates against the
`[a-z0-9_-]` rule.  The convention lives in the
flight-builder helper (6.2.8) so domain knowledge stays
out of kaleidoscope (Principle 9).  A sweep client that
bypasses the helper is responsible for setting the
per-axis directory components per these rules; the
legacy single-string fallback will collide and abort if
it does not, surfacing the mistake loudly.

**`status.toml` schema.**  One file per run directory,
rewritten as the unit moves through its lifecycle:

```
id               = "<id>"
calc             = "<calc>"     # omitted when None
status           = "queued" | "running" | "done"
                   | "failed" | "lost"
detail           = "<wingbeat string>"  # e.g. "converged"
wingbeat         = "imago" | "ase" | ...
submitted_at     = <iso8601>
started_at       = <iso8601>    # omitted until running
finished_at      = <iso8601>    # omitted until terminal
runtime_seconds  = <float>      # omitted until terminal
message          = "<text>"

[record]                        # omitted when unit.record is empty
<name>           = "<value>"    # free-form; see below
```

**The `[record]` table: written down, never interpreted.**  A client
may hang facts on a `CalcUnit`'s `record` mapping that belong to
the run but are not inputs to it -- the engine build identity is
the standing case (6.2.5).  Kaleidoscope copies the mapping
verbatim into this table when the unit launches, and the dispatch
core never interprets, compares, or acts on a single value in it.
It is deliberately not part of the cache key and deliberately not
part of the `FlightReport` (6.2.6): it exists so a curator reading
a directory months later, or a reuse plan naming what produced a
stored result, has something to read.  Because it is written at
launch it stays put across a cache hit, describing the run that
produced the result rather than the flight that reused it.

A *wingbeat* may read a value it recognises and copy it into its
own result file, and the Imago wingbeat does exactly that with the
build identity, echoing it into `result.toml` (6.2.2) so a guidance
entry's provenance can record it (7.8).  This keeps each reader on
the file that is its own: the core writes and reads `status.toml`
and never opens a wingbeat's result, while a domain harvest reads
`result.toml` and never opens the core's lifecycle file.  One fact
therefore lands in two files, which cannot disagree -- both are
copied from the same `record` mapping at launch.

The five `status` values are kaleidoscope-owned and
generic.  `queued` / `running` are lifecycle;
`done` / `failed` are terminal wingbeat outcomes
(`done` iff `WingbeatOutcome.ok`); `lost` is the
kaleidoscope-only category for a Parsl-side
disappearance (worker died, allocation expired) where no
`WingbeatOutcome` ever came back.  Convergence does **not**
appear as a status -- it rides in `detail`, per 6.2.2.

#### 6.2.5 The run-reuse cache

The cache is the general kaleidoscope mechanism of
ARCHITECTURE 9.6, split into mechanism (kaleidoscope) and
policy (client) so generality does not cost correctness.

**Mechanism (kaleidoscope).**  Before launching a unit,
kaleidoscope resolves its
`wingbeat_dir = wingbeats/<id>[/<calc>]/` and performs
the hit-test.  Under the 6.2.4 sweep-tag convention,
`<calc>` may expand to multiple nested directory levels
(`<axis1>-<value1>/<axis2>-<value2>/...`); the hit-test
keys on the full leaf path and otherwise behaves
identically -- the cache mechanism is oblivious to how
deep the per-unit tree is.

1. If the directory exists, holds a `cache_key.toml`
   that matches the unit's *current* key (below), and
   its `status.toml` reads `status = "done"`, the unit
   is a **hit**: skip the launch, and report the existing
   outcome straight from `status.toml` / `result.toml`.
2. Otherwise (no directory, key mismatch, or a
   non-`done` status) it is a **miss**: write a fresh
   `cache_key.toml`, set `status = "queued"`, dispatch,
   and update `status.toml` through the lifecycle.

**A key file that cannot be read is a miss, not an
error.**  The byte-comparison has two sides -- the
freshly built source and the copy staged in the run
directory -- and either may be absent: a prepare
directory reclaimed as scratch, a structure cache that
moved between runs, a run directory left half-written by
a job that died.  Every one of those means the same
thing, that this unit's identity cannot be established,
and the answer is always the same: re-run the unit rather
than trust it.  Raising instead lets a single unreadable
file abort a campaign that has already paid for hours of
converged rungs -- Principle 10 inverted, a per-unit
doubt failing the whole flight.

*A key file must be one every unit has, whatever its job
does.*  A miss is the right answer to a doubt, and the
wrong answer to a file that was never going to be there:
a name absent from every run of a given job kind makes
that kind permanently uncacheable, missing forever at
full price and never saying why.  So the declared names
are drawn from `inputs/`, which makeinput writes for
every unit, and never from a surface whose contents
depend on what the unit's job reads.  TODO D23 records
the case that established this: `kp-scf.dat` was declared
against the run-directory root, which only carries the
names a given job reads, so every fingerprint unit --
which runs no SCF -- missed on every campaign from the
day the name was added.

Resuming a flight is therefore *nothing more than
re-running it*: the hit-test over every unit naturally
skips the completed ones and re-dispatches the rest.

**The key has two parts**, mirroring the producer's
existing `is_cached_v2` (DESIGN 5.7) and generalizing it:

- **Scalar fields** -- written verbatim into `cache_key.toml` as
  TOML and compared field-by-field.  For the producer that is a
  single field, the SCF convergence limit (`converg`).  The swept
  k-density is not among them -- each k-point grid is its own unit
  with its own calc tag and run directory, 6.2.4, so the run-dir
  path already keeps them distinct.
- **Key files** -- each declared in `key_fields` as a path
  *relative to the unit's directory*, and compared by
  **byte-comparison of the freshly built copy against the
  staged copy at that same relative path**:
  `<prepare_dir>/<path>` against `<wingbeat_dir>/<path>`.
  For the producer these are `inputs/structure.dat` and
  `inputs/kp-scf.dat`, both the *resolved* files makeinput
  writes rather than the raw skeleton.  makeinput builds
  into `inputs/` in every directory it builds, so a key
  file named there exists for every unit whatever its job
  does; see "Both sides of the compare are `inputs/`"
  below for why that is the only surface the identity
  compare may use.
  Keying on makeinput's output is deliberate: those files
  bake in the inputs that change the result, so changing
  one misses the cache on its own, with no hand-maintained
  list of "options that matter" to fall out of date.  This
  keeps DESIGN 5.7's "byte-compared file copies, no
  hashing, for debuggability" property: a developer can
  diff the files to see *why* a cache missed, which a hash
  would hide.

  *Why two files, and the claim this corrects.*  This
  design previously named `structure.dat` alone and
  justified it by saying that file bakes in **every** input
  that changes the result.  That claim is false, and the
  exception is not obscure: the k-point integration scheme
  reaches `kp-scf.dat` as `KPOINT_INTG_CODE` (makeinput's
  `scfkpint` -> `kp_intg_code`) and appears nowhere in
  `structure.dat`.  One solid at one mesh under two
  different schemes therefore resolved to the same run
  directory with a matching key and a `done` status -- a
  hit that returns the other scheme's answer.  The same
  file also carries the point operations, so a run that
  suppresses the mesh reduction while keeping its atomic
  symmetry (TODO C136) is likewise indistinguishable from
  one that does not.
  This is a different class of fault from a stale hit and
  is worth separating.  The argument for keeping the engine
  build out of the key (below) rests on a false hit meaning
  *the same physics computed by an older binary*, with
  `--force` as the escape valve.  A false hit across
  integration schemes returns *different physics* under the
  name of the physics that was asked for, and prints
  nothing.  A later reader should not "simplify" this back
  to one key file.
  It has been harmless only because `kpoint_integration`
  has held one value in every run to date, and because LAT
  currently reaches the post-SCF properties but not the SCF
  occupation path (1.6), so the two schemes happen to give
  identical SCF energies.  Both of those are about to stop
  being true.

  *Why a second key FILE rather than a key scalar.*  The
  scheme could equally be added to the scalar list, and
  that is the worse choice.  Scalars are compared as a
  whole table, so introducing a name no stored
  `cache_key.toml` carries invalidates every cached unit in
  every surviving workspace at once -- a mass false miss,
  the failure this section otherwise works to avoid.  A key
  *file* costs nothing **provided the name is one every
  unit has**: the comparison walks the files the unit
  declares and byte-compares each against its staged copy,
  and every run directory stages `inputs/kp-scf.dat`
  whatever its job reads, so a same-scheme re-run still
  hits and only a genuine scheme change misses.  Read that
  proviso as binding rather than incidental -- naming this
  file against the run-directory root instead, where it is
  present only for jobs that run an SCF, is what D23
  records.  It also keeps the diagnosis
  legible -- two `kp-scf.dat` files diff to the single
  `KPOINT_INTG_CODE` line that differs.

**Policy (client).**  The client supplies the key fields
in `CalcUnit.key_fields`; only it knows which inputs
define identity for its calculations.  Kaleidoscope never
guesses -- a too-broad key risks false hits and wrong
science; a too-narrow key risks needless re-runs.  One cache
serves every client: the producer keeps no cache of its own.

**The key asks "is this the same calculation?", not "is this result
still good?" (VISION 16).**  The engine build is deliberately outside
it.  A rebuilt engine does not make a stored potential wrong -- that
potential is a starting point every later SCF re-converges -- and the
two ways of being wrong are not symmetric: a false *hit* has an escape
valve in `--force` (6.2.3), a false *miss* has none, so the hours are
simply spent again.  The build identity is the field that would make
the key miss most often, since ordinary development changes it
constantly and changes the physics almost never.

*What this gives up, deliberately.*  A directory produced by an older
engine is reused without comment, so a flight inherits that engine's
SCF bug for every unit that hits.  Accepted knowingly: the artifact is
a starting guess, not a published number, and a curator who knows a
fix landed re-runs with `--force`.  A later reader should not read the
absent comparison as an oversight and restore it -- least of all as a
whole-repository commit stamp, which is what this design carried
before and is wrong both ways at once: over-sensitive (a
documentation-only commit invalidates every cached run in the
workspace, measured in TODO C132) and under-protective (editing
Fortran and rebuilding without committing leaves the stamp unchanged,
so the stale-engine case it was meant to catch is the one it misses).

*Recorded, not compared; and a printed plan in place of the guard.*
The build identity is written into the `status.toml` the driver
already keeps per unit (6.2.4) -- no new file -- and stays put on a
hit, describing the run that produced the result rather than the
flight that reused it.  The driver then states its plan before
spending anything: how many units it will reuse and how many it will
run.  That count is the decision a curator makes, so it always
prints.  The per-unit lines behind it -- reuse or run for each, and on
a reuse the build and finish time read from that file -- are the
evidence for the count, and they follow the reporting rule of 5.7
(closed as TODO C131): a run says what it achieved, not what it is
doing, so per-item narration waits for `--verbose`.  The climb calls
the driver once per round (3.12.5), which is exactly why: an
unconditional line per unit would refill the screen C131 cleared, on
the same code path.  The plan is also available as a preview that
dispatches nothing, and there the per-unit lines print in full
without asking -- reading them one by one *is* the whole purpose of
a preview.  `--force` keeps its meaning --
driver-side, all-or-nothing, every hit becomes a miss -- and becomes
the ordinary way a re-run is requested.  TODO C84 makes the recorded
identity trustworthy by having the engine stamp its own; that work is
for the record, never for the cache.

**Prepare before the hit-test.**  Because the producer's
key file is makeinput's output, makeinput must run *before*
the hit-test can read it.  Once the structure is
*materialized* -- the network fetch that yields the local
skeleton (5.7) -- the producer runs makeinput itself, in the
driver, as a cheap *prepare* step: distinct from that
materialize step, and named to match the run directory it
builds (`build_run_dir` prepares, `run_prepared` runs,
6.2.2).  The prepare step is cheap because makeinput is pure
Python and, when a solid's species/type assignment needs it,
adds only a fast `imago -loen` run; the expensive
ground-state SCF is never part of it.  It produces
`structure.dat` and the staged inputs; the hit-test then
byte-compares this freshly built `inputs/structure.dat`
against the prior run's copy at the same relative path (the
prepare step must not clobber that reference before the test
-- a PSEUDOCODE detail) and, only on a miss, launches the
expensive imago SCF.

**Both sides of the compare are `inputs/`.**  makeinput
writes its outputs into an `inputs/` subdirectory of
whatever directory it builds, prepare and run alike, so
`inputs/` is the one surface both sides always have and
the identity compare uses it on both:
`<prepare_dir>/<path>` against `<wingbeat_dir>/<path>`,
the same relative path each side.  A *run* directory
additionally carries some of those files flattened at its
own root, because that is where imago reads them when the
unit actually runs -- but which names are flattened
depends on what that unit's job reads, so the root is a
job-dependent subset and is not a surface the identity
compare may use.  A *prepare* directory is never run and
so is never flattened at all.

**And a root copy that exists must agree with its
`inputs/` copy, or the unit misses.**  This is a second,
separate test, and what makes it worth stating is the pair
of cases it tells apart -- both of which one test asking
only "is the root copy there and equal?" would answer with
the same bare "miss":

- *root copy absent* -- this unit's job does not read that
  file.  Nothing is wrong and nothing is stale; the
  identity compare has already been made on `inputs/`.
- *root copy present and disagreeing* -- imago would read
  a file the key does not describe.  Miss, and re-run.

The second case is the failure "What a commit owes a
surviving run directory" (below) exists to prevent, and
that rule does prevent it at the source by clearing the
root copies a commit supersedes.  This test is the
backstop, held here rather than assumed away two
subsections down: it keeps the property that *the key
describes what the engine will read* local to the cache,
where a reader checking the cache can see it, and it holds
for a directory built before the clearing rule existed or
by any future path that writes a root copy without going
through a commit.  It costs one stat and one byte-compare
per key file, only when the root copy is there to check.

Deciding a hit in the driver, from local files, is what
keeps a re-run cheap: a hit never
reaches the scheduler, so the surviving misses are the only
units that cost a calculation.  Seating the key on
makeinput's output also closes a correctness gap a
raw-skeleton key leaves open -- a skeleton plus a
hand-listed set of scalars silently reuses a stale result
when an unlisted option changes (a functional, a potential),
whereas that change is already present in `structure.dat`
and misses the cache on its own.  Running makeinput in the
driver rather than the worker is also what lets a cached
unit skip the scheduler entirely; where the driver itself
runs (a login node or its own batch job) is settled in
6.2.11.

**What a commit owes a surviving run directory.**  The root copies the
compare above declines to read still have to be right, because they are
what the engine reads, and keeping them so is the write side's job.
The flattened root copies are not makeinput's doing: makeinput writes
`inputs/` and
nothing else.  It is `imago.py` that copies each file up to the
run-directory root on the first run, when the root copy is absent, and
that thereafter reads the root copy in preference to the staged one.
The root copy is a cache of `inputs/` -- populated once, invalidated
never.

That precedence is right for a directory a person runs by hand: build
the deck once, edit `kp-scf.dat` in place, re-run, and the edit
survives.  It is wrong the moment a driver commits authoritative staged
inputs into a directory that already holds root copies.  The commit
refreshes `inputs/`, the root copies keep the previous calculation's
contents, and the engine reads the root copies -- so the run executes
the OLD physics while the key file, the run's own `summary`, and the
flight report all describe the new.

This is not the false hit of the two-key-file correction above, and in
one respect it is worse.  The root-copy agreement test above catches
it, so the directory misses correctly, every time, forever: it pays the
full price of a calculation on every re-run and returns the old answer
on every one.  There is no `--force` escape, because `--force` only
turns hits into misses and this is already a miss.  The only recovery
is deleting the run directory -- which means the cache's whole purpose,
deciding reuse from local files, is what a curator must give up to get
a correct answer.

Note which way that dependency runs.  The agreement test makes the
stale directory *fail safe*; the rule below is what stops it arising,
so a curator never meets the unrecoverable miss at all.  Neither
substitutes for the other, and a later reader should not drop the test
on the grounds that the rule prevents the case, nor relax the rule on
the grounds that the test catches it.

**The rule: a commit removes the run directory's root copy of every
name it stages, and lets `imago.py` repopulate it.**  Delete, do not
overwrite.  Overwriting would require the commit step to know which
staged names get flattened and where; that knowledge already lives in
`imago.py`, and a second copy of it would drift.  Deleting needs no
such list: an absent root copy is unambiguous, `imago.py`'s existing
copy-up refills it from the staged file, and there stays exactly one
writer of the root copy and one source for its contents.

Inverting the precedence in `imago.py` -- reading `inputs/` first --
would fix the driver's case by silently discarding a hand edit in every
other case.  The precedence is not the defect.  What was missing is
anyone whose job it is to declare a root copy stale, and the commit is
the only step in a position to know.

The obligation belongs to the commit, not to makeinput.  makeinput
builds into `inputs/` and never owns the root, and on the producer path
it builds a *prepare* directory and never sees the run directory at
all, so no amount of cleaning on its side can reach these files.  A
`--reset` guaranteeing a clean build directory is a reasonable
convenience for a hand-run rebuild and for the wingbeat's
build-in-place branch (6.2.2), but it is a separate matter and must not
be mistaken for this fix.

*What a commit deliberately does not remove.*  The stored potential
(`gs_scfV-*.dat`) is an output of the previous run that the next run
picks up as a starting guess, and it stays.  That follows the position
this section already takes: the key asks whether this is the same
calculation, not whether the result is still good, and a potential is a
starting point every SCF re-converges.  Only the inputs decide what
physics runs.

*The case that established this.*  On 2026-07-31 the si_cmce metal was
re-run with `kpoint_integration` changed from `linear-tetrahedral` to
`gaussian`.  The cache behaved exactly as the two-key-file correction
intends -- all 27 rungs missed on `kp-scf.dat` and re-ran -- and every
root `kp-scf.dat` still read `KPOINT_INTG_CODE 1`.  All 27 energies
reproduced the tetrahedral ladder to the eighth decimal, the SCF output
still printed its tetrahedron population line, and the run's own
`summary` reported `SCF KP Integration = Gaussian`.  Eight minutes of
compute bought a verbatim copy of the answer it was meant to be
compared against.

The boundary with 6.1's checkpointing is clean and worth
restating: `imago.py` resumes *within* a run directory
(skip completed integrals, skip an already-done basis
SCF); kaleidoscope decides whether to *launch* the run
directory at all.  The two never overlap.

#### 6.2.6 Harvest handoff and the flight report

Kaleidoscope returns a `FlightReport`: one entry per
unit, each carrying `id`, `calc`, `status`, `detail`,
`wingbeat_dir`, `runtime_seconds`, and `message` -- exactly
the generic `status.toml` fields, nothing domain-specific.
An optional per-unit `on_outcome` callback (6.2.1) fires
as each unit reaches a terminal state, so a client can
stream-process rather than wait for the whole batch.

**Harvest stays on the client side.**  Kaleidoscope does
not read domain data out of run directories (Principle
9).  The handoff is the run directory itself: the wingbeat
persisted its native result there (`result.toml`), so the
client walks the report and, for each unit it deems
acceptable, opens `wingbeat_dir` and reads what it needs.  For
the producer that means: keep units whose `detail ==
"converged"`, reload the 6.1.2 `ImagoResult` from
`result.toml`, read the named site's type block from the
converged `scfV` at `result.outputs["scfV"]` (a multi-type
file; the site's type number comes from `datSkl.map`),
taking that block's coefficients and alphas together (5.7 /
ARCHITECTURE 9.7).  Non-converged or failed units are simply
skipped -- recorded in the report, never harvested.

This is the precise shape of the C48.3 producer-as-client
relationship: kaleidoscope runs and tracks the batch and
owns the cache; the producer declares the units and the
key, then harvests converged potentials from the run
dirs it is told about.

#### 6.2.7 Open details (for PSEUDOCODE / implementation)

Deferred to the PSEUDOCODE pass for D13 or to C68; none
changes the contracts above.

- **Parsl `Config` specifics.**  Executor type, SLURM
  provider parameters, worker counts, and walltime are
  deployment configuration the client supplies, not
  design.
- **`lost`-unit retry policy.**  Whether a `lost` unit is
  retried automatically (Parsl's own retry, or a
  kaleidoscope re-dispatch on the next flight run via
  its non-`done` status) versus left for the client to
  re-launch.  The cache mechanism already makes a plain
  re-run safe; the open question is only whether to
  retry *eagerly*.
- **`flight.toml` as an authoring surface.**  Whether
  it may be hand-written as the primary input rather than
  always generated from the in-process `Flight`.
- **Concurrency limits for tightly-iterative units.**
  Whether such units need a distinct executor or a
  resource cap so a few long inner loops do not starve a
  parallel sweep sharing the same allocation.
- **`result.toml` for non-Imago wingbeats.**  The Imago
  wingbeat persists an `ImagoResult`; what a future
  non-Imago wingbeat persists (and how a mixed-wingbeat
  client reads it back) is that wingbeat's contract, set
  when the wingbeat is added, not here.
- **Producer dispatch `Config` source -- RESOLVED
  (6.2.11).**  How the producer (and other clients) obtain
  a Parsl `Config` -- a tiered per-site resource-control
  file plus a few per-run CLI choices, assembled by a
  shared generator in kaleidoscope -- is settled in 6.2.11.
  Scheduler dispatch is the default; an in-process local
  run is the explicit opt-out.  The code is TODO C100.
- **Right-sizing heterogeneous parallel units.**  Giving
  each unit a block sized to its own predicted cost
  (per-size executors keyed on a section-8 hint) versus one
  uniform worker slice; deferred until imago is parallel
  and the cost predictor exists.

#### 6.2.8 Flight-builder helper for predict-then-verify

> **Where the producer's k-point convergence lives now.**  The
> producer drives k-point convergence through the adaptive mesh
> climb (DESIGN 3.12, producer flow in 5.7), which predicts in
> density but searches in mesh.  The one-shot density-grid builder
> `build_kpoint_convergence` this subsection designed is retired:
> DESIGN 7.7 documents its split into `predict_kpoint_density`
> (predict only) plus the climb machinery (`build_mesh_unit` per
> rung; `mesh_climb` drives the search).  The verification-grid
> design below is retained as the rationale the climb inherits --
> predict a converged operating point, then verify around it --
> now realized by a mesh search rather than a fixed grid of
> densities.

This subsection designs the **first option-axis builder
helper** living inside `src/scripts/kaleidoscope/`: a
small factory function that turns "a structure plus an
options dict plus a loaded `Dataspace` (DESIGN 7.4)" into
a flight of `CalcUnit`s laid out as a verification grid
around the predictor's predicted operating point.  It is
the corollary-of-Principle-12 builder split mentioned in
the 6.2 intro: option-axis sweeps live here, and this is
the first.  Structure-axis sweeps live elsewhere
(`structure_control`, acquisition) and are not in
kaleidoscope's scope.

**Why this helper is in kaleidoscope's package and not
upstream.**  Domain awareness creeps in along three axes
when building such a flight: which guidance entry to
consume, how wide to make the verification grid, and how
to spell the per-grid-point `<calc>` tag (6.2.4).  The
first two are the historical-guidance DB's contract
(DESIGN 7), the third is kaleidoscope's tag convention
(6.2.4).  Placing the helper inside
`src/scripts/kaleidoscope/` keeps Principle 12 honest:
the dispatch *core* (6.2.1-6.2.7) is dumb and stays so;
the *helper* is a separate optional convenience that
domain-aware clients can call.  A client building
sweeps without using the DB skips the helper and
constructs `CalcUnit`s directly.

**Inputs and outputs.**

```
build_kpoint_convergence(
    structure,                 # StructureControl or skl path
    options,                   # dict of non-swept RUN SETTINGS in
                               #   each tool's own coded vocabulary:
                               #   scf_basis, xccode, scfkpint,
                               #   converg, kpshift, ... held fixed
                               #   across the grid and copied
                               #   verbatim into every CalcUnit.
                               #   Carries NO physics-name keys and
                               #   no bookkeeping -- every key is a
                               #   real tool input, and the wingbeat
                               #   forwards it as-is (DESIGN 6.2.10).
    dataspace,                 # Dataspace loaded by
                               #   guidance_db.load() from
                               #   share/historicalGuidanceDB/
                               #   (DESIGN 7.4)
    system_type,               # "crystalline" / "amorphous"
                               #   / "nanostructure" /
                               #   "molecular" (DESIGN 7.2)
    submodel,                  # dict of the three physics-name
                               #   choices the predictor and the
                               #   PredictionRecord speak: "basis",
                               #   "functional", "kpoint_integration"
                               #   (DESIGN 7.6 step 2).  Kept OUT of
                               #   `options` because makeinput would
                               #   reject these names -- they are a
                               #   prediction input, not a tool
                               #   setting (DESIGN 6.2.10).
    verify       = True,       # False -> trust mode (see
                               #   6.2.1 trust-mode note)
    id           = None,       # flight-level unit id; if
                               #   None, derived from
                               #   structure path
    center       = None,       # curator-pinned k-density
                               #   (6.2.9): bypass the
                               #   predictor and build the
                               #   grid around this value
    root         = "",         # workspace root for the
                               #   returned flight; "" lets a
                               #   multi-structure producer
                               #   supply the shared root when
                               #   merging the per-structure
                               #   flights
)  ->  (Flight, PredictionRecord)
```

**Algorithm sketch.**

```
1.  Compute the query signature for the structure per
    DESIGN 7.4 (if `structure` is a path, load it into a
    StructureControl first):
        query_sig = compute_signature(structure,
                        system_type, dataspace.group_table)
    This builds the 13-d composition vector and (for
    crystalline) the lattice-family one-hot; system_type
    is fixed by argument.

2.  Query the predictor (skipped entirely when `center`
    is given -- the curator override consults no history).
    `predict` is the DESIGN 7.4 free function over the
    loaded Dataspace, not a method on a `db` object; the
    (basis, functional, kpoint_integration) sub-model is
    read from the `submodel` dict (DESIGN 7.6 step 2), NOT
    from `options` -- those physics names never enter the
    tool-facing options (DESIGN 6.2.10):
        result = predict(dataspace, query_sig,
                         submodel["basis"],
                         submodel["functional"],
                         submodel["kpoint_integration"])

    `result` is a PredictionResult (DESIGN 7.4) carrying
    the predicted converged k-density, a combined
    confidence score (stage-1 x stage-2 variance, DESIGN
    7.6), an `is_under_trained` flag, the intermediate
    `predicted_gap` / `predicted_magnetization`, and the
    neighbor entry_ids that produced the prediction.

3.  Decide the verification grid:

      if center is not None:
          # curator override (6.2.9): a tight verify grid
          #   centred on the pinned density, or a single
          #   point when not verifying.  No prediction.
          result      = None
          grid_values = (build_verification_grid(center, 1.0)
                         if verify else [center])
          policy      = "curator_override"

      elif not verify:
          # trust mode: one CalcUnit at the predicted
          #   value, no widening.
          grid_values = [result.predicted_kpoint_density]
          policy      = "trust_no_verify"

      elif result.is_under_trained:
          # no useful prior; wide-grid fallback
          #   (DESIGN 7.9).
          grid_values = default_wide_kpoint_density_grid()
          policy      = "wide_grid_no_prior"

      else:
          # predict-then-verify with variance-aware
          #   widening (DESIGN 7.7).
          grid_values = build_verification_grid(
                          result.predicted_kpoint_density,
                          result.confidence,
                       )
          policy      = "verify_around_prediction"

4.  Round and dedupe the grid to integer k-densities,
    then build one CalcUnit per value.  Each value is an
    integer in BOTH the makeinput `kpd` option and the
    `kpt-density-<int>` tag, so the on-disk tag parses
    back to exactly the swept value (6.2.4
    bidirectionality).  The wide-grid defaults (DESIGN
    7.9) are already integers; build_verification_grid's
    logspace floats round here.  Deduping collapses a
    degenerate grid where rounding merged two close
    logspace points:

      kpd_grid = sorted(set(round(v) for v in grid_values))
      units = []
      for kpd_int in kpd_grid:
          unit_options = dict(options)         # tool-only:
                                               #   forwarded as-is
          unit_options["kpd"] = kpd_int        # makeinput
                                               #   options key
          calc_axes = {"kpt-density": kpd_int} # tag-tree
                                               #   display name
          units.append(CalcUnit(
              id        = id,
              calc      = build_calc_tag(calc_axes),
              structure = structure,
              options   = unit_options,
              wingbeat  = "imago",
              kind      = "convergence",       # default role
              key_fields = standard_key_fields(),
          ))

    `build_calc_tag(calc_axes)` returns a
    `tuple[str, ...]` of `<axis>-<value>` directory
    components -- the on-disk representation of the
    sweep position per CalcUnit.calc (6.2.1) and the
    tag-tree convention (6.2.4).  In v1 it is the single
    `("kpt-density-<int>",)` component: one varied axis.

5.  Assemble the PredictionRecord -- the full field set,
    identical to DESIGN 7.7 step 5 and matching the
    [flight.predictions.<id>] fields the harvest hook
    recovers (DESIGN 7.8).  In predict mode `predict()`
    always returns a PredictionResult (never None, DESIGN
    7.4), so no None-guards are needed; the under-trained
    case is carried by `is_under_trained`:

      prediction_record = PredictionRecord(
          policy                   = policy,
          predicted_kpoint_density =
              result.predicted_kpoint_density,
          confidence               = result.confidence,
          is_under_trained         = result.is_under_trained,
          neighbor_entry_ids       = result.neighbor_entry_ids,
          predicted_gap            = result.predicted_gap,
          predicted_magnetization  =
              result.predicted_magnetization,
          system_type              = system_type,
          feature_vector           = query_sig,
          basis                    = submodel["basis"],
          functional               = submodel["functional"],
          kpoint_integration       =
              submodel["kpoint_integration"],
      )

    The (basis, functional, kpoint_integration) sub-model
    enters the helper as the separate `submodel` dict and is
    recorded ON the per-structure record and ONLY there -- it
    is neither copied into the flight-level `fixed_axes`
    (6.2.9) nor mixed into the tool-facing `options`, so the
    same fact never lives in two places and makeinput never
    sees a physics name it would reject (DESIGN 6.2.10).  This
    is what keeps a combined multi-structure flight whose
    structures use different sub-models harvestable: each
    structure's harvest reads its own sub-model from its own
    record (6.2.9; DESIGN 7.8 step 3f).

    In curator-override mode (`center` given) there is no
    `result`: the record instead documents the pinned value
    -- `predicted_kpoint_density = center`, `confidence =
    1.0`, `is_under_trained = False`, empty
    `neighbor_entry_ids`, and `None` predicted character --
    with `feature_vector = query_sig` and the three sub-model
    axes still recorded.

6.  Record the sweep shape so serialize_flight emits
    the [flight.sweep] block (PSEUDOCODE 13.1) and the
    harvest hook can recover the varied axis without
    re-deriving it from run-dir paths (DESIGN 7.8 step
    3a).  In v1 the single varied axis is k-density;
    `fixed_axes` is empty -- the sub-model the run used is
    carried on the per-structure record (step 5), not
    duplicated here (6.2.9):

      sweep = SweepRecord(
          varied_axes = ("kpt-density",),
          fixed_axes  = {},
      )

    Return (Flight(units=units, sweep=sweep, ...),
    prediction_record).  The helper attaches
    `prediction_record` to the Flight under
    `metadata["predictions"][id]` (a one-entry mapping for
    a single structure; 6.2.9) so the harvest hook (DESIGN
    7.8) recovers it from [flight.predictions.<id>] in
    flight.toml.  A multi-structure producer merges these
    one-entry mappings into a combined flight.
```

**Trust mode and the harvest contract.**  When
`verify=False` the helper builds a single-unit flight.
The producer (or any caller) still harvests the
converged potential or other deliverables from that one
run.  Per 6.2.1, trust-mode harvest does *not* auto-stage
a new guidance entry -- a single converged calculation
is weaker evidence than a converged grid, and the user
asked for trust, not for new evidence.  A curator who
wants the trusted value reinforced into the dataspace
can stage it manually per DESIGN 7.4 / 7.8.

**Cross-references.**  The pieces this helper coordinates:

- DESIGN 7.4 -- signature computation
  (`compute_signature`, returning a `Signature`) and the
  `predict(dataspace, query, basis, functional,
  kpoint_integration)` free function (not a method on a
  `db` object).
- DESIGN 7.6 -- the k-NN regression `predict()` runs over
  the dataspace, with the variance-aware confidence.
- DESIGN 7.7 -- `build_verification_grid` widening
  function.
- DESIGN 7.9 -- `default_wide_kpoint_density_grid` and
  the under-trained / no-prior fallback path.
- 6.2.4 -- the `<calc>` tag convention this helper's
  `build_calc_tag` emits.
- 6.2.6 -- the harvest handoff that consumes the
  `PredictionRecord` to write back into the dataspace.

**Single varied axis in v1.**  `build_kpoint_convergence`
sweeps exactly one axis -- k-density -- so `Flight.sweep`
always has `varied_axes = ("kpt-density",)` and every
`CalcUnit.calc` is a one-element tuple.  This matches
DESIGN 7.2's "exactly one verified target" and DESIGN
7.7's single-axis grid.  An earlier draft carried an
`extra_axes` parameter for additional swept axes, but its
sketch conflated a constant tag-level (dict `.update`)
with a true Cartesian sweep and was dropped; genuine
multi-axis sweeps belong in a future helper (next
paragraph), which can build the nested 6.2.4 tag tree and
a multi-entry `varied_axes`.

**Future option-axis builder helpers** will live alongside
this one (multi-axis sweeps, XANES-target sweeps, basis-
size sweeps), each following the same shape: an upstream
domain-aware library plus a small helper that turns its
query result into a `Flight` with the right tag
convention.  None of those helpers belongs inside the
dispatch core; all of them will share the path conventions
and the `PredictionRecord` mechanism this first helper
establishes.

#### 6.2.9 Multi-structure flights: per-structure prediction and run kinds

6.2.8 builds a flight for *one* structure.  A producer
that runs a *set* of structures -- the initial-potential
builder (5.7), and any later survey over many systems --
wants all their runs dispatched as one flat batch (a
single cluster submission, not one per structure).  Two
small additions to the 6.2.1 model let a single flight
carry many structures without losing per-structure
meaning.

**Per-structure prediction.**  A single structure has one
`PredictionRecord`.  For a set of structures a lone
record on the flight is wrong: each structure has its own
predicted operating point, its own confidence, and --
decisively -- its own `system_type`, which determines how
that structure's feature signature is computed.  A
multi-structure flight therefore carries a *mapping* from
structure id to prediction:

```
metadata["predictions"][<structure_id>] = PredictionRecord
```

The single-structure builder (6.2.8) produces a one-entry
mapping, so the single and multi cases share one shape and
the old singleton key is retired.  The harvester already
groups runs by structure id (6.2.6), so when it processes a
structure's group it looks that id up in the mapping; the
flight-wide trust check of 6.2.6 becomes a per-structure
check.

**Per-structure sub-model.**  The (basis, functional,
kpoint_integration) sub-model travels on the per-structure
`PredictionRecord` for the same reason `system_type` does:
in a combined multi-structure flight these axes can differ
per structure (5.7 allows a manifest to set them per
reference solid), so a single flight-level value is wrong.
The sub-model is recorded on the per-structure record and
*only* there -- it is deliberately not also written into
`sweep.fixed_axes`, even for a single-structure flight where
the three would be genuinely constant.  Storing the same
fact in two places invites both drift (the two copies
disagreeing after a later edit) and reader confusion (which
copy is authoritative?), so the design keeps exactly one
home.  The builder receives that sub-model as a dedicated
`submodel` dict, deliberately separate from the tool-facing
`options` it forwards to makeinput and imago (6.2.8 /
6.2.10): the three physics names are a prediction input, not
a tool setting.  The guidance harvest (7.8 step 3f) reads each
structure's sub-model back from *its own* record; a flight
with no record for a structure does not yield that
structure's sub-model and so cannot be harvested into the
dataspace (7.8).  (Three resolutions were weighed: require
one uniform sub-model per producer run; carry the three axes
per record; or a per-structure `fixed_axes` map.  The
per-record form was chosen -- the record already travels per
id and the prediction *was* made under that sub-model, so it
is the record's natural home, and it keeps the per-solid
override 5.7 grants.  `sweep.fixed_axes` remains a general
SweepRecord field for any future axis a flight truly holds
constant across every unit, but in v1 it has no occupant.)

**The mode rides on the prediction.**  A `PredictionRecord`
already names which grid path produced it in its `policy`
field.  That field *is* the per-structure convergence mode,
and a producer may choose it independently per structure:

- `wide_grid_no_prior` -- a broad sweep, used when guidance
  has no usable prior.
- `verify_around_prediction` -- a narrow sweep centred on
  the predicted value.
- `trust_no_verify` -- a single calculation at the predicted
  value; no sweep.
- `curator_override` -- a single point, or a tight sweep,
  centred on a value the curator pinned by hand (the 5.7
  `kpoint_spec` override; this mode bypasses the predictor).

This is the "broad / narrow / none / override" choice made
once per structure -- the nested-loop shape: one outer list
of structures, each with its own inner convergence strategy.

**Run kind.**  A flight may hold runs that are *not*
convergence-sweep points.  The initial-potential builder,
for one, also dispatches a structure-only
`imago -loen -scf no` run per declared fingerprint (5.7),
which the convergence harvester must not mistake for a grid
point.  So every `CalcUnit` carries a `kind` label -- a
short string the dispatch core stores and round-trips but
never interprets (Principle 9) -- and each harvester
consumes only the kinds it understands:

- `kind = "convergence"` -- a k-density grid point; read by
  the historical-guidance harvester (k-density + gap) and by
  the initial-potential harvester (converged potential).
- `kind = "fingerprint"` -- a structure-only loen run; read
  by the fingerprint harvester.

The default kind is `"convergence"`, so an ordinary
single-purpose sweep needs no annotation; only the extra
runs are tagged.  The convergence harvester selects
`kind == "convergence"` before grouping, which is why a
fingerprint run that shares its structure's id no longer
pollutes the grid.

*Why a label rather than a tag convention.*  One could
instead infer "is this a sweep point?" by parsing each
run's `<calc>` tag against the flight's varied axis (6.2.4)
-- a `kpt-density-200` tag is a sweep point, a
`loen-bispec-...` tag is not.  That works for today's two
kinds but is implicit string-matching; an explicit `kind`
reads plainly to a student and extends to a third kind
without new parsing rules.

**Harvest is general (6.2.6 restated).**  "Harvest" is the
general act of walking a finished flight and pulling out a
*specific* result; the swept k-density is only one target.
The same finished flight feeds several harvesters -- the
historical-guidance harvester (k-density), the
initial-potential harvester (potential), the fingerprint
harvester (descriptor) -- each selecting its `kind` and,
where it needs the prediction, indexing
`metadata["predictions"]` by structure id.  The dispatch
core stays domain-ignorant throughout.

#### 6.2.10 The makeinput/imago option-contract seam

*The collision this resolves.*  A unit carries a single
`options` dict (6.2.1), and the default wingbeat forwarded it
**whole** to both tools: `makeinput.build_run_dir(structure,
options, ...)` to build the input deck, and
`imago.ScriptSettings.from_options(options)` to drive the run.
That only works if every key is meaningful to both readers, and
it is not.  makeinput validates **strictly** -- an unrecognised
dest is a contract fault and raises (`unknown makeinput option:
'basis'`) -- while imago reads **leniently**, taking only the
keys it knows.  The two tools also use **disjoint vocabularies**
for the same physics: the basis choice is an imago run-time
selection (`scf_basis`, coded `fb -> 2` via `BASIS_CODE_MAP`)
and is never a makeinput dest at all, because makeinput writes
*all three* basis sets into `imago.dat` as an overlapping set
and the Fortran run selects one.  So the first imago-only key
the producer emitted (`basis`) aborted every unit before
makeinput could build anything.

*Two root causes, kept separate.*

1. **One options dictionary, two tools.**  The single `options`
   dictionary must serve a strict consumer (makeinput) and a
   lenient one (imago) whose recognised keys do not overlap.
2. **Wrong vocabulary.**  The producer emitted physics names
   (`functional`, `kpoint_integration`, `kpoint_shift`,
   `scf_threshold`) where the tools expect their own dest names
   and coded values (`xccode = 100`, `scfkpint = 1`, ...), and it
   emitted build-identity bookkeeping (`imago_commit`) that is
   not a tool input at all.

*Freedom to refactor the tools.*  `makeinput.py` and `imago.py`
are **ours to change** -- they are not fixed external programs.
Where a change to either makes the split cleaner (a new dest such
as the `-converg` option below, an exported `OPTION_KEYS` set, a
helper that reports which keys a tool recognises, or a tidier
`from_options` contract), prefer changing the tool over
contorting the wingbeat around its present shape.  The decisions
below assume that latitude.

*Decision 1 -- the wingbeat owns the split.*  Partitioning the
options dictionary is the **wingbeat's** responsibility, not
`run_structure`'s.  The wingbeat is the one component that
already runs *both* tools
and is, by construction, the imago-specific adapter (6.2.2);
letting it route options keeps the dispatch core domain-ignorant
(Principle 8) while placing the makeinput/imago knowledge exactly
where the rest of that knowledge already lives.  `run_structure`
is therefore no longer a splitter (this amends 6.1.3 / 6.3.6):
the wingbeat calls `makeinput.build_run_dir` and
`imago.run_prepared` itself, handing each its own separated set
of options.

*Decision 2 -- the producer speaks the tools' vocabulary; the
wingbeat is a pure router.*  `make_producer_options` (5.7)
translates the manifest's human-readable physics
(`functional = "wigner"`, `kpoint_integration =
"linear-tetrahedral"`, `basis = "fb"`) into the **dest-keyed,
coded** options the `from_options` APIs already require
(`xccode = 100`, `scfkpint = 1`, `scf_basis = "fb"`, ...).  The
wingbeat then routes purely by namespace and never value-codes:
the translation lives in the producer, where the physics intent
is known, mirroring how `-xccode` already takes the integer code
defined in `xc_code.dat`.

*The physics names still feed the builder -- through their own
channel.*  Those same three names also drive the flight builder's
predictor and its `PredictionRecord` (6.2.8), which need the human
words (`wigner`), not the codes (`100`).  They reach the builder as
a separate `submodel` dict, never through `options`: the coded
`options` stay strictly tool-facing, and the human sub-model keeps
its own home (6.2.8 / 6.2.9).  Only the basis appears in both
channels -- as `submodel["basis"]` and the run-time `scf_basis` --
because it is genuinely both a prediction input and an imago
setting; `functional` and `kpoint_integration` carry a different
value in each channel (`wigner` vs `100`) and so never collide.

*The routing rule (two buckets).*  The wingbeat splits a
unit's options into:

- **imago run options** -- the fixed, known imago key set
  `{job, edge, scf_basis, pscf_basis, serialxyz, valgrind}`
  (6.1), exported as `imago.OPTION_KEYS` so the wingbeat does not
  hard-code it -> handed to `from_options`.
- **makeinput build options** -- everything else, handed to
  `build_run_dir`.  makeinput **keeps its strict unknown-key
  check**, which now serves as the typo backstop: a key that is
  neither an imago key nor a real makeinput dest still raises, so
  the safety that strictness buys is preserved.

*Bookkeeping is not an option.*  `options` is a dictionary of
*tool inputs*, and a fact that reaches neither tool has no business
in it.  The build identity is the standing example: it is recorded
per run and never compared (6.2.5), so it is neither an imago
setting nor a makeinput dest nor part of the key.  It therefore
rides on the `CalcUnit` itself, in a small free-form `record`
mapping the driver copies verbatim into `status.toml` at launch
and never interprets.  That keeps a third "dropped before
forwarding" bucket out of the routing rule entirely, and it keeps
makeinput's strict check meaningful -- an unrecognised key in
`options` is now always a typo, never a deliberate passenger.

| Producer emits | Bucket | Tool dest / note |
| --- | --- | --- |
| `scf_basis` | imago | basis selection, `fb -> 2` |
| `kpd` | makeinput | k-point density (already correct) |
| `xccode` | makeinput | XC functional code (wigner = 100) |
| `scfkpint` | makeinput | k-point integration (LAT = 1) |
| `kpshift` | makeinput | gamma-centred mesh offset |
| `converg` | makeinput | SCF threshold (new dest; below) |
| build identity | not an option | rides on `unit.record` (above) |

*Designed for setting migration -- not rigid about today's
split.*  The routing is by each tool's recognised-key set, not a
hard-wired ownership map, so a setting can move between the tools
without reworking the seam.  Concretely, the basis lives on the
imago side **today** only because `scf_basis` is in
`imago.OPTION_KEYS` and no makeinput basis dest exists; if a
future makeinput grows a real basis option, dropping `scf_basis`
from `imago.OPTION_KEYS` lets the basis key fall through to
makeinput on its own.  The one case the present "imago set, else
makeinput" rule does not yet cover is a setting that must reach
**both** tools at once; that would be handled by routing on each
tool's explicit recognised-set and forwarding a shared key to
both -- the natural extension point, deferred until a real
both-tools setting exists.

*Decision 3 -- SCF convergence threads like `xccode`.*  makeinput
currently has **no** dest for the SCF convergence limit: it
sources `converg_main` from the rc file and writes it into
`imago.dat`.  To let the producer pin it per reference solid, add
a makeinput option `-converg` (dest `converg`, `type=float`) that
**overrides** the rc `converg_main` when supplied and falls back
to it when absent -- structurally identical to `-xccode`
defaulting to 100.  `make_producer_options` maps the manifest
`scf_threshold` onto `converg`.  The value stays a cache-key
scalar (6.2.5), so `standard_key_fields`' `_KEY_SCALAR_NAMES` is
`("converg",)` -- the cache keys on the dest the run actually
used, and on nothing else scalar.

*Related robustness fix (surfaced by the failed smoke run).*
When every unit fails this way, no `result.toml` is written, and
opening a missing one raised `FileNotFoundError`.  A failed or
result-less unit must be treated as **non-converged** (logged and
skipped, 5.7), never an uncaught crash: the report entry `collect`
builds from `status.toml` (6.2.3) carries the terminal status, and
the climb dispatcher's `next_rung` reads it before ever opening a
`result.toml` -- a unit whose status is not a completed run yields
the FAILED marker, so the material stops non-converged (4e.5) and no
missing `result.toml` is opened.

*Follow-on code (for TODO).*  (a) add makeinput `-converg`;
(b) rewrite `make_producer_options` to emit the dest-keyed, coded
vocabulary above; (c) export `imago.OPTION_KEYS` and retire the
third routing bucket -- delete `kaleidoscope.wingbeats`'
`CACHE_ONLY_KEYS` and the partition branch that reads it, and have
the producer's unit builders set `unit.record` instead, which is
where the build identity now travels.  Those two halves must land
*together*: with the bucket gone, a key that reaches neither tool
raises, so a `make_producer_options` still emitting `imago_commit`
into `options` would abort every unit with `unknown makeinput
option: 'imago_commit'` -- the very failure this seam was written
to fix.  (d) move the
partition into `ImagoWingbeat.run` and retire the single-shared-
options call to `run_structure`; (e) update `_KEY_SCALAR_NAMES`;
(f) the completion gate reads `status.toml` before any `result.toml`
-- `collect` records the terminal status in the report entry and the
climb dispatcher checks it before reading a result -- so a missing one
cannot crash the harvest.

#### 6.2.11 Cluster dispatch configuration

Section 6.2.3 establishes that a flight reaches SLURM purely
through its Parsl `Config`, and that *only the `Config`
changes* between a laptop, an interactive node, and a batch
allocation.  This subsection settles how a client -- the
producer first, other flights later -- actually obtains that
`Config`, so the hardcoded local executor of ARCHITECTURE 9.7
gives way to scheduler dispatch by default, with an in-process
local run kept as a deliberate opt-out.  It resolves the four
questions ARCHITECTURE 9.8 left open.

**The three configuration layers.**  A cluster submission is
assembled from three sources, each owned by whoever knows it
best (ARCHITECTURE 9.4):

1. *Site facts* -- the cluster and account, which do not
   change between runs and differ between users: queue names,
   the account string, cores (and accelerators) per node, and
   the commands a worker runs to bring up the imago
   environment.  These live in a dedicated settings file
   (decision 1).
2. *Per-run choices* -- what this particular flight wants: the
   dispatch shape, which queue, how many nodes, the time
   limit (decision 2).
3. *Per-unit size* -- how much one calculation needs.  For now
   a single uniform value; predicting it per calculation is
   deferred (decision 3).

**Decision 1 -- site facts live in a dedicated, tiered
settings file.**  Following the established `*rc.py`
convention (a module returning a `parameters_and_defaults()`
dictionary), cluster facts live in their own file rather than
mixed into `imagorc`.  The file is *tiered*: a newcomer fills
a small core and everything else takes a built-in default,
while a power user may supply as much detail as they wish.
Only the core is required; any omitted key uses its default.

*Getting-started core (enough to dispatch at all).*

- `partitions` -- the queue(s) available; the first is the
  default queue.
- `worker_init` -- the shell commands a worker runs before
  imago (activate the environment, load modules, set paths),
  so a worker can find imago.
- `account` -- the scheduler account string; required only
  where the cluster demands one, omitted otherwise.

*Performance tuning (optional; improves throughput).*

- `cores_per_node` -- lets the generator pack workers onto a
  node; defaults to one worker per node when absent.
- `workers_per_node` / `cores_per_worker` -- how many
  calculations run at once on a node and how many cores each
  gets (today, with serial imago, one core each and as many
  workers as cores).
- default `nodes`, `walltime`, and `default_topology`, so a
  common run needs no per-run options at all.
- `max_blocks` -- how many allocations the pooled shape may
  grow to when work backs up.
- `memory_per_node` / `memory_per_worker` -- two *distinct*
  memory concepts, deliberately not conflated.  A worker is one
  calculation, so `memory_per_worker` is the memory ONE
  calculation needs: it is the *request*, expressed in
  gigabytes, and it is what the generator spends.
  `memory_per_node` is a node's *physical capacity*, in
  megabytes -- what the hardware has, which is what
  `cluster_probe` can discover from the scheduler.  It is a
  *ceiling*, never a request: the generator does not spend it.
  Keeping them apart resolves a naming trap the single-field
  form fell into -- a field named for node capacity but spent
  as a per-job request, forcing every block to reserve a whole
  node's memory.  The `--mem` the generator writes is
  *derived*, not copied: SLURM's `--mem` is a per-node figure,
  and a node runs as many calculations at once as it packs
  workers, so the per-node request is
  `memory_per_worker x workers_on_the_node` -- one worker's
  worth under the per-job shape (one calculation per node),
  the packed worker count under the pooled shape.  This split
  also opens the forward path: a later automatic
  memory-estimator will predict a calculation's need per
  structure and feed `memory_per_worker` directly, while
  `memory_per_node` stands ready as the capacity ceiling to
  check that estimate against -- a limit, a warning threshold,
  or a packing constraint, as the estimator's design settles.

*Advanced and forward-looking (power users; future imago).*

- `launcher` -- how a single calculation is started across
  cores or ranks; trivial today (serial), the seam for MPI /
  GPU runs later.
- `ranks_per_worker` / `threads_per_rank` -- the hybrid
  parallel split once imago runs in parallel: how many MPI
  ranks one calculation spawns and how many OpenMP threads
  each rank drives.  Their product is the cores the
  calculation occupies, so the two together let a user trade
  message-passing breadth against shared-memory threading to
  match the machine and the problem.
- `binding` -- how ranks and threads are pinned to the
  hardware: to cores, to sockets, or to NUMA memory domains.
  Pinning keeps a rank's threads on cores that share a cache
  and a memory controller, which on a multi-socket node is
  often the difference between scaling and stalling on remote
  memory traffic.  Defaults to the scheduler's own placement
  when absent.
- `omp_places` / `omp_proc_bind` -- the finer OpenMP thread-
  placement controls (spread across sockets versus packed
  onto neighbouring cores), for a user who wants to tune
  thread locality beyond the coarse `binding` choice.
- accelerator facts (`gpus_per_node` and how to request them)
  for the future GPU path.
- per-queue overrides, so a setting may differ by queue.
- named profiles, so a user with access to several clusters
  selects one by name.
- `extra_scheduler_options` -- a raw passthrough of arbitrary
  scheduler directives, and a final escape hatch for settings
  the schema does not name, so a power user is never blocked.

The principle is that the *core is tiny and the rest is
invited*: approachable for someone bringing up their first
cluster, rewarding for someone who wants to tune it.

**How the layers resolve.**  Three of the settings above are
not values but *overlays* on the others, so the order they
apply in is part of the contract.  Most general first:

1. the built-in defaults of `parameters_and_defaults()`;
2. the named **profile**, when `--profile` selects one --
   a user with access to several clusters keeps one file;
3. the **per-queue override** for the queue this run will
   actually use, because a setting may legitimately differ
   by queue (a debug queue with a short walltime cap, a
   large-memory queue with a different per-node capacity);
4. the **per-run command-line flags** (decision 2), which
   are the most specific statement there is.

The queue overlay needs to know the queue, and the queue is
itself a per-run choice (`--partition`, defaulting to the
first entry of `partitions`).  So the queue is resolved
first, *from the profile-overlaid file*, then its override
is applied, and only then do the remaining per-run choices
take their defaults from the site the overlays produced.  An
override for a queue this run does not use is simply not
applied; a file may carry overrides for every queue on the
cluster.

**The loader owns every overlay.**  Reading the settings file
and overlaying it are one operation, not two, and the reader
takes the queue as an argument in order to perform both.  This
is a deliberate constraint rather than a convenience.  Were the
overlay a separate step, every piece of code that reads the
file would have to remember to take it, and a reader that
forgot would get settings that look complete and are quietly
wrong -- the cluster-wide walltime where the queue's cap
belongs, which a scheduler answers with a rejected or truncated
job rather than an error naming the cause.  There is more than
one such reader (the per-unit dispatch, and the driver's own
batch submission), and there will be more as the resource-cost
dataspace of section 8 grows its own.  Making un-overlaid
settings *unobtainable* is what keeps them honest: the mistake
is not merely avoided, it cannot be written.

**Every overlay merges per key, at every layer.**  Most
settings are a single value, and overlaying one simply
replaces it.  But a setting may itself be a *block* of
settings -- `orchestrator` and `md` are the two, holding
respectively the driver's cores, memory and walltime, and the
MD job's ranks, memory, walltime and bring-up -- and there an
overlay names only the keys it means to change.  The others
keep the value the layer beneath them gave.  A curator who
writes, of the debug queue, "the driver needs only two
gigabytes there" must not thereby lose the driver's core
count and time limit: they never mentioned those, and would
receive not an error but two plausible-looking fallbacks in
their place.

This is the same rule already stated for the per-run
`--orchestrator-*` flags below, and it is stated once here
because it governs all three overlays -- profile, queue, and
flags alike.  Whole-block replacement silently discards
facts the curator never meant to touch, and it does so at
whichever layer is allowed to do it; there is no layer at
which that is the desirable reading.

The merge goes exactly one level down.  A block of settings
holds plain values, not further blocks, so a deeper merge
would have nothing to descend into and would only obscure
what a given overlay can reach.

Two guards, in keeping with the strict-contract discipline
the rest of the settings file follows.  A key inside an
override that names no known setting is a configuration
error, not a silent no-op -- it is almost always a typo, and
a silently ignored typo in a resource request is exactly the
failure this file exists to prevent.  And an override may
not set `partitions` or `profiles`: those choose *which*
overlay applies, so letting an overlay rewrite them invites
a rule that refers to itself.

The typo guard descends exactly as far as the merge does --
one level, into a block.  The two must agree, and the reason
is that a block is where an unnoticed typo does its quietest
damage.  A misspelling at the top level leaves a stray
setting that nothing reads, which is bad enough; a
misspelling *inside* a block leaves the real key standing at
its old value beside the stray one, so the run proceeds with
the number the curator meant to change and no sign that
anything was ignored.  A queue override reading `rank` for
`ranks` would let a job run at the site's width while its
author believed they had widened it.  Checking only the
outer keys would leave the merge able to reach a place the
guard cannot see.

**Discovering site facts -- the `cluster_probe.py` tool.**
The settings file itself stays *pure data* -- like every other
`*rc.py`, it is just `parameters_and_defaults()`, with the two
required fields shipped as `None` and a `REQUIRED` comment.
The discovery logic is a *separate* program, `cluster_probe.py`,
because reading the machine is real work (subprocess queries,
parsing) that does not belong in a data file.  Much of the
settings file can be read straight off the machine, which makes
first-cluster bring-up far less daunting: `cluster_probe.py`
queries the scheduler and writes a *starter* copy of the
settings file with everything it can learn already filled in
and a brief plain-language note on every setting.  The tool is
*self-contained*: it carries its own copy of the schema and
only ever *writes* a `clusterrc.py`, never reads one, so it
needs no settings file to exist and does no directory lookup at
all -- a clean split where `cluster_config` reads the file and
`cluster_probe` creates it.  The cost is that the key list
lives in two places; a test keeps the tool's copy identical to
`clusterrc.parameters_and_defaults()` so they cannot drift.

Two honesty rules govern what it writes:

- *Only the scheduler is trusted, never the login node.*
  `sinfo` reports the *compute* nodes' queues, cores, memory,
  and accelerators (generic resources), and `sacctmgr` lists
  the accounts the user may charge.  The tool does **not** read
  the login node's own CPU layout (`lscpu` / `numactl`): that
  would describe the wrong machine, so no login-node fact --
  no socket/NUMA topology -- ever reaches the file.  (The
  `binding` / `omp_*` knobs those facts would inform are the
  deferred parallel seam anyway.)
- *A heterogeneous cluster is not guessed at.*  When the nodes
  disagree on a per-node number -- cores, memory, or GPUs --
  the tool does not silently pick one.  It leaves that setting
  blank, flags it `FILL IN`, and lists the distinct values it
  saw ("nodes vary -- core counts seen: 36, 48, 64, ...") so
  the user chooses deliberately.  Only when every node agrees
  is the value filled in.

What a query *cannot* supply is convention and policy:
`worker_init` -- the module loads and environment setup that
let a worker find imago -- is pure site convention, while the
*correct* `account` to charge and *which* of the listed queues
to prefer are policy.  Those stay blank.  The dividing line is
fact versus policy: the scheduler-known facts are filled (or,
when nodes disagree, offered as options), and the human
choices are left marked.  The tool is best-effort and
scheduler-specific (SLURM today); its output is a draft the
user reviews and edits, never an authority.

*Install relationship.*  The settings file ships as a
*template*: the install places `clusterrc.py` in `$IMAGO_RC`
(non-clobbering, so later edits survive reinstalls) with the
required core left as `None`.  It is deliberately *not* a
working configuration -- there are no universal defaults for a
site's queues, account, or worker bring-up -- so it fails loud
until populated.  Populating it (run `cluster_probe.py`, then
complete `worker_init` and `account`) is therefore a required
setup step for any user running on a cluster, exactly
analogous to `unpackImagoDB.py` for the databases.  A
local-only user never touches it: `--dispatch local`
(decision 2) short-circuits before any settings file is read.
Because `cluster_probe.py` only *writes* a `clusterrc.py` and
never reads one, it has no bootstrap dependency at all: it runs
before any settings file exists and needs neither `$IMAGO_RC`
nor a working-directory copy.

*Resolution precedence (the dispatch read).*  Only
`cluster_config` -- the dispatch read -- locates an existing
`clusterrc.py`, and the search order is deliberate: the working
directory first, then `$IMAGO_RC`.  So the convenient default
is the global copy in `$IMAGO_RC` -- populated once, picked up
by every run -- while a `clusterrc.py` dropped beside a
particular campaign overrides it for that run only, letting a
sweep pin different queues or walltime without disturbing the
global settings.

**Decision 2 -- per-run choices are command-line options,
optionally saved.**  The client exposes options --
`--dispatch local|slurm-pooled|slurm-per-job`, `--partition`,
`--nodes`, `--walltime` -- each defaulting from the site file
(the dispatch shape from `default_topology`, covered just
below), so a fully configured site needs no per-run options at
all.  These four size the *worker* job class.  A client that
submits its driver as a batch job exposes three more --
`--orchestrator-cores`, `--orchestrator-memory`,
`--orchestrator-walltime` -- which size the *orchestrator*
class and default from that block of the site file (the
override rule is set out with the block, below).

The everyday path is a single command (captured in the
`command` log the scripts already keep); for a reproducible
record, the client may also write the resolved *dispatch
choices* -- the shape, queue, node count, time limit, and
the profile that fed them -- as a human-readable file in the
run directory, beside the manifest.  The orchestrator's own
shape is not among them: the driver's `sbatch` script is
itself written to the data root, and it records that shape
exactly, in the form the scheduler received it.

The command-line default is `slurm-pooled`, because the whole
point of this work is that the producer and the database seed
*should* reach the scheduler rather than run on a login node
(ARCHITECTURE 9.7), and the seed and the convergence sweeps
are the many-small-similar-units workload one warm allocation
serves best: its packed workers stream the units with no
per-unit queue wait, and one allocation is simpler to reason
about and to release than many.  `slurm-per-job` stays one
flag -- or one site default -- away for large or heterogeneous
units.  The default is not hardcoded on the flag: `--dispatch`
takes its value from the site file's `default_topology` when
unset, exactly as `--partition`, `--nodes`, and `--walltime`
take theirs, so a site chooses its own default rather than
inheriting one the client baked in.  A run launched where no
site settings file is present is therefore a configuration
error, surfaced up front, rather than a quiet fall-back to a
serial local run -- the cluster behaviour is the default, and
a local run is the deliberate opt-out.  That opt-out is
`--dispatch local`, which needs no site facts and builds no
`Config` at all; the test suite, a
laptop session, and the materialize pre-flight all request it
explicitly, so they neither read a settings file nor touch the
scheduler.  The library entry point mirrors this: its
programmatic default is `local`, so in-process callers (tests
above all) opt *in* to a cluster, never out of one by
accident.

**Decision 3 -- one uniform per-unit size for now;
right-sizing deferred.**  Both cluster shapes (below) give
every calculation the *same* resource slice in this round.
Giving each calculation a slice matched to its own size
(right-sizing) needs both a parallel imago and a predictor of
per-calculation cost, neither of which exists yet, so it is
deferred.  The hook is already named: the per-unit size is
exactly what the resource-and-cost dataspace (section 8,
VISION Goal 6) predicts, and the provisioning consumer that
fills it in is TODO C81 -- a later layer that drops onto this
one without disturbing it.

**The two cluster shapes are two `Config` shapes.**  Both are
expressed entirely in the `Config` the generator builds; the
dispatch core (6.2.3) is unchanged.

- *Pooled* -- one allocation (optionally allowed to grow to
  `max_blocks`) whose workers stream many units.  The
  generator builds a high-throughput executor over a SLURM
  provider sized by the per-run nodes/walltime and the site's
  per-node packing.  Best for many small, similar units --
  the convergence sweeps and the database seed.
- *Per-job* -- one scheduler submission per unit.  The
  generator builds an executor in which each unit maps to its
  own one-worker block, so each calculation queues and runs
  independently.  Best for large or heterogeneous units.

**A block asks for its slice, not for the node.**  Under
either shape, a block's request names exactly what its own
workers need -- their cores and their memory -- and claims the
node no more broadly than that.  This follows from Decision 3
rather than adding to it: if every calculation is given one
uniform slice, then a block holding `w` workers is asking for
`w` slices, and the node's remaining cores are not its to
hold.  They belong to whoever asks next, be that another block
of the same run or another user entirely.

The reasoning bites hardest on the per-job shape, whose whole
promise -- each calculation queues and runs independently --
holds only if the calculations can be *scheduled*
independently.  A one-core calculation that claims a whole
node has not queued independently: it has queued for a node,
and each sibling behind it waits for a node of its own however
few cores it would use.  On a cluster that permits sharing,
one gets in and the rest stay pending while the cores they
asked for sit idle beside the one that ran.

The cores must be named explicitly, and this is the trap worth
recording.  A block that merely declines to claim the node,
without stating a core count, receives the scheduler's default
of a single core -- correct for a one-worker block by accident
and wrong for a packed one, whose workers would then contend
for one core between them.  So the cores are derived exactly
as the memory is, as `cores_per_worker x
workers_on_the_node`, and the two directives are written
together or not at all.

A site whose queue policy genuinely requires whole nodes is
served by `extra_scheduler_options`, which exists for exactly
this kind of local rule and costs the schema no new setting.

**Reclaiming a retired chain's workers (a forward note).**
This extension is designed here but *not built*; it waits on a
parallel imago, and (a)'s job now is only to keep the door to it
open (the three disciplines at the end).  The climb (3.12.5)
retires a chain the moment it converges or hits its ceiling, and
retirement is final -- a retired chain never climbs again.  Under
the pooled shape the run holds one allocation for its whole life,
so as chains retire the block goes on holding every core it asked
for while fewer and fewer of them have work to do.  Handing those
freed cores to the chains still climbing -- so one late,
expensive chain (the seed run's `si_cmce`, 28 rungs against the
others' eight or nine) can finish on several cores instead of
one -- is reclamation.  It is a *distinct* idea from the
right-sizing Decision 3 defers, and a cheaper one: right-sizing
predicts how much a given calculation will need, whereas
reclamation predicts nothing and merely hands out what is
demonstrably idle.

What makes it tractable is the same finality that 3.12.5 relies
on.  The hard half of dynamic resource-sharing is that resources
come *and go*: a general scheme must preempt, rebalance, and
guard against two jobs each holding half of what the other needs.
None of that arises here, because a retired chain never returns,
so the count of idle cores only ever grows over a climb's life.
An allocation of freed cores made now can never need to be taken
back, because nothing will arrive to reclaim it.  No preemption,
no rebalancing, no fairness policy, no deadlock -- the climb's
own shape deletes the whole difficult half of the problem.

The one part that repays a careful reading is the difference
between a *worker* and a *core*, because reclamation turns on it.
A core is one physical processor: real, finite, the thing a
calculation actually consumes.  A Parsl *worker* is a process
that runs one task at a time and then asks for another; it is a
consumer of work, not a slice of hardware.  Parsl's bookkeeping
counts *busy workers* -- worker 7 has a task, so give it no
other; worker 8 is idle, so it may take the next one -- and it
never counts cores at all.  The site's `cores_per_worker` is
arithmetic that *sizes the request* (a block of `w` workers asks
the scheduler for `w x cores_per_worker` cores, exactly as it
asks for `w x memory_per_worker` of memory); it is not a limit
Parsl imposes on a running task, and nothing stops a task from
using more cores than one.  Today every task runs imago on a
single core, so Parsl's count of idle workers *happens* to equal
the count of idle cores.  That equality is a coincidence of the
one-core-per-task regime, not a fact Parsl maintains.

Reclamation ends the coincidence deliberately.  When two chains
have retired, the producer sends a surviving chain's next rung as
one ordinary task whose wingbeat runs imago across, say, three
cores.  Parsl still sees one busy worker and reports the other
two idle -- and that report is *true*: those two worker processes
have no task.  What is no longer true is that idle workers imply
idle cores, because the three cores those workers would have used
are the ones the wide rung is running on.  Nothing has been
deceived; Parsl's number still means exactly what it always meant
(idle worker processes), it has simply stopped doubling as a core
count, which was never what it measured.  This is safe because
Parsl acts on its idle-worker count *only when something submits
a task*, and during a climb the sole submitter is the producer --
the very party that did the core arithmetic and knows those cores
are spoken for.  It will not submit against them.

That safety rests on one condition, and because breaking it fails
silently the condition must be stated: **during a climb the
producer must be the only submitter into its pool.**  If anything
else were to submit, Parsl would place that task on an
"idle" worker whose cores are in use, two imago processes would
contend for the same core, and the symptom would be a slowdown
with no error and no log line naming its cause.  Nothing today
submits into the climb's pool (the pre-flight is a separate
phase), so the condition holds; it is written down because a
future concurrent submitter would break it invisibly.

There is no way to have Parsl keep the core count honestly on our
behalf.  Its one mechanism for tasks of differing size,
`MPIExecutor`, partitions an allocation by *whole nodes* -- it is
built for a task that spans several machines -- whereas our pool
is many one-core workers packed onto a *single* node, a
granularity it cannot express.  So the core count has nowhere to
live but the producer, which is why reclamation is a producer
concern and not a Parsl configuration.

Three disciplines, cost-free today, keep (a) able to grow this
later; skipping them would force a retrofit:

- *A unit may carry a resource request the core round-trips but
  never interprets*, exactly as `kind` (6.2.9) is carried and not
  read.  The width a rung wants rides on the unit; kaleidoscope
  honours it and stays ignorant of what it means (Principle 12).
- *The producer tracks the set of outstanding chains, not a fixed
  worker-per-chain correspondence.*  What to send next, and how
  wide, is computed from what has retired at the moment of
  sending -- so the loop must not bake in "one chain, one
  worker."
- *The width is recorded but is never part of the cache key.*  A
  rung run on one core and the same rung run on three are the
  same physics and must remain one cache entry (6.2.5), or every
  change of width would silently re-run a ladder.  The width is a
  property of a *cost observation* (section 8), so it belongs in
  `status.toml`, never in `cache_key.toml`.

**Decision 4 -- the generator lives in the dispatcher
package.**  The helper that turns (site facts + per-run
choices) into a `Config` belongs in `kaleidoscope`, which
already owns dispatch and is imported by every flight client,
so the producer and future flights share one copy.  It reads
the site settings file and the per-run choices and returns
either a Parsl `Config` (for a cluster shape) or nothing (for
`local`).

**Changing the producer over.**  With the generator in place, the
producer stops forcing a local executor.  For a cluster shape
(now the default) it attaches the generated `Config` to the
flight (`flight.parsl_config`) and lets `dispatch` select the
Parsl path (6.2.3); for the `local` opt-out it attaches
nothing and dispatch runs in process.  This removes
the only reason the seed and database builds run on the login
node, and is the code tracked as TODO C100.  Because the
generator lives in kaleidoscope and `dispatch` makes the
local-versus-cluster choice itself, every client uses this
same change -- no client writes its own executor builder.  The
run-reuse cache-bypass the producer's executor helper used to
carry moves with it: it becomes a `dispatch` argument, since
it governs the cache the driver owns (6.2.5), not where a
unit runs.  The run-reuse cache (6.2.5) is unaffected:
workers execute each unit in its
own run directory on the shared filesystem exactly as the
local executor does, so a cluster run and a local run share
one cache.

**Driver location -- login node or its own batch job.**  The
decisions above settle where each *unit* runs -- the `Config`
and the dispatch shape.  They leave open where the *driver*
runs: the orchestrator process that reads the manifest,
prepares each unit (6.2.5), decides cache hits from local
files, and submits and awaits the rest.  That driver now does
real per-unit work before any SCF -- a makeinput build and,
when a solid's species/type assignment needs it, a fast
`imago -loen` run, once per unit including cache hits.  At seed
scale (a handful of solids) this is negligible and the driver
may run interactively.  At scale it is serial work that would
occupy a login node's terminal for the whole flight, so the
driver may itself be wrapped in a scheduler job.

**A separate orchestrator resource block.**  The driver's own
footprint is sized independently of the per-unit slice
(`memory_per_worker`, decision 1): the two describe different
things -- one calculation versus the orchestrator process --
and conflating them would missize both.  The orchestrator block
follows the dispatch shape.  Under `slurm-per-job` or `pooled`
the driver only prepares units and fans the calculations out to
worker jobs, so it asks for little -- modest memory, a core or
two, and a walltime long enough to outlast the flight it
supervises.  Under `local` the driver runs the SCFs itself, in
process, so its block must be compute-sized.  The block is a
new site/per-run setting alongside the worker sizing, not a
reuse of it.

**The orchestrator shape is overridable per run, key by key.**
The site block is a *default* shape, not a fixed one.  A run
overrides any of its three keys from the command line
(`--orchestrator-cores`, `--orchestrator-memory`,
`--orchestrator-walltime`, decision 2), and that is precisely
what keeps the settings file bounded: a second orchestrator
whose driver needs more memory -- a future builder, or this
producer under `--dispatch local`, where the driver runs the
SCFs itself -- says so for its own run instead of earning a
second block in the file.  Without the override, the file would
have to grow one block per orchestrator, which is the shape
ARCHITECTURE 9.4 rules out.

Three properties of the override, each a deliberate choice:

- **Per key, not whole block.**  Overriding the memory must
  leave the site's cores and walltime standing.  A
  whole-block replacement would silently discard the site
  facts the curator never meant to touch.  This is the
  general overlay rule of decision 1, applied at the last
  layer: the flags merge into the block the profile and
  queue overlays have already built, exactly as those two
  merged into the built-in defaults.
- **Walltime alone keeps a further fallback.**  An unset
  `cores` or `memory` simply goes unrequested and the
  scheduler applies its own default, which is harmless.  An
  unset walltime is not harmless -- a driver job with no time
  limit is a job that can hang a queue -- so when neither the
  flag nor the block names one, the driver's job takes the
  run's resolved `--walltime`.  It always carries a limit.
- **The worker flags do not reach the driver.**  `--walltime`
  and `--nodes` size the *worker* job class (decision 2).  A
  curator shortening `--walltime` to clear a short queue is
  speaking about the calculations, not about the process that
  submits them, and the orchestrator's own walltime continues
  to govern the driver's job unless
  `--orchestrator-walltime` says otherwise.

**A third job class -- the md block.**  `condense.py` writes a
LAMMPS submission file, and that job is neither a worker nor an
orchestrator.  A worker is one serial calculation; an
orchestrator is one driver process; an md job is many MPI ranks
of an external program filling a single node.  Sizing it as
either would missize it -- the same argument that separated the
orchestrator from the worker above, applied once more
(ARCHITECTURE 9.4).  The block holds `ranks`, `walltime`,
`memory`, and its own bring-up lines.

**Cluster facts come from the site file; everything else stays
with the script.**  `condense.py` already reads `condenserc.py`
for the chemistry and structure settings that are its own
business.  What it does not own is the cluster: the queue, the
account, and a node's core count are the same facts a flight
uses, and writing them down a second time in `condenserc.py`
would leave one truth in two files with nothing to mark which
had aged.  So the script reads cluster facts from `clusterrc.py`
and keeps the rest where they are.  Reading two settings files
is the price of not duplicating a fact, and it is the cheaper of
the two prices on offer.

**The md bring-up is its own, not `worker_init`.**  `worker_init`
starts imago; an external MD program does not need imago, and
does need something else entirely.  A separate `init` in the md
block is what lets a site record where it installed LAMMPS
without that location appearing anywhere in `src/` -- which is
the whole point of routing this through configuration instead of
a hard-coded template.

**Ranks derive from the node, and a missing node fact yields one
rank.**  A condensation run fills a node, so `ranks` defaults to
`cores_per_node` rather than to a number written into the
source.  A hard-coded count is exactly what left the previous
template asking for 125 tasks while also naming a partition
whose nodes have 48, so that the alternative it appeared to
offer could never have run.  `cores_per_node` is itself
optional, and where a site has not recorded it the generator
asks for a single rank and says so in a comment in the file it
writes.  A one-rank MD job is visibly wrong to whoever opens it,
which is the point: guessing a plausible core count instead
would produce a job that runs, and runs wrong, while never
announcing that the site was never configured.

**Sizing falls back; the bring-up does not.**  Where a site has
left the md block's *sizing* keys unset the generator supplies
them -- ranks from the node, walltime and memory from their
defaults -- the same latitude the orchestrator block has in
being allowed to stand empty.  The bring-up is different in
kind.  A rank count guessed wrong yields a job that runs
badly; an absent `init` yields a job that cannot start at all,
because nothing has put the MD program on the path.  So `init`
is marked in the settings file the way `worker_init` is:
shipped blank, flagged as required, and left blank by
`cluster_probe`, which cannot supply it -- where LAMMPS was
installed is site convention, exactly the fact-versus-policy
line the probe already draws.  The generator refuses to write
a submission file without it.

The *enforcement point* is chosen as deliberately as the
marking.  `init` is not added to the required core that the
loader checks on every read.  That check guards a dispatch,
and a site that flies calculations but never condenses has no
reason to record where an MD program lives; making it globally
required would refuse a flight over a setting the flight never
reads.  The requirement is real and it belongs to the md
generator, which is the only party that needs it.

**An unconfigured site is refused, not papered over.**
`condense.py` reads the site file through the same loader every
flight uses and inherits its verdict: where the required core
is unfilled, the run stops with an error naming what is
missing.  This is the rule decision 2 already states for a
dispatch, holding here for the same reason.  A file that looks
like a working submission while naming the wrong queue, the
wrong account, and no bring-up is worse than no file, because
it fails at the scheduler -- later, on another machine, with
nothing in the failure pointing back at the settings that were
never filled.  The case this protects is not the machine with
no configuration at all, which nobody condenses on; it is the
half-configured one, where enough is present that the omission
does not announce itself.

That refusal belongs at the *start* of the run, not at the
moment the file is written.  `condense.py` computes bonds,
angles and the whole LAMMPS input before it has any use for a
queue name, and an error surfacing after all of that would
throw the run away and be met a second time on the rerun.  So
the site file is read where the script reads its other
settings, before any work, and the submission file is later
written from settings already in hand.  This is the same "up
front, never deep in a run" discipline the loader already
states for a flight; it is worth restating here only because
the natural place to *use* the site file is nowhere near the
right place to *read* it.

Timing decides *which* file is read, besides deciding when the
refusal lands.  The loader searches the current directory
before `$IMAGO_RC`, so that a run may carry a settings file of
its own; and by the point the submission file is written the
script has moved into `lammps/`.  A read there would resolve
against a directory the run created rather than the one the
user launched from -- silently picking up a stray file, or
silently missing the intended one.  Reading at settings time
fixes the answer while the working directory still means what
the user meant by it.

**One thread per rank, written by the generator.**  The job
fills a node with MPI ranks, so each rank must confine itself
to one core.  A threaded BLAS left to its own devices assumes
it has the machine and starts a thread per core *in every
rank*, which on a forty-core node is sixteen hundred threads
contending for forty cores.  The generator therefore writes
`OMP_NUM_THREADS=1` itself rather than leaving it to the site's
`init`: it follows from the shape of the job -- ranks sized to
fill the node -- and that shape is the generator's own
arithmetic, not a site convention.  It is written after the
bring-up, so a module that sets a thread count of its own
cannot overwrite it.

**Every generated submission file brings up its own
environment.**  A bring-up is a sequence of shell commands, and
on a module-based cluster those are `module` commands, which
exist only in a shell whose profile has run.  A submission file
that omits the login shell appears to work whenever it happens
to be submitted from a shell already set up, and fails from
`cron`, from a workflow driver, or under `sbatch
--export=NONE` -- inheriting what it ought to establish.  Worse,
it fails *there* rather than where it was written, so the report
is of an unattended job dying rather than of a generator that
assumed its caller's environment.

Both generators therefore open with a login shell: the md job
because its `init` is module commands, and the orchestrator job
because `worker_init` may equally be.  The rule belongs to the
act of generating a submission file, not to either job class, so
neither generator is left as the one a site discovers the rule
through.

**Materialize on the login node, then submit.**  The one step
that needs the network is the structure fetch -- the
materialize pre-flight (`--materialize-only`, the `local`
opt-out of decision 2).  It runs on the login node first,
pinning and caching every structure, because compute nodes may
have no internet.  Only then is the driver's batch job
submitted.  Inside that job the prepare step (6.2.5) consumes
the already-fetched skeletons and touches no network, and
dispatch runs the calculations.  So the single
network-dependent step is isolated to the login node, up
front, and nothing downstream depends on a compute node
reaching COD.

**One flag, and one deferral.**  Which shape the driver's job
uses is the same per-run `--dispatch` choice (decision 2):
`local` inside the orchestrator job for seed scale now,
`slurm-per-job` or `pooled` later -- a flag, not a rewrite.
One thing is deferred with it.  At seed scale the driver
prepares every unit serially inside its job, which is exactly
what keeps a cache hit off the scheduler (6.2.5).  When that
serial prepare becomes the bottleneck, prepare-and-hit-test
can itself move onto dispatched worker units -- at the cost
that a hit then occupies a cheap worker slot rather than being
decided driver-local.  That transition is a later refinement,
turned on when the serial cost bites.

#### 6.2.12 Scratch reclamation

A finished run directory holds two very different kinds of
file, and the difference is almost entirely one of size.
The **kept** tier lives in the run directory itself: the
staged inputs, `result.toml`, `status.toml`,
`cache_key.toml`, the SCF potential, the descriptor, the
log.  The **scratch** tier lives behind the `intermediate`
symlink, which `imago.py` creates pointing at a temporary
area (typically a fast local or scratch filesystem), and
holds the engine's working files -- above all the HDF5 that
carries the wavefunctions.

Measured on a seed-scale producer run, the split is stark:
scratch was **99.7%** of the bytes (3.17 GB of 3.2 GB, about
25 MB per calculation, essentially all HDF5), against 222 KB
of kept files per calculation.  Everything else in scratch
was numbered copies of files the run had already written
home.  So reclaiming scratch is nearly all of the available
saving, and reclaiming anything else is nearly none of it.

**Why this is safe, and how we know.**  Two consumers could
in principle be broken by removing scratch, and neither is:

- The **harvest** reads only paths recorded in
  `result.toml`'s `outputs` table, and every one of them
  -- the energy, the iteration count, the SCF potential,
  the expanded structure, the `datSkl.map`, the log --
  resolves inside the run directory.  None points through
  `intermediate`.
- The **run-reuse cache** (6.2.5) decides a hit from
  `status.toml` and `cache_key.toml` alone.  Scratch is
  never consulted, so a pruned run still hits.

Those two facts are what make reclamation a tidying
operation rather than a destructive one: a pruned run
directory answers every question the producer ever asks of
it.  They are properties of the current design, though, not
laws, so a client that starts reading through
`intermediate` must say so (below) rather than discover the
loss later.

**Mechanism and policy, split as the cache is.**  Section
6.2.5 already divides the cache into a kaleidoscope
mechanism and a client-supplied key, because only the
client knows what defines identity for its calculations.
Reclamation divides the same way, and for the same reason:

- *Mechanism (the reclamation tool).*  Walk a root,
  resolve each run directory's `intermediate` target, and
  remove what a policy marks reclaimable -- with the
  dry-run preview, the reporting, and the refusal rules
  below.
- *Policy (client).*  Decide **when** a unit's scratch is
  reclaimable.  Only the client knows whether a finished
  run is finished *with*: the k-point producer is done
  with a rung the moment its `result.toml` lands, while a
  client that post-processes wavefunctions into a density
  of states needs the HDF5 until that step has run.

**Where the mechanism lives, and why not in the
dispatcher.**  The *split* above is the cache's, but the
*placement* is not: the cache mechanism sits inside
kaleidoscope, while this one sits beside it, in a tool of
its own (layer (c) below).  The reason is what reclamation
has to know.  It reads imago's own names -- the
`intermediate` link, the lock file, the wording of the
completion line -- out of `imago.py` rather than
re-spelling them, so that a rename in the engine cannot
silently desync the recognizer.  That is engine knowledge,
and within kaleidoscope there is exactly one place engine
knowledge is allowed: the **wingbeat**, the pluggable piece
that knows how to run one unit.  The dispatch core beneath
it -- the driver and the data model -- names no imago file
at all, which is what would let a different engine be flown
by the same dispatcher.  This is Principle 9 exactly:
domain-specific machinery lives at the adapter layer, and
the flight layer is ordinary scientific Python.  Principle
12 says the matching thing from the other side, naming the
wingbeat as where per-unit domain iteration belongs.
Reclamation is not
a way of running a unit, so it is not a wingbeat; and
putting it in the core would place engine knowledge in the
one layer that must not carry any.  It therefore lives
outside kaleidoscope altogether, and each of the three
layers below reaches it from the *client* side rather than
from within a flight.

A policy is handed `(run_dir, target)`: the run directory
and its already-resolved scratch.  The second argument is
part of the contract because one of the built-in policies
must look *inside* the scratch to decide (the job tree's,
below), and a client is no worse off for being given the
path it is judging.

Each kind of root supplies the default that fits it, and a
client overrides by passing its own.  For a workspace the
default is the conservative one -- reclaimable when the
status is `done` and `result.toml` exists.

**Two kinds of root, one contract per call.**  A
kaleidoscope workspace is not the only place imago scratch
accumulates, and it is not even the common one.  Every
ordinary `imago.py` run -- a student's job directory, a
hand-driven convergence test -- plants the same
`intermediate` link and leaves the same tens of megabytes
behind it.  Those runs sit in a **job tree**: run
directories with no `wingbeats/` and no flight above them.
Reclamation recognizes both roots and decides which it has
by looking rather than by being told:

- a root holding `wingbeats/` is a **workspace**;
- a root with no `wingbeats/` but `intermediate` links
  somewhere below it is a **job tree**;
- a root with neither is not a reclamation target, and is
  refused.

One call handles exactly one kind.  Mixing them in a single
report would gather two different safety contracts under
one set of totals, and the contracts really do differ --
which is the next point.

**The job tree has no `status.toml`, but it is not without
evidence.**  Workspace reclamation rests on a unit
declaring itself `done`.  A hand run writes no
`status.toml` and no `result.toml`, so that authority is
absent -- but the run is not silent, because a hand run is
not a separate code path.  The CLI is a thin wrapper over
the same callable core (6.1.3), so an `imago.py` run in a
job directory leaves the same two traces every kaleidoscope
unit does:

- **`imagoLock`, inside the scratch itself.**  It is
  created before any work begins and removed in the
  cleanup that always runs, so its presence means the run
  either owns the directory now or died without releasing
  it.  Either way the scratch is not ours to take.
- **`Program Sequence Complete.` in `runtime`.**  The
  driver appends it as it closes the log.

Both traces are `imago.py`'s to define, not the cleanup
tool's to guess.  The lock name, the log name, and the
completion marker are read from `imago.py` directly rather
than re-spelled as literals here, so that a change to how
the engine names or marks a run cannot silently desync the
recognizer.  The failure would be in the safe direction --
"absence of evidence is refusal" means an unrecognized
marker refuses rather than deletes -- but it would be
silent, and a silent refusal of everything is harder to
diagnose than a mismatch that fails loudly.

Requiring *both* is what makes the test sound.  The lock is
released a moment before the marker is written, so each
covers the other's blind spot, and together they close the
window a bare staleness test would leave open: a run
starting *now* takes the lock before it writes anything, so
a reclamation racing it is refused rather than mis-timed.
No arbitrary "old enough" threshold is needed anywhere.

Two details decide whether this works in practice.  The
`runtime` log is opened in **append** mode, so a directory
run four times holds four markers, and only the *last*
non-blank line describes the *current* state -- a run
interrupted after three good ones ends in something else
entirely.  The test therefore reads the tail, never
`grep`.  And the marker is written from a `finally`, so it
records that the driver reached cleanup, not that the
calculation succeeded: a run that failed but exited tidily
is reclaimable here, where the workspace contract would
have preserved it for the curator by finding no
`result.toml`.  That is the one place the two contracts
genuinely disagree, and a job tree has no success signal
with which to close the gap.  `--older-than` is the lever
for anyone who wants recent failures kept.

That age filter must be measured correctly, which is
subtler than it looks: the mtime of the scratch *directory*
moves only when entries are added to or removed from it, so
a job that has spent a week writing into an
already-created HDF5 still presents a week-old directory.
Age is therefore the newest mtime anywhere in the tree,
never the top directory's.  The size walk already visits
every file, so one pass yields both.

**Five refusals that hold for every root.**  Reclamation
deletes, so it is defined by what it will not do.  These
five apply to a workspace and a job tree alike; the job
tree then adds two more of its own:

1. **Never delete the run directory, only scratch.**  The
   kept tier is the record of the calculation and is two
   orders of magnitude smaller than the saving; there is
   no case for touching it.  The `intermediate` symlink
   itself is left in place, dangling, so the run directory
   still shows where its scratch was.
2. **Never delete a unit that is not finished.**  A
   `running` or `queued` status means the engine may still
   be writing, and a missing `result.toml` means the run
   produced nothing to keep.  Both are skipped and
   reported rather than pruned, since the second is
   usually the state a curator most wants to investigate.
3. **Never follow a link out of the scratch area.**  The
   target is resolved and checked to be under the scratch
   root before anything is removed.  An `intermediate`
   pointing somewhere unexpected -- the `FIXME` rename
   `imago.py` performs when a link is stale is one way it
   happens -- is reported and skipped.  A cleanup tool
   that can be redirected by a symlink is a hazard, not a
   convenience.
4. **Never descend through a symlink while walking.**  The
   third refusal guards where scratch may *be*; this one
   guards what is even *considered*.  `intermediate` is
   itself a symlink into the scratch area, so a walk that
   followed links would leave the root, find whatever lives
   over there, and could plan a removal outside the tree
   it was pointed at.  The walk therefore skips every
   symlinked subdirectory, which keeps the set of
   candidate run directories inside the root it was given
   by construction rather than by later checking.
5. **Never remove a scratch tree holding another run's
   scratch.**  Scratch mirrors the run directory's path,
   so a run nested inside another -- a `debug/`
   subdirectory of a job that was itself run in place --
   has its scratch nested inside the outer run's scratch
   too.  Removing the outer tree would take the inner one
   with it: at best double-counting the saving, at worst
   deleting the working files of a run the refusals above
   had just declined to touch, which turns refusal 2 into
   a formality.  The outer tree is skipped while any other
   run's scratch lies within it, and named as such.  Once
   the inner ones are reclaimed a second pass takes the
   outer, so nothing is lost -- only deferred.

   The containment test looks at *every* run directory the
   walk found, not merely the ones this call selected: a
   filter that excluded the inner run would otherwise let
   the outer removal delete it as collateral, which is
   precisely the case the refusal exists to stop.

**Two further refusals, for the job-tree contract.**

6. **Never reclaim a run that has not declared it
   finished.**  A hand run is reclaimable only when its
   scratch holds no `imagoLock` *and* the last non-blank
   line of its `runtime` log is the completion marker.
   Absence of evidence is refusal, not permission: a run
   directory with no `runtime` at all, or one whose log
   ends mid-stream, is reported and left alone.
7. **Never descend into a workspace from a job tree.**  A
   job tree may hold a workspace far below it, and walking
   in would apply the presumption-based contract to units
   that have a provable one.  Such directories are not
   descended, and every one is named in the report, so the
   bytes deliberately left behind stay visible instead of
   vanishing from the accounting.

**Dry run is the default.**  The tool previews what it
would remove, with sizes, and removes nothing until asked.
An operation whose entire purpose is deletion should make
the destructive path the one the user typed deliberately.

**Three layers, one code path.**  The logic lives in one
place and is reached three ways:

- (c) A **standalone tool**, the home of the logic:
  selective over a workspace by unit and by calc kind,
  over a job tree by path, and over either by age, with
  the preview and the refusals above.  This is what a user
  runs to reclaim a finished campaign, or to sweep up
  after a season of hand runs.
- (a) The producer's **`--clean-after`**, which calls that
  same logic once its harvest completes.  It supplies only
  the workspace and leans on the default policy to gate
  each unit, rather than naming the harvested units: the
  policy is the same "spent once `done` with a
  `result.toml`" rule the producer would apply anyway, so
  the two cannot diverge, and a unit the flight left
  unfinished is preserved rather than swept up as a side
  effect of the harvest.
- (b) **Prune-as-you-go**, which applies the client policy
  as the flight advances rather than after it ends,
  discarding a unit's superseded scratch while later units
  are still running.  It matters for a campaign large
  enough to exhaust scratch mid-flight.  There is no fixed
  headroom to name here: `$IMAGO_TEMP` has no per-user
  quota, so the ceiling is whatever a *shared* filesystem
  happens to have free -- unguaranteed, not the user's to
  count on, and reduced by everyone else's jobs at the
  same time.  That is a stronger reason to prune in flight
  than a generous private allowance would be, not a weaker
  one: a campaign cannot know in advance how much room it
  will actually get.  As in (a), the producer names no
  policy of its own and leans on the default -- a unit is
  spent once it is `done` with a `result.toml` -- so the
  in-flight prune, the post-harvest sweep, and the
  standalone tool all judge a workspace by one rule.  A
  client whose units are not spent that early passes its
  own, which is the whole reason the policy is an argument.
  (b) is also the layer that deletes while runs are still
  in progress, so it is the one whose policy and refusals
  have to be right; the two paragraphs after this list say
  where it hooks and what the mechanism had to grow to
  support it.

**How prune-as-you-go hooks.**  It adds nothing to
kaleidoscope, for the reason given above, and it does not
need to: a flight already tells its client when a unit
reaches a terminal state.  The `on_outcome` callback fires
once per unit, in landing order, carrying that unit's run
directory -- exactly the moment, and exactly the fact, a
prune needs.  So (b) is a *client* wiring: the client hands
the flight one callback that reports the landing and prunes
it.  The alternative considered was a reclamation policy
recorded on the flight itself, which the dispatcher would
act on; it was rejected because it buys uniformity across
clients at the price of teaching the dispatch core an
engine's file names.  A client wanting both progress
reporting and pruning composes them in its own callback,
which is a few lines it can read, rather than inheriting a
deletion it never asked for.

**A prune that fails is contained, but never hidden.**  This
is Principle 10 applied to housekeeping -- one failure never
fails the flight, and failures are recorded and surfaced --
so what follows is that principle worked out, not a new
rule invented here.  The
callback runs inside the dispatcher's collect step, which
does not guard it, so an exception escaping it would
propagate out through the climb and abandon the campaign --
trading hours of cluster time for a piece of housekeeping.
Nothing may escape, therefore.  But *contained* must not
become *ignored*, and the distinction that makes both
possible is between a refusal and a failure.  A refusal --
unfinished, nested, too recent -- is the mechanism working
exactly as the rules above say it should, and is reported
at the same quiet level the standalone tool uses.  A
failure -- a removal attempted and declined by the
filesystem, or the mechanism itself raising -- means an
assumption behind this whole section has stopped holding:
a permission changed, a mount went read-only, something is
holding files open.  The next campaign will meet it too.
So a failure is printed when it happens *and* carried to
the end of the run and printed again, because a single line
an hour deep in a log is lost, and this is the class of
thing that must not be.  It is deliberately not made fatal:
the databases and the run log are complete and correct, and
a housekeeping fault is a thing to go and look at, not a
reason to call a good campaign failed.

**What the mechanism had to grow.**  The standalone tool
judges a whole tree at once; (b) judges one directory at a
time.  That is a separation, not a second rule: the
per-directory decision -- resolve the link, refuse what
must be refused, apply the policy, measure -- becomes a
function that the whole-tree planner calls in a loop and
the in-flight prune calls once.  A campaign pruned in
flight and one swept afterwards are then governed by the
same code, which is the same argument that made layer (a)
call the tool's planner instead of reimplementing it.

The one refusal that does not survive being narrowed to a
single directory is the nested-scratch rule, which by its
nature compares one tree against others.  The
per-directory function therefore receives the set to
compare against as an argument: the whole-tree planner
passes every run its walk found, and the in-flight caller
passes the flight's other units.  A unit that has not
started yet contributes nothing to that set, which is
right -- it has no scratch to lose, and it will create its
own when it runs, inside a parent that by then is gone.

### 6.3 makeinput callable build API

This subsection designs the makeinput counterpart of the
imago callable API of 6.1.  It is the makeinput-side twin
of D11/C63: it turns `makeinput.py` from a command-line-
and-cwd-bound script into a script that *also* exposes a
callable "build a run directory" function, with the CLI
reduced to a thin wrapper over it.  It exists to resolve
the one piece 6.1.3 deferred: `run_structure`'s
*structure-and-options* mode promises to "drive makeinput
to build `run_dir`, then call `run_prepared`," but there
is no in-process makeinput entry point to drive.  6.3
supplies it.  The work was folded into C68 as item (a) of
the kaleidoscope prong; this design rung was missing, so
it is captured here before the code lands.

#### 6.3.1 Why a callable build API

The default kaleidoscope wingbeat (`ImagoWingbeat`, 6.2.2)
calls `imago.run_structure(structure, options, run_dir)`
on any unit whose run directory is not already prepared.
`run_structure` in turn must build that directory from a
structure plus a set of makeinput options.  Today the only
way to run makeinput is to invoke its `main()`, which
parses `sys.argv`, operates on the current working
directory, and -- on a missing `$IMAGO_RC` -- calls
`sys.exit`.  None of those is acceptable inside a long-
lived kaleidoscope Parsl worker driving thousands of
builds: a worker has no per-build `argv`, must place
inputs in an arbitrary `run_dir` rather than its own cwd,
and must never be terminated by a `sys.exit` raised deep
in a build (the same hazard 6.1.2 designs against on the
run side).  6.3 therefore mirrors 6.1's split: a callable
core that takes its inputs as arguments and reports
contract faults by raising, wrapped by a thin CLI that is
the only layer touching `argv` or exiting the process.

The boundary on error handling matches 6.1.2 exactly.
*Build-level* faults that are normal outcomes of real
input (a malformed `imago.skl`, an element with no basis
in the database) keep their existing diagnostic *meaning*.
*Contract* faults -- the environment is not configured
(`$IMAGO_RC`/`$IMAGO_DATA` unset), the named structure
file does not exist, the target `run_dir` cannot be
created, or a build is unsupported (an unimplemented
grouping op, a `-pot` override naming an absent database
entry) -- raise a `MakeinputError`.  `MakeinputError` is
the makeinput analog of `ImagoError`: a programmer- or
environment-level fault that no per-unit retry can fix, so
it propagates out of the worker's wingbeat where the
flight records the unit `failed` and continues
(Principle 10).

The one behavior that must change regardless of a fault's
category is **process exit**.  The historical script
signals several faults with `sys.exit`, but `sys.exit`
raises `SystemExit`, which derives from `BaseException`,
*not* `Exception` -- so it slips past the dispatch core's
per-future `except Exception` (6.2.3) and would abort the
flight (the in-process executor) or kill the worker (a
Parsl executor) rather than failing one unit.  Therefore
**no `sys.exit` may remain on the build path**: each
becomes a raised exception -- a `MakeinputError` when no
retry can help, a natural `Exception` otherwise (which the
dispatcher likewise catches) -- and the thin CLI wrapper
is the only layer that exits the process, printing the
message and exiting non-zero.  6.3.5 records the specific
conversions and the audit that the rule is complete.

#### 6.3.2 The build entry point

The API offers a single entry point, because makeinput has
only one granularity of input (a structure plus options);
there is no prepared-directory analog to short-circuit.

- **`build_run_dir(structure, options, run_dir, *,
  settings=None) -> str`** -- given a structure and a set
  of makeinput options, stage the structure into `run_dir`
  and run the full makeinput workflow there, producing the
  staged Imago inputs (`imago.dat`, `structure.dat`,
  `scfV.dat`, the kp files, the `inputs/` tree) that
  `imago.run_prepared` then consumes.  Returns the
  `run_dir` it built (absolute), so a caller can chain
  directly into `run_prepared`.  `structure` is, at this
  design stage, a path to an `imago.skl` -- the same
  commitment 6.1.3 makes for `run_structure`; whether it
  may also be an in-memory `StructureControl` is deferred
  to the ASE-free factory of D12/C64 and is *not* fixed
  here (6.3.7).  When `settings` is omitted it is built
  from `options` via the resolution path of 6.3.3; a
  caller that already holds a reconciled settings object
  (the CLI does) may pass it to avoid rebuilding.

The **CLI wrapper** (`main()`) becomes the outermost layer
and the only one that touches `sys.argv` or exits.  Its
three responsibilities mirror 6.1.3's CLI split:

1. Parse `sys.argv` into makeinput options (the existing
   argparse surface and `reconcile` logic, unchanged in
   meaning).
2. Build the run directory.  A bare `makeinput ...`
   operates on the current working directory, which holds
   `imago.skl` -- today's only behavior -- so the CLI
   calls `build_run_dir` with `run_dir = os.getcwd()` and
   `structure = "imago.skl"`.  No new CLI surface is
   required by this design; the CLI keeps doing exactly
   what it does today, now through the API.
3. On a raised `MakeinputError`, print the message and
   exit non-zero, preserving today's diagnostics.

#### 6.3.3 ScriptSettings split (mirrors C63)

makeinput's `ScriptSettings.__init__` today performs four
steps in the constructor: load the rc defaults, parse
`sys.argv` (`parse_command_line`), `reconcile` the parsed
namespace against the defaults, and `record_clp` (append
the literal `sys.argv` to a `command` file).  Only the
middle two carry meaning the API needs; the first and last
are CLI couplings.  The refactor splits construction the
same way C63 split imago's:

- The constructor loads the rc defaults only and leaves the
  job-type/edge/basis fields unset.
- **`from_command_line()`** -- the CLI path: parse `argv`
  into an `args` namespace, then `reconcile(args)`.
- **`from_options(options)`** -- the API path: turn the
  `options` mapping into the same kind of `args` namespace
  the argparse parser would have produced (every key absent
  from `options` takes its argparse default), then
  `reconcile(args)`.  The keys of `options` are exactly the
  argparse `dest` names (`job`, `edge`, `basis`, `scfkp`,
  `pscfkp`, `reduce`, `target`, `block`, `xanes`, `potdb`,
  `basisdb`, ...), so a client and the CLI describe a run
  identically -- one through a dict, one through flags.

`reconcile` is unchanged: it already takes an `args`
namespace and contains all the option-resolution logic, so
both paths share it verbatim.  This is the single change
that lets settings stop being constructed from `argv`
unconditionally.

#### 6.3.4 cwd discipline and structure staging

makeinput is thoroughly current-working-directory bound:
`initialize_cell` reads the skeleton from the relative name
`imago.skl`, and every file and directory it writes
(`inputs/`, `.inputTemp/`, `imago.dat`, `structure.dat`,
the kp files) is a cwd-relative name.  The API keeps that
internal convention -- rewriting hundreds of relative
paths to be `run_dir`-relative would be invasive and
error-prone -- and instead adopts the **same cwd
discipline 6.1.4 designs for the run core**: `build_run_dir`
treats the cwd as a resource to acquire and release.  It

1. resolves `run_dir` to an absolute path and creates it;
2. stages the structure into it as `run_dir/imago.skl`
   (a copy when `structure` is some other path; a no-op
   when it already *is* `run_dir/imago.skl`);
3. `os.chdir(run_dir)`, runs the workflow, and
4. **restores the original cwd in a `finally`, including on
   failure.**

Without step 4 a single failed build would strand a
flight worker in a stale directory and corrupt every
subsequent build's relative-path resolution -- the same
reentrancy hazard 6.1.4 calls the most important
correctness difference between the one-shot CLI and the
reentrant API.  Because the lock-free makeinput build and
the locked imago run each acquire and release the cwd
around their own scope, the two compose cleanly when
`run_structure` calls them in sequence.

The workflow itself -- the body of today's `main()`:
`setup_environment` -> `initialize_cell` -> `assign_group`
(species, then types) -> optional XANES/EMU passes ->
`print_imago` -> `print_summary` -- is factored out of
`main()` into a callable `build_inputs(settings, sc)` that
both `build_run_dir` and the CLI invoke, so the build
sequence has exactly one definition and the CLI and API
cannot drift apart.  The progress `print`s that `main()`
interleaves are retained (they are harmless and useful in
both modes); only `argv`/exit handling moves to the CLI.

#### 6.3.5 Call provenance and worker-safe errors

Two CLI couplings are retired from the API path:

- **`record_clp`** appends the literal `sys.argv` to a
  `command` file.  In API mode there is no meaningful
  `argv`, so -- exactly as 6.1.3 resolves for imago's
  `recordCLP` -- this becomes CLI-only.  The build records
  the equivalent provenance (the resolved options and the
  `run_dir`) or skips the `command` file entirely; the
  precise choice is an implementation detail with no
  bearing on the produced inputs (6.3.7).
- **Every `sys.exit` on the build path** becomes a raised
  exception, because `SystemExit` is not caught by the
  dispatcher's `except Exception` (6.3.1, 6.2.3).  The three
  in `makeinput.py` are converted to `MakeinputError`: the
  `_load_rc` missing-`$IMAGO_RC` check, the unsupported
  reduce-grouping op, and the `-pot` override naming an
  absent database entry.  The CLI wrapper catches
  `MakeinputError` and exits non-zero, so the only `sys.exit`
  that remains is its own `sys.exit(main())`.  The in-process
  modules the build reaches (`structure_control`,
  `initial_potential_db`, `element_data`) were audited and
  contain no `sys.exit`; the subprocess execs it spawns
  (`makeKPoints`, `contract`) are exempt, because a child
  process's exit cannot kill the parent worker.

#### 6.3.6 Relationship to run_structure (closes 6.1.3)

With 6.3 in place, `imago.run_structure` is finally
implementable as 6.1.3 always intended: stage nothing
itself, delegate the build to makeinput, then run the
prepared directory.

```
function run_structure(structure, options, run_dir,
                       settings=None):
    import makeinput
    makeinput.build_run_dir(structure, options, run_dir)
    return run_prepared(run_dir, settings=settings)
```

The import is local, so `imago.py` keeps importing without
makeinput's environment loaded -- the same lazy-import
courtesy `ImagoWingbeat` already extends to `imago` (6.2.2).
This is the seam that lets a kaleidoscope flight hand a
bare `imago.skl` plus options to the default wingbeat and
have the run directory built and run in one worker call,
which is exactly the dependency the C48.3 potential-DB
producer is waiting on.

Note (6.2.10): the `options` reaching `build_run_dir` here are
**makeinput-only**.  The default wingbeat partitions a unit's
options upstream and forwards the imago-side keys to
`run_prepared` separately, so `run_structure`'s combined-options
form above is the convenience path for a *direct* caller that
already holds makeinput-only options -- the wingbeat does not
use it to split.

#### 6.3.7 Open details (for PSEUDOCODE / implementation)

Deferred to the PSEUDOCODE pass (§14) or to implementation;
none changes the contracts above.

- **`options` dict shape.**  The mapping is keyed by the
  argparse `dest` names, but the exact normalization of
  multi-valued options (`reduce`/`target`/`block`/`xanes`,
  which the CLI accepts as repeatable token lists) into
  dict values must be pinned in pseudocode so a client and
  the CLI produce identical settings.
- **`structure` type.**  Whether `structure` may be an
  in-memory `StructureControl` in addition to an skl path
  depends on the ASE-free factory of D12/C64; 6.3 commits
  only to the skl-path form, matching 6.1.3.
- **Sequential loen for bispectrum.**  A bispectrum
  fingerprint comes from the sequential loen flow (5.10)
  that `makegroups.py` orchestrates as ordinary dispatched
  units -- makeinput no longer re-invokes itself, so there
  is no nested-subprocess concern to handle here.
- **Call-provenance recording.**  What replaces
  `record_clp` in API mode (record the resolved options, or
  skip the `command` file) is an implementation detail.

---

