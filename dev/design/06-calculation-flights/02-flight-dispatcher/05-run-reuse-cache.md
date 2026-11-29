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

