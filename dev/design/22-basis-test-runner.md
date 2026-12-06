## 22. Reference System Tags and the Basis Test Runner

**DRAFT of 2026-12-05. Nothing below is coded, no PSEUDOCODE
section exists, and DESIGN 5.7 has not been amended yet.** The
programmer ruled on all twelve decisions on 2026-12-05; 22.9
records them.

Governs: task AB10 of the test programme
(`dev/todo/atomic-basis.md`), the last instrument of Stage 0
beside the structures themselves (AB11). Closes ARCHITECTURE 16.6
item 6.

### 22.1 Problem

ARCHITECTURE 16.7 fixes what the reference systems are for and
lists the first wave. Two things are missing before a stage of the
programme can be run.

1. **A reference system cannot be selected.** The curation
   manifest (DESIGN 5.7) declares a structure and how to run it.
   It has no field that says which set a system belongs to, which
   level, which elements it serves, or what kind of surroundings
   it shows. Without those, "Level 1 for silicon" is a list kept
   in a document.
2. **Nothing runs a basis over a selection.** A stage is a table:
   systems down the side, candidate bases across the top, a few
   measured quantities in each cell. Today every cell is made by
   hand: fit, `makeinput.py -basisdb`, run, read the output.

### 22.2 What the Checks of AB13 Taught

The engine runs made to check AB13
(`jobs/claude/overlap_cond/`, 2026-12-05) were the first runs of
exactly the kind a stage will make in number. What they showed
shapes this design.

- **Cost rises steeply and without warning.** Silicon with its
  lattice constant reduced from 5.43 to 2.8, 2.0 and 1.5 Angstrom
  spent 18, 115 and 579 seconds in the electronic potential
  integrals, against about 1 second at the measured geometry:
  close to the inverse sixth power of the lattice constant, since
  the integral has three centres and the number of atoms in range
  is squared. A fitted basis reaching exponent 0.02 took 179
  seconds in the same stage; one reaching 0.005 had not finished
  after 40 minutes. Stage 1 varies exactly these two things. A
  run therefore needs a time limit, and a run that exceeds it is
  a result to be recorded ("too costly"), not a failure of the
  runner.
- **The conditioning is not where the cost is.** Squeezed to 1.5
  Angstrom silicon still had a reciprocal condition number of
  2.1e-8. The cost became prohibitive before the overlap matrix
  became bad. Whether that holds for diffuse exponents is what
  Stage 1 measures; the runner must record cost and conditioning
  side by side so that the two limits can be told apart.
- **A fit that missed its tolerance still reaches a calculation.**
  The fitter exits with an error and records `passed = false` in
  the fit record, but it writes the basis, and `makeinput.py`
  copies it without looking. In a table of results such a column
  would look like any other.
- **The fingerprint step of `makeinput.py` can fail on an unusual
  cell.** It stopped in the bispectrum stage of `imago.py -loen`
  on silicon at 3.6 Angstrom, with no message. The cause was not
  investigated; `-nofingerprint` avoided it. A basis test has no
  use for the fingerprint.
- **The conditioning report needs to be asked for.** It is
  printed only with `IMAGO_VERBOSENESS=normal,detail`, once for
  each pass of the solver at iteration 1, and the line to read
  begins `   worst k-point`.
- **The installed engines are older than the source.** The
  production flavors do not yet contain the report.
- **Runs belong on the scheduler.** The checks were run on the one
  core of an interactive session, two at a time, which doubled
  every wait.

### 22.3 The Tags of a Reference System

The programmer's condition (2026-12-05): the names must not be
able to cause confusion in kaleidoscope or in any program that
writes or reads a manifest. The names below are ruled. DESIGN 5.7
carries them as the manifest's rule 12; this subsection keeps the
reasons.

**What the first names collided with.** The draft first put four
fields directly in a `[[reference_solid]]`: `reference_set`,
`level`, `serves`, `surroundings`. Read against the code on
2026-12-05:

- `level` is already a key of the manifest. The bispectrum
  fingerprint recipe is written `{ level = 2, thick = 0.5, ... }`
  (`curation_manifest.py`), and DESIGN 5.7 and kaleidoscope's
  builders use the word for other things again. A second `level`
  in the same file with an unrelated meaning is the confusion to
  avoid.
- `surroundings` sits beside two existing ideas it could be taken
  for. An *environment* is already the manifest's word for the
  neighbourhood of one atom (`[[reference_solid.entry]]`). And
  `system_type` already says `molecular` or `nanostructure`, which
  the proposed values `molecule`, `layer`, `slab`, `tube` partly
  repeat; two fields could then disagree.
- `reference_set` beside `reference_id` and `[[reference_solid]]`
  reads as "a set of references", not as "which of two sets".
- `serves` collided with nothing, but does not say what is served.
- Kaleidoscope reads none of these: a search of
  `src/scripts/kaleidoscope/` finds none of the four as a field.
  Its own field names (`kind`, `calc`, `options`, `key_fields`,
  `record`) are untouched by any proposal here.

**The ruling: one sub-table, named for its purpose.** It is
`basis_development`, not `basis_test` as first proposed: the same
reference systems and the same way of running them may be used to
make the final basis of an element, and a name with "test" in it
would seem to rule that out.

```toml
[[reference_solid]]
reference_id   = "sio2_alpha_quartz"
system_type    = "crystalline"
cod_id         = 1011097
cod_revision   = "..."

[reference_solid.basis_development]
role             = "calibration"   # or "validation"
cost_tier        = 1               # 1, 2 or 3
tests_basis_of   = ["Si", "O"]
chemical_setting = ["oxide"]
```

The manifest already nests in this way (`[[reference_solid.entry]]`
and its `fingerprint`). Everything about basis development is
then under one name that occurs nowhere else in the code, and a
reader or writer that has no interest in it passes over one key.

**The four keys were renamed once more, on 2026-12-06.** Inside
the table they were first `set`, `level`, `elements` and
`bonding`, the words of ARCHITECTURE 16.7. The programmer found
them too generic to be clear, and one of them repeated a word
already in use: `cod_fish.py` writes a key `elements` into each
declaration of a sketch, meaning the elements the structure
contains. Each key now says what it answers.

- `role`: may this system influence how a basis is made, or only
  check a finished one? `"calibration"` or `"validation"`
  (ARCHITECTURE 16.7, "the set"). A closed set of two.
- `cost_tier`: how costly is it to run, and so when is it run?
  1, 2 or 3 (16.7, "the level"). A validation system is tier 3
  and a calibration system is tier 1 or 2; any other pairing is
  refused.
- `tests_basis_of`: which elements' basis is this system evidence
  for? Each must be an element of the structure. It may be fewer
  than all of them: alpha-quartz may test silicon and merely
  contain oxygen.
- `chemical_setting`: what kind of surroundings does it put an
  atom in? One or more words from a closed list, from the
  "Serves" column of 16.7: `elemental`, `oxide`, `nitride`,
  `carbide`, `silicide`, `hydride`, `metal`, `magnetic`,
  `molecule`, `layer`, `slab`, `tube`, `molecular_solid`,
  `high_coordination`. The list lives in `curation_manifest.py`
  and grows by editing it. A word that repeats what `system_type`
  says must agree with it: `molecule` is refused unless
  `system_type` is `molecular`. Set aside as a name:
  `environment_kind`, because "environment" is already the
  manifest's word for the neighbourhood of one atom.

**The table is optional and complete.** A declaration without it
is a reference solid of the initial-potential database only, as
every declaration is today. A table with a key missing, or with a
key not listed here, is refused.

**The tags select; they do not describe a calculation.** They are
never placed among a run's options or in its cache identity, so
changing a tag can never cause a run to be repeated or reused
wrongly.

**The schema version becomes 3** (ruled). The reader accepts
versions 2 and 3 (ruled), so a version 2 file goes on loading
without being edited; nothing in it changes meaning. A
`basis_development` table in a version 2 file is refused, and the
writer writes 3.

**What is deliberately not a tag.**

- *The volume.* "The elemental solid at three volumes" is one
  declared system run three times, not three declarations. The
  volumes belong to the plan of a stage (22.4).
- *The magnetic state.* Ferromagnetic bcc iron and non-magnetic
  fcc iron differ in how they are run, not only in what they are.
  The manifest has no run setting for spin today (the producer
  runs without spin, ARCHITECTURE 9.7). Iron cannot be run as
  16.7 lists it until one exists. Not designed here: the first
  version of the runner leaves iron out (22.9 item 8).

### 22.4 The Plan of a Stage

A stage is declared in one TOML file, the plan. It names what is
varied; the manifest names what it is run on.

```toml
plan_version = 1
name         = "stage1_smallest_exponent"

[select]                       # which reference systems
role           = "calibration"
cost_tier      = 1
tests_basis_of = ["Si"]        # any of these

[[basis]]                      # the candidates, in order
name     = "s0p20"
database = "basis_sets/s0p20"  # a fitted basis database
[[basis]]
name     = "s0p12"
database = "basis_sets/s0p12"

[run]
time_limit    = "0-00:30:00"   # for each run; D-HH:MM:SS, or
                               #   HH:MM:SS, MM:SS, SS
volume_scales = [1.0]          # elemental solids: [0.9, 1.0, 1.1]
```

- **A selection can also leave systems out** (added 2026-12-06).
  The four keys above each say "any of these", so they can only
  widen a choice: a plan for H, C, N, O and Si also takes Fe3Si,
  which is tagged for Si, and nothing could hold back a system
  tagged `magnetic` before the runner can ask for spin. Two more
  keys in `[select]` remove a system that the others chose:

  ```toml
  without_tests_basis_of   = ["Fe"]          # none of these
  without_chemical_setting = ["magnetic"]    # none of these
  ```

  A system is left out if it shares even one value with either
  list. Leaving out is applied after choosing, so it always wins.
- **A basis is named by its database directory** (DESIGN 20): the
  runner does not fit. Making the candidates is a separate step
  with the fitter, so that a basis is made once and is the same
  files in every run that uses it.
- **Every element of every selected system must be in every
  database,** and every fit record there must say `passed = true`.
  Either failing stops the runner before anything is submitted,
  naming the database and the element. An option allows a failed
  fit through deliberately, and the result table then marks that
  column. `makeinput.py -basisdb` itself prints a warning naming
  the element and orbital when a fit record says `passed = false`,
  and goes on (an amendment to DESIGN 20).
- **`volume_scales`** applies only to systems whose
  `chemical_setting` includes `elemental`. The cell is scaled so
  that its volume is the given multiple of the measured one;
  atoms keep their
  fractional positions. The range is to be modest: cost rises
  steeply as a cell shrinks (22.2).
- **The run settings are the manifest's** (ruled; the draft had
  proposed the plan's). They resolve as they do for the producer:
  the solid's own, then `[defaults]`, then the built-in values.
  Keeping basis tests from disturbing the potential database, and
  the reverse, is done by keeping separate manifests, which is the
  programmer's to maintain. The plan's `[run]` holds only what the
  manifest has no place for: the time limit and the volumes. The
  resolved settings of every run are written into the results
  (22.7), so that a table states what it was made with.

### 22.5 The Runner

A new script, `src/scripts/basis_gen.py`, a client of
kaleidoscope as the producer of the initial-potential database is
(ARCHITECTURE 9.7). It decides what to compute and reads the
results; kaleidoscope dispatches the runs to the scheduler, tracks
them and reuses finished ones.

1. Read the plan and the manifest(s). Select the systems.
   Materialize their structures with the helper the producer
   already uses.
2. Check every basis database against every selected system
   (22.4).
3. For each (system, basis, volume): prepare the run directory
   with `makeinput.py -basisdb <database> -nofingerprint` and the
   system's resolved run settings.
4. Hand the set to kaleidoscope. Each run carries two options of
   `imago.py` that the runner sets: the time limit, and the
   verboseness `normal,detail`, which `imago.py` gives to the
   engine it starts as `IMAGO_VERBOSENESS` (ruled: the runner
   handles the verboseness itself; 22.8 says why it is an option
   and not a wingbeat).
5. Read each finished run (22.6) and write the table (22.7).

The runner never changes a basis, a structure or a run setting on
its own account, and never retries a run with different settings
(the boundary recorded for kaleidoscope: correction belongs to the
runner of one calculation, not to the dispatcher or its clients).

### 22.6 What Is Read From a Run

| Quantity | Where it is read |
| --- | --- |
| outcome | one of the four listed below the table |
| total energy, iterations | the iteration file |
| worst `rcond` and its k-point | the `worst k-point` line of the SCF output |
| the engine's own message | when the overlap is not positive definite |
| valence dimension | the SCF output |
| time, whole run and by stage | the timing table of the SCF output |
| occupied and lowest empty energies | a post-SCF step; later (AB2) |
| integrals kept | the engine does not print it today |

The outcome is one of: converged; not converged; stopped by the
engine; over the time limit.

The last row is a gap: Stage 1 is to measure "the integrals kept"
and no output of the engine gives that count. The time of the
integral stages stands in for it until the engine reports it. A
separate small engine task if wanted (22.9).

### 22.7 The Result

One directory for each run of the runner, holding the plan as it
was read, the run directories, and `results.toml`: one table for
each (system, basis, volume) with the quantities of 22.6, the run
settings as resolved from the manifest, the version of the engine
and the fit record's date and fitter version. A second file,
`results.txt`, is the same as a plain table for reading. Nothing
is judged: no pass or fail is assigned to a basis. The stages
decide what the numbers mean.

Results stay under `jobs/claude/` until the whole sequence runs
for all elements (the programmer's ruling of 2026-12-04, DESIGN
20.8).

### 22.8 Seam Inventory

Read from the source and documents on 2026-12-05. To be completed
in PSEUDOCODE; the points marked "not read" are the ones a
PSEUDOCODE section may not be written without.

- **The manifest** is read and written by
  `src/scripts/curation_manifest.py` (`ReferenceSolid`,
  `load_manifest_v2`, `load_structure_sources`,
  `format_manifest`). The `basis_development` table joins the
  dataclass,
  the loader's rules (both loaders test the version at their rule
  1), and the writer. `cod_fish.py`, `expand_manifest.py` and
  `mesh_climb.py` use the same library and are checked for the
  new table and the new version.
- **Structure materialization** is `materialize_structure(ref,
  manifest_dir, pdb_root, cache_dir)` in
  `build_initial_potentials.py`, with three helpers beside it
  (`_cod_extension`, `_fetch_cod_structure`,
  `structure_cache_dir`). It takes a `ReferenceSolid`, fetches
  and converts once into a cache directory, and returns the path
  of an `imago.skl`. It holds no state of the producer; its one
  tie to the producer is the default place of the cache, which
  is worked out from the root of the potential database. It
  lives in the producer's own 3,800-line file. Where it is to
  live is 22.9 item 11. ARCHITECTURE 13 applies (who calls into
  a module, not only what it imports): this is the function that
  reaches the network.
- **The kaleidoscope client interface** (`kaleidoscope/model.py`,
  `wingbeats.py`). A client builds `CalcUnit`s (an id, the path of
  an `imago.skl`, one dictionary of options, a tuple `calc` of
  directory components, the cache identity) into a `Flight` and
  calls `dispatch`; the report gives each unit's status and run
  directory, where the default wingbeat leaves `result.toml`
  (status, converged, iterations, total energy). The options
  dictionary is split by the wingbeat between `makeinput` and
  `imago.py`, and `makeinput`'s `basisdb` and `no_fingerprint` are
  ordinary keys of it.
- **The run directory** is one for each (id, `calc`). A `calc` of
  one component for the basis and one for the volume keeps every
  cell of the table in a directory of its own.
- **The run-reuse cache is declared by the client,** not fixed by
  kaleidoscope: each unit names the files compared byte for byte
  and the scalars compared by value. The producer's standard key
  names `inputs/structure.dat`, and that file holds the cell, the
  atoms and the potential functions but not the basis functions;
  those are in `inputs/imago.dat`. So the producer's key would
  take two bases for one calculation, and the runner must declare
  its own, with `inputs/imago.dat` among the files. With that the
  cache is safe to build on.
- **No time limit for one run exists.** `imago.py` starts the
  engine with no limit, and kaleidoscope's `walltime` is the
  length of a block of workers on the scheduler, shared by the
  runs inside it. The limit of 22.4 is therefore new work, ruled
  to be done now: `imago.py` learns to stop an engine after a
  given time and to report that as an outcome of its own. The
  seams of that change (how `imago.py` starts and waits for the
  engine, what it writes on failure, what the wingbeat reads) are
  not yet read and belong to the PSEUDOCODE section.
- **The engine's environment is the worker's.** `imago.py` starts
  the engine with the environment it has, and a worker's comes
  from the site's `worker_init` lines, not from a unit. Nothing
  carries `IMAGO_VERBOSENESS` for one flight today. The draft
  proposed a wingbeat of the runner's own. Read against
  `kaleidoscope/dispatch.py` that does not hold: a worker runs
  `_execute_wingbeat_task`, which looks the wingbeat up by name
  in a registry filled when `kaleidoscope` is imported, and a
  worker never imports the runner, so only `imago` is known
  there. A wingbeat would also have to change the environment of
  a whole worker process for the length of one run. Instead the
  verboseness is one more run option of `imago.py` (a key of
  `imago.OPTION_KEYS`, which the default wingbeat already routes
  there), and `imago.py` sets it in the environment of the one
  engine process it starts.
- **A run that did not finish is `failed` to kaleidoscope,** and
  kaleidoscope launches a failed unit again at the next dispatch
  (`cache.is_cache_hit` reuses only `done`). A run over its time
  limit is therefore tried again whenever the runner is run
  again, which is how a larger limit is applied; the limit itself
  stays out of the cache identity, so that changing it does not
  repeat the runs that finished. To make the table again without
  launching anything the runner has a way of reading only.
- **The output of a run that did not finish stays in scratch.**
  `imago.py` moves the engine's files into the run directory only
  after a successful run (`manage_output`). After a stop or a
  time limit the main output is still `fort.20` in the scratch
  directory, which the run directory's `intermediate` link points
  to; the engine's last words on standard output are in the
  `runtime` file of the run directory. The runner reads both
  there. The whole-run timing table is written only at the end
  of a run, so an unfinished run gives the name of the last stage
  begun in place of times.
- **The manifest must be complete.** The runner needs resolved
  run settings and so reads with `load_manifest_v2`, which
  requires a `[characterization]` block (rule 2) although a basis
  run makes no fingerprint. The block is kept required: one
  reader, one meaning of a complete manifest, and the authoring
  tools write the block anyway. The producer finds the k-point
  mesh by climbing and a manifest may leave the density out; the
  runner does not climb, so a selected system whose `kpoint_spec`
  has no `density` is refused.
- **More than one routine is shared.** Besides structure
  materialization the runner needs the producer's translation of
  manifest settings into the options of `makeinput.py` and
  `imago.py` (`make_producer_options` and its two tables) and its
  building of each run's inputs before dispatch
  (`prepare_units`). By the ruling of 22.9 item 11 these move to
  a library as well.
- **The volume is changed in the skeleton.** An `imago.skl` holds
  the cell as three lengths and three angles on the line after
  `cell`. The runner writes a copy with the three lengths
  multiplied by the cube root of the scale; nothing else in the
  file changes, and the space group is kept.
- **Unknown keys of a `[[reference_solid]]`.** No general refusal
  was found in `load_manifest_v2`; it checks the keys it knows.
  Not proved by a test. With the version raised to 3 nothing
  rests on this any longer, but it means a misspelt key is passed
  over in silence today, in any manifest.
- **Spin.** No spin option was found among `makeinput`'s by a
  search for the word; not a thorough reading.
- **`makeinput.py -basisdb`** is DESIGN 20. Its callable form
  (PSEUDOCODE 14) is what the runner uses.
- **The outputs read in 22.6** are written by the engine; the
  conditioning lines are PSEUDOCODE 47.8.
- **The engine in use** must contain the conditioning report. The
  runner refuses to start if a run's output lacks the report it
  asked for, instead of writing a table with an empty column.

### 22.9 Rulings, and What Stays Open

The programmer ruled on 2026-12-05. Each item gives the ruling
and what was set aside.

1. **The tags are one sub-table, `basis_development`,** with the
   keys `role`, `cost_tier`, `tests_basis_of` and
   `chemical_setting` (22.3; the keys ruled 2026-12-06). The
   condition was that no name can cause confusion in kaleidoscope
   or in a program that writes or reads a manifest. Set aside:
   four fields directly in the declaration (`reference_set`,
   `level`, `serves`, `surroundings`), three of which failed that
   condition on reading the code; the table name `basis_test`,
   which would seem to exclude making the final basis; and the
   keys `set`, `level`, `elements`, `bonding` inside the table,
   as too generic. `chemical_setting` is a closed list.
2. **Schema version 3.** Set aside: optional fields at version 2,
   which rested on the loader passing over keys it does not know.
3. **The run settings are the manifest's.** The draft proposed
   the plan, to keep basis tests apart from the potential
   database. The programmer keeps them apart by keeping the
   manifests apart, so the runner does not need a second source
   of settings.
4. **A new script that is a kaleidoscope client** (22.5). Set
   aside: extending `build_initial_potentials.py`, which already
   has enough to do; and a plain loop that submits jobs itself,
   which would repeat the dispatch, tracking and reuse less well.
5. **The runner does not fit** (22.4): the programs stay
   separate. Set aside: a plan that states fitter parameters,
   which puts a whole stage in one file at the price of joining
   two programs.
6. **A failed fit stops the runner** unless let through by an
   option, and the table marks it. `makeinput.py` warns and goes
   on. Set aside: `makeinput.py` refusing, since a deliberate
   trial of a poor fit is legitimate.
7. **Volumes are a setting of the plan,** applied to systems
   tagged `elemental`. Set aside: three declarations for each
   solid.
8. **Spin is left out of the first version,** which then serves
   H, C, N, O and Si. Iron waits for a spin run setting; recorded
   as a task of its own in `dev/todo/atomic-basis.md`.
9. **Stage times stand in for "integrals kept".** The count in
   the engine is a separate small task with its own design.
10. **The failure of the fingerprint step is recorded** as
    BUG-032 in `dev/campaigns/debug.md`, not investigated here.
11. **Shared code moves out of the producer into a library as
    each routine is needed.** The programmer's reading: the need
    for `materialize_structure` is a sign that the producer holds
    more that is general, and the two programs share needs. Set
    aside for now: turning the producer round, so that what is
    special to the potential database is taken out of a general
    program underneath. The ruled way is what was done before:
    the manifest reader was taken out of the producer into
    `curation_manifest.py` when a second program needed it
    (commit `efafd86`). It needs no guess about the shape of a
    general program while only one client of it exists. The
    runner, once written, is the evidence for the other way:
    whatever it had to copy or imitate from the producer is the
    list of what a general program would hold. That review is
    task AB17. The rule is ARCHITECTURE 9.7's to state.
12. **A time limit for each run is added to `imago.py` now,** as
    part of AB10. It is written in the scheduler's form,
    `D-HH:MM:SS`, with `HH:MM:SS`, `MM:SS` and `SS` accepted
    (ruled 2026-12-06). Set aside: relying on the limit of a block of
    workers, which stops the well-behaved runs with the runaway.

Also ruled: the runner handles `IMAGO_VERBOSENESS` itself (22.5).

### 22.10 Tests

To be written with the PSEUDOCODE. At least: the loader accepts
and refuses the tag fields as 22.3 says; an untagged manifest
loads as before; selection by each tag; the refusal of a database
that lacks an element or holds a failed fit; the reading of each
quantity of 22.6 from stored outputs, including a run that
stopped and one that ran out of time; one live run of two bases
on silicon.
