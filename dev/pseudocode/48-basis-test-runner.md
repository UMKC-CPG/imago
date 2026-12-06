## 48. Reference System Tags and the Basis Test Runner
## (DESIGN 22; DESIGN 5.7 rule 12; ARCHITECTURE 9.7, 16.7)

### 48.1 What this codes

Task AB10, in five pieces that are coded and tested in this
order. Each later piece uses the earlier ones.

- 48.2, manifest version 3 and the tags: `curation_manifest.py`,
  `cod_fish.py`, `expand_manifest.py`.
- 48.3, two shared libraries: new `reference_structures.py` and
  `reference_runs.py`; `build_initial_potentials.py`.
- 48.4, time limit and verboseness of one run: `imago.py`.
- 48.5, warning for a failed fit: `makeinput.py`.
- 48.6 to 48.11, the runner: new `basis_gen.py`.

All paths are under `src/scripts/`. No Fortran is edited. Nothing
in `kaleidoscope/` is edited.

The seam inventory is DESIGN 22.8, read from the code on
2026-12-05, and is not repeated; 48.12 lists what was still
unproved when this section was written and must be settled by a
test before the piece that rests on it is called done.

### 48.2 Manifest version 3 and the tags

In `curation_manifest.py`.

```
SUPPORTED_SCHEMA_VERSIONS = (2, 3)
CURRENT_SCHEMA_VERSION    = 3
BASIS_DEVELOPMENT_TABLE   = "basis_development"
BASIS_DEVELOPMENT_KEYS    = ("role", "cost_tier",
                             "tests_basis_of", "chemical_setting")
VALID_ROLES               = ("calibration", "validation")
VALID_COST_TIERS          = {"calibration": (1, 2),
                             "validation":  (3,)}
VALID_CHEMICAL_SETTINGS = (
    "elemental", "oxide", "nitride", "carbide", "silicide",
    "hydride", "metal", "magnetic", "molecule", "layer", "slab",
    "tube", "molecular_solid", "high_coordination")
# a setting word that repeats system_type must agree with it
SETTING_NEEDS_SYSTEM_TYPE = {"molecule": "molecular"}

dataclass BasisDevelopment:
    role:             str
    cost_tier:        int
    tests_basis_of:   list of str   # symbols as written: "Si"
    chemical_setting: list of str

ReferenceSolid gains:  basis_development: BasisDevelopment | None
                       (default None, placed before `entries`)
```

One function parses and checks the table, and both readers call
it, so that the two cannot differ:

```
function parse_basis_development(ref, schema_version, path):
    # ref: the raw mapping of one [[reference_solid]]
    if BASIS_DEVELOPMENT_TABLE not in ref:  return None
    rid   = ref.get("reference_id", "?")
    where = "manifest rule 12: [[reference_solid " + rid + "]]"
    require schema_version == 3
        else where + " carries a basis_development table, which
             needs schema_version = 3"
    table = ref[BASIS_DEVELOPMENT_TABLE]
    require table is a mapping
    require set(table.keys()) == set(BASIS_DEVELOPMENT_KEYS)
        else name the missing keys and the unlisted keys
    require table["role"] in VALID_ROLES
    require table["cost_tier"] is an int and not a bool
            and in VALID_COST_TIERS[table["role"]]
    for name in ("tests_basis_of", "chemical_setting"):
        require table[name] is a non-empty list of str
                with no repeats
    for symbol in table["tests_basis_of"]:
        require symbol.lower() in ELEMENT_SYMBOLS
                # the 103 symbols, held as text in this library
    for word in table["chemical_setting"]:
        require word in VALID_CHEMICAL_SETTINGS
        if word in SETTING_NEEDS_SYSTEM_TYPE
           and "system_type" in ref:
            require ref["system_type"]
                    == SETTING_NEEDS_SYSTEM_TYPE[word]
    return BasisDevelopment(role, cost_tier,
                            list(tests_basis_of),
                            list(chemical_setting))
```

Every `require` raises through the module's own `_require`, so
the message carries the path of the manifest. The `system_type`
test is skipped only where the relaxed reader allows the field to
be absent.

Changes to the existing functions:

- `load_manifest_v2` and `load_structure_sources`, rule 1:
  `raw.get("schema_version") in SUPPORTED_SCHEMA_VERSIONS`; the
  message names both versions. Each calls
  `parse_basis_development(ref, raw["schema_version"], path)`
  for every solid and stores the result on the `ReferenceSolid`.
  The name `load_manifest_v2` is kept: it is called from many
  places and now means "version 2 or later".
- `format_manifest`: after a solid's own fields and before its
  entries, when `solid.basis_development` is not None, a blank
  line, `[reference_solid.basis_development]`, and the four keys
  in the order of `BASIS_DEVELOPMENT_KEYS`. When any solid has
  the table and `manifest.schema_version` is less than 3 it
  raises `ValueError`; it does not raise the version quietly.
- Every place that builds a `CurationManifest` or writes the
  header by hand with a literal 2 uses `CURRENT_SCHEMA_VERSION`:
  `cod_fish.py` (two places), `expand_manifest.py` (two places),
  `build_initial_potentials.py` (one place, the isolated-entry
  path, if on reading it is a manifest and not a database file).
- `expand_manifest.py` builds each completed solid from the
  relaxed reader's view; it copies `basis_development` across.

### 48.3 Two shared libraries

Moves with no change of behaviour (ARCHITECTURE 9.7: what two
clients share moves to a library when the second needs it). The
bodies, docstrings and comments move whole; only the wording that
says "the producer" where it now means "a client" is touched.

`reference_structures.py`, from `build_initial_potentials.py`:

```
structure_cache_dir(pdb_root)
materialize_structure(ref, manifest_dir, pdb_root, cache_dir=None)
_cod_extension(ref)
_fetch_cod_structure(cod_id, cod_revision, dest)
```

`reference_runs.py`, from `build_initial_potentials.py`:

```
_FUNCTIONAL_TO_XCCODE, _KPOINT_INTEGRATION_TO_SCFKPINT
_scfkpint_for(token), _thermsmear_for(token)
make_run_options(ref)        # was make_producer_options
prepare_units(flight, workspace, units=None)
git_sha()                    # was _git_sha
```

`build_initial_potentials.py` imports these names from the two
libraries and keeps using them under the names it has
(`make_producer_options = make_run_options` is NOT written; the
call sites are renamed). Its tests that reach the moved functions
through the producer's module are pointed at the libraries.
Neither library imports the producer or the runner.

`materialize_structure` is the function that reaches the network
(ARCHITECTURE 13). It has two callers after this piece, the
producer and the runner, and both hand it a `ReferenceSolid` that
came from one of the two readers of 48.2; no other path to it is
added.

### 48.4 Time limit and verboseness of one run (`imago.py`)

Amends PSEUDOCODE 12.1, 12.3 and 12.4.

```
RunStatus gains  TIMED_OUT = "timed_out"   # the engine was
                                           #   stopped at the limit
OPTION_KEYS gains "time_limit", "verboseness"
TIME_LIMIT_GRACE_SECONDS = 30     # between asking the engine to
                                  #   stop and forcing it
```

Settings. `-timelimit D-HH:MM:SS` and `-verboseness LIST` join the
command line; `time_limit` and `verboseness` join
`_args_from_options`; `reconcile` stores both on the settings.
Absent, both are None and a run is exactly as it is today.

```
function checked_time_limit(value):       # None passes through
    # Ruled 2026-12-06: the form is the scheduler's, "D-HH:MM:SS",
    #   and the shorter forms "HH:MM:SS", "MM:SS" and "SS" are
    #   accepted.  A number (a caller that already holds seconds)
    #   passes as seconds.
    if value is a number:  seconds = float(value)
    else:
        if "-" in value:
            days_text, clock = value.split("-", once)
            require days_text all digits
            require clock has exactly three fields  # D-HH:MM:SS
        else:
            days_text, clock = "0", value
        fields = clock.split(":")
        require 1 <= len(fields) <= 3, every field all digits
        pad on the left with "0" to three fields: h, m, s
        seconds = ((int(days_text)*24 + h)*60 + m)*60 + s
    require seconds > 0 and finite        else ImagoError
    return seconds

function checked_verboseness(text):       # None passes through
    tokens = [t.strip() for t in text.split(",")]
    require every token matches [a-z]+    else ImagoError
    return ",".join(tokens)               # rebuilt, not forwarded
```

The engine is the judge of which category names exist
(`verboseness.f90`); `imago.py` only guarantees the shape.

Starting the engine, in `execute_program`. Only the first child,
the engine itself, is touched; the secondary jobs after it are
not.

```
child_env = copy of os.environ
if settings.verboseness is not None:
    child_env["IMAGO_VERBOSENESS"] = settings.verboseness

limited = settings.time_limit is not None
child = Popen(cmd, shell=True, stdout=PIPE, stderr=PIPE,
              text=True, env=child_env,
              start_new_session=limited)
try:
    out, err = child.communicate(timeout=settings.time_limit)
    over_limit = False
except TimeoutExpired:
    over_limit = True
    killpg(child.pid, SIGTERM)
    try:
        out, err = child.communicate(
            timeout=TIME_LIMIT_GRACE_SECONDS)
    except TimeoutExpired:
        killpg(child.pid, SIGKILL)
        out, err = child.communicate()
except BaseException:
    # an interrupt or any other fault while waiting: do not
    #   leave an engine running that nothing waits for
    if limited: killpg(child.pid, SIGKILL)
    else:       child.kill()
    child.communicate()
    raise
runtime_fh.write(out); if err: runtime_fh.write(err)
if over_limit:
    runtime_fh.write("Engine stopped at the time limit of "
                     + seconds + " s.\n")
    raise EngineTimeLimit(settings.time_limit)
```

- The command is the string it is today. `cmd` joins the
  launcher of `$IMAGO_EXE`, `time`, and the engine, and is given
  to a shell; so the process to stop is a tree, and only a
  process group reaches all of it. That is why a limited run
  starts the child in a session of its own.
- A session of its own also takes the engine out of the
  terminal's foreground group, so an interrupt typed at the
  keyboard would no longer reach it. That is why the session is
  made only for a limited run and why any fault while waiting
  stops the engine.
- `EngineTimeLimit` is a private exception of `imago.py`. It
  passes through `execute_program`'s callers untouched;
  `manage_output` is not reached, exactly as after a missing
  `fort.2`.

In `_run_core`, a new arm beside the existing ones:

```
except EngineTimeLimit as limit:
    return _build_result(RunStatus.TIMED_OUT, run_dir,
        temp or get_temp_dir(), settings, seconds,
        message="engine stopped at the time limit of "
                + limit.seconds + " s")
```

The `finally` arm is unchanged: the lock is released and the
runtime file closed. `main` already exits non-zero with the
message for any status that is not CONVERGED or SKIPPED. The
default wingbeat counts only CONVERGED, NOT_CONVERGED and SKIPPED
as completed, so a TIMED_OUT unit is `failed` with the detail
`timed_out`, with no edit to `kaleidoscope/wingbeats.py`.

### 48.5 Warning for a failed fit (`makeinput.py`)

Amends PSEUDOCODE 46.5. In `_copy_fitted_basis`, after the fit
record of an element is found to exist:

```
record = tomllib.load(record_path)
if record.get("fit", {}).get("passed") is not True:
    print("      WARNING: the fit of " + name + " did not pass "
          "its tolerance (" + record_path + "). The basis is "
          "used as it is.")
```

A record that cannot be parsed is a `MakeinputError` naming the
file. Nothing else changes: the basis is copied and the
calculation is prepared.

### 48.6 The plan

`basis_gen.py`. A plan is one TOML file; paths in it are taken
from the directory of the plan.

```
plan_version = 1
name         = "stage1_smallest_exponent"      # a slug
manifests    = ["first_wave.toml"]             # one or more

[select]                 # every key optional; absent = any
role             = "calibration"
cost_tier        = 1             # an integer or a list of them
tests_basis_of   = ["Si"]        # any of these among the tag's
chemical_setting = ["elemental"] # any of these among the tag's
without_tests_basis_of   = ["Fe"]        # none of these may be
without_chemical_setting = ["magnetic"]  #   among the tag's

[[basis]]                # one or more, order kept
name     = "s0p20"       # a slug, unique in the plan
database = "basis_sets/s0p20"

[run]
time_limit    = "0-00:30:00"   # optional; D-HH:MM:SS, or
                             #   HH:MM:SS, MM:SS, SS
volume_scales = [1.0]        # optional; default [1.0]
```

```
function load_plan(path) -> Plan:
    require plan_version == 1
    require the top-level keys are exactly those above
            (`select` and `run` may be absent), and the same for
            each table: an unlisted key is refused, by name
    require name and every basis name match [a-z0-9_-]+
    require basis names unique, at least one basis
    require every database is an existing directory
    require every volume scale is a number, 0.5 <= s <= 2.0,
            no repeats
    time_limit_seconds = parse_time_limit(run.time_limit) or None
    return Plan(name, plan_dir, manifests (absolute), select,
                bases [(name, absolute database)],
                time_limit_seconds, volume_scales)

function parse_time_limit(text) -> float:
    imago.checked_time_limit(text): one reading of the format,
    "D-HH:MM:SS" and its shorter forms, for the plan and for
    imago.py alike (48.4).  In the plan the value is text; a TOML
    number is accepted too and is seconds, as "SS" is.
```

The bounds on a volume scale are a guard against a slip of the
pen (0.1 for 1.0), not a judgement of what is sensible; cost
rises steeply as a cell shrinks (DESIGN 22.2).

### 48.7 From the plan to the runs

```
RUN_VERBOSENESS = "normal,detail"
KEY_FILE_PATHS  = ("inputs/structure.dat", "inputs/kp-scf.dat",
                   "inputs/imago.dat")

function select_systems(plan) -> list of (solid, manifest_dir):
    for each manifest in plan.manifests:
        manifest = load_manifest_v2(path, known_methods=None)
        for solid in manifest.reference_solids:
            tags = solid.basis_development
            if tags is None:                        continue
            if select.role given and tags.role != it:
                                                    continue
            if select.cost_tier given
               and tags.cost_tier not in it:        continue
            if select.tests_basis_of given and no symbol in
               common (compared without regard to case):
                                                    continue
            if select.chemical_setting given and no word in
               common:                              continue
            # Leaving out comes last and so always wins (DESIGN
            #   22.4; added 2026-12-06).  The two keys are read
            #   and checked exactly as their counterparts without
            #   the prefix are: a list of element symbols compared
            #   without regard to case, and a list of words from
            #   VALID_CHEMICAL_SETTINGS.
            if select.without_tests_basis_of given and any symbol
               in common:                           continue
            if select.without_chemical_setting given and any word
               in common:                           continue
            resolved = resolve_settings(solid, manifest.defaults,
                                        manifest.harvest)
            require "density" in resolved.kpoint_spec
                else "<id>: the runner does not search for a
                     k-point mesh; state kpoint_spec.density"
            keep (resolved, directory of the manifest)
    require no reference_id twice across the manifests
    require at least one system selected
    return the kept list, in manifest order
```

```
function body_start(lines) -> index:
    # the first line after the title block
    the title block opens with a line whose only word is "title"
    and closes with the next line whose only word is "end".
    Everything between is free text and is never searched: a
    citation may hold any word.  Return the index after "end", or
    0 when the file has no title block.

function read_skeleton(skl_path) -> StructureControl:
    # the ONE reader of skeleton files, used as it is
    structure = StructureControl()
    structure.read_imago_skl(absolute skl_path)
    return structure
    # That reader runs applySpaceGroup and leaves its two working
    #   files (sginput, sgoutput) in the current directory, and it
    #   prints a line.  So it is called from inside a temporary
    #   directory that is removed afterwards, with its printing
    #   held back.  Any failure of the reader is refused with the
    #   file named.

function skeleton_elements(skl_path) -> list of str:
    # the elements of a structure, lower case, in first-seen order
    structure = read_skeleton(skl_path)
    the distinct entries of structure.atom_element_name[1:], in
    the order first met, lower-cased

function scaled_skeleton(skl_path, scale, out_path):
    # same structure with its volume multiplied by `scale`
    factor = scale ** (1/3)
    copy the file line for line, except the line after the first
    line, from body_start on, whose first word is "cell" (the word
    "fixed" may follow it): its first three numbers are
    multiplied by `factor` and written with 8 decimals; its last
    three (the angles) are written as they were read.
    require that line to hold exactly six numbers
    a file whose lattice is given as "cellxyz" (three vectors) is
    refused, by that name
    # The edit is then CHECKED by the one reader:
    before = read_skeleton(skl_path);  after = read_skeleton(out_path)
    require the same number of atoms and the same elements
    require after.mag[i] == factor * before.mag[i]  (i = 1..3,
            to 1e-6 relative) and after.angle_deg == before.angle_deg
            (to 1e-6 degrees)
    else remove out_path and refuse, naming both files
```

Seam (2026-12-06, written after two wrong codings). A skeleton
file has one reader, `read_imago_skl` in `structure_control.py`,
and a task such as reading that format is not to be done twice
(the programmer's ruling of 2026-12-06): a second reader must be
found and repaired separately whenever the format or a defect in
its reading comes to light. The first coding of this section had
its own reader, which matched `fract` exactly, missed
`cell fixed` and searched the title block; none of that agreed
with the real one.

- **The elements** now come from the real reader and from nowhere
  else.
- **The scaled copy** is still made by changing one line of text,
  because the library has no writer that keeps a structure's
  space group and cell choice (`print_imago` always writes the
  expanded cell in space group 1, which would change the
  calculation). Finding that line is a remnant of a second
  reader. It is kept honest by the check above, in which the real
  reader must see exactly the intended change, and it is open to
  be replaced (AB18).

```
function check_databases(plan, systems, skeletons, allow_failed)
        -> fit_info[(basis name, element)]:
    for each basis, each system, each element of its skeleton:
        element_dir = database/element
        require element_dir/element.wf exists
        record = tomllib.load(element_dir/element.fit.toml)
                                   # absent: refused, by name
        passed = record["fit"]["passed"] is True
        if not passed and not allow_failed:
            refuse: "<database>: the fit of <element> did not
                    pass its tolerance; fit it again or allow it
                    with --allow-failed-fit"
        fit_info[...] = (passed, record["fit"]["date"],
                         record["fit"]["fitter_version"])
    also, for each system: every tagged element (lower-cased)
    is among the skeleton's elements, else refused
    Every refusal is collected and all are reported together,
    before anything is prepared or submitted.
```

```
function build_units(plan, systems, workspace)
        -> list of CalcUnit, the facts kept for the results, and
           the structure file of each system:
    commit = git_sha()
    for (solid, manifest_dir) in systems:
        # A structure named by a file is read where it lies.  One
        #   fetched from the database goes into the SHARED pool of
        #   the curation tree, the same one the producer of the
        #   potential database uses, so that a structure either
        #   program has fetched is not fetched again by the other.
        if solid.cod_id is not None:
            pool = shared_structure_pool()
        else:
            pool = None                  # not used for a file
        skl = materialize_structure(solid, manifest_dir,
                  pdb_root = workspace,  # unused: cache_dir given
                  cache_dir = pool)
        tags = solid.basis_development
        if "elemental" in tags.chemical_setting:
            scales = plan.volume_scales
        else:
            scales = [1.0]
        for scale in scales:
            tag = "vol-" + ("%.3f" % scale) with "." -> "p"
            if scale == 1.0:  run_skl = skl      # untouched file
            else:
                run_skl = workspace/"structures"/
                          (solid.reference_id + "-" + tag + ".skl")
                scaled_skeleton(skl, scale, run_skl)
            for (basis_name, database) in plan.bases:
                options = make_run_options(solid)
                options["kpd"]            = kpoint_spec["density"]
                options["basisdb"]        = database
                options["no_fingerprint"] = True
                options["verboseness"]    = RUN_VERBOSENESS
                if plan.time_limit_seconds is not None:
                    options["time_limit"] = plan.time_limit_seconds
                unit = CalcUnit(
                    id        = solid.reference_id,
                    structure = run_skl,
                    options   = options,
                    calc      = ("basis-" + basis_name, tag),
                    kind      = "basis_development",
                    key_fields = KeyFields(
                        scalars = {"scf_basis": options["scf_basis"],
                                   "verboseness": RUN_VERBOSENESS},
                        files = [KeyFile(path, source=run_skl)
                                 for path in KEY_FILE_PATHS]),
                    record    = {"imago_commit": commit,
                                 "basis": basis_name,
                                 "volume_scale": scale})
```

- The key files' sources are provisional, as the producer's are;
  `prepare_units` points each at the copy it builds.
- `time_limit` is not in the identity (DESIGN 22.8): a larger
  limit must not repeat the runs that finished, and a run that
  did not finish is launched again in any case.
- `basisdb` is not in the identity by name. The basis reaches
  the identity through the bytes of `inputs/imago.dat`, so two
  directories holding the same basis are one calculation and one
  directory whose basis was fitted again is a new one.
- **Where structures are kept** (changed 2026-12-06; the first
  coding kept everything under the workspace). Two kinds of file,
  two places:
  - A structure fetched from the database, and the skeleton made
    from it, go to the shared pool
    `$IMAGO_DATA/curation/structures/`, named by `reference_id`.
    This is the directory `structure_cache_dir` gives the
    producer (ARCHITECTURE 8.1). The potential database and the
    basis work collect structures, write a manifest and run, and
    a structure common to both is fetched and converted once.
  - A volume-scaled copy belongs to one plan and stays in
    `<workspace>/structures/`.

  ```
  function shared_structure_pool() -> str:
      if environment IMAGO_DATA is unset or empty:
          refuse: "a structure must be fetched and $IMAGO_DATA is
                   not set, so the shared pool cannot be found"
      return $IMAGO_DATA/"curation"/"structures"
  ```

  It is asked for only when a system is to be fetched, so a plan
  whose structures are all files needs no `$IMAGO_DATA` here.
  `materialize_structure` is given the pool as `cache_dir`; its
  `pdb_root` argument serves only to find a default when
  `cache_dir` is absent, and is not used.

  Seam: `materialize_structure` creates the directory and
  returns `<reference_id>-<cell>.skl` (the cell choice, full or
  primitive, is part of the name). When that file exists it is
  reused; otherwise `<reference_id>.cif` is fetched, unless it
  is there already, with `cod_fish.fetch_cif(cod_id,
  cod_revision)`, and converted (read 2026-12-06). The pool is
  keyed by `reference_id` and cell, so two manifests that give one
  `reference_id` to two different database entries would share a
  file wrongly. `cod_fish pin` builds the `reference_id` from
  formula, space group and year, so two different entries of
  one phase reported in one year collide; the producer has the
  same exposure today.

### 48.8 Dispatch

```
function run_plan(plan, workspace, dispatch choices, force,
                  allow_failed, read_only) -> results:
    systems = select_systems(plan)
    units, facts, skeletons = build_units(plan, systems, workspace)
    fit_info = check_databases(plan, systems, skeletons,
                               allow_failed)
    copy the plan file to workspace/"plan.toml"
    flight = Flight(root=workspace, units=units,
                    parsl_config=<below>)
    if not read_only:
        parsl_config, choices = resolve_dispatch(dispatch_shape,
            partition, nodes, walltime, profile)
        flight.parsl_config = parsl_config
        prepare_units(flight, workspace)
        executor = make_executor(parsl_config)
        try:     dispatch(flight, executor=executor, force=force)
        finally: executor.close()
    rows = [read_run(unit_run_dir(flight, unit), unit, facts,
                     fit_info) for unit in units]
    refuse_if_report_missing(rows)
    write_results(workspace, plan, rows)
    return rows
```

`check_databases` runs after the structures exist, because it
needs their elements, and before `prepare_units`, which is the
first step that costs anything. `resolve_dispatch`,
`make_executor`, `dispatch` and `unit_run_dir` are kaleidoscope's
and are called as the producer calls them.

The runner never retries, changes a setting, or drops a unit
(DESIGN 22.5).

### 48.9 Reading one run

```
OUTCOMES = ("converged", "not_converged", "timed_out",
            "stopped", "not_run")
INTEGRAL_STAGES = ("Overlap Integrals",
                   "Kinetic Energy Integrals",
                   "Nuclear Potential Integrals",
                   "Electronic Potential Integrals")

function read_run(run_dir, unit, facts, fit_info) -> row:
    row = identity (reference_id, basis, volume_scale, run_dir),
          the resolved settings, the fit facts of every element
    result = tomllib.load(run_dir/"result.toml"), or None
    if result is None:           row.outcome = "not_run"; return
    row.outcome = {"converged": "converged",
                   "not_converged": "not_converged",
                   "timed_out": "timed_out",
                   "failed": "stopped"}[result.status]
                  # any other status: "stopped"
    row.total_energy, row.iterations, row.run_seconds,
        row.message = from result (each may be absent)
    out_path = result.outputs.out if present,
               else run_dir/"intermediate"/"fort.20" if it exists,
               else None
    if out_path: read_engine_output(out_path, row)
    if row.outcome == "stopped":
        row.engine_message = the first line, searched in out_path
            and then in run_dir/"runtime", that contains
            "is not positive definite";  else row.message

function read_engine_output(path, row):
    one pass over the lines:
    - the FIRST line beginning
      " Overlap matrix conditioning (valence dimension":
      row.valence_dimension = the integer before ")"
    - the FIRST line beginning "   worst k-point":
      words = line.split();  row.worst_rcond_kpoint = int(words[2])
      row.worst_rcond = float(words[4])
    - any line beginning " WARNING" within the 12 lines after
      that one, before the next line of asterisks:
      row.rcond_warning = True         (default False)
    - a line of the form  <asterisks> <two spaces> TITLE <two
      spaces> <asterisks>:  row.last_stage = TITLE
    - the line beginning " Run timing:" opens the table. Each
      later line until the one beginning " run " is
      NAME (columns 2 to 41), calls, wall seconds, ...:
      row.stage_seconds[NAME.strip()] = wall seconds
      (the "all stages" line is skipped)
    if the table was found:
        row.integral_seconds = sum of stage_seconds over
                               INTEGRAL_STAGES that are present
        row.last_stage = None       # the run reached its end
```

The first report is the one of iteration 1 of the first solver
pass, which is the one PSEUDOCODE 47.6 prints; a later pass of a
post-SCF step would print another and is not wanted here.

```
function refuse_if_report_missing(rows):
    for a row whose outcome is converged or not_converged:
        if row.worst_rcond is None:
            raise: "<run_dir>: the engine printed no overlap
                   conditioning report. The installed engine is
                   older than the report (PSEUDOCODE 47); update
                   the flavor and run again with --force."
```

A run that stopped or ran out of time may honestly have no
report and is not refused.

### 48.10 The result files

`workspace/results.toml`:

```
results_version = 1
plan            = "<name>"
written         = "<ISO date and time>"
imago_commit    = "<sha>"

[[run]]
reference_id       = "si_diamond"
basis              = "s0p20"
volume_scale       = 1.0
outcome            = "converged"
total_energy       = -7.71348718          # omitted when unknown
iterations         = 5
valence_dimension  = 26
worst_rcond        = 9.9083e-05
worst_rcond_kpoint = 2
rcond_warning      = false
run_seconds        = 2.2
integral_seconds   = 1.2
last_stage         = "..."                # unfinished runs only
engine_message     = "..."                # stopped runs only
fit_passed         = true                 # false if ANY element's
                                          #   fit failed
run_dir            = "..."
[run.settings]
basis = "fb";  functional = "wigner";  kpoint_integration = "..."
kpoint_density = 60.0;  scf_threshold = 1e-06;  cell = "prim"
[run.stage_seconds]
"Overlap Integrals" = 0.0
...
[[run.fit]]
element = "si";  passed = true;  date = "...";  fitter_version = "..."
```

Written with kaleidoscope's `toml_line`, which leaves out a key
whose value is None. `workspace/results.txt` is one line for each
run, in the order of the units, with a header line:

```
system  basis  volume  outcome  energy  iter  valeDim  rcond
  k-point  integrals(s)  run(s)  note
```

`note` is `failed fit` when `fit_passed` is false, `rcond warning`
when the engine warned, the last stage for an unfinished run; a
missing number is printed as `-`. Nothing is judged.

### 48.11 Command line

```
basis_gen.py PLAN
    [--workspace DIR]      default: <directory of PLAN>/<name>
    [--dispatch S] [--partition P] [--nodes N]
    [--walltime T] [--profile NAME]
                           as build_initial_potentials.py takes
                           them, with the same defaults
    [--allow-failed-fit]   default: a failed fit is refused
    [--read-only]          default: runs are dispatched
    [--force]              default: finished runs are reused
```

`record_command()` is called from the `__main__` block. Every
default is stated in the help text. A refusal prints its message
and exits with status 1; a completed run of the runner exits 0
whatever the outcomes of the calculations were.

### 48.12 What is unproved

Each is settled by the test named, before the piece is done.

**As of 2026-12-06** (the runs are in
`jobs/claude/basis_tests/`): points 1, 2, 3, 5 and 6 are
settled as the section assumed. Point 4 is settled for a run with
no launcher (the serial flavor) and NOT TRIED under `mpirun` or
`srun`. One thing more is not tried: every live run was
dispatched with `--dispatch local` from inside one batch job, so
the two cluster shapes of kaleidoscope have not carried a unit of
this program. They need the changed `imago.py` installed where a
worker imports it; until it is, a worker would hand `time_limit`
and `verboseness` to `makeinput`, which refuses them.

1. **`inputs/imago.dat` holds the basis functions and nothing
   that differs between two builds of the same inputs** (no
   date, no absolute path). If it holds such a thing every unit
   misses the cache for ever. Test: build the same unit twice
   and compare the bytes; build with two bases and see them
   differ.
2. **`make_run_options` plus `kpd`, `basisdb`,
   `no_fingerprint`** are all accepted by
   `makeinput.build_run_dir`'s strict key check. Test: the
   prepare step on silicon.
3. **A stopped engine leaves `fort.20` in scratch** where the
   `intermediate` link points, and a later launch in the same run
   directory is not confused by it. Test: the time-limit run of
   48.13, launched twice.
4. **SIGTERM to the process group stops the engine under each
   launcher in use** (none, `mpirun`, `srun`). Test: by hand for
   the launcher of the flavor in use; the others recorded as not
   tried.
5. **The words of the `worst k-point` and `WARNING` lines** are
   as PSEUDOCODE 47.8 gives them. Test: `read_engine_output` on
   the stored output of `jobs/claude/overlap_cond/si_detail_v2`.
6. **The place a literal 2 is written in
   `build_initial_potentials.py`** (line 423) is a manifest and
   not another file with a version of its own. Read before
   editing.

### 48.13 Tests

`src/tests/test_curation_manifest.py` (added to):
a version 3 manifest with the table loads, and the four values
are on the solid; a version 2 manifest without it loads as
before; version 2 with the table, a missing key, an unlisted key,
each bad value, a wrong role and cost tier pairing, `molecule` with a
crystalline `system_type`, a repeated element: each refused, and
the message names rule 12; the relaxed reader returns the same
table; `format_manifest` then `load_manifest_v2` gives the table
back; `format_manifest` refuses the table at version 2; version 1
and version 4 are refused.

`src/tests/test_reference_libraries.py` (new): the moved
functions are importable from the two libraries and the producer
module no longer defines them; `materialize_structure` on a
`structure_path` solid; `make_run_options` on a resolved solid.
The existing producer tests pass unchanged apart from where they
import from.

`src/tests/test_imago_time_limit.py` (new), with a stand-in
engine (a shell script named by `$IMAGO_BIN` that sleeps):
`checked_time_limit` and `checked_verboseness` accept and refuse;
a run over its limit returns TIMED_OUT within the limit plus the
grace, the stand-in and a child it started are both gone, the
lock is released and the runtime file says why; a run under its
limit is unaffected; the verboseness reaches the child's
environment and does not change the parent's; with neither
option the child's environment is the parent's.

`src/tests/test_makeinput_fitted_basis.py` (added to): a database
whose record says `passed = false` prepares the inputs and prints
the warning; one that passed prints none.

`src/tests/test_basis_gen.py` (new): `load_plan` accepts the
example and refuses each fault of 48.6; `parse_time_limit`;
selection by each key alone and together; a system with no
density refused; `skeleton_elements` and `scaled_skeleton` (the
volume of the written cell is the scale times the first, the
angles and every other line are unchanged); `check_databases`
(missing element, failed fit refused, failed fit allowed and
marked, tagged element not in the structure); `build_units`
(ids, calc tuples, options, identity, volumes only for
`elemental`); `read_engine_output` on the stored outputs of a
finished run, and on the same output cut off before the timing
table; `read_run` for each outcome from made-up run directories;
`refuse_if_report_missing`; the two result files from made-up
rows, and `results.toml` parses.

Live, under `jobs/claude/basis_tests/`, after the unit tests:

1. Silicon at its measured cell, two bases
   (`jobs/claude/overlap_cond/fitted_0.02` and one more modest),
   volumes 0.95, 1.0 and 1.05, dispatched to the scheduler. Six
   rows; energies and `rcond` agree with a run of the same inputs
   made by hand.
2. The same plan run again: nothing is launched, the table is
   the same.
3. A time limit shorter than the run: the row says `timed_out`
   and names the stage; run again with a longer limit, the row is
   filled and the other rows were not repeated.

Before the live runs, the cost of each is estimated from the runs
of AB13 and stated (the programmer's instruction of 2026-12-05).
