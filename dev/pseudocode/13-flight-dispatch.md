## 13. kaleidoscope Flight Dispatch (DESIGN 6.2)

The Parsl-based dispatcher that drives a *set* of Imago
calculations, per DESIGN 6.2.  It builds on §12: the
default wingbeat calls the §12 callable API and persists
its `ImagoResult`.  The pieces, helpers first then the
driver: the data model and `flight.toml` (13.1); the
wingbeat protocol and the Imago wingbeat (13.2); the
workspace paths, id rules, and `status.toml` (13.3); the
cache hit-test (13.4); the dispatch driver with
complete-and-report (13.5); and the report plus the
client-side harvest handoff (13.6).

The governing rule (VISION Principle 9): kaleidoscope is
domain-agnostic.  It dispatches, tracks, and caches; it
never interprets what a run computed.  The wingbeat's
`detail` string is recorded verbatim and never parsed;
all domain harvest is client-side (13.6).

### 13.1 Data model and flight.toml (DESIGN 6.2.1)

```
dataclass KeyFile:
    path   : str     # where the staged copy sits, RELATIVE to
                     #   the unit's directory.  Usually carries a
                     #   directory part -- the producer declares
                     #   `inputs/structure.dat` -- and the same
                     #   path is joined onto the prepare dir and
                     #   the run dir alike (13.4 / DESIGN 6.2.5)
    source : str     # the current input byte-compared against
                     #   that staged copy

dataclass KeyFields:
    scalars : dict   # verbatim-compared identity fields; for the
                     #   producer just {converg} (DESIGN 6.2.5).
                     #   The engine build is NOT among them: it is
                     #   recorded per run and never compared
    files   : list   # KeyFile entries to byte-compare (path +
                     #   source); naming both keeps the core from
                     #   guessing how inputs map onto staged files

dataclass CalcUnit:
    id          : str          # stable per-structure key
    calc        : tuple[str,...]  # per-axis directory
                               #   components (DESIGN
                               #   6.2.1); () = no second
                               #   level; one element per
                               #   varied sweep axis
    structure   : str          # path to an imago.skl
    prepared_dir: str | None   # per-unit staging dir the
                               #   driver's prepare step fills
                               #   with the built inputs
                               #   (structure.dat, imago.dat...):
                               #   the structure.dat KeyFile's
                               #   source points here for the
                               #   hit-test, and the wingbeat
                               #   commits it into the run dir on
                               #   a miss (DESIGN 6.2.5, Model A).
                               #   None until prepared.
    options     : dict         # makeinput options
    wingbeat    : str | None   # wingbeat name; None -> the
                               #   flight default
    kind        : str          # run role (DESIGN 6.2.9): a
                               #   short label the core stores
                               #   and round-trips but never
                               #   interprets.  Default
                               #   "convergence"; each
                               #   harvester reads only the
                               #   kinds it understands (e.g.
                               #   "fingerprint" for loen runs)
    key_fields  : KeyFields    # client-declared identity
    record      : dict         # free-form facts ABOUT the run
                               #   that are not inputs TO it --
                               #   the engine build identity is
                               #   the standing case.  Copied
                               #   verbatim into status.toml's
                               #   [record] at launch and never
                               #   compared, interpreted, or put
                               #   in the report (DESIGN 6.2.4/
                               #   6.2.5).  Default {}

dataclass Flight:
    root             : str     # workspace root directory
    units            : list    # list[CalcUnit]
    default_wingbeat : str     # wingbeat name for None units
    parsl_config     : object  # a Parsl Config (deployment)
    sweep            : SweepRecord | None  # varied/fixed axes
                               #   when built by the predict-
                               #   then-verify helper (DESIGN
                               #   6.2.8); None otherwise
    on_outcome       : callable | None  # per-unit callback
    metadata         : dict    # opaque per-key tables the
                               #   core round-trips verbatim
                               #   as [flight.<key>] and never
                               #   reads (Principle 9); 6.2.8/
                               #   6.2.9 stash the per-structure
                               #   predictions mapping here

dataclass SweepRecord:
    varied_axes : tuple[str,...]  # axis names, in the order
                               #   they appear at each level
                               #   of CalcUnit.calc
    fixed_axes  : dict         # axis -> value for axes held
                               #   constant across the flight
```

```
function serialize_flight(flight):
    # Write flight.toml: the authoritative record of
    # WHAT was asked for, separate from each run's
    # status.toml record of WHAT HAPPENED (13.3).  A resume
    # (13.5) reads the units back from here.  The optional
    # [flight.sweep] block is emitted only when the
    # flight was built by the predict-then-verify helper
    # (DESIGN 6.2.1/6.2.8); each unit's calc tuple serializes
    # as a TOML array of directory-component strings.
    record = { root = flight.root,
               default_wingbeat = flight.default_wingbeat,
               units = [ as_dict(u) for u in flight.units ] }
    if flight.sweep is not None:
        record["sweep"] = as_dict(flight.sweep)
    # Each metadata[key] becomes a verbatim [flight.<key>]
    # table; the core never reads the contents (Principle 9).
    # The 6.2.8/6.2.9 builder stashes the predictions mapping
    # this way, emitted as [flight.predictions.<id>] sub-tables.
    for key, table in flight.metadata.items():
        record[key] = table
    write_toml(join(flight.root, "flight.toml"), record)
```

### 13.2 Wingbeat protocol and ImagoWingbeat (DESIGN 6.2.2)

The wingbeat is the seam (Principle 8) between dispatch and
execution.  It returns a *domain-agnostic* outcome.

```
dataclass WingbeatOutcome:
    ok              : bool     # did the unit COMPLETE
                               #   (not "succeed
                               #   scientifically")
    detail          : str      # opaque string the wingbeat
                               #   chooses; recorded, never
                               #   interpreted by kaleido-
                               #   scope (e.g. "converged")
    runtime_seconds : float
    message         : str

protocol Wingbeat:
    function run(unit, wingbeat_dir) -> WingbeatOutcome
```

```
class ImagoWingbeat implements Wingbeat:
    function run(unit, wingbeat_dir):
        # Default wingbeat: drive the §12 API.  First make the run
        # dir hold runnable inputs (stage_inputs, below), then run
        # them with the unit's imago-side settings.  Those settings
        # (job / edge / scf_basis) are RUNTIME options NOT baked
        # into the staged imago.dat (DESIGN 6.2.10), so they must
        # be re-applied on EVERY launch.  The job type and the SCF
        # suppression live only in these settings, so if they are
        # dropped imago no longer sees the unit's `-loen -scf no`
        # request and falls back to its DEFAULT job, a ground-state
        # SCF.  (`-loen -scf no` never runs an SCF itself; the
        # unwanted SCF is purely the dropped-settings fallback --
        # the "SCF after loen" the seed run hit.)
        stage_inputs(unit, wingbeat_dir)
        imago_opts = { key : value
                       for key, value in unit.options.items()
                       if key in imago.OPTION_KEYS }
        settings = ScriptSettings.from_options(imago_opts)
        result = imago.run_prepared(
                     wingbeat_dir, settings = settings)

        # Persist the §12.1 ImagoResult for the client to
        # reload (13.6).  kaleidoscope never reads it; it is
        # the wingbeat -> client handoff, kept domain-side.
        #
        # One RECORDED fact rides along with the measured ones: the
        # build identity out of unit.record (DESIGN 6.2.4), written
        # as `imago_commit`.  A guidance entry's provenance reads it
        # here (15.7), which keeps that harvest on the three sources
        # it already has and off the core's status.toml.  The
        # engine's own word wins when it has one -- imago does not
        # report its build yet (TODO C84), and when it does this
        # `or` stops preferring the producer's belief without any
        # other change.
        fields = as_dict(result)
        if "imago_commit" not in fields:
            fields["imago_commit"] = unit.record.get(
                                         "imago_commit")
        write_toml(join(wingbeat_dir, "result.toml"), fields)

        # Map the Imago-native status onto the generic
        # outcome.  "Ran" covers CONVERGED / NOT_CONVERGED
        # / SKIPPED; only a hard FAILED is not-ok.  The
        # status name becomes the opaque detail string
        # (e.g. "converged", "not_converged", "skipped").
        ok = result.status in (CONVERGED, NOT_CONVERGED,
                               SKIPPED)
        return WingbeatOutcome(
            ok = ok,
            detail = lower(result.status.name),
            runtime_seconds = result.runtime_seconds,
            message = result.message)
```

```
function stage_inputs(unit, wingbeat_dir):
    # Ensure the run dir holds runnable inputs.  Three cases:
    #   - the driver's prepare step (11.4) already built them into
    #     unit.prepared_dir -> COMMIT that staged copy into the run
    #     dir (the Model-A producer path; DESIGN 6.2.5);
    #   - the run dir already holds a staged imago.dat -- a re-run
    #     of a dir a prior launch built -> nothing to do;
    #   - neither (a client that did not prepare) -> BUILD from the
    #     unit's structure and makeinput-side options.
    # Two buckets, not three (DESIGN 6.2.10): every key in
    # `options` is a real tool input, so what is not an imago key
    # is a makeinput dest and makeinput's strict unknown-key check
    # is once again a pure typo backstop.  Bookkeeping that reaches
    # neither tool rides on unit.record instead of being carried
    # here and dropped again.
    if unit.prepared_dir is not None:
        commit_prepared_inputs(unit.prepared_dir, wingbeat_dir)
    else if not is_prepared(wingbeat_dir):
        mk_opts = { k : v for k, v in unit.options.items()
                    if k not in imago.OPTION_KEYS }
        makeinput.build_run_dir(unit.structure, mk_opts,
                                wingbeat_dir)


function is_prepared(wingbeat_dir):
    # A run dir is 'prepared' when it already holds the primary
    # imago.dat (directly or under inputs/), so run_prepared can
    # run it as-is without a makeinput build.
    return exists(join(wingbeat_dir, "imago.dat")) \
        or exists(join(wingbeat_dir, "inputs", "imago.dat"))
```

```
function commit_prepared_inputs(prepared_dir, wingbeat_dir):
    # Hand the driver-staged inputs (structure.dat, imago.dat,
    # scfV, kp files -- DESIGN 6.2.5) to the run dir so
    # run_prepared finds them.  The staging area is transient
    # (the prepare pass, 11.4, rebuilds it each producer run),
    # so the commit reads from it and never writes back.
    #
    # TWO steps, and the first is the one that is easy to omit.
    # A commit lands on a run dir that MAY ALREADY HOLD a prior
    # calculation's files, and copying the new ones in is not by
    # itself enough to make the old ones stop being read.  Clear
    # first, then copy (DESIGN 6.2.5, "What a commit owes a
    # surviving run directory").
    clear_superseded_root_copies(prepared_dir, wingbeat_dir)

    # Copy every staged entry across, merging into whatever the
    # run dir already holds.  Directories are merged rather than
    # replaced, so the staged inputs/ refreshes the run dir's
    # inputs/ without discarding anything else parked there.
    make_dirs(wingbeat_dir, exist_ok = True)
    for name in list_entries(prepared_dir):
        source = join(prepared_dir, name)
        target = join(wingbeat_dir, name)
        if is_dir(source):
            copy_tree(source, target, merge = True)
        else:
            copy_file(source, target)


function clear_superseded_root_copies(prepared_dir, wingbeat_dir):
    # Remove the run dir's ROOT copy of every name this commit is
    # about to stage under inputs/.
    #
    # Why this exists.  makeinput writes only inputs/; it is
    # imago.py that copies each file up to the run-dir root, on
    # the first run and only when the root copy is absent, and
    # that thereafter reads the ROOT copy in preference to the
    # staged one (DESIGN 6.2.5).  The root copy is a cache of
    # inputs/ that nothing invalidates.  Without this step a
    # commit refreshes inputs/, the root copies keep the previous
    # calculation's contents, and the engine runs the OLD physics
    # while the key file, the run's summary, and the flight
    # report all describe the new.
    #
    # DELETE, do not overwrite.  Overwriting would require this
    # step to know which staged names get flattened to the root
    # and under what names -- knowledge that already lives in
    # imago.py, and that would drift the moment it lived twice.
    # An absent root copy is unambiguous: imago.py's own copy-up
    # refills it from the staged file, leaving exactly one writer
    # of the root copy and one source for its contents.
    #
    # The removal list is exactly the staged inputs/ names, which
    # is what keeps a prior run's OUTPUTS untouched.  A converged
    # potential (gs_scfV-*.dat) is an output name, absent from
    # inputs/, so it survives by construction rather than by a
    # carve-out -- and it should survive, being a starting point
    # every later SCF re-converges (DESIGN 6.2.5).  fort.* units,
    # the intermediate/ link and the logs are likewise not staged
    # names and are likewise left alone.  This is NOT "wipe the
    # run directory": 6.1's within-directory checkpointing and
    # the stored potential both depend on it surviving a commit.
    staged_inputs = join(prepared_dir, makeinput.INPUTS_DIR)
    if not is_dir(staged_inputs):
        return          # a staging dir with no inputs/ stages
                        #   no name whose root copy could be stale
    for name in list_files(staged_inputs):
        root_copy = join(wingbeat_dir, name)
        if is_file(root_copy):
            remove_file(root_copy)
    # Removing nothing is the normal first-run case (a clean run
    # dir has no root copies yet), so an empty pass is silent and
    # a missing file is never an error.
```

An ASE wingbeat (D12) and future adapters implement the
same protocol; the dispatch core (13.5) never changes
when one is added.  `commit_prepared_inputs` is
ImagoWingbeat's own step; another wingbeat stages its
inputs however its toolchain requires.  So is the clearing
it now does first: the root-copy precedence being undone
there is `imago.py`'s, so a wingbeat driving some other
toolchain has no such copies to clear and needs no
equivalent.

### 13.3 Workspace paths, ids, status.toml (DESIGN 6.2.4)

```
function unit_run_dir(flight, unit):
    base = join(flight.root, "wingbeats", unit.id)
    # The optional <calc> level(s) exist only when a
    # structure hosts more than one calculation.  calc is a
    # tuple of per-axis directory components (one level per
    # varied sweep axis, DESIGN 6.2.1), so splat it onto the
    # path; an empty tuple leaves the unit directly in base.
    return join(base, *unit.calc) if unit.calc else base
```

```
function validate_flight(flight):
    # Enforce the id/<calc> scheme of DESIGN 6.2.4 at build
    # time; abort (raise) on any violation, naming the
    # offenders -- a silent rewrite would break the cache
    # hit-test (13.4).
    seen = {}                       # id -> set of calc tuples
    for unit in flight.units:
        require_slug(unit.id)       # lowercased [a-z0-9_-]
        for component in unit.calc:  # each directory level
            require_slug(component)  #   is its own slug
        tag = unit.calc             # a tuple (possibly empty)
        # Derive a default <calc> when an id ends up hosting
        # multiple units but a unit gave no tag (DESIGN
        # 6.2.4): a one-element tuple holding
        # "<job_name>-<basis_scf>" for the Imago wingbeat.
        if tag == () and id_hosts_multiple(flight,
                                           unit.id):
            tag = (derive_calc_tag(unit),)
            unit.calc = tag
        require(unit.id not in seen
                or tag not in seen[unit.id],
            "duplicate run dir for id="
            + unit.id + " calc=" + str(tag))
        seen.setdefault(unit.id, set()).add(tag)
```

```
function require_slug(s):
    # Filesystem-safe and unique-friendly: lowercase,
    # [a-z0-9_-] only.  Reject anything else rather than
    # rewriting it.
    require(matches(s, "^[a-z0-9_-]+$"),
        "id/calc not a slug: " + s)
```

```
function write_status(wingbeat_dir, **fields):
    # One file per run dir, rewritten through the
    # lifecycle.  status is kaleidoscope-owned and generic;
    # convergence rides in `detail`, never in `status`.
    # Omit started_at/finished_at/runtime_seconds until
    # they exist; omit calc when it is the empty tuple.
    #
    # A [record] table already present in the file SURVIVES a
    # rewrite (DESIGN 6.2.4): the lifecycle rewrites the status
    # fields many times, but the record is stamped once at launch
    # and describes the run, so re-reading and carrying it forward
    # is what keeps it from being erased at the first transition.
    prior = read_status(wingbeat_dir)
    if prior is not None and "record" in prior \
            and "record" not in fields:
        fields["record"] = prior["record"]
    write_toml(join(wingbeat_dir, "status.toml"), fields)

function read_status(wingbeat_dir):
    p = join(wingbeat_dir, "status.toml")
    return read_toml(p) if exists(p) else None
```

The five `status` values are `queued`, `running`, `done`,
`failed`, `lost` -- the first four are the unit lifecycle
(`done` iff `WingbeatOutcome.ok`); `lost` is the
kaleidoscope-only category for a Parsl-side disappearance
where no `WingbeatOutcome` came back (13.5).

### 13.4 Cache hit-test (DESIGN 6.2.5)

Mechanism owned by kaleidoscope; the key *fields* are
supplied by the client on each `CalcUnit`.

```
function is_cache_hit(unit, wingbeat_dir):
    # Hit iff the dir exists, its recorded key still
    # matches the unit's current key, AND its status is
    # "done".  Anything else is a miss -> (re)launch.
    if not is_dir(wingbeat_dir):
        return False
    st = read_status(wingbeat_dir)
    if st is None or st["status"] != "done":
        return False
    return cache_key_matches(unit, wingbeat_dir)
```

```
function cache_key_matches(unit, wingbeat_dir):
    saved = read_toml(join(wingbeat_dir, "cache_key.toml"))
    if saved is None:
        return False
    # Scalar fields: verbatim field-by-field compare.
    if saved["scalars"] != unit.key_fields.scalars:
        return False
    # Each key file is checked TWICE, for two different things
    # (DESIGN 6.2.5).  No hashing anywhere -- a developer can diff
    # the files to see why a cache missed (DESIGN 6.2.5 / 5.7).
    #
    # files_byte_equal READS BOTH FILES, every call.  It must not
    # memoize on a stat signature: size and mtime are exactly what
    # a same-size in-place rewrite leaves unchanged, and mtime
    # resolution is coarse enough that two writes a few
    # microseconds apart routinely share one tick -- measured at
    # 169 of 200 on this filesystem.  A memoized comparison then
    # answers "equal" for files that differ, which is a false HIT:
    # the stored result is returned for a calculation whose inputs
    # have changed.  Python's `filecmp.cmp` memoizes exactly this
    # way, so an implementation built on it must clear that cache
    # before use (TODO D23).
    for key_file in unit.key_fields.files:

        # (1) IDENTITY.  Both sides at the SAME relative path,
        # which for the producer is under inputs/ -- the one
        # surface makeinput writes for every unit, whatever that
        # unit's job reads.  Declaring a name the run directory
        # carries only for some job kinds makes the other kinds
        # permanently uncacheable (TODO D23).
        #
        # BOTH sides are guarded, and a file that cannot be read
        # is a MISS rather than an error (DESIGN 6.2.5).  Either
        # may be absent -- a prepare directory reclaimed as
        # scratch, a structure cache that moved, a run directory
        # left half written by a job that died -- and all of those
        # mean the one thing: this unit's identity cannot be
        # established, so re-run it rather than trust it.  Raising
        # here would let a single unreadable file abort a campaign
        # that had already paid for hours of converged rungs.
        staged = join(wingbeat_dir, key_file.path)
        if not exists(staged) or not exists(key_file.source):
            return False
        if not files_byte_equal(key_file.source, staged):
            return False

        # (2) AGREEMENT.  The flattened root copy is the file
        # imago actually reads, so it must not say something the
        # key does not.  ABSENT is not a fault: it means this
        # unit's job does not read that file, and identity has
        # already been settled on inputs/.  PRESENT and
        # disagreeing means the engine would run inputs the key
        # does not describe -- miss, and re-run (DESIGN 6.2.5).
        #
        # A client declaring a bare name (no directory part)
        # lands root_copy on staged itself, so the compare is
        # self against self and the test is a no-op.  That is the
        # intended behaviour, not a case to special-case away.
        root_copy = join(wingbeat_dir, basename(key_file.path))
        if exists(root_copy):
            if not files_byte_equal(root_copy, staged):
                return False
    return True
```

```
function write_cache_key(wingbeat_dir, unit):
    # The identity snapshot, written on launch (13.5).  Only the
    # key-file PATHS are recorded (for inspection); the byte
    # compare reads the staged files themselves, not this list.
    # So changing what the declared paths are called does NOT
    # invalidate a stored unit -- nothing compares this array.
    write_toml(join(wingbeat_dir, "cache_key.toml"),
        { scalars = unit.key_fields.scalars,
          files   = [kf.path for kf in unit.key_fields.files] })
```

Each `KeyFile` names both halves the compare needs -- the
`source` (the current input) and the `path` (where the staged
copy sits, relative to the unit's directory) -- so the core
stays oblivious to how a client's inputs map onto staged files
(DESIGN 6.2.5).  The field is `path` rather than `name`
precisely because it routinely carries a directory part:
the producer declares `inputs/structure.dat` and
`inputs/kp-scf.dat`, and a reader who takes it for a bare
filename will put the compare back on the run-directory root,
which is the D23 defect.  For the producer, the driver's
prepare step (11.4, Phase 1b) points each KeyFile's `source`
at the copy it builds.

### 13.5 Dispatch driver (DESIGN 6.2.3)

One task per unit; per-future exception capture so a single
failure never aborts the flight (Principle 10).  Resuming a
flight is just re-running it: the hit-test skips the `done`
units and re-dispatches the rest -- unless the re-run switch
(`force`) is set, which bypasses the cache so every unit
re-launches (DESIGN 6.2.5).  Before any of that, the driver
prints its **reuse plan**.  The closing counts -- how many units
it will reuse, how many it will run -- always print, because that
is the decision being announced.  The per-unit lines behind them
(reuse or run, and on a reuse the finish time and recorded build
behind the result) are that count's evidence and print only under
`verbose`, per the reporting rule of DESIGN 5.7: the climb calls
`send_off` once per round (4e.5), so an unconditional line per
unit would refill the screen C131 cleared, on the very path it
cleared.  `force` is the ordinary way a re-run is asked for, and
`preview` prints the plan in full -- lines and counts, `verbose`
or not, since reading them one by one is what a preview is for --
and dispatches nothing.

The driver runs each unit through an *executor* -- the seam
that hides where the work actually lands.  A `LocalExecutor`
runs units in the current process (tests, a laptop, the
materialize pre-flight); a `ParslExecutor` dispatches them as
Parsl tasks onto whatever its `Config` describes (a laptop
thread pool, or a cluster).  When the caller pins no
executor, the driver builds one from the flight with
`make_executor` (below): a `ParslExecutor` if the flight carries
a `parsl_config` (13.7), else a `LocalExecutor`.  Both kinds of
future share one contract -- `result()`, which returns the
outcome or re-raises the worker's exception, and `done()`, true
once the result is ready -- so the gather logic below is
identical across them.  A cache hit yields an already-done future
too (`completed_future`), so hits and misses sit uniformly in the
outstanding set.

Dispatch is *two phases, and both are public* (DESIGN 6.2.3): a
`send_off` that launches a chosen set of units and returns one
future per unit without waiting, and a `collect` that resolves a
single future into its terminal status and report entry.  The
one-shot `dispatch` below is exactly `send_off` then `collect`
every future in unit order -- the convenience form, so every
existing caller is unchanged.  A control loop instead calls the
two directly: the climb (4e.5) sends the rungs it has decided,
then uses `collect_next` to take whichever rung lands first and
send that chain's successor at once, never waiting out a whole
batch.  `collect_next` is domain-ignorant -- it polls `done()`
and knows only futures, never k-points -- so the choice of what
to send next stays in the producer (Principle 12).

A client that runs *many* flights under one config builds the
executor ONCE and pins it to every call.  A Parsl `Config`'s
executor is single-use: constructing it starts one coordinator
and its pool of SLURM workers (13.7), and closing it tears them
down, so a second `dispatch()` handed the same config would try
to restart a spent pool.  The producer's climb is exactly this
-- a pre-flight batch and then a stream of rungs sent and
collected one at a time (DESIGN 3.12.5), all under one config --
so it builds one executor with `make_executor(config)`, passes it
to every `send_off`/`collect`, and closes it once after the last.
The whole run then shares one warm pool that grows and shrinks
with demand (DESIGN 6.2.11's pooled shape) instead of rebuilding
it per rung.

```
function reuse_plan(flight, units, force):
    # What the driver is ABOUT to do, decided from local files and
    # nothing else, and computed without touching a thing (DESIGN
    # 6.2.5).  This is what stands in for the automatic staleness
    # guard the cache key no longer applies: the build behind a
    # reused result is REPORTED, so a curator who has since fixed
    # that build can re-run on purpose, rather than SILENTLY
    # COMPARED, which would discard every stored result on every
    # rebuild.  Read-only, so `preview` and the real send share it.
    plan = []
    for unit in units:
        wingbeat_dir = unit_run_dir(flight, unit)
        if not force and is_cache_hit(unit, wingbeat_dir):   # 13.4
            prior = read_status(wingbeat_dir)
            plan.append((unit, "reuse", {
                "finished_at": prior.get("finished_at"),
                "record":      prior.get("record", {})}))
        else:
            # `force` is why it runs when a hit was available; the
            # plan says so rather than leaving the reader to guess.
            plan.append((unit, "run",
                {"reason": "forced" if force else "no usable result"}))
    return plan


function print_reuse_plan(plan, per_unit=False):
    # The counts are the decision and always print; the per-unit
    # lines are the evidence for them and are held back unless
    # asked for (DESIGN 5.7 / 6.2.5).  `per_unit` is true when the
    # module-level verbosity is on OR the caller is a preview,
    # whose entire purpose is those lines -- so the flag is passed
    # in rather than read here, keeping this a pure printer.
    #
    # On a reuse the line carries the facts a judgment would want:
    # when the result finished, and the build recorded behind it.
    if per_unit:
        for (unit, action, detail) in plan:
            print(unit.id, unit.calc, action, detail)
    print(count_of(plan, "reuse"), "to reuse,",
          count_of(plan, "run"), "to run")


function send_off(flight, units, executor, force):
    # Phase 1, made callable on its own: launch a chosen set of
    # units and return one future per unit WITHOUT waiting on any
    # of them (DESIGN 6.2.3).  `units` is what to launch now --
    # flight.units for a one-shot fan-out, one round of newly
    # decided rungs for the climb (4e.5).  The flight's WHOLE unit
    # list is (re)serialized, so flight.toml records every rung
    # asked for even as the climb's list grows (13.1).
    validate_flight(flight)            # 13.3
    makedirs(flight.root, exist_ok=True)
    serialize_flight(flight)           # 13.1
    # Announce before spending: counts always, the per-unit lines
    # only when the module-level verbosity switch is on (DESIGN
    # 5.7).  The plan is recomputed inside dispatch_unit below
    # rather than threaded through, because a hit-test is a few
    # local file reads and a stale plan would be worse than a
    # repeated one.
    print_reuse_plan(reuse_plan(flight, units, force),
                     per_unit = is_verbose())
    outstanding = []                   # list of (unit, future)
    for unit in units:
        outstanding.append(
            (unit, dispatch_unit(flight, unit, executor, force)))
    return outstanding
```

`is_verbose()` reads a module-level switch the driver's own
reporting helper owns, set once by whichever client is driving
(the producer's `main` sets it alongside its own, DESIGN 5.7).  It
is deliberately NOT a `send_off` argument: verbosity describes how
the process talks to its user, not how a flight dispatches, and
threading it would put a reporting concern into the signature of
every function between `main` and the printer -- the same
reasoning, and the same conclusion, as the producer's side of the
boundary.  Reporting is not domain knowledge, so owning a
verbosity switch costs kaleidoscope none of its ignorance about
k-points (Principle 9).

```
function collect(flight, unit, fut):
    # Phase 2 for ONE unit: resolve its future, write its terminal
    # status, build its report entry, and fire the stream hook
    # (DESIGN 6.2.3, 6.2.6).  Per-future exception capture so one
    # failure never propagates (Principle 10).  Public, so a
    # control loop can collect rungs one at a time.
    wingbeat_dir = unit_run_dir(flight, unit)
    try:
        fut.result()       # re-raises any worker exception
    except ParslTaskLost:
        # No WingbeatOutcome ever came back: cluster-side loss.
        write_status(wingbeat_dir, id=unit.id, calc=unit.calc,
            status="lost", finished_at=now(),
            message="cluster-side loss")
    except Exception as e:
        # App raised on the worker but the failure returned:
        # status.toml may already say running; force failed.
        write_status(wingbeat_dir, id=unit.id, calc=unit.calc,
            status="failed", finished_at=now(),
            message=str(e))
    # In every case status.toml is now terminal; build the report
    # entry from it (single source of truth), then stream it in
    # LANDING order (not unit order) so a control-loop consumer
    # sees each rung the moment it is collected.
    entry = report_entry_from_status(unit, wingbeat_dir)
    if flight.on_outcome is not None:
        flight.on_outcome(entry)
    return entry
```

```
function collect_next(flight, outstanding):
    # Wait for WHICHEVER outstanding rung lands first, collect it,
    # and return it with the shrunken outstanding list (DESIGN
    # 6.2.3).  Domain-ignorant: it polls done() and knows only
    # futures, never k-points, so the climb's decision of what to
    # send next stays in the producer (Principle 12).  A cache hit
    # is an already-done future, so it is returned first, no wait.
    loop forever:
        for (index, (unit, fut)) in enumerate(outstanding):
            if fut.done():
                entry = collect(flight, unit, fut)
                remaining = outstanding with index dropped
                return (unit, entry, remaining)
        sleep(POLL_INTERVAL)   # nothing ready yet; brief pause
```

```
function dispatch(flight, executor=None, force=False,
                  preview=False):
    # The one-shot convenience form: send every unit off, then
    # collect them all in unit order (DESIGN 6.2.3).  Behaviour is
    # identical to the pre-split driver, so every existing caller
    # is unchanged; the climb (4e.5) uses send_off + collect_next
    # directly instead.  We tear the executor down at the end only
    # if we built it here (a caller-supplied executor is the
    # caller's to close).
    #
    # `preview` prints the plan and stops -- no executor is even
    # built, so the decision to spend can be made BEFORE a flight
    # starts rather than watched going past during it (DESIGN
    # 6.2.5).  Here the per-unit lines print whether or not
    # verbosity is on: a preview that showed only the counts would
    # answer nothing the caller could not already guess.  It
    # returns an empty report, not a partial one: no unit ran, so
    # there is nothing to report on.
    if preview:
        print_reuse_plan(reuse_plan(flight, flight.units, force),
                         per_unit = True)
        return FlightReport(entries = [])
    owns_executor = (executor is None)
    if executor is None:
        executor = make_executor(flight.parsl_config)  # below
    try:
        outstanding = send_off(flight, flight.units,
                               executor, force)
        # Collect in send order, which is unit order; on_outcome
        # fires inside collect, once per entry.
        entries = [collect(flight, unit, fut)
                   for (unit, fut) in outstanding]
    finally:
        if owns_executor:
            executor.close()      # tear down Parsl if we built it
    return FlightReport(entries = entries)
```

```
function make_executor(parsl_config):
    # The one seam that turns a resolved config into a live
    # executor, shared so the choice lives in exactly one place.
    # A cluster config -> a ParslExecutor (constructing it loads
    # one coordinator and its SLURM worker pool, 13.7); the local
    # opt-out (config None) -> an in-process LocalExecutor.  A
    # client that dispatches many flights under one config calls
    # this ONCE and pins the result to every dispatch (the
    # producer's climb, 11.4), so the whole run shares one pool; a
    # one-shot flight lets dispatch build and close its own.
    if parsl_config is not None:
        return ParslExecutor(parsl_config)      # 13.7
    return LocalExecutor()
```

```
function dispatch_unit(flight, unit, executor, force):
    wingbeat_dir = unit_run_dir(flight, unit)
    # The re-run switch bypasses the run-reuse cache: with force
    # set, even a still-valid `done` unit re-launches.  force is
    # a driver-level instruction about the cache (DESIGN 6.2.5),
    # independent of which executor runs the unit -- so it rides
    # here, not on a worker.
    if not force and is_cache_hit(unit, wingbeat_dir):   # 13.4
        # Hit: no task submitted.  Return an already-done future
        # (done() true, result() a no-op) so the hit sits in the
        # outstanding set exactly like a miss; collect reads the
        # entry back from the existing status.toml.
        return completed_future()
    # Miss: prepare the dir, snapshot the key, mark queued,
    # and hand the unit to the executor.  The unit's `record`
    # is stamped here, once, alongside the key snapshot: the key
    # holds what is COMPARED, the record holds what is only ever
    # read by a person (DESIGN 6.2.4/6.2.5).  It is written on the
    # miss only, so a later hit leaves it describing the run that
    # produced the stored result, not the flight that reused it.
    makedirs(wingbeat_dir, exist_ok=True)
    write_cache_key(wingbeat_dir, unit)          # 13.4
    write_status(wingbeat_dir, id=unit.id, calc=unit.calc,
        status="queued",
        wingbeat=(unit.wingbeat or flight.default_wingbeat),
        submitted_at=now(),
        record=unit.record)
    return executor.submit_unit(
        unit, wingbeat_dir, flight.default_wingbeat)
```

```
function execute_wingbeat_task(unit, wingbeat_dir, default_wingbeat):
    # The unit of work both executors run: LocalExecutor calls it
    # in process, ParslExecutor wraps it as a Parsl task.  It
    # takes default_wingbeat (not the whole flight, which need not
    # travel to a worker).  Returns the WingbeatOutcome; raising
    # here surfaces to collect as a worker-side failure.
    write_status(wingbeat_dir, id=unit.id, calc=unit.calc,
        status="running", started_at=now())
    wingbeat = resolve_wingbeat(unit, default_wingbeat)  # ->Wingbeat
    outcome = wingbeat.run(unit, wingbeat_dir)         # 13.2
    write_status(wingbeat_dir, id=unit.id, calc=unit.calc,
        status=("done" if outcome.ok else "failed"),
        detail=outcome.detail,
        finished_at=now(),
        runtime_seconds=outcome.runtime_seconds,
        message=outcome.message)
    return outcome
```

### 13.6 Report and client-side harvest (DESIGN 6.2.6)

```
dataclass ReportEntry:
    id, calc, status, detail, wingbeat_dir,
    runtime_seconds, message

dataclass FlightReport:
    entries : list      # list[ReportEntry]

function report_entry_from_status(unit, wingbeat_dir):
    st = read_status(wingbeat_dir)
    return ReportEntry(
        id=unit.id, calc=unit.calc,
        status=st["status"], detail=st.get("detail"),
        wingbeat_dir=wingbeat_dir,
        runtime_seconds=st.get("runtime_seconds"),
        message=st.get("message"))
```

Harvest is *not* kaleidoscope's job (Principle 9).  The
handoff is the run directory: the wingbeat persisted its
native `result.toml` there (13.2), so the client walks the
report and reads what it needs from the dirs it deems
acceptable.  The C48 producer's harvest, which lives in
`build_initial_potentials.py` and is shown here only to
fix the contract:

```
# CLIENT side (build_initial_potentials.py), NOT
# kaleidoscope.  This is the precise C48.3 shape.
function harvest_converged_potentials(report, manifest):
    for entry in report.entries:
        # Keep only scientifically acceptable units; the
        # client owns this judgment, not kaleidoscope.
        if entry.detail != "converged":
            continue                 # skip, recorded in report
        result = read_toml(
            join(entry.wingbeat_dir, "result.toml"))   # §12.1
        scfV_path = result["outputs"]["scfV"]
        # The converged scfV output lists every potential
        # type (NUM_TYPES + per-type blocks under a
        # TOTAL__OR__SPIN_UP channel; the producer runs
        # non-spin, so that channel is the total potential).
        # Select the harvested site's type block and take each
        # term's coefficient and alpha (columns 1-2) together
        # (DESIGN 5.7 / ARCHITECTURE 9.7).
        coeffs, alphas = read_scfV_type_block(
            scfV_path, site_type(entry))
        store_potential_entry(entry, coeffs, alphas)
```

This closes the loop with §12 and with the producer: the
flight runs and tracks the batch and owns the cache;
the client declares the units and the key, then harvests
converged potentials from the run directories the report
points at.

### 13.7 Cluster dispatch configuration (DESIGN 6.2.11)

The generator turns (site facts + per-run choices) into the
`flight.parsl_config` the driver (13.5) loads.  It lives in
kaleidoscope so every client shares one copy.  The
command-line default is `slurm-pooled`, taken from the site's
`default_topology` (not hardcoded on the flag): the producer
and the seed are *meant* to reach the scheduler, so on a
cluster they do so with no flags, and a run with no settings
file present is a configuration error rather than a quiet
local fall-back (DESIGN 6.2.11, decision 2).  `local` is the deliberate
opt-out -- it builds no `Config` (returns None), needs no
settings file, and the driver (13.5) runs it under a
`LocalExecutor` in process.  The test suite, a laptop, and the
materialize pre-flight all request `local` explicitly, so they
neither read a settings file nor touch the scheduler.

Three layers feed it: the per-site resource-control file
(stable facts), the per-run choices (CLI flags), and -- the
deferred third -- the per-unit size, which is one uniform
slice for now (DESIGN 6.2.11, decision 3).  TODO C81 layers
predictive per-unit sizing on top later without disturbing
this code.

```
# Layer 1: the tiered per-site resource-control file.  A tiny
# required core; every other key is optional and falls back to
# the default shown.  Same *rc.py convention as the other
# resource-control files -- PURE DATA: a module returning one
# dict, nothing more.  The two required fields ship as None (a
# REQUIRED comment marks them); load_site_config refuses an
# unfilled one.  cluster_probe.py generates a filled starter.
#
# Most of the file is cluster FACT (queues, account, per-node
# capacity, environment bring-up), true no matter what runs.  The
# rest sizes a job, and there are exactly three job CLASSES: a
# worker (one calculation, the per-worker keys), an orchestrator
# (a driver that prepares units and fans them out), and an md job
# (an external MD program run as many MPI ranks on one node) --
# the last two as the grouped blocks at the end.  The file grows
# by job class, never by builder (ARCHITECTURE 9.4).
function clusterrc.parameters_and_defaults():
    return {
        # --- Required core (enough to dispatch at all) ---
        "partitions"        : None,      # REQUIRED list; [0]=default
        "worker_init"       : None,      # REQUIRED shell bring-up
        "account"           : None,      # set where required
        # --- Performance tuning (optional) ---
        "cores_per_node"    : None,      # None -> 1 worker/node
        "workers_per_node"  : None,      # None -> derive below
        "cores_per_worker"  : 1,         # serial imago today
        "nodes"             : 1,
        "walltime"          : "01:00:00",
        "default_topology"  : "slurm-pooled",
        "max_blocks"        : 1,         # pooled growth cap
        # Two DISTINCT memory concepts, deliberately not merged.
        #   memory_per_node is a node's physical capacity, in
        #   MEGABYTES -- a ceiling held for future packing and
        #   estimation checks, never spent as a request.
        #   memory_per_worker is what ONE calculation needs, in
        #   GIGABYTES -- the figure scheduler_options turns into a
        #   request.  None on either means "let the scheduler
        #   apply its own default" (DESIGN 6.2.11).
        "memory_per_node"   : None,
        "memory_per_worker" : 10,
        # --- Advanced / forward-looking (power users) ---
        "launcher"          : "single",  # MPI/GPU seam later
        "ranks_per_worker"  : 1,         # OpenMP/MPI balance:
        "threads_per_rank"  : 1,         #   product = cores held
        "binding"           : None,      # core/socket/NUMA pin
        "omp_places"        : None,      # finer thread placement
        "omp_proc_bind"     : None,
        "gpus_per_node"     : 0,
        "queue_overrides"   : {},        # per-queue key tweaks
        "profiles"          : {},        # named site profiles
        "extra_scheduler_options" : [],  # raw passthrough
        # --- The orchestrator job class (DESIGN 6.2.11) ---
        # The resources the DRIVER process asks for when it is
        #   wrapped in its own batch job.  ONE default shape shared
        #   by every orchestrator, overridden key by key per run
        #   via --orchestrator-{cores,memory,walltime}
        #   (resolve_orchestrator, below).  Under a fan-out
        #   dispatch the driver only prepares units and submits
        #   them, so it is modest; under --dispatch local it runs
        #   the SCFs in process, and that run raises the shape on
        #   the command line rather than editing this file.
        "orchestrator" : {
            "cores"    : 2,
            "memory"   : "8G",
            "walltime" : "24:00:00",     # outlast the flight
        },
        # --- The md job class (DESIGN 6.2.11) ---
        # An external molecular-dynamics program (LAMMPS today)
        #   run under MPI: many ranks filling ONE node, so it is
        #   sized by rank count rather than by the cores-per-task
        #   an orchestrator asks for.  `ranks` None falls back to
        #   cores_per_node, and where the site recorded neither,
        #   to a single rank -- visibly wrong to whoever opens the
        #   generated file, which is the intent.
        #
        # `init` is this class's OWN bring-up: worker_init starts
        #   imago, which an external program neither needs nor is
        #   served by, and holding the two apart is what keeps
        #   that program's install location out of src/ entirely.
        #   It ships blank and REQUIRED, as worker_init does: the
        #   sizing keys above merely size a job, whereas an absent
        #   bring-up leaves nothing on the path to run at all.
        #   But it is deliberately NOT checked by _require_core --
        #   that check guards every dispatch, and a site that
        #   flies calculations and never condenses must not be
        #   refused a flight over a setting no flight reads.  The
        #   md generator enforces it instead (build_md_sbatch).
        "md" : {
            "ranks"    : None,           # None -> cores_per_node
            "walltime" : "01:00:00",
            "memory"   : None,           # None -> no --mem
            "init"     : None,           # REQUIRED shell bring-up
        },
    }
```

```
function merge_settings(base, overlay):
    # The ONE merge every overlay uses -- profile, queue, and the
    # per-run flags alike (DESIGN 6.2.11, decision 1).  Per key, and
    # one level down: when a setting is itself a BLOCK of settings
    # (`orchestrator` and `md`), the overlay names only the keys it
    # means to change and the rest keep the value the layer beneath
    # gave them.
    #
    # Replacing the whole block instead would silently discard facts
    # the curator never mentioned -- "the driver needs 2G on the
    # debug queue" would also drop its cores and walltime, and they
    # would reappear as plausible-looking fallbacks rather than as
    # an error.  A block holds plain values, never further blocks,
    # so one level is the whole of the descent.  The md block's
    # `init` keeps that intact: a list of shell lines is a value,
    # exactly as top-level worker_init is, not a nested block.
    result = copy(base)
    for key, value in overlay.items():
        if is_block(base.get(key)) and is_block(value):
            result[key] = merge(base[key], value)   # one level
        else:
            result[key] = value
    return result


function load_site_config(profile=None, partition=None):
    # Reading the settings file and overlaying it are ONE
    #   operation (DESIGN 6.2.11, decision 1).  The loader takes
    #   the queue so it can apply the queue overlay itself; there
    #   is deliberately no way to obtain un-overlaid settings, so
    #   no reader can forget to overlay and end up with the
    #   cluster-wide walltime where a queue's cap belongs.
    #
    # Resolve clusterrc.py by precedence: the working directory
    #   first (a per-run override), then $IMAGO_RC (the global
    #   default).  cluster_probe.py uses the same order.
    site = clusterrc.parameters_and_defaults()
    # Overlay 1: a named profile (advanced tier), so a user with
    # several clusters selects one by name.
    if profile is not None:
        site = merge_settings(site, site["profiles"][profile])
    # The required core must be present; everything else has a
    # default.  A gap here is a config error raised up front,
    # never a crash mid-flight (the strict-contract discipline
    # the producer already follows, DESIGN 6.3.1).  It is checked
    # BEFORE the queue overlay because picking the default queue
    # reads `partitions`.
    require_core(site)               # partitions, worker_init
    # Overlay 2: the selected queue.  The queue is a per-run
    # choice, defaulting to the first entry of the (now
    # profile-overlaid) partitions list.
    queue = partition or site["partitions"][0]
    site = apply_queue_overrides(site, queue)
    # An override may set worker_init, so re-check the core it
    # could have emptied.  (It may not set partitions.)
    require_core(site)
    return site
```

The queue overlay itself (DESIGN 6.2.11, decision 1).  It is
called only from the loader above; it is kept a named step so
its two guards can be read -- and tested -- on their own.

```
function apply_queue_overrides(site, partition):
    # Overlay ONLY the selected queue's settings.  A file may
    # carry overrides for every queue on the cluster; the ones
    # this run does not use are simply not applied.
    override = site["queue_overrides"].get(partition)
    if override is None:
        return site

    for key in override:
        # A key naming no known setting is a TYPO, and a silently
        # ignored typo in a resource request is exactly what this
        # file exists to prevent.  Refuse it up front.
        if key not in site:
            raise ConfigError(
                "queue override for " + partition +
                " names unknown setting " + key)
        # partitions / profiles choose WHICH overlay applies, so an
        # overlay that rewrote them would refer to itself.
        if key in ("partitions", "profiles"):
            raise ConfigError(
                "queue override may not set " + key)
        # The guard descends one level, exactly as far as the merge
        # below does, so the merge cannot reach a place the guard
        # cannot see.  A typo INSIDE a block is the quieter fault:
        # it leaves the real key standing at its old value beside
        # the stray one, so the run uses the number the curator
        # meant to change and nothing says otherwise ("rank" for
        # "ranks" runs the job at the site's width).
        if is_block(site[key]) and is_block(override[key]):
            for inner in override[key]:
                if inner not in site[key]:
                    raise ConfigError(
                        "queue override for " + partition +
                        " names unknown setting " + key +
                        "." + inner)

    # Per key, one level down: a queue that names only the driver's
    # memory keeps the site's driver cores and walltime.
    return merge_settings(site, override)
```

```
# Layer 2: per-run choices.  Each CLI flag defaults from the
# site file -- the dispatch shape from default_topology
# (slurm-pooled) -- so a fully configured site needs no flags
# at all.  The flag surface is --dispatch {local, slurm-pooled,
# slurm-per-job}, --partition, --nodes, --walltime.  This runs
# only for a cluster shape; the local opt-out skips it (13.7
# run_flight short-circuits before load_site_config).  These four
# size the WORKER job class; the orchestrator's own shape is
# resolved separately below.
function resolve_choices(site, cli):
    return {
        "dispatch"  : cli.dispatch  or site["default_topology"],
        "partition" : cli.partition or site["partitions"][0],
        "nodes"     : cli.nodes     or site["nodes"],
        "walltime"  : cli.walltime  or site["walltime"],
    }
```

The orchestrator's shape resolves on its own, because it sizes a
different job class (a driver, not a calculation) and the two
must not be conflated (DESIGN 6.2.11).  This is what makes the
single site-default block *bounded*: a second orchestrator with
different needs overrides the shape for its run rather than
earning a second block in the settings file (ARCHITECTURE 9.4).

```
# Layer 2b: the driver's own per-run shape.  The flag surface is
# --orchestrator-cores, --orchestrator-memory,
# --orchestrator-walltime (DESIGN 6.2.11, decision 2).  An
# explicit flag wins over the site's orchestrator block, KEY BY
# KEY: overriding the memory must leave the site's cores and
# walltime standing, which a whole-block replacement would
# silently discard.  A key nobody sets stays absent, and
# build_orchestrator_sbatch decides what an absent key means --
# cores and memory simply go unrequested, while walltime falls
# back once more, to the run's resolved --walltime, so a driver
# job always carries a time limit.
#
# NOTE the worker flags do NOT reach here: --walltime and --nodes
# size the WORKER class.  A curator shortening --walltime is
# speaking about the calculations, not about the process that
# submits them.
function resolve_orchestrator(site, cli):
    shape = copy(site["orchestrator"])      # may be {} at a site
    for key in ("cores", "memory", "walltime"):
        flag = getattr(cli, "orchestrator_" + key, None)
        if flag is not None:
            shape[key] = flag
    return shape
```

```
function build_dispatch_config(site, choices):
    # Local: no Parsl Config at all.  The driver runs the flight
    # in process (13.5), one unit at a time, exactly as before.
    if choices["dispatch"] == "local":
        return None
    if choices["dispatch"] == "slurm-pooled":
        return build_pooled_config(site, choices)
    if choices["dispatch"] == "slurm-per-job":
        return build_per_job_config(site, choices)
    raise ConfigError("unknown dispatch " + choices["dispatch"])
```

Both cluster shapes are the *same* SlurmProvider wiring with
different block geometry, so one helper turns site facts plus
per-run choices into the provider and the two builders only
differ in how blocks map to units.

```
function slurm_provider(site, choices, nodes_per_block,
                        init_blocks, min_blocks, max_blocks,
                        workers_per_block = 1):
    # Guard the deferred parallel seam first: refuse any parallel
    # knob set away from its serial default (see _require_serial_only).
    _require_serial_only(site)
    # worker_init is the site's bring-up script, so a worker can
    # find imago; account/partition/walltime come from the resolved
    # choices; the memory, core, and GPU knobs ride along as raw
    # scheduler directives (scheduler_options).  workers_per_block is
    # how many calculations share a node, so the per-node memory and
    # core requests both scale with it.
    #
    # exclusive is stated, not defaulted.  The provider's own default
    # claims the whole node, which would undo the slice the request
    # just asked for (DESIGN 6.2.11): a one-core block would hold
    # every core on the node, and sibling blocks would each queue for
    # a node of their own rather than sharing one.  scheduler_options
    # names the cores that this then leaves us, so the two belong
    # together -- neither is correct without the other.
    return SlurmProvider(
        partition         = choices["partition"],
        account           = site["account"],
        walltime          = choices["walltime"],
        nodes_per_block   = nodes_per_block,
        init_blocks       = init_blocks,
        min_blocks        = min_blocks,
        max_blocks        = max_blocks,
        worker_init       = join_lines(site["worker_init"]),
        launcher          = make_launcher(site),
        exclusive         = false,
        scheduler_options = scheduler_options(
                                site, workers_per_block))
```

```
function build_pooled_config(site, choices):
    # One (optionally auto-scaled) allocation; many units stream
    # through its workers.  Size the block by the per-run nodes
    # and the site's per-node worker packing.  max_blocks lets
    # the pool grow when work backs up.  The SAME packed-worker
    # count caps the executor and scales the memory request.
    packed_workers = workers_per_node(site)
    provider = slurm_provider(site, choices,
        nodes_per_block = choices["nodes"],
        init_blocks = 1, min_blocks = 1,
        max_blocks  = site["max_blocks"],
        workers_per_block = packed_workers)
    executor = HighThroughputExecutor(
        label                = "imago-pooled",
        provider             = provider,
        cores_per_worker     = site["cores_per_worker"],
        max_workers_per_node = packed_workers)
    return Config(executors = [executor])
```

```
function build_per_job_config(site, choices):
    # One scheduler submission per unit: each unit maps to its
    # own one-node, one-worker block, so calculations queue and
    # run independently.  max_blocks bounds how many run at once.
    provider = slurm_provider(site, choices,
        nodes_per_block = 1,
        init_blocks = 0, min_blocks = 0,
        max_blocks  = site["max_blocks"],
        workers_per_block = 1)      # one calc/node -> one worker's mem
    executor = HighThroughputExecutor(
        label                = "imago-per-job",
        provider             = provider,
        max_workers_per_node = 1)   # exactly one unit per block
    return Config(executors = [executor])
```

```
function workers_per_node(site):
    # Explicit override wins; else derive from the node's cores
    # and the per-worker core count; else fall back to one worker
    # per node (the no-cores_per_node default).
    if site["workers_per_node"] is not None:
        return site["workers_per_node"]
    if site["cores_per_node"] is not None:
        return max(1, site["cores_per_node"] //
                      site["cores_per_worker"])
    return 1
```

```
function _require_serial_only(site):
    # The deferred parallel seam.  Today imago is serial: one
    # calculation on one core through the single-node launcher.  The
    # knobs that describe a parallel calculation -- a non-serial
    # launcher, the ranks_per_worker x threads_per_rank split, and the
    # binding / omp_* placement -- cannot be realized yet, so any of
    # them set away from its serial default is a clear error rather
    # than a silently dropped setting.  A real MPI launcher (TODO C100
    # / C81) replaces this guard and consumes those knobs at launch.
    serial_defaults = {launcher: "single", ranks_per_worker: 1,
        threads_per_rank: 1, binding: None, omp_places: None,
        omp_proc_bind: None}
    for knob, default in serial_defaults:
        if site[knob] != default:
            raise NotImplementedError(knob + " is the deferred "
                "parallel-imago seam; leave it at its serial default")
```

```
function make_launcher(site):
    # Serial today: one process per worker.  The MPI launcher that
    # would honour the ranks_per_worker x threads_per_rank split and
    # the binding / omp_* placement is the deferred seam (already
    # refused by _require_serial_only), so a non-serial launcher
    # raises rather than returning a launcher that does not exist yet.
    if site["launcher"] == "single":
        return SingleNodeLauncher()
    raise NotImplementedError("MPI launcher is the deferred seam")
```

```
function scheduler_options(site, workers_per_block = 1):
    # Assemble the raw scheduler directives the site facts imply --
    # the memory guard and the GPU request, which are allocation-time
    # requests and so belong in #SBATCH -- then append
    # extra_scheduler_options verbatim so a power user is never
    # blocked by the schema.  CPU/NUMA binding is NOT here: pinning is
    # a launch-time concern (srun --cpu-bind, OMP_PLACES), applied by
    # the launcher in the deferred parallel path, not a batch
    # directive.  Returns the directives joined into one string.
    #
    # The memory guard is DERIVED, not copied.  memory_per_worker is
    # what one calculation needs, while the scheduler's --mem is a
    # per-NODE figure, and a node runs workers_per_block calculations
    # at once (one under the per-job shape, the node's packed worker
    # count under the pooled shape).  memory_per_node is never spent
    # here: it is capacity, not a request (DESIGN 6.2.11).
    #
    # The core request is derived the SAME way and for the same
    # reason: the block asks for its own workers' slices and no more
    # (DESIGN 6.2.11, "a block asks for its slice, not for the node").
    # It must be stated -- a block that omits it takes the scheduler's
    # one-core default, which silently starves a packed pool.  One
    # task per node holds the whole worker pool (the dispatch driver
    # submits tasks_per_node = 1), so the node's cores are the task's
    # cores and --cpus-per-task carries the count.
    lines = []
    if site["memory_per_worker"]:
        node_memory_gb = (site["memory_per_worker"]
                          * workers_per_block)
        lines.append("#SBATCH --mem=" + node_memory_gb + "G")
    node_cores = site["cores_per_worker"] * workers_per_block
    lines.append("#SBATCH --cpus-per-task=" + node_cores)
    if site["gpus_per_node"] > 0: lines.append(gres_line(site))
    lines.extend(site["extra_scheduler_options"])
    return join_lines(lines)
```

The producer change-over (DESIGN 6.2.11; TODO C100) needs no
client-specific worker-builder.  Because the generator lives
in kaleidoscope and the driver auto-selects the executor
(13.5), every client -- the producer, the validation harness,
future flights -- uses the SAME two steps: attach the
generated config, then call dispatch.  The producer's old
`curation_executor` (which always returned a `LocalExecutor`
and carried the re-run switch) goes away; the re-run switch
becomes a `dispatch` argument, where the run-reuse cache it
governs already lives.

Those two steps are themselves shared, in kaleidoscope, so no
client copies them.  `resolve_dispatch` turns a dispatch choice
into `(parsl_config, choices)`, and `write_resolved_dispatch`
records the resolved choices beside the run; a client wires
them around its own dispatch call:

```
# SHARED in kaleidoscope -- the run_flight steps every client uses.
function resolve_dispatch(dispatch, partition, nodes, walltime,
                          profile):
    if dispatch == "local":
        # The deliberate opt-out: no settings file is read and no
        #   Config is built, so a laptop or the test suite runs in
        #   process without a clusterrc present at all.
        return (None, None)
    # A cluster shape: the settings file IS required here, and a gap
    #   in its required core is a config error raised up front
    #   (load_site_config), never a quiet local fall-back.  Passing
    #   the queue is what makes the loader overlay it; the remaining
    #   per-run choices then default from the overlaid site (DESIGN
    #   6.2.11, decision 1: defaults -> profile -> queue -> flags).
    site    = load_site_config(profile, partition)
    choices = resolve_choices(site, {dispatch, partition, nodes,
                                     walltime})
    return (build_dispatch_config(site, choices), choices)

function write_resolved_dispatch(run_dir, choices, profile):
    # A small human-readable record for reproducibility: the dispatch
    #   shape, queue, nodes, and walltime actually used, plus the
    #   profile when one was selected.  The stable site facts are NOT
    #   duplicated -- they live in clusterrc.py, and the profile name
    #   pins which overlay fed this run.
    write_lines(run_dir + "/resolved_dispatch.toml",
                ["profile" if profile, dispatch, partition,
                 nodes, walltime])
```

```
# CLIENT side -- the SAME shape for every flight; the client adds
#   only its own build (before) and harvest (after) around this.
function run_flight(flight, cli):
    flight.parsl_config, choices = resolve_dispatch(cli.dispatch,
        cli.partition, cli.nodes, cli.walltime, cli.profile)
    if cli.save_config and choices is not None:
        write_resolved_dispatch(flight.root, choices, cli.profile)
    # No explicit executor: the driver picks Local or Parsl from
    #   flight.parsl_config.  The re-run switch rides as a driver
    #   argument, not bundled into a worker (DESIGN 6.2.5).
    return dispatch(flight, force=cli.force)
```

The run-reuse cache (13.4) is untouched: a worker executes
each unit in its own run directory on the shared filesystem
exactly as the in-process local path does, so a cluster run
and a local run share one cache.

**The driver's own batch job.**  Everything above places each
*unit*.  It leaves open where the *driver* runs -- the
orchestrator process that reads the manifest, prepares every
unit (13.2 / 11.4), decides cache hits from local files, and
submits and awaits the rest.  Because the driver now does real
per-unit work before any SCF (a makeinput build, plus a fast
`imago -loen` when a solid's species assignment needs one, once
per unit *including cache hits*), at scale it would occupy a
login node's terminal for the whole flight.  So the driver may
be wrapped in a scheduler job of its own, sized from the site's
`orchestrator` block -- a job class distinct from the per-worker
sizing, because one process that fans work out and one process
that runs a calculation are different shapes and conflating them
would missize both (DESIGN 6.2.11; ARCHITECTURE 9.4).

The generator lives in kaleidoscope beside the `Config`
builders, so every future orchestrator renders its job the same
way.  Note the `extra_scheduler_options` passthrough: those
entries are already complete `#SBATCH` lines, exactly as
`scheduler_options` forwards them to Parsl, so they are copied
verbatim rather than given a second directive marker.

```
function build_orchestrator_sbatch(site, choices, command,
                                   orchestrator = None):
    # The driver is ONE process, so the header asks for one node
    # with the orchestrator shape.  `orchestrator` is the shape
    # resolve_orchestrator merged from the site block and this
    # run's flags; when a caller passes none, the site block
    # stands alone.  A missing walltime falls back to the run's
    # resolved walltime, so the driver's job always carries a
    # time limit.  `command` is the already-quoted command line
    # the batch job runs.  Test for ABSENCE, not falsiness: a caller
    # that deliberately passes an empty shape means "request nothing
    # but the fallbacks," and must not silently re-inherit the site
    # block.
    orch     = (orchestrator if orchestrator is not None
                else site.get("orchestrator", {}))
    cores    = orch.get("cores", 1)
    memory   = orch.get("memory")                 # None -> no --mem
    walltime = orch.get("walltime") or choices["walltime"]

    # A login shell, so worker_init below runs in a shell whose
    # profile has been read.  Where that bring-up uses `module`,
    # a plain shell would work only when the submitting shell had
    # already been set up, and fail from cron, a workflow driver,
    # or --export=NONE (DESIGN 6.2.11).
    lines = ["#!/bin/bash -l",
             "#SBATCH --job-name=imago-orchestrator"]
    if site["account"]:                           # some sites need none
        lines.append("#SBATCH --account=" + site["account"])
    lines.append("#SBATCH --partition=" + choices["partition"])
    lines.append("#SBATCH --nodes=1")
    lines.append("#SBATCH --cpus-per-task=" + cores)
    if memory:
        lines.append("#SBATCH --mem=" + memory)
    lines.append("#SBATCH --time=" + walltime)
    lines.extend(site["extra_scheduler_options"])   # already #SBATCH

    # The bring-up runs first so the batch job can find imago, then
    # the producer command itself.
    lines.append("")
    lines.extend(site["worker_init"])
    lines.append("")
    lines.append(command)
    return join_lines(lines)
```

`join_lines` finishes with a trailing newline, in this generator
and in the md one below, so the file ends the way a text file is
expected to end and the last command is a complete line.

**The md generator.**  The second submission-file generator sits
beside the first, so a reader who finds one finds the other and
the two stay alike where they can -- both open with a login
shell, for the reason DESIGN 6.2.11 gives.  It differs in four
ways, each following from the job being many MPI ranks of an
external program rather than one driver process: it asks for
`--ntasks` instead of `--cpus-per-task`; it runs the md block's
own bring-up instead of `worker_init`, and refuses to write a
file at all when that bring-up is missing; and it pins one
thread per rank, because ranks sized to fill a node must each
hold a single core.

```
function build_md_sbatch(site, choices, command, md = None):
    # Test for ABSENCE, not falsiness, exactly as the orchestrator
    # generator does: a caller passing an empty shape means
    # "request nothing but the fallbacks" and must not silently
    # re-inherit the site block.  The SIZING keys fall back; the
    # bring-up below does not, so a site with no md block at all
    # is refused rather than handed a job that cannot start.
    shape    = (md if md is not None else site.get("md", {}))
    memory   = shape.get("memory")                # None -> no --mem
    walltime = shape.get("walltime") or choices["walltime"]

    # The bring-up is required HERE rather than in the loader's
    #   required core (DESIGN 6.2.11).  Without it nothing puts the
    #   MD program on the path and the job cannot start -- but a
    #   flight that never condenses must not be refused over it, so
    #   this generator is the one that insists.  Same emptiness test
    #   the loader uses: None and [] are both unfilled.
    bring_up = shape.get("init")
    if is_empty(bring_up):
        raise ConfigError("the cluster settings file records no md "
                          "bring-up (md.init), so the generated job "
                          "would have no way to find the MD program; "
                          "fill it in clusterrc.py")

    # Ranks come from the node, never from a number written into
    #   the source: a hard-coded count is what once asked for 125
    #   tasks while naming a partition whose nodes hold 48.  Where
    #   the site recorded no core count there is nothing to derive
    #   from, so ask for ONE rank and say so in the file itself.
    #   A one-rank MD job is visibly wrong to whoever opens it,
    #   whereas a guessed count would run, and run wrong, without
    #   ever announcing that the site was never configured.
    ranks   = shape.get("ranks") or site["cores_per_node"]
    unsized = (ranks is None)
    if unsized:
        ranks = 1

    lines = ["#!/bin/bash -l",
             "#SBATCH --job-name=lmp"]
    if site["account"]:                           # some sites need none
        lines.append("#SBATCH --account=" + site["account"])
    lines.append("#SBATCH --partition=" + choices["partition"])
    lines.append("#SBATCH --nodes=1")
    lines.append("#SBATCH --ntasks=" + ranks)
    if memory:
        lines.append("#SBATCH --mem=" + memory)
    lines.append("#SBATCH --time=" + walltime)
    lines.extend(site["extra_scheduler_options"])   # already #SBATCH

    # Directives are done; a comment here cannot swallow one.
    if unsized:
        lines.append("")
        lines.append("# One rank only: this site's settings file")
        lines.append("#   records no cores_per_node, so there was")
        lines.append("#   nothing to size this job from.  Set it,")
        lines.append("#   or the md block's ranks, and rerun.")

    # The bring-up runs first so the batch job can find the MD
    #   program.  The thread pin comes AFTER it, so that a module
    #   setting a thread count of its own cannot overwrite it: the
    #   ranks were sized to fill the node, so each must hold one
    #   core, and a threaded BLAS left alone would start a thread
    #   per core in EVERY rank (DESIGN 6.2.11).
    lines.append("")
    lines.extend(bring_up)
    lines.append("")
    lines.append("export OMP_NUM_THREADS=1")
    lines.append("")
    lines.append(command)
    # Deliberately NOT written, both to stay alike with the
    #   orchestrator generator: --output/--error, leaving the
    #   scheduler's own default naming; and a cd to the submit
    #   directory, which SLURM has already done.
    return join_lines(lines)
```

**`condense.py` calls it for the condensation run.**  The script
reads `condenserc.py` for the settings that are its own business
and the site file for the cluster facts that are not (DESIGN
6.2.11).  It has no dispatch flags of its own, so its per-run
choices are simply the site's defaults -- but it reaches them
through the same resolver a flight uses, handed an empty flag
set, rather than reading `partitions[0]` and `walltime` out of
the site itself.  That is the case `resolve_choices` already
serves for a fully configured site that passes no flags, and
going through it means the day `condense.py` grows a
`--partition` of its own, the resolution needs no redesign.

It also inherits the loader's refusal.  Where the site's
required core is unfilled, `load_site_config` raises and no
submission file is written, rather than one being assembled
from guesses that would fail later at the scheduler with
nothing pointing back at the settings (DESIGN 6.2.11).

**The site is read at settings time, not at writing time**
(DESIGN 6.2.11).  The natural place to *use* the site file is
the last step of `create_lammps_files`, and that is the wrong
place to *read* it, for two reasons.  A refusal there arrives
after the bonds, the angles, the clustering and the whole
LAMMPS input have been computed, throwing that work away and
meeting the user again on the rerun; and by then the script has
entered the `lammps/` directory, so a read that searches the
current directory first (13.7 `load_site_config`) can resolve a
different settings file than the run started under.  So
`ScriptSettings` reads the site beside its `condenserc.py`
read, before any work, and hands the result down.  It reads it
*after* parsing the command line, so `--help` and a misspelled
flag still answer as they always did rather than being met by a
site-configuration error.

The submission file lands beside `lammps.in` and `lammps.dat`,
named `slurm`, exactly where the hand-built template used to be
written, so nothing downstream of it moves.

```
# Settings time, in ScriptSettings: read the site beside the
#   script's own rc file, before any work has been done and
#   while the current directory is still the one the user
#   launched from.
function condense_read_settings(cli):
    settings      = read_rc("condenserc.py")
    settings      = reconcile(settings, parse_command_line())
    # Raises where the required core is unfilled, and that
    #   refusal is inherited deliberately (DESIGN 6.2.11): a
    #   file naming the wrong queue and carrying no bring-up
    #   fails later, on another machine, with nothing pointing
    #   back to here.  Raised HERE so it costs a user nothing
    #   but the rerun of a run that has not started.
    settings.site = load_site_config()
    return settings
```

```
function condense_write_submission(site):
    # Called at the close of create_lammps_files, which has already
    #   entered the lammps/ directory, so the file lands beside the
    #   input it submits.  The site arrives already loaded, from
    #   settings time; nothing is read from disk here.
    #
    # No dispatch flags of its own, so every choice falls through
    #   to the site default -- reached through the shared resolver
    #   rather than by reading partitions[0] out of the site.
    choices = resolve_choices(site, flags_with_none_set())
    # The one line naming the MD program; everything above it in
    #   the file came from the site.
    command = 'mpirun -np "$SLURM_NTASKS" lmp -in lammps.in'
    write_file("slurm", build_md_sbatch(site, choices, command))
```

**Materialize on the login node, then submit.**  The one step
that needs the network is the structure fetch, because compute
nodes may have no internet.  So a `--submit` run materializes
every structure on the login node first, then submits the batch
job; inside that job the prepare step (11.4) consumes the
already-fetched skeletons and touches no network.  The batch job
re-invokes the producer with the same arguments *minus*
`--submit`, so it runs the build rather than submitting again.
`--submit` and `--materialize-only` are therefore mutually
exclusive: each names a different stopping point.

```
# In build_initial_potentials.py (the client), after the
# materialize pre-flight has fetched every structure.
function submit_orchestrator_batch(argv, args, data_root):
    # `argv` is the FLAG vector this run parsed -- the same list
    # main() was handed, with no program name in it.  It is passed
    # in rather than read from the process, because a library caller
    # may drive main(argv) with a vector that has nothing to do with
    # the process's own arguments; reading the process would then
    # submit a batch job running whatever launched us.
    # The driver's OWN job is sized from the same overlaid site the
    # units are, so the queue rides into the loader here too: a
    # debug queue that caps walltime caps the driver's job as well.
    site         = load_site_config(args.profile, args.partition)
    choices      = resolve_choices(site, args)
    orchestrator = resolve_orchestrator(site, args)
    # Re-run THIS producer inside the batch job, dropping --submit
    # so the batch invocation builds instead of resubmitting.  The
    # --orchestrator-* flags may ride along harmlessly: they are
    # read only when submitting, and the inner run does not submit.
    # The script names ITSELF by path, so the command is correct
    # however this process happened to be launched.
    inner   = [item for item in argv if item != "--submit"]
    command = shell_quote_all(
                  [interpreter, this_script_path, *inner])

    script_path = join(data_root, "orchestrator.sbatch")
    write_file(script_path,
               build_orchestrator_sbatch(site, choices, command,
                                         orchestrator))
    output = run(["sbatch", script_path], check = true)
    return last_token(output)      # "Submitted batch job <id>"
```

Which shape the driver's job uses is the same per-run
`--dispatch` choice: `local` inside the orchestrator job at seed
scale (the driver runs the SCFs in process, so the orchestrator
block is sized compute-heavy), `slurm-per-job` or `pooled` later
-- a flag, not a rewrite.  One thing rides with it, deferred: at
seed scale the driver prepares every unit serially inside its
job, which is exactly what keeps a cache hit off the scheduler
(13.4).  When that serial prepare becomes the bottleneck,
prepare-and-hit-test can move onto dispatched worker units, at
the cost that a hit then occupies a cheap worker slot rather
than being decided driver-local.

The discovery tool `cluster_probe.py` (a SEPARATE program, not
part of the pure-data clusterrc.py; DESIGN 6.2.11) reads what
the machine can report and writes a *starter* settings file, so
a newcomer does not hand-assemble the performance and advanced
tiers.  It is best-effort and scheduler-specific: every query
is wrapped so a missing tool or an unparseable line drops that
fact rather than aborting, and the result is a draft the user
reviews -- never an authority.

```
# In cluster_probe.py (a top-level script), NOT in clusterrc.py.
# ONLY the scheduler is queried -- never the login node's own
#   hardware (lscpu/numactl), which would describe the wrong machine.
function probe_site():
    facts = {}
    rows = parse_sinfo_rows(run_query("sinfo ... %R %c %m %G"))
    if rows:
        facts["partitions"] = distinct_partitions(rows)   # queue list
        # Each per-node number: fill it in only when every node AGREES;
        #   if the nodes disagree (a heterogeneous cluster) do NOT
        #   guess -- record the distinct values under *_options and
        #   leave the setting itself unset for the user.
        for setting in [cores, memory, gpus]:
            values = sorted(distinct values across rows)
            if len(values) == 1: facts[setting]       = values[0]
            else:                facts[setting+"_options"] = values
    # Accounts the user may charge (sacctmgr) -- a hint, not the answer.
    facts["accounts"] = user_associations()      # guarded; may be absent
    return facts

function render_starter_clusterrc(facts):
    # Self-contained: _starter_schema() is THIS tool's own copy of the
    #   settings (NOT imported from clusterrc -- a test keeps the two
    #   identical), so the tool writes a full starter without reading
    #   any clusterrc.py.  Each setting gets a one-line plain-language
    #   note.  Overlay the discovered values; leave blank + FILL IN
    #   both the required core (worker_init, partitions-if-none) AND
    #   any per-node number the nodes disagreed on, listing the values
    #   seen in a "nodes vary" note.  No login-node facts are written.
    #
    # The copy carries every job-class BLOCK the settings file has,
    #   orchestrator and md alike, in the same order and with the
    #   same defaults -- the drift test compares whole dictionaries,
    #   so a block added to one file and not the other fails it.
    #   "md.init" names a key one level inside a block, which is as
    #   deep as a block ever goes; it is blanked for the same reason
    #   worker_init is, being site convention no query can report
    #   (where an MD program was installed is policy, not fact).
    settings = _starter_schema()
    for key in ["partitions", "cores_per_node",
                "memory_per_node", "gpus_per_node"]:
        if key in facts: settings[key] = facts[key]
    return render_full_dict(settings, notes = _SETTINGS,
                            options = facts, account_hint = facts,
                            blanks = ["partitions", "worker_init",
                                      "md.init"])
```

### 13.8 Scratch reclamation (DESIGN 6.2.12)

The mechanism half of reclamation: walk a root, decide
what is reclaimable by the CLIENT's policy, and remove
only scratch.

Two kinds of root are recognized, and one call handles
exactly one of them (DESIGN 6.2.12).  A **workspace**
holds `wingbeats/`, and its units prove they are finished
in `status.toml`; the default policy is the conservative
one -- spent once `done` with a `result.toml` -- and a
client passes its own when it needs the working files for
longer.  A **job tree** holds ordinary `imago.py` run
directories with no flight above them; they prove they
are finished by holding no `imagoLock` and ending their
`runtime` log with the completion marker.

A policy therefore receives `(run_dir, target)` -- the run
directory and its already-resolved scratch -- because the
job-tree test needs to look inside the scratch for the
lock, and a client policy is no worse off for being handed
the path it is deciding about.

Everything here is defined by what it refuses.  Refusals
1-3, 5 and 6 are checked per unit, each recording a reason
so the report can explain a skip rather than silently
passing over it; refusals 4 and 7 are properties of the
walks themselves.

There are two ways in, and they share their judgment.
`plan_reclamation` walks a whole root and is what the
standalone tool and the producer's post-harvest sweep call;
`reclaim_one_dir` judges a SINGLE run directory and removes
it, and is what the in-flight prune of layer (b) calls as
each unit lands.  Both reach the per-directory decision
through one function, `plan_one_dir`, so a campaign pruned
in flight and one swept afterwards cannot be governed by
different rules (DESIGN 6.2.12).

```
function default_reclaim_policy(run_dir, target):
    # WORKSPACE contract.  A unit is spent when it finished
    # AND left a result.  `done` alone is not enough: a run
    # that completed but wrote no result is the state a
    # curator most wants to look at, so it is preserved
    # (DESIGN 6.2.12).  `target` is unused here; the status
    # file is authority enough.
    status = read_status(run_dir)
    if status is None or status["status"] != "done":
        return (False, "not done")
    if not file_exists(join(run_dir, "result.toml")):
        return (False, "no result.toml")
    return (True, "")


function hand_run_policy(run_dir, target):
    # JOB-TREE contract (REFUSAL 6).  A hand run writes no
    # status.toml, but it is not silent: the CLI is a thin
    # wrapper over the same callable core, so it leaves the
    # same two traces every unit does.  BOTH are required.
    #
    # The three names below -- the lock file, the log file,
    # and the completion marker -- are imago.py's to define
    # (imago.LOCK_FILE, imago.RUNTIME_FILE,
    # imago.COMPLETION_MARKER), imported rather than
    # re-spelled here so a change to how the engine names or
    # marks a run cannot silently desync this recognizer
    # (DESIGN 6.2.12).
    #
    # The lock lives in the SCRATCH and is taken before any
    # work begins, so its presence means the run owns the
    # directory now or died without releasing it -- and it
    # is what makes a reclamation racing a just-started run
    # refuse rather than mis-time.
    if file_exists(join(target, LOCK_FILE)):
        return (False, "imagoLock present: running or died")

    # The runtime log is opened in APPEND mode, so a
    # directory run four times holds four markers and only
    # the LAST non-blank line describes the current state.
    # Read the tail; never grep for the marker anywhere.
    lines = read_nonblank_lines(join(run_dir, RUNTIME_FILE))
    if lines is empty:
        return (False, "no runtime log")
    if lines[-1] != COMPLETION_MARKER:
        return (False, "runtime log ends mid-run")
    return (True, "")


function scratch_target(run_dir, scratch_root):
    # Resolve the `intermediate` symlink imago.py created,
    # and REFUSE anything that does not land under the
    # scratch root.  A cleanup tool that a symlink can
    # redirect is a hazard: imago.py renames a stale link to
    # `intermediateFIXME`, and a hand-edited workspace can
    # point anywhere at all.
    link = join(run_dir, "intermediate")
    if not is_symlink(link):
        return (None, "no intermediate link")
    target = resolve_real_path(link)
    if not exists(target):
        return (None, "already reclaimed")
    if not is_under(target, scratch_root):
        return (None, "target outside scratch root: " + target)
    return (target, "")


function find_run_dirs(root):
    # A run directory is one carrying a status.toml: the <calc>
    # level is optional (DESIGN 6.2.4), so a unit may sit
    # directly under its id or one or more levels below, and
    # keying on the status file finds either without assuming
    # a depth.
    #
    # REFUSAL 4: never descend through a symlink.  `intermediate`
    # IS a symlink into the scratch area, so a walk that followed
    # links would wander out of the workspace and could plan a
    # removal outside it entirely.
    for (directory, subdirs, files) in walk(join(root,
            "wingbeats")):
        subdirs = [d for d in subdirs
                   if not is_symlink(join(directory, d))]
        if "status.toml" in files:
            yield directory


function detect_root_kind(root):
    # Decide what KIND of thing the user pointed at, by
    # looking rather than by being told (DESIGN 6.2.12).
    # One call handles one kind, so this decision is made
    # once, up front, and fixes the contract for the run.
    if is_dir(join(root, "wingbeats")):
        return "workspace"
    if any run directory is found by find_job_run_dirs(root):
        return "job-tree"
    return None            # neither; the caller refuses


function find_job_run_dirs(root):
    # A hand-run directory is one carrying an `intermediate`
    # symlink -- there is no status.toml to key on, and no
    # fixed depth, since job trees are organized however
    # their author liked.
    #
    # REFUSAL 4: never descend through a symlink (as in
    # find_run_dirs; `intermediate` IS one).
    #
    # REFUSAL 7: never descend into a workspace.  A job tree
    # may hold one far below it, and walking in would judge
    # provable units by the presumption-based contract.  The
    # directory is yielded as a SkippedWorkspace so the
    # bytes left behind stay visible in the report, and is
    # then pruned from the walk.
    for (directory, subdirs, files) in walk(root):
        if is_dir(join(directory, "wingbeats")):
            yield SkippedWorkspace(directory)
            subdirs = []                  # refusal 7
            continue
        subdirs = [d for d in subdirs
                   if not is_symlink(join(directory, d))]
        if is_symlink(join(directory, "intermediate")):
            yield RunDir(directory)


function plan_one_dir(run_dir, label, scratch_root, policy,
        other_targets = [], older_than = None):
    # Judge ONE run directory and return its plan record.  The
    # whole per-directory decision -- resolve, refuse, apply the
    # policy, measure -- lives here so that the whole-tree planner
    # below and the in-flight prune of layer (b) reach it by the
    # same path and cannot drift apart (DESIGN 6.2.12).
    #
    # `other_targets` is the comparison set for REFUSAL 5, supplied
    # by the CALLER because containment is the one refusal a single
    # directory cannot judge on its own: the whole-tree planner
    # passes every run its walk found, the in-flight caller passes
    # the flight's other units.
    #
    # `label` is only how the report names this run -- the path
    # relative to the walk's base for a whole-tree plan, the unit's
    # own directory name for a single prune.  Nothing is decided
    # from it.
    (target, why) = scratch_target(run_dir, scratch_root)
    if target is None:
        return Skipped(run_dir, label, why)

    # REFUSAL 5: an outer tree holding another run's scratch is
    # deferred, never removed.  Taking it would delete the inner
    # run's working files as collateral, which would turn the
    # "never touch an unfinished run" refusal into a formality.
    # Once the inner ones are gone a later pass takes the outer, so
    # nothing is lost -- only deferred.
    nested = [t for t in other_targets
              if t != target and is_under(t, target)]
    if nested is not empty:
        return Skipped(run_dir, label,
            "holds " + count(nested) + " nested run's scratch; "
            "reclaim those first")

    (spent, why) = policy(run_dir, target)
    if not spent:
        return Skipped(run_dir, label, why)

    # Age is the NEWEST mtime anywhere in the tree, never the top
    # directory's: that moves only when entries are added or
    # removed, so a job that has spent a week writing into an
    # already-created HDF5 still presents a week-old directory.
    # The size walk visits every file, so one pass yields both.
    (bytes, newest) = tree_stats(target)
    if older_than is not None and days_since(newest) < older_than:
        return Skipped(run_dir, label, "too recent")

    return Reclaimable(run_dir, label, target, bytes)


function reclaim_one_dir(run_dir, scratch_root, policy = None,
        other_targets = [], older_than = None, label = None):
    # Layer (b)'s entry point: judge ONE finished run and remove
    # its scratch when the policy calls it spent.  Returns the plan
    # record, carrying whether the removal actually happened and
    # the message when it did not, so a caller can report a prune
    # the way the standalone tool reports a sweep.
    #
    # Nothing about flights appears here.  The caller decides WHEN
    # to call it -- on a unit landing -- and WHICH policy applies;
    # this is only the mechanism (DESIGN 6.2.12).  The default is
    # the workspace policy, since a unit landing in a flight is
    # what layer (b) exists for.
    if policy is None:
        policy = default_reclaim_policy
    record = plan_one_dir(run_dir, label or basename(run_dir),
                          scratch_root, policy, other_targets,
                          older_than)
    if not record.ok:
        return record
    (removed, freed, failures) = apply_reclamation([record])
    record.removed = (removed == 1)
    # apply_reclamation returns (unit, message) pairs, so the
    # message is the second element of the one failure a
    # single-directory plan can produce.
    record.failure = (failures[0][1] if failures else None)
    return record


function plan_reclamation(root, scratch_root, policy = None,
        ids = None, calc_pattern = None, older_than = None,
        kind = None, match = None):
    # Build the plan; remove NOTHING.  Planning and applying are
    # separate calls rather than one function with an `apply`
    # flag, because that split is what lets the preview, the
    # standalone run, and the producer's --clean-after all share
    # one plan and one code path (DESIGN 6.2.12).
    #
    # The filters are concrete, not a general predicate: they are
    # what a user selects on at the command line.  A workspace
    # selects on `ids` and `calc_pattern`; a job tree, which has
    # neither concept, selects on `match` -- a glob over the run
    # directory's path relative to the root.
    #
    # The root's kind fixes the contract for the whole call, and
    # with it the policy that fits when none is given.
    if kind is None:
        kind = detect_root_kind(root)
    if kind is None:
        return []            # neither root: nothing to reclaim,
                             # and no contract under which to try
    if policy is None:
        policy = (default_reclaim_policy if kind == "workspace"
                  else hand_run_policy)

    if kind == "workspace":
        base = join(root, "wingbeats")
        found = [("run", d) for d in find_run_dirs(root)]
    else:
        base = root
        found = find_job_run_dirs(root)   # ("run"|"workspace", d)

    # Resolve EVERY run directory's scratch before judging any of
    # it.  Scratch mirrors the run path, so a run nested in
    # another has its scratch nested too, and refusal 5 needs the
    # whole set -- including runs this call filtered out, since an
    # excluded inner run is exactly the one an outer removal would
    # take as collateral.
    plan = []
    resolved = []                    # (directory, relative, target)
    for (item_kind, directory) in sorted(found by directory):
        relative = relpath(directory, base)
        # A workspace a job-tree walk declined to enter is not a
        # candidate; it is recorded so the report shows where the
        # untouched bytes went (REFUSAL 7).
        if item_kind == "workspace":
            plan.append(SkippedWorkspace(directory, relative))
            continue
        (target, _) = scratch_target(directory, scratch_root)
        resolved.append((directory, relative, target))

    every_target = [t for (_, _, t) in resolved if t != None]

    for (directory, relative, _) in resolved:
        # A workspace selects on unit id and calc tag; a job tree
        # on the path relative to the root.
        if not selected(relative, kind, ids, calc_pattern, match):
            continue

        # Every refusal from here down is plan_one_dir's, so the
        # sweep and the in-flight prune apply one set of rules.
        # `every_target` is passed as the comparison set for
        # REFUSAL 5 -- every run the WALK found, not the selected
        # subset, so a filtered-out inner run still stops the outer
        # removal, which is precisely the case the refusal exists
        # to stop.
        #
        # The link is resolved twice: once above, to build that
        # comparison set, and once inside plan_one_dir.  Those are
        # two cheap stats, and paying them keeps plan_one_dir
        # usable on its own, with no caller obliged to hand it a
        # pre-resolved target.
        plan.append(plan_one_dir(directory, relative, scratch_root,
                                 policy, every_target, older_than))
    return plan


function selected(relative, kind, ids, calc_pattern, match):
    # The CLI filters, applied to one run directory.  A workspace
    # selects on the concepts its layout supplies -- the stable id
    # (first path component under wingbeats/) and the calc tag
    # (the directory's own name).  A job tree has neither, so it
    # selects on the whole relative path, the only handle its
    # free-form layout offers.
    if kind == "workspace":
        if ids != None and first_component(relative) not in ids:
            return False
        if calc_pattern != None and
                not glob_match(basename(relative), calc_pattern):
            return False
        return True
    return match is None or glob_match(relative, match)


function apply_reclamation(plan):
    # Remove the scratch TREE only.  The run directory is the
    # record of the calculation and is never touched, and the
    # `intermediate` link is left dangling on purpose so the run
    # still shows where its scratch was (DESIGN 6.2.12).
    #
    # A tree that will not remove -- a permission problem, a busy
    # filesystem -- is COLLECTED and reported, not raised: one
    # stuck directory must not abandon the rest of a campaign's
    # reclamation.
    removed = 0;  freed = 0;  failures = []
    for item in plan where item is Reclaimable:
        try:
            remove_tree(item.target)
        except OSError as exc:
            failures.append((item.unit, str(exc)));  continue
        removed += 1;  freed += item.bytes
    return (removed, freed, failures)
```

