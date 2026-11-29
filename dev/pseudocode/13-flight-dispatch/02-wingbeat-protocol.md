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

