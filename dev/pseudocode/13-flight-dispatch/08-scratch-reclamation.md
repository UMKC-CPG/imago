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

