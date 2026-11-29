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

