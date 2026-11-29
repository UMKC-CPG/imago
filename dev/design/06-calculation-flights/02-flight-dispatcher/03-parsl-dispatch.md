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

