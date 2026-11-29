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

