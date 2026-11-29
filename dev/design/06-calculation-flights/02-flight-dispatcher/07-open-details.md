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

