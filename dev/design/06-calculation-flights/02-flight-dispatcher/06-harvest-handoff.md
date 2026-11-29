#### 6.2.6 Harvest handoff and the flight report

Kaleidoscope returns a `FlightReport`: one entry per
unit, each carrying `id`, `calc`, `status`, `detail`,
`wingbeat_dir`, `runtime_seconds`, and `message` -- exactly
the generic `status.toml` fields, nothing domain-specific.
An optional per-unit `on_outcome` callback (6.2.1) fires
as each unit reaches a terminal state, so a client can
stream-process rather than wait for the whole batch.

**Harvest stays on the client side.**  Kaleidoscope does
not read domain data out of run directories (Principle
9).  The handoff is the run directory itself: the wingbeat
persisted its native result there (`result.toml`), so the
client walks the report and, for each unit it deems
acceptable, opens `wingbeat_dir` and reads what it needs.  For
the producer that means: keep units whose `detail ==
"converged"`, reload the 6.1.2 `ImagoResult` from
`result.toml`, read the named site's type block from the
converged `scfV` at `result.outputs["scfV"]` (a multi-type
file; the site's type number comes from `datSkl.map`),
taking that block's coefficients and alphas together (5.7 /
ARCHITECTURE 9.7).  Non-converged or failed units are simply
skipped -- recorded in the report, never harvested.

This is the precise shape of the C48.3 producer-as-client
relationship: kaleidoscope runs and tracks the batch and
owns the cache; the producer declares the units and the
key, then harvests converged potentials from the run
dirs it is told about.

