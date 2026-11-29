#### 6.2.4 Workspace layout (resolves ARCHITECTURE 9.8)

This pins the strawman of ARCHITECTURE 9.6 into a
committed scheme.

```
<root>/
  flight.toml             generated from the Flight
                          (6.2.1): what to run.
  structures/<id>/        acquired/curated inputs.
  wingbeats/<id>[/<calc>]/      one working dir per calc:
      <staged makeinput inputs + run outputs>
      cache_key.toml      identity snapshot (6.2.5).
      result.toml         wingbeat-persisted native result
                            (6.2.6); Imago for ImagoWingbeat.
      status.toml         lifecycle + outcome (below).
  results/                client-aggregated outputs.
  logs/
```

**Stable-id convention.**  `<id>` is the client-supplied
stable per-structure key.  Kaleidoscope requires it to
be filesystem-safe and unique within the flight:
lowercased, restricted to `[a-z0-9_-]`, with any other
character rejected at `Flight` build time (not
silently rewritten -- a surprising rewrite would break
the cache hit-test, 6.2.5).  The producer uses the
curation `reference_id`; an acquisition flight uses the
COD id.  Uniqueness collisions abort the build with the
two offending units named.

**`<calc>` slot format.**  The optional second level
exists only when one structure hosts more than one
calculation (different bases, a property run vs. its SCF,
a sweep over a varied axis).  A unit with no calc tags
runs directly in `wingbeats/<id>/` with no second level.  When
present, every directory component obeys the
`[a-z0-9_-]` rule and must be unique among the calcs
sharing an `id`.  For the legacy single-calc-per-id case,
kaleidoscope derives a default tag from the wingbeat's job
identity (for the Imago wingbeat,
`"<job_name>-<basis_scf>"`, e.g. `"scf-mb"`), and errors
only if that derived tag still collides.

**Sweep flights: one directory level per varied axis.**
A *sweep* flight -- the Principle-12 shape where one
structure hosts a list of units that differ only by one
or more swept option values -- needs more than the
single-string tag above.  The convention is a **directory
tree, one level per varied axis**, in a stable order the
flight-builder helper (6.2.8) declares.  Concrete
examples for a graphite host with successive levels of
sweep complexity:

```
Single-axis (k-density sweep over 3 values):
  wingbeats/graphite/kpt-density-100/
  wingbeats/graphite/kpt-density-150/
  wingbeats/graphite/kpt-density-200/

Two-axis (cell x k-density):
  wingbeats/graphite/cell-2x2x2/kpt-density-100/
  wingbeats/graphite/cell-2x2x2/kpt-density-150/
  wingbeats/graphite/cell-2x2x2/kpt-density-200/
  wingbeats/graphite/cell-3x3x3/kpt-density-100/
  wingbeats/graphite/cell-3x3x3/kpt-density-150/
  wingbeats/graphite/cell-3x3x3/kpt-density-200/

Three-axis (basis x cell x k-density):
  wingbeats/graphite/basis-mb/cell-2x2x2/kpt-density-100/
  ...
```

The flight's `flight.toml` records the axis ordering
and the *fixed* axes (axes that take the same value for
every unit), so harvest and re-judging do not have to
recover them from the path:

```toml
[flight.sweep]
varied_axes = ["basis", "cell", "kpt-density"]
fixed_axes  = { functional = "lda" }
```

**Naming rules** that keep the convention bidirectional
(tags are recoverable into `(axis, value)` pairs by
parsing the path):

1. Every axis name and every value uses only
   `[a-z0-9-]` (lower-case, digits, hyphen); underscores
   are reserved for future use and are not permitted
   inside a level.
2. The first hyphen of a level splits axis from value:
   `kpt-density-200` parses as
   `("kpt-density", "200")`.  Multi-token axis names
   (`kpt-density`) are therefore allowed; multi-token
   values are not.
3. Decimal points in numeric values become `p`:
   `200.5` is recorded as `200p5`, parsed back as the
   real number `200.5`.  Negative numbers prefix `m`:
   `-0.3` becomes `m0p3`.
4. The flight's chosen `varied_axes` order is
   authoritative -- all units in the flight produce
   the same tree shape (no missing levels mid-tree),
   even when one unit happens to share a value with
   another at some level.

**Why a tree rather than one flat tag.**  Two reasons.
First, flat tags balloon: a 4-axis sweep at typical value
widths produces 60-80 character names that wrap and
break tab-completion.  Second, the tree mirrors how
humans actually navigate the data -- `ls
wingbeats/graphite/cell-3x3x3/` shows every k-density value
swept at that cell size, a natural slice.  `find wingbeats
-name 'kpt-density-200' -type d` finds the same
swept-value across cell sizes, the orthogonal slice.
Neither slice is convenient under a flat string.

**Kaleidoscope itself stays domain-agnostic about the
convention.**  Its dispatch core stores whatever string
(or sequence of strings, walked as nested directories) the
client set on the unit and only validates against the
`[a-z0-9_-]` rule.  The convention lives in the
flight-builder helper (6.2.8) so domain knowledge stays
out of kaleidoscope (Principle 9).  A sweep client that
bypasses the helper is responsible for setting the
per-axis directory components per these rules; the
legacy single-string fallback will collide and abort if
it does not, surfacing the mistake loudly.

**`status.toml` schema.**  One file per run directory,
rewritten as the unit moves through its lifecycle:

```
id               = "<id>"
calc             = "<calc>"     # omitted when None
status           = "queued" | "running" | "done"
                   | "failed" | "lost"
detail           = "<wingbeat string>"  # e.g. "converged"
wingbeat         = "imago" | "ase" | ...
submitted_at     = <iso8601>
started_at       = <iso8601>    # omitted until running
finished_at      = <iso8601>    # omitted until terminal
runtime_seconds  = <float>      # omitted until terminal
message          = "<text>"

[record]                        # omitted when unit.record is empty
<name>           = "<value>"    # free-form; see below
```

**The `[record]` table: written down, never interpreted.**  A client
may hang facts on a `CalcUnit`'s `record` mapping that belong to
the run but are not inputs to it -- the engine build identity is
the standing case (6.2.5).  Kaleidoscope copies the mapping
verbatim into this table when the unit launches, and the dispatch
core never interprets, compares, or acts on a single value in it.
It is deliberately not part of the cache key and deliberately not
part of the `FlightReport` (6.2.6): it exists so a curator reading
a directory months later, or a reuse plan naming what produced a
stored result, has something to read.  Because it is written at
launch it stays put across a cache hit, describing the run that
produced the result rather than the flight that reused it.

A *wingbeat* may read a value it recognises and copy it into its
own result file, and the Imago wingbeat does exactly that with the
build identity, echoing it into `result.toml` (6.2.2) so a guidance
entry's provenance can record it (7.8).  This keeps each reader on
the file that is its own: the core writes and reads `status.toml`
and never opens a wingbeat's result, while a domain harvest reads
`result.toml` and never opens the core's lifecycle file.  One fact
therefore lands in two files, which cannot disagree -- both are
copied from the same `record` mapping at launch.

The five `status` values are kaleidoscope-owned and
generic.  `queued` / `running` are lifecycle;
`done` / `failed` are terminal wingbeat outcomes
(`done` iff `WingbeatOutcome.ok`); `lost` is the
kaleidoscope-only category for a Parsl-side
disappearance (worker died, allocation expired) where no
`WingbeatOutcome` ever came back.  Convergence does **not**
appear as a status -- it rides in `detail`, per 6.2.2.

