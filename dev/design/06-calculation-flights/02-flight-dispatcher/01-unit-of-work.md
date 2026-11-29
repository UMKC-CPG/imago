#### 6.2.1 The unit of work and the flight

Kaleidoscope's data model is two plain, domain-agnostic
records.

```
CalcUnit
  id            stable per-structure key (6.2.4); the
                  curation reference_id for the producer,
                  a COD id for an acquisition flight
  calc          tuple[str, ...] of per-axis directory
                  components (6.2.4).  The empty tuple
                  means "no second level"; a single-
                  element tuple is one calc tag; a multi-
                  element tuple is a nested-axis sweep
                  (one element per varied axis, in
                  Flight.sweep.varied_axes order)
  structure     path to an imago.skl (or a structure
                  handle the chosen wingbeat understands)
  options       makeinput options for this unit
  wingbeat      which Wingbeat executes it (6.2.2);
                  defaults to the flight default
  kind          run role (6.2.9): a short label the core
                  stores and round-trips but never
                  interprets.  Default "convergence"; each
                  harvester reads only the kinds it knows
                  (e.g. "fingerprint" for loen runs)
  key_fields    client-declared cache identity (6.2.5):
                  scalar fields + names of key files

Flight
  root          workspace root directory (6.2.4)
  units         list[CalcUnit]
  default_wingbeat  Wingbeat used when a unit names none
  parsl_config  the Parsl Config (deployment, 6.2.3)
  sweep         SweepRecord | None: records varied_axes
                  order + fixed_axes when the flight
                  was built by the predict-then-verify
                  helper (6.2.8); None for hand-built
                  flights that did not declare a sweep
  on_outcome    optional per-unit callback (6.2.6)
  metadata      dict[str, dict]: opaque per-key tables the
                  dispatch core round-trips verbatim into
                  flight.toml as [flight.<key>] blocks but
                  never interprets (Principle 9).  Default
                  empty; the k-point convergence builder
                  (6.2.8/6.2.9) stashes its per-structure
                  PredictionRecords as
                  metadata["predictions"][<id>]

SweepRecord
  varied_axes   tuple[str, ...]: axis names in the
                  canonical order they appear at each
                  level of CalcUnit.calc
  fixed_axes    dict[str, str]: axis -> value for axes
                  that take the same value across every
                  unit in the flight (recorded as
                  context, not as a calc-tag level)
```

The `CalcUnit.calc` tuple is the on-disk path
representation of the unit's sweep position.  Each
element is a `<axis>-<value>` directory component per the
6.2.4 naming rules; iterating the tuple gives the levels
top-to-bottom.  `pathlib.Path(unit.id, *unit.calc)` builds
the unit's run-dir relative to `root/wingbeats/`; reading
an existing path back, split on `/` to recover the tuple.
The shape is deliberately a tuple of strings rather than
a dict of (axis -> value): the flight's `sweep` field
already records the axis order canonically, and
duplicating the axis names per unit would invite drift
between them.  Future extensions (per-axis annotations,
floats with units) become a `tuple[CalcAxis, ...]` swap
without changing the path-building code.

A client builds a `Flight` in process -- kaleidoscope
is a library first (Principle 9), not a CLI -- and hands
it to the dispatch entry point.  Kaleidoscope serializes
the flight to `flight.toml` in the workspace root so
a flight is inspectable and a resume has an
authoritative record of *what was asked for*, separate
from `status.toml`'s record of *what happened* (6.2.4).
Whether `flight.toml` may also be hand-authored as the
primary surface, rather than always generated from the
in-process `Flight`, is left open (6.2.7).

The producer (C48.3) is the worked example throughout the
rest of 6.2.  Under DESIGN 7's predict-then-verify
workflow, the producer's relationship to kaleidoscope
changes shape: rather than launching one `CalcUnit` per
curated reference solid, the producer asks the
flight-builder helper (6.2.8) to expand each reference
solid into a small **verification sub-grid** of
`CalcUnit`s -- one per k-density value chosen by the
predict-then-verify algorithm of 7.7.  Every unit in that
sub-grid shares `id = reference_id`, the curated skl as
`structure`, the default (Imago) wingbeat, and the same
`key_fields` (the SCF convergence limit as the one scalar,
the structure file as a key file -- 6.2.5); they
differ in `calc` (the per-grid-point tag per 6.2.4) and in
the swept k-density value carried in `options`.

The harvest step (6.2.6) then walks each reference solid's
sub-grid, picks the converged grid point per 7.8 (the
smallest k-density at which consecutive grid points'
energy delta falls below a threshold), and reads its
converged potential from that one run dir.  A reference
solid whose sub-grid fails to converge at the top of the
range is skipped -- no potential harvested, no guidance
entry staged -- per 7.9's non-convergence recovery.  This
is the shape that replaces the single-`CalcUnit`-per-solid
sketch the earlier draft of 6.2 carried: the producer is
now a **predict-then-verify client** of both kaleidoscope
and the historical-guidance DB.

**Trust mode for nearly-identical families.**  Not every
flight warrants the verification sub-grid.  When the
curator already knows -- from prior work, from a recent
seed flight on a sibling solid, or from a high-similarity
match they trust -- that a particular k-density value is
the right operating point for an entire family of
nearly-identical reference solids, requiring every solid
to re-verify it is wasted compute.  The flight-builder
helper (6.2.8) therefore exposes a `verify=False` mode
that collapses the sub-grid to a single `CalcUnit` at the
trusted predicted k-density.  In that mode the producer
still harvests the converged potential from the one run
dir, but does *not* auto-stage a new guidance entry: a
single converged calculation is weaker evidence than a
converged grid (it confirms the value works, but does not
demonstrate that smaller values would not have worked
too), so the harvest path treats trusted runs as
contributing potentials but not new guidance.  A curator
who wants the trusted value reinforced into the DB can
stage it manually via a `source = "manual"` entry per
7.4 / 7.8.  This is a deliberate asymmetry: trust mode
*consumes* the guidance DB without *amending* it.

