### 7.7 Predict-then-Verify Flight Construction

This subsection covers the bridge from a single prediction
to a concrete kaleidoscope flight.  The flight-builder
helper that lives in `src/scripts/kaleidoscope/` (DESIGN
6.2.8) is what calls into this design rung; the algorithm
below is what it executes.

**The verify search itself is specified in 3.12.**  Choosing
the rungs and dispatching them is no longer a single fixed
density grid: it is the adaptive mesh climb (3.12), which
searches in mesh space and stops when the energy is flat.  A
confident prediction instead dispatches a small *fixed mesh*
grid around the predicted rung in one parallel round (3.12.5);
a cold or under-trained prediction climbs from a low start.
What stays in this subsection is the surrounding flow: computing
the query signature, calling the predictor, selecting the sub-
model, and attaching the per-structure `PredictionRecord` the
harvest recovers later (7.8).  Where the algorithm below
constructs a fixed density grid, read that as the density-grid
special case the climb generalizes -- the predicted density is
still what seeds the search, per 3.12.4.

**Inputs:**

- `target`: a `StructureControl` for the system to converge.
- `options`: a dict of `makeinput` options (everything
  *but* the swept knob).
- `system_type`: one of the four valid values, declared by
  the caller.
- `basis`, `functional`, `kpoint_integration`: the
  (basis, functional, kpoint_integration) sub-model under
  which the flight will run; the triple selects the
  predictor's sub-model (7.6 step 2) and is the same triple
  the per-structure record carries (step 5) and the harvest
  reads back (7.8 step 3f).
- `dataspace`: the loaded `Dataspace` (7.4).
- `verify`: optional bool, default True; False triggers
  trust mode (6.2.1) -- a length-1 grid at the predicted
  point.

**Outputs:**

- A `Flight` of `CalcUnit`s (DESIGN 6.2.1) ready to
  dispatch.
- A `PredictionRecord` (7.4-derived) the harvest hook
  recovers later.

**Algorithm:**

```
1.  query_sig = compute_signature(target, system_type,
                                  dataspace.group_table)

2.  prediction = predict(dataspace, query_sig, basis,
                         functional, kpoint_integration)

3.  if not verify:
        # trust mode (DESIGN 6.2.1).
        grid_values = [prediction.predicted_kpoint_density]
        policy      = "trust_no_verify"

    elif prediction.is_under_trained:
        # the dataspace is too thin for the predictor to
        # trust its own answer -- fall back to the wide-
        # grid default (7.9).
        grid_values = default_wide_kpoint_density_grid()
        policy      = "wide_grid_no_prior"

    else:
        grid_values = build_verification_grid(
                          prediction.predicted_kpoint_density,
                          prediction.confidence,
                      )
        policy = "verify_around_prediction"

4.  Round each grid value to an integer k-density and
    dedupe (so the 6.2.4 tag parses back to exactly the
    swept value; the 7.9 wide-grid defaults are already
    integers, and build_verification_grid's logspace
    floats round here -- a degenerate grid where rounding
    merged two close points collapses):

        kpd_grid = sorted(set(round(v) for v in grid_values))
        units = [
            build_calc_unit(target, options, kpd = kpd_int)
            for kpd_int in kpd_grid
        ]

    Two-name convention worth pinning here:
    - `kpd` is the makeinput options-dict key (matches
      makeinput.py's argparse dest for `-kpd`).  Used
      anywhere the value is passed to makeinput.
    - `kpt-density` is the display name used inside
      the calc-tag tree (per 6.2.4's tag convention)
      and inside Flight.sweep.varied_axes.  Used
      anywhere the axis appears as a directory level
      or as a sweep-axis name humans inspect.
    The flight-builder helper (6.2.8) is the
    translation point between the two names.

5.  prediction_record = PredictionRecord(
        policy                   = policy,
        predicted_kpoint_density =
            prediction.predicted_kpoint_density
                              if prediction is not None else None,
        confidence               = prediction.confidence
                              if prediction is not None else 0.0,
        is_under_trained         = (prediction.is_under_trained
                              if prediction is not None
                              else True),
        neighbor_entry_ids       = prediction.neighbor_entry_ids
                              if prediction is not None else [],
        predicted_gap            = prediction.predicted_gap
                              if prediction is not None else None,
        predicted_magnetization  =
            prediction.predicted_magnetization
                              if prediction is not None else None,
        system_type              = system_type,
        feature_vector           = query_sig,
        basis                    = basis,
        functional               = functional,
        kpoint_integration       = kpoint_integration,
    )

    The last three fields -- the (basis, functional,
    kpoint_integration) sub-model the prediction was made
    under -- are recorded ONLY here, on the per-structure
    record; they are deliberately NOT also copied into the
    flight-level `sweep.fixed_axes` (6.2.9).  This is the
    single home for the sub-model, which both lets a producer
    fold many structures into one combined flight even when
    they do NOT share a sub-model -- each structure's harvest
    reads its own sub-model back from its own record (7.8
    step 3f) -- and avoids the confusion of the same fact
    living in two places.

6.  flight = Flight(
        units = units,
        sweep = SweepRecord(
            varied_axes = ("kpt-density",),
            fixed_axes  = {},
        ),
        ...
    )
    attach_prediction_record(flight, prediction_record)
    The `sweep` field (DESIGN 6.2.1) makes
    serialize_flight emit [flight.sweep], so harvest
    (7.8 step 3a) recovers the varied axis without parsing
    run-dir paths.  `fixed_axes` is left empty: the sub-model
    that used to live here now rides on the per-structure
    record (above), so a single-structure and a combined
    multi-structure flight share one shape and the sub-model
    is never duplicated (6.2.9).  (`fixed_axes` remains a
    general SweepRecord field for any future axis a flight
    genuinely holds constant across every unit; it simply has
    no v1 occupant.)

7.  return flight, prediction_record
```

**The verification-grid widening function.**  Now driven
by the predictor's `confidence` rather than a chemistry-
similarity score.  Same shape as before; the semantic
input is different:

```
def build_verification_grid(center: float,
                            confidence: float) -> list[float]:
    """Return a list of k-density values to sweep around
    `center`, with grid width scaling inversely with
    predictor confidence.
    """
    # Width is the multiplicative span: 1.5 means values
    #   from center/1.5 to center*1.5.
    width    = 1.2 + 1.5 * (1.0 - confidence)
    # Number of points scales similarly.
    n_points = round(3 + 4 * (1.0 - confidence))

    # Logarithmically spaced for symmetric coverage.
    lo, hi = center / width, center * width
    return logspace(lo, hi, n_points)
```

Behavior at the extremes:

- `confidence = 1.0` (perfect match, neighbors agree):
  width = 1.2, 3 points, span [center/1.2, center*1.2].
  Tight verification that the prior still holds.
- `confidence = 0.7` (good match, modest spread):
  width = 1.65, ~4 points.
- `confidence = 0.3` (neighbors disagree significantly):
  width = 2.25, 6 points, span [center/2.25, center*2.25].
  Wide enough that if the prediction was a poor guide,
  the true converged point is still likely in range.

The exact constants (`1.2`, `1.5`, `3`, `4`) are starting
heuristics; calibration after the seed flight may
adjust them.  They are tunable knobs in
`src/scripts/kaleidoscope/`, kept in the one function so
calibration is a one-file change.

**The prediction record** is persisted alongside the
flight (in `flight.toml` as `[flight.predictions.<id>]`,
keyed by structure id so one flight can carry many; 6.2.9)
so the harvest hook (7.8) can recover the predicting
neighbors and the confidence score that drove the grid
choice.  Without it, the harvested
`predictor_confidence` and `predictor_neighbor_ids`
fields would be unrecoverable.

**Dispatching the climb: from a mesh to a run.**  The climb
searches in mesh space (3.12), so the unit it dispatches names an
explicit mesh, not a density.  makeinput already accepts one: the
`scfkp = [a, b, c]` option writes a style-code-1 k-point file
(axial counts, shift, and point operations), and imago resolves its
own symmetry shift and irreducible-wedge reduction from those counts
exactly as it would for a density-selected mesh (2.4).  The
requested axial counts therefore ARE the resolved full mesh -- there
is no density-to-mesh rounding to invert -- which is the whole
reason the climb can search in mesh space (3.12.1).

Two-name convention, mirroring the density path's `kpd` /
`kpt-density` above:

- `scfkp` is the makeinput options-dict key (its argparse dest),
  carrying the three counts wherever the value reaches makeinput.
- `kpt-mesh` is the display name in the calc-tag tree (6.2.4) and in
  `Flight.sweep.varied_axes`.  A unit's swept value renders as the
  single tag component `kpt-mesh-<a>-<b>-<c>` (e.g. `kpt-mesh-4-4-4`)
  and reads back to the count triple by the inverse; the
  hyphen-separated counts stay slug-safe because axial counts are
  always positive integers.

Reading a rung back needs two facts from each completed run's
`result.toml` (6.1.2): `total_energy` is the rung's energy (the
basis the flatness test normalizes to eV per atom, 7.8 step 3c) and
`kpoint_mesh` is the resolved axial counts.  Because an explicit
mesh is honoured exactly, `kpoint_mesh` must equal the requested
mesh; the adapter asserts this, so a makeinput or imago change that
silently altered the mesh is caught rather than mis-recorded.  (It
is the same resolved-mesh line whose companion `RESOLVED_KP_CLASSES`
emit validates the producer's axis-class port, 2.7.)

**The climb dispatcher.**  The climb's dispatcher (3.12.5) is a
thin producer-side adapter over the ordinary dispatch layer,
exposing two calls the climb loop drives (4e.5).  `send(mesh_lists)`
takes `{material: [mesh, ...]}`, builds one CalcUnit per mesh
(below), appends them to the one Flight that spans the whole climb,
runs the driver-side prepare pass on just those new units, and
launches them without waiting (`send_off`, 6.2.3).  `next_rung()`
blocks until the next rung lands (`collect_next`, 6.2.3), reads its
completed unit's `(mesh, total_energy)` into a rung, and returns
`(material, rung)` -- or `(material, FAILED)` for a unit that did
not complete.  Because one Flight spans the climb and its unit list
accretes as rungs are decided, `flight.toml` records every rung
asked for; the dispatch core stays domain-ignorant (Principle 12),
running whatever units it is handed.  A mesh already run is a cache
hit (6.2.5), so re-launching it costs nothing and the climb never
has to track what it has already run.

**Splitting the builder.**  The density-era flight builder (6.2.8;
the algorithm above) does prediction AND grid-laying in one call.
The climb separates the two, because it seeds from the prediction
but lays its own rungs:

- `predict_kpoint_density` runs steps 1-2 and 5 above -- the query
  signature, the predictor call, and the per-structure
  `PredictionRecord` -- and returns the predicted density,
  confidence, under-trained flag, and record.  The producer uses the
  density to seed the climb (3.12.4) and the confidence to pick the
  dispatch mode and the persistence (3.12.6); the record travels to
  the harvest as a plain dict the producer stamps per solid (7.8).
- `build_mesh_unit` builds one explicit-mesh CalcUnit -- the `scfkp`
  option, the `kpt-mesh` tag, and the same cache identity (6.2.1)
  the density units used -- and the dispatcher calls it once per
  mesh as the climb sends it.

The single-call grid builder was the density-era special case the
climb generalizes: its confidence-widened grid becomes the confident
mode's small fixed grid (3.12.5).  The producer now drives the climb,
so that builder is retired; `predict_kpoint_density` and
`build_mesh_unit` are the two pieces that remain.

**A rung that fails to run.**  A unit that does not complete has no
`result.toml`, hence no energy, so the adapter returns only the rungs
that completed.  A still-active material that asked to run a mesh and
did not get it back cannot climb further, so the producer stops it as
NON_CONVERGED with a run-failure reason -- distinct from a ceiling
stop (3.12.3) -- and the round loop moves on.  This keeps the loop
from re-dispatching a failing mesh forever.  It is deliberately not a
retry: recovering a flaky run is the runner's and the custodian's
job, above the domain-ignorant dispatch layer (Principle 12), not the
climb's.

