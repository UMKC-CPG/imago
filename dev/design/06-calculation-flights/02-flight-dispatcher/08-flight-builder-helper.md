#### 6.2.8 Flight-builder helper for predict-then-verify

> **Where the producer's k-point convergence lives now.**  The
> producer drives k-point convergence through the adaptive mesh
> climb (DESIGN 3.12, producer flow in 5.7), which predicts in
> density but searches in mesh.  The one-shot density-grid builder
> `build_kpoint_convergence` this subsection designed is retired:
> DESIGN 7.7 documents its split into `predict_kpoint_density`
> (predict only) plus the climb machinery (`build_mesh_unit` per
> rung; `mesh_climb` drives the search).  The verification-grid
> design below is retained as the rationale the climb inherits --
> predict a converged operating point, then verify around it --
> now realized by a mesh search rather than a fixed grid of
> densities.

This subsection designs the **first option-axis builder
helper** living inside `src/scripts/kaleidoscope/`: a
small factory function that turns "a structure plus an
options dict plus a loaded `Dataspace` (DESIGN 7.4)" into
a flight of `CalcUnit`s laid out as a verification grid
around the predictor's predicted operating point.  It is
the corollary-of-Principle-12 builder split mentioned in
the 6.2 intro: option-axis sweeps live here, and this is
the first.  Structure-axis sweeps live elsewhere
(`structure_control`, acquisition) and are not in
kaleidoscope's scope.

**Why this helper is in kaleidoscope's package and not
upstream.**  Domain awareness creeps in along three axes
when building such a flight: which guidance entry to
consume, how wide to make the verification grid, and how
to spell the per-grid-point `<calc>` tag (6.2.4).  The
first two are the historical-guidance DB's contract
(DESIGN 7), the third is kaleidoscope's tag convention
(6.2.4).  Placing the helper inside
`src/scripts/kaleidoscope/` keeps Principle 12 honest:
the dispatch *core* (6.2.1-6.2.7) is dumb and stays so;
the *helper* is a separate optional convenience that
domain-aware clients can call.  A client building
sweeps without using the DB skips the helper and
constructs `CalcUnit`s directly.

**Inputs and outputs.**

```
build_kpoint_convergence(
    structure,                 # StructureControl or skl path
    options,                   # dict of non-swept RUN SETTINGS in
                               #   each tool's own coded vocabulary:
                               #   scf_basis, xccode, scfkpint,
                               #   converg, kpshift, ... held fixed
                               #   across the grid and copied
                               #   verbatim into every CalcUnit.
                               #   Carries NO physics-name keys and
                               #   no bookkeeping -- every key is a
                               #   real tool input, and the wingbeat
                               #   forwards it as-is (DESIGN 6.2.10).
    dataspace,                 # Dataspace loaded by
                               #   guidance_db.load() from
                               #   share/historicalGuidanceDB/
                               #   (DESIGN 7.4)
    system_type,               # "crystalline" / "amorphous"
                               #   / "nanostructure" /
                               #   "molecular" (DESIGN 7.2)
    submodel,                  # dict of the three physics-name
                               #   choices the predictor and the
                               #   PredictionRecord speak: "basis",
                               #   "functional", "kpoint_integration"
                               #   (DESIGN 7.6 step 2).  Kept OUT of
                               #   `options` because makeinput would
                               #   reject these names -- they are a
                               #   prediction input, not a tool
                               #   setting (DESIGN 6.2.10).
    verify       = True,       # False -> trust mode (see
                               #   6.2.1 trust-mode note)
    id           = None,       # flight-level unit id; if
                               #   None, derived from
                               #   structure path
    center       = None,       # curator-pinned k-density
                               #   (6.2.9): bypass the
                               #   predictor and build the
                               #   grid around this value
    root         = "",         # workspace root for the
                               #   returned flight; "" lets a
                               #   multi-structure producer
                               #   supply the shared root when
                               #   merging the per-structure
                               #   flights
)  ->  (Flight, PredictionRecord)
```

**Algorithm sketch.**

```
1.  Compute the query signature for the structure per
    DESIGN 7.4 (if `structure` is a path, load it into a
    StructureControl first):
        query_sig = compute_signature(structure,
                        system_type, dataspace.group_table)
    This builds the 13-d composition vector and (for
    crystalline) the lattice-family one-hot; system_type
    is fixed by argument.

2.  Query the predictor (skipped entirely when `center`
    is given -- the curator override consults no history).
    `predict` is the DESIGN 7.4 free function over the
    loaded Dataspace, not a method on a `db` object; the
    (basis, functional, kpoint_integration) sub-model is
    read from the `submodel` dict (DESIGN 7.6 step 2), NOT
    from `options` -- those physics names never enter the
    tool-facing options (DESIGN 6.2.10):
        result = predict(dataspace, query_sig,
                         submodel["basis"],
                         submodel["functional"],
                         submodel["kpoint_integration"])

    `result` is a PredictionResult (DESIGN 7.4) carrying
    the predicted converged k-density, a combined
    confidence score (stage-1 x stage-2 variance, DESIGN
    7.6), an `is_under_trained` flag, the intermediate
    `predicted_gap` / `predicted_magnetization`, and the
    neighbor entry_ids that produced the prediction.

3.  Decide the verification grid:

      if center is not None:
          # curator override (6.2.9): a tight verify grid
          #   centred on the pinned density, or a single
          #   point when not verifying.  No prediction.
          result      = None
          grid_values = (build_verification_grid(center, 1.0)
                         if verify else [center])
          policy      = "curator_override"

      elif not verify:
          # trust mode: one CalcUnit at the predicted
          #   value, no widening.
          grid_values = [result.predicted_kpoint_density]
          policy      = "trust_no_verify"

      elif result.is_under_trained:
          # no useful prior; wide-grid fallback
          #   (DESIGN 7.9).
          grid_values = default_wide_kpoint_density_grid()
          policy      = "wide_grid_no_prior"

      else:
          # predict-then-verify with variance-aware
          #   widening (DESIGN 7.7).
          grid_values = build_verification_grid(
                          result.predicted_kpoint_density,
                          result.confidence,
                       )
          policy      = "verify_around_prediction"

4.  Round and dedupe the grid to integer k-densities,
    then build one CalcUnit per value.  Each value is an
    integer in BOTH the makeinput `kpd` option and the
    `kpt-density-<int>` tag, so the on-disk tag parses
    back to exactly the swept value (6.2.4
    bidirectionality).  The wide-grid defaults (DESIGN
    7.9) are already integers; build_verification_grid's
    logspace floats round here.  Deduping collapses a
    degenerate grid where rounding merged two close
    logspace points:

      kpd_grid = sorted(set(round(v) for v in grid_values))
      units = []
      for kpd_int in kpd_grid:
          unit_options = dict(options)         # tool-only:
                                               #   forwarded as-is
          unit_options["kpd"] = kpd_int        # makeinput
                                               #   options key
          calc_axes = {"kpt-density": kpd_int} # tag-tree
                                               #   display name
          units.append(CalcUnit(
              id        = id,
              calc      = build_calc_tag(calc_axes),
              structure = structure,
              options   = unit_options,
              wingbeat  = "imago",
              kind      = "convergence",       # default role
              key_fields = standard_key_fields(),
          ))

    `build_calc_tag(calc_axes)` returns a
    `tuple[str, ...]` of `<axis>-<value>` directory
    components -- the on-disk representation of the
    sweep position per CalcUnit.calc (6.2.1) and the
    tag-tree convention (6.2.4).  In v1 it is the single
    `("kpt-density-<int>",)` component: one varied axis.

5.  Assemble the PredictionRecord -- the full field set,
    identical to DESIGN 7.7 step 5 and matching the
    [flight.predictions.<id>] fields the harvest hook
    recovers (DESIGN 7.8).  In predict mode `predict()`
    always returns a PredictionResult (never None, DESIGN
    7.4), so no None-guards are needed; the under-trained
    case is carried by `is_under_trained`:

      prediction_record = PredictionRecord(
          policy                   = policy,
          predicted_kpoint_density =
              result.predicted_kpoint_density,
          confidence               = result.confidence,
          is_under_trained         = result.is_under_trained,
          neighbor_entry_ids       = result.neighbor_entry_ids,
          predicted_gap            = result.predicted_gap,
          predicted_magnetization  =
              result.predicted_magnetization,
          system_type              = system_type,
          feature_vector           = query_sig,
          basis                    = submodel["basis"],
          functional               = submodel["functional"],
          kpoint_integration       =
              submodel["kpoint_integration"],
      )

    The (basis, functional, kpoint_integration) sub-model
    enters the helper as the separate `submodel` dict and is
    recorded ON the per-structure record and ONLY there -- it
    is neither copied into the flight-level `fixed_axes`
    (6.2.9) nor mixed into the tool-facing `options`, so the
    same fact never lives in two places and makeinput never
    sees a physics name it would reject (DESIGN 6.2.10).  This
    is what keeps a combined multi-structure flight whose
    structures use different sub-models harvestable: each
    structure's harvest reads its own sub-model from its own
    record (6.2.9; DESIGN 7.8 step 3f).

    In curator-override mode (`center` given) there is no
    `result`: the record instead documents the pinned value
    -- `predicted_kpoint_density = center`, `confidence =
    1.0`, `is_under_trained = False`, empty
    `neighbor_entry_ids`, and `None` predicted character --
    with `feature_vector = query_sig` and the three sub-model
    axes still recorded.

6.  Record the sweep shape so serialize_flight emits
    the [flight.sweep] block (PSEUDOCODE 13.1) and the
    harvest hook can recover the varied axis without
    re-deriving it from run-dir paths (DESIGN 7.8 step
    3a).  In v1 the single varied axis is k-density;
    `fixed_axes` is empty -- the sub-model the run used is
    carried on the per-structure record (step 5), not
    duplicated here (6.2.9):

      sweep = SweepRecord(
          varied_axes = ("kpt-density",),
          fixed_axes  = {},
      )

    Return (Flight(units=units, sweep=sweep, ...),
    prediction_record).  The helper attaches
    `prediction_record` to the Flight under
    `metadata["predictions"][id]` (a one-entry mapping for
    a single structure; 6.2.9) so the harvest hook (DESIGN
    7.8) recovers it from [flight.predictions.<id>] in
    flight.toml.  A multi-structure producer merges these
    one-entry mappings into a combined flight.
```

**Trust mode and the harvest contract.**  When
`verify=False` the helper builds a single-unit flight.
The producer (or any caller) still harvests the
converged potential or other deliverables from that one
run.  Per 6.2.1, trust-mode harvest does *not* auto-stage
a new guidance entry -- a single converged calculation
is weaker evidence than a converged grid, and the user
asked for trust, not for new evidence.  A curator who
wants the trusted value reinforced into the dataspace
can stage it manually per DESIGN 7.4 / 7.8.

**Cross-references.**  The pieces this helper coordinates:

- DESIGN 7.4 -- signature computation
  (`compute_signature`, returning a `Signature`) and the
  `predict(dataspace, query, basis, functional,
  kpoint_integration)` free function (not a method on a
  `db` object).
- DESIGN 7.6 -- the k-NN regression `predict()` runs over
  the dataspace, with the variance-aware confidence.
- DESIGN 7.7 -- `build_verification_grid` widening
  function.
- DESIGN 7.9 -- `default_wide_kpoint_density_grid` and
  the under-trained / no-prior fallback path.
- 6.2.4 -- the `<calc>` tag convention this helper's
  `build_calc_tag` emits.
- 6.2.6 -- the harvest handoff that consumes the
  `PredictionRecord` to write back into the dataspace.

**Single varied axis in v1.**  `build_kpoint_convergence`
sweeps exactly one axis -- k-density -- so `Flight.sweep`
always has `varied_axes = ("kpt-density",)` and every
`CalcUnit.calc` is a one-element tuple.  This matches
DESIGN 7.2's "exactly one verified target" and DESIGN
7.7's single-axis grid.  An earlier draft carried an
`extra_axes` parameter for additional swept axes, but its
sketch conflated a constant tag-level (dict `.update`)
with a true Cartesian sweep and was dropped; genuine
multi-axis sweeps belong in a future helper (next
paragraph), which can build the nested 6.2.4 tag tree and
a multi-entry `varied_axes`.

**Future option-axis builder helpers** will live alongside
this one (multi-axis sweeps, XANES-target sweeps, basis-
size sweeps), each following the same shape: an upstream
domain-aware library plus a small helper that turns its
query result into a `Flight` with the right tag
convention.  None of those helpers belongs inside the
dispatch core; all of them will share the path conventions
and the `PredictionRecord` mechanism this first helper
establishes.

