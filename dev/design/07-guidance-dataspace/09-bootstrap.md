### 7.9 Bootstrap and Day-1 Behavior

The dataspace starts empty.  Several things must work
gracefully in that state and as the dataspace fills.

**Empty-dataspace prediction.**  `predict(dataspace,
query, basis, functional, kpoint_integration)` over an
empty Dataspace returns
`PredictionResult(is_under_trained = True, ...)`.  The
flight-builder helper (DESIGN 6.2.8) then falls back to
the wide-grid default per 7.7 step 3.  The under-trained
path is unified with the no-sub-model and the sparse-
sub-model paths -- 7.6's step 2 fallback decides under
which conditions `is_under_trained` is set.

**Canonical entries for non-crystalline system_types.**
For amorphous, nanostructure, and molecular system_types,
the dataspace ships with one or two **canonical entries
seeded by hand** at day-1 (`source = "manual"`) so the
predictor can return something useful immediately.
Justification: k-density for these system_types is set
by the cell-volume convention to ~Gamma-only regardless
of chemistry, so a single canonical entry per non-
crystalline system_type captures essentially all the
information the predictor needs.  The canonical entries
are committed to git as part of the day-1 deliverable:

```
share/historicalGuidanceDB/entries/amorphous/
  amorphous-canonical.toml      # kpd = 25.0
share/historicalGuidanceDB/entries/nanostructure/
  nanostructure-canonical.toml  # kpd = 25.0
share/historicalGuidanceDB/entries/molecular/
  molecular-canonical.toml      # kpd = 1.0 (Gamma-only)
```

These manual entries carry empty composition_vector
(all zeros) and empty lattice_family -- the predictor
treats them as "the canonical answer for this
system_type."  Day-1 the predictor's non-crystalline
path simply returns the matching canonical entry
verbatim; future evidence may refine them.

**The wide-grid default** (crystalline only, used when
no usable predictor exists):

```
default_wide_kpoint_density_grid() = [
    25.0, 50.0, 100.0, 150.0, 200.0,
    250.0, 300.0, 400.0,
]
```

Eight points spanning a factor of 16, chosen to bracket
the k-density range commonly seen across published OLCAO
results.  This is deliberately broader than any "verify
around a prediction" grid: with no usable predictor, the
flight has to find the converged point unaided.  The
list lives in the flight-builder helper, not in the
dataspace itself (an empty crystalline subtree means no
dataspace content to consult).

**On the chicken-and-egg with Principle 11.**  Hardcoding
the wide-grid default is in mild tension with Principle
11 ("scripts must never silently encode 'experience' as
hardcoded constants").  The justification is that this
list is the *seed* the dataspace starts from, not a knob
meant to encode operating experience: by definition it
cannot itself live in the dataspace when the dataspace
is what is empty.  The list is documented here, kept
short and inspectable, and is *not* updated by
harvested entries.  Once the dataspace's crystalline
subtree holds even a few entries the predictor can use,
the wide-grid path becomes the rare under-trained
fallback rather than the dominant code path -- and the
moment a curator finds the bracket inadequate they can
edit the list explicitly with full audit trail.

**Non-convergence at the top of the grid -- failure mode
and recovery.**  Both the wide-grid default and the
verify-around-prediction grid can fail to converge within
their swept bounds.  Two distinct shapes:

- *Wide-grid default fails to converge.*  The candidate
  system requires a k-density above 400.0.  Diagnostic:
  the energy is still moving between the top two grid
  points.  The harvest hook (7.8) logs a warning, tags
  the flight with `prediction_mismatch = true`, and
  SKIPs the structure -- no entry is staged.  The user
  re-runs with a manually-extended grid (e.g., adds
  `kpoint_density = 600.0` to the flight builder's
  options), the second flight converges, and the
  staged entry then carries the higher value as the
  canonical k-density for that signature.  No automatic
  retry is built in for v1: silent re-dispatch with
  widened bounds would couple kaleidoscope to a notion
  of "still exploring" that Principles 9 and 12
  deliberately avoid.
- *Verify-around-prediction fails to converge.*  The
  prediction was wrong enough that the converged point
  fell outside the widened grid (7.7's
  `build_verification_grid`).  Same diagnostic: energy
  still moving at one end.  Same recovery: harvest hook
  SKIPs and tags `prediction_mismatch = true`.  Many
  such mismatches against the same neighbor set (the
  predictor keeps pointing at neighbors whose value is
  wrong for the queries that follow) signal that one or
  more of those neighbors is misleading and may warrant
  manual attention (delete-and-re-seed) on review.

The principle: **kaleidoscope dispatches once per
CalcUnit and reports.**  Multi-attempt convergence-finding
loops live in Python on the client side, not inside
kaleidoscope.  A researcher (or future tier-3 custom
wingbeat) wraps the dispatch in a re-run loop when needed;
the core stays single-shot.

**The seed flight (TODO C75).**  The first useful
entries for the crystalline subtree come from a
deliberate stratified seed run: ~150-250 calculations
spanning element-group pairs and common stoichiometry
patterns (binary AB, A2B, ABO3 perovskite, etc.) so the
predictor has broad chemistry coverage from day-2 on.
The seed flight uses the wide-grid default per
structure, runs through kaleidoscope, and feeds into the
`--auto-promote` rule of `guidance_promote.py` (7.8)
which lets the curator review only the ~20% outliers
rather than all 250.  Once the seed lands, the C48.3
producer (the first major consumer) sees confident
predictions for most reference solids it converges and
contributes its own entries on top.

**Manual seeding.**  Curators may write entries by hand
(`source = "manual"`) at any point: a researcher who has
converged TiO2-rutile in past work may seed it directly.
Manual entries are subject to the same schema validation
as harvested entries.  They are written directly to
`entries/<system_type>/`, skipping the staging step.

**Schema-version migration.**  When the schema bumps to
v2, `guidance_migrate.py` reads every v1 entry, applies
the v1 -> v2 transformation, and writes the v2 form back
in place.  Old entries are not discarded.  Parallel to
the DESIGN 5.7 build discipline.

