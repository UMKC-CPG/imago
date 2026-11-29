#### 6.2.9 Multi-structure flights: per-structure prediction and run kinds

6.2.8 builds a flight for *one* structure.  A producer
that runs a *set* of structures -- the initial-potential
builder (5.7), and any later survey over many systems --
wants all their runs dispatched as one flat batch (a
single cluster submission, not one per structure).  Two
small additions to the 6.2.1 model let a single flight
carry many structures without losing per-structure
meaning.

**Per-structure prediction.**  A single structure has one
`PredictionRecord`.  For a set of structures a lone
record on the flight is wrong: each structure has its own
predicted operating point, its own confidence, and --
decisively -- its own `system_type`, which determines how
that structure's feature signature is computed.  A
multi-structure flight therefore carries a *mapping* from
structure id to prediction:

```
metadata["predictions"][<structure_id>] = PredictionRecord
```

The single-structure builder (6.2.8) produces a one-entry
mapping, so the single and multi cases share one shape and
the old singleton key is retired.  The harvester already
groups runs by structure id (6.2.6), so when it processes a
structure's group it looks that id up in the mapping; the
flight-wide trust check of 6.2.6 becomes a per-structure
check.

**Per-structure sub-model.**  The (basis, functional,
kpoint_integration) sub-model travels on the per-structure
`PredictionRecord` for the same reason `system_type` does:
in a combined multi-structure flight these axes can differ
per structure (5.7 allows a manifest to set them per
reference solid), so a single flight-level value is wrong.
The sub-model is recorded on the per-structure record and
*only* there -- it is deliberately not also written into
`sweep.fixed_axes`, even for a single-structure flight where
the three would be genuinely constant.  Storing the same
fact in two places invites both drift (the two copies
disagreeing after a later edit) and reader confusion (which
copy is authoritative?), so the design keeps exactly one
home.  The builder receives that sub-model as a dedicated
`submodel` dict, deliberately separate from the tool-facing
`options` it forwards to makeinput and imago (6.2.8 /
6.2.10): the three physics names are a prediction input, not
a tool setting.  The guidance harvest (7.8 step 3f) reads each
structure's sub-model back from *its own* record; a flight
with no record for a structure does not yield that
structure's sub-model and so cannot be harvested into the
dataspace (7.8).  (Three resolutions were weighed: require
one uniform sub-model per producer run; carry the three axes
per record; or a per-structure `fixed_axes` map.  The
per-record form was chosen -- the record already travels per
id and the prediction *was* made under that sub-model, so it
is the record's natural home, and it keeps the per-solid
override 5.7 grants.  `sweep.fixed_axes` remains a general
SweepRecord field for any future axis a flight truly holds
constant across every unit, but in v1 it has no occupant.)

**The mode rides on the prediction.**  A `PredictionRecord`
already names which grid path produced it in its `policy`
field.  That field *is* the per-structure convergence mode,
and a producer may choose it independently per structure:

- `wide_grid_no_prior` -- a broad sweep, used when guidance
  has no usable prior.
- `verify_around_prediction` -- a narrow sweep centred on
  the predicted value.
- `trust_no_verify` -- a single calculation at the predicted
  value; no sweep.
- `curator_override` -- a single point, or a tight sweep,
  centred on a value the curator pinned by hand (the 5.7
  `kpoint_spec` override; this mode bypasses the predictor).

This is the "broad / narrow / none / override" choice made
once per structure -- the nested-loop shape: one outer list
of structures, each with its own inner convergence strategy.

**Run kind.**  A flight may hold runs that are *not*
convergence-sweep points.  The initial-potential builder,
for one, also dispatches a structure-only
`imago -loen -scf no` run per declared fingerprint (5.7),
which the convergence harvester must not mistake for a grid
point.  So every `CalcUnit` carries a `kind` label -- a
short string the dispatch core stores and round-trips but
never interprets (Principle 9) -- and each harvester
consumes only the kinds it understands:

- `kind = "convergence"` -- a k-density grid point; read by
  the historical-guidance harvester (k-density + gap) and by
  the initial-potential harvester (converged potential).
- `kind = "fingerprint"` -- a structure-only loen run; read
  by the fingerprint harvester.

The default kind is `"convergence"`, so an ordinary
single-purpose sweep needs no annotation; only the extra
runs are tagged.  The convergence harvester selects
`kind == "convergence"` before grouping, which is why a
fingerprint run that shares its structure's id no longer
pollutes the grid.

*Why a label rather than a tag convention.*  One could
instead infer "is this a sweep point?" by parsing each
run's `<calc>` tag against the flight's varied axis (6.2.4)
-- a `kpt-density-200` tag is a sweep point, a
`loen-bispec-...` tag is not.  That works for today's two
kinds but is implicit string-matching; an explicit `kind`
reads plainly to a student and extends to a third kind
without new parsing rules.

**Harvest is general (6.2.6 restated).**  "Harvest" is the
general act of walking a finished flight and pulling out a
*specific* result; the swept k-density is only one target.
The same finished flight feeds several harvesters -- the
historical-guidance harvester (k-density), the
initial-potential harvester (potential), the fingerprint
harvester (descriptor) -- each selecting its `kind` and,
where it needs the prediction, indexing
`metadata["predictions"]` by structure id.  The dispatch
core stays domain-ignorant throughout.

