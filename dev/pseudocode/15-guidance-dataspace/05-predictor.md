### 15.5 Predictor predict() (DESIGN 7.6)

`predict` switches on system_type: non-crystalline returns
the canonical entry; crystalline runs the two-stage k-NN.
It always returns a `PredictionResult` (never None); the
`is_under_trained` flag plus `confidence` tell the caller
how seriously to take it (DESIGN 7.4).

```
function predict(dataspace, query, basis, functional,
                 kpoint_integration):
    pool = dataspace.entries_by_system_type.get(
               query.system_type, [])

    if query.system_type in NON_CRYSTALLINE_TYPES:
        return predict_non_crystalline(pool)

    entries, under_trained = select_submodel(
        pool, basis, functional, kpoint_integration)
    if under_trained:
        # No usable sub-model: the caller (15.6) falls back
        # to the wide-grid default (DESIGN 7.9).  The
        # density field is unused in this branch.
        return PredictionResult(
            predicted_kpoint_density = 0.0,
            confidence               = 0.0,
            is_under_trained         = True,
            neighbor_entry_ids       = (),
            predicted_gap            = None,
            predicted_magnetization  = None)

    pgap, pmag, conf1, n1 = stage1(query, entries)
    pkpd, conf2, n2       = stage2(pgap, pmag, entries)
    return PredictionResult(
        predicted_kpoint_density = pkpd,
        confidence               = conf1 * conf2,
        is_under_trained         = False,
        neighbor_entry_ids       = dedup(n1 + n2),
        predicted_gap            = pgap,
        predicted_magnetization  = pmag)
```

```
function predict_non_crystalline(pool):
    # k-density is set by the cell-volume convention, not
    # chemistry, so the single hand-seeded canonical entry
    # (DESIGN 7.9) captures essentially all the signal.
    canon = [e for e in pool if e.source == "manual"]
    if len(canon) == 0:
        return PredictionResult(
            0.0, 0.0, True, (), None, None)  # under-trained
    # Day-1 there is exactly one; if several accumulate, the
    # most recent canonical wins (deterministic by
    # generated_at).
    entry = max(canon, key = lambda e: e.generated_at)
    return PredictionResult(
        predicted_kpoint_density = entry.measured.kpoint_density,
        confidence               = 1.0,
        is_under_trained         = False,
        neighbor_entry_ids       = (entry.entry_id,),
        predicted_gap            = None,
        predicted_magnetization  = None)
```

Sub-model selection is the
(basis, functional, kpoint_integration) ->
functional-family -> overall-pool fallback chain of DESIGN
7.6 step 2.  `is_under_trained` is set only when even the
overall pool is too thin.

```
function select_submodel(pool, basis, functional,
                         kpoint_integration):
    # 1. Exact (basis, functional, kpoint_integration)
    #    sub-model.
    exact = [e for e in pool
             if e.context.basis == basis
             and e.context.functional == functional
             and e.context.kpoint_integration
                 == kpoint_integration]
    if len(exact) >= min_submodel_entries:
        return exact, False

    # 2. Most-populous (basis, functional) sub-model within
    #    the same functional family (DESIGN 7.6: (mb,gga-pbe)
    #    -> (fb,gga-pbe)).
    fam = functional_family(functional)
    family = [e for e in pool
              if functional_family(e.context.functional) == fam]
    best = most_populous_submodel(family)
    if len(best) >= min_submodel_entries:
        return best, False

    # 3. The whole system_type pool, context ignored.
    if len(pool) >= min_submodel_entries:
        return pool, False

    # 4. Too thin everywhere -> under-trained.
    return pool, True

function functional_family(functional):
    # v1: the token before the first hyphen ("gga-pbe" ->
    # "gga", "lda" -> "lda").  Whether functional/basis are
    # sub-models or features is open (DESIGN 7.10); isolating
    # the rule here makes that a one-line change.
    return functional.split("-")[0]

function most_populous_submodel(entries):
    # Group by (basis, functional); return the largest group.
    groups = group_by(entries,
        key = lambda e: (e.context.basis, e.context.functional))
    if len(groups) == 0:
        return []
    return max(groups.values(), key = len)
```

The two k-NN stages share one inverse-distance-weighted
helper.  Weights are `1 / (d + distance_floor)`, normalized to
sum to 1.0, so an exact match dominates without dividing by
zero.

```
function knn_weights(entries, distance_of):
    # distance_of(entry) -> float >= 0.  Returns the
    # neighbor_count nearest as (entry, weight) pairs.
    scored = sort(entries, key = distance_of)        # ascending
    nearest = scored[: min(neighbor_count, len(scored))]
    raw = [1.0 / (distance_of(e) + distance_floor)
           for e in nearest]
    total = sum(raw)
    return [(e, r / total) for e, r in zip(nearest, raw)]
```

```
function stage1(query, entries):
    # Chemistry -> electronic character.  d1 combines the
    # composition L2 distance with the lattice-family one-hot
    # term, the latter halved so a full mismatch maps to the
    # same [0,1] range as composition (DESIGN 7.6 step 3).
    function d1(e):
        composition_sq = sum_sq(
            sub(query.composition_vector,
                e.signature.composition_vector))
        lattice_sq = sum_sq(
            sub(query.lattice_onehot,
                e.signature.lattice_onehot))
        return sqrt(composition_weight * composition_sq
                    + lattice_family_weight * lattice_sq / 2.0)

    nbrs = knn_weights(entries, d1)
    pgap = sum(w * e.measured.gap_ev   for e, w in nbrs)
    pmag = sum(w * intensive_mag(e)    for e, w in nbrs)
    # Confidence_1 from the weighted gap variance (7.6).
    var = sum(w * (e.measured.gap_ev - pgap) ** 2
              for e, w in nbrs)
    conf1 = exp(-sqrt(var) / gap_confidence_scale)
    return pgap, pmag, conf1, [e.entry_id for e, _ in nbrs]
```

`intensive_mag(e)` is the entry's net moment per atom --
`abs(e.measured.total_magnetization) / e.context.cell_atom_count`
(Bohr magnetons per atom) -- the predictor's spin-character
feature (DESIGN 7.6).  It is per-atom (intensive, so a cell and
its supercell compare equal), taken in magnitude (the up/down
labeling is arbitrary), and built from the measured moment
rather than `spin_polarization` (which imago never surfaces, so
it is always 0.0).

```
function stage2(pgap, pmag, entries):
    # Electronic character -> k-density.  d2 uses the
    # PREDICTED character (from stage 1), not the query's
    # chemistry: "find calcs whose gap-and-magnetization look
    # like what this query is likely to produce"
    # (DESIGN 7.6 step 4).
    function d2(e):
        gap_term = (gap_weight
                    * (pgap - e.measured.gap_ev) ** 2
                    / gap_distance_scale ** 2)
        mag_term = (magnetization_weight
                    * (pmag - intensive_mag(e)) ** 2
                    / magnetization_distance_scale ** 2)
        return sqrt(gap_term + mag_term)

    nbrs = knn_weights(entries, d2)
    pkpd = sum(w * e.measured.kpoint_density for e, w in nbrs)
    var = sum(w * (e.measured.kpoint_density - pkpd) ** 2
              for e, w in nbrs)
    conf2 = exp(-sqrt(var) / kpoint_density_confidence_scale)
    return pkpd, conf2, [e.entry_id for e, _ in nbrs]
```

