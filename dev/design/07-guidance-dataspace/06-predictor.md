### 7.6 Predictor Algorithm

The predictor answers: "given a target system's feature
vector and the (basis, functional) it will be run under,
predict the converged k-density and tell the caller how
confident the prediction is."

The predictor is **k-nearest-neighbor regression with
inverse-distance weighting**, run in **two stages for
crystalline** systems and as a simple per-bucket
canonical for non-crystalline.  The two-stage split for
crystalline exploits the transferability argument from
7.1: chemistry maps to electronic character (stage 1);
electronic character maps to k-density (stage 2).  Each
stage is a separate k-NN, with its own neighbor set,
distance metric, and variance.

**Step 1 -- partition by system_type.**  The Dataspace
(7.4) is partitioned by system_type at load time.  The
predictor first switches on the query's system_type:

- `crystalline`: run the two-stage regression below.
- `amorphous` / `nanostructure` / `molecular`: return the
  canonical entry for that system_type (typically a
  Gamma-floor density driven by the cell-volume
  convention; see 7.9 for the exact day-1 canonical
  values).  Chemistry plays little role here -- the
  density convention dominates -- so the predictor's
  job collapses to a constant.

The rest of this section describes the crystalline path.

**Step 2 -- sub-model selection by (basis, functional,
kpoint_integration).**
The predictor maintains a sub-model per (basis,
functional, kpoint_integration) triple: the k-NN draws only
on entries whose context matches.  Justification: changing
the basis, the functional, or the Brillouin-zone integration
method can shift the converged k-density and the measured
gap meaningfully, and we do not want
interpolation across them to wash out that signal -- a
density converged under analytic tetrahedral integration is
not interchangeable with one converged under Gaussian
smearing.

If the queried (basis, functional, kpoint_integration)
sub-model has fewer than `k_min = 3` entries, the predictor:

- Falls back to the most-populous sub-model under the
  same functional family (e.g. `(mb, gga-pbe, *)` ->
  `(fb, gga-pbe, *)` if mb is sparse).  This degraded
  fallback ignores basis and integration; it is the
  best-effort path when an exact sub-model is too thin.
- If no functional-family fallback exists, falls back
  to the system_type's overall pool (ignoring context).
- If the overall pool also has fewer than `k_min`
  entries, returns
  `PredictionResult(is_under_trained = True, ...)`.

**Step 3 -- Stage 1, chemistry -> electronic character.**
For each entry `E` in the sub-model, define the stage-1
distance to the query `Q`:

```
d1(Q, E) = sqrt(
    w_comp * || Q.composition_vector
              - E.composition_vector ||^2
  + w_latt * || Q.lattice_onehot
              - E.lattice_onehot ||^2 / 2.0
)
```

Both `Q.composition_vector` and `E.composition_vector`
are 13-vectors summing to 1.0 (per schema rule 4), so the
squared Euclidean distance is a well-defined chemistry
similarity in [0.0, 2.0].  Both `Q.lattice_onehot` and
`E.lattice_onehot` are 6-vectors in canonical Bravais
order (cubic, hex, tet, ortho, mono, tri), with exactly
one entry equal to 1.0 and the others 0.0 -- derived from
the entry's `lattice_family` string at
`compute_signature` time (7.4).  The squared Euclidean
distance between two one-hot vectors is 0.0 if they match
and 2.0 if they differ; the `/2.0` normalizes that term
to the same [0.0, 1.0] dynamic range as the
composition-distance contribution, so the `w_latt`
default of 0.25 reads as "lattice contributes up to 25%
of the composition-term weight on a full mismatch."

**Why one-hot for lattice_family rather than a string-
equality test.**  Operationally equivalent for the
single-feature case, but materially more extensible:
adding a second categorical feature later (space-group
class, defect-host indicator, ...) is just a longer
concatenated vector and one more weight, and swapping
the predictor for a fancier model (learned distance,
random forest) treats the one-hot directly as numpy
features without bespoke preprocessing.

Default weights: `w_comp = 1.0`, `w_latt = 0.25`.  These
make composition the dominant signal and let lattice
family separate polytypes (rutile-TiO2 from anatase-TiO2)
without dominating.  Both are tunable; calibration after
the seed flight may shift them.

Find the `k = 5` nearest neighbors by `d1`.  Stage-1
predictions are inverse-distance-weighted means:

```
weights:      w_i = 1.0 / (d1(Q, E_i) + epsilon)
              normalized so sum(w_i) = 1.0
predicted_gap        = sum(w_i * E_i.measured.gap_ev)
predicted_magnetization =
    sum(w_i * |E_i.measured.total_magnetization|
              / E_i.context.cell_atom_count)
```

with `epsilon = 1e-6` to avoid division by zero on an
exact match.

**Why the intensive magnetization (`|M| / N_atoms`) and not
`spin_polarization`.**  The second character feature is a
proxy for "is this a magnetic metal whose Fermi surface needs
a denser mesh."  imago surfaces the magnetic *moment* (the
iteration file's column 6, always written), never a
spin-polarization fraction, so `measured.spin_polarization` is
structurally 0.0 for every harvested entry -- keying on it
would be keying on a dead feature.  The moment itself is
*extensive* (a primitive cell and its N-fold supercell of the
same magnet report N-fold-different totals while needing the
same k-density), so it is divided by the cell atom count to
make it intensive, and taken in magnitude because the up/down
spin labeling is an arbitrary SCF choice.  v1 limitation: an
antiferromagnet has `M = 0` total yet is locally
spin-polarized, so this feature reads it as non-magnetic
(7.10).

Stage-1 **confidence** is derived from the weighted
variance of the neighbors' gap values:

```
gap_variance = sum(w_i * (E_i.measured.gap_ev
                           - predicted_gap)^2)
gap_spread   = sqrt(gap_variance)
confidence_1 = exp(-gap_spread / sigma_gap_ref)
```

with `sigma_gap_ref = 1.0` eV (the gap range over which
the predictor is "comfortably confident").  This gives
`confidence_1` in (0.0, 1.0]: 1.0 when the neighbors
agree perfectly on gap, decaying as they disagree.

**Step 4 -- Stage 2, electronic character -> k-density.**
For each entry `E` in the same sub-model, define a
stage-2 distance over the predicted electronic character:

```
d2(Q, E) = sqrt(
    w_gap  * (predicted_gap - E.measured.gap_ev)^2
              / sigma_gap^2
  + w_spin * (predicted_magnetization
              - |E.measured.total_magnetization|
                / E.context.cell_atom_count)^2
              / sigma_spin^2
)
```

with `sigma_gap = 1.0` eV and `sigma_spin = 0.5` (Bohr
magnetons per atom).  Note the asymmetry: stage 2's
distance uses the **predicted** character (from stage 1),
not the query's chemistry, because the goal is "find
calculations whose gap-and-magnetization look like what
this query is likely to produce."  Default weights:
`w_gap = 1.0`, `w_spin = 0.5`.

Find the `k = 5` nearest neighbors by `d2`.  Predicted
k-density is the inverse-distance-weighted mean:

```
predicted_kpoint_density =
    sum(w_i * E_i.measured.kpoint_density)
```

Stage-2 **confidence** is derived analogously:

```
kpd_variance = sum(w_i * (E_i.measured.kpoint_density
                           - predicted_kpoint_density)^2)
kpd_spread   = sqrt(kpd_variance)
confidence_2 = exp(-kpd_spread / sigma_kpd_ref)
```

with `sigma_kpd_ref = 50.0` (k-points/Bohr^-3 over
which the predictor is "comfortably confident" about
density).

**Combined confidence.**  The two stages compound:

```
confidence = confidence_1 * confidence_2
```

both in (0.0, 1.0], product also in (0.0, 1.0].

**Returning the result.**  The predictor returns a
`PredictionResult` (7.4) carrying
`predicted_kpoint_density`, `confidence`,
`is_under_trained = False`, the union of the stage-1
and stage-2 neighbors' `entry_id`s (deduplicated), and
the intermediate `predicted_gap` and
`predicted_magnetization` for forensics.

**Tuning knobs and their defaults.**  All of these are
named module-level constants in `guidance_db.py`, so
calibration after the seed flight is a one-file
change:

```
k_min         = 3      # below this many entries, refuse
                      #   the sub-model
k_neighbors   = 5      # neighbors used at each stage
epsilon       = 1e-6   # numerical floor on distance
w_comp        = 1.0    # composition weight in d1
w_latt        = 0.25   # lattice-family weight in d1
w_gap         = 1.0    # gap weight in d2
w_spin        = 0.5    # spin weight in d2
sigma_gap     = 1.0    # gap normalization (eV) in d2
sigma_spin    = 0.5    # spin normalization in d2
sigma_gap_ref = 1.0    # gap-spread -> confidence_1
sigma_kpd_ref = 50.0   # kpd-spread -> confidence_2
```

**Why this shape and not something more sophisticated.**
k-NN with inverse-distance weighting is the simplest
predictor that handles sparse, non-stationary, low-
dimensional data well; produces a natural variance-based
confidence; degrades gracefully (with fewer than `k`
neighbors, predict-then-verify just widens the grid via
low confidence rather than failing); and stays auditable
(every prediction is "the weighted average of these 5
listed neighbors").  Linear regression would assume
smoothness we cannot defend across polytypes; neural
networks would obscure the audit trail and require more
data than the seed flight produces.  Calibration after
the seed flight will tell us whether k-NN's accuracy
floor is acceptable or whether a more sophisticated
model is warranted.

