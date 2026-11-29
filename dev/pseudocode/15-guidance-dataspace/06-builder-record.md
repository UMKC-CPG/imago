### 15.6 Builder record and shared primitives (DESIGN 7.7)

These live in `src/scripts/kaleidoscope/` (domain-aware
convenience; the dispatch core stays dumb, Principle 12).  They
are the pieces the producer's convergence builders (`predict_-
kpoint_density` and `build_mesh_unit`, both 4e.7) and the harvest
share: the `PredictionRecord` the predictor fills and the harvest
hook later recovers, the calc-tag encoding a unit's directory name
uses, and the cache-identity key fields.  The mesh-climb search
that drives the builders is 4e; the prediction itself is 4e.7.

```
dataclass PredictionRecord:    # 7.7-derived; serialized as
                               # [flight.predictions.<id>]
    policy                  : str   # trust_no_verify |
                                    #   wide_grid_no_prior |
                                    #   verify_around_prediction |
                                    #   curator_override
    predicted_kpoint_density : float | None
    confidence              : float
    is_under_trained        : bool
    neighbor_entry_ids      : tuple[str]
    predicted_gap           : float | None
    predicted_magnetization : float | None
    system_type             : str
    feature_vector          : Signature
    basis                   : str   # the (basis, functional,
    functional              : str   #   kpoint_integration)
    kpoint_integration      : str   #   sub-model this run used;
                                    #   per-record (not flight-
                                    #   level fixed_axes) so a
                                    #   combined multi-structure
                                    #   flight whose structures
                                    #   differ in sub-model is
                                    #   still harvestable (DESIGN
                                    #   6.2.9 / 7.8 step 3f)
    kpoint_convergence_threshold : float  # the two RESOLVED
    metal_gap_threshold          : float  #   manifest knobs the
                                    #   harvest needs and cannot
                                    #   look up: it is a standalone
                                    #   tool pointed at a finished
                                    #   workspace and never sees a
                                    #   manifest, so the producer
                                    #   stamps both here when it
                                    #   builds the flight (DESIGN
                                    #   7.8 steps 3c / 3d').  The
                                    #   first is the grid-flatness
                                    #   tolerance, eV per atom, from
                                    #   the solid's own value else
                                    #   [harvest] else 2e-3 (5.7);
                                    #   the second is the absolute
                                    #   band gap in eV below which a
                                    #   run counts as metallic, the
                                    #   database-wide
                                    #   [kpoint_climb] knob the
                                    #   climb reads as
                                    #   config.metal_gap_threshold
                                    #   (4e.3), so both harvest
                                    #   paths and the climb apply
                                    #   ONE resolved value
```


```
function encode_axis_value(v):
    # DESIGN 6.2.4 rule 3: '.' -> 'p', leading '-' -> 'm'.
    # The flight builder rounds k-density to an integer
    # first (below), so in v1 this is just the decimal int;
    # the general encoder is kept for future axes.
    if v == round(v):
        text = str(int(round(v)))
    else:
        text = trim_trailing_zeros(repr_compact(v))
    negative = text.startswith("-")
    if negative:
        text = text[1:]
    text = text.replace(".", "p")
    return ("m" + text) if negative else text

function build_calc_tag(calc_axes):
    # calc_axes is an ORDERED mapping {axis: value}; the
    # order must match Flight.sweep.varied_axes.  Returns a
    # tuple of "<axis>-<encoded-value>" directory components
    # (DESIGN 6.2.1 / 6.2.4).  In v1 it is one component.
    components = []
    for axis, value in calc_axes.items():       # insertion order
        require(matches(axis, "^[a-z0-9-]+$"),
            "calc axis name not a slug: " + axis)
        components.append(axis + "-" + encode_axis_value(value))
    return tuple(components)
```


```
# The scalar option keys that define the producer's run identity
#   (DESIGN 6.2.1/6.2.10): just `converg`, the SCF convergence
#   limit, a makeinput option and the concrete name for DESIGN's
#   "scf_threshold".  Taken from a unit's options when present.
#
#   The engine build identity is NOT here.  The key asks whether
#   this is the same CALCULATION, not whether its result is still
#   good (DESIGN 6.2.5): a rebuilt engine does not make a stored
#   potential wrong, since that potential is a starting point every
#   later SCF re-converges, while comparing the build would miss
#   the cache on every ordinary development commit.  It travels on
#   `CalcUnit.record` instead -- recorded per run, printed in the
#   reuse plan, never compared (13.1 / 13.5).
KEY_SCALAR_NAMES = ("converg",)


# The makeinput outputs byte-compared as the producer's key
#   (DESIGN 6.2.5).  BOTH are needed, and the second is not
#   optional polish: `structure.dat` bakes in the type/species
#   assignment, the basis, the functional, and the potential, but
#   NOT the k-point integration scheme, which reaches `kp-scf.dat`
#   as KPOINT_INTG_CODE.  With `structure.dat` alone, one solid at
#   one mesh under two different integration schemes shares a run
#   directory and hits -- returning the other scheme's answer under
#   the name of the one asked for.  `kp-scf.dat` also carries the
#   point operations, so a run that suppresses the mesh reduction
#   while keeping its atomic symmetry is likewise distinguished.
#
#   Adding the scheme to KEY_SCALAR_NAMES instead would invalidate
#   every stored cache_key.toml at once (the scalars are compared
#   as a whole table), which is a mass false miss.  A key FILE
#   costs nothing PROVIDED the path names a file every unit has --
#   which is why both are declared under `inputs/`, where
#   makeinput writes them for every unit whatever its job reads.
#   Naming them at the run-directory root instead reaches them
#   only for jobs that run an SCF, so every fingerprint unit --
#   which runs none -- misses forever and in silence (TODO D23).
#   The paths are relative to the unit's directory and are joined
#   the same way on both sides of the compare (13.4 / 11.4).
KEY_FILE_PATHS = ("inputs/structure.dat", "inputs/kp-scf.dat")


function standard_key_fields(structure, options):
    # DESIGN 6.2.5: the producer's cache identity -- the scalars
    # taken from `options` (the SCF threshold, and nothing else)
    # plus the key files above, byte-compared.  The key files are
    # makeinput's OUTPUTS, not the raw skeleton, so an input that
    # changes the result misses the cache on its own, with no
    # hand-listed "options that matter" to fall stale.  Each
    # KeyFile `source` is provisional here (the skeleton
    # `structure`); the driver's prepare step (11.4) re-points
    # EVERY key file at its built copy once those files exist.
    return KeyFields(
        scalars = { name : options[name]
                    for name in KEY_SCALAR_NAMES
                    if name in options },
        files   = [KeyFile(path = path, source = structure)
                   for path in KEY_FILE_PATHS])
```


This rests on the generic `metadata` field on `Flight` plus
the `serialize_flight` loop that emits each `metadata[key]`
as a `[flight.<key>]` block -- both now defined canonically
in DESIGN 6.2.1 / PSEUDOCODE 13.1.  It keeps the core
domain-agnostic while letting the §7 helper persist the
prediction provenance the harvest needs.


