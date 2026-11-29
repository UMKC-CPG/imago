### 15.1 Constants and in-memory shapes (DESIGN 7.4)

```
# Schema + partition constants.
SCHEMA_VERSION              = 1
VALID_SYSTEM_TYPES          = ("crystalline", "amorphous",
                               "nanostructure", "molecular")
NON_CRYSTALLINE_TYPES       = ("amorphous", "nanostructure",
                               "molecular")
VALID_BASES                 = ("mb", "fb", "eb")
VALID_GAP_KINDS             = ("direct", "indirect", "none")
METRIC_REGISTRY             = ("total_energy",)  # 7.2 rule 10

# Canonical slot orderings (DESIGN 7.4).  These pin which
# vector slot means which group / Bravais family, so the
# reader, emitter, compute_signature, and predictor all
# agree.  The composition vector sums to 1.0 (7.2 rule 4).
CANONICAL_GROUP_ORDER       = (   # 13 element groups
    "alkali", "alkali_earth", "halide", "chalcogen",
    "pnictogen", "group_iv", "group_iii", "transition_metal",
    "lanthanide", "actinide", "metalloid", "noble_gas",
    "hydrogen")
CANONICAL_LATTICE_ORDER     = (   # 6 Bravais families
    "cubic", "hex", "tet", "ortho", "mono", "tri")

# Predictor tuning knobs (DESIGN 7.6).  All named here so a
# post-seed-flight calibration is a one-file change.

# How many entries a sub-model needs before it is trusted, and
# how many neighbors each k-NN stage averages over.
min_submodel_entries = 3
neighbor_count       = 5

# Keeps the inverse-distance weight finite when a neighbor sits
# exactly on the query point.
distance_floor       = 1e-6

# Relative weights of the two terms in each stage's distance:
# d1 compares chemistry, d2 the electronic character d1 predicts.
composition_weight    = 1.0
lattice_family_weight = 0.25
gap_weight            = 1.0
magnetization_weight  = 0.5

# The physical scale each d2 term is measured against, so a gap
# difference in eV and a moment difference in Bohr magnetons per
# atom become comparable dimensionless numbers.
gap_distance_scale           = 1.0   # eV
magnetization_distance_scale = 0.5   # Bohr magnetons per atom

# The spread at which a stage's confidence has fallen to 1/e: a
# tight neighborhood means a trustworthy prediction, so the
# spread of the neighbors' values is what confidence measures.
gap_confidence_scale            = 1.0    # eV
kpoint_density_confidence_scale = 50.0
```

The dataclasses mirror DESIGN 7.4 exactly; restated here in
field order so the reader (15.3) and emitter (15.4) have a
single target.  `Verification.grid_energies` is the array
the harvest records so the curator's auto-promote rule
(15.7) reads flatness from a staging file alone.

```
dataclass Signature:        # the predictor's feature input
    system_type        : str            # one of the four
    composition_vector : tuple[float]   # 13, group order
    lattice_family     : str            # "" if non-crystalline
    lattice_onehot     : tuple[float]   # 6, lattice order;
                                        #   all zeros if non-
                                        #   crystalline

dataclass Measured:
    gap_ev              : float
    gap_kind            : str           # direct|indirect|none
    spin_polarization   : float
    total_magnetization : float
    kpoint_density      : float         # predictor target

dataclass Context:
    basis                        : str  # mb|fb|eb
    functional                   : str  # e.g. "gga-pbe"
    kpoint_integration           : str  # e.g. "gaussian-0.1"
    scf_threshold                : float
    cell_atom_count              : int
    cell_volume_per_formula_unit : float   # Bohr^3

dataclass Verification:
    grid_values            : tuple[float]
    grid_energies          : tuple[float] | None  # parallel
                                          #   to grid_values
    converged_at           : float
    converged_mesh         : tuple[int] | None    # resolved axial
                                          #   counts of the
                                          #   converged rung
                                          #   (3.12.4); None on
                                          #   pre-mesh / curator
                                          #   entries
    metric                 : str          # "total_energy"
    metric_threshold       : float
    predictor_confidence   : float        # [0.0, 1.0]
    predictor_neighbor_ids : tuple[str]
    gap_spread             : float | None = None
                                          #   how far measured.gap_ev
                                          #   still moves with the
                                          #   mesh AT the converged
                                          #   rung, as a fraction of
                                          #   it (7.2).  Recorded,
                                          #   never acted on.  Last
                                          #   and defaulted because
                                          #   it is OPTIONAL: a
                                          #   hand-written entry need
                                          #   not carry one.  None
                                          #   means NOT MEASURED,
                                          #   never "settled".

dataclass Provenance:
    flight_id        : str
    source_structure : str
    imago_commit     : str
    curator          : str

dataclass GuidanceEntry:
    entry_id     : str
    generated_at : str               # ISO-8601 UTC
    source       : str               # flight|manual
    signature    : Signature
    measured     : Measured
    context      : Context
    verification : Verification | None   # None only for
                                         #   source=manual
    provenance   : Provenance

dataclass Dataspace:
    schema_version         : int
    entries_by_system_type : dict        # system_type ->
                                         #   list[GuidanceEntry]
    group_table            : dict        # symbol -> group name

dataclass PredictionResult:    # what predict() returns
    predicted_kpoint_density : float
    confidence               : float     # [0.0, 1.0]
    is_under_trained         : bool
    neighbor_entry_ids       : tuple[str]
    predicted_gap            : float | None  # None if non-
    predicted_magnetization  : float | None  #   crystalline
#                              (intensive moment, muB/atom)
```

