### 7.4 In-Memory Representation

**Purpose of `guidance_db.py`.**  This is the file-format
**and predictor** library: a small, passive helper module
that knows exactly two things -- how to read/validate/write
the per-entry TOML files under
`share/historicalGuidanceDB/entries/`, and how to run the
k-NN predictor over the in-memory dataspace those entries
form.  It contains no orchestration, no kaleidoscope
dispatch, and no harvest logic.  Its only runtime
dependencies are `tomllib` (Python stdlib) and the
existing `structure_control.py` (to compute composition
vectors and lattice families from a `StructureControl`).

It is imported by the flight-builder helper (consumer,
DESIGN 6.2.8), by `guidance_harvest.py` (producer), and
by `guidance_promote.py` (curator helper).  The
library / producer / consumer split keeps read-only
callers from pulling in harvest or curator code they do
not use, and isolates any future schema bump to a single
file (per ARCHITECTURE 10.6).

The module's docstring must capture this purpose
explicitly, per the project's documentation policy.

**Element-group classification table.**  The composition-
vector computation needs an element-to-group lookup.  Per
Principle 11, that table is a checked-in data file rather
than code:

```
share/historicalGuidanceDB/elemental_groups.toml
```

Format:

```toml
schema_version = 1

[groups]
alkali           = ["Li", "Na", "K", "Rb", "Cs", "Fr"]
alkali_earth     = ["Be", "Mg", "Ca", "Sr", "Ba", "Ra"]
halide           = ["F", "Cl", "Br", "I", "At"]
chalcogen        = ["O", "S", "Se", "Te", "Po"]
pnictogen        = ["N", "P", "As", "Sb", "Bi"]
group_iv         = ["C", "Si", "Ge", "Sn", "Pb"]
group_iii        = ["B", "Al", "Ga", "In", "Tl"]
transition_metal = ["Sc", "Ti", "V", "Cr", "Mn", "Fe",
                    "Co", "Ni", "Cu", "Zn",
                    "Y", "Zr", "Nb", "Mo", "Tc", "Ru",
                    "Rh", "Pd", "Ag", "Cd",
                    "Hf", "Ta", "W", "Re", "Os", "Ir",
                    "Pt", "Au", "Hg"]
lanthanide       = ["La", "Ce", "Pr", "Nd", "Pm", "Sm",
                    "Eu", "Gd", "Tb", "Dy", "Ho", "Er",
                    "Tm", "Yb", "Lu"]
actinide         = ["Ac", "Th", "Pa", "U", "Np", "Pu",
                    "Am", "Cm", "Bk", "Cf", "Es", "Fm",
                    "Md", "No", "Lr"]
metalloid        = []   # see DESIGN 7.10
noble_gas        = ["He", "Ne", "Ar", "Kr", "Xe", "Rn"]
hydrogen         = ["H"]
```

The library loads this table at first use and caches it
process-wide.  Every element symbol that the library is
asked to classify must appear in exactly one group; an
unclassified element is a hard error (so a typo in a
structure file fails loudly).  The `metalloid` group is
present in the schema but starts empty pending the
ambiguity resolution recorded in 7.10 (Si, B, Ge already
sit in group_iv / group_iii; whether Ge / As / Sb / Te
should move to metalloid is an open call).

**Canonical orderings.**  Two module-level constants in
`guidance_db.py` pin the index order of the
predictor's feature vectors so every consumer (load(),
save_entry(), compute_signature(), predict()) agrees on
which slot means what.  Schema rule 4 (composition vector
sums to 1.0) and the on-disk TOML representations in 7.2
both use these orderings.

```python
CANONICAL_GROUP_ORDER = (
    "alkali",
    "alkali_earth",
    "halide",
    "chalcogen",
    "pnictogen",
    "group_iv",
    "group_iii",
    "transition_metal",
    "lanthanide",
    "actinide",
    "metalloid",
    "noble_gas",
    "hydrogen",
)   # 13 element groups, the composition-vector slot order

CANONICAL_LATTICE_ORDER = (
    "cubic",
    "hex",
    "tet",
    "ortho",
    "mono",
    "tri",
)   # 6 Bravais classes, the lattice_onehot slot order
```

**Public surface (dataclasses):**

```python
@dataclass(frozen=True)
class Signature:
    """Predictor feature input for one entry."""
    system_type:        str               # "crystalline"
                                          #   / "amorphous"
                                          #   / "nanostructure"
                                          #   / "molecular"
    composition_vector: tuple[float, ...] # 13 floats,
                                          #   ordered by
                                          #   CANONICAL_GROUP_ORDER
    lattice_family:     str               # "" for non-
                                          #   crystalline;
                                          #   one of
                                          #   CANONICAL_LATTICE_ORDER
                                          #   for crystalline
    lattice_onehot:     tuple[float, ...] # 6 floats: the
                                          #   one-hot encoding
                                          #   of lattice_family
                                          #   in CANONICAL_LATTICE_ORDER.
                                          #   All zeros for
                                          #   non-crystalline.
                                          #   Derived field --
                                          #   compute_signature()
                                          #   sets it from
                                          #   lattice_family
                                          #   so the predictor
                                          #   (7.6) can use it
                                          #   directly without
                                          #   re-encoding.

@dataclass(frozen=True)
class Measured:
    """Quantities harvested from the converged calc."""
    gap_ev:              float
    gap_kind:            str             # "direct" | "indirect"
                                         #   | "none"
    spin_polarization:   float
    total_magnetization: float
    kpoint_density:      float

@dataclass(frozen=True)
class Context:
    """Calculation context recorded with each entry."""
    basis:                        str     # "mb" | "fb" | "eb"
    functional:                   str     # e.g. "gga-pbe"
    kpoint_integration:           str     # e.g. "gaussian-0.1"
    scf_threshold:                float
    cell_atom_count:              int
    cell_volume_per_formula_unit: float   # Bohr^3

@dataclass(frozen=True)
class Verification:
    """The grid that validated this entry's k-density."""
    grid_values:            tuple[float, ...]
    grid_energies:          tuple[float, ...] | None  # total
                                          #   energy (Hartree)
                                          #   per grid point,
                                          #   parallel to
                                          #   grid_values; None
                                          #   for a manual
                                          #   entry with no
                                          #   recorded sweep
    converged_at:           float
    converged_mesh:         tuple[int, ...] | None
    #                                      # resolved axial
    #                                      #   counts of the
    #                                      #   converged rung
    #                                      #   (3.12.4); None on
    #                                      #   pre-mesh or
    #                                      #   curator entries
    metric:                 str            # "total_energy"
    metric_threshold:       float
    predictor_confidence:   float          # [0.0, 1.0]
    predictor_neighbor_ids: tuple[str, ...]

@dataclass(frozen=True)
class Provenance:
    """Where this entry came from."""
    flight_id:        str
    source_structure: str
    imago_commit:     str
    curator:          str

@dataclass(frozen=True)
class GuidanceEntry:
    """One datapoint in the dataspace."""
    entry_id:     str
    generated_at: str             # ISO-8601 UTC
    source:       str             # "flight" | "manual"
    signature:    Signature
    measured:     Measured
    context:      Context
    verification: Verification | None   # None permitted
                                        #   only for
                                        #   source = "manual"
    provenance:   Provenance

@dataclass
class Dataspace:
    """The whole dataspace, loaded into memory.

    The predictor (7.6) operates on this object.  Entries
    are partitioned by system_type so the per-system_type
    sub-models can scan only their relevant subset; an
    in-memory dict keyed by system_type makes that O(1).
    """
    schema_version:           int
    entries_by_system_type:   dict[str, list[GuidanceEntry]]
    group_table:              dict[str, str]   # symbol -> group
                                               #   (cached from
                                               #    elemental_groups.toml)

@dataclass(frozen=True)
class PredictionResult:
    """What predict() returns to the flight-builder
    helper (DESIGN 6.2.8).
    """
    predicted_kpoint_density: float
    confidence:               float        # [0.0, 1.0]
    is_under_trained:         bool         # True when the
                                           #   dataspace is
                                           #   too thin for
                                           #   the predictor
                                           #   to trust its
                                           #   own answer
                                           #   (7.6 / 7.9)
    neighbor_entry_ids:       tuple[str, ...]
    predicted_gap:            float | None # None for
                                           #   non-crystalline
    predicted_magnetization:  float | None # intensive moment
                                           #   (muB/atom); None
                                           #   for non-crystalline
```

**Public surface (top-level functions):**

```python
def load(root: Path) -> Dataspace:
    """Read every entry TOML under root/entries/<system_type>/
    and the elemental_groups.toml table.  Validate per 7.2
    rules 1-12, return the loaded Dataspace.  Raises
    GuidanceDataspaceError on any validation failure
    with the filename and the failed rule cited.
    """

def save_entry(entry: GuidanceEntry, root: Path) -> Path:
    """Emit `entry` as TOML into
    root/staging/<system_type>/ using the deterministic
    hand-formatter (7.5).  Returns the written path.
    Raises if a file with the same `entry_id` already
    exists.
    """

def compute_signature(
    structure:   StructureControl,
    system_type: str,
    group_table: dict[str, str],
) -> Signature:
    """Compute the Signature for a given StructureControl.
    Atom-fraction across the 13 element groups using
    group_table; the lattice_family for crystalline is
    read off the StructureControl's Bravais lattice
    detection.  Raises GuidanceDataspaceError if any
    element symbol is missing from group_table (rule
    enforced at compute time so the failure point names
    the structure, not the dataspace load).
    """

def predict(
    dataspace:           Dataspace,
    query:               Signature,
    basis:               str,
    functional:          str,
    kpoint_integration:  str,
) -> PredictionResult:
    """Run the predictor (7.6) for a given query signature
    within the (basis, functional, kpoint_integration)
    sub-model.  The three settings select the sub-model
    (7.6 step 2) so a prediction never interpolates across
    incompatible settings -- in particular a tetrahedral-
    integration density is never mixed with a Gaussian-
    smeared one.  Always returns a PredictionResult; the
    `is_under_trained` flag plus the `confidence` score
    tell the caller how seriously to take the prediction.
    Never returns None: the caller (DESIGN 6.2.8) must
    decide whether to verify-around the prediction, fall
    back to the wide-grid default (7.9), or refuse to
    proceed.
    """
```

