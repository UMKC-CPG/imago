### 5.4 In-Memory Representation

**Purpose of `initial_potential_db.py`.**  This is
the file-format **library**: a small, passive helper
module that knows exactly one thing -- how to read,
validate, look up entries in, and write per-element
`s_gaussian_pot.toml` files.  It contains no
orchestration, no SCF runs, and no curation logic.
Its only external dependency is `tomllib` (Python
stdlib).

It is imported by every other script in the chain:
`makeinput.py` for the runtime lookup,
`build_initial_potentials.py` for `save()` calls,
`bench_initial_potential.py` indirectly via Imago
runs that go through `makeinput.py`.  The
library / script split -- this module is the
**library**, `build_initial_potentials.py` is the
**producer**, `makeinput.py` is the **consumer** --
keeps read-only callers from pulling in manifest
handling or SCF-wingbeat code they don't use,
isolates any future schema-version bump or format
swap to one file (per ARCHITECTURE 8.7), and lets
unit tests cover the file format with synthetic
byte strings rather than real Imago runs.

The module's module-level docstring must capture
this purpose and role explicitly so future readers
do not have to reverse-engineer it from the call
sites.

The module exposes a small public surface:

```python
@dataclass
class FingerprintRecord:
    method:   str               # matcher name, e.g.
                                #   "bispectrum",
                                #   "reduce"
    sub_spec: dict[str, Any]    # method-specific
                                #   parameters (TOML
                                #   inline table)
    payload:  dict[str, Any]    # remaining record
                                #   fields; structure
                                #   is matcher-defined
                                #   (e.g., values for
                                #   bispectrum,
                                #   shell_code for
                                #   reduce)
    preferred: bool             # the family's consumer-
                                #   chosen record (5.6.5
                                #   step 2); <=1 true per
                                #   method per file

@dataclass
class PotentialEntry:
    label:        str
    default:      bool                       # rule 7
    description:  str
    num_gaussians: int
    alpha_min:    float
    alpha_max:    float
    coefficients: list[float]
    alphas:       list[float]
    provenance:   dict[str, Any]
    fingerprints: list[FingerprintRecord]    # may be
                                             # empty

@dataclass
class ElementDatabase:
    schema_version: int
    element_symbol: str
    nuclear_z:      float    # real: Z used as a real number
    nuclear_alpha:  float
    covalent_radius: float
    potentials:     list[PotentialEntry]
```

Public functions:

  Function            Behavior
  -----------------------------------------------------
  load(path)          Reads a TOML file via tomllib;
                      validates per 5.2; returns an
                      ElementDatabase; raises a clear
                      error on any rule violation.
  lookup(db, lbl)     Returns the PotentialEntry whose
                      label == lbl, or raises KeyError.
  baseline(db)        Returns the entry with label ==
                      "isolated"; guaranteed to succeed
                      by rule 6.  Used by the
                      validation harness (5.8), which
                      always compares against the
                      isolated-atom starting point on
                      the same code path.
  default_entry(db)   Returns the entry with default ==
                      true; guaranteed to succeed by
                      rule 7.  Used by makeinput.py
                      (5.6) when no scheme matches and
                      no `-pot LABEL` override is
                      given.  Distinct from baseline:
                      a curator may mark the isolated
                      entry default (then the two
                      functions return the same
                      object) or mark a curated
                      improved entry default (then the
                      two functions return different
                      objects).
  find_fingerprint(   Returns the FingerprintRecord on
    entry, method,    `entry` whose `(method,
    sub_spec)         sub_spec)` matches; raises
                      KeyError if absent.  Sub-spec
                      comparison is by canonical
                      key-and-value equality.  Used by
                      the matcher dispatch in
                      makeinput.py (5.6, 8.9).
  save(db, path)      Writes the file via the hand-
                      formatted emitter in 5.5.

`load` is read-only; `save` is the single point through
which the build pipeline (5.7) writes the database.
Other scripts (`makeinput.py`, the validation harness)
only call `load`, `lookup`, `baseline`, `default_entry`,
and `find_fingerprint`.

