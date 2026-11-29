### 7.3 Sketch (gold, single entry)

This entry is the harvest from a converged TiO2-rutile
calculation, captured at the time the dataspace was being
seeded.  It lives at `share/historicalGuidanceDB/entries/
crystalline/crystalline-a1b2c3.toml`.

```toml
schema_version = 1
entry_id       = "crystalline-a1b2c3"
generated_at   = "2026-05-28T10:30:00Z"
source         = "flight"

[entry.signature]
system_type    = "crystalline"
lattice_family = "tet"

[entry.signature.composition_vector]
alkali           = 0.0000000000000000e+00
alkali_earth     = 0.0000000000000000e+00
halide           = 0.0000000000000000e+00
chalcogen        = 6.6666666666666663e-01
pnictogen        = 0.0000000000000000e+00
group_iv         = 0.0000000000000000e+00
group_iii        = 0.0000000000000000e+00
transition_metal = 3.3333333333333331e-01
lanthanide       = 0.0000000000000000e+00
actinide         = 0.0000000000000000e+00
metalloid        = 0.0000000000000000e+00
noble_gas        = 0.0000000000000000e+00
hydrogen         = 0.0000000000000000e+00

[entry.measured]
gap_ev              = 3.0500000000000000e+00
gap_kind            = "indirect"
spin_polarization   = 0.0000000000000000e+00
total_magnetization = 0.0000000000000000e+00
kpoint_density      = 5.0000000000000000e+01

[entry.context]
basis                        = "fb"
functional                   = "gga-pbe"
kpoint_integration           = "gaussian-0.1"
scf_threshold                = 1.0000000000000000e-06
cell_atom_count              = 6
cell_volume_per_formula_unit = 4.6253846153846157e+02

[entry.verification]
grid_values = [
    2.5000000000000000e+01,
    3.5000000000000000e+01,
    5.0000000000000000e+01,
    7.5000000000000000e+01,
    1.0000000000000000e+02,
]
grid_energies = [
    -1.9512340000000000e+03,
    -1.9512378000000000e+03,
    -1.9512389000000000e+03,
    -1.9512389400000000e+03,
    -1.9512389500000000e+03,
]
converged_at           = 5.0000000000000000e+01
metric                 = "total_energy"
metric_threshold       = 1.0000000000000000e-04
predictor_confidence   = 0.0000000000000000e+00
predictor_neighbor_ids = []

[entry.provenance]
flight_id        = "guidance_seed_2026_05_28"
source_structure = "COD-1530819"
imago_commit     = "6e17c33"
curator          = "guidance_harvest.py"
```

The sketch uses 16-significant-digit float formatting per
the emitter contract in 7.5.  Note that the float values
above are shown in their idealized decimal form for
readability; the bytes the emitter actually writes are the
exact binary64 `%.16e` expansion, so a value like
`gap_ev = 3.05` appears on disk as
`3.0499999999999998e+00`, and `scf_threshold = 1e-6` as
`9.9999999999999995e-07`.  Exactly-representable values
(`0.0`, `5.0000000000000000e+01`, the 2/3 and 1/3
composition weights) are byte-identical either way.
Reading this entry:

- The composition vector says TiO2 = 2/3 chalcogen (O,
  oxygen) + 1/3 transition metal (Ti).  Exactly two
  groups carry non-zero weight; the other eleven are
  0.0.
- `lattice_family = "tet"` is rutile's tetragonal
  Bravais class.
- `gap_ev = 3.05` (eV) and `gap_kind = "indirect"`
  identify TiO2-rutile as a wide-gap indirect
  semiconductor.
- `kpoint_density = 50.0` is the converged density.
- `predictor_confidence = 0.0` and
  `predictor_neighbor_ids = []` record that this
  flight was launched without any prior to lean on --
  a seed run, no prediction was made.  A later
  flight that *did* consult the predictor would
  record a non-zero confidence and a non-empty
  neighbor list (the IDs of the k nearest neighbors
  the prediction interpolated from).

