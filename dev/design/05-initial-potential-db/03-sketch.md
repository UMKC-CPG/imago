### 5.3 Sketch (gold, two entries with fingerprints)

The sketch below uses simplified float notation for
readability; the actual emitter writes 16 significant
digits per 5.5.  The Au example carries one curated
improved entry tagged `default = true`; the isolated
baseline carries `default = false`.  The
`default_solid` entry exposes two bispectrum
fingerprints at different `(twoj1, twoj2)` settings so
the same database file can serve calculations that
request either parameter pair.

```toml
schema_version  = 2
element_symbol  = "Au"
nuclear_z       = 7.9e+01
nuclear_alpha   = 4.0e-01
covalent_radius = 1.0e+00

[[potential]]
label         = "isolated"
default       = false
description   = "Single isolated Au atom (from atomSCF)."
num_gaussians = 32
alpha_min     = 1.0e-03
alpha_max     = 1.0e+02
coefficients = [
   1.2345678901234567e-03,
   ...  (32 entries, one per line)  ...
]
alphas = [
   1.0000000000000000e-03,
   ...  (32 entries, one per line)  ...
]

[potential.provenance]
source       = "atomSCF"
commit       = "abcdef1"
generated_at = "2026-05-08T14:00:00Z"

[[potential]]
label         = "default_solid"
default       = true
description   = "Au in fcc bulk (Fm-3m)."
num_gaussians = 32
alpha_min     = 1.0e-03
alpha_max     = 1.0e+02
coefficients  = [ ... ]
alphas        = [ ... ]

[potential.provenance]
source         = "Imago"
commit         = "fedcba2"
generated_at   = "2026-05-08T14:30:00Z"
reference_id   = "COD-1011098"
atom_site      = 1
kpoint_spec    = "12 12 12 0 0 0"
scf_threshold  = 1.0e-6
scf_iterations = 28

# The preferred = true record is the one the consumer uses
# for a file-dictated (crystalline) match (5.6.5 step 2); the
# preferred sub_spec for a family is uniform database-wide.
[[potential.fingerprint]]
method    = "bispectrum"
sub_spec  = { twoj1 = 8, twoj2 = 8 }
preferred = true
values    = [
   1.2345678901234567e-01,
   ...  (9 entries; length = twoj2 + 1 = 9)  ...
]

# A second sub_spec is freely stored (e.g. for validation
# comparison); it just may not also be preferred.
[[potential.fingerprint]]
method   = "bispectrum"
sub_spec = { twoj1 = 6, twoj2 = 4 }
values   = [
   ...  (5 entries)  ...
]

[[potential.fingerprint]]
method    = "reduce"
sub_spec  = { level = 2, thick = 5.0e-01, cutoff = 5.0e+00 }
preferred = true
shell_code.element = "au"
shell_code.levels  = [
   { distance = 2.88e+00, neighbors = ["au", "au", "au"] },
   { distance = 4.07e+00, neighbors = ["au", "au"] },
]
```

Reduce `shell_code` records the central atom's element
and, per reduction level, the shell distance and the
neighbor element symbols -- element-only, so the
descriptor transfers across structures (5.2).

