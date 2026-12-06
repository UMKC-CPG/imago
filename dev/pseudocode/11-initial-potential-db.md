## 11. Initial SCF Potential Database (DESIGN 5)

Five algorithms support the augmented initial-potential
database: the TOML reader (11.1), the hand-formatted
emitter (11.2), the runtime lookup invoked from
`makeinput.py` (11.3), the build pipeline
(11.4), and the validation harness (11.5). All live in
Python under `src/scripts/`. The Fortran side does not
change.

### Sections

This file is the index of `11-initial-potential-db/`; the subsections
live there, one per file.

| # | Section | Design |
| --- | --- | --- |
| 11.1 | [TOML Reader][11.1] | 5.2, 5.2.5, 5.4 |
| 11.2 | [TOML Emitter][11.2] | 5.5 |
| 11.3 | [makeinput.py Lookup][11.3] | 5.6, 5.10 |
| 11.4 | [Build Pipeline][11.4] | 5.7 |
| 11.5 | [Validation Harness][11.5] | 5.8 |
| 11.6 | [Manifest authoring][11.6] | 5.7 |
| 11.7 | [Keeping the CIFs `cod_fish pin` already fetched][11.7] | 5.7 |
| 11.8 | [Choosing the COD server][11.8] | 5.7 |
| 11.9 | [Exact special positions in `cif2skl`][11.9] | 5.7 |

[11.1]: 11-initial-potential-db/01-toml-reader.md
[11.2]: 11-initial-potential-db/02-toml-emitter.md
[11.3]: 11-initial-potential-db/03-makeinput-lookup.md
[11.4]: 11-initial-potential-db/04-build-pipeline.md
[11.5]: 11-initial-potential-db/05-validation-harness.md
[11.6]: 11-initial-potential-db/06-manifest-authoring.md
[11.7]: 11-initial-potential-db/07-keeping-fetched-cifs.md
[11.8]: 11-initial-potential-db/08-choosing-the-cod-server.md
[11.9]: 11-initial-potential-db/09-exact-special-positions.md

