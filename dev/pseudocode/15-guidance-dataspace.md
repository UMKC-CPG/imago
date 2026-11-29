## 15. Historical Guidance Dataspace (DESIGN 7)

The accumulation prong: a dataspace of converged
calculations plus a small two-stage k-NN predictor that
turns a new system's chemistry into a predicted converged
k-density and an uncertainty, so a new flight verifies a
small grid around the prediction instead of scanning a wide
one (DESIGN 7.1).  Four blocks, helpers first then drivers:
the file-format-and-predictor library `guidance_db.py`
(15.1 shapes, 15.2 signatures, 15.3 reader, 15.4 emitter,
15.5 predictor); the flight-builder helper inside
`src/scripts/kaleidoscope/` (15.6); the harvest and curator
producers `guidance_harvest.py` / `guidance_promote.py`
(15.7).  All Python under `src/scripts/`; the Fortran side
changes only to expose gap/spin/dos in `result.toml`
(TODO C76).

The governing discipline (VISION Principle 11): the
dataspace is a curated artifact, not tribal knowledge.  The
library reads and validates; the producers stage and
promote; the consumer (the kaleidoscope helper) predicts.
The element-group classification lives in a checked-in data
file (`elemental_groups.toml`), never hardcoded.

### Sections

This file is the index of `15-guidance-dataspace/`; the subsections
live there, one per file.

| # | Section | Design |
| --- | --- | --- |
| 15.1 | [Constants and in-memory shapes][15.1] | 7.4 |
| 15.2 | [Element groups and compute_signature][15.2] | 7.4 |
| 15.3 | [TOML reader load()][15.3] | 7.2 |
| 15.4 | [Hand-formatted emitter save_entry()][15.4] | 7.5 |
| 15.5 | [Predictor predict()][15.5] | 7.6 |
| 15.6 | [Builder record and shared primitives][15.6] | 7.7 |
| 15.7 | [Harvest and promote][15.7] | 7.8 |

[15.1]: 15-guidance-dataspace/01-constants-and-shapes.md
[15.2]: 15-guidance-dataspace/02-compute-signature.md
[15.3]: 15-guidance-dataspace/03-toml-reader.md
[15.4]: 15-guidance-dataspace/04-emitter.md
[15.5]: 15-guidance-dataspace/05-predictor.md
[15.6]: 15-guidance-dataspace/06-builder-record.md
[15.7]: 15-guidance-dataspace/07-harvest-and-promote.md

