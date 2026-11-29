### 6.2 kaleidoscope flight dispatcher

This subsection designs ARCHITECTURE 9.4 and 9.6: the
Parsl-based package that drives a *set* of Imago
calculations, tracks their outcomes, and resumes over
work already done.  It builds directly on 6.1 -- the
default unit of work is an `imago.py` callable-API call,
and the result it persists is the 6.1.2 `ImagoResult`.
It also **resolves the workspace-scheme open question of
ARCHITECTURE 9.8** (the stable-id convention, the
`<calc>` tag format, and the `status.toml` schema are
pinned in 6.2.4).

The governing constraint is VISION Principle 9:
kaleidoscope is *ordinary scientific Python* and stays
free of materials-specific coupling.  It dispatches,
tracks, and caches; it does not know what an SCF or a
potential is.  Everything domain-specific lives either
below it (the wingbeat, 6.2.2) or above it (the client,
6.2.6).  Three other load-bearing principles shape this
design.  Principle 8 keeps the wingbeat seam independent of
the execution adapter.  Principle 10 (complete-and-report)
ensures one failed unit never aborts the flight.  And
Principle 12 (the flight layer stays dumb; flight
description lives in Python) is the choice that
kaleidoscope never grows a flight description language
-- no DSL, no workflow grammar, no DAG engine.  The
`Flight` data model (6.2.1) is a flat list of
independent units; higher-order flight shape (multi-axis
sweeps, dependent phases, per-unit iteration) is composed
in client Python that builds the flat list, or absorbed
inside a custom wingbeat that owns one unit's internal
iteration (6.2.2).

A practical corollary of Principle 12 is the
**flight-builder split**.  Domain-agnostic *option-axis*
sweeps (sweep k-density values, sweep target atoms for
XANES, sweep basis sizes) live as helpers inside
kaleidoscope -- 6.2.8 is the first such helper, the
k-point-density convergence constructor for DESIGN 7
(predict-then-verify is its default strategy).  These
builders live in a `kaleidoscope/builders/` subpackage (one
module per builder, each named for the axis it sweeps: the
first is `builders/kpoint_convergence.py`), imported by a
client so the dumb core's import graph never pulls the
physics layer (`guidance_db`, `structure_control`) that a
builder depends on.  Domain-aware
*structure-axis* sweeps (supercell expansion, LAMMPS-
snapshot per-frame splitting, defect-site enumeration)
generate skl files and therefore live in
`structure_control` and acquisition; kaleidoscope only
consumes the resulting structure paths.  Both halves
ultimately produce flat lists of `CalcUnit`s; neither
grows a DSL.

#### Sections

This file is the index of `02-flight-dispatcher/`; the subsections
live there, one per file.

| # | Section |
| --- | --- |
| 6.2.1 | [The unit of work and the flight][6.2.1] |
| 6.2.2 | [The pluggable wingbeat seam][6.2.2] |
| 6.2.3 | [Parsl dispatch and complete-and-report][6.2.3] |
| 6.2.4 | [Workspace layout (resolves ARCHITECTURE 9.8)][6.2.4] |
| 6.2.5 | [The run-reuse cache][6.2.5] |
| 6.2.6 | [Harvest handoff and the flight report][6.2.6] |
| 6.2.7 | [Open details (for PSEUDOCODE / implementation)][6.2.7] |
| 6.2.8 | [Flight-builder helper for predict-then-verify][6.2.8] |
| 6.2.9 | [Multi-structure flights: prediction and run kinds][6.2.9] |
| 6.2.10 | [The makeinput/imago option-contract seam][6.2.10] |
| 6.2.11 | [Cluster dispatch configuration][6.2.11] |
| 6.2.12 | [Scratch reclamation][6.2.12] |

[6.2.1]: 02-flight-dispatcher/01-unit-of-work.md
[6.2.2]: 02-flight-dispatcher/02-wingbeat-seam.md
[6.2.3]: 02-flight-dispatcher/03-parsl-dispatch.md
[6.2.4]: 02-flight-dispatcher/04-workspace-layout.md
[6.2.5]: 02-flight-dispatcher/05-run-reuse-cache.md
[6.2.6]: 02-flight-dispatcher/06-harvest-handoff.md
[6.2.7]: 02-flight-dispatcher/07-open-details.md
[6.2.8]: 02-flight-dispatcher/08-flight-builder-helper.md
[6.2.9]: 02-flight-dispatcher/09-multi-structure-flights.md
[6.2.10]: 02-flight-dispatcher/10-option-contract-seam.md
[6.2.11]: 02-flight-dispatcher/11-cluster-dispatch-config.md
[6.2.12]: 02-flight-dispatcher/12-scratch-reclamation.md

