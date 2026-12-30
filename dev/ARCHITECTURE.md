# Architecture — Index

> **Document hierarchy:** VISION -> **ARCHITECTURE** -> DESIGN
> -> PSEUDOCODE -> Code. For goals and principles, see
> `VISION.md`.

---

**This file is an index, not the architecture.** Each numbered
section lives in its own file under `dev/architecture/`. Read this
table to find the section you need, then read only that file. The
layout rule that governs this file and its directory is stated once,
in `README.md`.

## Sections

| # | Section |
| --- | --- |
| 1 | [Repository Layout][1] |
| 2 | [Module Map][2] |
| 3 | [Dependency Graph][3] |
| 4 | [Build System][4] |
| 5 | [Key Existing Infrastructure][5] |
| 6 | [Compute Architecture Direction][6] |
| 7 | [Python Scripts Refactoring Direction][7] |
| 8 | [Initial SCF Potential Database][8] |
| 9 | [High-Throughput Calculation Flights][9] |
| 10 | [Historical Guidance Dataspace][10] |
| 11 | [Resource & Cost Guidance Dataspace][11] |
| 12 | [Runtime Output Control][12] |
| 13 | [Untrusted Input and Process Execution][13] |
| 14 | [Electric Polarization by the Berry-Phase Method][14] |
| 15 | [Relativistic Corrections][15] |
| 16 | [Atomic Basis Generation from Grasp2K][16] |
| 17 | [Atomic Basis Generation by Solving the Atom in Gaussians][17] |
| 18 | [The Exchange-Correlation Functional Module][18] |
| 19 | [Dividing `makeSCFPot`][19] |
| 20 | [Forces on the Atoms and Stress on the Cell][20] |
| 21 | [Cells with Net Charge][21] |

[1]: architecture/01-repository-layout.md
[2]: architecture/02-module-map.md
[3]: architecture/03-dependency-graph.md
[4]: architecture/04-build-system.md
[5]: architecture/05-existing-infrastructure.md
[6]: architecture/06-compute-architecture.md
[7]: architecture/07-python-scripts-refactoring.md
[8]: architecture/08-initial-potential-db.md
[9]: architecture/09-calculation-flights.md
[10]: architecture/10-guidance-dataspace.md
[11]: architecture/11-resource-cost-dataspace.md
[12]: architecture/12-runtime-output-control.md
[13]: architecture/13-untrusted-input.md
[14]: architecture/14-berry-phase-polarization.md
[15]: architecture/15-relativistic-corrections.md
[16]: architecture/16-atomic-basis-generation.md
[17]: architecture/17-atomic-basis-contraction.md
[18]: architecture/18-xc-functional-module.md
[19]: architecture/19-dividing-makescfpot.md
[20]: architecture/20-forces-and-stress.md
[21]: architecture/21-cells-with-net-charge.md

<!-- Add a row AND its link line here in the SAME edit that creates
     the file. Numbers are never reused. -->

## Irregularities carried from the single-file document

- **Each section file opens with its original heading** and carries
  no `Parent:` line pointing back at this index.

## Conventions

**Sections 1 to 7 describe the project as a whole; sections 8 onward
each describe one subsystem.** A subsystem's architecture section is
the parent of the design sections for the same subsystem.

**Numbering is stable.** Sections are cited by number from DESIGN,
from PSEUDOCODE, from TODO, and from source comments ("ARCHITECTURE
13", "ARCH 6.5"). Append rather than renumber.

**Cite upward.** When a boundary or a dependency direction is forced
by a VISION goal or principle, name it by number.

**A large section becomes a directory.** A section file that passes
roughly 1,500 lines is split along its numbered subsections by the
layout rule: the file becomes an index over a directory of the same
name.
