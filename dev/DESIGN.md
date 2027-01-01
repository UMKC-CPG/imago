# Design — Index

> **Document hierarchy:** VISION -> ARCHITECTURE -> **DESIGN**
> -> PSEUDOCODE -> Code. For goals and principles, see
> `VISION.md`. For repository layout and module map, see
> `ARCHITECTURE.md`.

---

**This file is an index, not the design.** Each numbered section
lives in its own file under `dev/design/`. Read this table to find
the section you need, then read only that file. The layout rule that
governs this file and its directory is stated once, in `README.md`.

## Sections

| # | Section |
| --- | --- |
| 1 | [LAT K-Point Integration][1] |
| 2 | [IBZ Correctness for Eigenvector-Dependent Quantities][2] |
| 3 | [K-Point Mesh: Density Input, Selection, and Reduction][3] |
| 4 | [UFF Bond Parameter Database][4] |
| 5 | [Initial SCF Potential Database][5] |
| 6 | [High-Throughput Calculation Flights][6] |
| 7 | [Historical Guidance Dataspace][7] |
| 8 | [Resource & Cost Guidance Dataspace][8] |
| 9 | [Parallel Decomposition][9] |
| 10 | [Runtime Citation Banner][10] |
| 11 | [Partial Optical Properties: Decomposition Scheme][11] |
| 12 | [Optical Properties: Brillouin-Zone Integration][12] |
| 13 | [Optical Cartesian Components Under Symmetry][13] |
| 14 | [Resource Specification for a Single Parallel Run][14] |
| 15 | [Electric Polarization by the Berry-Phase Method][15] |
| 16 | [Scalar-Relativistic Correction (Pauli Scheme)][16] |
| 17 | [Selecting the Exchange-Correlation Treatment][17] |
| 18 | [The Grasp2K Driver: Recipes, Configurations and Run Records][18] |
| 19 | [From Grasp2K Orbitals to a Gaussian Basis: Parser and Fitter][19] |
| 20 | [A Fitted Basis Database Reaches a Calculation][20] |
| 21 | [Reporting the Conditioning of the Overlap Matrix][21] |
| 22 | [Reference System Tags and the Basis Test Runner][22] |
| 23 | [The Exchange-Correlation Mesh: Which Atoms Bound a Ray][23] |
| 24 | [The Boys Function: A Table Written by the Generator][24] |
| 25 | [`basisContract`: Solving the Atom in a List of Gaussians][25] |
| 26 | [The Basis-Quality Report][26] |
| 27 | [The Potential the Added Functions Are Solved In][27] |
| 28 | [`atomRSCF`: the Atom on a Radial Grid][28] |
| 29 | [The Ceperley-Alder Functional in the Functional Module][29] |
| 30 | [Wigner and Hedin-Lundqvist in the Functional Module][30] |
| 31 | [Full Precision in the Output of `applySpaceGroup`][31] |
| 32 | [Dividing `makeSCFPot`, Step 1: Internal Routines][32] |
| 33 | [Dividing `makeSCFPot`, Step 2: the Inactive Text][33] |
| 34 | [Dividing `makeSCFPot`, Step 3: the Mixing Module][34] |
| 35 | [Dividing `makeSCFPot`, Step 4: the Convergence Module][35] |
| 36 | [Dividing `makeSCFPot`, Step 5: Named Arrays][36] |
| 37 | [Dividing `makeSCFPot`, Step 6: the Step Modules][37] |
| 38 | [von Barth-Hedin in the Functional Module][38] |
| 39 | [`pbe` Repaired and Moved to the Functional Module][39] |
| 40 | [Dividing `makeSCFPot`, Step 7: One Call of the Functional][40] |
| 41 | [`pbe` in the Form of `libxc`; the Engine's Fit by Parts][41] |
| 42 | [The Force on the Atoms: the Plain Case][42] |
| 43 | [The Real-Space Sum of the Residual-Charge Potential][43] |
| 44 | [The Force on the Atoms: the Exchange-Correlation Mesh Term][44] |
| 45 | [The Exchange-Correlation Mesh: One Rule for Rays and Points][45] |
| 46 | [The Electrostatic Energy of a Cell with Net Charge][46] |
| 47 | [Stating the Net Charge of a Cell][47] |
| 48 | [The Cut of Small Elements in the Stored Matrices][48] |
| 49 | [The Near-Edge Spectrum: Two States, One Basis][49] |
| 50 | [A List of the Potential Sites in Reach of a Pair of Atoms][50] |
| — | [References][references] |

[1]: design/01-lat-kpoint-integration.md
[2]: design/02-ibz-correctness.md
[3]: design/03-kpoint-mesh.md
[4]: design/04-uff-bond-parameter-db.md
[5]: design/05-initial-potential-db.md
[6]: design/06-calculation-flights.md
[7]: design/07-guidance-dataspace.md
[8]: design/08-resource-cost-dataspace.md
[9]: design/09-parallel-decomposition.md
[10]: design/10-citation-banner.md
[11]: design/11-optical-decomposition.md
[12]: design/12-optical-bz-integration.md
[13]: design/13-optical-cartesian.md
[14]: design/14-single-run-resources.md
[15]: design/15-berry-phase-polarization.md
[16]: design/16-scalar-relativistic.md
[17]: design/17-feature-selection.md
[18]: design/18-grasp-driver.md
[19]: design/19-grasp-parser-fitter.md
[20]: design/20-fitted-basis-database.md
[21]: design/21-overlap-conditioning.md
[22]: design/22-basis-test-runner.md
[23]: design/23-xc-mesh-ray-bounds.md
[24]: design/24-boys-function.md
[25]: design/25-basis-contract.md
[26]: design/26-basis-quality-report.md
[27]: design/27-potential-for-added-functions.md
[28]: design/28-atom-rscf.md
[29]: design/29-ceperley-alder-functional.md
[30]: design/30-wigner-hedin-lundqvist-functionals.md
[31]: design/31-space-group-output-precision.md
[32]: design/32-makescfpot-internal-routines.md
[33]: design/33-makescfpot-inactive-text.md
[34]: design/34-scf-mixing-module.md
[35]: design/35-scf-convergence-module.md
[36]: design/36-makescfpot-named-arrays.md
[37]: design/37-makescfpot-step-modules.md
[38]: design/38-von-barth-hedin-functional.md
[39]: design/39-pbe-repair-and-move.md
[40]: design/40-one-call-of-the-functional.md
[41]: design/41-pbe-in-the-form-of-libxc.md
[42]: design/42-force-plain-case.md
[43]: design/43-residual-sum-loop-exit.md
[44]: design/44-force-exchange-correlation-mesh.md
[45]: design/45-xc-mesh-one-rule.md
[46]: design/46-charged-cell-energy.md
[47]: design/47-stating-the-net-charge.md
[48]: design/48-stored-matrix-cut.md
[49]: design/49-near-edge-two-state-method.md
[50]: design/50-potential-site-list.md
[references]: design/references.md

<!-- Add a row AND its link line here in the SAME edit that creates
     the file. Numbers are never reused. -->

`references.md` holds the full citations for the literature the
numbered sections draw on. It has no section number and is cited by
name.

## Irregularities carried from the single-file document

- **Each section file opens with its original heading** and carries
  no `Parent:` line pointing back at this index.

## Conventions

**Numbering is stable.** Sections are cited by number from
PSEUDOCODE, from TODO, and from source comments. Renumbering breaks
every one of those references silently, so append rather than
renumber.

**One topic per file, and a large topic becomes a directory.** When a
section file passes roughly 1,500 lines, split it along its numbered
subsections by the layout rule. `05-topic.md` stays where it is and
becomes an index; its subsections move to `05-topic/01-subtopic.md`,
`05-topic/02-…`, and so on. Design 5.2 is still Design 5.2, and the
row for section 5 in this file does not change.

**Cite upward.** When a design choice is forced by a VISION
principle, name the principle by number. When it is forced by an
architectural boundary, name the module. A design decision whose
justification is not written down will be re-litigated.

**Record what was rejected.** The alternative that was considered and
dropped, with the reason, is worth more than the choice itself: it is
what stops the same alternative being proposed again in six months.
