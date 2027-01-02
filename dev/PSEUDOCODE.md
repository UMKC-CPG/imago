# Pseudocode — Index

> **Document hierarchy:** VISION -> ARCHITECTURE -> DESIGN
> -> **PSEUDOCODE** -> Code. For the design rationale behind
> these algorithms, see `DESIGN.md`.

---

**This file is an index, not the pseudocode.** Each numbered section
lives in its own file under `dev/pseudocode/`. Read this table to
find the section you need, then read only that file. The layout rule
that governs this file and its directory is stated once, in
`README.md`.

**This is the gate.** No file under `src/` is edited until the
governing section here exists and already describes the change. See
"Chain Discipline" in `../CLAUDE.md`. When beginning a coded task,
name the section from this table that governs it.

## Sections

The "Design" column names the DESIGN section each one implements, as
its own heading states it. A dash means the heading names no DESIGN
section.

| # | Section | Design |
| --- | --- | --- |
| 1 | [Generate Tetrahedra][1] | 1.2 |
| 2 | [LAT TDOS][2] | 1.3 |
| 2a | [Bloechl Corner DOS Weights][2a] | 1.3 |
| 3 | [electronPopulation_LAT][3] | 1.5 |
| 3a | [Bloechl Corner Integration Weights][3a-weights] | 1.5 |
| 3a | [LAT in the SCF Occupation Path][3a-scf] | 1.6 |
| 4 | [Build Atom Permutation Table][4] | 2.4, 2.7 |
| 4a | [Build Inverse Atom Permutation][4a] | 1.4, 2.4 |
| 4b | [Conv-abc On-Disk Operations and Lattice Conjugation][4b] | 2.7 |
| 4c | [K-Point Mesh Selection and Reduction][4c] | 3.7-3.11 |
| 4d | [Wiring the Mesh Map Through makeinput -> kp-file -> imago][4d] | 3.2 |
| 4e | [Adaptive Mesh Climb][4e] | 3.12 |
| 5 | [Save fullKPToIBZOpMap][5] | 2.4 |
| 6 | [Corrected Effective Charge][6] | 2.4 |
| 7 | [Corrected Bond Order][7] | 2.4 |
| 7a | [POPTC IBZ Unfolding][7a] | 2.5 |
| 8 | [LAT PDOS][8] | 1.4 |
| 9 | [UFF Bond Parameter Computation][9] | 4.2 |
| 10 | [Angle Clustering and Force Constants][10] | 4.8 |
| 11 | [Initial SCF Potential Database][11] | 5 |
| 12 | [imago.py Callable API][12] | 6.1 |
| 13 | [kaleidoscope Flight Dispatch][13] | 6.2 |
| 14 | [makeinput Callable Build API][14] | 6.3 |
| 15 | [Historical Guidance Dataspace][15] | 7 |
| 16 | [Resource & Cost Guidance Dataspace][16] | 8 |
| 17 | [Output Control and Citation Banner][17] | 10 |
| 18 | [POPTC Decomposition Index][18] | 11 |
| 19 | [LAT Optical Integration][19] | 12 |
| 20 | [Symmetrize Atom-Resolved Results][20] | 1.7 |
| 21 | [Optical Cartesian Components][21] | 13 |
| 22 | [imagoKKc's Output File Lifecycle][22] | — |
| 23 | [Gaussian Per-Atom PDOS Unfolding][23] | — |
| 24 | [The O_MPI Module][24] | 9.1, 9.2 |
| 25 | [Distributing the Three-Centre Potential Terms][25] | 9.5 |
| 26 | [The Eigensolver Boundary and the K-Point Deal][26] | 9.6 |
| 27 | [The Collective ELPA Solve][27] | 9.6, 9.3 |
| 28 | [Distributing the Electrostatic Setup][28] | 9.2, 9.8 |
| 29 | [The Valence Density on the K-Point Deal][29] | 9.6 |
| 30 | [The Valence Density Split Measurement][30] | 9.6 |
| 31 | [The Density-Matrix Build as a Rank-k Update][31] | 9.6 |
| 32 | [Dealing the Atom-Pair Loop of the Two-Centre Stages][32] | 9.9 |
| 33 | [The Eigenvector Destination Slab of the Analysis Readers][33] | 2.8 |
| 34 | [The State Projection as a Matrix Product][34] | 9.10 |
| 35 | [The Single-Run Resource Specification][35] | 14 |
| 36 | [The Distributed Valence Density Build][36] | 9.6 |
| 37 | [The Read-Once Integral Cache (Serial, Valence)][37] | 9.6, 9.7 |
| 38 | [The Bond Order and Effective Charge as a Matrix Product][38] | 9.10 |
| 39 | [The Optical Momentum Sum as a Matrix Product][39] | 9.10 |
| 40 | [The Stage Timing Report][40] | 9.11 |
| 41 | [Electric Polarization by the Berry-Phase Method][41] | 15 |
| 42 | [Scalar-Relativistic Correction (Pauli Scheme)][42] | 16 |
| 43 | [Selecting the Exchange-Correlation Treatment][43] | 17 |
| 44 | [The Grasp2K Driver][44] | 18 |
| 45 | [From Grasp2K Orbitals to a Gaussian Basis][45] | 19 |
| 46 | [A Fitted Basis Database in makeinput][46] | 20 |
| 47 | [Reporting the Conditioning of the Overlap Matrix][47] | 21 |
| 48 | [Reference System Tags and the Basis Test Runner][48] | 22 |
| 49 | [The Exchange-Correlation Mesh: Which Atoms Bound a Ray][49] | 23 |
| 50 | [The Boys Function: A Table Written by the Generator][50] | 24 |
| 51 | [`basisContract`: Solving the Atom in a List of Gaussians][51] | 25 |
| 52 | [The Basis-Quality Report][52] | 26 |
| 53 | [The Ceperley-Alder Functional in the Functional Module][53] | 29 |
| 54 | [`atomRSCF`: the Atom on a Radial Grid][54] | 28 |
| 55 | [Wigner and Hedin-Lundqvist in the Functional Module][55] | 30 |
| 56 | [Full Precision in the Output of `applySpaceGroup`][56] | 31 |
| 57 | [Dividing `makeSCFPot`, Step 1: Internal Routines][57] | 32 |
| 58 | [Dividing `makeSCFPot`, Step 2: the Inactive Text][58] | 33 |
| 59 | [Dividing `makeSCFPot`, Step 3: the Mixing Module][59] | 34 |
| 60 | [Dividing `makeSCFPot`, Step 4A: the Measure Moved][60] | 35 |
| 61 | [Dividing `makeSCFPot`, Step 4B: Energy, Density, Spin][61] | 35 |
| 62 | [Dividing `makeSCFPot`, Step 5: Named Arrays][62] | 36 |
| 63 | [Dividing `makeSCFPot`, Step 6: the Step Modules][63] | 37 |
| 64 | [von Barth-Hedin in the Functional Module][64] | 38 |
| 65 | [`pbe` Repaired and Moved to the Functional Module][65] | 39 |
| 66 | [`pbe` in the Form of `libxc`; the Fit by Parts][66] | 41 |
| 67 | [Dividing `makeSCFPot`, Step 7: One Call of the Functional][67] | 40 |
| 68 | [The Real-Space Sum of the Residual-Charge Potential][68] | 43 |
| 69 | [The Exchange-Correlation Mesh: One Rule for Rays and Points][69] | 45 |
| 70 | [The Force on the Atoms: the Frame of the Stage][70] | 42 |
| 71 | [The Force on the Atoms: the Terms of the Fitted Charges][71] | 42, 44 |
| 72 | [The Force on the Atoms: the Exchange-Correlation Mesh][72] | 44 |
| 73 | [The Force on the Atoms: the Terms of the Basis Functions][73] | 42 |
| 74 | [The Electrostatic Energy of a Cell with Net Charge][74] | 46 |
| 75 | [Stating the Net Charge of a Cell][75] | 47 |
| 76 | [The Force on the Atoms: Dealing the Loops among the Processes][76] | 42 |
| 77 | [Square Roots in Place of Real Powers in the Integrals][77] | — |
| 78 | [The Cut of Small Elements in the Stored Matrices][78] | 48 |
| 79 | [Roots and Products in Place of Real Powers][79] | — |
| 81 | [The List of Potential Sites in Reach: Electronic Stage][81] | 50 |
| 82 | [The List of Potential Sites in Reach: Nuclear Stage][82] | 50 |
| 83 | [The List of Potential Sites in Reach: gaussOverlapHamPSCF][83] | 50 |

[1]: pseudocode/01-generate-tetrahedra.md
[2]: pseudocode/02-lat-tdos.md
[2a]: pseudocode/02a-bloechl-dos-weights.md
[3]: pseudocode/03-electron-population-lat.md
[3a-weights]: pseudocode/03a-bloechl-integration-weights.md
[3a-scf]: pseudocode/03a-lat-scf-occupation.md
[4]: pseudocode/04-atom-permutation-table.md
[4a]: pseudocode/04a-inverse-atom-permutation.md
[4b]: pseudocode/04b-conv-abc-operations.md
[4c]: pseudocode/04c-kpoint-mesh-selection.md
[4d]: pseudocode/04d-mesh-map-wiring.md
[4e]: pseudocode/04e-adaptive-mesh-climb.md
[5]: pseudocode/05-save-kpoint-op-map.md
[6]: pseudocode/06-corrected-effective-charge.md
[7]: pseudocode/07-corrected-bond-order.md
[7a]: pseudocode/07a-poptc-ibz-unfolding.md
[8]: pseudocode/08-lat-pdos.md
[9]: pseudocode/09-uff-bond-parameters.md
[10]: pseudocode/10-angle-clustering.md
[11]: pseudocode/11-initial-potential-db.md
[12]: pseudocode/12-imago-callable-api.md
[13]: pseudocode/13-flight-dispatch.md
[14]: pseudocode/14-makeinput-build-api.md
[15]: pseudocode/15-guidance-dataspace.md
[16]: pseudocode/16-resource-cost-dataspace.md
[17]: pseudocode/17-output-control-banner.md
[18]: pseudocode/18-poptc-decomposition.md
[19]: pseudocode/19-lat-optical-integration.md
[20]: pseudocode/20-symmetrize-atom-results.md
[21]: pseudocode/21-optical-cartesian.md
[22]: pseudocode/22-imagokkc-output-files.md
[23]: pseudocode/23-gaussian-pdos-unfolding.md
[24]: pseudocode/24-o-mpi-module.md
[25]: pseudocode/25-three-centre-terms.md
[26]: pseudocode/26-kpoint-deal.md
[27]: pseudocode/27-collective-elpa-solve.md
[28]: pseudocode/28-electrostatic-setup.md
[29]: pseudocode/29-valence-density-deal.md
[30]: pseudocode/30-valence-split-measurement.md
[31]: pseudocode/31-density-rank-k-update.md
[32]: pseudocode/32-atom-pair-deal.md
[33]: pseudocode/33-eigenvector-slab.md
[34]: pseudocode/34-state-projection-product.md
[35]: pseudocode/35-single-run-resources.md
[36]: pseudocode/36-distributed-density-build.md
[37]: pseudocode/37-read-once-integral-cache.md
[38]: pseudocode/38-bond-order-product.md
[39]: pseudocode/39-optical-momentum-product.md
[40]: pseudocode/40-stage-timing-report.md
[41]: pseudocode/41-berry-phase-polarization.md
[42]: pseudocode/42-scalar-relativistic.md
[43]: pseudocode/43-feature-selection.md
[44]: pseudocode/44-grasp-driver.md
[45]: pseudocode/45-grasp-parser-fitter.md
[46]: pseudocode/46-fitted-basis-database.md
[47]: pseudocode/47-overlap-conditioning.md
[48]: pseudocode/48-basis-test-runner.md
[49]: pseudocode/49-xc-mesh-ray-bounds.md
[50]: pseudocode/50-boys-function.md
[51]: pseudocode/51-basis-contract.md
[52]: pseudocode/52-basis-quality-report.md
[53]: pseudocode/53-ceperley-alder-functional.md
[54]: pseudocode/54-atom-rscf.md
[55]: pseudocode/55-wigner-hedin-lundqvist-functionals.md
[56]: pseudocode/56-space-group-output-precision.md
[57]: pseudocode/57-makescfpot-internal-routines.md
[58]: pseudocode/58-makescfpot-inactive-text.md
[59]: pseudocode/59-scf-mixing-module.md
[60]: pseudocode/60-scf-convergence-module-move.md
[61]: pseudocode/61-scf-convergence-measures.md
[62]: pseudocode/62-makescfpot-named-arrays.md
[63]: pseudocode/63-makescfpot-step-modules.md
[64]: pseudocode/64-von-barth-hedin-functional.md
[65]: pseudocode/65-pbe-repair-and-move.md
[66]: pseudocode/66-pbe-in-the-form-of-libxc.md
[67]: pseudocode/67-one-call-of-the-functional.md
[68]: pseudocode/68-residual-sum-loop-exit.md
[69]: pseudocode/69-xc-mesh-one-rule.md
[70]: pseudocode/70-force-frame.md
[71]: pseudocode/71-force-fitted-charges.md
[72]: pseudocode/72-force-xc-mesh.md
[73]: pseudocode/73-force-basis-functions.md
[74]: pseudocode/74-charged-cell-energy.md
[75]: pseudocode/75-stating-the-net-charge.md
[76]: pseudocode/76-force-deal.md
[77]: pseudocode/77-square-roots-in-the-integrals.md
[78]: pseudocode/78-stored-matrix-cut.md
[79]: pseudocode/79-roots-in-place-of-real-powers.md
[81]: pseudocode/81-potential-site-list.md
[82]: pseudocode/82-site-list-nuclear-stage.md
[83]: pseudocode/83-site-list-pscf-hamiltonian.md

<!-- Add a row AND its link line here in the SAME edit that creates
     the file. Numbers are never reused. -->

## Irregularities carried from the single-file document

These are recorded so that a reader is not misled by them, and each
has a task in the task list. None is to be repaired in passing.

- **Two sections are numbered 3a.** A citation of "PSEUDOCODE 3a"
  must be resolved by its subject: corner integration weights
  (DESIGN 1.5) or the SCF occupation path (DESIGN 1.6).
- **Lettered sections (2a, 3a, 4a-4e, 7a) are full sections,** not
  parts of the section whose number they share. Each has its own
  file.
- **No "Governs" column yet.** Which source files a section governs
  is stated, where it is stated at all, in the section's own text.
  Until the column exists, the gate is answered by searching
  `dev/pseudocode/` for the source file's name.
- **Each section file opens with its original heading** and carries
  no `Parent:` line pointing back at this index.

## Conventions

**Numbering is stable.** Sections are cited by number from TODO, from
other sections, and from about 1,900 source comments. Append rather
than renumber.

**A large section becomes a directory.** When a section file passes
roughly 1,500 lines, split it along its numbered subsections by the
layout rule: `11-topic.md` stays where it is and becomes an index
over `11-topic/01-subtopic.md` and its siblings. Pseudocode 11.3 is
still 11.3.

**Use the names the code uses.** The variable names here should be
the ones that appear in `src/`, following the naming rules in
`../CLAUDE.md`. Pseudocode that renames everything cannot be checked
against the implementation by eye, which is the whole point of it.

**Language-agnostic, but concrete.** No language syntax, but no
hand-waving either: loop bounds, index origins, allocation, and error
paths are all specified.

**Never edit upward to match code.** A disagreement between this
document and the source means the source is wrong, unless the source
has first been verified against DESIGN. See `../CLAUDE.md`.
