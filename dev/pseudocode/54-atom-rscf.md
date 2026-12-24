## 54. `atomRSCF`: the Atom on a Radial Grid
## (DESIGN 28)

Written 2026-12-23 before any code existed, after the programmer
read DESIGN 28 and gave the five rulings recorded in 28.18, and
revised the same day for his rulings of DESIGN 29.10 (54.5, 54.13,
54.14 and 54.15). Read by the programmer 2026-12-23, after which
coding began in the order of 54.15. What coding showed that this
section had wrong or had left out is listed in 54.17; those entries
were written AFTER the code and have not been read by him.

Symbols are those of DESIGN 28: P and the second function (Q for
`dirac` and `scalar`, G for `schroedinger`), V, E, l, kappa, M
(28.2); the grid numbers R_max, A, B and a (28.4); n(r), V_H, v_xc
(28.7). Hartree atomic units throughout. "Point i" is grid point i,
counted from 1; point 1 is the nucleus, r = 0.

`atomRSCF` compiles the module of functionals that the engine
compiles, `O_XCFunctionals` in `src/xcFunctionals.f90` (ARCHITECTURE
18; PSEUDOCODE 53.2). That file is written by the work of PSEUDOCODE
53, and must exist before step 3 of 54.15.

### Sections

This file is the index of `54-atom-rscf/`; the subsections live
there, one per file. A title names the source file that the
subsection governs, where it governs one.

| # | Section |
| --- | --- |
| 54.1 | [What this codes][54.1] |
| 54.2 | [The shared names (`atomicPhysics.f90`)][54.2] |
| 54.3 | [Data (`atomData.f90`)][54.3] |
| 54.4 | [Reading the input (`atomInput.f90`)][54.4] |
| 54.5 | [The functionals (`atomXC.f90`)][54.5] |
| 54.6 | [The grid and its integrals (`atomGrid.f90`)][54.6] |
| 54.7 | [The three equations as one pair (`atomRadialEq.f90`)][54.7] |
| 54.8 | [Solving one orbital (`atomOrbital.f90`)][54.8] |
| 54.9 | [Density, potential and energy (`atomPotential.f90`)][54.9] |
| 54.10 | [The main program (`atomRSCF.f90`)][54.10] |
| 54.11 | [The measures of reach (`atomMeasures.f90`)][54.11] |
| 54.12 | [Output (`atomOutput.f90`)][54.12] |
| 54.13 | [The build][54.13] |
| 54.14 | [Tests][54.14] |
| 54.15 | [Order of work][54.15] |
| 54.16 | [Things a coder could get wrong][54.16] |
| 54.17 | [Found while coding step 4 (2026-12-23)][54.17] |
| 54.18 | [Found in step 5 (2026-12-24)][54.18] |
| 54.19 | [Found in step 6 (2026-12-24)][54.19] |
| 54.20 | [The `scalar` equation as ruled (DESIGN 28.20)][54.20] |

[54.1]: 54-atom-rscf/01-what-this-codes.md
[54.2]: 54-atom-rscf/02-shared-names.md
[54.3]: 54-atom-rscf/03-data.md
[54.4]: 54-atom-rscf/04-reading-input.md
[54.5]: 54-atom-rscf/05-functionals.md
[54.6]: 54-atom-rscf/06-grid-and-integrals.md
[54.7]: 54-atom-rscf/07-three-equations-one-pair.md
[54.8]: 54-atom-rscf/08-solving-one-orbital.md
[54.9]: 54-atom-rscf/09-density-potential-energy.md
[54.10]: 54-atom-rscf/10-main-program.md
[54.11]: 54-atom-rscf/11-measures-of-reach.md
[54.12]: 54-atom-rscf/12-output.md
[54.13]: 54-atom-rscf/13-build.md
[54.14]: 54-atom-rscf/14-tests.md
[54.15]: 54-atom-rscf/15-order-of-work.md
[54.16]: 54-atom-rscf/16-coder-pitfalls.md
[54.17]: 54-atom-rscf/17-found-coding-step-4.md
[54.18]: 54-atom-rscf/18-found-step-5.md
[54.19]: 54-atom-rscf/19-found-step-6.md
[54.20]: 54-atom-rscf/20-scalar-equation-as-ruled.md
