## 28. `atomRSCF`: the Atom on a Radial Grid

*Serves VISION Goal 9 ("the atomic functions are made at the level
of the layer"). Placed by ARCHITECTURE 17.6, whose rulings of
2026-12-23 this section follows. It is the design of TODO R26 and
meets the requirement R36 puts on it. PSEUDOCODE 54 is written from
it; nothing under `src/` is to be written from this section
directly.*

*Read by the programmer on 2026-12-23; his rulings are in 28.18.
Paragraphs marked "amended" were changed after that reading, while
PSEUDOCODE 54 was written and checked against this section.*

### Sections

This file is the index of `28-atom-rscf/`; the subsections live
there, one per file.

| # | Section |
| --- | --- |
| 28.1 | [Problem][28.1] |
| 28.2 | [Units, Symbols and the Three Equations][28.2] |
| 28.3 | [The Orbitals and Their Electrons][28.3] |
| 28.4 | [The Grid][28.4] |
| 28.5 | [Solving for One Orbital: the Plan][28.5] |
| 28.6 | [Solving for One Orbital: the Steps][28.6] |
| 28.7 | [The Density and the Potential][28.7] |
| 28.8 | [The Functionals][28.8] |
| 28.9 | [Reaching Self-Consistency][28.9] |
| 28.10 | [The Total Energy][28.10] |
| 28.11 | [Measures of Reach][28.11] |
| 28.12 | [Input][28.12] |
| 28.13 | [Output][28.13] |
| 28.14 | [Checks][28.14] |
| 28.15 | [What `atomSCF` Does, and What Becomes of Each Part][28.15] |
| 28.16 | [Seam Inventory][28.16] |
| 28.17 | [What This Section Does Not Settle][28.17] |
| 28.18 | [For the Programmer's Ruling][28.18] |
| 28.19 | [Sources, and What Here Is Not New][28.19] |
| 28.20 | [The `scalar` Equation and Its Density, as Ruled 2026-12-24][28.20] |

[28.1]: 28-atom-rscf/01-problem.md
[28.2]: 28-atom-rscf/02-units-symbols-equations.md
[28.3]: 28-atom-rscf/03-orbitals-and-electrons.md
[28.4]: 28-atom-rscf/04-grid.md
[28.5]: 28-atom-rscf/05-one-orbital-plan.md
[28.6]: 28-atom-rscf/06-one-orbital-steps.md
[28.7]: 28-atom-rscf/07-density-and-potential.md
[28.8]: 28-atom-rscf/08-functionals.md
[28.9]: 28-atom-rscf/09-self-consistency.md
[28.10]: 28-atom-rscf/10-total-energy.md
[28.11]: 28-atom-rscf/11-measures-of-reach.md
[28.12]: 28-atom-rscf/12-input.md
[28.13]: 28-atom-rscf/13-output.md
[28.14]: 28-atom-rscf/14-checks.md
[28.15]: 28-atom-rscf/15-atomscf-parts.md
[28.16]: 28-atom-rscf/16-seam-inventory.md
[28.17]: 28-atom-rscf/17-not-settled.md
[28.18]: 28-atom-rscf/18-for-ruling.md
[28.19]: 28-atom-rscf/19-sources.md
[28.20]: 28-atom-rscf/20-scalar-equation-as-ruled.md
