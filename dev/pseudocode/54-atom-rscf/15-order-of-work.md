### 54.15 Order of work

Each step is built and tested before the next begins. Builds go to
`jobs/claude/atom_rscf/build` with an overlay `bin` beside it, never
to a production build tree.

1. `atomicPhysics.f90` and the change to `basisContract` (54.2);
   the existing tests of `basisContract` pass.
2. The comments of `radialGrid.f90` (54.6); `atomSCF` and
   `contract` build, and the silicon `atomSCF` run writes the same
   `numericalPot.dat`, byte for byte, as `atomSCF` built from the
   source before the change. (Corrected 2026-12-23: this said "the
   shipped potential file". The shipped file was written by another
   compiler, which prints fewer digits, and no build made here
   reproduces it to the byte; the numbers agree to 4e-12 in the
   fitted potential.)
3. `atomXC.f90`, `atomXCTest.f90` and tests 1 to 4. This step
   needs `src/xcFunctionals.f90` and `xcFunctionalTest`, which are
   step 1 of PSEUDOCODE 53.7; that step is done first. Steps 1 and
   2 here do not depend on it.
4. Data, input, grid, the equations and the orbital solver, driven
   by `BARE_NUCLEUS_TEST`; tests 5 to 7, 12 and 14.
5. The potential, the main loop and the output; tests 8 to 11 and
   15 to 18.
6. Test 13 and the checks made by hand.
7. The comment in `potentialUpdate.F90` (54.5), when the work of
   PSEUDOCODE 53 is committed.

