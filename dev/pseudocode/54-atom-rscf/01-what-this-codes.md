### 54.1 What this codes

One new program and one test program in `src/atomicBasis/`, one
small module that `basisContract` is changed to share, and comments
in two existing files.

    src/atomicBasis/
      atomicPhysics.f90   names and the speed of light      (54.2)
      atomData.f90        the data module                   (54.3)
      atomInput.f90       reading and checking the input    (54.4)
      atomXC.f90          the functionals                   (54.5)
      atomGrid.f90        the grid and its integrals        (54.6)
      atomRadialEq.f90    the three equations as one pair   (54.7)
      atomOrbital.f90     solving one orbital               (54.8)
      atomPotential.f90   density, potential, energy        (54.9)
      atomMeasures.f90    the measures of reach             (54.11)
      atomOutput.f90      the five output files             (54.12)
      atomRSCF.f90        the main program                  (54.10)
      atomXCTest.f90      the test program                  (54.14)
    src/tests/test_atom_rscf.py                             (54.14)

Changed:

- `src/atomicBasis/contractData.f90`, `contractInput.f90` and
  `CMakeLists.txt`, as 54.2 and 54.13 say. PSEUDOCODE 51.5 and 51.6
  are edited in the same commit as this section to say the same.
- `src/radialGrid.f90`: comments only (54.6).
- `src/imago/potentialUpdate.F90`: one comment (54.5).

In the edit that adds the program: the entries of ARCHITECTURE 1, 2
and 4 that 17.11 names.

