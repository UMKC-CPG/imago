## 78. The Cut of Small Elements in the Stored Matrices

**Status: written 2026-12-31 (task F32). Implements DESIGN 48.
Coded in two steps on that day: first a cut at 1e-16 (78.4,
commit `bc8a480`), then the rounding of every element that
DESIGN 48.2 states (78.2, 78.3, 78.5). Not installed.**

The code is in `intgOrtho.F90` (module `O_Orthogonalization`).
The rule is one statement on the whole packed list.

### 78.1 What the Running Program Gives (Seam Inventory)

Read from the code on 2026-12-31.

**Where the packed list is made.** Two routines, the same but
for the kind of number: `makeValeVale` (complex matrices,
several k-points) and `makeValeValeGamma` (real matrices, the
one k-point at the zone centre). Each finishes the
orthogonalization of one matrix,

```
valeVale (j, i) += sum over core functions c of
                      valeCore (c, j) * coreVale (c, i)
```

for the upper triangle, and with `storeFlag == 1` copies each
element into the packed list `packedValeVale` as it is made:
`(1, place)` holds the real part and, in the complex routine,
`(2, place)` the imaginary part. The places run from 1 to
`currentIndex`, which ends at `valeDim * (valeDim + 1) / 2`.
The list is declared with `packedValeDim * (packedValeDim + 1)
/ 2` places; every caller passes `valeDim` for `packedValeDim`,
so the two counts are equal, but the routine does not require
it. `valeVale` itself is not changed by what is done to the
list. With `storeFlag == 0` nothing is packed; no caller uses
that today.

**Who calls them** (all with `storeFlag == 1`):

- `orthoOL` (`integrals.F90`): the overlap.
- `ortho` (`integrals.F90`): the kinetic energy, the attraction
  to the nuclei, the mass-velocity term, and the matrix of each
  potential Gaussian.
- `ortho3Terms` (`integrals3Terms.F90`): the three components
  of the momentum, dipole and related matrices.
- `orthoHamPSCF` (`integrals.F90`): the Hamiltonian of a
  calculation after the cycle.

Each caller takes this path only when `coreDim /= 0`. With no
core function it packs the matrix itself in a loop of its own,
and the list is stored as computed (DESIGN 48.5; task F33).

**Who reads the packed lists.** `readPackedMatrix` and
`readPackedMatrixAccum` (`matrixSubs.F90`) and the read-once
cache of PSEUDOCODE 37 read them as plain numbers. Nothing
tests an element for being zero. The datasets are created
chunked and compressed (`h5pset_deflate_f`, level 1) in
`hdf5SCFIntg.F90` and `hdf5PSCFIntg.F90`; the rounding changes
what is written, not how.

**The value of the input** that DESIGN 48.2 refers to
(`BASISFUNCTION_AND_ELECTROSTATIC_CUTOFFS`, 1e-16 by default)
is NOT read here. The step is a fixed number of its own; a run
that changes the input value does not change the step.

### 78.2 The Rule

```
module O_Orthogonalization, module data:
   storedElementStep = 2^-53       ! a named constant, real
   stepsPerUnit      = 2^53        ! its reciprocal, exact

makeValeVale and makeValeValeGamma, when storeFlag == 1:
   inside the loop over the upper triangle
      compute the element; copy it into the packed list
      (no test of the element)
   after the loop, in one statement on the filled places
      packedValeVale (:, 1:currentIndex) =
         storedElementStep * nearest whole number to
            (packedValeVale (:, 1:currentIndex) * stepsPerUnit)
```

"Nearest whole number" is the intrinsic `anint`, which returns
a real number, so that a large element does not pass through an
integer and overflow. Both multiplications are by a power of
two and are exact; the only inexact operation is the rounding
that is wanted. An element of magnitude 1 or more comes back
unchanged, and one below half a step comes back as zero.

The constant carries a comment that says what the rounding is
for (compression), why the step is a power of two and this
one, and what went wrong with a cut at 1e-10 (DESIGN 48.1 to
48.3), so that a reader of the source who thinks of a coarser
step meets the reason first.

Nothing else changes: not the callers, not the loop for
`coreDim == 0`, not the files' layout.

### 78.3 Checks

Under `jobs/claude/force_basis_functions/`.

1. **The engine with the rule gives what the scratch engine
   with the rounding gave.** For the 21 serial reference runs
   the three data files of each run are byte for byte those of
   `cutrun_round/`.
2. **The stored files are the size of those of
   `cutrun_round/`**, and every stored element of one run that
   was read back is a multiple of the step.
3. **Gold** ends within 1e-7 hartree of -35.6854 in 8
   iterations, with a Darwin energy that is positive.
4. **The MPI engine** on two processes agrees with the serial
   engine on the relativistic KNbO3 run to the last printed
   digit.
5. **The force walk test** of PSEUDOCODE 73.11, item 9, on
   water: the largest difference between an element of the
   Hamiltonian from the force walk and from the stored matrices
   stays at rounding (below 1e-13).

### 78.4 Results of the First Step: the Cut at 1e-16

The code of commit `bc8a480` set an element below 1e-16 to zero
and left every other element as computed. Its checks, all of
which held:

1. All 21 runs: the three data files were byte for byte those of
   the scratch engine with the cut at 1e-16 (`cutrun_1em16/`;
   runs in `cutrun_coded/`). The three iron runs end without
   convergence in both.
2. Silicon (six runs), KNbO3 without relativity (three), water
   (two) and helium (two): total energy unchanged in its eight
   printed decimals against the cut at 1e-10 (`cutrun_1em10/`).
   One water run differs by 1 in the last printed decimal.
3. Gold: -35.68543180 hartree in 8 iterations; Darwin energy
   +0.1319 hartree.
4. Relativistic KNbO3 on two processes (`mpi_coded/`): the
   eigenvalue file byte for byte the serial one; the iteration
   file and the potential file agree with the serial ones to
   the last printed digit (1e-12 in the energies).
5. Water (`force_walk_coded/water_tight`): the largest
   difference in an element of the Hamiltonian is 6.2e-15
   (with the cut at 1e-10: 2.1e-9), in the overlap 2.2e-16.
   The largest difference in an eigenvalue is 6.8e-10 (1.2e-7).
   That remainder is far above what elements equal to 6e-15
   can give and has not been explained; the run is converged
   to 1e-9, which is the same size.

### 78.5 Results of the Rounding (2026-12-31)

All five checks of 78.3 hold.

1. All 21 runs (`cutrun_roundcoded/`): the three data files are
   byte for byte those of `cutrun_round/`. The three iron runs
   end without convergence in both.
2. The stored files of every run have the same number of bytes
   as those of `cutrun_round/`. Read back from KNbO3, gold and
   water: of 3.4 million stored elements of the matrices this
   section governs, none is off a multiple of the step.
3. Gold: -35.68543175 hartree in 8 iterations; Darwin energy
   +0.1319 hartree.
4. Relativistic KNbO3 on two processes (`mpi_roundcoded/`): the
   eigenvalues are the serial ones; the energies of the
   iteration file agree to 3e-13 and the potential file to one
   unit of its last printed digit.
5. Water (`force_walk_roundcoded/water_tight`): the largest
   difference in an element of the Hamiltonian is 1.0e-14, in
   the overlap 2.2e-16. The largest difference in an eigenvalue
   is 6.8e-10, as it was with the cut at 1e-16 (78.4, item 5),
   and is as little explained.
