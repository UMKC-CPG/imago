## 78. The Cut of Small Elements in the Stored Matrices

**Status: written 2026-12-31 (task F32). Implements DESIGN 48.
Coded and checked the same day (78.4); not installed.**

The code is in `intgOrtho.F90` (module `O_Orthogonalization`).
The change is one value, stated once.

### 78.1 What the Running Program Gives (Seam Inventory)

Read from the code on 2026-12-31.

**Where the cut is made.** Two routines, the same but for the
kind of number: `makeValeVale` (complex matrices, several
k-points) and `makeValeValeGamma` (real matrices, the one
k-point at the zone centre). Each finishes the orthogonalization
of one matrix,

```
valeVale (j, i) += sum over core functions c of
                      valeCore (c, j) * coreVale (c, i)
```

for the upper triangle, and with `storeFlag == 1` copies each
element into the packed list `packedValeVale` as it is made:
`(1, place)` holds the real part and, in the complex routine,
`(2, place)` the imaginary part. Directly after the copy, a
part whose magnitude is below the local variable
`smallThresh10`, set to 1e-10 at the head of each routine, is
set to zero. `valeVale` itself is not changed by the cut. With
`storeFlag == 0` nothing is packed and nothing is cut; no
caller uses that today.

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
with no cut (DESIGN 48.5; task F33).

**Who reads the packed lists.** `readPackedMatrix` and
`readPackedMatrixAccum` (`matrixSubs.F90`) and the read-once
cache of PSEUDOCODE 37 read them as plain numbers. Nothing
tests an element for being zero. The datasets are created
chunked and compressed (`h5pset_deflate_f`, level 1) in
`hdf5SCFIntg.F90` and `hdf5PSCFIntg.F90`; the cut changes what
is written, not how.

**The value of the input** that DESIGN 48.2 refers to
(`BASISFUNCTION_AND_ELECTROSTATIC_CUTOFFS`, 1e-16 by default)
is NOT read here. The cut is a fixed number of its own that
has the same value; a run that changes the input value does
not change the cut.

### 78.2 The Change

```
module O_Orthogonalization, module data:
   storedElementCut = 1.0e-16      ! a named constant, real

makeValeVale and makeValeValeGamma:
   the local variable smallThresh10 and its assignment go
   the two tests (one in the real routine) become
      if |part| < storedElementCut:  part = 0
```

The constant carries a comment that says what the cut is for
(compression of elements that are noise), why its value is what
it is, and what went wrong at 1e-10 (DESIGN 48.1 to 48.3), so
that a reader of the source who thinks of raising it meets the
reason first.

Nothing else changes: not the callers, not the loop without a
cut for `coreDim == 0`, not the files' layout.

### 78.3 Checks

Under `jobs/claude/force_basis_functions/`.

1. **The engine with the change gives what the scratch engine
   gave at 1e-16.** For the 21 serial reference runs the three
   data files of each run are byte for byte those of
   `cutrun_1em16/`.
2. **Runs that are not relativistic and not spin-polarized**
   keep their total energy to the eight printed decimals of the
   runs with the cut at 1e-10 (`cutrun_1em10/`).
3. **Gold** ends at -35.6854 hartree in 8 iterations, with a
   Darwin energy that is positive.
4. **The MPI engine** on two processes gives the serial results
   for the relativistic KNbO3 run.
5. **The force walk test** of PSEUDOCODE 73.11, item 9, on
   water: the largest difference between an element of the
   Hamiltonian from the force walk and from the stored matrices
   falls from 2e-9 to rounding.

### 78.4 Results (2026-12-31)

All five hold.

1. All 21 runs: the three data files are byte for byte those of
   `cutrun_1em16/` (runs in `cutrun_coded/`). The three iron
   runs end without convergence in both, as they did before.
2. Silicon (six runs), KNbO3 without relativity (three), water
   (two) and helium (two): total energy unchanged in its eight
   printed decimals against `cutrun_1em10/`. One water run
   differs by 1 in the last printed decimal.
3. Gold: -35.68543180 hartree in 8 iterations; Darwin energy
   +0.1319 hartree.
4. Relativistic KNbO3 on two processes (`mpi_coded/`): the
   eigenvalue file is byte for byte the serial one; the
   iteration file and the potential file agree with the serial
   ones to the last printed digit (1e-12 in the energies), as
   the serial and parallel engines did before the change
   (PSEUDOCODE 76.9).
5. Water (`force_walk_coded/water_tight`): the largest
   difference in an element of the Hamiltonian is 6.2e-15
   (before: 2.1e-9), in the overlap 2.2e-16. The largest
   difference in an eigenvalue is 6.8e-10 (before: 1.2e-7).
   That remainder is far above what elements equal to 6e-15
   can give and has not been explained here; the run is
   converged to 1e-9, which is the same size.
