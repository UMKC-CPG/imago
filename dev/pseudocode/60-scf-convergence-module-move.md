## 60. Dividing `makeSCFPot`, Step 4, Stage A: the Convergence
## Measure Moved (DESIGN 35; ARCHITECTURE 19.6 step 4; TODO R43)

*Written 2026-12-26 on the programmer's rulings of that day
(DESIGN 35.10). Nothing here is coded, and no file under `src/`
is edited until he says so. This is stage A of DESIGN 35.1: a
move, with nothing a run produces changed. Stage B (the new
measures, columns and limits) gets its own section when this
one is done.*

### 60.1 What This Codes

| File | Change |
| --- | --- |
| `src/imago/scfConvergence.F90` | new: module `O_SCFConvergence` |
| `src/imago/potentialUpdate.F90` | the arithmetic leaves |
| `src/imago/real/CMakeLists.txt` | the new source |
| `src/imago/complex/CMakeLists.txt` | the new source |
| `src/imago/auxiliary/scfConvergenceTest.f90` | new: test program |
| `src/imago/auxiliary/CMakeLists.txt` | the test program |
| `src/tests/test_scf_convergence.py` | new: judges it |

"Lines a-b" means lines of `src/imago/potentialUpdate.F90` at
commit `5e5220c`. The seam inventory is DESIGN 35.5.

### 60.2 The Module

```
module O_SCFConvergence

   use O_Kinds
   implicit none
   private
   public :: convergenceRecord, convergenceLimits
   public :: startMeasure, addSiteToMeasure, finishMeasure,
             isConverged

   type convergenceRecord
      real (kind=double) :: potentialChange
   end type
   type convergenceLimits
      real (kind=double) :: potential
   end type

   real (kind=double) :: largestPotentialChange   ! module data:
      ! the running largest value while the sites are gone through.

contains
```

The two types have one component each in this stage; stage B
adds the others, which is why they are types now. The head of
the file says what the module is for, defines the measure in
words and as a formula (DESIGN 35.2 item 1), and says what the
mesh operator is: the matrix that turns the coefficients of a
function in the potential's Gaussians into the values of the
function at the points of one site's mesh.

**`startMeasure ()`**: `largestPotentialChange = 0`.

**`addSiteToMeasure (meshOperator, meshWeights, numMeshPoints,
potChange)`**

```
real, intent(in) :: meshOperator(:,:)   ! (vectorLength, mesh points)
real, intent(in) :: meshWeights(:)      ! (mesh points)
integer, intent(in) :: numMeshPoints    ! points in use at this site
real, intent(in) :: potChange(:,:)      ! (vectorLength, channels)

allocate meshChange (numMeshPoints)
do channel = 1, size (potChange, 2)
   do point = 1, numMeshPoints
      meshChange(point) = sum (meshOperator(:,point)
                               * potChange(:,channel))
   weightSum      = sum (meshWeights(:numMeshPoints))
   weightedSquare = sum (meshWeights(:numMeshPoints)
                         * meshChange(:numMeshPoints)**2)
   siteChange     = sqrt (weightedSquare / weightSum)
   largestPotentialChange = max (siteChange, largestPotentialChange)
release meshChange
```

This is lines 2200-2212 with the names changed:

| Today | In the module |
| --- | --- |
| `exchRhoOp(:,k,1)` | `meshOperator(:,point)` |
| `radialWeight` | `meshWeights` |
| `numRayPoints` | `numMeshPoints` |
| `realSpacePotDiff(k,j)` | `meshChange(point)` |
| `radialWeightSum` | `weightSum` |
| `weightedPotDiff` | `weightedSquare` |
| `averageDelta(siteIndex)` | `siteChange` |
| `testableDelta` | `largestPotentialChange` |

The order of the statements, of the two sums, and of the
arguments of `max` is kept. Two things are not carried, and
neither can change a number: `maxDelta(siteIndex) = maxval
(...)` (line 2206), which is set and never read anywhere; and
the arrays over sites `averageDelta` and `maxDelta`, of which
only the current site's place was ever used.

**`finishMeasure (record)`**: `record%potentialChange =
largestPotentialChange`.

**`isConverged (record, limits)`**, a logical function:
`record%potentialChange < limits%potential`, the comparison of
line 2541.

No clean-up routine in this stage: the module keeps nothing
between iterations until stage B.

### 60.3 `potentialUpdate.F90`

1. **`use`** `O_SCFConvergence, only: convergenceRecord,
   convergenceLimits, startMeasure, addSiteToMeasure,
   finishMeasure, isConverged`, with a comment.
2. **Host declarations.** New: `convergence`, of type
   `convergenceRecord`, and `limits`, of type
   `convergenceLimits`, each with a comment. Gone: `siteIndex`
   (line 145), `radialWeightSum`, `weightedPotDiff` (185, 186),
   `realSpacePotDiff`, `averageDelta`, `maxDelta` (263-265).
   Before each is removed the file is searched: none may be
   used outside lines 2130-2223. `testableDelta` stays (the
   iteration file's fourth column reads it).
3. **`measureConvergence`** (lines 2151-2223) becomes:

   ```
   call startMeasure
   do i = 1, numPotSites
      currentType = potSites(i)%potTypeAssn
      if (potTypes(currentType)%covalentRadius < smallThresh) cycle
      the three reads of lines 2187-2195, unchanged
      call addSiteToMeasure (exchRhoOp(:,:,1), radialWeight,
            numRayPoints, potChange)
   enddo
   call finishMeasure (convergence)
   testableDelta = convergence%potentialChange
   deallocate (exchRhoOp); deallocate (radialWeight)
   deallocate (potChange)
   ```

   Its comments stay with their statements; the comment on
   `siteIndex` (2160-2162) goes with the variable. The head
   comment (2130-2150) is brought into agreement: what the
   module does, what the host still does and why (DESIGN 35.4).
4. **`decideConvergence`** (lines 2533-2547):

   ```
   limits%potential = convgTest
   if (isConverged (convergence, limits)) then
      converged = 1
   else
      currIteration = currIteration + 1
   endif
   ```

   Head comment brought into agreement.
5. The host's step list (lines 32-84) says that steps 10 and 15
   do their arithmetic in `O_SCFConvergence`.

### 60.4 The Build

`../scfConvergence.F90` goes on the line of `../scfMixing.F90`
in the two engine lists. In `auxiliary/CMakeLists.txt`: a
target `scfConvergenceTest` from `../../kinds.f90`,
`../scfConvergence.F90`, `scfConvergenceTest.f90`, added to the
module-directory list and the install list, with a comment like
its neighbours'.

### 60.5 The Test Program and Its Tests

`scfConvergenceTest` reads from standard input, list-directed:
the vector length, the number of channels, the number of sites;
`potChange`, one channel to a line; then for each site the
number of mesh points held, the number in use, the weights, and
the operator, one mesh point to a line. It calls
`startMeasure`, `addSiteToMeasure` for each site, and
`finishMeasure`, and prints `potentialChange` with seventeen
figures. Then it reads a number of limits and prints, for each,
the limit and `T` or `F` from `isConverged`. It judges nothing.

`test_scf_convergence.py` (pattern and security shape of
`test_scf_mixing.py`) judges:

1. One site, one channel, against the formula in `numpy`.
2. Several sites: the largest is returned, wherever it stands
   in the order.
3. Two channels: the largest over both.
4. Mesh points held but not in use do not count (they are given
   large values, which must not show).
5. A function that is constant on the mesh gives that constant,
   whatever the weights: a check that needs no second coding.
6. `isConverged`: below the limit passes; equal to the limit
   does not; above does not.
7. A second measurement in the same run of the program starts
   from zero (the program is given two blocks).

Each is shown to fail on a spoiled module, built under
`jobs/claude/makescfpot_step4/spoiled/`: the weights ignored;
the square root left out; `max` replaced by the last site; the
count of points in use ignored; `<` made `<=`; `startMeasure`
made to do nothing.

### 60.6 What Must Not Happen

- The module must not `use` any module but `O_Kinds`.
- The sums are not replaced by `matmul` or `dot_product`.
- `exchRhoOp(:,:,1)` is passed as a section; it is not copied
  into another array first.
- No output of a run changes: no new line, column or message.

### 60.7 Order of Work

Under `jobs/claude/makescfpot_step4/`, which holds scripts,
logs, overlays and runs. **No new build tree:** the trees of
step 3 (`jobs/claude/makescfpot_step3/cmake_build` and
`cmake_build_mpi`) are rebuilt incrementally, one after the
other (the session has one core), and their step 3 executables,
already copied to `makescfpot_step3/bin` and `bin_mpi`, are the
baseline.

1. The module and the test program; build the test program;
   the tests of 60.5; the spoiled copies.
2. The edits of 60.3 and 60.4; incremental builds, serial then
   MPI; warnings naming the two files.
3. All twenty-four reference runs: the three files byte for
   byte.
4. The suite; the stage time, KNbO3, five alternating runs.
5. Results into DESIGN 35.9; ARCHITECTURE 19.6; TODO R43.
6. Installing waits for the programmer's word.
