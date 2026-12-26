## 61. Dividing `makeSCFPot`, Step 4, Stage B: the Measures of
## Energy, Density and Spin (DESIGN 35; ARCHITECTURE 19.13; R43)

*Written 2026-12-26 on the programmer's rulings of that day
(DESIGN 35.10), after stage A (PSEUDOCODE 60) was coded and
checked. Coded and checked the same day; the results, and the
two small places where the code departs from this section, are
in DESIGN 35.9. Stage A moved the one measure that
exists; this stage adds the others, the limits that say which
must pass, and the columns and lines that report them. It
changes files a run writes and one file a run reads.*

"Lines a-b" means lines at commit `64bb577` of the file named.

### 61.1 What This Codes

| File | Change |
| --- | --- |
| `src/imago/scfConvergence.F90` | five more measures; clean-up |
| `src/imago/potentialUpdate.F90` | steps 10, 13, 14, 15 |
| `src/imago/potential.f90` | three more limits held |
| `src/imago/input.f90` | three more entries read |
| `src/imago/imago.F90` | header of the iteration file; clean-up |
| `src/scripts/makeinput.py`, `makeinputrc.py` | three entries |
| `src/scripts/imago.py` | the label from column 14 |
| `src/imago/auxiliary/scfConvergenceTest.f90` | iterations |
| `src/tests/test_scf_convergence.py` | the new cases |
| `src/tests/test_imago_api.py` | the label from column 14 |
| `src/tests/test_makeinput_convergence.py` | new: the entries |

### 61.2 Seam Inventory, Beyond DESIGN 35.5

Each of these was read in the code before this was written.

- **The density on a mesh.** The value at mesh point `p` of a
  charge whose coefficients are `c` is `sum (exchRhoOp(:,p,1) *
  c(:))`: this is how `formMeshDensities` forms every density
  (its lines "coreSum", "totalSum"). So the mesh operator that
  `addSiteToMeasure` is already handed serves the density
  measure too, with no further read.
- **The valence charge** is `generalRho(:,2)`: set by
  `fitValenceCharge` (step 1; the statement that adds the
  correction for the number of electrons), not altered by any
  later step, released by `releaseUpdateArrays` (step 16). In a
  spin-polarized run it is the sum of both spins.
- **The charge of one site of a type** is `sum (generalRho
  (first:last,2) * intgConsts(first:last))` with `first =
  cumulAlphaSum + 1` and `last = cumulAlphaSum + numAlphas` of
  the type: the sum `sumMagneticMoments` forms with column 8.
  No routine forms it today; `measureConvergence` will.
- **`typesMagneticMoment (numPotTypes)`** is allocated by
  `fitValenceCharge` (line 405) and released by
  `releaseUpdateArrays`, **in every run**, but filled only when
  `spin == 2`. `totalMagneticMoment` likewise is set only then.
- **`sumMagneticMoments`** reads only `generalRho(:,8)`,
  `intgConsts` and `potTypes`, all ready after step 2, and
  writes one line to unit 20 and rewrites unit 13. Nothing
  between steps 10 and 13 reads what it sets. It can be called
  before step 10.
- **The row is written before the decision.**
  `writeIterationRecords` (step 14) must come before
  `decideConvergence` (step 15), because step 15 advances
  `currIteration` and the row carries the number of the
  iteration just done. The verdict of column 14 therefore
  cannot be formed in step 15. It is formed at the end of
  `measureConvergence` and kept in a host variable that steps
  14 and 15 both read.
- **`totalEnergy`** is set by `sumTotalEnergy` (step 8).
- **The limits.** `input.f90` reads `cTest` at lines 457-458
  with `readData`, which reads a label, stops the program if it
  is not the one expected, and then reads the value. `cTest`
  goes to `setPotControlParameters` (`potential.f90` line 347),
  which stores it in `convgTest` (line 387). The same file is
  read in the same way by the serial and the MPI engine
  (`readDataSerial.f90`, `readData.f90`; one interface).
- **Who writes `MAIN_INPUT_DATA`:** `makeinput.py` only (lines
  6017-6021). `imago.py` reads the one entry
  `CONVERGENCE_TEST` by searching for the label
  (`_read_scf_threshold`), so the new labels must not contain
  a line that is only `CONVERGENCE_TEST`; with a suffix they
  would still match its `in` test **if they came first**. They
  come after, and the reader takes the first match. A test
  holds this in place (61.9).
- **Who reads the iteration file:** `imago.py`
  (`_harvest_result`, the last row, by position, with rows of
  differing length allowed for) and nothing else under
  `src/scripts/`.
- **The `TOTAL ENERGY:` line** of the main output is searched
  for by `imago.py` (lines 2761, 2775) and must stay the last
  line of its block. The new lines go *before* the block.
- **`makeinput.py` and an older rc file.** A user's installed
  `makeinputrc.py` will not have the new keys. `makeinput.py`
  already reads newer keys with `rc.get (key, default)` (for
  example `cartesian_code_optc`); the new keys are read so.
- **The header of the iteration file** is written once by
  `imago.F90` (lines 658-661).
- **Inputs of the reference runs** were written by the present
  `makeinput.py` and lack the new entries; an engine of this
  stage will refuse them. 61.11 says how the check deals with
  that.

### 61.3 The Module

```
type convergenceRecord
   potentialChange     ! as stage A.                    Hartree
   energyChange        ! |E - E previous|.              Hartree
   densityChange       ! mesh measure of the valence
                       ! density's change.     electrons/Bohr^3
   siteChargeChange    ! largest |change| of the charge of
                       ! one site of a type.          electrons
   momentChange        ! |change| of the cell's moment.
   typeMomentChange    ! largest |change| of the moment of
                       ! one site of a type.
type convergenceLimits
   potential, energy, density, spin

real, parameter, public :: notMeasured = -1   ! see below

module data, all private:
   largestPotentialChange, largestDensityChange   (running)
   havePrevious            logical, .false. at the start
   previousEnergy, previousCellMoment
   previousRho(:), previousTypeCharges(:), previousTypeMoments(:)
   rhoChange(:)            this iteration's change of the
                           valence coefficients
```

A measure that needs a previous iteration and has none is
`notMeasured`. No real measure can be negative (each is an
absolute value or a root of a sum of squares), so the value
cannot be mistaken for one.

**`startMeasure (valenceRho)`**

```
largestPotentialChange = 0
largestDensityChange   = 0
if (havePrevious)
   allocate rhoChange (size (valenceRho))
   rhoChange = valenceRho - previousRho
else
   allocate previousRho (size (valenceRho))
previousRho = valenceRho
```

`previousRho` is replaced here, once the difference is taken,
so that `finishMeasure` needs no copy of the coefficients.

**`addSiteToMeasure (meshOperator, meshWeights, numMeshPoints,
potChange)`**: the arguments of stage A, unchanged. After the
loop over channels of stage A, and only `if (havePrevious)`:

```
do point = 1, numMeshPoints
   meshChange(point) = sum (meshOperator(:,point) * rhoChange(:))
weightedSquare = sum (meshWeights(:numMeshPoints)
                      * meshChange(:numMeshPoints)**2)
siteChange     = sqrt (weightedSquare / weightSum)
largestDensityChange = max (siteChange, largestDensityChange)
```

The statements of stage A are not touched, so column 4 cannot
change.

**`finishMeasure (totalEnergy, typeCharges, record,
typeMoments, cellMoment)`**: the last two are `optional` and
are present only in a spin-polarized run.

```
record%potentialChange = largestPotentialChange
if (havePrevious)
   record%energyChange     = abs (totalEnergy - previousEnergy)
   record%densityChange    = largestDensityChange
   record%siteChargeChange = maxval (abs (typeCharges
                                          - previousTypeCharges))
   if (present (typeMoments))
      record%momentChange     = abs (cellMoment - previousCellMoment)
      record%typeMomentChange = maxval (abs (typeMoments
                                             - previousTypeMoments))
   release rhoChange
else
   the three (five, with spin) are notMeasured
   allocate previousTypeCharges (and previousTypeMoments)
if (.not. present (typeMoments))
   record%momentChange = 0;  record%typeMomentChange = 0
previousEnergy = totalEnergy;  previousTypeCharges = typeCharges
if present: previousCellMoment, previousTypeMoments likewise
havePrevious = .true.
```

*An amendment to the sketch of DESIGN 35.4,* made there in the
same edit as this section: the cell's moment is handed in, not
formed again from the types' moments and multiplicities (the
host already has it, and a second sum could differ from the
printed one in the last digit); and `startMeasure` takes the
valence coefficients, which ruling 2 made necessary.

**`isConverged (record, limits)`**

```
isConverged = passes (record%potentialChange, limits%potential)
        .and. passes (record%energyChange,    limits%energy)
        .and. passes (record%densityChange,   limits%density)
        .and. passes (record%momentChange,    limits%spin)
        .and. passes (record%typeMomentChange, limits%spin)

passes (measure, limit), private:
   if (limit <= 0)          true     ! reported, not required
   else if (measure < 0)    false    ! not measured
   else                     measure < limit
```

`siteChargeChange` has no limit (ruling 2). With the limits of
energy, density and spin at zero this is stage A's comparison.

**`cleanUpSCFConvergence ()`**: release whatever of
`previousRho`, `previousTypeCharges`, `previousTypeMoments`,
`rhoChange` is allocated; `havePrevious = .false.`.

### 61.4 `potentialUpdate.F90`

1. **Order of the steps** (ruling 8): `call sumMagneticMoments`
   moves from after `writePotentialFile` to directly before
   `call measureConvergence`. The step list at the head of the
   file and the "STEP n" comments are renumbered: 10
   `sumMagneticMoments`, 11 `measureConvergence`, 12
   `mixPotential`, 13 `writePotentialFile`; 14 to 16 as now.
2. **Host declarations.** New: `typeCharges(:)`, allocatable,
   allocated in `fitValenceCharge` beside `typesMagneticMoment`
   and released with it; `iterationConverged`, logical. The
   `use` of `O_Potential` gains the three limits of 61.5.
3. **`measureConvergence`.** Before the loop:

   ```
   do i = 1, numPotTypes
      first = potTypes(i)%cumulAlphaSum + 1
      last  = potTypes(i)%cumulAlphaSum + potTypes(i)%numAlphas
      typeCharges(i) = sum (generalRho(first:last,2)
                            * intgConsts(first:last))
   call startMeasure (generalRho(:,2))
   ```

   The loop is unchanged. After it:

   ```
   if (spin == 2)
      call finishMeasure (totalEnergy, typeCharges, convergence,
            typesMagneticMoment, totalMagneticMoment)
   else
      call finishMeasure (totalEnergy, typeCharges, convergence)
   testableDelta = convergence%potentialChange
   limits%potential = convgTest
   limits%energy    = convgTestEnergy
   limits%density   = convgTestDensity
   limits%spin      = convgTestSpin
   iterationConverged = isConverged (convergence, limits)
   ```

4. **`writeIterationRecords`.** The row keeps its eight fields
   and their format and gains six:

   ```
   (i5,3(1x,f13.8),3(1x,f17.8),1x,i3,5(1x,es13.5),1x,i1)
   ... , convergence%energyChange, convergence%densityChange,
         convergence%siteChargeChange, convergence%momentChange,
         convergence%typeMomentChange, verdict
   ```

   with `verdict` 1 if `iterationConverged`, else 0. Before the
   `KINETIC ENERGY:` line the main output gains, for each
   measure, one line:

   ```
   CONVERGENCE, potential:      1.2345E-04  limit  1.0000E-04  required
   CONVERGENCE, total energy:   3.2100E-06  limit  0.0000E+00  reported
   CONVERGENCE, density (mesh): ...
   CONVERGENCE, site charge:    ...                            reported
   CONVERGENCE, cell moment:    ...          (spin == 2 only)
   CONVERGENCE, type moment:    ...          (spin == 2 only)
   ```

   A measure that is `notMeasured` prints the words "first
   iteration" in place of the number.
5. **`decideConvergence`** tests `iterationConverged`.
6. Head comments of the four routines brought into agreement.

### 61.5 `input.f90` and `potential.f90`

`input.f90`, directly after the read of `CONVERGENCE_TEST`:

```
readData (..., cTestEnergy,  'CONVERGENCE_TEST__ENERGY')
readData (..., cTestDensity, 'CONVERGENCE_TEST__DENSITY')
readData (..., cTestSpin,    'CONVERGENCE_TEST__SPIN')
```

and the three are handed to `setPotControlParameters` after
`cTest`. `potential.f90`: three public module variables
`convgTestEnergy`, `convgTestDensity`, `convgTestSpin` beside
`convgTest`, each with a comment giving its unit and the
meaning of zero; set in `setPotControlParameters`, which then
checks:

```
if any of the four limits < 0:
   stop with 'A convergence limit of imago.dat is negative.'
if all four limits == 0:
   stop with 'Every convergence limit of imago.dat is zero, so
              nothing is required of the SCF cycle. Set at
              least one above zero.'
```

An `imago.dat` written before this change stops at the first
new label with the reader's existing message, which names the
label it wanted and the one it found. The commit says that
older decks need `makeinput` run again (ruling 4).

### 61.6 `imago.F90`

- The header of the iteration file gains the names of the six
  columns: `dE(au)  dRho(mesh)  dCharge(site)  dMoment(cell)
  dMoment(type)  Conv`.
- `cleanUpSCF`: `use O_SCFConvergence, only:
  cleanUpSCFConvergence` and a call after `call
  cleanUpSCFMixing`, with a comment.

### 61.7 `makeinput.py` and `makeinputrc.py`

- `makeinputrc.py`: `converg_energy_main`,
  `converg_density_main`, `converg_spin_main`, each 0.0, with a
  comment saying what the measure is, its unit, and that zero
  means reported and not required.
- `makeinput.py`: the three read with `rc.get (key, 0.0)`;
  options `-convergenergy`, `-convergdensity`, `-convergspin`
  on the pattern of `-converg` (a float, default taken from the
  rc file, the help text stating the default and the unit); the
  three entries written after `CONVERGENCE_TEST`, each number
  written as `repr (float (value))`; three lines in the summary
  file after "Convergence Limit"; the usage text extended.

### 61.8 `imago.py`

In `_harvest_result`, in place of the one comparison:

```
if len (row) >= 14:
   converged = (int (float (row[13])) == 1)   # the engine's verdict
else:
   converged = float (row[3]) < threshold     # a file from before
```

`scf_threshold` is recorded as now (ruling 5; TODO R55). The
comment above gains columns 9 to 14 and says why the engine's
verdict is preferred: with a limit of energy, density or spin
required, column 4 alone does not say whether the run met what
was asked of it.

### 61.9 The Test Program and Its Tests

`scfConvergenceTest` reads blocks; a block is now a *sequence of
iterations* on one set of meshes:

```
vectorLength  numChannels  numSites  numTypes  spinFlag
numIterations
for each site: the mesh, as in stage A
for each iteration:
   potChange, one channel to a line
   the valence coefficients
   totalEnergy
   the type charges
   the type moments and the cell moment     (spinFlag 1 only)
   numLimits, then that many lines of four limits
then a line: 1 to call cleanUpSCFConvergence after the block,
             0 not to
```

and prints, for each iteration, the six numbers of the record
and for each set of limits `T` or `F`.

`test_scf_convergence.py` keeps the ten tests of stage A
(their input adapted to the new form) and adds:

1. First iteration: the five new measures are -1 with spin,
   and energy, density and site charge -1 and the two of spin 0
   without.
2. Energy change over four iterations against `numpy`,
   including a rise and a fall (the absolute value).
3. Density on the mesh against the formula in `numpy`; with
   several sites, the largest.
4. A change of the coefficients that leaves every site's total
   charge the same gives a site-charge change of zero and a
   mesh density change above zero: the blind spot of DESIGN
   35.2, shown.
5. Site-charge change and the two moment changes against
   `numpy`; the largest over types wherever it stands.
6. `isConverged`: every limit zero but one, for each of the
   four in turn, passes exactly when that measure is below its
   limit; a zero limit never blocks; every positive limit must
   be met together; a measure of -1 fails a positive limit;
   equality does not pass; the spin limit holds both spin
   numbers; the site-charge change blocks nothing.
7. With limits (L, 0, 0, 0) the verdicts equal stage A's
   comparison over a sequence.
8. After clean-up the next block starts as a first iteration;
   without it, it does not (the control).
9. A second sequence with a different vector length after
   clean-up runs (the arrays are sized afresh).

Spoiled copies, each to be caught: `abs` left out of the energy
change; `previousRho` not replaced; the density loop given
`potChange`; the weights left out of the density; `maxval`
made the last type; the spin limit applied to one number only;
a zero limit treated as required; -1 allowed to pass; clean-up
doing nothing; `previousEnergy` not replaced.

`test_imago_api.py`: a row of fourteen fields takes the label
from column 14 both ways (1 with column 4 above the limit; 0
with column 4 below it); a row of eight is judged as now; a
file with the three new entries after `CONVERGENCE_TEST` still
yields the potential's limit from `_read_scf_threshold`.
`makeinput` tests, in a new `test_makeinput_convergence.py`
beside the seven files of that family: the three entries are
written, in order, with defaults 0.0; each option sets its
entry; an rc file without the keys works.

### 61.10 What Must Not Happen

- No statement of stage A's potential measure is altered.
- The module still uses `O_Kinds` only.
- `imago.py` gains no knowledge of the limits.
- The `TOTAL ENERGY:` line stays the last of its block.
- No limit is given a default other than zero: with defaults a
  run must stop where it stops today.

### 61.11 Order of Work

Under `jobs/claude/makescfpot_step4b/`. Builds are incremental
in `jobs/claude/makescfpot_step3/cmake_build` and
`cmake_build_mpi`, one after the other, **with `FC` exported
to the compiler of the tree being built** and the first line
of the log checked (DESIGN 35.9 item 6). The baseline is the
stage A engine in `jobs/claude/makescfpot_step4/bin` and
`bin_mpi`. The reference set is 23 runs: nickel oxide is not
run (TODO R56).

1. The module and the test program; the tests of 61.9; the
   spoiled copies.
2. `input.f90`, `potential.f90`, `potentialUpdate.F90`,
   `imago.F90`; the two builds; warnings naming the files.
3. `makeinput.py`, `makeinputrc.py`, `imago.py` and their
   tests.
4. The 23 reference runs with default limits. Their inputs are
   copied as before and the three entries, each 0.0, are
   inserted after `CONVERGENCE_TEST` in the copy by a small
   script kept in the work directory (the same text
   `makeinput.py` writes; one run is also made from a deck
   written by the new `makeinput.py` and compared with it).
   Required: the energy and potential files byte-identical;
   the first eight columns of every row of the iteration file
   identical; column 14 is 1 in exactly the rows where column 4
   is below the limit; the `TOTAL ENERGY:` lines unchanged.
5. Three runs with one added limit each in force, the limit
   chosen from the columns of the default run so that it is met
   some iterations after the potential's: energy (silicon,
   run 01), density (KNbO3, run 07), spin (iron, run 13, which
   converges). Required: the cycle goes on past the iteration
   where it stopped before, stops at the first row where every
   required measure is below its limit, and `imago.py` reports
   the run converged. One run with every limit zero, and one
   with a negative limit, each stopping with its message.
6. An `imago.dat` without the new entries: the engine stops and
   names the label.
7. The suite; the stage time, KNbO3, five alternating runs.
8. Results into DESIGN 35.9; ARCHITECTURE 19.6; TODO R43.
9. Installing waits for the programmer's word, and the engine
   and scripts must be installed together: a new engine refuses
   decks from the old `makeinput.py`.
