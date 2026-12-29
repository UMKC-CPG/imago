## 63. Dividing `makeSCFPot`, Step 6: the Steps Leave for Their
## Modules (DESIGN 37; ARCHITECTURE 19.4, 19.6, 19.12; R43)

*Written 2026-12-26 on the programmer's rulings of that day
(DESIGN 37.10). Nothing here is coded, and no file under `src/`
is edited until he says so. The step moves twelve of the sixteen
steps of `makeSCFPot` into six modules. It changes no arithmetic
and nothing a run writes.*

"Line n" means a line of `src/imago/potentialUpdate.F90` at
commit `f3b82b8`. "Host" means `makeSCFPot`.

### 63.1 Rules That Hold for Every Sub-step

**Moving a routine.** The body of a routine is carried to its new
file statement for statement, with its comments. Three things
change and nothing else:

1. It gets an argument list, and a `use` list of its own (63.3
   to 63.8 give both for each routine).
2. Variables of the host that only this routine uses become its
   own local variables, under the same names and with the
   comments their declarations carry in the host.
3. A host variable that has become a member of a type (63.2) is
   written as the member.

**The head comment** of each routine keeps its text and its
`!! Reads:` and `!! Sets:` lists. The lists are brought into
agreement with the arguments, and a line is added for each
quantity taken from another module that the routine changes.

**The `use` list** of a moved routine names, with `only:`, every
name it takes from another module. The host's `use` list loses
each name that no remaining step of the host needs.

**Arguments of the types of `O_SCFData`** are `intent(inout)`
where the routine sets or allocates any member and `intent(in)`
where it only reads. Never `intent(out)`: that would release
every allocatable member on entry (DESIGN 37.4). The head comment
of `O_SCFData` gains a paragraph saying so.

**The module** that receives a routine has a head comment that
says, for a student, what part of the cycle it holds, the physics
in a paragraph, and where its routines are called from. It has
`implicit none`, is `public` for its routines, and holds no data
of its own unless this section says so.

**The rule for editing a step** (declare nothing but loop
indices, line 86 on) applies to the routines that remain inside
the host and to the two helpers inside `makeExchCorrPot`. The
host's head comment is reworded to say which steps are internal
and which are in modules, and where to find each.

**Build lists.** Each new file is added to
`src/imago/complex/CMakeLists.txt` and
`src/imago/real/CMakeLists.txt` on the line of
`../scfData.F90`, before `../potentialUpdate.F90`.

### 63.2 Sub-step 6a, First Part: Two Types Join `O_SCFData`

```
type scfEnergies
   real(double) :: kinetic, massVelocity, exchCorr, elecStat
   real(double) :: darwin, darwinNuclear, darwinCore
   real(double) :: darwinValence, darwinExchCorr
   real(double) :: total
end type

type scfDarwinPot
   real(double), allocatable :: nuclear(:)
   real(double), allocatable :: core(:)
   real(double), allocatable :: valence(:)
   real(double), allocatable :: exchCorr(:,:)
   real(double), allocatable :: total(:,:)
   real(double), allocatable :: projectionMismatch(:,:)
end type
```

The comments of the host's declarations (lines 262 to 310, and
those of the energies) move to the module with the members.

The host gets `type (scfEnergies) :: energies` and
`type (scfDarwinPot) :: darwin`, and these of its variables are
replaced everywhere, as the columns were in step 5:

```
kineticEnergy       energies%kinetic
massVelEnergy       energies%massVelocity
exchCorrEnergy      energies%exchCorr
elecStatEnergy      energies%elecStat
darwinEnergy        energies%darwin
darwinNucEnergy     energies%darwinNuclear
darwinCoreEnergy    energies%darwinCore
darwinValeEnergy    energies%darwinValence
darwinExchEnergy    energies%darwinExchCorr
totalEnergy         energies%total   (inside the steps)

darwinNucPot        darwin%nuclear
darwinCorePot       darwin%core
darwinValePot       darwin%valence
darwinExchPot       darwin%exchCorr
darwinPot           darwin%total
projectionMismatch  darwin%projectionMismatch
```

`totalEnergy` remains the argument of `makeSCFPot`. The host
sets it from `energies%total` in one statement directly after
the call of `sumTotalEnergy`, and `measureConvergence` goes on
reading `totalEnergy`.

Not replaced, because one step alone uses them: the per-spin
arrays (`totalEnergySpin` and the four like it),
`elecStatEnergyDiff`, `exchCorrEnergyDiff`, `darwinExchUp`,
`darwinExchDown`, `darwinEnergySpin`.

This part is built and run on the reference set by itself before
any routine moves.

### 63.3 Sub-step 6a, Second Part: `O_SCFRecords`

New file `src/imago/scfRecords.F90`.

```
subroutine writePotentialFile (charges)
   charges   scfCharges, in    (total, valence, spinDifference)
   use O_Potential:  spin, potCoeffs, potAlphas, numPlusUJAtoms,
                     plusUJAtomID, plusUJ
   use O_PotTypes:   numPotTypes, potTypes
   use O_KPoints:    numKPoints
   locals: potTermCount; loop indices i, j, k

subroutine writeIterationRecords (energies, darwin, electronDiff,
      cellMoment, convergence, limits, iterationConverged)
   energies            scfEnergies, in
   darwin              scfDarwinPot, in  (projectionMismatch,
                                          read only when rel == 1)
   electronDiff        real, in
   cellMoment          real, in   (the host's totalMagneticMoment)
   convergence         convergenceRecord, in
   limits              convergenceLimits, in
   iterationConverged  logical, in
   use O_Potential:     currIteration, rel, spin
   use O_PotTypes:      numPotTypes
   use O_Populate:      occupiedEnergy, bandGap, gapKindCode
   use O_Verboseness:   isVerbose, VERB_DETAIL
   use O_SCFConvergence: convergenceRecord, convergenceLimits,
                         notMeasured
   locals: verdictCode, shownMoment; loop indices

subroutine writeMeasureLine (measureName, measure, limit, hasLimit)
   private to the module; arguments as now (line 2921)
```

One operand changes its name and not its value: where
`writeIterationRecords` reads the host's `testableDelta` it
reads `convergence%potentialChange`, which is what
`measureConvergence` copied `testableDelta` from. `testableDelta`
then has no reader and is removed from the host with the
statement that sets it.

In the host the two calls become

```
call writePotentialFile (charges)
call writeIterationRecords (energies, darwin, electronDiff,
      totalMagneticMoment, convergence, limits,
      iterationConverged)
```

### 63.4 Sub-step 6b: `O_SCFEnergy`

New file `src/imago/scfEnergy.F90`.

```
subroutine sumElecStatEnergy (charges, elecStat, energies)
   charges    scfCharges, in      (total, valence,
                                   residualByTerm, nuclear)
   elecStat   scfElecStatPot, in  (the six pieces)
   energies   scfEnergies, inout  (sets elecStat)
   use O_ValeCharge: nucPotTrace
   locals: elecStatEnergyDiff

subroutine sumTotalEnergy (charges, exchCorr, darwin, energies)
   charges    scfCharges, in      (total, core, spinDifference)
   exchCorr   scfExchCorrPot, in  (energyTotal, energyCore)
   darwin     scfDarwinPot, in    (the four parts; rel == 1)
   energies   scfEnergies, inout  (reads elecStat; sets the rest)
   use O_Potential:      potDim, rel, spin
   use O_ElectroStatics: potAlphaOverlap
   use O_ValeCharge:     potRho, kineticEnergyTrace,
                         massVelocityTrace
   locals: the five per-spin arrays, exchCorrEnergyDiff,
           darwinExchUp, darwinExchDown, valeRhoSpin; index i
```

**Allocation moves** (DESIGN 37.6):

- `valeRhoSpin` becomes a local of `sumTotalEnergy`, allocated
  where it is first used (line 2244, inside the test of
  `rel == 1` and of spin) and released after its last use. Its
  allocation leaves `makeExchCorrPot` (line 1381) and its
  release leaves `formOutputPot` (line 2398).
- The release of `exchCorrRho`, `exchCorrRhoCore`,
  `exchCorrRhoSpin` and `exchCorrOverlap` leaves
  `sumTotalEnergy` and goes to the end of `makeExchCorrPot`,
  after the solve. The comment that explains them goes too and
  is reworded: they are released by the step that used them.

The stop on a positive total energy stays in `sumTotalEnergy`.

In the host:

```
call sumElecStatEnergy (charges, elecStat, energies)
...
call sumTotalEnergy (charges, exchCorr, darwin, energies)
totalEnergy = energies%total
```

### 63.5 Sub-step 6c: `O_SCFDarwinPot`

New file `src/imago/scfDarwinPot.F90`.

```
subroutine makeDarwinPot (charges, elecStat, exchCorr, darwin)
   charges    scfCharges, in      (valence, core)
   elecStat   scfElecStatPot, in  (the two fitted members; trace
                                   output only)
   exchCorr   scfExchCorrPot, in  (potential)
   darwin     scfDarwinPot, inout (allocates and sets all six)
   use O_Potential:   rel, spin, potDim, potAlphas, currIteration
   use O_PotTypes:    numPotTypes, potTypes
   use O_Darwin:      darwinNuclearPart, darwinCoulombPart,
                      darwinExchCorrPart, evaluateGaussianSum
   use O_Verboseness: isVerbose, VERB_TRACE
   locals: firstTerm, lastTerm, numTypeTerms, radiusIndex,
           traceValues, traceRadii (parameter), largestMismatch,
           mismatchType, mismatchSpin, info; indices i, j
```

**Allocation move.** The allocation of the six members and
their setting to zero (lines 1375 to 1389, less `valeRhoSpin`)
leave `makeExchCorrPot` and open `makeDarwinPot`, inside its
test of `rel == 1`.

Releases do not move: `formOutputPot` (host) is the last reader
of the five potentials and releases them; `releaseUpdateArrays`
releases `projectionMismatch` after the records have printed it.

The head comment of the module says how it stands to `O_Darwin`:
that module holds the mathematics of each part and can be tested
by itself; this one applies it to every potential type of the
calculation.

### 63.6 Sub-step 6d: `O_SCFElecStatPot`

New file `src/imago/scfElecStatPot.F90`.

```
subroutine makeElecStatPot (charges, elecStat)
   charges    scfCharges, in       (valence, core, neutral,
                                    residualByTerm, residualByType)
   elecStat   scfElecStatPot, inout (allocates and sets the six
                                    pieces)
   use O_Potential:       potDim
   use O_PotTypes:        numPotTypes
   use O_ElectroStatics:  nonLocalNeutQPot, localNeutQPot,
                          nonLocalResidualQ
   use O_SCFElecStatHDF5: nonLocalNeutQPot_did, localNeutQPot_did,
                          localNucQPot_did, nonLocalNucQPot_did,
                          nonLocalResidualQ_did, pot, potPot,
                          potTypesPot
   use HDF5
   locals: hdferr; index i

subroutine fitElecStatPot (elecStat)
   elecStat   scfElecStatPot, inout (reads and releases the six;
                                    allocates and sets the two
                                    fitted members)
   use O_Potential:      potDim
   use O_ElectroStatics: potAlphaOverlap
   use O_LAPACKDPOSVX
   locals: fitWork, tempOverlap, info; index i
```

The three operator matrices that `makeElecStatPot` allocates,
reads, uses and releases one after another are module data of
`O_ElectroStatics`, as now; the order of those allocations and
releases is not touched (ARCHITECTURE 19.8, memory).

**Allocation move.** `tempOverlap` in `fitElecStatPot` is its
own local matrix, allocated before the copy of the overlap (line
1257) and released with `fitWork`. The host's `tempOverlap`
remains for `fitValenceCharge` until 6e.

`use HDF5` is written as the host writes it (line 95), in every
moved routine that reads or writes a dataset: `makeElecStatPot`,
`fitValenceCharge`, `makeExchCorrPot`.

### 63.7 Sub-step 6e: `O_SCFChargeFit`

New file `src/imago/scfChargeFit.F90`.

```
subroutine fitValenceCharge (charges, electronDiff)
   charges       scfCharges, inout (allocates every member; sets
                                    total, valence, core,
                                    spinDifference)
   electronDiff  real, out
   use O_Input:           numElectrons
   use O_AtomicSites:     coreDim
   use O_Potential:       spin, potDim, intgConsts,
                          spinSplitFactor, potAlphas, potCoeffs,
                          currIteration
   use O_PotTypes:        numPotTypes, potTypes
   use O_ElectroStatics:  potAlphaOverlap   (allocated and read
                                             here; released by
                                             the host)
   use O_ValeCharge:      potRho, chargeDensityTrace
   use O_SCFElecStatHDF5: potAlphaOverlap_did,
                          coreChargeDensity_did, pot, potPot
   use O_SCFPotRhoHDF5:   potCoeffs_did, totalRhoCoeffs_did,
                          valeRhoCoeffs_did,
                          spinDiffRhoCoeffs_did, alphas_did, terms
   use O_LAPACKDPOSVX
   locals: fitWork, tempOverlap, unconstrainedValence,
           correctionVector, unconstrainedSpinDiff, fittedCharge,
           fittedSpinDiffCharge, spinDiffDifference, hdferr,
           info; indices i, j

subroutine divideCharge (charges)
   charges   scfCharges, inout (reads total; sets neutral,
                                residualByTerm, residualByType,
                                nuclear)
   use O_Potential: intgConsts
   use O_PotTypes:  numPotTypes, potTypes
   locals: currentNumAlphas, currentNucCharge,
           currentCumulAlphaSum, potTypeInitIndex,
           potTypeFinIndex, sumIntegratedCharge; index i

subroutine sumMagneticMoments (charges, typeMoments, cellMoment)
   charges      scfCharges, in  (spinDifference)
   typeMoments  real (numPotTypes), inout
   cellMoment   real, inout
   use O_Potential:   spin, intgConsts
   use O_PotTypes:    numPotTypes, potTypes
   use O_AtomicTypes: atomTypes
   locals: currentNumAlphas, currentCumulAlphaSum,
           potTypeInitIndex, potTypeFinIndex; index i
```

`typeMoments` and `cellMoment` are `inout` and not `out`
because the routine does nothing when `spin` is 1 and must then
leave them as they are.

**Allocation moves.**

- `tempOverlap` becomes a local of `fitValenceCharge`, released
  with `fitWork`. The host's declaration, and its release in
  `releaseUpdateArrays` (line 3035), go.
- `typesMagneticMoment` and `typeCharges` are allocated by the
  host: two statements at the head of its list of calls, with a
  comment that these are the two short lists the host itself
  owns. Their allocation leaves `fitValenceCharge` (lines 485,
  488). `releaseUpdateArrays` releases them as now.

In the host:

```
call fitValenceCharge (charges, electronDiff)
call divideCharge (charges)
...
call sumMagneticMoments (charges, typesMagneticMoment,
      totalMagneticMoment)
```

### 63.8 Sub-step 6f: `O_SCFExchCorrPot`

New file `src/imago/scfExchCorrPot.F90`.

*Amended by PSEUDOCODE 64.3 (2026-12-27, coded that day): of the
functionals listed below as moved into this file, `vonBarthHedin`,
`oldEXCORR`, `g1` and `g2` are deleted from it; `pbe96` and `GCOR2`
remain.*

*Amended by PSEUDOCODE 65.4 (2026-12-27, coded 2026-12-28): `pbe96`
and `GCOR2` are deleted too, `formMeshDensities` forms the
derivatives of the density differently, and the density arrays
have four rows where they had ten.*

```
subroutine makeExchCorrPot (charges, exchCorr)
   charges    scfCharges, in       (total, core, spinDifference)
   exchCorr   scfExchCorrPot, inout (allocates and sets all three)
   use O_Constants:           smallThresh
   use O_Potential:           rel, spin, potDim, xcCode, GGA
   use O_PotSites:            numPotSites, potSites
   use O_PotTypes:            numPotTypes, potTypes
   use O_ExchangeCorrelation: maxNumRayPoints, radialWeight,
                              exchRhoOp, exchCorrOverlap,
                              numRayPoints
   use O_SCFExchCorrHDF5:     numPoints_did, radialWeight_did,
                              exchRhoOp_did, exchCorrOverlap_did,
                              numPoints, points, potPoints
   use O_SCFElecStatHDF5:     potPot
   use O_XCFunctionals:       ceperleyAlder, wigner,
                              hedinLundqvist
   use O_LAPACKDPOSVX
   locals (shared with its two internal routines):
      exchCorrIntegrals, exchCorrRho, exchCorrRhoCore,
      exchCorrRhoSpin, fitWork, currentExchCorrPot, unusedPotUp,
      unusedPotDown, numOpValues, currentType, hdferr, info,
      coreSum, totalSum, spinDiffSum, and the eighteen
      derivatives SX to SZS; index i
contains
   subroutine formMeshDensities          (as now; index j)
   subroutine evaluateFunctionalOnMesh   (as now; index j)
end subroutine

subroutine vonBarthHedin, oldEXCORR, pbe96, GCOR2
function g1, g2   (called by oldEXCORR)
   moved as they stand, with their comments (lines 3044 to 3702)
```

`rel` and `numPotTypes` are named above only if a statement
still uses them once the Darwin allocation has left (6c); the
`use` list is cut to what the moved text names.

What `makeExchCorrPot` leaves behind in `O_ExchangeCorrelation`
for a later step is said in its head comment: `radialWeight` and
`exchRhoOp` stay allocated, because the host's
`measureConvergence` reads every site's mesh again and releases
them.

A comment at the head of the four functional routines says that
their home is `O_XCFunctionals` (ARCHITECTURE 18; R38), that
they are here because the routine that calls them is, and that
they were moved without change.

After this sub-step `O_PotentialUpdate` holds `makeSCFPot` and
no other routine. The note that follows `end subroutine
makeSCFPot` on where the mixing is found (lines 3044 to 3047)
stays, and gains a line for each of the six modules.

### 63.9 The Host When All Six Are Done

Variables: `charges`, `elecStat`, `exchCorr`, `energies`,
`darwin`, `electronDiff`, `typesMagneticMoment`,
`totalMagneticMoment`, `typeCharges`, `convergence`, `limits`,
`iterationConverged`, `usedPot`, `outputPot`, `potChange`, and
the work variables of `measureConvergence` (`hdferr`,
`currentType`, `potTypeInitIndex`, `potTypeFinIndex`).

Internal routines: `formOutputPot`, `measureConvergence`,
`decideConvergence`, `releaseUpdateArrays`.

The head comment of the file (lines 30 to 91) is rewritten for
this shape: the list of sixteen steps stays, each with the
module it is found in; the paragraph on host association now
speaks of the four internal steps; the rule for editing a step
stays for those four.

### 63.10 Seam Inventory

DESIGN 37.7 holds it by quantity. By boundary, what this section
adds:

- *Module data changed by a moved routine:* `potAlphaOverlap`
  (`O_ElectroStatics`) by `fitValenceCharge`; the three operator
  matrices of `O_ElectroStatics` by `makeElecStatPot`;
  `radialWeight`, `exchRhoOp`, `exchCorrOverlap`,
  `maxNumRayPoints`, `numRayPoints` (`O_ExchangeCorrelation`) by
  `makeExchCorrPot`. No other.
- *Module data only read:* everything else in the `use` lists
  above.
- *Files written:* unit 20 by `fitValenceCharge`,
  `sumElecStatEnergy`, `fitElecStatPot`, `makeExchCorrPot`,
  `makeDarwinPot`, `sumTotalEnergy`, `sumMagneticMoments`, the
  records; unit 13 by `sumMagneticMoments`; units 7, 8, 14 by
  the records; the SCF HDF5 file by `fitValenceCharge`. Units
  are open before `makeSCFPot` is called (not changed here).
- *Order of compilation:* `scfData.F90`; the six; then
  `potentialUpdate.F90`. `scfRecords.F90` needs
  `scfConvergence.F90` before it, which the lists already give.

### 63.11 Checks

In `jobs/claude/makescfpot_step6/`, with builds in the trees of
step 3 and the engine of `jobs/claude/makescfpot_step5` as the
baseline. After each of 6a (both parts), 6b, 6c, 6d, 6e, 6f:

1. Build, serial and MPI, `FC` set to each tree's compiler. No
   new warning names a file of this step. An unused variable
   left in the host after a routine has gone is a warning to be
   removed, not kept.
2. The 23 reference runs: `gs_iter-fb.dat`, `gs_enrg-fb.dat`,
   `gs_scfV-fb.dat` byte-identical to the baseline's; and
   `gs_scf-fb.out` identical once the lines that differ between
   any two runs are set aside: the `Date is:` lines, the
   `VALEDENSITY SPLIT` and `Secular k-point deal:` lines, each
   `Stage timing:` block, and the table of times that closes
   the file. (The filter is `steady.awk` of the work directory;
   it leaves no line different between the 23 runs of step 5b
   and those of step 5c, which are known to agree.)
3. `h5diff` of the SCF HDF5 file for KNbO3 and for iron with
   spin.

After 6f: the suite; the stage time on KNbO3, five alternating
runs; every line within 80 characters; and spoiled copies, each
run on silicon and on iron, each of which must change a file or
stop the run:

- `energies%elecStat` not set by `sumElecStatEnergy`;
- `totalEnergy` not copied from `energies%total` in the host;
- the allocation of the Darwin members left out of
  `makeDarwinPot` (shows in the relativistic iron run);
- the six electrostatic pieces released before the fit and not
  after it;
- `cellMoment` not handed back by `sumMagneticMoments`.

No routine takes two arguments of one type, so two arguments
exchanged is a mistake the compiler refuses, and no spoiling is
made of it.

### 63.12 What Must Not Happen

- No statement's arithmetic is regrouped or reordered.
- No output statement, format or message changes.
- No routine is renamed. No step changes its place in the list.
- The four functional routines are not edited.
- Nothing is repaired in the +U or gradient branches.
- No comment is dropped. One made untrue by the move is reworded
  to say what is now true, in the present tense.
- `measureConvergence` is not divided further.

### 63.13 Order of Work

1. 6a first part: the two types; the host's scalars and arrays
   become members. Build; the 23 runs. Commit on the
   programmer's word.
2. 6a second part: `scfRecords.F90`. Checks. Commit on his word.
3. 6b, 6c, 6d, 6e, 6f in turn, each with its checks and its
   commit on his word.
4. After 6f: the closing checks; results into DESIGN 37 (a
   results subsection), ARCHITECTURE 19.6 step 6, TODO R43.
   Commit on his word.

Between 6b and 6c, as a commit of its own: 63.14.

### 63.14 The Energies of Each Spin Direction Are Printed
### (DESIGN 37.11)

*Added 2026-12-26 on the programmer's ruling of that day. The
one part of this section that changes what a run writes.*

**`O_SCFData`.** `scfEnergies` gains five members, each
`real(double), dimension(2)`, place 1 spin up and place 2 spin
down: `kineticSpin`, `massVelocitySpin`, `darwinSpin`,
`exchCorrSpin`, `sumSpin`. The head comment says what each is,
which of them add up to the energy of the cell and which do not
(DESIGN 37.11), and that they are set only when `spin == 2`.

**`sumTotalEnergy`.** Its five local arrays go; each statement
that set one sets the member instead, with no other change:

```
kineticEnergySpin   energies%kineticSpin
massVelEnergySpin   energies%massVelocitySpin
darwinEnergySpin    energies%darwinSpin
exchCorrEnergySpin  energies%exchCorrSpin
totalEnergySpin     energies%sumSpin
```

**`writeIterationRecords`.** Directly before the statement that
writes the `KINETIC ENERGY` line:

```
if spin == 2:
   write (20) ' Energies of each spin direction (up, down). A part'
   write (20) ' that does not depend on the spin is counted in full'
   write (20) ' in both, so the Darwin lines and the sums do not add'
   write (20) ' up to the energy of the cell.'
   write (20) 'Kinetic, by spin:        ', energies%kineticSpin
   if rel == 1:
      write (20) 'Mass velocity, by spin:  ', massVelocitySpin
      write (20) 'Darwin, by spin:         ', darwinSpin
   write (20) 'Exch-corr, by spin:      ', exchCorrSpin
   write (20) 'Sum, by spin:            ', sumSpin
```

Each line of numbers with one format: a blank, a label of 25
characters, two numbers `f20.8` each after a blank. No label
contains the words "total energy" in any case of letters.

**Seam.** The members are set by `sumTotalEnergy` (step 8) and
read by `writeIterationRecords` (step 14), both through the
argument `energies` that each already has. No call changes.

**Checks.** Builds as in 63.11. The 23 runs against the baseline
of step 5: the three data files byte-identical; the main output
identical after the filter of 63.11 for runs without spin, and
for runs with spin once the lines added here are also set aside
(the four lines of explanation and the lines whose label ends
in `by spin:`). In one run with spin: the two kinetic numbers
add up to the `KINETIC ENERGY` of the same iteration to the
printed figures. From this commit on, the baseline for the main
output of the runs with spin is the set of runs made here.
