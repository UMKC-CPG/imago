## 62. Dividing `makeSCFPot`, Step 5: Named Arrays for the
## Numbered Columns (DESIGN 36; ARCHITECTURE 19.4, 19.6; R43)

*Written 2026-12-26 on the programmer's rulings of that day
(DESIGN 36.9). Coded and checked the same day; the results are
in DESIGN 36.10. The step gives a name to every
column of `generalRho`, `elecStatPot` and `exchCorrPot`. It
changes no arithmetic and nothing a run writes.*

"Line n" means a line of `src/imago/potentialUpdate.F90` at
commit `2a4e947`. "Host" means `makeSCFPot`; its steps are
internal routines that share its variables.

### 62.1 Files

- **New:** `src/imago/scfData.F90`, module `O_SCFData`. Uses
  `O_Kinds` only. Holds the three types and nothing else: no
  routine, no data.
- **Edited:** `src/imago/potentialUpdate.F90`;
  `src/imago/complex/CMakeLists.txt` and
  `src/imago/real/CMakeLists.txt` (the new file goes on the
  line before `../potentialUpdate.F90`);
  `src/imago/scfMixing.F90`, in comment text that is not
  compiled (lines 1207, 1228 name `elecStatPot(:,1) +
  elecStatPot(:,2)`: the note beside them is brought into
  agreement, the inactive statements themselves are left as
  they are, DESIGN 33).
- **Not edited:** every other file. No test program is added:
  the module has no routine to test, and the check of this step
  is the reference runs.

### 62.2 The Module

```
module O_SCFData
   use O_Kinds
   implicit none
   public

   type scfCharges
      real(double), allocatable :: total(:)
      real(double), allocatable :: valence(:)
      real(double), allocatable :: core(:)
      real(double), allocatable :: neutral(:)
      real(double), allocatable :: residualByTerm(:)
      real(double), allocatable :: residualByType(:)
      real(double), allocatable :: nuclear(:)
      real(double), allocatable :: spinDifference(:)
   end type

   type scfElecStatPot
      real(double), allocatable :: neutralOtherSites(:)
      real(double), allocatable :: valenceSameSite(:)
      real(double), allocatable :: coreSameSite(:)
      real(double), allocatable :: nucleiOtherSites(:)
      real(double), allocatable :: nucleusSameSite(:)
      real(double), allocatable :: residual(:)
      real(double), allocatable :: fittedRealSpace(:)
      real(double), allocatable :: fittedResidual(:)
   end type

   type scfExchCorrPot
      real(double), allocatable :: potential(:,:)
      real(double), allocatable :: energyTotal(:)
      real(double), allocatable :: energyCore(:)
   end type
end module
```

The head comment of the module is where a student learns what
each member is. It says, for each: what the quantity is
physically, its length, where in a type's terms a value sits
when only one term holds it (the residual in the first, the
nucleus in the last), and which step of `makeSCFPot` sets it.
The text of the legends at lines 639-646, 755-760, 800-805 and
1181-1188 moves there; nothing in them is dropped. The comment
also says that the members are allocatable arrays inside a
type, a feature of Fortran 2003, and why (a member that has not
been allocated cannot be read by mistake).

### 62.3 The Legend: Old Column to New Member

This table is the specification. Every use of an old name in
compiled text becomes the member in the right-hand column,
except at the places 62.4 to 62.6 write out.

```
generalRho(:,1)      charges%total
generalRho(:,2)      charges%valence
generalRho(:,3)      charges%core
generalRho(:,4)      charges%neutral
generalRho(:,5)      charges%residualByTerm
generalRho(:,6)      charges%residualByType   (numPotTypes long)
generalRho(:,7)      charges%nuclear
generalRho(:,8)      charges%spinDifference   (spin == 2 only)

elecStatPot(:,1)     elecStat%neutralOtherSites   up to line 1131
elecStatPot(:,2)     elecStat%valenceSameSite     up to line 1131
elecStatPot(:,3)     elecStat%coreSameSite
elecStatPot(:,4)     elecStat%nucleiOtherSites
elecStatPot(:,5)     elecStat%nucleusSameSite
elecStatPot(:,6)     elecStat%residual
elecStatPot(:,1)     elecStat%fittedRealSpace     after line 1143
elecStatPot(:,2)     elecStat%fittedResidual      after line 1143

exchCorrPot(:,s), s = 1..spin    exchCorr%potential(:,s)
exchCorrPot(:,1+spin)            exchCorr%energyTotal
exchCorrPot(:,2+spin)            exchCorr%energyCore
```

In `evaluateFunctionalOnMesh`, and nowhere else, the same three
rows of the last block read `exchCorrIntegrals%` in place of
`exchCorr%` (62.6).

A section keeps its bounds: `generalRho(first:last,2)` becomes
`charges%valence(first:last)`, `generalRho(:potDim,1)` becomes
`charges%total(:potDim)`, `generalRho(i,3)` becomes
`charges%core(i)`.

Comments are brought along with the statements: a comment that
says "generalRho(:,4)" says "the neutral charge
(`charges%neutral`)" afterwards. The `!! Reads:` and `!! Sets:`
lists at the head of each step name members. No comment is
removed.

### 62.4 Sub-step 5a: the Charges

**Host declarations.** `generalRho` (line 220) goes;
`type (scfCharges) :: charges` comes. `use O_SCFData` joins
the host's `use` statements.

**`fitValenceCharge`.** Three work arrays and one work matrix
are added. They are declared in the host, because the rule of
step 1 (DESIGN 32; the head comment of `makeSCFPot`) is that a
step declares nothing but its loop indices. They are allocated
at the start of this routine and released before it returns.
`fitWork` is one host variable that the three fitting steps
each allocate at their own size and release (62.5, 62.6):

```
fitWork (potDim, spin+1)         the solver's right-hand sides
                                 and, on return, its solutions
unconstrainedValence (potDim)    fit of the valence density
correctionVector (potDim)        fit of the integrals of the
                                 Gaussians
unconstrainedSpinDiff (potDim)   fit of the spin difference
                                 (allocated when spin == 2)
```

Allocation (line 417) becomes: allocate `charges%total`,
`valence`, `core`, `neutral`, `residualByTerm`, `nuclear` at
`potDim`; `charges%residualByType` at `numPotTypes`;
`charges%spinDifference` at `potDim` when `spin == 2`. All in
this routine, where the one array is allocated today, so that
`divideCharge` allocates nothing.

The statements, old then new:

```
lines 426-430
   old  generalRho(:,1) = potRho(:,1)
        generalRho(:,2) = intgConsts(:)
        if spin == 2:  generalRho(:,3) = potRho(:,2)
   new  fitWork(:,1) = potRho(:,1)
        fitWork(:,2) = intgConsts(:)
        if spin == 2:  fitWork(:,3) = potRho(:,2)

line 459
   old  solveDPOSVX (potDim, spin+1, tempOverlap, potDim,
                     generalRho(:,:spin+1), info)
   new  solveDPOSVX (potDim, spin+1, tempOverlap, potDim,
                     fitWork(:,:spin+1), info)
        then, after the test of info:
        unconstrainedValence(:) = fitWork(:,1)
        correctionVector(:)     = fitWork(:,2)
        if spin == 2:  unconstrainedSpinDiff(:) = fitWork(:,3)

lines 471-472
   old  fittedSpinDiffCharge =
           dot_product (intgConsts, generalRho(:,3))
   new  ... dot_product (intgConsts, unconstrainedSpinDiff)

line 481
   old  generalRho(:,8) = generalRho(:,3)
   new  charges%spinDifference = unconstrainedSpinDiff

lines 485-486
   old  generalRho(:,8) = generalRho(:,8) + generalRho(:,2) *
           spinDiffDifference / sum (intgConsts*generalRho(:,2))
   new  charges%spinDifference = charges%spinDifference
           + correctionVector *
           spinDiffDifference / sum (intgConsts*correctionVector)

line 495
   old  dot_product (intgConsts, generalRho(:,8))
   new  dot_product (intgConsts, charges%spinDifference)

line 499
   old  fittedCharge = dot_product (intgConsts, generalRho(:,1))
   new  ... dot_product (intgConsts, unconstrainedValence)

lines 520-521
   old  generalRho(:,2) = generalRho(:,1) + generalRho(:,2) *
           electronDiff / sum (intgConsts*generalRho(:,2))
   new  charges%valence = unconstrainedValence
           + correctionVector *
           electronDiff / sum (intgConsts*correctionVector)

line 527
   old  dot_product (intgConsts, generalRho(:,2))
   new  dot_product (intgConsts, charges%valence)

line 539
   old  generalRho(j,8) = generalRho(j,2) * spinSplitFactor(j)
   new  charges%spinDifference(j) =
           charges%valence(j) * spinSplitFactor(j)

lines 544-550 (the core charge, read or set to zero)
   generalRho(:,3)  ->  charges%core(:)

line 557
   old  generalRho(:,1) = generalRho(:,2) + generalRho(:,3)
   new  charges%total = charges%valence + charges%core

lines 574-586 (the three writes to the HDF5 file)
   by the legend.
```

The `(:potDim)` bounds written in the old statements are kept
on the new ones. Each product and sum keeps its operands in
their order; in particular the two corrections keep the form
`a + b * c / d` and are not regrouped.

The commented-out statement at line 519 (the other way of
holding the electron count) is kept, with its names changed to
the new ones so that it would still compile if revived.

The comment at lines 512-514 ("This would overwrite the spin
difference ... already saved in generalRho(:,8)") describes a
hazard that no longer exists. It is replaced by one that says
what the statement does: the unconstrained fit plus the
correction that makes it hold the number of electrons.

The comment at lines 432-439, on why `potRho` is not released,
says the copy "is about to be overwritten by the fit's
solution". It is reworded: the copy is in the solver's work
matrix, which is released at the end of this step.

**`divideCharge`** (lines 639-730). By the legend, with one
place to watch:

```
line 648   charges%neutral        = charges%total
line 649   charges%residualByTerm = 0
line 650   charges%residualByType = 0     (numPotTypes values)
line 651   charges%nuclear        = 0
line 717   charges%residualByType(i) =
              charges%residualByTerm(potTypeInitIndex)
```

`i` at line 717 is the index of the loop over potential types
(line 660, `do i = 1,numPotTypes`), so it never passes the
length of the member.

**`makeElecStatPot`** line 919: `generalRho(:numPotTypes,6)`
becomes `charges%residualByType(:numPotTypes)`. Lines 839, 874,
875 by the legend.

**The other readers,** all by the legend: `sumElecStatEnergy`
(995-1000, 1069); `formMeshDensities` (1346-1415);
`makeDarwinPot` (1752, 1757); `sumTotalEnergy` (1908-1919);
`sumMagneticMoments` (2204); `measureConvergence` (2308, 2315);
`writePotentialFile` (2454-2460).

**`releaseUpdateArrays`** line 2759: `deallocate (generalRho)`
becomes the release of each member of `charges`, the spin
difference only when `spin == 2`.

### 62.5 Sub-step 5b: the Electrostatic Potential

**Host declarations.** `elecStatPot` (line 222) goes;
`type (scfElecStatPot) :: elecStat` comes.

**`makeElecStatPot`.** Line 818 allocates the six pieces at
`potDim`. Lines 839, 873, 875, 918 and the two reads from the
setup file (885, 898) by the legend.

**`sumElecStatEnergy`** (996-1000, 1069) by the legend.

**`fitElecStatPot`.** The host's `fitWork`, allocated here as
`(potDim, 2)`.

```
lines 1132-1134
   old  elecStatPot(:,1) = elecStatPot(:,1) + elecStatPot(:,2)
                         + elecStatPot(:,3) - elecStatPot(:,4)
                         + elecStatPot(:,5)
        elecStatPot(:,2) = elecStatPot(:,6)
   new  fitWork(:,1) = elecStat%neutralOtherSites
                     + elecStat%valenceSameSite
                     + elecStat%coreSameSite
                     - elecStat%nucleiOtherSites
                     + elecStat%nucleusSameSite
        fitWork(:,2) = elecStat%residual

line 1143
   new  solveDPOSVX (potDim, 2, tempOverlap, potDim,
                     fitWork(:,:2), info)
        then, after the test of info:
        allocate elecStat%fittedRealSpace, fittedResidual
        elecStat%fittedRealSpace(:) = fitWork(:,1)
        elecStat%fittedResidual(:)  = fitWork(:,2)
        release the six pieces and fitWork
```

The five terms of the first statement keep their order and
their signs.

**The readers of the fitted pair:** `makeDarwinPot` lines
1844-1845 and `formOutputPot` line 2120, where
`elecStatPot(:,1) + elecStatPot(:,2)` becomes
`elecStat%fittedRealSpace + elecStat%fittedResidual`, in that
order.

**`formOutputPot`** line 2139: `deallocate (elecStatPot)`
becomes the release of the two fitted members.

### 62.6 Sub-step 5c: Exchange and Correlation

**Host declarations.** `exchCorrPot` (line 223) goes;
`type (scfExchCorrPot) :: exchCorrIntegrals, exchCorr` comes.

**`makeExchCorrPot`.** Line 1230 allocates the members of
`exchCorrIntegrals`: `potential (potDim, spin)`, `energyTotal
(potDim)`, `energyCore (potDim)`. Line 1256 sets all three to
zero.

At the solve (line 1296), with the host's `fitWork` allocated
as `(potDim, 2+spin)`:

```
   do s = 1, spin
      fitWork(:,s) = exchCorrIntegrals%potential(:,s)
   fitWork(:,1+spin) = exchCorrIntegrals%energyTotal
   fitWork(:,2+spin) = exchCorrIntegrals%energyCore
   release the members of exchCorrIntegrals

   solveDPOSVX (potDim, 2+spin, exchCorrOverlap, potDim,
                fitWork(:,:2+spin), info)
   test of info, as now

   allocate the members of exchCorr (same sizes)
   do s = 1, spin
      exchCorr%potential(:,s) = fitWork(:,s)
   exchCorr%energyTotal = fitWork(:,1+spin)
   exchCorr%energyCore  = fitWork(:,2+spin)
   release fitWork
```

The right-hand sides stand in `fitWork` in the order the columns
of `exchCorrPot` have today, so the solver is given the same
matrix.

**`evaluateFunctionalOnMesh`.** The functional's answers at one
point stay in `currentExchCorrPot`, as now; which place holds
which answer is each branch's own business and is not changed
(the one call of the functional, ARCHITECTURE 19.6 step 7, is
where that is put right). What changes is the adding. Each
branch today adds place `k` of `currentExchCorrPot` to column
`k` of `exchCorrPot`, in a loop over `k` or statement by
statement. The loops are written out, each statement naming its
member.

Without spin (codes 100, 101, 102 and their relativistic forms;
lines 1547, 1570, 1590), in place of `do k = 1,3`:

```
   exchCorrIntegrals%potential(:,1) =
      exchCorrIntegrals%potential(:,1) + radialWeight(j)
      * currentExchCorrPot(1) * exchRhoOp(:potDim,j,1)
   exchCorrIntegrals%energyTotal =
      exchCorrIntegrals%energyTotal + radialWeight(j)
      * currentExchCorrPot(2) * exchRhoOp(:potDim,j,1)
   exchCorrIntegrals%energyCore =
      exchCorrIntegrals%energyCore + radialWeight(j)
      * currentExchCorrPot(3) * exchRhoOp(:potDim,j,1)
```

With spin (codes 150, 151, 152 and their relativistic forms;
lines 1611, 1623, 1635), in place of `do k = 1,4`: places 1 and
2 to `potential(:,1)` and `potential(:,2)`, place 3 to
`energyTotal`, place 4 to `energyCore`.

The gradient functional (codes 200, 400; lines 1656-1664) has
three statements already: place 1 to `potential(:,1)`, place 2
to `energyTotal`, place 4 to `energyCore`. It is renamed as it
stands. No reference run that reaches it is byte-checked beyond
the one gradient run of the set; nothing is repaired (the
ruling on the gradient functional, ARCHITECTURE 19.14).

Each new statement keeps the product in the order `weight *
answer * operator`, and the bounds of the operator section that
the old statement had (line 1611's branch writes `(:,j,1)`,
the others `(:potDim,j,1)`; the two are the same section).

The spin of a run is fixed by its functional (`O_Potential`
takes both from one row of the table of functionals), so a
branch without spin always meets `potential` with one column
and a branch with spin two. The head comment of the routine
says so.

**The readers,** by the legend: `makeDarwinPot` line 1764
(`exchCorr%potential(firstTerm:lastTerm,j)`) and 1846;
`sumTotalEnergy` lines 1908, 1909, 1919 (`exchCorrPot(:,1+spin)`
becomes `exchCorr%energyTotal`, `(:,2+spin)` becomes
`exchCorr%energyCore`); `formOutputPot` line 2120
(`exchCorr%potential(:,i)`).

**`formOutputPot`** line 2140: `deallocate (exchCorrPot)`
becomes the release of the members of `exchCorr`. (PSEUDOCODE
70.4 moved that release to `releaseUpdateArrays`, step 16: the
hand-over to the force stage reads the members after step 9.)

### 62.7 Seam Inventory

DESIGN 36.5 holds it: for each member, who allocates, sets,
reads and releases. Three things are added by this section.

- *The new work arrays* (`fitWork` in three routines; the
  three named fits in `fitValenceCharge`) are declared in the
  host and allocated and released inside the routine that uses
  them. None outlives its step.
- *Memory at its highest.* During the loop over sites in
  `makeExchCorrPot`, the large arrays are those of the meshes;
  the new type adds nothing there (the integrals take the place
  of `exchCorrPot`). At the solve, `fitWork` and then `exchCorr`
  are each `potDim` by at most 4 more than today, while
  `exchCorrOverlap` (`potDim` squared) is held. Not a change to
  the high-water mark in any practical sense.
- *Sections handed to other modules* (`O_Darwin` at 1752, 1757,
  1764; `startMeasure` at 2315; the HDF5 writes) receive
  contiguous one-dimensional sections, as they do now.

### 62.8 Checks

In `jobs/claude/makescfpot_step5/`, with builds in the trees of
step 3 and the engine of `jobs/claude/makescfpot_step4b` as the
baseline, as DESIGN 36.8 says. After each of 5a, 5b, 5c:

1. Build, serial and MPI, `FC` set to each tree's compiler. No
   new warning names `potentialUpdate.F90` or `scfData.F90`.
2. A search of the compiled text of `src/imago` for the old
   name finds nothing (comment lines that tell a reader of the
   old name are not written: the documents orient, they do not
   recount).
3. The 23 reference runs from the decks of
   `makescfpot_step4b/runs`: `gs_iter-fb.dat`, `gs_enrg-fb.dat`,
   `gs_scfV-fb.dat` byte-identical to the baseline's.
4. For one run without spin and one with, the charge datasets
   of the SCF HDF5 file compared with the baseline's
   (`h5diff`).

After 5c, also: the suite; the stage time of "Make SCF
Potential" on KNbO3, five alternating runs; every line within
80 characters.

**Spoilings,** to show that the runs would catch a wrong name.
Each is made in a copy of the source, built in the kept tree,
run on two reference runs, and must change a file:

- `charges%neutral` read where `charges%total` is meant, at
  line 839;
- `energyCore` and `energyTotal` exchanged in `sumTotalEnergy`;
- `fittedResidual` left out of the sum in `formOutputPot`;
- the correction vector replaced by the unconstrained valence
  fit in the statement of lines 520-521;
- places 3 and 4 exchanged in the adding of one spin branch.

### 62.9 What Must Not Happen

- No statement's arithmetic is regrouped, simplified or
  reordered, however inviting.
- No routine is moved, split or renamed; that is step 6.
- `currentExchCorrPot`, `exchCorrRho`, `exchCorrRhoCore`,
  `exchCorrRhoSpin` and `exchRhoOp` keep their numbered places.
  They are arrays of step 6's exchange-correlation module, and
  ARCHITECTURE 19.4 names only what passes between the parts.
- Nothing is repaired in the +U or gradient branches.
- No comment is dropped. A comment made untrue by the change is
  reworded to say what is now true, in the present tense.

### 62.10 Order of Work

1. `scfData.F90` with all three types, and the two build lists.
   Build.
2. 5a in `potentialUpdate.F90`. Checks 1 to 4. Commit on the
   programmer's word.
3. 5b. Checks 1 to 4. Commit on his word.
4. 5c. Checks 1 to 4, the suite, the stage time, the spoilings.
5. Results into DESIGN 36 (a results subsection), ARCHITECTURE
   19.6 step 5, TODO R43. Commit on his word.
