## 67. Dividing `makeSCFPot`, Step 7: the One Call of the Functional
## (DESIGN 40; ARCHITECTURE 18.10, 19.4; TODO R43)

*Drafted 2026-12-30 on the programmer's rulings of DESIGN 40.11,
40.12 and 40.13, and ruled on the same day (67.9). Coded that
day in the order of 67.8; DESIGN 40.14 holds what each check
found.*

### 67.1 What this codes

DESIGN 40 as revised to whole meshes: the choice among the
functionals moves into `O_XCFunctionals`, as one routine that
takes the points of a mesh at once; the engine's six loops become
two calls and one loop; the engine takes the functional from the
name in its row of `xc_code.dat` and refuses a row it cannot
carry out; `atomRSCF` and the two test programs go through the
same routine.

**No number changes.** Every reference run is to be the same
byte for byte (67.8).

**The models,** each checked against its own code before it was
used here (2026-12-30):

- PSEUDOCODE 66.4 for `scfExchCorrPot.F90`, against the file as
  committed in `99ca950`. It agrees: the calls of `pbe`, the
  accumulation by parts and the arrays `gradRho`, `gradSqRho`,
  `gradSqRhoCore` are as 66.4 has them.
- PSEUDOCODE 54.5 was not used as a model; `atomXC.f90`,
  `atomPotential.f90`, `atomInput.f90` and `atomXCTest.f90` were
  read directly.

**The files changed:**

| file | what |
| --- | --- |
| `src/xcFunctionals.f90` | 67.2 |
| `src/imago/potential.f90` | 67.3 |
| `src/imago/scfExchCorrPot.F90` | 67.4 |
| `src/atomicBasis/atomXC.f90` | 67.5 |
| `src/atomicBasis/atomPotential.f90` | 67.5 |
| `src/atomicBasis/atomInput.f90` | 67.5 |
| `src/atomicBasis/atomXCTest.f90` | 67.6 |
| `src/imago/auxiliary/xcFunctionalTest.f90` | 67.6 |
| `src/tests/test_xc_functionals.py` | 67.7 |
| `src/tests/test_atom_rscf.py` | 67.7 |
| `src/tests/test_xc_code_selection.py` | 67.7 |

No file is added and none is removed. No `CMakeLists.txt`
changes: the two targets that compile `potential.f90`
(`imago/complex`, `imago/real`) already compile
`xcFunctionals.f90`.

### 67.2 Changed: `src/xcFunctionals.f90`

Added to the public list, and nothing taken from it:

```
public :: nameWigner, nameCeperleyAlder, nameHedinLundqvist
public :: nameVonBarthHedin, namePbe
public :: functionalUnknown
public :: functionalIndex
public :: functionalUsesGradient, functionalAllowsSpin
public :: evaluateFunctional
```

**Constants of the module.**

```
character (len=*), parameter :: nameWigner         = "wigner"
character (len=*), parameter :: nameCeperleyAlder  = "ceperley-alder"
character (len=*), parameter :: nameHedinLundqvist = "hedin-lundqvist"
character (len=*), parameter :: nameVonBarthHedin  = "von-barth-hedin"
character (len=*), parameter :: namePbe            = "pbe"

integer, parameter :: functionalUnknown   = 0
integer, parameter, private :: indexWigner         = 1
integer, parameter, private :: indexCeperleyAlder  = 2
integer, parameter, private :: indexHedinLundqvist = 3
integer, parameter, private :: indexVonBarthHedin  = 4
integer, parameter, private :: indexPbe            = 5
```

The comment says: the names are the words of the first column of
`xc_code.dat`; the numbers mean nothing outside this module and
are written in no file; a caller gets one from `functionalIndex`,
keeps it, and compares it with `functionalUnknown` only. The five
index constants are private for that reason: no caller has a use
for them, since the two questions below answer what a caller
needs to know. (DESIGN 40.2 called them public; nothing in the
design reads one outside the module, and what is not public
cannot be misused.)

**`functionalIndex (functionalName)`**, a pure function:

```
in:   functionalName   character (len=*)
out:  an integer

select case (trim(functionalName))
case (nameWigner):          indexWigner
case (nameCeperleyAlder):   indexCeperleyAlder
case (nameHedinLundqvist):  indexHedinLundqvist
case (nameVonBarthHedin):   indexVonBarthHedin
case (namePbe):             indexPbe
case default:               functionalUnknown
```

The comparison is exact: a name with other capitals is unknown.

**`functionalUsesGradient (index)`**, pure, logical: true for
`indexPbe`, false for every other value, known or not.

**`functionalAllowsSpin (index)`**, pure, logical: true for
`indexCeperleyAlder` and `indexVonBarthHedin`. Its comment says
that it states what is CODED here: `pbe` has a published form
for unequal spin populations that this module does not have yet
(TODO R59), and the answer for it changes when that is coded
(DESIGN 40.12 item 1).

**`evaluateFunctional`**:

```
subroutine evaluateFunctional (functional, numPoints, totalRho,
      spinDiffRho, exchCorrEnergy, potUp, potDown, gradSqTotal,
      gradTotalDotSpin, gradSqSpin, energyByGradSqTotal,
      energyByGradTotalDotSpin, energyByGradSqSpin)

in:   functional                 integer, from functionalIndex
      numPoints                  integer
      totalRho (numPoints)       density of all the electrons
      spinDiffRho (numPoints)    spin difference; zeros without spin
out:  exchCorrEnergy (numPoints) energy for each electron
optional, out, both or neither:
      potUp, potDown (numPoints)
optional, in, all three or none:
      gradSqTotal, gradTotalDotSpin, gradSqSpin (numPoints)
optional, out, all three or none:
      energyByGradSqTotal, energyByGradTotalDotSpin,
      energyByGradSqSpin (numPoints)
```

The required arguments come first and the optional ones after,
so that a caller of a functional of the density alone writes a
plain list; a caller that passes any optional argument names it
(`potUp=...`). Every array is of explicit shape `(numPoints)`, so
that a caller may pass the first `numPoints` elements of a longer
array without a copy. The meanings and units of the arguments
are those of the head of the module and are not repeated in the
routine's comment beyond a pointer there.

```
wantPotentials  = present(potUp)
haveGradients   = present(gradSqTotal)
wantDerivatives = present(energyByGradSqTotal)

stop, each with its own message, if
   present(potDown) differs from wantPotentials
   present(gradTotalDotSpin) or present(gradSqSpin) differs
         from haveGradients
   present(energyByGradTotalDotSpin) or
         present(energyByGradSqSpin) differs from wantDerivatives
   functionalUsesGradient(functional) and not haveGradients
   wantDerivatives and not functionalUsesGradient(functional)

select case (functional)

case (indexWigner)
   do point = 1, numPoints
      call wigner (totalRho(point), spinDiffRho(point),
            pointEnergy, pointPotUp, pointPotDown)
      exchCorrEnergy(point) = pointEnergy
      if (wantPotentials) then
         potUp(point)   = pointPotUp
         potDown(point) = pointPotDown
      endif
   enddo

case (indexCeperleyAlder), (indexHedinLundqvist),
      (indexVonBarthHedin):
   the same loop, each with its own routine

case (indexPbe)
   do point = 1, numPoints
      call pbe (totalRho(point), spinDiffRho(point),
            gradSqTotal(point), gradTotalDotSpin(point),
            gradSqSpin(point), pointEnergy, pointPotUp,
            pointPotDown, pointBySqTotal, pointByDot,
            pointBySqSpin)
      exchCorrEnergy(point) = pointEnergy
      if (wantPotentials) then ... as above
      if (wantDerivatives) then
         energyByGradSqTotal(point)      = pointBySqTotal
         energyByGradTotalDotSpin(point) = pointByDot
         energyByGradSqSpin(point)       = pointBySqSpin
      endif
   enddo

case default
   stop "evaluateFunctional: not a functional of O_XCFunctionals"
end select
```

Four loops are written out for the four functionals of the
density alone and are not folded into one with a test inside:
the choice is made once for the mesh. A functional of the
density alone that is given gradients does not look at them and
does not stop.

The routine's comment says, for a student: why there is one
routine (one place to add a functional; the place where the
library of TODO R39 will stand); that the one-point routines
remain public for the tests against the papers; and what a
person adding a functional of their own must do (write the
one-point routine with its formulas and source; add a name, an
index, a case here and a line in each of the two questions).

The head comment of the module gains a paragraph that points to
this routine as the way a program calls a functional.

### 67.3 Changed: `src/imago/potential.f90`

**Module variables.** Beside `xcCode`:

```
integer :: xcFunctional ! Which functional of O_XCFunctionals the
      ! calculation uses: what functionalIndex returned for the name
      ! in the row of xc_code.dat that xcCode names. Set once, in
      ! setPotControlParameters.
```

**`setPotControlParameters`.** A `use O_XCFunctionals, only:
functionalIndex, functionalUnknown, functionalUsesGradient,
functionalAllowsSpin`. One more local, `matchedName` of 25
characters, because `functionalName` holds the LAST row's name
when the loop ends (DESIGN 40.9). Inside the test that finds the
row, with the three lines that are there:

```
matchedName  = functionalName
xcFunctional = functionalIndex (functionalName)
```

After the existing stop for a code that is not in the table,
three checks, each written to unit 20 as that stop is, naming
the code, the name in its row and the file, and then `stop`:

```
if (xcFunctional == functionalUnknown):
   "... names the functional <name>, which this program does
    not have."
if ((GGA == 1) .neqv. functionalUsesGradient(xcFunctional)):
   "... has <GGA> in the column GGA, which does not agree with
    the functional <name>."
if ((spin == 2) .and. .not. functionalAllowsSpin(xcFunctional)):
   "... asks for a spin polarized calculation, which the
    functional <name> is not coded for."
```

A comment above the three says what each would otherwise let
through (DESIGN 40.4), and that they ask the module and name no
functional themselves, so that they follow the module when it
gains one (DESIGN 40.12 item 3).

### 67.4 Changed: `src/imago/scfExchCorrPot.F90`

**`use` statements of `makeExchCorrPot`.** `xcCode` leaves the
list from `O_Potential` and `xcFunctional` joins it. The list
from `O_XCFunctionals` becomes `evaluateFunctional,
functionalUsesGradient`.

**Declarations of `makeExchCorrPot`.**

```
gone:   currentExchCorrPot(4), energyByGradSq, unusedPotUp,
        unusedPotDown, unusedByGradSq, unusedByGradDot,
        unusedByGradSqSpin

changed, from (1, point) to (point), allocatable:
        exchCorrRho, exchCorrRhoCore, exchCorrRhoSpin

new, allocatable, dimension (:), each of maxNumRayPoints:
        meshEnergy        energy for each electron, total density
        meshPotUp         first part of the potential, spin up
        meshPotDown       the same, spin down
        meshCoreEnergy    energy for each electron, core density
        meshZeros         zeros (see below)
   and only when GGA == 1:
        meshEnergyByGradSq      derivative with respect to the
                                square of the density's gradient
        meshUnusedByGradDot     the two derivatives that belong
        meshUnusedByGradSqSpin  to the spin difference's gradient

new:    logical :: usesGradient
```

Each is commented with what it holds, as the density arrays
are. The comment of `meshZeros` says what it stands for: the
spin difference of the core density, which the engine takes as
zero, and the two gradient numbers of the spin difference, which
are zero until TODO R59. The comment of the two unused arrays
says that R59 will read them.

**Allocation and release** beside the density arrays;
`meshZeros(:) = 0.0_double` once, after it is allocated;
`usesGradient = functionalUsesGradient (xcFunctional)` once,
before the loop over sites. The header comment's list of work
space gains the new arrays.

**`formMeshDensities`.** Every `exchCorrRho(1,j)`,
`exchCorrRhoCore(1,j)`, `exchCorrRhoSpin(1,j)` becomes `(j)`.
Nothing else. Its comment's list of what it sets is brought into
line.

**`evaluateFunctionalOnMesh`** is rewritten whole:

```
if (usesGradient) then
   call evaluateFunctional (xcFunctional, numRayPoints,
         exchCorrRho, exchCorrRhoSpin, meshEnergy,
         potUp=meshPotUp, potDown=meshPotDown,
         gradSqTotal=gradSqRho, gradTotalDotSpin=meshZeros,
         gradSqSpin=meshZeros,
         energyByGradSqTotal=meshEnergyByGradSq,
         energyByGradTotalDotSpin=meshUnusedByGradDot,
         energyByGradSqSpin=meshUnusedByGradSqSpin)
   call evaluateFunctional (xcFunctional, numRayPoints,
         exchCorrRhoCore, meshZeros, meshCoreEnergy,
         gradSqTotal=gradSqRhoCore, gradTotalDotSpin=meshZeros,
         gradSqSpin=meshZeros)
else
   call evaluateFunctional (xcFunctional, numRayPoints,
         exchCorrRho, exchCorrRhoSpin, meshEnergy,
         potUp=meshPotUp, potDown=meshPotDown)
   call evaluateFunctional (xcFunctional, numRayPoints,
         exchCorrRhoCore, meshZeros, meshCoreEnergy)
endif

do j = 1, numRayPoints
   if (usesGradient) then
      potential(:,1) = potential(:,1) +
            radialWeight(j) * (meshPotUp(j) * exchRhoOp(:potDim,j,1)
            - 4.0 * meshEnergyByGradSq(j) * potAlphas(:potDim) *
            (gradRho(1,j) * exchRhoOp(:potDim,j,2)
            + gradRho(2,j) * exchRhoOp(:potDim,j,3)
            + gradRho(3,j) * exchRhoOp(:potDim,j,4)))
   else
      potential(:,1) = potential(:,1) +
            radialWeight(j) * meshPotUp(j) * exchRhoOp(:potDim,j,1)
   endif
   if (spin == 2) then
      potential(:,2) = potential(:,2) +
            radialWeight(j) * meshPotDown(j) * exchRhoOp(:potDim,j,1)
   endif
   energyTotal(:) = energyTotal(:) +
         radialWeight(j) * meshEnergy(j) * exchRhoOp(:potDim,j,1)
   energyCore(:) = energyCore(:) +
         radialWeight(j) * meshCoreEnergy(j) * exchRhoOp(:potDim,j,1)
enddo
```

(`potential`, `energyTotal`, `energyCore` stand for the members
of `exchCorrIntegrals`.) Each of the five assignments is the
expression of the present code with the array element in the
place of the scalar, the factors in the present order. Three
points of exactness:

- The branches without spin pass a literal zero for the spin
  difference today. `exchCorrRhoSpin` is zero at every point
  when `spin == 1` (`formMeshDensities` sets it), so the
  functional is given the same number.
- The branch for codes 150 and 350 writes `exchRhoOp(:,j,1)`
  where the others write `exchRhoOp(:potDim,j,1)`. The first
  dimension of `exchRhoOp` is `potDim`, so the two are the same
  elements.
- The two calls at one point become two calls for the mesh, so
  the calls happen in another order. The one-point routines keep
  no state (ARCHITECTURE 18.2), so the order cannot matter.

The routine's comment is rewritten for one loop: the two things
done for each site (ask the functional, at every point at once;
add to the running integrals); what each array holds; why the
potential's line has two forms. The comment of the present `pbe`
branch ("THE POTENTIAL OF THIS FUNCTIONAL IS NEVER FORMED AT A
POINT" and "THE TWO SIDES ARE EQUAL AS INTEGRALS OVER ALL SPACE")
moves whole to the first form of that line. A paragraph says
that a functional of the gradient with spin is a combination
that `setPotControlParameters` refuses, which is why the second
potential has no term by parts, and that TODO R59 adds it. The
list of code numbers and the paragraph on the four places of
`currentExchCorrPot` go; the comment points to `xc_code.dat` and
to `evaluateFunctional`.

The module's head comment and `makeExchCorrPot`'s list of what
it reads from other modules (`xcCode, GGA, spin`) are brought
into line.

**Seam.** DESIGN 40.9 holds the inventory. Read again for this
section on 2026-12-30: that `measureConvergence` of
`potentialUpdate.F90` uses `exchRhoOp` and `radialWeight` only,
and none of the arrays changed here; and that no other file
names `exchCorrRho`, `currentExchCorrPot` or `xcCode` for the
choice of a functional (to be confirmed by a search before the
first edit, and the result stated).

### 67.5 Changed: `atomRSCF`

**`atomXC.f90`.**

```
gone:    nameCeperleyAlder, nameWigner, nameHedinLundqvist (the
         constants and their place in the public list)
kept:    nameVoskoWilkNusair, voskoWilkNusair, isReferenceOnly

subroutine evaluateXC (functionalName, useExchangeRel,
      lightSpeed, numPoints, totalRho, exchCorrEnergy,
      exchCorrPot)
   totalRho, exchCorrEnergy, exchCorrPot are arrays (numPoints)

   if (trim(functionalName) == nameVoskoWilkNusair) then
      do point = 1, numPoints
         call voskoWilkNusair (totalRho(point), 0, ->
               exchCorrEnergy(point), exchCorrPot(point), unused)
      enddo
   else
      functional = functionalIndex (functionalName)
      if (functional == functionalUnknown .or.
            functionalUsesGradient (functional)) then
         exchCorrEnergy(:) = 0;  exchCorrPot(:) = 0;  return
      endif
      allocate noSpinDiff(numPoints) = 0, potDown(numPoints)
      call evaluateFunctional (functional, numPoints, totalRho,
            noSpinDiff, exchCorrEnergy, potUp=exchCorrPot,
            potDown=potDown)
   endif

   if (useExchangeRel) then
      do point = 1, numPoints
         call exchangeRelCorrection (totalRho(point), lightSpeed,
               -> addedEnergy, addedPot)
         exchCorrEnergy(point) = exchCorrEnergy(point) + addedEnergy
         exchCorrPot(point)    = exchCorrPot(point)    + addedPot
      enddo
   endif

function isKnownFunctional (functionalName)
   true if the name is nameVoskoWilkNusair; otherwise true when
   functionalIndex knows it and functionalUsesGradient is false
```

Returning zeros for a name it cannot evaluate is what the
routine does today and is kept: like every functional it writes
no message, and `atomInput.f90` has already refused such a name.
The comment that says the choice lives here "until the engine's
own choice ... is replaced by one subroutine of that module" is
rewritten to say what is left here and why (the reference
functional; the relativistic correction). The head comment's
list of functionals gains `von-barth-hedin`, with the remark
that at equal spin populations it is the functional of Hedin
and Lundqvist (DESIGN 38.2), and says that `pbe` is not offered
because the atomic program forms no gradient.

**`atomPotential.f90`, `electronPotential`.** The scalar
`volumeDensity` becomes an allocatable array over the radial
points. The loop over points 2 to the last keeps its line for
`hartreePot(i)` and sets `volumeDensity(i)`; after it

```
call evaluateXC (functionalName, exchangeRelativistic == 1,
      lightSpeed, numRadialPoints - 1,
      volumeDensity(2:numRadialPoints),
      xcEnergy(2:numRadialPoints), xcPot(2:numRadialPoints,1))
elecPot(2:numRadialPoints,1) = hartreePot(2:numRadialPoints)
      + xcPot(2:numRadialPoints,1)
```

and point 1 takes the value of point 2 as now. The array is
released with the three that are there.

**`atomInput.f90`.** The message for a name that is not known
lists the names; `von-barth-hedin` is added to it. The list is
built from the constants of the two modules and typed nowhere.

### 67.6 Changed: the test programs

**`xcFunctionalTest.f90`.** The first form (a functional of the
density alone) and the `pbe` case of the third form go through
the chooser:

```
read firstWord
functional = functionalIndex (firstWord)

if (functional /= functionalUnknown) then
   read numPoints; allocate arrays of numPoints
   if (functionalUsesGradient (functional)) then
      read, for each point: totalRho, spinDiffRho, gradSqTotal,
            gradTotalDotSpin, gradSqSpin
      call evaluateFunctional with every optional argument
      print, for each point, the six columns of today
   else
      read, for each point: totalRho, spinDiffRho
      call evaluateFunctional with potUp and potDown
      print, for each point, the three columns of today
   endif
elseif "exchange-correction":  as now
elseif "pbe-exchange" or "pbe-correlation":  as now, one point
      at a time
else:  refused, as now
```

What it reads and prints does not change, so no test's input or
expected output changes. Its head comment says that a functional
is reached through `evaluateFunctional`, and that a functional
added to the module needs no line here.

**`atomXCTest.f90`.** In its form "evaluate" it reads its points
into an array and calls `evaluateXC` once. The form for
`voskoWilkNusair` is as now.

### 67.7 Changed: the tests

**`test_xc_functionals.py`.** New tests, by way of the test
program (DESIGN 40.10 checks 1 and 2). The helper questions are
not reachable from a test program's input, so they are tested
through what they cause:

- every name of the module is accepted by the test program, and
  a name with other capitals (`Wigner`) and an unknown word are
  refused;
- `pbe` asks for five numbers a point and prints six columns;
  each of the other four asks for two and prints three (this is
  `functionalUsesGradient` at work);
- the values through the chooser are those the same file's
  existing tests hold each functional to: no expected number is
  changed and none is added, since the existing tests now pass
  through `evaluateFunctional`.

A test that would compare the chooser with a direct call of the
same routine is not written: after this step the test program
has no direct call of a functional to compare with, and keeping
one for the purpose would be the duplication this step removes.
The check that the chooser reaches the RIGHT routine is the
existing tests of each functional against its own published
numbers, which five different functionals cannot pass through
one another's code.

**`test_atom_rscf.py`.** `von-barth-hedin` joins the names the
atomic program accepts, with a test that it gives what
`hedin-lundqvist` gives; the existing test that `pbe` is refused
stays. Before this file is edited it is read for what it assumes
about the list (its `ALL_FUNCTIONALS`, `SHARED_WITH_ENGINE` and
`LOCALLY_CODED`), and what is found is stated.

**`test_xc_code_selection.py`.** One test that every functional
name in the table is a name the module has: the names are read
from `src/xcFunctionals.f90`'s constants by a search of the
source text for the five `name...` parameters. This ties the
table to the module without running a program.

### 67.8 Order of work, and checks

The checks are DESIGN 40.10, by number. Everything is under
`jobs/claude/one_call/`. Builds are incremental, in the kept
trees `jobs/claude/makescfpot_step3/cmake_build` (serial) and
`cmake_build_mpi`, each with `FC` set to its own compiler, into
overlay `bin` and `bin_mpi` directories there. The baselines are
`jobs/claude/r38_vbh/runs_check5/` (19 runs) and
`jobs/claude/pbe_form/runs_baseline/` (the three with `pbe`, and
helium), whose decks are used as they stand.

1. The search of 67.4 ("Seam"); then `xcFunctionals.f90` (67.2),
   `xcFunctionalTest.f90` (67.6) and `test_xc_functionals.py`
   (67.7). Build the test program. Checks 1 and 2.
2. `atomXC.f90`, `atomPotential.f90`, `atomInput.f90`,
   `atomXCTest.f90` (67.5, 67.6), `test_atom_rscf.py`. Build the
   atomic programs. Check 7. An atom's output before and after,
   for one relativistic and one non-relativistic input of the
   tests, is to be the same byte for byte.
3. `potential.f90` (67.3) and `scfExchCorrPot.F90` (67.4). Build,
   serial and with MPI. No new warning names a file of this
   section.
4. Check 3: the 22 reference runs and helium, byte for byte. A
   run that differs stops the work and is reported.
5. Check 4: three copies of the table, each with one row edited
   (a name the module does not have; `pbe` with GGA 0; `wigner`
   with spin 2), each run with a deck that names the row. Each
   is to stop with its own message before the integrals.
6. Check 5: a copy of the table with the row `hedin-lundqvist
   999 1 0 0` added and its count raised; `03_silicon_102` with
   code 999 is to equal the run with code 102 in everything but
   the printed code.
7. Check 6: a copy of the module with two cases of
   `evaluateFunctional` exchanged, built by hand under
   `jobs/claude/one_call/`, is to fail check 3 on the runs of
   those two functionals. Not in `src/`.
8. Check 8: the time of the stage on `15b_knbo3_400`, before and
   after.
9. Check 9: the full suite, the 80-character check, and
   `test_xc_code_selection.py`'s new test.
10. The results go into DESIGN 40; ARCHITECTURE 18 and 19 and
    TODO R43 are brought up to date.
11. Install only on the programmer's word.

### 67.9 For the Programmer

RULED 2026-12-30: "I approve all four items". DESIGN 40.2 and
check 1 of 40.10 are corrected to items 1 and 3.

1. **The five index constants are private** (67.2), where DESIGN
   40.2 said public. No caller needs one. If ruled, DESIGN 40.2
   is corrected to say so.
2. **The order of `evaluateFunctional`'s arguments** (67.2):
   required first, the three optional groups after, passed by
   name. DESIGN 40.2 listed them in the order of meaning (inputs,
   then outputs). Fortran allows either; this order lets the
   plain case be written plainly.
3. **No test of the chooser against a direct call** (67.7), for
   the reason given there. DESIGN 40.10 check 1 asked for it; it
   is replaced by the existing tests of each functional, which
   now pass through the chooser. If ruled, check 1 is reworded.
4. **`evaluateXC` returns zeros for a name it cannot evaluate,**
   as it does today (67.5), and does not stop.
