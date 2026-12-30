## 40. Dividing `makeSCFPot`, Step 7: the One Call of the Functional

*Drafted 2026-12-29 and ruled on by the programmer the same day
(40.11, with 40.12). Revised later that day to ARCHITECTURE 18.10
(the one call takes the arrays of a whole mesh; a functional of
the gradient has the form of `libxc`, coded by DESIGN 41): 40.13
says what the revision changed, what it measured, and what was
ruled. Coded 2026-12-30 by PSEUDOCODE 67; 40.14 holds what each
check of 40.10 found. Parent: ARCHITECTURE 19.4 ("The functional
is chosen in one place") and 19.6 step 7; ARCHITECTURE 18.5, 18.8
and 18.10. Part of TODO R43.*

### 40.1 The Problem

Every functional of the engine is now a routine of
`O_XCFunctionals` (DESIGN 29, 30, 38, 39). The choice among them
is still made in two places, in two ways.

**In the engine,** `evaluateFunctionalOnMesh` of
`scfExchCorrPot.F90` is a chain of six tests on the code number
`xcCode`. Each branch is a loop over the points of a mesh that
calls one functional twice and adds the results to the running
integrals. The six branches are 190 lines, and they differ in
three things only: the name of the routine called, whether the
spin difference is passed and a second potential accumulated, and
whether the square of the gradient is passed and the term by
parts added (DESIGN 41.5). The loop and the accumulations are
written six times.

Because the chain tests code numbers, the table `xc_code.dat` is
not the authority it looks like. A new row of the table (say, a
functional already in the module under a new combination of spin
and relativistic terms) is accepted at input and then matches no
branch: the step does nothing, the fit is made of zeros, and
nothing is said. The engine reads the functional's name from the
table and throws it away.

**In `atomRSCF`,** `evaluateXC` of `atomXC.f90` chooses by the
name of the functional, among the three functionals of the
module that it offers and one of its own (Vosko, Wilk and Nusair,
kept as a reference). Its comment says the choice lives there
"until the engine's own choice among functionals ... is replaced
by one subroutine of that module that both programs call."

So a functional added to the module has to be added to a chain in
the engine, to a chooser in the atomic program and to the test
program's own list, and nothing ties the three together.

### 40.2 What Is Proposed: the Choice Is Made in the Module

`O_XCFunctionals` gains the routine that chooses, and what a
caller needs to know about a functional before calling it.

**A functional is named by the word `xc_code.dat` uses for it:**
`wigner`, `ceperley-alder`, `hedin-lundqvist`, `von-barth-hedin`,
`pbe`. These five words become public constants of the module, so
that no program types one of them a second time.

**The name is turned into a number once.** Comparing words at
every point of every mesh in every iteration is work that buys
nothing, so a caller asks once, when it reads its input, and
keeps the answer:

```
functionalIndex (functionalName)  ->  an integer
```

The integer is one of five constants of the module, or the
public constant `functionalUnknown` (zero) for a word that is
the name of no functional there. The five are private (ruled
with PSEUDOCODE 67.9): the numbers mean nothing outside the
module and are written nowhere, and a caller compares its index
with `functionalUnknown` only and asks the two questions below
for everything else.

**Two questions a caller may ask about a functional,** both pure
functions of the index:

```
functionalUsesGradient (index)   ->  true for pbe
functionalAllowsSpin (index)     ->  true for ceperley-alder and
                                     von-barth-hedin
```

The first says whether the three numbers of the gradient are
looked at. The second says whether the functional has a form for
unequal spin populations as it is coded here (18.8; `pbe` has one
in the literature and not in the module, R59).

**The one routine that evaluates** takes the points of a whole
mesh at once (ARCHITECTURE 18.10, ruling 3). Every argument but
the first two is an array with one value for each point:

```
evaluateFunctional (index, numPoints,
      in:   totalRho, spinDiffRho,
            [gradSqTotal, gradTotalDotSpin, gradSqSpin]
      out:  exchCorrEnergy,
            [potUp, potDown],
            [energyByGradSqTotal, energyByGradTotalDotSpin,
             energyByGradSqSpin])
```

It is the contract of ARCHITECTURE 18.2 and 18.10 with the choice
in front, and the names are those of `pbe` (DESIGN 41.4). The
three groups in brackets are OPTIONAL arguments, each given whole
or not at all:

- *The three numbers of the gradient* are given when the
  functional uses the gradient. A functional of the density alone
  never looks at them, and a caller that has formed none gives
  none.
- *The two potentials* are left out by a caller that wants the
  energy alone, as the engine does at the core density.
- *The three derivatives with respect to the gradient numbers*
  are left out in the same case, and always for a functional of
  the density alone.

The density and the spin difference are always given, the spin
difference as zeros by a caller without spin (40.12 item 2), and
the energy is always returned.

Inside, the routine chooses ONCE for the mesh, by a `select case`
on the index, and each case is a loop over the points that calls
the one-point routine that exists today and stores what the
caller asked for. No formula is in it. A functional written here
stays a routine for one point (18.10); when the library stands
behind the module (R39), its case hands the arrays over whole,
and no caller changes.

Two more stops belong to it, each with a message: a functional
that uses the gradient called without the three numbers; and the
three derivatives asked of a functional that has none.

The five routines stay public. The test of a functional against
its paper calls the functional, and so do `pbeExchange` and
`pbeCorrelation`, which are parts and not functionals.

**An index that is none of the five** cannot reach this routine
from a program that asked `functionalIndex` and checked the
answer. If it does, the routine stops the program with a message
(item 3 of 40.11); the alternative is to return zeros, which is
what `evaluateXC` does today.

### 40.3 The Engine's Loop Is Written Once

`evaluateFunctionalOnMesh` becomes two calls and one loop in
place of six loops with two calls in each.

```
the functional, at every point of the site's mesh at once:

   if the functional uses the gradient:
      evaluateFunctional (index, numRayPoints,
            total density, spin difference,
            gradSqRho, zeros, zeros
            ->  energy, potUp, potDown,
                energyByGradSq, unused, unused)
      evaluateFunctional (index, numRayPoints,
            core density, zeros, gradSqRhoCore, zeros, zeros
            ->  core energy)
   else:
      evaluateFunctional (index, numRayPoints,
            total density, spin difference
            ->  energy, potUp, potDown)
      evaluateFunctional (index, numRayPoints,
            core density, zeros  ->  core energy)

the running integrals, for each point j:

   if the functional uses the gradient:
      add weight * ( potUp(j) * (every Gaussian at j)
            - 4 energyByGradSq(j) * alpha * (gradRho(:,j) dotted
              with rows 2 to 4 at j) )      to potential(:,1)
   else:
      add weight * potUp(j) * (every Gaussian at j)
                                            to potential(:,1)
   if spin polarized:
      add weight * potDown(j) * (every Gaussian at j)
                                            to potential(:,2)
   add weight * energy(j)      * (...)      to energyTotal
   add weight * core energy(j) * (...)      to energyCore
```

Each line that adds is the expression the code has today, term
for term and in the same order, so that every sum is made of the
same numbers added in the same sequence (40.7). The term by parts
is DESIGN 41.5 and its comment moves here whole.

Four things make the six branches one, and each is already true
of the code:

- **The spin difference.** `formMeshDensities` sets
  `exchCorrRhoSpin` to zero at every point when the calculation
  is not spin polarized. The branches without spin pass a literal
  zero today; passing that array is the same numbers.
- **The second potential.** `exchCorrIntegrals%potential` has one
  column without spin and two with. The loop adds to the second
  only when it exists.
- **The gradient.** `gradRho`, `gradSqRho` and `gradSqRhoCore`
  exist only when `GGA == 1`, so they are given and read only
  then.
- **A functional of the gradient with spin** is a combination no
  row of the table has, and 40.4 refuses one at input, so the
  loop needs no line for it. R59 adds it here (40.12).

**The engine's arrays.** What a functional returns is now held
for a whole mesh, so the work array `currentExchCorrPot(4)`,
whose four places mean different things with and without spin,
is replaced by arrays with names, each of the length of the
longest mesh, allocated and released where the density arrays
are: `meshEnergy`, `meshPotUp`, `meshPotDown`, `meshCoreEnergy`,
and for a functional of the gradient `meshEnergyByGradSq` and two
that receive the derivatives nothing reads until R59. One more,
`meshZeros`, holds zeros: it is the spin difference of the core
density, and the two gradient numbers of the spin difference. The
five scalars that DESIGN 41 added for results nothing reads go,
because the core density's call asks for the energy alone. The
paragraph of the routine's comment that explains which place of
`currentExchCorrPot` holds what goes with the array.

**The density arrays lose a dimension of one.** `exchCorrRho`,
`exchCorrRhoCore` and `exchCorrRhoSpin` are `(1, point)` since
DESIGN 41 took rows 2 to 4 away. They become `(point)`, which is
what the one call takes (item 3 of 40.13).

The list of code numbers in the routine's comment goes too. The
table is `xc_code.dat`, and the comment points at it.

### 40.4 Where the Engine Gets the Functional, and What It Checks

`setPotControlParameters` of `potential.f90` already reads the
row of `xc_code.dat` that matches `XC_CODE`: the name, the code,
and the three columns spin, rel and GGA. It keeps the three
columns in `O_Potential` and discards the name.

Proposed: it turns the name into the index with
`functionalIndex` and keeps the index as a new variable of
`O_Potential`, `xcFunctional`, beside `xcCode`. The step reads
`xcFunctional` and never `xcCode`. `xcCode` stays: it is what the
input and the output call the calculation.

**Three checks at that place,** each a stop with a message that
names the row, before any integral is made:

1. the name in the row is not a functional of the module;
2. the GGA column disagrees with `functionalUsesGradient`. The
   column decides how many rows of the mesh operator are stored
   and whether the gradients are formed; a row that said 0 for
   `pbe` would leave it without gradients, and one that said 1
   for `wigner` would make and store three rows that nothing
   reads;
3. the spin column is 2 and `functionalAllowsSpin` is false. The
   run would otherwise have two spin directions and one
   potential.

None of the twelve rows of the table fails any of these. They
are what makes the table safe to edit: after this step a new row
whose name the module knows needs no change to the engine, and a
row the engine cannot carry out is refused at the start, where
today it is accepted and then silently not done.

### 40.5 `atomRSCF`

`evaluateXC` keeps its place, because it does two things the
module's routine does not: it offers the reference functional of
Vosko, Wilk and Nusair, which is not in the module, and it adds
the relativistic correction to exchange. Like the module's
routine it now takes every point at once: `electronPotential` of
`atomPotential.f90` calls it for each radial point in a loop
today (points 2 to the last; point 1 takes the value of point 2),
and will form the density in a unit volume at those points as an
array and call it once. Its body changes:

- for the reference functional it loops over the points with its
  own routine;
- for any other name it calls `evaluateFunctional` once, with an
  array of zeros for the spin difference and no gradient
  arguments;
- the relativistic correction, when asked for, is added in a
  loop over the points after either;
- the three name constants that duplicate the module's are
  dropped and the module's are used;
- `isKnownFunctional` becomes "the module knows it, and it does
  not use the gradient, or it is the reference functional".

The effect for a user of `atomRSCF` is one more functional
offered: `von-barth-hedin`, which at a spin difference of zero is
Hedin-Lundqvist (DESIGN 38.2) and so adds nothing new, but costs
nothing and keeps the list honest. `pbe` is refused by name with
a message, because the atomic program does not form the three
numbers (the programmer's ruling of 2026-12-23: PBE is left off
in `atomRSCF`).

The alternative, moving Vosko, Wilk and Nusair into the module
now so that `evaluateXC` chooses nothing at all, is item 5 of
40.11.

### 40.6 The Test Program

`xcFunctionalTest` has its own list of the functional names and
its own `select case`. Proposed: for a functional's name it calls
`functionalIndex` and `evaluateFunctional`, so that every
existing test of a functional goes through the chooser and a
sixth functional needs no line there. A word that the module
does not know and that is not one of the program's own words
(`exchange-correction`, `pbe-exchange`, `pbe-correlation`) is
refused as now.

For `pbe` given through this form the three numbers come from
the input line, as now. The program reads all its points and
then makes one call, so the test goes through the same path as
the engine.

### 40.7 The Size of the Change

**No number changes.** The same one-point routines are given the
same numbers, and every running integral is the same terms added
in the same order; only the path is different. Every one of the
22 reference runs is expected to be the same byte for byte, in
the three data files and in the main output. That is the
acceptance test, and it is a strict one. It holds because the
sums stay as loops over the points: 40.13 says why they are not
turned into products of a matrix and a vector.

**The cost** is expected to fall slightly: the choice is made
once for a mesh where it is made at every point today. It is to
be measured and not assumed: the time of the stage "Make SCF
Potential" on KNbO3, before and after.

**The size in lines.** `scfExchCorrPot.F90` loses about 150 of its
lines. The module gains about 200, most of them comment.

### 40.8 What This Section Does Not Do

- **The relativistic correction to exchange in the engine.** The
  atomic program can add it and the engine cannot (ARCHITECTURE
  17 and 18 name this as part of the chain of matching physics).
  The one call is the place it would be added, and that is the
  reason not to slip it in here: it changes results, and this
  step changes none.
- **Unequal spin populations for `pbe`** (R59), and the
  low-density matters (R58).
- **`libxc`** (R39). The one routine is where it would later
  sit.
- **`makeinput.py` and `imago.py`,** which read the table for
  their own purposes and are not touched.
- **The +U code,** carried as it is.

### 40.9 Seam Inventory

Where each quantity the new code consumes or produces comes from,
who allocates it, who loads it, and when. Read from the source on
2026-12-29.

- **The functional's name.** Read from `xc_code.dat` by
  `setPotControlParameters` (`potential.f90`), into a local
  `functionalName` of 25 characters, in the loop over the rows.
  The loop does not stop at the matching row, so the local holds
  the LAST row's name when the loop ends; the index must be
  taken inside the test that finds the row, where spin, rel and
  GGA are taken. Neither `potential.f90` nor `input.f90` tests
  the MPI process number, so every process opens and reads the
  table itself and each has its own index; nothing is sent.
- **`xcFunctional`** (new). A module variable of `O_Potential`,
  set once in `setPotControlParameters`, before the checks of
  40.4 and so before any stop they make. Read by `makeExchCorrPot`
  through its `use O_Potential` statement, as `xcCode` is now.
- **`xcCode`, `spin`, `GGA`.** Unchanged. `GGA` is also read by
  `exchCorr.f90` (the stored rows) and `hdf5SCFExco.f90` (the
  shape of the dataset); neither changes.
- **`exchCorrRho`, `exchCorrRhoCore`, `exchCorrRhoSpin`.**
  Allocated by `makeExchCorrPot` as `(1, maxNumRayPoints)`, set
  for each site by `formMeshDensities` at points 1 to
  `numRayPoints`, read by `evaluateFunctionalOnMesh`. The spin
  difference is zero at every point when `spin == 1`. Points past
  `numRayPoints` hold what an earlier site left and are never
  given to the functional: the one call is given `numRayPoints`.
- **`gradRho`, `gradSqRho`, `gradSqRhoCore`** (DESIGN 41).
  Allocated by `makeExchCorrPot` only when `GGA == 1`, set by
  `formMeshDensities`. An array that is not allocated may not be
  passed to the one call, which is one reason the gradient
  arguments are optional and the engine's two calls are written
  in two forms.
- **The new arrays of a mesh** (`meshEnergy` and the others of
  40.3). Declared in `makeExchCorrPot`, allocated and released
  beside the density arrays, the gradient ones only when
  `GGA == 1`; `meshZeros` set to zero once, when allocated.
- **`potAlphas`.** Of `O_Potential`, already used by both
  helpers.
- **`numRayPoints`.** Of `O_ExchangeCorrelation`, read from the
  setup file for each site by `makeExchCorrPot`.
- **`exchCorrIntegrals`.** Allocated and set to zero by
  `makeExchCorrPot`; `potential` is `(potDim, spin)`. Added to by
  `evaluateFunctionalOnMesh`, never reset there.
- **`radialWeight`, `exchRhoOp(:,j,1)`.** Read from the setup
  file for each site by `makeExchCorrPot` before the two helpers
  are called.
- **The rule for an internal routine** (DESIGN 32): it declares
  nothing but its own loop index variables. The new arrays are
  therefore declared in `makeExchCorrPot`, where
  `currentExchCorrPot` is declared now.
- **`atomRSCF`.** `functionalName` is read by `atomInput.f90` and
  checked there with `isKnownFunctional`. `evaluateXC` has two
  callers: `electronPotential` of `atomPotential.f90`, in its
  loop over radial points 2 to the last, where the density in a
  unit volume is formed as a scalar from `density(i,1)` and
  `radialPoints(i)` and the results go to `xcEnergy(i)` and
  `xcPot(i,1)`; and `atomXCTest.f90`, for each point it reads.
  `isReferenceOnly` is read by `atomOutput.f90` and does not
  change. With one call for the grid the name is turned into an
  index once in that call, and nothing need be kept.
- **The test programs.** `xcFunctionalTest.f90` reads one point
  and prints one line at a time, with a `select case` on the
  word for each point; `atomXCTest.f90` likewise. Each will read
  its points into arrays first.

**Not yet read, and to be read before the PSEUDOCODE is
written:** the tests of `src/tests/` that name functionals
(eight files do), for what they assume about the list of names
that `atomRSCF` accepts.

### 40.10 Checks

Each is a test that the code could fail.

1. **Every functional through the chooser passes the tests that
   hold it to its own published numbers,** which exist in
   `src/tests/` and reach the functional by way of the test
   program, and so through the chooser once the program uses it.
   Five different functionals cannot pass through one another's
   code. (As first written this check compared the chooser with a
   direct call; the test program keeps no direct call to compare
   with. Ruled with PSEUDOCODE 67.9.)
2. **The helpers.** `functionalIndex` of each of the five names
   is a different constant; of another word, and of a name with
   different capitals, it is `functionalUnknown`.
   `functionalUsesGradient` is true for `pbe` alone;
   `functionalAllowsSpin` for the two.
3. **The 22 reference runs,** byte for byte, against
   `jobs/claude/r38_vbh/runs_check5/` (19 runs) and
   `jobs/claude/pbe_form/runs_baseline/` (the three with `pbe`,
   and helium beside them; DESIGN 41.13). A run that differs
   stops the work.
4. **A row the engine cannot carry out is refused,** three decks
   each run against a copy of the table edited for it: a name the
   module does not know; `pbe` with GGA 0; `wigner` with spin 2.
   Each is to stop with its message before the integrals.
5. **A new row needs no change to the engine.** A copy of the
   table with one row added (`hedin-lundqvist`, code 999, spin 1,
   rel 0, GGA 0) and a deck with code 999: the run is to equal
   the run with code 102 in everything but the printed code.
6. **A spoiled copy fails check 3:** the chooser with two names
   exchanged, built outside `src/`.
7. **`atomRSCF`:** its tests pass unchanged; `von-barth-hedin`
   gives what `hedin-lundqvist` gives; `pbe` is refused by name.
8. **The time of the stage** on KNbO3, before and after.
9. **The full test suite,** and the 80-character check.

### 40.11 For the Programmer's Ruling

RULED 2026-12-29: "I mostly agree with all six recommendations;
However, I definitely will be adding spin differences in the
relatively near future so we do not want to design that out."
The six items below are adopted as proposed, read with 40.12,
which says what this step leaves open for a spin polarized
functional of the gradient and what it must not close.

1. **A number in place of the name, taken once** (40.2). The
   architecture says the routine "takes the functional's name".
   Proposed: the caller turns the name into an index once and the
   routine takes the index, so that no words are compared inside
   the loop over the mesh. The alternative is to pass the name at
   every point, which is simpler to read and slower by an amount
   that would have to be measured.
2. **The names** `functionalIndex`, `functionalUsesGradient`,
   `functionalAllowsSpin`, `evaluateFunctional`, the constant
   `functionalUnknown`, and `xcFunctional` in `O_Potential`.
3. **An index that is none of the five, given to
   `evaluateFunctional`:** stop with a message (proposed, as
   `pbe` does for a spin difference), or return zeros.
4. **The three checks of the table's row at input** (40.4), each
   a stop. Proposed: all three. They refuse nothing that works
   today.
5. **Vosko, Wilk and Nusair.** Proposed: it stays in
   `atomXC.f90` as the atomic program's reference functional, and
   `evaluateXC` chooses between it and the module (40.5). The
   alternative is to move it into the module now, so that the
   atomic program chooses nothing; the engine would then compile
   a functional that no row of the table reaches until R45 gives
   it one.
6. **`von-barth-hedin` offered by `atomRSCF`** as a consequence
   of 40.5, where it equals Hedin-Lundqvist. The alternative is
   to keep the atomic program's list to the three it has now, by
   a list of its own.

### 40.12 Spin Polarization Is Coming: What This Step Keeps Open

The programmer's ruling (40.11) is that spin differences will be
added "in the relatively near future", which for the functional
of the gradient is TODO R59. This step is shaped so that R59
changes few places and each of them once.

**What is already general.** The one loop of 40.3 passes the spin
difference to whatever functional is in use and accumulates the
second potential whenever the calculation has two spin
directions. Nothing in it says which functionals have spin. A
functional that gains a form for unequal spin populations is
reached by the loop with no change to the loop.

**What R59 will have to extend, and where.** A functional of the
gradient with spin needs more than the three numbers of
ARCHITECTURE 18.2: the gradient of each spin direction's density
(or of the total density and of the spin difference). So:

- the contract of 18.2 gains inputs, and `evaluateFunctional`
  gains the same inputs, in ONE argument list where today there
  would have been six calls to change;
- `formMeshDensities` forms the derivatives of the spin
  difference again. It formed three of them until DESIGN 39 took
  them out because nothing read them (39.11 item 3). They return
  with the exponents and coefficients applied as 39.3 applies
  them, and the stored rows of the mesh need no change, since
  they hold no coefficients;
- `exchCorrRhoSpin` gains rows, as the two other density arrays
  have them;
- `functionalAllowsSpin` becomes true for `pbe`, the stop inside
  `pbe` goes, and `xc_code.dat` gains rows with spin 2 and
  GGA 1.

**Three things this step must not do,** so as not to design spin
out:

1. `functionalAllowsSpin` is a statement about what is CODED, and
   its comment says so, naming `pbe` as a functional whose
   published form has spin. It is not written as a property of
   the functional.
2. The argument list of `evaluateFunctional` is not shortened for
   the functionals of today. In particular the spin difference
   stays an argument of every call, including the calls that
   pass zero.
3. The third check of 40.4 (spin 2 with a functional that has no
   spin form) asks `functionalAllowsSpin` and names no functional
   itself, so that it follows the module when the module
   changes.

Whether the gradient inputs of a spin polarized functional are
best added now as arguments that every caller passes as zero is
NOT proposed. It would fix the form of an extension to the
contract that ARCHITECTURE 18.2 has not yet made, and R59 enters
at ARCHITECTURE.

*Since then ARCHITECTURE 18.10 has made that extension, and the
programmer ruled it: the one call of 40.2 carries the three
gradient numbers and the three derivatives that a spin polarized
functional of the gradient needs. What R59 has left to do is in
the list above, less its first item.*

### 40.13 The Revision to Whole Meshes: What Was Measured, and Rulings

*Added 2026-12-29, after DESIGN 41 was coded and installed.*

**What the revision changed in the sections above.** The one
call takes the arrays of a mesh (40.2). The engine's helper is
two calls and one loop (40.3). The gradient arguments are those
of DESIGN 41. `atomRSCF` and the two test programs make one call
for all their points (40.5, 40.6). The rulings of 40.11 and
40.12 stand; nothing in them is reopened.

**What was measured.** ARCHITECTURE 18.10 supposed that with
whole meshes the engine's sums would become products of the
stored operator (a matrix) with a vector, handed to the linear
algebra library, and said that how the step's time divides had
not been measured and that this DESIGN was to measure it. It was
measured with a stand-alone program
(`jobs/claude/whole_mesh/mesh_timing.f90`) on arrays of the size
of one site of `15b_knbo3_400` at spacing 0.9 (62 Gaussians, 9000
points, four stored rows), with made-up numbers in them, built
with the engine's compiler and options and linked to the same
library. Milliseconds for one site:

| Piece of work | Loop over points, as now | As products |
|---------------|--------------------------|-------------|
| densities and gradients | 4.2 | 2.2 |
| the functional, `pbe` (two calls a point) | 5.9 | - |
| the functional, `wigner` | 2.2 | - |
| the running integrals | 1.0 | 1.5 |

Three things follow.

- **The running integrals are not faster as products; they are
  slower.** The loop over points is one the compiler already
  turns into fast code, and with 62 Gaussians the library has
  little to work with.
- **The products do not give the same bits.** They differ from
  the loop in the fifteenth figure, because the library adds in
  another order. Through the cycle that reaches the last printed
  figures, so the test "every reference run the same byte for
  byte" could not be used for this step.
- **The whole of this is a tenth of the stage.** Five sites cost
  about 55 ms; the stage "Make SCF Potential" on that run takes
  510 ms an iteration (DESIGN 41.13). Where the other nine
  tenths go has not been measured. One thing is known: the
  meshes of all sites (97 MB for that run) are read from the
  setup file twice in every iteration, once by `makeExchCorrPot`
  and once by `measureConvergence`.

So the products are NOT proposed for the running integrals (item
1 below). The whole-mesh call is still made, because it is the
contract of the library and because it is what makes the loop
single. For the densities the products would save about 2 ms a
site and would also change the last bits; that is left for a
step of its own, if it is ever wanted (item 2).

**For the programmer's ruling.** RULED 2026-12-30, all six as
proposed: "1. Yes, running sums as loops. 2. Fine to leave in
this step, but in the future we may change. 3. Agreed. 4. Agreed,
optional arguments are fine. 5. Agreed. 6. Agreed." Item 2 is
kept open in TODO R62.

1. **The running integrals stay loops over the points,** in the
   present order, and are not handed to the linear algebra
   library. This departs from what ARCHITECTURE 18.10 described
   under "Many points in one call"; on the measurement above it
   buys nothing and costs the strict test. Proposed. If ruled, a
   note goes into 18.10 beside the passage.
2. **`formMeshDensities` is left as it is** in this step. The
   products would halve its 4 ms a site and change last bits.
   Proposed: not now; recorded in TODO with the larger question
   of where the stage's time goes (item 5).
3. **The density arrays become one-dimensional** (40.3). It
   touches every line of `formMeshDensities` that names them.
   Proposed, because the alternative is to pass `(1, point)`
   arrays to a routine that takes `(point)` and rely on their
   storage being the same.
4. **Optional arguments at the one call** (40.2): the three
   gradient numbers, the two potentials, the three derivatives,
   each group whole or absent. The alternative is every argument
   always given, with callers holding arrays for results nothing
   reads (five more arrays in the engine) and arrays of zeros
   for gradients a functional never looks at. Proposed: optional.
   The spin difference is NOT made optional (40.12 item 2).
5. **A TODO entry for the time of the stage:** that nine tenths
   of "Make SCF Potential" is not the functional or its sums,
   that the meshes are read from the file twice an iteration,
   and that the division should be measured before anything in
   the stage is made faster.
6. **`atomRSCF` calls once for its whole radial grid** (40.5).
   The alternative is to leave its loop over points and have it
   call the module with arrays of one point, which keeps
   `evaluateXC` as it is and makes the choice at every point.
   Proposed: once for the grid.

### 40.14 What the Checks Found

Coded 2026-12-30 by PSEUDOCODE 67, in the order of its 67.8.
Everything named here is under `jobs/claude/one_call/`. The
engine was built in the kept trees of
`jobs/claude/makescfpot_step3/`, serial and with MPI, with no
error and no warning that names a file of this section. The
numbers are those of 40.10.

1. **Every functional through the chooser: passed.** The test
   program reaches a functional by `functionalIndex` and one call
   of `evaluateFunctional` for all its points, and the 39 tests
   that were in `test_xc_functionals.py` before this section pass
   through it unchanged.
2. **The helpers: passed.** Each of the five names with a capital
   letter is refused with nothing printed; each functional of the
   density takes two numbers and returns three; `pbe` takes five
   and returns six; Wigner, Ceperley-Alder, Hedin-Lundqvist and
   `pbe` give four different energies at one density. The test
   file gives 46 passed.
3. **The reference runs: all the same.** The 22 reference runs
   and the two helium runs (`runs_check3/`, summary in
   `rerun_check3.log`): the iteration file, the energy file and
   the potential file of each are its baseline's byte for byte,
   and the main output is the same but for dates and times. Three
   of them use MPI on two processes. `10_iron_150`, `11_iron_151`
   and `19_iron_150_mpi2` end with return code 1, as in every
   round before this one, with files that match.
4. **A row the engine cannot carry out: refused, each with its
   own message, before the integrals** (`runs_check4_name/`,
   `runs_check4_gga/`, `runs_check4_spin/`; the tables in
   `share_name/`, `share_gga/`, `share_spin/`). The messages:
   "XC_CODE 102 names the functional no-such-functional, which
   this program does not have."; "XC_CODE 200 has 0 in the column
   GGA, which does not agree with the functional pbe."; "XC_CODE
   100 asks for a spin polarized calculation, which the
   functional wigner is not coded for." Each is followed by the
   path of the table.
5. **A new row needs no change to the engine: passed.** With the
   row `hedin-lundqvist 999 1 0 0` added (`share_extra/`),
   `03_silicon_102` with code 999 (`runs_check5/`) has the three
   data files of the run with code 102 byte for byte, and a main
   output that differs in one line, the printed code.
6. **A spoiled copy fails check 3: it does.** With the cases of
   Wigner and Ceperley-Alder exchanged in a copy of the module
   (`spoiled/`, linked into `bin_spoiled/`), `01_silicon_100`
   gives -7.77609981 Hartree, which is the energy of
   `02_silicon_101`, and `02_silicon_101` gives -7.80415179,
   which is that of `01_silicon_100`. `03_silicon_102` is
   unchanged (`runs_check6_spoiled/`).
7. **`atomRSCF`: passed.** Every file that the tests of
   `test_atom_rscf.py` write was kept from the program before
   and after (`pytest_tmp/atom_before/`, `atom_after/`): 535
   files from 118 runs of the atom, with the Schroedinger, the
   scalar relativistic and the Dirac equations among them. 533
   are the same byte for byte. The two that differ are the output
   of the run that refuses `pbe`, whose message now lists
   `von-barth-hedin` among the names. A silicon atom with
   `von-barth-hedin` has the orbital energies of the atom with
   `hedin-lundqvist` exactly (largest difference 0.0), where
   Wigner's differ by 0.032 Hartree. `pbe` is refused by
   `atomRSCF` and by `evaluateXC`.
8. **The time of the stage: unchanged.** "Make SCF Potential" on
   `15b_knbo3_400`, mean over its 16 iterations, three runs of
   each engine taken in turn (`runs_time_before1/` to
   `runs_time_after3/`): 0.521, 0.517 and 0.522 s before; 0.518,
   0.519 and 0.522 s after. This is what 40.13 expected: the
   functional and its sums are a tenth of the stage (TODO R62).
9. **The full suite:** 2139 passed, 1 failed, 2 skipped, 1
   expected failure. The failure is
   `test_element_data.py::TestLJPairCoeffs::test_silicon_coeffs`,
   which fails with the installed data as well and has nothing to
   do with this section. `test_xc_code_selection.py` gained the
   test that every functional name in the table is a name the
   module has (67 passed). No line of the eleven source and test
   files of this section is over 80 characters.

**What the code is now.** `scfExchCorrPot.F90` names no
functional and no code number: `evaluateFunctionalOnMesh` is two
calls of `evaluateFunctional` and one loop over the points of a
mesh. `atomXC.f90` names only the reference functional it codes
itself. The one place that knows which functionals exist is
`O_XCFunctionals`, and the one place that ties a code number to
a functional is `xc_code.dat`.

**Which engine these checks used.** The engine of every check
above was built at 08:57 on 2026-12-30. The repair of BUG-037 in
`elecStat.f90` (DESIGN 43; commit `15d1dfa`), made by other work
in the same tree, reached the disk at 10:04 and is NOT in it; the
spoiled engine of check 6 was linked from the same objects. So
"before" and "after" differ by this section alone, which is what
the comparison needs. That repair changes the energies of quartz
and KNbO3, so the baselines of those runs in
`jobs/claude/r38_vbh/runs_check5/` and
`jobs/claude/pbe_form/runs_baseline/` no longer describe an
engine built from the present source.

**The baselines for the next piece of work** were therefore made
again the same day, with an engine built from commit `825c3a2`
(this section and the repair together; the file `BUILT_FROM`
beside them records it): all 24 runs, in
`jobs/claude/one_call/runs_baseline/`, with the summary in
`rerun_baseline.log`. Sixteen runs are the same as before byte
for byte (silicon, gold, iron, water, helium). Eight moved, all
with the iteration counts they had:

```
run                      energy before     energy now      change
05b_knbo3_100_depth0    -103.51851643    -103.51851978    -3.4e-6
06b_knbo3_100_depth1    -103.51851644    -103.51851980    -3.4e-6
07_knbo3_100            -103.51851635    -103.51851971    -3.4e-6
08_knbo3_300            -104.00046369    -104.00046714    -3.5e-6
18_knbo3_300_mpi2       -104.00046369    -104.00046714    -3.5e-6
15b_knbo3_400           -104.26382840    -104.26383196    -3.6e-6
15d_quartz_300          -108.59637674    -108.59597980    +4.0e-4
15c_quartz_400          -109.08184057    -109.08139815    +4.4e-4
```

(Hartree.) These are the sizes the repair's own record gives
(commit `15d1dfa`: quartz +4.0e-4, KNbO3 -3.4e-6, water and
silicon unchanged; DESIGN 43). The serial and the MPI run of
KNbO3 with code 300 still agree byte for byte in their energy
files.

**One thing noticed and not changed.** `setPotControlParameters`
holds the path of the table in 100 characters, as it did before
this section. A data directory with a longer path would be cut
short. The paths of these checks were 88 characters.
