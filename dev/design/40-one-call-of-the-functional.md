## 40. Dividing `makeSCFPot`, Step 7: the One Call of the Functional

*Drafted 2026-12-29 and ruled on by the programmer the same day
(40.11, with 40.12). Nothing here is coded and there is no
PSEUDOCODE for it yet. Parent: ARCHITECTURE 19.4 ("The functional
is chosen in one place") and 19.6 step 7; ARCHITECTURE 18.5 and
18.8, which waited for it. Part of TODO R43.*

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
whether the three numbers of the gradient are passed. The loop
and the accumulations are written six times.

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

The integer is one of five public constants of the module, or the
constant `functionalUnknown` (zero) for a word that is the name
of no functional there. The numbers themselves mean nothing
outside the module and are written nowhere; a caller compares
with the constants and never with a literal number.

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

**The one routine that evaluates:**

```
evaluateFunctional (index, totalRho, spinDiffRho, gradSize,
                    laplacian, gradDotGradOfSize,
                    exchCorrEnergy, potUp, potDown)
```

It is the contract of ARCHITECTURE 18.2 with the choice in front.
Every functional is called through the same argument list; a
functional of the density alone is simply not given the three
numbers of the gradient, and a caller that has none passes
zeros. Inside is one `select case` on the index, each case one
call of the routine that exists today. No formula is in it.

The five routines stay public. The test of a functional against
its paper calls the functional, and so do `pbeExchange` and
`pbeCorrelation`, which are parts and not functionals.

**An index that is none of the five** cannot reach this routine
from a program that asked `functionalIndex` and checked the
answer. If it does, the routine stops the program with a message
(item 3 of 40.11); the alternative is to return zeros, which is
what `evaluateXC` does today.

### 40.3 The Engine's Loop Is Written Once

`evaluateFunctionalOnMesh` becomes one loop in place of six.

```
for each point j of the site's mesh:
   if the functional uses the gradient:
      take g, L, q of the total and of the core density from
      rows 2 to 4 of exchCorrRho and exchCorrRhoCore
   else:
      they are zero

   evaluateFunctional (index, total density, spin difference,
                       g, L, q  ->  energy, potUp, potDown)
   evaluateFunctional (index, core density, 0,
                       core g, L, q  ->  core energy, unused, unused)

   add weight * potUp   * (every Gaussian at j) to potential(:,1)
   if spin polarized:
      add weight * potDown * (every Gaussian at j) to potential(:,2)
   add weight * energy      * (...) to energyTotal
   add weight * core energy * (...) to energyCore
```

Three things make the six branches one, and each is already true
of the code:

- **The spin difference.** `formMeshDensities` sets
  `exchCorrRhoSpin(1,j)` to zero at every point when the
  calculation is not spin polarized. The branches without spin
  pass a literal zero today; passing that array element is the
  same number.
- **The second potential.** `exchCorrIntegrals%potential` has one
  column without spin and two with. The loop adds to the second
  only when it exists.
- **The three numbers.** Rows 2 to 4 of the density arrays exist
  only when `GGA == 1`, so they are read only then.

The work array `currentExchCorrPot(4)`, whose four places mean
different things with and without spin, is replaced by five
scalars with names (`pointEnergy`, `pointPotUp`, `pointPotDown`,
`pointCoreEnergy`, and the two unused results that exist
already). The paragraph of the routine's comment that explains
which place holds what goes with the array.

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
   and whether the three numbers are formed; a row that said 0
   for `pbe` would hand it zeros in place of gradients, and one
   that said 1 for `wigner` would make and store nine rows that
   nothing reads;
3. the spin column is 2 and `functionalAllowsSpin` is false. The
   run would otherwise have two spin directions and one
   potential.

None of the twelve rows of the table fails any of these. They
are what makes the table safe to edit: after this step a new row
whose name the module knows needs no change to the engine, and a
row the engine cannot carry out is refused at the start, where
today it is accepted and then silently not done.

### 40.5 `atomRSCF`

`evaluateXC` keeps its argument list and its place, because it
does two things the module's routine does not: it offers the
reference functional of Vosko, Wilk and Nusair, which is not in
the module, and it adds the relativistic correction to exchange.
Its body changes:

- for the reference functional it calls its own routine, as now;
- for any other name it calls `evaluateFunctional` with a spin
  difference and three numbers of zero;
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
the input line, as now.

### 40.7 The Size of the Change

**No number changes.** The same routines are called with the
same arguments in the same order; only the path to them is
different. Every one of the 22 reference runs is expected to be
the same byte for byte, in the three data files and in the main
output. That is the acceptance test, and it is a strict one.

**The cost** is one more call and one `select case` on an integer
for each evaluation, two evaluations for each point. It is to be
measured and not assumed: the time of the stage "Make SCF
Potential" on KNbO3, as steps 3 and 6 measured it (DESIGN 37.12
item 8), before and after.

**The size in lines.** `scfExchCorrPot.F90` loses about 150 of its
784 lines. The module gains about 120, most of them comment.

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
- **`exchCorrRho`, `exchCorrRhoCore`** (rows 1, or 1 to 4) and
  **`exchCorrRhoSpin`** (row 1). Allocated by `makeExchCorrPot`,
  set for each site by `formMeshDensities`, read by
  `evaluateFunctionalOnMesh`. The spin difference is zero at
  every point when `spin == 1`.
- **`exchCorrIntegrals`.** Allocated and set to zero by
  `makeExchCorrPot`; `potential` is `(potDim, spin)`. Added to by
  `evaluateFunctionalOnMesh`, never reset there.
- **`radialWeight`, `exchRhoOp(:,j,1)`.** Read from the setup
  file for each site by `makeExchCorrPot` before the two helpers
  are called.
- **The rule for an internal routine** (DESIGN 32): it declares
  nothing but its own loop index variables. The five new scalars
  are therefore declared in `makeExchCorrPot`, where
  `currentExchCorrPot` is declared now.
- **`atomRSCF`.** `functionalName` is read by `atomInput.f90` and
  checked there with `isKnownFunctional`; `evaluateXC` is called
  for each radial point by `atomPotential.f90`, with the name.
  Whether the atomic program should also turn the name into an
  index once is a question for the PSEUDOCODE; its grid is a few
  thousand points and the cost is not felt.

**Not yet read, and to be read before the PSEUDOCODE is
written:** `atomXCTest.f90` (the atomic program's own test of
`evaluateXC`) and the tests of `src/tests/` that name
functionals, for what they assume about the list of names.

### 40.10 Checks

Each is a test that the code could fail.

1. **Every functional through the chooser equals the functional
   called directly,** exactly, over the range of density and at
   several spin fractions; `pbe` with gradients. In
   `src/tests/`, by way of the test program.
2. **The helpers.** `functionalIndex` of each of the five names
   is a different constant; of another word, and of a name with
   different capitals, it is `functionalUnknown`.
   `functionalUsesGradient` is true for `pbe` alone;
   `functionalAllowsSpin` for the two.
3. **The 22 reference runs,** byte for byte, against
   `jobs/claude/r38_vbh/runs_check5/` (19 runs) and
   `jobs/claude/r44_pbe/runs_check6/` (the three with `pbe`). A
   run that differs stops the work.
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
