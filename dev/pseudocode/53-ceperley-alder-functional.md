## 53. The Ceperley-Alder Functional in the Functional Module
## (DESIGN 29; ARCHITECTURE 18; TODO R42)

*Drafted 2026-12-23 for the programmer's review and revised the same
day after his rulings (DESIGN 29.10). Nothing here is coded, and no
file under `src/` is edited until it is agreed.*

### 53.1 What this codes

The correction of DESIGN 29: one routine, `ceperleyAlder`, in a new
module `O_XCFunctionals`; the two calls of it in `makeSCFPot`; the
removal of the three routines it replaces; the relativistic
correction to exchange of DESIGN 29.12 as a second routine of the
module, which the engine does not call; a test program; and the
tests of DESIGN 29.9, checks 1 to 4 and 9.

The seam inventory is DESIGN 29.8 and is not repeated. Nothing here
was modelled on another PSEUDOCODE section. The test program and its
test file follow the arrangement of `darwinTest.f90` and
`test_darwin.py`, which were read; what is taken from them is how a
test starts the program and reads its output, and none of their
arithmetic.

### 53.2 New file: `src/xcFunctionals.f90`

Module `O_XCFunctionals`. It uses `O_Kinds` and, from `O_Constants`,
`pi` and `smallThresh`. `implicit none`. Everything is private but
`ceperleyAlder`, `exchangeRelCorrection` and `exchangeUnpol`.

**The head comment** says what the module is for and states the
contract of ARCHITECTURE 18.2 in full, since it is the rule the next
functional to arrive must keep. It says that the other functionals
of the engine are still in `potentialUpdate.F90`.

**Module data: the constants of DESIGN 29.3, and nothing else.**
Fourteen named double-precision parameters, seven for each state of
the gas, declared as the table of 29.3 with a comment that gives the
source and says that they are in Hartree and why that matters
(29.2, in three lines):

```
gammaUnpol = -0.1423     gammaPol = -0.0843
beta1Unpol =  1.0529     beta1Pol =  1.3981
beta2Unpol =  0.3334     beta2Pol =  0.2611
logCoeffUnpol     =  0.0311    logCoeffPol     =  0.01555   (A)
constCoeffUnpol   = -0.0480    constCoeffPol   = -0.0269    (B)
rsLogCoeffUnpol   =  0.0020    rsLogCoeffPol   =  0.0007    (C)
rsCoeffUnpol      = -0.0116    rsCoeffPol      = -0.0048    (D)
```

**Routine `ceperleyAlder`** (public).

```
ceperleyAlder (totalRho, spinDiffRho, exchCorrEnergy, potUp, potDown)
   in:   totalRho, spinDiffRho          double
   out:  exchCorrEnergy, potUp, potDown double

   if totalRho < smallThresh:
      exchCorrEnergy = potUp = potDown = 0
      return

   oneThird   = 1 / 3
   fourThirds = 4 / 3

   # The density parameter r_s and the spin fraction zeta.
   densityParam = (3 / (4 pi totalRho)) ^ oneThird
   spinFraction = spinDiffRho / totalRho
   spinFraction = max(-1, min(1, spinFraction))

   # Exchange of the two states, energy for each electron.
   exchangeUnpol (totalRho, exchUnpol, exchPotUnpol)
   exchPol   = 2^oneThird  exchUnpol

   # Correlation of the two states: energy and potential.
   perdewZungerCorr (densityParam, the seven Unpol constants,
                     corrUnpol, corrPotUnpol)
   perdewZungerCorr (densityParam, the seven Pol constants,
                     corrPol, corrPotPol)

   # Exchange and correlation together, for each state.
   energyUnpol = exchUnpol + corrUnpol
   energyPol   = exchPol   + corrPol
   potUnpol    = exchPotUnpol          + corrPotUnpol
   potPol      = fourThirds exchPol   + corrPotPol

   # The weight between the states, f(zeta), and its slope.
   weightNorm  = 2^fourThirds - 2
   spinWeight  = ( (1 + spinFraction)^fourThirds
                 + (1 - spinFraction)^fourThirds - 2 ) / weightNorm
   spinWeightSlope = fourThirds ( (1 + spinFraction)^oneThird
                 - (1 - spinFraction)^oneThird ) / weightNorm

   exchCorrEnergy = energyUnpol + spinWeight (energyPol - energyUnpol)
   potBoth = potUnpol + spinWeight (potPol - potUnpol)
   potUp   = potBoth
           + (energyPol - energyUnpol) ( 1 - spinFraction) spinWeightSlope
   potDown = potBoth
           + (energyPol - energyUnpol) (-1 - spinFraction) spinWeightSlope
```

At a spin fraction of exactly zero the weight and its slope come out
as exactly zero from the expressions above (1^x is 1 without
rounding), so no separate branch is written for the unpolarized
case.

**Routine `perdewZungerCorr`** (private).

```
perdewZungerCorr (densityParam, gamma, beta1, beta2,
                  logCoeff, constCoeff, rsLogCoeff, rsCoeff,
                  corrEnergy, corrPot)
   if densityParam >= 1:
      rootParam   = sqrt(densityParam)
      denominator = 1 + beta1 rootParam + beta2 densityParam
      corrEnergy  = gamma / denominator
      corrPot     = corrEnergy
                    (1 + (7/6) beta1 rootParam + (4/3) beta2 densityParam)
                    / denominator
   else:
      logParam   = ln(densityParam)
      corrEnergy = logCoeff logParam + constCoeff
                   + rsLogCoeff densityParam logParam
                   + rsCoeff densityParam
      corrPot    = logCoeff logParam + (constCoeff - logCoeff / 3)
                   + (2/3) rsLogCoeff densityParam logParam
                   + (2 rsCoeff - rsLogCoeff) densityParam / 3
```

**Routine `exchangeUnpol`** (public). The exchange of the
unpolarized gas, written once because `ceperleyAlder` and
`exchangeRelCorrection` both need it, and every functional that
moves here later will. It is public for two callers outside the
module: the test program (53.5), and `atomRSCF`, for the functionals
it codes itself until they move (PSEUDOCODE 54.5).

```
exchangeUnpol (totalRho, exchEnergy, exchPot)
   exchEnergy = -(3/4) (3 / pi)^(1/3)  totalRho^(1/3)
   exchPot    = (4/3) exchEnergy
```

**Routine `exchangeRelCorrection`** (public; DESIGN 29.12).

```
exchangeRelCorrection (totalRho, lightSpeed, addedEnergy, addedPot)
   in:   totalRho, lightSpeed     double
   out:  addedEnergy, addedPot    double

   if totalRho < smallThresh:
      addedEnergy = addedPot = 0
      return

   # The speed of the fastest electrons of the gas, in units of the
   #   speed of light, as it would be without relativity.
   fermiSpeedRatio = (3 pi^2 totalRho)^(1/3) / lightSpeed    # beta

   if fermiSpeedRatio < 1e-4:
      energyFactor = 1 - (2/3) fermiSpeedRatio^2
      potFactor    = 1 - fermiSpeedRatio^2
   else:
      rootTerm = sqrt(1 + fermiSpeedRatio^2)                 # eta
      logTerm  = ln(fermiSpeedRatio + rootTerm)              # xi
      energyFactor = 1 - (3/2) ( (fermiSpeedRatio rootTerm - logTerm)
                                 / fermiSpeedRatio^2 )^2
      potFactor    = -1/2 + (3/2) logTerm / (fermiSpeedRatio rootTerm)

   exchangeUnpol (totalRho, exchEnergy, exchPot)
   addedEnergy = exchEnergy (energyFactor - 1)
   addedPot    = exchPot    (potFactor - 1)
```

Its comment says what the correction is, in the words of DESIGN
29.12; that the caller adds the two results to what a functional
returned; that it is for a density with no spin difference; that the
engine does not call it and `atomRSCF` does; and why the speed of
light is an argument.

Every literal number in these routines carries `_double`, and 7/6,
4/3, 2/3 and 1/3 are written as divisions of double-precision
numbers. The comments of the routines give the formulas of DESIGN
29.3 in the protected `!!` form, say what each of the two states is,
and say in words why the potential has the extra term in the slope
of the weight.

### 53.3 Changed: `src/imago/potentialUpdate.F90`

**In `makeSCFPot`, one `use` line is added** beside the others at
the head of the routine:

```
use O_XCFunctionals, only: ceperleyAlder
```

**The branch for codes 101 and 301** becomes, inside its loop over
the points j of the site:

```
ceperleyAlder (exchCorrRho(1,j), 0,
               currentExchCorrPot(2), currentExchCorrPot(1),
               unusedPotDown)
ceperleyAlder (exchCorrRhoCore(1,j), 0,
               currentExchCorrPot(3), unusedPotUp, unusedPotDown)
```

followed by the accumulation over k = 1 to 3 that is there today,
unchanged. `currentExchCorrPot(1)` is the potential, (2) the energy
at the total density and (3) the energy at the core density, as
before. `unusedPotUp` and `unusedPotDown` are two new local
double-precision scalars of `makeSCFPot` that receive the potentials
nothing reads: the energy of the core density is wanted and its
potential is not. They are two and not one because Fortran does not
allow one variable to be given to a routine in two places where the
routine assigns to both.

**The branch for codes 150 and 350** becomes:

```
ceperleyAlder (exchCorrRho(1,j), exchCorrRhoSpin(1,j),
               currentExchCorrPot(3), currentExchCorrPot(1),
               currentExchCorrPot(2))
ceperleyAlder (exchCorrRhoCore(1,j), 0,
               currentExchCorrPot(4), unusedPotUp, unusedPotDown)
```

followed by the accumulation over k = 1 to 4 that is there today,
unchanged. The commented-out `write (20,*)` lines of that branch are
kept where they are.

**A comment at each branch** says that the core density is given a
spin difference of zero because the core electrons are taken to have
none, which is what the old polarized routine said at its own core
branch ("zeta = 0 so f(zeta) = 0").

**Deleted:** `ceperleyAlderXC`, `ceperleyAlderXCEnergy` and
`ceperleyAlderSP`, whole. Their comments that carry information are
the names of the constants ("A sub P (Paramagnetic)", ...) and the
note on the natural logarithm; both are carried into the comments of
`xcFunctionals.f90`, with the old letters P and F explained against
the new words as DESIGN 29.3 does. No other routine of the file is
touched.

**The list of codes in the comment above the branches** (100 =
Wigner LDA, ...) is unchanged.

### 53.4 The build

- `src/imago/real/CMakeLists.txt` and
  `src/imago/complex/CMakeLists.txt`: `../../xcFunctionals.f90` is
  added to the source list of the engine, on the first line of the
  list after `../../constants.f90`, so that it is compiled before
  `../potentialUpdate.F90`.
- `src/imago/auxiliary/CMakeLists.txt`: a new program

  ```
  add_executable(xcFunctionalTest ../../kinds.f90 ../../constants.f90
     ../../xcFunctionals.f90 xcFunctionalTest.f90)
  ```

  with a comment in the manner of the one above `darwinTest`. Its
  name is added to the `foreach` that gives each program its own
  module directory, and to the `install` line.

Before coding, the `complex` list is read to confirm that it has the
same form as the `real` one; only the `real` one was read for this
section.

### 53.5 New file: `src/imago/auxiliary/xcFunctionalTest.f90`

*Amended by PSEUDOCODE 55.5 and 55.6 (2026-12-25, not yet coded):
the program accepts `wigner` and `hedin-lundqvist` as well, and the
test file of 53.6 gains their tests and refuses a different word in
its test 6.*

*Amended by PSEUDOCODE 64.5 and 64.6 (2026-12-27, coded that day):
the program accepts `von-barth-hedin` as well, and the test file of
53.6 gains its tests.*

*Amended by PSEUDOCODE 65.5 and 65.6 (2026-12-27, coded that day):
the program gains a third form of input, for the functional of the
gradient (`pbe`, `pbe-exchange`, `pbe-correlation`), and the test
file of 53.6 gains its tests.*

A program that judges nothing. It reads from standard input, list
directed:

```
functionalName          one word; only "ceperley-alder" is accepted
numPoints
totalRho  spinDiffRho   numPoints lines
```

and writes to standard output one line for each point, with
seventeen significant figures:

```
exchCorrEnergy  potUp  potDown
```

A second form of input exercises the correction to exchange:

```
exchange-correction     this word in place of a functional's name
lightSpeed
numPoints
totalRho                numPoints lines
```

for which each line of output is

```
addedEnergy  addedPot  exchEnergy  exchPot
```

The last two are the uncorrected exchange of the unpolarized gas at
the point, from `exchangeUnpol`, printed so that a test can form the
two factors by division without coding the exchange itself.

Any other first word stops the program with a message that names
the word it was given and a non-zero status. The name is in the
input so that the program does not have to change its input form
when a second functional enters the module.

The test program of `atomRSCF` (PSEUDOCODE 54.14) takes this first
form of input unchanged for the functionals that program codes
itself, so that their tests come here with them when they move.

### 53.6 New file: `src/tests/test_xc_functionals.py`

Marked `unit`. It starts `xcFunctionalTest` as `test_darwin.py`
starts `darwinTest`: the program's name is a constant of the module,
the argument list is a list, `shell=False` is written out, and the
points are written to a file that is passed as standard input
(ARCHITECTURE 13). A helper turns a list of (r_s, zeta) pairs into
densities, runs the program once, and returns the three columns.

The tests, by the check of DESIGN 29.9 that each one is:

1. `test_potential_is_derivative_of_energy` (check 1). For r_s at
   forty values spaced evenly in the logarithm from 0.01 to 100,
   leaving out any within 2% of 1, and for zeta of 0, 0.3, -0.3, 0.9
   and -0.9: with step = 10^-5 rho, the centred difference of
   rho e_xc under (rho + step, s + step) and (rho - step, s - step)
   against v_up, and under (rho + step, s - step) and
   (rho - step, s + step) against v_down. Agreement to 10^-7 of the
   size of the potential.
2. `test_ranges_join` (check 2). At r_s = 1 - 10^-9 and 1 + 10^-9,
   for zeta = 0 and zeta = 1: the energy and both potentials agree
   to 10^-4 Hartree, except the spin-down potential at zeta = 1,
   which is allowed 3 x 10^-4 for the reason DESIGN 29.9 check 2
   gives (corrected 2026-12-23 when the test first ran).
3. `test_spin_symmetry` (check 3). For the points of test 1,
   reversing the sign of s exchanges the two potentials and leaves
   the energy, to 10^-14 of their size; at s = 0 the two potentials
   are equal exactly.
4. `test_against_second_coding` (check 4). The formulas of DESIGN
   29.3 written out in the test file, for zeta = 0 and zeta = 1 only,
   against the program over the r_s values of test 1 with r_s = 0.5,
   1 and 2 added. Agreement to 10^-13 of the size.
5. `test_density_below_threshold_is_zero`. rho = 10^-9 returns three
   zeros.
6. `test_unknown_functional_is_refused`. The name `wigner` gives a
   non-zero status and a message that contains the word.

7. `test_exchange_correction_limits` (check 9). With
   c = 137.035999084 and the r_s values of test 1 with 0.001 added,
   the two factors formed as 1 + addedEnergy / exchEnergy and
   1 + addedPot / exchPot: both within 10^-7 of 1 at r_s = 100; both
   between -1/2 and 1 everywhere; each smaller at each higher
   density; 0.36934 and 0.20846 at r_s = 0.01, to 10^-5.
8. `test_exchange_correction_branches_meet` (check 9). With the
   density held at 1 and the speed of light chosen as
   (3 pi^2)^(1/3) / beta, at beta just below and just above 10^-4:
   both factors agree to 10^-11. *Corrected 2026-12-23 while the
   test was coded:* beta is set through the speed of light and not
   through the density, because the density that gives 10^-4 with
   c = 1 is 3 x 10^-14, below `smallThresh`, where the routine
   returns zeros.
9. `test_exchange_correction_potential_is_derivative` (check 9).
   The centred difference of rho times addedEnergy, with a step of
   10^-5 rho, against addedPot, over the r_s values of test 7, to
   10^-7 of the size of the exchange potential.

The tolerances of tests 1, 3 and 9 are first estimates. If a correct
routine misses one, the tolerance is examined and changed with the
reason written beside it; it is not loosened to make a failure pass.

### 53.7 Order of work, and checks

1. `xcFunctionals.f90`, the test program, the build lines of the
   test program, and the test file. Build in a tree of its own with
   an overlay `bin` under `jobs/claude/r42/`, not in the build tree
   the installed engine links into. Tests 1 to 9.
2. **Before the engine is changed:** DESIGN 29.9 check 8, the old
   routines against the new one, with a copy of the three old
   routines in a program under `jobs/claude/r42/`. The result is
   written into DESIGN 29.9. Any difference that 29.9 does not
   predict stops the work until it is understood.
3. **Still before the engine is changed:** the "before" half of
   check 7. Cubic KNbO3 with codes 101 and 150 on the installed
   engine, in `jobs/claude/r42/`, from the deck of R10 copied
   there.
4. The edits of 53.3 and the engine's build lines of 53.4. Build in
   the same separate tree.
5. The full test suite.
6. Checks 6 and 7 of DESIGN 29.9 with the overlay `bin`.
7. The module map and the other sections named in ARCHITECTURE
   18.7; TODO R42 and, by the result of check 6, R10.
8. Install only on the programmer's word.

### 53.8 Found while reading, and not opened here

- The call of `pbe96` for the core density in `makeSCFPot` passes
  `exchCorrRho(10,j)` as its last density argument where the nine
  before it are `exchCorrRhoCore(1..9,j)`. It reads as a slip. TODO
  R44.
- In the same part of `makeSCFPot`, several of the second
  derivatives of the density that are formed for `pbe` (`SXY`,
  `SXZ`, `SYZ` and the first term of `SXX`, `SYY`, `SZZ`) are sums
  of the operator alone, with no density coefficient. Noticed in
  passing and not examined; it may be correct for a reason that was
  not looked for. TODO R44.
- Where the spin difference exceeds the total density, `makeSCFPot`
  sets it to one tenth of the total (DESIGN 29.8). Not examined.
- `pbe96` begins by forming a radius as (3/4) pi rho to the power
  one third, where 3 / (4 pi rho) would be expected. Whether the
  value is used was not looked at. TODO R44.