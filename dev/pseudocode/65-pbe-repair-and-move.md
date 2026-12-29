## 65. `pbe` Repaired and Moved to the Functional Module
## (DESIGN 39; ARCHITECTURE 18.2, 18.9; TODO R44, R38)

*Drafted 2026-12-27 on the programmer's rulings of DESIGN 39.11,
and accepted by him the same day with the two rulings of 65.8.
Coded from 2026-12-27 to 2026-12-29, steps 1 to 11 of 65.7; the
results of the checks are in DESIGN 39.10. Step 12, installing,
waits for him. Three things came out differently from what is
written below, none of them in the engine: the derivative test
uses 15,001 radial points (65.6); the script of step 5 needed its
leading step error removed before it could judge six figures; and
a ninth check, silicon with no frozen core, was added (DESIGN
39.10).*

### 65.1 What this codes

The repair and move of DESIGN 39: the functional of Perdew, Burke
and Ernzerhof written into `O_XCFunctionals` from the papers; the
stored rows of the mesh operator made plain sums; the derivatives
of the density formed correctly and reduced to three numbers; the
engine's branch for codes 200 and 400 calling the module; and the
removal of `pbe96` and `GCOR2`, after which `scfExchCorrPot.F90`
holds no functional.

The seam inventory is DESIGN 39.9 and is not repeated. Two things
were added to it by reading on 2026-12-27, and both are settled:

- **The index of a coefficient is the index of its exponent.**
  `potAlphas` is filled in `potential.f90` at `j +
  potTypes(i)%cumulAlphaSum`. The charge coefficients are placed
  by the same `cumulAlphaSum` (`coreCharge.f90`), and row 1 of
  `exchRhoOp` is multiplied by them index for index today. So
  `potAlphas(i)` is the exponent of the Gaussian whose values
  `exchRhoOp(i,:,:)` holds. Check 3 of DESIGN 39.10 tests it all
  the same.
- **The positions of the mesh points are known to the setup stage
  only.** The cycle reads `exchRhoOp` and the weights and never the
  coordinates of a point. The print that check 3 needs therefore
  has a part in each stage (65.7 step 5).

**What this section is modelled on, and the check of each model.**

- The routines of the module follow the form of `vonBarthHedin`
  and `hedinLundqvistCorr` (PSEUDOCODE 64.2), which were written
  and tested on 2026-12-27 and are as that section says.
- The engine's new branch is modelled on the branch for codes 101
  and 301 of `evaluateFunctionalOnMesh`, read against the source
  the same day: two calls, then three accumulations.
- The formulas of the potential are those of DESIGN 39.2, which
  were tested as derivatives of the energy before this section was
  written. They are not modelled on `pbe96`.

**One refinement of DESIGN 39.4, put to the programmer in 65.8.**
DESIGN 39.4 has one public routine, `pbe`, with the exchange and
the correlation "in two clearly separated parts". Here the two
parts are two public routines, `pbeExchange` and `pbeCorrelation`,
and `pbe` adds them. The reason is check 2(b) of DESIGN 39.10: the
published exchange energy of the hydrogen atom can only be
compared with an exchange that can be called alone.

This section amends PSEUDOCODE 53.5 and 53.6 (the test program and
the test file of the module) and 63.8 (the functionals kept in
`scfExchCorrPot.F90`). Each carries a note that points here.

### 65.2 Changed: `src/xcFunctionals.f90`

**The head comment.**

- "WHAT A FUNCTIONAL IS" gains a paragraph: a functional of the
  gradient uses, besides the density at a point, how fast the
  density changes there, and what that buys (the uniform gas is
  still the starting point; the gradient corrects for the fact
  that the density of an atom or a solid is not uniform).
- "THE CONTRACT" gains: a functional of the gradient takes three
  more numbers in, after the two densities, and they are named
  and defined there as in ARCHITECTURE 18.2.
- "The subroutine keeps nothing and reads nothing ... writes no
  message" gains the one exception: `pbe`, given a spin difference
  that is not zero, stops the program with a message, because it
  has no formula for that case and a silent answer would be wrong
  (DESIGN 39.11 item 2).
- "WHAT IS HERE" names five functionals; "WHAT IS NOT HERE YET"
  is removed, since nothing is left outside.
- The first line's list of sections gains DESIGN 39 and
  PSEUDOCODE 65.2.

**The public names** gain `pbe`, `pbeExchange` and
`pbeCorrelation`.

**Module data gains named constants,** double precision, each with
its source in the comment (Perdew, Burke and Ernzerhof 1996 for
the first two; Perdew and Wang 1992, table I, the column for equal
spin populations, for the rest):

```
pbeKappa          = 0.804
pbeBeta           = 0.0667245506031492
perdewWangStrength = 0.0310907
perdewWangAlpha1  = 0.21370
perdewWangBeta1   = 7.5957
perdewWangBeta2   = 3.5876
perdewWangBeta3   = 1.6382
perdewWangBeta4   = 0.49294
```

Two more are not typed, because each is defined by a formula, and
are computed where they are used: gamma = (1 - ln 2) / pi^2 and
mu = beta pi^2 / 3. `perdewWangStrength` is Perdew and Wang's A,
which they print as 0.031091 and which is gamma rounded; it is
typed to the seven figures of DESIGN 39.2, and the comment says
that it and gamma are the same quantity held to different lengths
(they differ by 3 parts in ten million).

**Routine `perdewWangCorr`** (private). The correlation energy for
each electron of the uniform gas with equal spin populations
(Perdew and Wang, equation 10) and its derivative with respect to
r_s (their equations A5 to A8).

```
perdewWangCorr (densityParam, corrEnergy, corrEnergySlope)
   strength  = perdewWangStrength                         # A
   rootParam = sqrt(densityParam)
   prefactor = -2 strength (1 + perdewWangAlpha1 densityParam)
   series    = 2 strength
               * (perdewWangBeta1 rootParam
                  + perdewWangBeta2 densityParam
                  + perdewWangBeta3 densityParam rootParam
                  + perdewWangBeta4 densityParam^2)
   logTerm   = ln(1 + 1 / series)
   corrEnergy = prefactor * logTerm
   seriesSlope = strength
                 * (perdewWangBeta1 / rootParam
                    + 2 perdewWangBeta2
                    + 3 perdewWangBeta3 rootParam
                    + 4 perdewWangBeta4 densityParam)
   corrEnergySlope = -2 strength perdewWangAlpha1 logTerm
                     - prefactor seriesSlope
                       / (series (1 + series))
```

**Routine `pbeExchange`** (public). Equations 10 and 14 of the
paper, and the potential of DESIGN 39.2.

```
pbeExchange (totalRho, gradSize, laplacian, gradDotGradOfSize,
             exchEnergy, exchPot)
   if totalRho < smallThresh:
      exchEnergy = exchPot = 0;  return
   fermiWave = (3 pi^2 totalRho)^(1/3)                    # k_F
   pbeMu     = pbeBeta pi^2 / 3
   # The gradient, and the two second-derivative numbers, each
   #   made dimensionless with the Fermi wave number.
   scaledGrad    = gradSize / (2 fermiWave totalRho)      # s
   scaledMixed   = gradDotGradOfSize
                   / (totalRho^2 (2 fermiWave)^3)         # u
   scaledLaplace = laplacian
                   / (totalRho (2 fermiWave)^2)           # w
   # The enhancement of exchange over the uniform gas, F(s), and
   #   the two derivatives the potential needs.
   denominator   = 1 + pbeMu scaledGrad^2 / pbeKappa
   enhancement   = 1 + pbeKappa - pbeKappa / denominator  # F
   enhanceSlope  = 2 pbeMu / denominator^2                # F1
   enhanceCurve  = -4 (pbeMu / pbeKappa) scaledGrad
                   enhanceSlope / denominator             # F2
   exchUniform   = -3 fermiWave / (4 pi)
   exchEnergy = exchUniform * enhancement
   exchPot    = exchUniform
                * ((4/3) enhancement
                   - (scaledMixed - (4/3) scaledGrad^3)
                     * enhanceCurve
                   - scaledLaplace * enhanceSlope)
```

**Routine `pbeCorrelation`** (public). Equations 3, 7 and 8 of the
paper, and the potential of DESIGN 39.2.

```
pbeCorrelation (totalRho, gradSize, laplacian, gradDotGradOfSize,
                corrEnergy, corrPot)
   if totalRho < smallThresh:
      corrEnergy = corrPot = 0;  return
   fermiWave    = (3 pi^2 totalRho)^(1/3)                 # k_F
   densityParam = (3 / (4 pi totalRho))^(1/3)             # r_s
   screenWave   = sqrt(4 fermiWave / pi)                  # k_s
   pbeGamma     = (1 - ln 2) / pi^2
   ratio        = pbeBeta / pbeGamma
   scaledGrad    = gradSize / (2 screenWave totalRho)     # t
   scaledMixed   = gradDotGradOfSize
                   / (totalRho^2 (2 screenWave)^3)        # u_c
   scaledLaplace = laplacian
                   / (totalRho (2 screenWave)^2)          # w_c
   gradSquared   = scaledGrad^2

   perdewWangCorr (densityParam, uniformEnergy, uniformSlope)

   # A of equation 8, and the two polynomials of equation 7.
   strengthA = ratio / (exp(-uniformEnergy / pbeGamma) - 1)
   numerPoly = 1 + strengthA gradSquared
   denomPoly = 1 + strengthA gradSquared
               + strengthA^2 gradSquared^2
   gradEnergy = pbeGamma
                * ln(1 + ratio numerPoly gradSquared / denomPoly)  # H
   corrEnergy = uniformEnergy + gradEnergy

   # How H changes with A, and A with the uniform-gas energy.
   slopeAOfEnergy = strengthA^2 (ratio / strengthA + 1) / pbeBeta
   commonDenom = denomPoly^2 + ratio numerPoly denomPoly gradSquared
   onePlusTwo  = 1 + 2 strengthA gradSquared
   gradEnergyByA = -pbeBeta strengthA gradSquared^3
                   * (2 + strengthA gradSquared) / commonDenom
   gradEnergyByAT = 2 pbeBeta gradSquared^2
                    * ((numerPoly denomPoly
                        (2 ratio - 6 strengthA)
                        - ratio (denomPoly onePlusTwo
                                 + numerPoly onePlusTwo^2))
                       / commonDenom) / commonDenom
   # H1 = (1/t) dH/dt and H2 = dH1/dt.
   gradEnergySlope = 2 pbeBeta onePlusTwo / commonDenom
   gradEnergyCurve = 4 pbeBeta scaledGrad
                     * (2 strengthA / commonDenom
                        - (onePlusTwo
                           (2 strengthA denomPoly onePlusTwo
                            + ratio (numerPoly denomPoly
                                     + strengthA gradSquared
                                       (numerPoly onePlusTwo
                                        + denomPoly)))
                           / commonDenom) / commonDenom)

   corrPot = uniformEnergy - densityParam uniformSlope / 3
             + gradEnergy
             - (densityParam / 3) gradEnergyByA
               slopeAOfEnergy uniformSlope
             + (densityParam / 3) gradSquared gradEnergyByAT
               slopeAOfEnergy uniformSlope
             + gradSquared gradEnergySlope / 6
             + 7 gradSquared scaledGrad gradEnergyCurve / 6
             - scaledMixed gradEnergyCurve
             - scaledLaplace gradEnergySlope
```

These statements are the transcription that DESIGN 39.2 tested,
with names in place of letters. The comment of each routine gives
the equations it codes with the paper's numbers, says in words
what each group of terms of the potential is (the uniform gas; the
change of H with the density at fixed gradient; the terms that
come from the gradient changing in space), and says that nothing
here divides by the gradient.

**Routine `pbe`** (public). The contract of ARCHITECTURE 18.2.

```
pbe (totalRho, spinDiffRho, gradSize, laplacian,
     gradDotGradOfSize, exchCorrEnergy, potUp, potDown)
   if spinDiffRho /= 0:
      stop, with a message that names the routine, says that this
      functional is coded for equal spin populations only, and
      prints the spin difference it was given
   pbeExchange    (totalRho, gradSize, laplacian,
                   gradDotGradOfSize, exchEnergy, exchPot)
   pbeCorrelation (totalRho, gradSize, laplacian,
                   gradDotGradOfSize, corrEnergy, corrPot)
   exchCorrEnergy = exchEnergy + corrEnergy
   potUp   = exchPot + corrPot
   potDown = potUp
```

Below the threshold both parts return zeros, so `pbe` does. The
test of the spin difference comes first, so that a wrong call is
refused whatever the density.

### 65.3 Changed: `src/imago/exchCorr.f90`

In `makeECMeshAndOverlap`, inside the loop over the exponents n,
the nine accumulations for `GGA == 1` become plain sums:

```
gaussValue = exp(-currentAlphaMagnitude)
exchRhoOp(index,k,1)  += gaussValue
exchRhoOp(index,k,2)  += xdistance  * gaussValue
exchRhoOp(index,k,3)  += ydistance  * gaussValue
exchRhoOp(index,k,4)  += zdistance  * gaussValue
exchRhoOp(index,k,5)  += xxdistance * gaussValue
exchRhoOp(index,k,6)  += xydistance * gaussValue
exchRhoOp(index,k,7)  += xzdistance * gaussValue
exchRhoOp(index,k,8)  += yydistance * gaussValue
exchRhoOp(index,k,9)  += yzdistance * gaussValue
exchRhoOp(index,k,10) += zzdistance * gaussValue
```

with `index` the `currentPotAlphaIndex` of the source. `gaussValue`
is a new local of the routine. The branch for `GGA == 0` keeps its
one line. The comment above the block says what each row holds (a
sum, over the sites of the type and their periodic images, of the
Gaussian times a product of components of the vector from the
site to the point), that no exponent is in the rows, and that the
exponents are applied in `formMeshDensities` of
`scfExchCorrPot.F90`, with the three formulas of DESIGN 39.3.

Nothing else in the file changes.

### 65.4 Changed: `src/imago/scfExchCorrPot.F90`

**In `makeExchCorrPot`.**

- `potAlphas` joins the names taken from `O_Potential`; `pbe`
  joins those taken from `O_XCFunctionals`.
- A new variable `numDensityValues`: the number of values held
  for each density at each mesh point, 1 (the density) or 4 (the
  density and the three numbers) when `GGA == 1`. `numOpValues`
  keeps its meaning, the rows of `exchRhoOp` (1 or 10).
- `exchCorrRho` and `exchCorrRhoCore` are allocated
  `(numDensityValues, maxNumRayPoints)`. `exchCorrRhoSpin` is
  allocated `(1, maxNumRayPoints)` whatever `spin` is.
- `SXS`, `SYS` and `SZS` leave the declarations, and the comment
  of the eighteen that remain says they are the three first and
  six second derivatives of the total and of the core density.

**`formMeshDensities`.** The forming of the three densities is
unchanged. For `GGA == 1`, at each point j, in place of everything
from the first `SX =` to the end of the loop body:

```
# First derivatives of the total density (DESIGN 39.3).
SX = -2 sum_i potAlphas(i) charges%total(i) exchRhoOp(i,j,2)
SY, SZ: the same with rows 3 and 4
# Second derivatives.
SXX = sum_i charges%total(i)
            (4 potAlphas(i)^2 exchRhoOp(i,j,5)
             - 2 potAlphas(i) exchRhoOp(i,j,1))
SYY, SZZ: the same with rows 8 and 10
SXY = sum_i charges%total(i) 4 potAlphas(i)^2 exchRhoOp(i,j,6)
SXZ, SYZ: the same with rows 7 and 9

# The three numbers.
exchCorrRho(2,j) = sqrt(SX^2 + SY^2 + SZ^2)
exchCorrRho(3,j) = SXX + SYY + SZZ
if exchCorrRho(2,j) > 0:
   exchCorrRho(4,j) =
      (SX (SXX SX + SXY SY + SXZ SZ)
       + SY (SXY SX + SYY SY + SYZ SZ)
       + SZ (SXZ SX + SYZ SY + SZZ SZ)) / exchCorrRho(2,j)
else:
   exchCorrRho(4,j) = 0

# The same for the core density, with charges%core, the sums
#   SXC to SZZC, and exchCorrRhoCore(2:4,j).
```

Sums run over i = 1 to `potDim`. No derivative is forced to a
least value. The routine's comment gains the three formulas of
DESIGN 39.3, what the three numbers are and why they are enough
(they do not depend on how the axes are chosen, ARCHITECTURE
18.2), and why the third is zero where the gradient is zero. Its
"Sets" list names rows 2 to 4.

**`evaluateFunctionalOnMesh`, the branch for codes 200 and 400,**
inside its loop over the points j:

```
pbe (exchCorrRho(1,j), 0, exchCorrRho(2,j), exchCorrRho(3,j),
     exchCorrRho(4,j),
     currentExchCorrPot(2), currentExchCorrPot(1), unusedPotDown)
pbe (exchCorrRhoCore(1,j), 0, exchCorrRhoCore(2,j),
     exchCorrRhoCore(3,j), exchCorrRhoCore(4,j),
     currentExchCorrPot(3), unusedPotUp, unusedPotDown)
```

followed by three accumulations in the form of the branch for
codes 101 and 301 (potential from place 1, energy at the total
density from place 2, energy at the core density from place 3).
Today the branch accumulates the core energy from place 4; that
changes with the call. The branch gains the comment the others
have, and says that the core density is given its own three
numbers.

**Deleted, whole:** `pbe96`, `GCOR2`, and the note "THE FUNCTIONAL
THAT IS KEPT IN THIS FILE". The head comment of the module says
that it holds the step and no functional, and its list loses the
entry for `pbe96`.

### 65.5 Changed: the test program

**`src/imago/auxiliary/xcFunctionalTest.f90`.** A third form of
input, for the functional of the gradient. The first word is
`pbe`, `pbe-exchange` or `pbe-correlation`.

```
word
numPoints
totalRho  spinDiffRho  gradSize  laplacian  gradDotGradOfSize
                                             numPoints lines
```

Output, one line for each point: for `pbe`, exchCorrEnergy, potUp,
potDown; for the other two, the energy and the potential of that
part (the spin difference on the line is read and not used). The
head comment describes the form and the three numbers.

### 65.6 Changed: the test file

**`src/tests/test_xc_functionals.py`.** A new block, "The
functional of Perdew, Burke and Ernzerhof", with a helper
`run_gradient_functional (program, directory, word, total_rho,
grad_size, laplacian, grad_dot, spin_diff_rho=0)` in the form of
`run_functional`, and:

- A second coding in the test file of the ENERGIES only
  (equations 3, 7, 8, 10 and 14 and Perdew and Wang's equation
  10), from the papers' letters, for the two tests that follow.
- `test_pbe_zero_gradient_is_the_uniform_gas`: at r_s of 0.5, 1,
  2, 4 and 6 with the three numbers zero, `pbe-exchange` returns
  -3 k_F / (4 pi) and (4/3) of it, and `pbe-correlation` returns
  the second coding's uniform-gas energy, to 1e-13; and at r_s =
  2 the correlation energy is -0.0448 to four places, the value
  of Perdew and Wang's fit (DESIGN 39.1).
- `test_pbe_energy_against_second_coding`: the forty values of
  r_s, each with s of 0.1, 0.5, 1, 3 and 10, to 1e-12.
- `test_pbe_potential_is_derivative_of_energy` (check 1). A
  spherical density of three Gaussians (coefficients 2.0, 0.5,
  0.05; exponents 3.0, 0.6, 0.12) on a radial grid from 1e-4 to
  12 Bohr. At each radius the density and the three numbers are
  formed from the Gaussians analytically (gradient size |rho'|;
  Laplacian rho'' + 2 rho'/r; third number |rho'| rho''). The
  energy is the sum over the grid of 4 pi r^2 rho e. A Gaussian
  of exponent 1.5, and then one of 0.3, is added with coefficient
  +1e-5 and -1e-5; the change of the energy divided by 2e-5 is
  compared with the sum of 4 pi r^2 v times that Gaussian. For
  `pbe-exchange`, `pbe-correlation` and `pbe`, to 1e-7 of the
  value. (With 240,001 points the transcription agrees to 1e-9;
  the number of points is the smallest that keeps 1e-7 with room,
  found when the test is first run.)
- `test_pbe_hydrogen_exchange_energy` (check 2b): the density
  2 exp(-2r) / pi, which is twice the hydrogen atom's, with its
  analytic three numbers, on a radial grid; half the integral of
  rho e from `pbe-exchange` is -0.3059 to four places.
- `test_pbe_exchange_enhancement_is_bounded` (check 2c): at s
  from 0 to 100 the exchange energy over -3 k_F / (4 pi) lies
  between 1 and 1.804.
- `test_pbe_density_below_threshold_is_zero`: all three words.
- `test_pbe_refuses_a_spin_difference`: `pbe` with a spin
  difference of 0.1 rho ends with a status that is not zero and a
  message that names the spin difference; with zero it runs.
- `test_pbe_is_the_sum_of_its_parts`: at ten points, exactly.

The docstring of the file names the five functionals and says
what a functional of the gradient takes.

### 65.7 Order of work, and checks

The checks are DESIGN 39.10, by number. Everything is under
`jobs/claude/r44_pbe/`. Builds are incremental, in the kept trees
`jobs/claude/makescfpot_step3/cmake_build` (serial) and
`cmake_build_mpi`, each with `FC` set to its own compiler, to
overlay `bin` directories there. The data directory is the overlay
`jobs/claude/r38_vbh/share`, which holds the table of twelve rows.
The baseline for a reference run is the same run in
`jobs/claude/r38_vbh/runs_check5/`.

1. `xcFunctionals.f90` (65.2), `xcFunctionalTest.f90` (65.5),
   `test_xc_functionals.py` (65.6). Build the test program and
   the atomic programs; the tests of the module (checks 1 and 2)
   and of `atomRSCF`.
2. A scratch copy of the module with one term of the correlation
   potential removed, built by hand under `jobs/claude/r44_pbe/`,
   is to fail check 1 and pass the rest. Not in `src/`.
3. `exchCorr.f90` (65.3) and `scfExchCorrPot.F90` (65.4). Build,
   serial and with MPI. No new warning names a file of this
   section.
4. Check 5: the 19 reference runs with codes other than 200 and
   400, byte for byte against the baseline.
5. Check 3, on `04_silicon_200`, with a print added to the engine
   by visible edits that are taken out again by visible edits
   before anything is committed (`git diff` is to show neither
   afterwards). The print has two parts, each for the first
   potential site only, to a file of its own:
   (a) in `makeECMeshAndOverlap`, the Cartesian position of each
   point of the site's mesh;
   (b) in `formMeshDensities`, in the first iteration, the
   coefficients `charges%total` and, for each point, the density
   and the three numbers.
   A script under `jobs/claude/r44_pbe/` reads those, the
   exponents and the positions of the sites from the run's input,
   and the cell; forms the density at each point and at points
   displaced by a small step along each axis, summing over
   periodic images itself; forms the three numbers by differences;
   and compares, at every point where the density is above 10^-8,
   to six figures. The step and the reach of the image sum are
   chosen so that the script's own error is below that, shown by
   halving the step.
6. Check 4: with the print still in, the accumulation of row 2 in
   `exchCorr.f90` is put back to its old form by a visible edit;
   check 3 is to fail; the edit is reversed.
7. The print is taken out; the engine is rebuilt; `git diff` of
   the two files shows the changes of 65.3 and 65.4 alone.
8. Check 6: the three runs with `pbe`. Finite energies in every
   iteration; convergence; their total energies beside the same
   structures under codes 101 and 301.
9. Check 7: a helium atom in a large box with code 200. The size
   of the box, the basis and the cost are reported before it is
   started.
10. Check 8: the full test suite, and the 80-character check.
11. The results go into DESIGN 39; ARCHITECTURE 2, 3, 18 and 19
    and TODO R38, R44 are brought up to date.
12. Install only on the programmer's word. The three runs with
    `pbe` then become the baselines for those runs.

### 65.8 For the Programmer

RULED 2026-12-27: yes to both as recommended. The two parts are
public, and the print of step 5 goes in and comes out by visible
edits.

1. **`pbeExchange` and `pbeCorrelation` public, with `pbe` their
   sum** (65.1). The alternative keeps them private and drops the
   comparison with the published hydrogen exchange energy, leaving
   the uniform-gas limit and the derivative test.
2. **The print of step 5** goes into `src/` for the length of the
   check and comes out again, by visible edits both ways. The
   alternative is to leave check 3 to a comparison of the engine's
   three numbers with ones computed from the engine's own stored
   rows, which needs no print in the setup stage but tests neither
   the stored rows nor the formulas of DESIGN 39.3 independently.

### 65.9 Found while reading, and not opened here

- `makeECMeshAndOverlap` skips its work when an attribute of the
  setup file says the mesh was made by an earlier run. A setup
  file made before this change would be read as it is (DESIGN
  39.11 item 4: such runs are made again from the start).
- `exchCorrRhoSpin` is allocated with four rows in a spin
  polarized calculation and only the first is read. It becomes
  one row here.
- The comment of the branch for 200 and 400 calls the functional
  "PBE96 (Perdew, Burke, and Enzerhof)"; the third name is
  Ernzerhof. Corrected with the branch.
