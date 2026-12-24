## 54. `atomRSCF`: the Atom on a Radial Grid
## (DESIGN 28)

Written 2026-12-23 before any code existed, after the programmer
read DESIGN 28 and gave the five rulings recorded in 28.18, and
revised the same day for his rulings of DESIGN 29.10 (54.5, 54.13,
54.14 and 54.15). Read by the programmer 2026-12-23, after which
coding began in the order of 54.15. What coding showed that this
section had wrong or had left out is listed in 54.17; those entries
were written AFTER the code and have not been read by him.

Symbols are those of DESIGN 28: P and the second function (Q for
`dirac` and `scalar`, G for `schroedinger`), V, E, l, kappa, M
(28.2); the grid numbers R_max, A, B and a (28.4); n(r), V_H, v_xc
(28.7). Hartree atomic units throughout. "Point i" is grid point i,
counted from 1; point 1 is the nucleus, r = 0.

`atomRSCF` compiles the module of functionals that the engine
compiles, `O_XCFunctionals` in `src/xcFunctionals.f90` (ARCHITECTURE
18; PSEUDOCODE 53.2). That file is written by the work of PSEUDOCODE
53, and must exist before step 3 of 54.15.

### 54.1 What this codes

One new program and one test program in `src/atomicBasis/`, one
small module that `basisContract` is changed to share, and comments
in two existing files.

    src/atomicBasis/
      atomicPhysics.f90   names and the speed of light      (54.2)
      atomData.f90        the data module                   (54.3)
      atomInput.f90       reading and checking the input    (54.4)
      atomXC.f90          the functionals                   (54.5)
      atomGrid.f90        the grid and its integrals        (54.6)
      atomRadialEq.f90    the three equations as one pair   (54.7)
      atomOrbital.f90     solving one orbital               (54.8)
      atomPotential.f90   density, potential, energy        (54.9)
      atomMeasures.f90    the measures of reach             (54.11)
      atomOutput.f90      the five output files             (54.12)
      atomRSCF.f90        the main program                  (54.10)
      atomXCTest.f90      the test program                  (54.14)
    src/tests/test_atom_rscf.py                             (54.14)

Changed:

- `src/atomicBasis/contractData.f90`, `contractInput.f90` and
  `CMakeLists.txt`, as 54.2 and 54.13 say. PSEUDOCODE 51.5 and 51.6
  are edited in the same commit as this section to say the same.
- `src/radialGrid.f90`: comments only (54.6).
- `src/imago/potentialUpdate.F90`: one comment (54.5).

In the edit that adds the program: the entries of ARCHITECTURE 1, 2
and 4 that 17.11 names.

### 54.2 The shared names (`atomicPhysics.f90`)

Module `O_AtomicPhysics`. It uses `O_Kinds` and, from `O_Constants`,
`fineStructure`. Everything in it is public.

    equationSchroedinger = "schroedinger"
    equationScalar       = "scalar"
    equationDirac        = "dirac"
    equationDiracHighJ   = "dirac_high_j"
    nucleusPoint         = "point"

    function lightSpeedOf (lightSpeedFactor)
       return lightSpeedFactor * 1000 / fineStructure

`fineStructure` holds the fine-structure constant in units of
0.001, hence the 1000 (PSEUDOCODE 51.6).

**The change to `basisContract`.** The five character constants are
deleted from `O_ContractData`, which gains `use O_AtomicPhysics`;
because that module's names are public, every file that uses
`O_ContractData` still sees them and none of them changes. In
`contractInput.f90` the line that computes `lightSpeed` becomes
`lightSpeed = lightSpeedOf(lightSpeedFactor)`. `atomicPhysics.f90`
joins `ATOMIC_BASIS_SHARED_SOURCES`. The check is that
`src/tests/test_basis_contract.py` passes as before and that a
silicon `waveFn.dat` made before and after the change is the same
file.

`dirac_high_j` is a choice of `basisContract` alone. `atomRSCF`
refuses it (54.4): the potential for such a basis is that of a
`dirac` atom.

### 54.3 Data (`atomData.f90`)

Module `O_AtomRSCFData`. Names follow `O_ContractData` where the
meaning is the same.

    # Units and file names.
    inputUnit, logUnit, potUnit, rhoUnit, orbUnit, recordUnit
    "atomRSCF.dat", "atomRSCF.out", "numericalPot.dat",
    "numericalRho.dat", "numericalOrbitals.dat", "atomRSCF.toml"

    # Input, in the order it is read (54.4).
    elementName, atomicNumber
    equation, nucleusModel, nuclearAlpha
    lightSpeedFactor, bareNucleusTest
    functionalName, exchangeRelativistic
    shellCharge, shellRadius
    gridMaxRadius, gridInnerFineness, gridPointsPerEfold
    maxIteration, convgTolerance
    mixingStart, mixingReduction, mixingFloor
    initialDensityDecay
    fitNumTerms, fitMinAlpha, fitMaxAlpha
    numInputOrbitals
    inputQNn(:), inputQNl(:), inputElectrons(:), inputIsCore(:)

    # Derived.
    lightSpeed
    numElectrons            # sum of inputElectrons
    numSpin = 1             # the one value of this version
    writePotential          # false if lightSpeedFactor /= 1 or
                            #   bareNucleusTest == 1

    # Numbers of the method. Named parameters with a comment each;
    #   they are not physics and are not input.
    startShrink      = 1e-6   # 54.8, where the starting forms hold
    startLogStep     = 0.005  # 54.8, step in ln(r) of the start
    tailExponent     = 40     # 54.8, practical infinity
    minTailPoints    = 8      # 54.8, room for the inward start
    minTurnPoint     = 10     # 54.8, smallest usable turning point
    energyCeiling    = -1e-9  # 54.8, upper end of every bracket
    energyTolerance  = 1e-12  # 54.8, relative, on one orbital
    maxOrbitalTrials = 200    # 54.8
    maxOrbitalAngMom = 3      # 54.4, largest l of a listed orbital

    # One entry for each orbital that is solved (54.4).
    type orbital
       n, l
       kappa                # 0 unless the equation is "dirac"
       twoJ                 # twice j; 0 unless "dirac"
       electrons
       isCore
       energy
       hasEnergy            # false until first solved
       isBound
       practicalInfinity    # index; 54.8
       cutByGrid            # true if practical infinity is the
                            #   last grid point
       largeFn(:)           # P at every point
       secondFn(:)          # Q or G at every point
       probability(:)       # 28.2, at every point
       # the measures of 54.11
       numNodes, nodeRadii(:)
       peakRadius, meanRadius, rmsRadius
       radius50, radius90, radius99
       smallWeight
    orbitals(:), numOrbitals

    # On the grid. The second index is the spin direction.
    radialDensity(:, numSpin)       # n(r)
    coreDensity(:), valeDensity(:)
    nucleusPot(:), shellPot(:)
    hartreePot(:)
    xcPot(:, numSpin), xcEnergy(:)  # v_xc and e_xc
    elecPotIn(:, numSpin)           # V_H + v_xc that orbitals feel
    elecPotOut(:, numSpin)          # the same, from their density

    # Progress and results.
    iteration, converged, mixingFactor
    potChange, lastPotChange
    integratedCharge
    energyEigenSum, energyHartree, energyXCPot, energyXC,
    energyTotal

### 54.4 Reading the input (`atomInput.f90`)

Open `atomRSCF.dat` as an old file and `atomRSCF.out` as a new one;
the program stops if the log exists, and before anything is computed
it stops if any other output file of 54.12 exists. A title line is
read with `readLabel`. The labelled values are read with `readData`
of `O_ReadDataSubs` (`readDataSerial.f90`, as in `basisContract`),
which echoes each to the log and stops on an unexpected label. All
are required, in this order:

    ELEMENT_NAME             one word
    ATOMIC_NUMBER            one real
    EQUATION                 one word
    NUCLEUS_MODEL            one word
    NUCLEAR_ALPHA            one real
    LIGHT_SPEED_FACTOR       one real
    BARE_NUCLEUS_TEST        one integer
    FUNCTIONAL               one word
    EXCHANGE_RELATIVISTIC    one integer
    SHELL_CHARGE             one real
    SHELL_RADIUS             one real
    RADIAL_GRID              three reals: R_max, A, B
    MAX_ITERATION            one integer
    CONVG_TOLERANCE          one real
    MIXING                   three reals: start, reduction, floor
    INITIAL_DENSITY_DECAY    one real
    FIT_SETTINGS             one integer and two reals
    NUM_ORBITALS             one integer

then `numInputOrbitals` lines read list-directed, each holding n, l,
the number of electrons, and the word `core` or `valence`.

Checks, each stopping with a message that names the label:

    atomicNumber > 0
    equation is "schroedinger", "scalar" or "dirac"
    nucleusModel is "point"
    nuclearAlpha >= 0
    lightSpeedFactor > 0
    bareNucleusTest is 0 or 1
    functionalName is one of the four names of 54.5
    exchangeRelativistic is 0 or 1, and 0 if "schroedinger"
    shellRadius > 0 if shellCharge /= 0
    gridMaxRadius > 0; gridPointsPerEfold > 0
    maxIteration >= 1; convgTolerance > 0
    0 < mixingFloor <= mixingStart <= 1; 0 < mixingReduction < 1
    initialDensityDecay > 0
    fitNumTerms >= 2; 0 < fitMinAlpha < fitMaxAlpha
    numInputOrbitals >= 1
    for each orbital: n >= 1; 0 <= l < n; l <= maxOrbitalAngMom;
       0 <= electrons <= 2 (2l + 1); the fourth word is one of two
    no (n, l) appears twice
    numElectrons > 0
    atomicNumber / lightSpeed < 1 for a relativistic equation
       (the power g of DESIGN 28.6 must be real)

l is limited to 3 because nothing later in the chain holds a g
orbital (ARCHITECTURE 17.3). The limit is one named parameter,
`maxOrbitalAngMom`, of `O_AtomRSCFData`; nothing in the solver
depends on its value. It is a limit on the l an orbital is labelled
by, which is that of its large component. The small component of a
`dirac` orbital has an angular part one unit of l away from the
large one (g-like for an f orbital with j = 7/2), but on the grid
it is only the second radial function Q, and no angular function of
it is ever formed here (DESIGN 28.12).

**Building the list of orbitals.** For "schroedinger" and "scalar"
one orbital for each input line, with kappa = 0 and twoJ = 0. For
"dirac", for each input line, using `kappaOf` and `numStatesOfKappa`
of `O_AtomicLabels`:

    if l > 0:   kappa = +l        electrons * l / (2l + 1)
    always:     kappa = -(l + 1)  electrons * (l + 1) / (2l + 1)

in that order, so that j = l - 1/2 comes first. The order of the
input lines is kept and is the order of every table written.

### 54.5 The functionals (`atomXC.f90`)

Module `O_AtomXC`. It uses `O_Kinds`; `pi` and `smallThresh` from
`O_Constants`; and `ceperleyAlder`, `exchangeUnpol` and
`exchangeRelCorrection` from `O_XCFunctionals` (PSEUDOCODE 53.2). It
uses nothing of the program's data: every routine is a function of
its arguments.

**What is coded here and what is not** (DESIGN 28.8; ARCHITECTURE
18.6). Ceperley-Alder, the exchange of the unpolarized gas and the
relativistic correction to exchange have one coding, in
`O_XCFunctionals`, and this module calls it. Wigner and
Hedin-Lundqvist are coded here a second time, each until it moves
into that module (TODO R38). The reference functional of Vosko, Wilk
and Nusair is coded here and nowhere else.

**The head comment** says that the engine holds its own coding of
`wigner` and `hedin-lundqvist` in `src/imago/potentialUpdate.F90`
(`wignerXC`, `wignerXCEnergy`, `hedinLundqvistXC`,
`hedinLundqvistXCEnergy`), that each pair is to become one routine
of `src/xcFunctionals.f90` (ARCHITECTURE 18.5; TODO R38), that until
then `src/tests/test_atom_rscf.py` compares them, and that the
Wigner constants differ on purpose until TODO R40 is done. The
comment added to `potentialUpdate.F90`, above `wignerXC`, says the
same in the other direction in four lines. That file is being
changed by the work of PSEUDOCODE 53; this comment is added after
that work is committed, not during it.

**Each of the three functionals coded here keeps the contract of
ARCHITECTURE 18.2:**

    name (totalRho, spinDiffRho, exchCorrEnergy, potUp, potDown)

with the note in its comment that this coding is valid for
spinDiffRho = 0 only and returns potUp = potDown. Below a density of
`smallThresh` all three results are zero, as in PSEUDOCODE 53.2.
Each begins:

    exchangeUnpol (totalRho, exchEnergy, exchPot)  # of the module
    densityParam = (3 / (4 pi totalRho))^(1/3)     # r_s

    wigner:
       corrEnergy = -0.44 / (densityParam + 7.8)
       corrPot    = -0.44 (4 densityParam / 3 + 7.8)
                    / (densityParam + 7.8)^2

    hedinLundqvist:      x = densityParam / 21
       corrPot    = -0.0225 ln(1 + 1/x)
       corrEnergy = -0.0225 [ (1 + x^3) ln(1 + 1/x)
                              + x/2 - x^2 - 1/3 ]
       # The bracket is a difference of large numbers when x is
       #   large, and atomSCF changes to an expansion in 1/x above
       #   x = 500. No such branch is coded here (corrected
       #   2026-12-23 while coding): a density of smallThresh is
       #   r_s = 288, x = 13.7, where the bracket has lost about
       #   four of its sixteen digits and no more. The comment of
       #   the routine says so, and gives the expansion,
       #   (3/4)/x - (3/10)/x^2 + (1/6)/x^3, for whoever lowers
       #   the threshold.

    voskoWilkNusair:     x = sqrt(densityParam)
       the formula and constants of DESIGN 28.8, with
       dEdx = A [ 2/x - (2x + b)/X - 4b / (Q^2 + (2x + b)^2)
                  - (b x0 / X(x0)) ( 2/(x - x0) - (2x + b)/X
                     - 4 (b + 2 x0) / (Q^2 + (2x + b)^2) ) ]
       corrPot = corrEnergy - (x / 6) dEdx

    each then:  exchCorrEnergy = exchEnergy + corrEnergy
                potUp = potDown = exchPot + corrPot

Constants are double-precision parameters of the module, with the
source named beside each group (DESIGN 28.19).

**`ceperley-alder`** is `ceperleyAlder` of `O_XCFunctionals`.
RULED 2026-12-23 (DESIGN 29.10 item 1). Nothing is coded for it
here.

**The relativistic correction to exchange** is
`exchangeRelCorrection` of `O_XCFunctionals` (DESIGN 29.12;
PSEUDOCODE 53.2), which returns what the correction adds to the
energy and to the potential. Nothing is coded for it here. It is
the same addition whichever of the four functionals is in use,
because all four have the same exchange.

**The one routine the program calls:**

    evaluateXC (functionalName, useExchangeRel, lightSpeed,
                totalRho, exchCorrEnergy, exchCorrPot)
       choose by name:
          "ceperley-alder"     ceperleyAlder     (the module's)
          "wigner"             wigner
          "hedin-lundqvist"    hedinLundqvist
          "vosko-wilk-nusair"  voskoWilkNusair
       call it with spinDiffRho = 0
       exchCorrPot = potUp
       if useExchangeRel:
          exchangeRelCorrection (totalRho, lightSpeed,
                                 addedEnergy, addedPot)
          exchCorrEnergy += addedEnergy
          exchCorrPot    += addedPot

The choice by name lives here only until `O_XCFunctionals` has a
routine that chooses (ARCHITECTURE 18.5), which then replaces it.

    isReferenceOnly (functionalName)
       true for "vosko-wilk-nusair"

    isKnownFunctional (functionalName)
       true for the four names above

The four names are character parameters of the module. `evaluateXC`
keeps the rule that a functional writes no message: given a name
that is not one of the four it returns two zeros, and it is the
caller's business to have asked `isKnownFunctional` first, as the
input check of 54.4 and the test program of 54.14 do (added
2026-12-23 while coding).

### 54.6 The grid and its integrals (`atomGrid.f90`)

Module `O_AtomGrid`, using `O_RadialGrid`.

    makeGrid:
       radialMaxDist = gridMaxRadius
       aaWhatever    = gridInnerFineness
       bbWhatever    = gridPointsPerEfold
       call setupRadialGrid (atomicNumber)
       stop with a message if numRadialPoints < 50

Afterwards `radialPoints(i)` is r_i and `radialPoints2(i)` is dr/di
at point i (DESIGN 28.4). `radialIntFactors` is not used.

    runningIntegral (values, running)
       # running(i) = integral of values from r_1 to r_i.
       # g is the integrand in the point number.
       g(i) = values(i) * radialPoints2(i)
       running(1) = 0
       running(2) = (5 g(1) + 8 g(2) - g(3)) / 12
       for i = 3 .. numRadialPoints:
          running(i) = running(i-2)
                       + (g(i-2) + 4 g(i-1) + g(i)) / 3

    gridIntegral (values)
       the last entry of runningIntegral

The step from i-2 to i is Simpson's rule; the one interval from 1
to 2 uses the three-point rule for a single interval. Both are
standard (Hairer, Norsett and Wanner 1993, or any text). Every
integral of the program, the norm of an orbital included, goes
through these two routines, so that the charge of 54.9 is consistent
with the norms.

**The comments of `src/radialGrid.f90`** are replaced (ruled
2026-12-23). No statement changes and no name changes; `atomSCF` and
`contract` compile the file as before. The new comments:

- at `aaWhatever` and `bbWhatever`: what each is, in the words of
  DESIGN 28.4 ("what each number changes"), and that the names are
  kept because three programs use them;
- in place of the paragraph that says the origin of the two is
  unknown: the formula, the three bullets of "what it produces", and
  the sentence on the spacing;
- at `radialPoints2`: that it is dr/di, the spacing of the grid at
  each point, and the weight of every integral over the point
  number; the two comments that guess at this are removed;
- at `radialIntFactors`: that the factors 2 and 4 are those of
  Simpson's rule, to be divided by 3 by the caller, and that the
  pattern is not adjusted at the two ends;
- in `setupRadialGrid`: the comment that is unsure why there are two
  arrays is replaced by one line pointing to the head of the module.

### 54.7 The three equations as one pair (`atomRadialEq.f90`)

*Amended by 54.20 (2026-12-24, not yet coded): what is called
`scalar` below becomes `koelling_harmon`, the probability of both
becomes P^2, and `scalar` gains a second stage for l > 0. Read 54.20
with this subsection and with 54.8.*

Module `O_AtomRadialEq`. Everything that differs between the three
equations is in this module; 54.8 does not test the equation's name.

    totalPotential (i, spin)
       nucleusPot(i) + shellPot(i) + elecPotIn(i, spin)

    pairCoefficients (orb, energy, r, pot, a, b, c, d)
       # P' = a P + b Q,  Q' = c P + d Q   (DESIGN 28.2)
       schroedinger:
          a = 1/r;  b = 1
          c = l(l+1)/r^2 + 2 (pot - energy);  d = -1/r
       dirac:
          massFactor = 1 + (energy - pot) / (2 lightSpeed^2)
          a = -kappa/r;  b = 2 lightSpeed massFactor
          c = -(energy - pot) / lightSpeed;  d = kappa/r
       scalar:
          massFactor as above
          a = 1/r;  b = 2 lightSpeed massFactor
          c = l(l+1) / (2 massFactor lightSpeed r^2)
              - (energy - pot) / lightSpeed
          d = -1/r
       stop with a message if massFactor <= 0

    probabilityAt (orb, energy, r, pot, largeValue, secondValue)
       schroedinger:  largeValue^2
       dirac:         largeValue^2 + secondValue^2
       scalar:        largeValue^2 + secondValue^2
                      + l(l+1) largeValue^2
                        / (2 massFactor lightSpeed r)^2

    nucleusStart (orb, secondOverLarge)
       # The ratio of the second function to P as r -> 0, for
       #   P = 1 (DESIGN 28.6). zOverC = atomicNumber / lightSpeed.
       schroedinger:  not used; see 54.8
       dirac:   g = sqrt(kappa^2 - zOverC^2)
                kappa < 0:  zOverC / (kappa - g)
                kappa > 0:  (kappa + g) / zOverC
       scalar:  g = sqrt(l(l+1) + 1 - zOverC^2)
                l > 0:   (g - 1) / zOverC
                l = 0:   -zOverC / (1 + g)

    decayRate (energy)
       schroedinger:  sqrt(-2 energy)
       others:        sqrt(-2 energy - energy^2 / lightSpeed^2)

    tailRatio (orb, energy, r, pot, rate, secondOverLarge)
       # The second function over P where P = exp(-rate r), from
       #   the first equation of the pair with P' = -rate P:
       secondOverLarge = (-rate - a) / b

    energyStep (orb, largeAtTurn, secondOut, secondIn, norm)
       # DESIGN 28.6 step 4.
       schroedinger:  (1/2) largeAtTurn (secondOut - secondIn) / norm
       others:  lightSpeed largeAtTurn (secondOut - secondIn) / norm

The signs of `energyStep` are those of DESIGN 28.6, which says they
are to be confirmed. They follow from one argument for all three
equations: a function that satisfies the pair everywhere but has a
jump in its second function at r_t has an expectation value of the
energy that differs from the trial energy by the term the jump
contributes, and for `schroedinger` that term is
(1/2) P (P'_out - P'_in), with P' - P/r = G. Test 3 of 54.14 fails
at once if a sign is wrong.

### 54.8 Solving one orbital (`atomOrbital.f90`)

*Amended by 54.20 (2026-12-24, not yet coded): `trial` returns two
norms and its turning point, and `solveOrbital` gains a second
stage for `scalar` orbitals with l > 0 (54.20.4, 54.20.7).*

Module `O_AtomOrbital`. Public: `solveOrbital`.

**The first grid points** (DESIGN 28.6, as amended).

    startAtNucleus (orb, energy, spin, largeFn, secondFn)
       # Sets points 2..5. Point 1 is zero for both functions.
       r2 = radialPoints(2)
       schroedinger:
          rInner = startShrink * r2
          P = 1;  G = l / rInner
       dirac, scalar:
          rInner = startShrink * min(r2,
                      atomicNumber / (2 lightSpeed^2))
          P = 1;  Q = nucleusStart(orb)
       r = rInner
       for target = 2 .. 5:
          numSteps = ceiling( ln(radialPoints(target) / r)
                              / startLogStep )
          step = ln(radialPoints(target) / r) / numSteps
          take numSteps steps of the classical fourth-order
             Runge-Kutta method in t = ln(r), where
             d(P, Q)/dt = r * (a P + b Q,  c P + d Q)
             with the coefficients from pairCoefficients at
             r = exp(t) and the potential from potentialInside(r)
          r = radialPoints(target)
          largeFn(target) = P;  secondFn(target) = Q

    potentialInside (r, spin)
       # The potential at a radius that is not a grid point, inside
       #   point 5.
       nucleus:   -atomicNumber / r        (the point model)
       shell:     its formula at r (54.9)
       electrons: elecPotIn at point 2 if r <= radialPoints(2);
                  else straight-line interpolation in r between
                  the two grid points that enclose r

The classical Runge-Kutta method is used because it needs no earlier
points (Hairer, Norsett and Wanner 1993). With P = 1 at rInner the
values at point 5 can be as large as (r_5 / rInner)^(l+1), about
1e40 for an f orbital of hydrogen with a raised speed of light;
that is far inside the range of double precision and the orbital is
normalized later.

**The step along the grid.** With f(i) = radialPoints2(i) times the
right-hand sides of the pair at point i, the Adams-Moulton formula
of four steps (fifth order; Hairer, Norsett and Wanner 1993) is

    y(k+1) = y(k) + [ 251 f(k+1) + 646 f(k) - 264 f(k-1)
                      + 106 f(k-2) - 19 f(k-3) ] / 720

for y = (P, Q). f(k+1) contains y(k+1), and because the pair is
linear the formula is solved for y(k+1) exactly, as two equations in
two unknowns, with no predictor:

    stepOutward (k):
       w = (251/720) radialPoints2(k+1)
       known = y(k) + [ 646 f(k) - 264 f(k-1) + 106 f(k-2)
                        - 19 f(k-3) ] / 720
       solve   (1 - w a) P - w b Q  = known_P
               -w c P + (1 - w d) Q = known_Q
       with a, b, c, d at point k+1; store y(k+1) and f(k+1)

    stepInward (k):
       the same formula with the sign of every f term reversed and
       the roles of k+1, k-1, ... taken by k-1, k+1, ...

`atomSCF` uses a predictor of the same family followed by a
corrector. Solving the corrector exactly is the simplification that
a linear equation allows.

**One trial energy.**

    trial (orb, energy, spin) -> status, step
       # status: tooLow, tooHigh or candidate.
       wantedNodes = n - l - 1

       # The turning point: the outermost point at which the
       #   electron is classically allowed.
       turnPoint = largest i <= numRadialPoints - minTailPoints
                   with totalPotential(i) + l(l+1)/(2 r_i^2)
                   < energy
       if there is none, or turnPoint < minTurnPoint:
          return tooLow

       startAtNucleus
       for k = 5 .. turnPoint - 1: stepOutward (k)
       numNodes = number of k in 2 .. turnPoint-1 with
                  largeFn(k) * largeFn(k+1) < 0
       if numNodes > wantedNodes: return tooHigh
       if numNodes < wantedNodes: return tooLow

       # Practical infinity, and the inward piece.
       rate = decayRate(energy)
       infPoint = smallest i > turnPoint with
                  rate * (r_i - r_turnPoint) >= tailExponent,
                  or numRadialPoints if there is none
       if infPoint - turnPoint < minTailPoints:
          stop: the orbital reaches the edge of the grid; the
          message names the orbital and says to raise R_max
       for i = infPoint, infPoint-1, infPoint-2, infPoint-3:
          inLarge(i)  = exp(-rate (r_i - r_infPoint))
          inSecond(i) = inLarge(i) * tailRatio(i)
       for k = infPoint-3 down to turnPoint+1: stepInward (k)

       # Join, and the step in energy.
       scale = largeFn(turnPoint) / inLarge(turnPoint)
       secondOut = secondFn(turnPoint)
       secondIn  = scale * inSecond(turnPoint)
       copy scale * (inLarge, inSecond) into points
          turnPoint+1 .. infPoint; zero beyond infPoint
       probability(i) = probabilityAt(...) for every i
       norm = gridIntegral(probability)
       step = energyStep(orb, largeFn(turnPoint), secondOut,
                         secondIn, norm)
       return candidate

If `inLarge(turnPoint)` is zero to rounding the join is made one
point further in; this cannot happen with the right number of
nodes unless the potential is pathological, and the code stops with
a message if it happens twice.

**The search.**

    solveOrbital (orb, spin)
       energyHigh = energyCeiling
       s = trial(energyHigh)
       if s is tooLow, or candidate with step > 0:
          orb.isBound = false; return
       # (tooHigh, or a candidate that wants to move down: there is
       #   a bound orbital below.)

       energyLow = -(atomicNumber + |shellCharge|)^2 / (2 n^2)
       repeat:
          s = trial(energyLow)
          if s is tooLow, or candidate with step > 0: exit
          energyLow = 2 * energyLow
          stop with a message if energyLow < -lightSpeed^2
             (for "schroedinger": below -1e8)

       energy = orb.energy if orb.hasEnergy and it lies inside
                (energyLow, energyHigh); else the middle
       for count = 1 .. maxOrbitalTrials:
          s = trial(energy)
          tooLow:   energyLow = energy;   energy = the middle
          tooHigh:  energyHigh = energy;  energy = the middle
          candidate:
             if |step| <= energyTolerance * max(1, |energy|):
                converged; exit
             if step > 0: energyLow = energy
             else:        energyHigh = energy
             energy = energy + step
             if energy is not inside (energyLow, energyHigh):
                energy = the middle
       stop with a message if not converged

       # The functions of the last trial are the orbital.
       divide largeFn, secondFn by sqrt(norm); probability by norm
       if largeFn(2) < 0: reverse the sign of both functions
       orb.energy = energy; orb.hasEnergy = orb.isBound = true
       orb.practicalInfinity = infPoint
       orb.cutByGrid = (infPoint == numRadialPoints)

The first trial of a later self-consistency iteration is the energy
of the iteration before. The two ends of the bracket cost one or
two trials each; that is accepted in exchange for never trusting a
narrow bracket.

**What the caller does with an orbital that is not bound** is in
54.10.

### 54.9 Density, potential and energy (`atomPotential.f90`)

    fixedPotentials:               # once
       for i >= 2:
          nucleusPot(i) = -atomicNumber / r_i
          shellPot(i)   = -shellCharge / max(r_i, shellRadius)
       point 1: both set to their value at point 2 (never used in
          an equation; set so that no array holds an undefined
          number)

    startingDensity:               # DESIGN 28.9 step 1
       d = initialDensityDecay
       radialDensity(i, 1) = numElectrons (d^3 / 2) r_i^2
                             exp(-d r_i)

    densityFromOrbitals:
       radialDensity = sum of electrons * probability over the
          orbitals with electrons > 0; coreDensity and valeDensity
          the same over the two kinds
       integratedCharge = gridIntegral(radialDensity)

    electronPotential (density -> hartreePot, xcPot, xcEnergy,
                       elecPot):
       if bareNucleusTest == 1: all four are zero; return
       inside  = runningIntegral(density)         # charge inside r
       overR(i) = density(i) / r_i for i >= 2;  overR(1) = 0
       outer   = runningIntegral(overR)
       for i >= 2:
          hartreePot(i) = inside(i) / r_i
                          + outer(numRadialPoints) - outer(i)
          rho = density(i) / (4 pi r_i^2)
          evaluateXC (..., rho, xcEnergy(i), xcPot(i, 1))
          elecPot(i, 1) = hartreePot(i) + xcPot(i, 1)
       point 1: every array takes its value at point 2

`overR(1) = 0` is the limit of n / r at the nucleus for every
equation: n falls as r^(2g) with 2g greater than 1 (28.6).

    totalEnergy:                   # DESIGN 28.10
       energyEigenSum = sum of electrons * energy
       energyHartree  = (1/2) gridIntegral(density * hartreePot)
       energyXCPot    = gridIntegral(density * xcPot)
       energyXC       = gridIntegral(density * xcEnergy)
       energyTotal    = energyEigenSum - energyHartree
                        - energyXCPot + energyXC

computed with the density and the potentials of the final pass of
54.10, which are consistent with the orbital energies to the
convergence tolerance.

For `schroedinger` only, each orbital's kinetic energy
(1/2) integral of [ G^2 + 2 P G / r + (l(l+1) + 1) P^2 / r^2 ]
(which is (1/2) integral of [ P'^2 + l(l+1) P^2 / r^2 ] with
P' = G + P/r) and its potential energy in the field of the nucleus
and the shell, the integral of P^2 (nucleusPot + shellPot), as
`atomSCF` prints them. The virial sum that `atomSCF` also prints is
NOT carried over: it needs the correlation part of the energy and of
the potential separately, which the contract of 54.5 does not
return. DESIGN 28.10 and 28.15 are amended to say so.

### 54.10 The main program (`atomRSCF.f90`)

    read and check the input                          (54.4)
    makeGrid                                          (54.6)
    fixedPotentials; startingDensity                  (54.9)
    electronPotential(startingDensity) -> elecPotIn
    mixingFactor = mixingStart; lastPotChange = huge

    for iteration = 1 .. maxIteration:
       for each orbital with electrons > 0: solveOrbital
          if it is not bound: write the log and the record, and
          stop with the message of DESIGN 28.6
       densityFromOrbitals
       electronPotential(radialDensity) -> elecPotOut
       potChange = largest |elecPotOut(i) - elecPotIn(i)|, i >= 2
       write the line of the log: iteration, potChange,
          mixingFactor, integratedCharge,
          integratedCharge - numElectrons
       write a progress mark to the terminal, as atomSCF does
       if bareNucleusTest == 1 or potChange < convgTolerance:
          converged = true; exit
       if potChange > lastPotChange:
          mixingFactor = max(mixingFloor,
                             mixingReduction * mixingFactor)
       elecPotIn = elecPotIn
                   + mixingFactor * (elecPotOut - elecPotIn)
       lastPotChange = potChange

    if converged:
       # The final pass: every orbital, in the potential the
       #   converged density makes.
       elecPotIn = elecPotOut
       for each orbital: solveOrbital
          (one with electrons that is not bound stops the program;
           one without is recorded as not bound)
       densityFromOrbitals; electronPotential -> elecPotOut
       totalEnergy                                    (54.9)
       measures                                       (54.11)
    write the log tables and the record               (54.12)
    if converged: write numericalRho.dat and
       numericalOrbitals.dat
    if converged and writePotential: write numericalPot.dat
    end with a return code that is not zero if not converged

The potential written is `elecPotIn` of the final pass, the one the
written orbitals were solved in.

The program takes no command-line argument.

### 54.11 The measures of reach (`atomMeasures.f90`)

For each bound orbital, from `largeFn` and `probability` on the
grid, with cumulative(i) = runningIntegral(probability):

    numNodes, nodeRadii: each k in 2 .. practicalInfinity - 1 with
       largeFn(k) * largeFn(k+1) < 0; the radius by straight-line
       interpolation of largeFn between the two points
    peakRadius: the point of largest probability, moved to the top
       of the parabola through it and its two neighbours
    meanRadius = gridIntegral(r * probability)
    rmsRadius  = sqrt(gridIntegral(r^2 * probability))
    radius50, radius90, radius99: the radius at which cumulative
       crosses 0.50, 0.90, 0.99, by straight-line interpolation
    smallWeight = 1 - gridIntegral(largeFn^2)   (0 for schroedinger)

For each of the three densities (all, core, valence): the charge
(its grid integral); the mean radius; and the radii at which its
running integral crosses 0.50, 0.90, 0.99 and 0.999 of that charge.
A density with no charge (an atom with no core) gets no radii.

### 54.12 Output (`atomOutput.f90`)

**`numericalPot.dat`** (DESIGN 28.13), list-directed where `atomSCF`
is list-directed, so that `gaussFit` reads it unchanged:

    COEFFS0_ALPHAS1
    1
    NUM_GAUSSIAN_TERMS
    fitNumTerms
    MIN_GAUSSIAN_ALPHA
    fitMinAlpha
    MAX_GAUSSIAN_ALPHA
    fitMaxAlpha
    NUM_NUMERICAL_POINTS
    numRadialPoints - 1
    RMS_RADIAL_WEIGHT
    0
    RADIAL_COEFF
    0
    for i = 2 .. numRadialPoints:
       r_i   fitPot(i)   wholePot(i)

    wholePot(i) = nucleusPot(i) + shellPot(i) + elecPotIn(i, 1)
    fitPot(i)   = wholePot(i)
                  + atomicNumber exp(-nuclearAlpha r_i^2) / r_i

The 1, the two zeros and their labels are named constants of the
module with a comment on what `gaussFit` does with each (DESIGN
28.16).

**`numericalRho.dat`**: for i = 2 .. numRadialPoints, r_i, half of
radialDensity(i), the same half, and radialDensity(i).

**`numericalOrbitals.dat`**: for each orbital that is bound, a line
beginning with `#` that holds n, l, twoJ, electrons and energy; then
for i = 1 .. numRadialPoints a line with r_i, largeFn(i) and
secondFn(i); then a blank line.

**`atomRSCF.toml`**, written by small routines of the kind
`contractOutput.f90` has (`writeRealEntry` and its fellows), every
real with seventeen significant figures:

    [physics]
    element, atomic_number, equation, functional, reference_only,
    exchange_relativistic, spin_treatment = "equal",
    nucleus_model, nuclear_alpha, light_speed_factor, light_speed,
    bare_nucleus_test, shell_charge, shell_radius, num_electrons

    [[physics.orbital]]        # one for each INPUT line
    n, l, electrons, kind = "core" or "valence"

    [grid]
    max_radius, inner_fineness, points_per_efold, num_points

    [fit]
    num_terms, min_alpha, max_alpha, potential_written

    [convergence]
    converged, iterations, potential_change, tolerance,
    mixing_factor_last, integrated_charge, charge_difference

    [energy]                   # only if converged
    eigenvalue_sum, hartree, xc_potential, xc, total

    [measures]
    probability = "large and small parts together"
    # DESIGN 28.11: the one difference from the measures that
    #   basisQuality.py reports (DESIGN 26.4), which use P^2 alone.

    [[orbital]]                # one for each SOLVED orbital
    n, l, two_j, kappa, electrons, kind, bound
    # and, if bound:
    energy, num_nodes, node_radii, peak_radius, mean_radius,
    rms_radius, radius_50, radius_90, radius_99, small_weight,
    practical_infinity_radius, cut_by_grid

    [density.all], [density.core], [density.valence]
    charge, mean_radius, radius_50, radius_90, radius_99,
    radius_999

With a `LIGHT_SPEED_FACTOR` other than 1, or `BARE_NUCLEUS_TEST` 1,
the first line of the record and of the log is a note saying so, as
in `basisContract` (PSEUDOCODE 51.10).

**`atomRSCF.out`**: the echo of the input (written by the reader);
the iteration lines of 54.10; then tables of the orbitals (n, l, j,
electrons, energy, mean radius, r99), of the energy terms, and of
the densities; and, for `schroedinger`, the kinetic and potential
energy of each orbital.

### 54.13 The build

In `src/atomicBasis/CMakeLists.txt`:

- `atomicPhysics.f90` is added to `ATOMIC_BASIS_SHARED_SOURCES`.
- a new program

      add_executable(atomRSCF ../kinds.f90 ../constants.f90
         ../xcFunctionals.f90
         ../readDataSerial.f90 ../radialGrid.f90
         atomicLabels.f90 atomicPhysics.f90 atomData.f90
         atomInput.f90 atomXC.f90 atomGrid.f90 atomRadialEq.f90
         atomOrbital.f90 atomPotential.f90 atomMeasures.f90
         atomOutput.f90 atomRSCF.f90)

  with a comment in the manner of the one above `basisContract`;
- a new program `atomXCTest` from `../kinds.f90`,
  `../constants.f90`, `../xcFunctionals.f90`, `atomXC.f90` and
  `atomXCTest.f90`;
- both names are added to the `foreach` that gives each program its
  own module directory, and to the `install` line.

Whether `readDataSerial.f90` needs `writeData.f90` beside it, as the
`basisContract` list has it, is read from that file before coding.

### 54.14 Tests

**`atomXCTest.f90`** judges nothing. It reads from standard input,
list-directed, in one of two forms.

The first is the first form of `xcFunctionalTest` (PSEUDOCODE 53.5)
exactly, so that a functional's tests go with it unchanged on the
day it moves into the module:

    functionalName          "wigner", "hedin-lundqvist" or
                            "vosko-wilk-nusair"
    numPoints
    totalRho  spinDiffRho   numPoints lines

with one line of output for each point, seventeen significant
figures: `exchCorrEnergy  potUp  potDown`, from the functional's own
routine. A spin difference that is not zero stops the program with a
message, since these three are coded for none.

The second exercises the routine the program calls:

    evaluate                this word
    functionalName          any of the four names of 54.5
    useExchangeRel          0 or 1
    lightSpeed
    numPoints
    totalRho                numPoints lines

with one line of output for each point: `exchCorrEnergy
exchCorrPot`, from `evaluateXC`.

Any other first word stops the program with a message that names
the word and a return code that is not zero.

**`src/tests/test_atom_rscf.py`**, built as PSEUDOCODE 51.12 says
its test file is built: the programs it starts (`atomRSCF`,
`atomXCTest`, `gaussFit`, `basisContract`, `xcFunctionalTest`) are
constants of the module checked before they are joined to the
directory of installed programs; each is started with a list of
arguments and `shell=False` written out; input goes through a file
opened as standard input or through files of fixed names in a
directory of the test's own from pytest; the record is read with
`tomllib`; a test whose program or data is absent is skipped with a
reason. Input files are written from numbers by one helper, never by
copying text.

The functionals (check 6 of DESIGN 28.14):

Ceperley-Alder and the correction to exchange are tested where they
are coded (PSEUDOCODE 53.6). The tests here are of the three
functionals coded in `O_AtomXC` and of `evaluateXC`:

1. `test_potential_is_derivative_of_energy`. For each of the three
   names coded here, by the first form, at forty values of r_s
   spaced evenly in the logarithm from 0.01 to 100: the centred
   difference of rho times the energy, with a step of 1e-5 rho,
   against the potential, to 1e-7 of its size.
2. `test_wigner_against_the_engine`,
   `test_hedin_lundqvist_against_the_engine`. The engine's formulas
   are written out in the test file from `wignerXC` and
   `hedinLundqvistXC`, each with a comment naming the routine. For
   Wigner the difference must lie between 0.05% and 0.15% of the
   energy (TODO R40; the test is tightened to 1e-12 when R40 is
   done). For Hedin-Lundqvist it must be below 1e-6 of the size.
   *This compares with a transcription and not with the engine's
   compiled routines, which cannot be linked without the whole
   engine; the comment in the test says so. The comparison becomes
   exact when the functional moves into the shared module (R38).*
3. `test_evaluate_chooses_the_named_functional`. With the
   correction off, at the r_s values of test 1, the second form
   gives for each name the energy and the spin-up potential of the
   first form, and for `ceperley-alder` those of `xcFunctionalTest`
   at zero spin difference; to 1e-14 of their size (the same
   routine is behind both).
4. `test_evaluate_adds_the_exchange_correction`. For each of the
   four names, at the r_s values of test 1 with 0.001 added and
   with the speed of light of `lightSpeedOf(1)`: the second form
   with the correction on, less the same with it off, equals the
   `addedEnergy` and `addedPot` that `xcFunctionalTest` gives in
   its `exchange-correction` form, to 1e-12 of the size of the
   exchange. Tests 3 and 4 are skipped if `xcFunctionalTest` is
   absent.

The solver (check 2):

5. `test_one_electron_schroedinger`. `BARE_NUCLEUS_TEST 1`, Z = 1,
   14, 26, 80 and 92; 1s, 2s, 2p, 3d and 4f each holding one
   electron in a run of its own: energy against -Z^2 / (2 n^2) to
   1e-8 of its size; mean radius against [3 n^2 - l(l+1)] / (2 Z)
   to 1e-7.
6. `test_one_electron_dirac`. The same five nuclei and orbitals
   with `EQUATION dirac`: every (n, l, j) energy against the closed
   form, computed as PSEUDOCODE 51.12 says it must be to avoid
   cancellation, to 1e-7 of its size.
7. `test_scalar_equals_dirac_for_s`. For the same five nuclei, the
   `scalar` and `dirac` energies of 1s and of 2s agree to 1e-10 of
   their size.
8. `test_slow_light_limit` (check 3). Silicon, `dirac` and
   `scalar`, `LIGHT_SPEED_FACTOR` 1, 2, 4, 8, 16, self-consistent:
   the difference of each orbital energy from the `schroedinger`
   run falls by a factor between 3.9 and 4.1 at each step from 2
   on.

The whole atom:

9. `test_against_atomscf` (check 1). Silicon with the settings of
   `$IMAGO_DATA/atomicBDB/si/atomSCF.dat`: every line of
   `numericalPot.dat` against the shipped file (the same radius to
   1e-12; the two potentials to 1e-6 Hartree), and the orbital
   energies against the shipped `atomSCF.out` to 1e-6. Both runs
   are converged to 1e-8; the allowance above that is for the two
   programs' different rules of integration (DESIGN 28.14 check 1).
   Iron is compared by hand, below.
10. `test_charge_is_conserved`. In the run of test 9 the record's
    `charge_difference` is below 1e-8.
11. `test_dirac_division_of_electrons`. Silicon `dirac`: the record
    holds 2p with two_j = 1 and 2 electrons and with two_j = 3 and
    4 electrons; the j = 1/2 partner has the lower energy. And in a
    silicon `scalar` run the small weight of 2p lies between the
    small weights of those two partners, which fails if the third
    term of the `scalar` probability is left out (54.16 item 4).
12. `test_measures`. In the run of test 5 for hydrogen 1s:
    peak radius 1 to 1e-4, mean radius 1.5, r50 = 1.3370 to 1e-3
    (the last from the closed form of the hydrogen 1s cumulative
    probability, solved in the test).
13. `test_basis_contract_in_the_same_potential` (check 4). Silicon
    `scalar`: `atomRSCF`, then `gaussFit` on its potential, then
    `basisContract` with `EQUATION scalar` and the Gaussian list of
    the shipped silicon input: core and minimal-basis energies agree
    with the grid's to 5e-3 Hartree, and their mean radii to 1% of
    the radius. The tolerances are first estimates of what the
    Gaussian list and the fit cost; the first run sets them, with
    the numbers recorded in DESIGN 28.14. (The first run, 2026-12-24,
    showed that this cannot pass as written; the test that is coded
    is the one of 54.19 item 1.)

Refusals (check 8):

14. One test for each check of 54.4, by changing one value of a
    good input: the return code is not zero and the log names the
    label.
15. `test_unbound_orbital_stops`. Hydrogen with one electron in 1s
    and one in 2s (the negative ion, which the local-density
    approximation does not bind in this form, or whichever orbital
    the first run shows to be unbound): a return code that is not
    zero and a message that names the orbital.
16. `test_not_converged_writes_no_potential`. `MAX_ITERATION 2`: a
    return code that is not zero, a record with converged = false,
    and no `numericalPot.dat`.
17. `test_no_overwrite`. A second run in the same directory changes
    nothing and ends with a return code that is not zero.
18. `test_test_modes_write_no_potential`. `LIGHT_SPEED_FACTOR 2`
    and `BARE_NUCLEUS_TEST 1` each give a record and no
    `numericalPot.dat`.

Every tolerance above is a first estimate. If a correct program
misses one, the tolerance is examined and changed with the reason
written beside it; it is not loosened to make a failure pass.

**Made by hand** under `jobs/claude/atom_rscf/`, with the results
recorded in DESIGN 28.14: iron for check 1; iron and uranium for
check 4; check 5 against the tables of Kotochigova and others, with
`vosko-wilk-nusair`, for a light, a middle and a heavy atom in each
of the three equations, the numbers copied from the NIST pages with
their address at the time; check 7, silicon and uranium with B
doubled and with R_max raised from 80 to 120, where no orbital
energy is to move by more than 1e-6 Hartree (a first estimate, set
by the first run as the tolerances above are).

### 54.15 Order of work

Each step is built and tested before the next begins. Builds go to
`jobs/claude/atom_rscf/build` with an overlay `bin` beside it, never
to a production build tree.

1. `atomicPhysics.f90` and the change to `basisContract` (54.2);
   the existing tests of `basisContract` pass.
2. The comments of `radialGrid.f90` (54.6); `atomSCF` and
   `contract` build, and the silicon `atomSCF` run writes the same
   `numericalPot.dat`, byte for byte, as `atomSCF` built from the
   source before the change. (Corrected 2026-12-23: this said "the
   shipped potential file". The shipped file was written by another
   compiler, which prints fewer digits, and no build made here
   reproduces it to the byte; the numbers agree to 4e-12 in the
   fitted potential.)
3. `atomXC.f90`, `atomXCTest.f90` and tests 1 to 4. This step
   needs `src/xcFunctionals.f90` and `xcFunctionalTest`, which are
   step 1 of PSEUDOCODE 53.7; that step is done first. Steps 1 and
   2 here do not depend on it.
4. Data, input, grid, the equations and the orbital solver, driven
   by `BARE_NUCLEUS_TEST`; tests 5 to 7, 12 and 14.
5. The potential, the main loop and the output; tests 8 to 11 and
   15 to 18.
6. Test 13 and the checks made by hand.
7. The comment in `potentialUpdate.F90` (54.5), when the work of
   PSEUDOCODE 53 is committed.

### 54.16 Things a coder could get wrong

1. **Point 1 is r = 0.** Every division by r starts at point 2. The
   arrays hold a defined number at point 1 so that nothing
   uninitialized is ever printed, but no equation reads it.
2. **`radialPoints2` is dr/di, not r^2** and not the distance to the
   next point.
3. **The second function is G for `schroedinger` and Q for the
   other two,** and they differ by a factor near 2c. Nothing outside
   `atomRadialEq.f90` may assume which it holds.
4. **The probability of `scalar` has a third term** and depends on
   the energy through M. For l = 0 the term is zero, so test 7
   cannot catch its omission. Test 11 is therefore extended: in a
   silicon `scalar` run the small weight of 2p lies between the
   small weights of the two 2p partners of the `dirac` run.
5. **Hartree, not Rydberg,** in `numericalPot.dat` (DESIGN 28.16
   point 2). Test 9 catches a factor of two.
6. **The division of electrons for `dirac` is by l and l + 1,** not
   by j and j + 1.
7. **`energyCeiling` is negative.** A bracket whose upper end is
   zero gives a decay rate of zero and a practical infinity at the
   edge of the grid.
8. **The inward formula is not the outward one read backwards.**
   Stepping from k to k-1 changes the sign of the step, which
   changes the sign of every f term and of w in the two equations.
9. **`elecPotIn` and `elecPotOut` must not be the same array** at
   any moment between the solve and the mixing.
10. **The names of the grid variables in the shared module are
    `aaWhatever` and `bbWhatever`** and stay so; only the comments
    change.

### 54.17 Found while coding step 4 (2026-12-23)

Each entry is a place where the code differs from the sections above
or adds to them. They are set down here, and not worked silently into
the text above, so that they can be read as a list and accepted or
reversed one by one.

1. **Step 4 could not be tested without the rest of the program.**
   Tests 5 to 7, 12 and 14 run `atomRSCF` and read its record, so
   the main program (54.10), the measures (54.11), the potential
   (54.9) and the output (54.12) were coded with step 4. Step 5 is
   therefore the tests 8 to 11 and 15 to 18 and whatever they show;
   the self-consistent cycle is coded and has NOT been run or tested.
2. **54.8, the stop when practical infinity is within
   `minTailPoints` of the turning point.** The text says this means
   the orbital reaches the edge of the grid and that the message
   says to raise R_max. That cannot be the cause: the turning point
   is kept `minTailPoints` inside the grid, so when the tail never
   dies practical infinity is the last point and the test passes. The
   test fails only when the tail dies within a few grid points, and
   the message coded says that the third value of `RADIAL_GRID` is
   too small. An orbital that the grid cuts off is not stopped; it is
   reported by `cut_by_grid` in the record, as 54.12 has it.
3. **54.8, the join.** The text has the join moved one point inward
   if the inward function is zero at the turning point, and a stop
   if that happens twice. Coded: a stop, with a message, if the
   inward function is not positive there. It is positive for any
   potential in which a decaying solution exists.
4. **54.7.** `energyStep` takes no orbital argument (it needs none).
   Two routines are added: `chooseEquation`, called once by the main
   program, which turns the name of the equation into a whole number
   so that the routines called at every grid point compare numbers
   and not words; and `startsAsPower`, true for the two relativistic
   equations, which is the one question `O_AtomOrbital` asks about
   the equation.
5. **54.3.** `abortRun` and `orbitalLabel` ("2p", "2p(3/2)") are
   routines of `O_AtomRSCFData`, as `abortRun` is of
   `O_ContractData`.
6. **54.9.** `allocateGridArrays` is added. `densityFromOrbitals`
   passes over an orbital that is not bound. For the kinetic energy
   of an s orbital the integrand does not vanish at the nucleus, and
   point 1 is given the value of the straight line through points 2
   and 3.
7. **54.11.** The measures of the three densities are held in
   variables of `O_AtomMeasures`, not of the data module. The peak
   is refined by a parabola drawn against the point number, and the
   formula of the grid turns the fractional point number into a
   radius.
8. **54.12.** The measures of an orbital are written in the record
   only when the final pass was made; a run that stops for an
   orbital that is not bound, or does not converge, writes the
   energies it has and no measures. Text values of the record are
   rebuilt from letters, digits, space, hyphen and underscore. The
   note of a test run is the first line of the record and, in the
   log, follows the echo of the input, which the reader has written
   by then.
9. **54.13.** `readDataSerial.f90` needs no `writeData.f90` beside
   it. `atomXC.f90` is listed before `atomInput.f90`, which uses it.
10. **54.14.** The one-electron tests use R_max = 400 / Z, since
    every length of such an atom goes as 1 / Z; A and B are 5 and 50.
    Test 14 has 32 cases and one test that its good input runs. The
    closed form of the Dirac energy is imported from
    `test_basis_contract.py`, not coded again. Largest differences
    measured, as a fraction of the size: Schroedinger energy 2.1e-9
    (limit 1e-8), mean radius 1.8e-8 (1e-7), Dirac energy 4.9e-9
    (1e-7), scalar against Dirac for s 2.6e-10 against the closed
    form (the two agree with each other to 1e-10).
11. **What the tests of step 4 do not reach**, shown by breaking a
    copy of the source under `jobs/claude/atom_rscf/mutation/`: the
    rule for the first interval of `runningIntegral` (every function
    integrated so far vanishes at the nucleus), and the relativistic
    term of `decayRate` (the start of the tail is forgotten on the
    way in, as intended). And nothing yet tests a `scalar` orbital
    with l > 0; tests 8 and 11 will.

### 54.18 Found in step 5 (2026-12-24)

The self-consistent cycle ran correctly the first time it was run:
silicon converges in 39 cycles with each of the three equations, in
under a second. Tests 8 to 11 and 15 to 18 are written and pass.
Three things differ from 54.14.

1. **Test 9, the tolerances against `atomSCF`.** 54.14 asks for 1e-6
   Hartree on the orbital energies and on the potentials. A correct
   program misses both, and the cause is the reference. With the
   third grid number doubled from 50 to 100, the silicon energies of
   `atomRSCF` move by at most 6e-8 Hartree; those of `atomSCF` move
   by up to 4.8e-6, toward `atomRSCF`'s. The shipped results were
   made at 50. Measured against them: energies within 4.6e-6,
   potentials within 1.2e-5. The test allows 1e-5 and 2e-5, with
   this reason written beside the two numbers. The runs are in
   `jobs/claude/atom_rscf/si_first/`.
2. **Test 9, where the potentials are compared.** The functionals of
   `O_XCFunctionals` and of `O_AtomXC` return zero where the density
   is below `smallThresh`, 1e-8 electrons per cubic Bohr (the
   contract of ARCHITECTURE 18.2). `atomSCF`'s functional has no
   such cut. At that density the exchange-correlation potential is
   still about -0.0038 Hartree, so the potential of `atomRSCF` has a
   STEP of that size where the density crosses 1e-8: at 12.9 Bohr
   in silicon. Shown by building a copy with the cut lowered to
   1e-40 (`jobs/claude/atom_rscf/nothresh/`): the potential beyond
   12.9 Bohr then agrees with the shipped one to 1.3e-8, and the
   orbital energies fall by about 4e-7 Hartree. The test compares
   the potentials inside that radius and checks the size and sign of
   the step outside. Whether the atom should have this step at all
   is a question for DESIGN 28.8 and 29, not settled here: TODO R47.
3. **Tests added beyond the list:** the energy of the scalar 2p and
   3p lies between those of the two Dirac partners; the charges of
   the core and valence densities are 10 and 4; test 18 also checks
   that an ordinary run does write the potential.

Measured in test 8: each doubling of the speed of light divides the
relativistic shift of every silicon orbital energy by between 4.004
and 4.060 at the first step and between 4.0000 and 4.0009 at the
last. Test 13 (with `gaussFit` and `basisContract`) and the checks
made by hand are step 6 and are not done.

### 54.19 Found in step 6 (2026-12-24)

The runs are in `jobs/claude/atom_rscf/step6/`; the numbers are in
DESIGN 28.14. Nothing in `src/atomicBasis/` was changed. Four things
bear on this section.

1. **Test 13 as written in 54.14 cannot pass, for two reasons that
   are not faults of `atomRSCF`.** It is written instead as follows.
   Silicon `scalar`: `atomRSCF`; `gaussFit` with the potential file
   on its standard input; `basisContract` with `EQUATION scalar` and
   the shipped silicon list, in the fit. Then, against the grid:
   - the core s orbitals (1s, 2s): energy to 1e-3 Hartree, mean
     radius to 1e-4 of the radius (measured 2.5e-4 and 3e-6; the
     energy is what the 30-term fit of the potential costs);
   - the core 2p: energy to 1e-4 Hartree (measured 2.9e-5, which is
     item 2 below and not the fit: with the other two equations it
     is 6e-7);
   - the valence orbitals (3s, 3p): energy to 1e-2 Hartree, and the
     mean radius of the basis SMALLER than the grid's by less than
     10% (measured 4.6e-3 Hartree and 6.8% for 3p). This is the
     Gaussian list, whose smallest exponent of 0.12 cannot follow
     the tail; the same numbers appear with all three equations. The
     1% of 54.14 would be a test of the list, which is not this
     program's.
   The test takes about 45 seconds, nearly all of it `gaussFit`.
2. **`scalar` is not the same equation in the two programs.**
   `atomRSCF` solves the equation of Koelling and Harmon (54.7);
   `basisContract` solves the Dirac problem with the matrix W
   averaged over the two j (PSEUDOCODE 51). DESIGN 28.2 says the two
   agree. They agree for l = 0 and differ for l > 0, by an amount of
   fourth order in Z/c. One electron and a bare nucleus, 2p:
   3.5e-3 Hartree at Z = 26 and 6.6 Hartree at Z = 92, where the
   Schroedinger and Dirac equations of the two programs agree to
   1e-7 of the energy. In the atoms: silicon 2p 2.9e-5, iron 2p
   2.0e-3. Not settled here; it is a question for DESIGN 25.4 and
   28.2 (TODO R49).
3. **The density of `scalar`.** `atomRSCF` builds it from the large
   and small parts together (54.7, DESIGN 28.2). The NIST tables
   build it from the large part alone. With that one change, in a
   copy that is not in the repository, `atomRSCF` gives the NIST
   scalar tables to 1e-6 Hartree; as designed it differs from them
   by 4.8e-3 Hartree in the 1s energy of silicon and 6.3 Hartree in
   that of uranium. Which density the chain wants is a question for
   DESIGN 28.2 (TODO R50).
4. **The grid and a heavy nucleus.** With the default grid the
   relativistic uranium atom is not converged to the 1e-6 Hartree
   of 54.14: orbital energies move by 4e-5 and the total energy by
   1.4e-3 when B is doubled, and by another 8e-6 and 2e-4 when it is
   doubled again. Silicon moves by 6e-8 in all three equations, and
   uranium with the Schroedinger equation by 7e-6. The cause is not
   established (TODO R51).

### 54.20 The `scalar` equation as ruled (DESIGN 28.20)

*Written 2026-12-24 for the programmer's review, after he read
DESIGN 28.20. Nothing of it is coded. It amends 54.2, 54.3, 54.4,
54.7, 54.8, 54.11, 54.12 and 54.14; where it and they disagree, this
subsection governs. `schroedinger` and `dirac` do not change.*

**54.20.1 What changes, in one paragraph.** There are four values
of `EQUATION`. `koelling_harmon` is what `scalar` was: the pair of
54.7, solved by 54.8, now a reference that writes no potential
file. `scalar` is the equation of `basisContract`: its s orbitals
are solved by that same pair and are final; each orbital with l > 0
is solved by the pair first and then, starting from the energy the
pair found, by the four equations of 54.20.5. The probability of
both is P^2 alone.

**54.20.2 The shared name** (`atomicPhysics.f90`, amends 54.2).

    equationKoellingHarmon = "koelling_harmon"

with a paragraph in the head comment: the scalar-relativistic
equation of Koelling and Harmon (1977); it agrees with "scalar" for
l = 0 and differs from it for l > 0 in the fourth order of Z/c;
`atomRSCF` offers it as a reference against published tables and
writes no potential with it; `basisContract` does not solve it. The
paragraph on "scalar" gains one sentence: it is the Dirac problem
with its matrices averaged over the two j, in both programs.
`basisContract` needs no change to refuse the new name: its input
check lists the four names it accepts (`contractInput.f90`, read
2026-12-24) and stops on any other.

**54.20.3 Data and input** (amends 54.3, 54.4).

    type orbital gains:
       pseudoFn(:)      # F of 54.20.5; allocated for "scalar" only,
                        #   zero for l = 0
    O_AtomRSCFData gains:
       isReferenceEquation          # true for "koelling_harmon"
       separateEvery     = 10       # 54.20.6
       refineFirstStep   = 1e-6     # 54.20.7, a fraction of |E|
       refineLimit       = 0.05     # 54.20.7, a fraction of |E|
       joinTolerance     = 1e-6     # 54.20.7
       nodeFloor         = 1e-10    # 54.20.7

    readAtomInput:
       EQUATION is one of schroedinger, scalar, koelling_harmon,
          dirac; the message of the check names all four
       isRelativistic = (equation is not schroedinger)
       isReferenceEquation = (equation is koelling_harmon)
       writePotential = (lightSpeedFactor == 1) and
                        (bareNucleusTest == 0) and
                        not isReferenceEquation

`buildOrbitalList` does not change: kappa and twoJ stay zero for
`scalar` and `koelling_harmon`. `orb.smallWeight` is still set to
zero there; it is now given its value by the solver (54.20.8) and no
longer by `atomMeasures.f90`.

**54.20.4 The pair** (`atomRadialEq.f90`, amends 54.7).

    equationKind:  kindSchroedinger, kindKoellingHarmon, kindDirac,
                   kindScalar
    usesKoellingHarmonPair ()   # true for kindKoellingHarmon and
                                #   kindScalar

Wherever 54.7 says "scalar" in `pairCoefficients`, `nucleusStart`,
`decayRate`, `tailRatio`, `energyStep` and `startsAsPower`, read
"usesKoellingHarmonPair". Two routines replace `probabilityAt`:

    joinWeightAt (orb, energy, r, pot, largeValue, secondValue)
       # What the integral under energyStep is taken of. It is the
       #   former probabilityAt, unchanged for all kinds: the step
       #   in energy of 54.8 is exact to first order only with the
       #   weight that belongs to the pair.
       schroedinger:  largeValue^2
       dirac:         largeValue^2 + secondValue^2
       Koelling-Harmon pair:
                      largeValue^2 + secondValue^2
                      + l(l+1) largeValue^2
                        / (2 massFactor lightSpeed r)^2

    probabilityAt (orb, largeValue, secondValue)
       # What the density is made of (DESIGN 28.20).
       dirac:        largeValue^2 + secondValue^2
       all others:   largeValue^2

In `trial` (54.8) `norm` becomes two numbers: `joinNorm`, the
integral of `joinWeightAt`, which goes to `energyStep`; and
`largeNorm`, the integral of `probabilityAt`, by which
`solveOrbital` normalizes. For `schroedinger` and `dirac` the two
are equal and nothing changes. `trial` also returns `turnPoint`,
which it has kept to itself until now.

**54.20.5 The four equations** (`atomRadialEq.f90`, new). For a
`scalar` orbital with l > 0, with L = l (l + 1), V the whole
potential and M = 1 + (E - V) / (2 c^2), DESIGN 28.20 gives two
second-order equations for P and F. They are coded as four
first-order ones, by taking with P and F the two functions

    G  =  F' - F / r
    U  =  P' - P / r  -  M G

in which the derivative of the potential, which DESIGN 28.20's
second equation contains, does not appear:

    P'  =   P / r  +  M G  +  U
    F'  =   F / r  +  G
    G'  =  -G / r  +  L F / r^2  -  2 (E - V) P
    U'  =  -U / r  +  L (P - M F) / r^2

(The last line is DESIGN 28.20's second equation: differentiate the
definition of U, put in P'' from 28.20 and F'' from the third line,
and every term with V' cancels. With L = 0 it says that U vanishes
if it is regular, and the first three lines are then the Dirac
equation with kappa = -1 and Q = G / (2 c).) The potential enters
only through V at the point, as in the pair, so a potential with a
step (TODO R47) needs no special care.

    fourCoefficients (orb, energy, r, pot, matrix)
       # matrix(4,4): the right-hand sides above for the unknowns in
       #   the order P, F, G, U. Stop with a message if M <= 0.

    fourStartExponents (orb, exponents)
       # The two powers s of 28.20 with which P rises at a point
       #   nucleus. g = (atomicNumber / lightSpeed)^2.
       #   q(s) = [s(s-1) - L + g] [s(s+1) - L] - g s
       for start = l + 1, then l:
          s = start
          repeat at most 50 times:
             s = s - q(s) / q'(s)        # Newton's method
             until the change is below 1e-14
          stop with a message if it has not settled
       # (Tried 2026-12-24 for Z = 1 to 130 and l = 1 to 3: four or
       #   five steps, and the two roots found are the two largest.)

    fourStart (orb, s, rInner, y)
       # The solution of power s at the radius rInner, scaled so
       #   that it holds no large or small number:
       a = -( s (s + 1) - L ) / (2 atomicNumber)
       y = ( a,  rInner,  s,
             ( a (s - 1) - atomicNumber s / (2 lightSpeed^2) )
             / rInner )
       # P = a r^s, F = r^(s+1), G = s r^s and U = [...] r^(s-1),
       #   each divided by rInner^s.

    fourTail (orb, energy, which, r, rInf, pot, y)
       # The two admissible solutions far out (28.20), at radius r.
       k = decayRate(energy);  M from pot
       which = 1:  P = exp(-k (r - rInf))
                   F = -2 energy P / k^2
                   G = -k F - F / r
                   U = -k P - P / r - M G
       which = 2:  P = 0
                   F = (r / rInf)^(-l)
                   G = -(l + 1) F / r
                   U = -M G

    smallShare (orb)
       # The part of an orbital that is in its small component, as
       #   a fraction of the whole, for an orbital whose P^2
       #   integrates to one:
       S = gridIntegral( [ G^2 + L F^2 / r^2 ] / (4 lightSpeed^2) )
       return S / (1 + S)

`smallShare` is the quantity `basisContract` records as
`small_weight` (`contractResults.f90`: the small coefficients
through the kinetic matrix, over 2 c^2, for a solution whose large
and small parts together have norm one).

**54.20.6 Carrying two solutions along the grid**
(`atomOrbital.f90`, new routines beside those of 54.8). The work
arrays are `outFour(point, 4, 2)` and `inFour(point, 4, 2)` with
slope arrays of the same shape: point, which of P, F, G, U, and
which of the two solutions.

    startFour (orb, energy, spin)
       # Points 2..5 of both outward solutions; point 1 is zero.
       rInner = startShrink * min(r_2,
                   atomicNumber / (2 lightSpeed^2))
       for each of the two exponents:
          y = fourStart(s, rInner)
          carry y to points 2, 3, 4, 5 exactly as startAtNucleus
             carries the pair: classical Runge-Kutta in t = ln(r),
             steps of at most startLogStep, dy/dt = r * matrix * y,
             with potentialInside for the potential
          store values and slopes

    stepFourOutward (k), stepFourInward (k)
       # The Adams-Moulton formula of 54.8 for four unknowns: the
       #   "known" part is formed for each of the four functions,
       #   and the four linear equations
       #      (identity - w matrix) y(k+1) = known       (outward)
       #      (identity + w matrix) y(k-1) = known       (inward)
       #   are solved by solveFour, for each of the two solutions.

    solveFour (matrix, rhs, solution)
       # Four linear equations by elimination with exchange of
       #   rows (the row with the largest entry in the column is
       #   used); stop with a message if a pivot is zero.

    separate (values, slopes, k, first, last)
       # Keep the two solutions from growing alike. The equations
       #   are linear, so any mixture of two solutions is a
       #   solution, and so is any mixture of their stored values
       #   and slopes at all points.
       j = the one of P, F, G, U for which
           |y1_j(k)| / ( |y1_j(k)| + |y2_j(k)| ) is largest
       lambda = y2_j(k) / y1_j(k)
       for every point from first to last, values and slopes:
          solution 2 = solution 2 - lambda * solution 1

`separate` is called every `separateEvery` points in both
directions. It is needed coming inward: the first solution of
`fourTail` grows as exp(k r) toward the nucleus and the second only
as a power, so rounding would otherwise turn the second into a copy
of the first by the time the join is reached.

**54.20.7 The second stage** (`atomOrbital.f90`).

    joinDeterminant (orb, energy, spin, turnPoint, infPoint)
           -> value, and the scaled matrix
       startFour; stepFourOutward for k = 5 .. turnPoint - 1
       fourTail for both solutions at infPoint .. infPoint - 3,
          with their slopes
       stepFourInward for k = infPoint - 3 down to turnPoint + 1
       matrix(4,4): columns  out1, out2, -in1, -in2  at turnPoint,
                    rows P, F, G, U
       divide each column by its largest |entry|, then each row
       value = determinant of the matrix (by elimination)
       # Dividing by positive numbers keeps the sign. `separate`
       #   adds a multiple of one column to another, which changes
       #   no determinant.

    refineScalar (orb, spin, turnPoint, infPoint)
       # orb.energy is the energy the pair found. turnPoint and
       #   infPoint are those of the pair's last trial and are NOT
       #   changed during this search, so that the determinant is
       #   one continuous function of the energy.
       e0 = orb.energy;  d0 = joinDeterminant(e0)
       step = refineFirstStep * |e0|
       repeat:
          for sign = -1, +1:
             e1 = e0 + sign * step
             if e1 >= energyCeiling: skip this sign
             d1 = joinDeterminant(e1)
             if d1 * d0 <= 0: bracket = (e0, e1); leave both loops
          step = 2 * step
          stop with a message if step > refineLimit * |e0|: no
             energy of the averaged equation was found near that
             of the pair; the message names the orbital
       halve the bracket, keeping the half across which the
          determinant changes sign, until its width is at most
          energyTolerance * max(1, |energy|)
       energy = the middle;  joinDeterminant(energy)

       # The mixture. Four numbers m1..m4, not all zero, with
       #   m1 out1 + m2 out2 = m3 in1 + m4 in2 at turnPoint:
       mixture = nullVector(scaled matrix), each entry then
                 divided by the factor its column was divided by
       P, F, G, U at points 2..turnPoint    = m1 out1 + m2 out2
       at points turnPoint+1..infPoint      = m3 in1 + m4 in2
       zero beyond infPoint
       mismatch = largest over P, F, G, U of
                  | (m1 out1 + m2 out2) - (m3 in1 + m4 in2) |
                  at turnPoint, over the largest of the four terms
       stop with a message if mismatch > joinTolerance

       # The guard against the wrong orbital.
       numNodes = sign changes of P between points 2 and infPoint,
                  counting only points where
                  |P| > nodeFloor * (largest |P|)
       stop with a message if numNodes /= n - l - 1; it names the
          orbital and both counts

       largeNorm = gridIntegral(P^2)
       divide P, F, G, U by sqrt(largeNorm); reverse all four signs
          if P at its first point above nodeFloor is negative
       orb.largeFn = P;  orb.pseudoFn = F
       orb.secondFn = G / (2 lightSpeed)
       orb.probability = P^2
       orb.energy = energy
       orb.smallWeight = smallShare(orb)

    nullVector (matrix) -> vector
       # For a 4 by 4 matrix whose determinant is zero to rounding:
       #   eliminate with exchange of rows AND columns (the largest
       #   remaining entry is the pivot each time); after three
       #   steps set the unknown of the last column to 1 and solve
       #   back for the other three; undo the exchange of columns.

    solveOrbital (orb, spin)        # 54.8, with this at its end
       ... the search of 54.8, which leaves the pair's solution,
           normalized by largeNorm, in orb ...
       if the kind is kindKoellingHarmon, or kindScalar with l = 0:
          orb.smallWeight = 1 - largeNorm / joinNorm
       if the kind is kindScalar and l > 0:
          refineScalar (orb, spin, turnPoint, infPoint)
       if the kind is kindDirac:
          orb.smallWeight = 1 - gridIntegral(largeFn^2)
       # schroedinger: zero, as buildOrbitalList left it.

For a `scalar` orbital `secondFn` is G / (2c) whatever l is: for
l = 0 the pair's second function Q is that quantity (54.20.5), so
the orbitals file has one meaning for the column.

**The cost.** Each energy of the second stage carries four
solutions of four functions along the grid, about sixteen times the
work of one trial of the pair, and the halving takes some thirty
energies. A self-consistent uranium atom has eleven orbitals with
l > 0 and some fifty cycles. It is to be measured at the first run;
if it is too slow the halving is replaced by a method that uses the
size of the determinant and not only its sign, which this section
would then be amended to say.

**54.20.8 Measures and output** (amends 54.11, 54.12).

- `atomMeasures.f90`: the lines that compute `smallWeight` are
  removed; the solver sets it (54.20.7). Every other measure is
  taken from `orb.probability` as now, which for `scalar` and
  `koelling_harmon` is now P^2.
- `atomOutput.f90`, the record: `probability` in `[measures]` is
  "large and small parts together" for `dirac` and "large part
  alone" for the other three. (It is written as the first for every
  equation today, which is wrong for `schroedinger`.)
  `reference_only` is true if the functional is a reference
  functional or the equation is `koelling_harmon`, and a new entry
  `reference_equation` (true or false) says which.
- `writeTestNote`: a third note, for `koelling_harmon`: the
  equation is a reference, no potential file is written, and a
  basis is made with `scalar`. The record's first line is the
  `# NOTE:` comment for it as for the two test switches.
- The log's table of orbitals and the orbitals file do not change
  their layout.

**54.20.9 Seam inventory.** What the new code takes from the code
that exists, read in the source on 2026-12-24:

- **`orb.energy` at entry to `refineScalar`:** the pair's converged
  energy, set by the search of `solveOrbital`.
- **`turnPoint`:** found in `trial`, where it is a local variable
  today; it becomes an output of `trial`.
- **`infPoint`:** already an output of `trial`.
- **The potential at a grid point:** `totalPotential(i, spin)` of
  `atomRadialEq.f90`, unchanged.
- **The potential inside point 5:** `potentialInside(r, spin)` of
  `atomOrbital.f90`, unchanged; `startFour` uses it as
  `startAtNucleus` does.
- **`radialPoints`, `radialPoints2`:** `O_RadialGrid`; the second
  is dr/di, which turns a derivative in r into a slope in the point
  number, as in `slopesAt`.
- **The Adams-Moulton weights:** the parameters `amNew` and
  `amBack0` to `amBack3` of `atomOrbital.f90`, reused.
- **`orb.probability`:** written by `trial` today; for `scalar`
  with l > 0 it is written again by `refineScalar`.
- **The density:** `densityFromOrbitals` of `atomPotential.f90`
  reads `orb.probability` and nothing else of the orbital; it does
  not change.
- **`orb.smallWeight`:** computed in `atomMeasures.f90` today and
  set to zero in `buildOrbitalList`; the computation moves to the
  solver.
- **`orb.secondFn`:** read by `writeOrbitalsFile` and, for
  `schroedinger` only, by `kineticAndNuclearEnergy`. Its meaning
  for `scalar` is stated in 54.20.7.
- **The work arrays:** allocated in `prepareArrays` on first use;
  the four new ones are allocated there, for `scalar` only.
- **`writePotential`:** set once in `readAtomInput` and read by
  the main program; it gains the third condition.
- **`isReferenceOnly(functionalName)`:** of `O_AtomXC`, read by
  `writeRecordFile`, where it is joined with
  `isReferenceEquation`.

Nothing in `atomPotential.f90`, `atomGrid.f90`, `atomXC.f90` or the
main program's cycle changes.

**54.20.10 Tests** (amends 54.14). The NIST numbers are those of
the pages named in DESIGN 28.14, copied 2026-12-24 into the test
file with the address.

19. `test_scalar_matches_basis_contract_on_a_bare_nucleus`. One
    electron, `BARE_NUCLEUS_TEST 1`, `scalar`, Z = 26 and 92, the
    orbitals 2p, 3d and 4f: against `basisContract` with `scalar`,
    no fitted potential, no cut-off on the nucleus and the 40
    Gaussians of its own one-electron test: to 1e-6 of the energy.
    (The equations of 54.20.5 solved by another method gave 1e-7:
    DESIGN 28.20.) This is the test that the four equations are
    the averaged problem.
20. `test_against_nist`. Silicon and iron with `vosko-wilk-nusair`
    and B = 100; `schroedinger` against the tables' LDA, `dirac`
    against RLDA and `koelling_harmon` against ScRLDA, the last
    two with `EXCHANGE_RELATIVISTIC 1`: the total energy and every
    orbital energy to 5e-6 Hartree (measured: 1.1e-6 or better).
    Uranium is left to the checks by hand because the tables' speed
    of light differs from ours.
21. `test_reference_equation_writes_no_potential`. The silicon
    `koelling_harmon` run of test 20: no `numericalPot.dat`; the
    record has `reference_only` and `reference_equation` true and
    begins with the note. And `basisContract` given
    `EQUATION koelling_harmon` stops with a return code that is not
    zero.
22. `test_scalar_density_is_the_large_part`. Silicon `scalar`: the
    record's `probability` is "large part alone"; from the orbitals
    file, the integral of the square of the first column of each
    orbital is 1 to 1e-8; `small_weight` of every orbital is
    between 0 and 1e-2; the charge is conserved as in test 10.

Changed:

- Test 13 (54.19 item 1): the core 2p tolerance returns from 1e-4
  to 1e-5 Hartree. Measured with a prototype of 54.20.5 to 54.20.7
  on the grid: 5.7e-7.
- Test 11: the comparison of the `scalar` 2p small weight with its
  two Dirac partners is kept if the first run confirms it. The
  quantity is no longer computed the same way for the two
  equations, and whether it still lies between them is not known
  until then.
- The refusals of test 14: the message for a wrong `EQUATION`
  names four values.
- `DEFAULT_SETTINGS` and the tests that loop over the equations
  (8, 10, the scalar-between-partners test) keep `scalar` and do
  not add `koelling_harmon`, which has tests 20 and 21.

By hand afterwards, into DESIGN 28.14: the chain of check 4 again
for iron and uranium with `scalar`; expected from the prototype,
iron 2p within 1e-4 and uranium 2p within 3e-4 of `basisContract`
(they were 2e-3 and 5.4).

**54.20.11 Order of work.**

1. The name, the input, the two norms, `probabilityAt` as P^2 for
   the pair, `smallWeight` in the solver, the record and the note
   (54.20.2 to 54.20.4 and 54.20.8), with `scalar` still solved by
   the pair alone. Tests 20, 21 and 22 pass at this step, and it
   is the point at which the NIST scalar tables are first met by
   the repository's own code.
2. The four equations and the second stage (54.20.5 to 54.20.7).
   Tests 19 and 13, and every earlier test of `scalar`.
3. The checks by hand, DESIGN 28.14, and TODO R49 and R50.

Builds and runs as 54.15 says: `jobs/claude/atom_rscf/`.

**54.20.12 Found while preparing this subsection.** The method was
tried before it was written, in `jobs/claude/atom_rscf/scalar_avg/`
(`grid_proto.py`: the four equations by the Adams-Moulton formula
on the program's own grid, in the potentials of the silicon, iron
and uranium atoms of step 6). It tried the equations, the two
starts, `separate`, the determinant and the search for the energy.
It did NOT try the mixture, `nullVector`, the count of nodes or the
normalization, which are specified here without having been run.
Three things came of it.

1. It works as stated: with B = 50, 100 and 200 the iron 2p energy
   changes by 1e-7, and with `separate` called every 10 or every 40
   points not at all.
2. **The fit of the potential matters far more for `scalar` p
   orbitals than for any other.** In the potential on the grid the
   iron 2p energy is -25.623320; in the 30-Gaussian fit of that
   potential, which is what `basisContract` is given, the same
   method gives -25.623418, and `basisContract` with a long list of
   Gaussians gives -25.623418 too (they agree to 1e-8). So 9.7e-5
   Hartree is the cost of the fit for this orbital. For the two
   Dirac 2p orbitals of iron in the same fit it is 1e-7. The fit
   is poorest closest to the nucleus (0.1 Hartree at the first grid
   points), and the averaged equation, unlike the others, has a
   solution for l > 0 that rises there one power of r more slowly.
   It is the reason for the 1e-4 expected of iron above, and it
   bears on how well the potential must be fitted near the nucleus
   when `scalar` is the equation of the chain. Not pursued here.
3. A run with `vosko-wilk-nusair` writes a potential file today,
   although DESIGN 28.8 says that no basis is to be made with it
   (it leaves the refusal to the driver that does not exist yet).
   DESIGN 28.20 says that a `koelling_harmon` run is a reference
   "in the sense of 28.8" and writes no potential; the two
   reference kinds therefore differ in this, and 54.20.3 follows
   28.20 for the equation and leaves the functional as it is.

**54.20.13 Things a coder could get wrong.**

- Using P^2 as the weight under `energyStep`. The search still
  converges, slowly; nothing fails. `joinNorm` is the old weight.
- Changing `turnPoint` or `infPoint` between energies of the
  second stage. The determinant then jumps and the halving can
  close on a jump.
- Forgetting the slopes in `separate`. The next Adams-Moulton step
  then mixes a new solution with the history of the old one.
- Scaling the mixture by the wrong factors: `nullVector` works on
  the matrix whose columns were divided, so each entry of its
  result is divided by its own column's factor, not multiplied.
- Starting the second outward solution with P = 1. For the
  exponent near l the value of a is small and can be zero; F is
  the function that is set to a fixed size there.
- Counting a node in the far tail, where P is the difference of
  two numbers that have both died away. Hence `nodeFloor`.
