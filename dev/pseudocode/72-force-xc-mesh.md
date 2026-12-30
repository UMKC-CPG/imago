## 72. The Force on the Atoms: the Exchange-Correlation Mesh

**Status: coded 2026-12-30; the checks of 72.6 hold, with the
finding recorded there that the energy this term differentiates
is not a smooth function of the positions (task F29).**

Implements DESIGN 44.4, parts B and C (form 1 of term 7 on the
mesh), 44.7 (the computation), 44.8 (the two checks of every
run) and 44.9 (the term a functional of the gradient adds).
Part A of form 1, and form 2, are weights on the overlap
derivative and are in PSEUDOCODE 71. Parent architecture:
ARCHITECTURE 20.5: the derivative of a term lives beside the
term, so everything here is in `exchCorr.f90`, module
`O_ExchangeCorrelation`. The stage of PSEUDOCODE 70 calls one
routine of this section.

Lengths are in bohr and energies in hartree throughout.

### 72.1 What the Section Adds and Changes

- **New:** `exchCorrMeshForce` (72.4), the pass over the mesh
  with derivatives. It returns the force of parts B and C on
  each site, and `v_core`, the fit of the exchange-correlation
  potential at the core density, which form 2 needs.
- **Changed:** `gatherRayBounds` and `findRayLengths` each gain
  two optional results: for every dividing plane, the site it
  belongs to and its fraction f (72.3). The two setup routines
  do not ask for them and are otherwise untouched.

The first version always makes the whole pass, because both
forms of term 7 are wanted in every run until they have been
compared (DESIGN 44.1). The shorter pass of DESIGN 44.7, step 5,
for a run that wants form 2 alone, is not in the first version.

### 72.2 What the Section Takes from the Running Program

Read from the code on 2026-12-30 at commit `4c25018`:
`exchCorr.f90` in full (as PSEUDOCODE 69 left it),
`makeExchCorrPot` with its two contained routines
(`scfExchCorrPot.F90`), and the interface of
`evaluateFunctional` (`xcFunctionals.f90`).

- **The charges and the fitted lists:** `q_tot`, `q_core`,
  `e_tot`, `e_core`, members of `forceInputs` (PSEUDOCODE 70.3),
  passed in by the stage.
- **S** (`potAlphaOverlap`). `releaseUpdateArrays` has released
  the array of `O_ElectroStatics` by the time the stage runs.
  The routine reads S again from the setup file into an array of
  its own: dataset `potAlphaOverlap_did`, dimensions `potPot`,
  of `O_SCFElecStatHDF5`, as `fitValenceCharge` reads it in
  every iteration. The handle is open through the cycle.
- **M** (`exchCorrOverlap_did`, dimensions `potPot`, of
  `O_SCFExchCorrHDF5`). `makeECMeshAndOverlap` fills and stores
  the UPPER triangle only; below the diagonal the stored matrix
  is zero. `solveDPOSVX` reads the upper triangle, so a solve
  needs nothing more. The check of 72.4, step 5, multiplies by
  M and so fills the lower triangle from the upper first.
- **The stored mesh of each site:** `numPoints_did (site)`
  (dimensions `numPoints`), `radialWeight_did (site)` (`points`)
  and `exchRhoOp_did (site)` (`potPoints`), of
  `O_SCFExchCorrHDF5`; read by `makeExchCorrPot` and by
  `measureConvergence` in every iteration, so the handles are
  open. `exchRhoOp (term, point, 1)` is the sum of the Gaussian
  of that term over the sites of its type and their images.
  When the setup ran with `GGA == 1` (of `O_Potential`) there
  are three more values, `(term, point, 2:4)`: the same sum with
  each Gaussian multiplied by the x, y and z components of the
  vector FROM ITS CENTRE TO THE POINT. The arrays `radialWeight`
  and `exchRhoOp` of the module are released by
  `measureConvergence`; the routine allocates its own, as
  `makeExchCorrPot` does, of length `maxNumRayPoints` (of the
  module; set by `getECMeshParameters` on the root process).
- **How the cycle forms the density and its gradient at a
  point** (`formMeshDensities`): `rho_X = sum_k q_X,k exchRhoOp
  (k, p, 1)`, set to zero where negative; and `grad rho_X = -2
  sum_k alpha_k q_X,k exchRhoOp (k, p, 2:4)` with `alpha_k` from
  `potAlphas` of `O_Potential`. The gradient is formed from the
  sums as they are, whether or not the density was cut off.
- **How the cycle calls the functional**
  (`evaluateFunctionalOnMesh`): `evaluateFunctional
  (xcFunctional, numPoints, totalRho, spinDiffRho,
  exchCorrEnergy, potUp=, potDown=, gradSqTotal=,
  gradTotalDotSpin=, gradSqSpin=, energyByGradSqTotal=,
  energyByGradTotalDotSpin=, energyByGradSqSpin=)`. `potUp` and
  `potDown` are given together or not at all, and so are the
  three gradient inputs and the three derivative outputs.
  Without spin the cycle passes an array of zeros for
  `spinDiffRho` and for the two gradient inputs that involve the
  spin. For the core density it asks for the energy alone.
  `functionalUsesGradient (xcFunctional)` says whether the
  gradient group is wanted.
- **How the cycle forms the mesh sums of the potential,** for
  term k at point p of weight w: `w potUp g_k` and, for a
  functional of the gradient, also `- 4 w energyByGradSqTotal
  alpha_k (grad rho . exchRhoOp (k, p, 2:4))`. That second piece
  is the integration by parts of DESIGN 41. The fit at the core
  density is made the same way.
- **The walk that sums the Gaussians at a point**
  (`makeECMeshAndOverlap`), which part B repeats. For point
  position `x` and site l: `sep = x - cartPos (l)`,
  `findLatticeVector (sep, latticeVector)`, `offset = sep -
  latticeVector`. With `limit = logElecThresh / (smallest
  exponent of the type of l)` and `limitPlus = limit + |offset|^2
  + 2 sqrt (limit |offset|^2)`:

      for cell m = 1 .. numCellsReal:
         if cellSizesReal (m) > limitPlus: leave the loop
         d (:) = offset (:) - cellDimsReal (:, m);  d2 = |d|^2
         if d2 > limit: skip this cell
         for Gaussian n of the type, in order of rising exponent:
            if alpha_n d2 > logElecThresh: leave this loop
            add exp (-alpha_n d2) to term (first term of type + n)

  d is the vector from the centre of the Gaussian to the point.
  The first term of the type of site l is found, as there, by
  counting the Gaussians of the types met so far
  (`potSites (l)%firstPotType`).
- **The position of a point of site i:** `potSites (i)%cartPos`
  less the lattice vector that `findLatticeVector` returns for
  it, plus radius times direction.
- **The mesh rules:** `findRayLengths` and `layOutRay`
  (PSEUDOCODE 69), with `maxRadius = sqrt (rSampleOut /
  minPotAlpha)`, `minRadius = sqrt (rSampleIn / (largest exponent
  of the type))`, half the covalent radius of the type, and
  `weightFactor = (1 - rSampleSpace) / sqrt (rSampleSpace)`, as
  the two setup routines form them.
- **The dividing planes** (`gatherRayBounds`): for site i and
  another site with a covalent radius, `f = c_i / (c_i +
  c_other)`; with `sep = cartPos (other) - cartPos (i)` reduced
  by its nearest lattice vector to `minSepVector`, the plane of
  the image at cell L is `b = f (minSepVector + cellDimsReal (:,
  L))`. Planes with `|b|^2 >= maxRadiusSqrd` or `|b|^2 <=
  smallThresh` are not kept. The images of site i itself are
  among them.
- **Directions and settings:** `angSampleVectors`,
  `numSampleVectors`, `angSampleWeights`, `rSampleIn`,
  `rSampleOut`, `rSampleSpace` of the module; held until
  `cleanUpExchCorr`, which `cleanUpSCF` calls after `mainSCF`
  returns.
- **The solver:** `solveDPOSVX (N, NRHS, A, LD, B, INFO)`.
- **Where it runs:** the mesh is laid out on the root process
  alone in the setup, and this routine runs there too (DESIGN
  44.7).

### 72.3 The Planes Learn Whose They Are

```
subroutine gatherRayBounds (siteIndex, maxRadius, maxRadiusSqrd,
      boundVectors, boundDistSqrd, numBounds, boundSite,
      boundFraction)

   optional, allocatable, inout:
      integer boundSite (:)       the potential site whose image
                                  stands behind each plane
      real    boundFraction (:)   the fraction f of each plane
```

Where the routine stores a plane it also stores, if the two
arrays were given, `otherSite` and `covalentRadiusFactor`; where
it makes the first two arrays longer it makes these longer in
the same way. `findRayLengths` gains the same two optional
arguments and passes them on. A caller that gives one gives
both; the routine stops with a message otherwise.

**Older sections that this change adds to,** to be brought up to
date in the commit that codes it: PSEUDOCODE 49.4, which governs
`gatherRayBounds` (DESIGN 23), and PSEUDOCODE 69.3, which governs
`findRayLengths`. Each gains the two optional arguments in its
interface and a sentence that they are for the force. Which
images bound a ray, the subject of both sections, is not
changed.

### 72.4 `exchCorrMeshForce`

```
subroutine exchCorrMeshForce (chargeTotal, chargeCore,
      xcEnergyTotal, xcEnergyCore, forceMesh, xcPotCore)

   in:   chargeTotal, chargeCore (potDim)       q_tot, q_core
         xcEnergyTotal, xcEnergyCore (potDim)   e_tot, e_core
   inout: forceMesh (dim3, numPotSites)   parts B and C, ADDED to
   out:  xcPotCore (potDim)               v_core
```

Two charges are carried throughout, the total and the core, and
every quantity that exists once for each carries an index X of
extent 2 with the sign `+1` for the total and `-1` for the core.
A spin-polarized force will add a spin index beside it (DESIGN
44.10); the arrays are declared with that index, of extent one,
from the first version.

**Step 1. Settings.**

```
usesGradient = functionalUsesGradient (xcFunctional)
if usesGradient and GGA /= 1:
   stop: the setup did not store the gradient values
numOpValues = 4 if GGA == 1, else 1
maxRadius, maxRadiusSqrd, weightFactor as in the setup
allocate the work arrays (72.2), the plane arrays with room for
   64 planes to start, and the mesh sums
meshSumEnergyTotal (:) = 0      -- of eps (rho_tot), for step 5
meshSumPotCore (:)     = 0      -- of the potential at rho_core
```

**Step 2. The second list of coefficients** (DESIGN 44.4).

```
read S from potAlphaOverlap_did;  read M from exchCorrOverlap_did
rightSides (:, X) = matmul (S, q_X)             for X = 1, 2
call solveDPOSVX (potDim, 2, M, potDim, rightSides, info)
if info /= 0: stop with a message naming this step
lambda (:, X) = rightSides (:, X)
read M again (the solver is not relied on to leave it), and
   fill its lower triangle from its upper
```

**Step 3. The pass.** For each potential site i whose type has a
covalent radius (`>= smallThresh`):

```
3a. Lay the mesh of the site out again.
    siteOrigin = cartPos (i) - (its nearest lattice vector)
    call findRayLengths (i, maxRadius, maxRadiusSqrd, boundVectors,
          boundDistSqrd, rayLength, rayEndPlane, boundSite,
          boundFraction)
    numSitePoints = 0
    for each direction j:
       call layOutRay (rayLength (j), minRadius, covRadiusHalf,
             weightFactor, numOnRay, numOrdinary, rayPointRadius,
             rayPointWeight)
       firstPointOfRay (j) = numSitePoints + 1
       for m = 1 .. numOnRay:
          p = numSitePoints + m
          pointPosition (:, p) = rayPointRadius (m)
                * angSampleVectors (:, j) + siteOrigin (:)
          laidOutWeight (p)  = rayPointWeight (m)
          lengthFraction (p) = rayPointRadius (m) / rayLength (j)
       numSitePoints += numOnRay
       lastPointOfRay (j) = numSitePoints

3b. Read the stored mesh of the site: numRayPoints, radialWeight,
    exchRhoOp. Check the mesh laid out against it (DESIGN 44.8):
       numSitePoints == numRayPoints
       abs (laidOutWeight (p) - radialWeight (p))
             <= 1e-12 * radialWeight (p)          for every point
    and stop with the site, the point and both numbers if not.

3c. The functions at each point. For p = 1 .. numRayPoints and
    X = 1, 2, with g (k) = exchRhoOp (k, p, 1):
       rho (p, X) = sum_k q_X (k) g (k);  cut (p, X) = (rho < 0)
       if cut: rho (p, X) = 0
       Lam (p, X) = sum_k lambda (k, X) g (k)
       Fit (p, X) = sum_k e_X (k) g (k)
       if GGA == 1:
          gradRho (:, p, X) = -2 sum_k potAlphas (k) q_X (k)
                              * exchRhoOp (k, p, 2:4)
          gradSq (p, X) = sum (gradRho (:, p, X)**2)

    Two calls of the functional for the site, one for each X, each
    asking for the energy AND the potentials (and, if
    usesGradient, giving gradSq and asking for the derivative
    with respect to it), with zeros where the cycle gives zeros:
       eps (p, X), potUp (p, X) [, energyByGradSq (p, X)]

    Then for each point and X:
       res (p, X) = eps (p, X) - Fit (p, X)
       if rho (p, X) > 0:
          epsByRho (p, X)    = (potUp (p, X) - eps (p, X)) / rho (p, X)
          epsByGradSq (p, X) = energyByGradSq (p, X) / rho (p, X)
       else:
          epsByRho (p, X) = 0;  epsByGradSq (p, X) = 0
       (epsByGradSq is zero throughout when not usesGradient)

    The number each term carries at each point (DESIGN 44.4):
       C (k, p) = radialWeight (p) * sum over X of sign (X) *
             [ res (p, X) lambda (k, X)
               + Lam (p, X) ( epsByRho (p, X) q_X (k) - e_X (k) ) ]

    The mesh sums that ride on the pass:
       meshSumEnergyTotal (k) += radialWeight (p) eps (p, 1) g (k)
       meshSumPotCore (k)     += radialWeight (p) * [ potUp (p, 2) g (k)
             - (if usesGradient) 4 energyByGradSq (p, 2)
               potAlphas (k) sum (gradRho (:, p, 2)
                                  * exchRhoOp (k, p, 2:4)) ]

3d. Part B. For each point p, with pointGradient (:, p) = 0 and
    gaussCheck (:) = 0, walk the sites l and their cells exactly
    as the setup does (72.2). For each Gaussian n the walk adds,
    with k its term, d the vector from its centre to the point,
    and gauss = exp (-alpha_k d2):

       gaussCheck (k) += gauss
       t (:) = C (k, p) * 2 alpha_k gauss * d (:)
       if usesGradient:
          for X = 1, 2:
             -- J . grad rho, J the second derivatives of the
             --   Gaussian (DESIGN 44.9):
             curvature (:) = -2 alpha_k gauss * ( gradRho (:, p, X)
                   - 2 alpha_k d (:) sum (d (:) * gradRho (:, p, X)) )
             t (:) -= 2 radialWeight (p) sign (X) Lam (p, X)
                   * epsByGradSq (p, X) q_X (k) * curvature (:)

       pointGradient (:, p) -= t (:)
       if l /= i:
          derivative (:, l) += t (:)
          derivative (:, i) -= t (:)

    After the walk for the point, the second check of DESIGN 44.8:
       abs (gaussCheck (k) - exchRhoOp (k, p, 1))
             <= 1e-12 * max (exchRhoOp (k, p, 1), 1e-30)
    for every term, and stop with the site, point and term if not.

3e. Part C. For each direction j with rayEndPlane (j) /= 0:
       n = boundSite (rayEndPlane (j))
       if n == i: next direction      (a plane of the site's own image)
       lengthSlope = 0
       for p = firstPointOfRay (j) .. lastPointOfRay (j):
          lengthSlope += (3 / rayLength (j)) * radialWeight (p)
                * sum over X of sign (X) Lam (p, X) res (p, X)
          lengthSlope += lengthFraction (p)
                * sum (angSampleVectors (:, j) * pointGradient (:, p))
       b = boundVectors (:, rayEndPlane (j))
       f = boundFraction (rayEndPlane (j))
       bDotU = sum (b * angSampleVectors (:, j))
       lengthByPosition (:) = f * ( 2 b (:) bDotU
             - sum (b**2) angSampleVectors (:, j) ) / bDotU**2
       derivative (:, n) += lengthSlope * lengthByPosition (:)
       derivative (:, i) -= lengthSlope * lengthByPosition (:)
```

`derivative` is the derivative of the energy with respect to the
position of each site, gathered over the whole pass.

**Step 4. The force.** `forceMesh (:, s) -= derivative (:, s)`
for every site.

**Step 5. After the pass** (DESIGN 44.7, step 4).

```
-- The held lists must be those of the mesh just walked.
product (:) = matmul (M, xcEnergyTotal)
if any abs (product (k) - meshSumEnergyTotal (k))
      > 1e-8 * maxval (abs (meshSumEnergyTotal)):
   stop: "the exchange-correlation lists handed to the force are
          not those of this mesh", with the worst term and both
          numbers

-- The fit of the potential at the core density.
call solveDPOSVX (potDim, 1, M, potDim, meshSumPotCore, info)
if info /= 0: stop with a message naming this step
xcPotCore (:) = meshSumPotCore (:)

release everything the routine allocated
```

**Notes.**

1. **A density that was cut off at zero** does not change with a
   small move (DESIGN 44.5), so both derivatives of `eps` are
   taken as zero there. Its `res` and `Lam` still enter, because
   the fit and the weight at that point still change.
2. **The Gaussians of the point's own site** enter
   `pointGradient`, since in part C the point moves and its site
   does not, and do not enter part B, since there they move
   together (DESIGN 44.4). A site whose type has no covalent
   radius has no mesh and bounds no ray, and still receives
   force through part B as a site l.
3. **A ray that reaches `maxRadius`** (`rayEndPlane == 0`) does
   not change length when an atom moves and gives nothing in
   part C. Its points still take part in part B.
4. **The tolerance of step 5** is a first value. The fitted list
   came from a solve with M, whose residual depends on how well
   M is conditioned; the first runs of the check show whether
   1e-8 is realistic, and the value is set from that evidence.
5. **Cost.** Step 3d has the loops of `makeECMeshAndOverlap`
   with a few more multiplications in the innermost, so the pass
   costs about what laying out the mesh cost in the setup, once
   (DESIGN 44.7).

### 72.5 How the Stage Calls the Routine

In step 6 of `computeForce` (PSEUDOCODE 70.6), before the call
of PSEUDOCODE 71 so that `v_core` exists for form 2:

```
call exchCorrMeshForce (forceInputs%total, forceInputs%core,
      forceInputs%xcEnergyTotal, forceInputs%xcEnergyCore,
      workXCMesh, xcPotCore)
forceByTerm (:, s, termXCMesh) += workXCMesh (:, s)
termPresent (termXCMesh) = .true.
```

The stage then makes `xcPotCore` into weighting 5 of the overlap
derivative (PSEUDOCODE 71.7); weightings 4 and 5 of
`fittedChargeForce` together fill `termXCExact`.

### 72.6 Checks

Under `jobs/claude/force_xc_mesh/`. On `16_water_100`, hydrogen
2 moved along x, at the settings ruled 2026-12-29, unless said
otherwise. The numbering is that of DESIGN 44.11.

- **(1), (2) In every run:** the checks of steps 3b, 3d and 5.
  Once: the ray lengths the routine finds against those the
  engine prints with `PRINT_XC_MESH`.
- **(3) The reference runs** unchanged byte for byte after the
  change of 72.3, against `jobs/claude/one_call/runs_baseline`.
- **(5) The length of a ray:** `lengthByPosition` against a
  five-point difference of the printed ray lengths of displaced
  setups, for a ray ended by a plane of the moved atom.
- **(6) Form 1 whole:** `termXCOverlap + termXCMesh` on hydrogen
  2 against minus the slope of the exchange-correlation energy
  recomputed at fixed coefficients from displaced setups. The
  slope note 3 measured is +0.064260, so the force is -0.064260.
  The agreement expected is set by the first run of the test
  (ruled 2026-12-29).
- **(7) The sum over the atoms** of `termXCOverlap + termXCMesh`
  is zero to rounding; so is the sum of `termXCMesh` alone,
  since every contribution of parts B and C is added to one site
  and taken from another.
- **(8) Form 2:** no pass or fail. Reported: its difference from
  form 1 and from the finite difference, and the sum of its
  forces, at 100, 400 and 1600 directions.
- **(9) Oxygen moved:** (6) and (8) again.
- **A functional of the gradient, second** (ruled 2026-12-30):
  after all of the above pass with a functional of the density
  alone, (6), (7) and (8) again on water with `pbe`, naming the
  radial spacing the run used (DESIGN 44.9).

**Results (2026-12-30).** Runs, decks and tools are in
`jobs/claude/force_xc_mesh/` (`slope_one.sh` makes one check;
its output is the `slope_*.txt` file of the same name).

*How check (6) was made.* The probe engine writes the
coefficient lists the force was computed with. One atom is moved
by -2h, -h, +h, +2h, the setup is run at each position, and the
energy `q_tot . S . M^-1 b_tot - q_core . S . M^-1 b_core` is
formed from what each setup stored, with those lists and with
the engine's own module of functionals (`eps_driver`). Minus its
five-point slope is held against `termXCOverlap + termXCMesh`.

*The energy is not smooth, and the check has to be made where it
is.* A scan of 25 positions 0.0005 bohr apart
(`scan_16_water_100_s2x_d0.0005.txt`) shows steps of about 5e-9
hartree in the energy. They have two causes. A ray that changes
length gains or loses a point (known since PSEUDOCODE 69). And
the fitted core density is negative at most points of the
hydrogen meshes (2240 of 2796 on hydrogen 2), while the
functional returns zero below a density of 1e-10: each time a
point passes that threshold its energy appears in one step.
Across such a step a difference formula is wrong by 1e-6 to
1e-5, and by more as h is made smaller. The check script
reports both events for the positions it read. The derivative
coded here is the derivative between the steps. Whether the
steps are acceptable in the energy is a question for DESIGN 44
and is task F29.

| check | deck | moved | h (bohr) | engine less five-point slope |
|---|---|---|---|---|
| (6) | water, H2 at -0.003 | H2 x | 0.0005 | 3e-11 |
| (6) | the same | H2 x | 0.00025 | -6e-11 |
| (6) | the same | H2 y | 0.00025 | -2e-10 |
| (6) | the same | H2 z | 0.00025 | -1e-10 |
| (6), one threshold passed | the same | H2 x | 0.001 | -5e-8 |
| (6), steps in the stencil | `16_water_100` | H2 x | 0.005 | 3e-6 |
| pbe (6) | water with `pbe`, H2 at -0.003 | H2 x | 0.0005 | 2e-11 |
| pbe (6) | the same | H2 y | 0.0005 | -3e-9 |
| pbe (6) | the same | H2 z | 0.0005 | 4e-10 |

"Water, H2 at -0.003" is `16_water_100` with hydrogen 2 moved by
-0.003 bohr along x and converged to 1e-9
(`decks/16_water_100_h2x_minus0p003`); it was chosen because the
scan is free of steps around it. The `pbe` deck is the same with
`XC_CODE 200`; both use the radial spacing 0.8 and 100
directions.

- **(1), (2)** hold in every run made: water, water with `pbe`,
  quartz (`15d_quartz_100_whole`), KNbO3 (`07_knbo3_100_whole`),
  and water at 400 and 1600 directions. The 300 ray lengths the
  routine finds on water equal those the same run prints with
  `PRINT_XC_MESH` in every digit (`16_water_100_printed`). No
  run came near the tolerance 1e-8 of step 5, which stands.
- **(3)** All 24 reference runs give the three data files byte
  for byte (`rerun_setup.log`); the main output differs only by
  the line that the repair of BUG-039 added. The stored meshes
  of four of them are identical under `h5diff`.
- **(5)** Of the 87 rays whose length depends on hydrogen 2, the
  largest difference between `lengthByPosition` and the
  five-point slope of the printed lengths is 2e-8 at h = 0.005
  and below 1e-8 at h = 0.0005; the 213 other rays do not change
  (3e-13). At 400 and 1600 directions one ray in each run
  changes the plane that ends it inside the stencil and stands
  out, as it must.
- **(6)** The engine gives -0.0642607199 on the reference deck
  (xc-overlap -0.4055751808, xc-mesh +0.3413144609). The number
  of F15 was -0.064260.
- **(7)** The sums over the atoms of xc-mesh, and of form 1, are
  1e-15 on water, 6e-14 on quartz and 1e-14 on KNbO3.
- **(8)** Form 2 on hydrogen 2 along x, beside form 1:

  | directions | form 1 | form 2 | sum of form 2 over the atoms (y) |
  |---|---|---|---|
  | 100 | -0.064256 | -0.097523 | 0.51135 |
  | 400 | -0.074471 | -0.097656 | 0.51223 |
  | 1600 | -0.073524 | -0.097671 | 0.51221 |

  Form 2 hardly changes with the number of directions and stays
  0.023 to 0.033 from form 1; its forces do not sum to zero by
  half a hartree per bohr on water. Form 1 moves by 0.010
  between 100 and 400 directions, which is the dependence on the
  mesh that F14 is about. With `pbe` at 100 directions form 2 is
  -0.104852 against -0.064638. On quartz the sum of form 2 is
  1e-7 and on KNbO3 1e-15, by the symmetry of those cells.
- **(9) Oxygen moved** could not be checked by a difference: one
  point of the mesh of hydrogen 3 lies where the core density
  passes the threshold, inside every stencil down to h = 2e-5,
  and the difference (1e-5 to 7e-5) grows as h shrinks. The same
  holds for hydrogen 3 moved. The force on the oxygen is minus
  the sum of the other two by construction of the routine, and
  the energy has that property exactly, so the oxygen is checked
  only as far as both hydrogens are; hydrogen 3 is not. This gap
  closes with F29.
- **Two processes:** the force of water from the MPI engine on
  two processes equals that of the serial engine in every digit
  printed.
