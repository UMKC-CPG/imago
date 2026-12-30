## 71. The Force on the Atoms: the Terms of the Fitted Charges

**Status: coded 2026-12-30; the checks of 71.8 hold.** Form 2
of the exchange-correlation term (weightings 4 and 5 of 71.7)
waits for PSEUDOCODE 72.

Implements DESIGN 42.10 (terms 5 and 6), DESIGN 44.4, part A,
and DESIGN 44.6 (form 2 of term 7). Parent architecture:
ARCHITECTURE 20.5: the derivative of a term of the energy lives
beside the term, so everything here is in `elecStat.f90`, module
`O_ElectroStatics`. The stage of PSEUDOCODE 70 calls one routine
of this section and adds what it returns.

Lengths are in bohr and energies in hartree throughout.

### 71.1 What the Section Adds and Changes

- **New:** `fittedChargeForce`, the loop over pairs of potential
  sites with derivatives (71.5). It gives term 6, and the
  derivative of the overlap of the fitting Gaussians under
  whatever weightings its caller lists. The exchange-correlation
  term is two such weightings; the routine is not told so.
- **New:** `listStaircasePairs`, the one statement of which pairs
  of Gaussians a pair of sites contributes (71.3).
- **Changed:** `neutralAndNuclearQPot` calls `listStaircasePairs`
  in place of its own three copies of the walk (71.4). No number
  it produces may change.
- **Changed:** `residualQ` no longer releases the reciprocal
  lattice vectors (71.6; ruled 2026-12-30, DESIGN 42.10).

**The older sections that govern the two setup routines.**
PSEUDOCODE 28 governs how their loops over the first site are
dealt among the processes; neither change here touches the deal,
the loop over sites, or what a process sends back. PSEUDOCODE 68
governs the walk over the lattice vectors in `residualQ`, which
is not changed. The walk over pairs of Gaussians in
`neutralAndNuclearQPot` has had no section until this one.
Nothing in PSEUDOCODE 28 or 68 needs correcting when this
section is coded: neither mentions the release of the reciprocal
lattice vectors that 71.6 removes.

### 71.2 What the Section Takes from the Running Program

Read from the code on 2026-12-30 at commit `4c25018`:
`neutralAndNuclearQPot` and `residualQ` of `elecStat.f90` in
full, `makeElecStatPot` (`scfElecStatPot.F90`),
`sumElecStatEnergy` (`scfEnergy.F90`) and `divideCharge`
(`scfChargeFit.F90`).

**The setup loops, and what each stores.**

- Both setup routines loop over a first site i, dealt among the
  processes by `loadBalMPI (numPotSites, ...)`, and inside it
  over EVERY second site j, not only `j >= i`. So each unordered
  pair of sites is visited twice, once in each order.
- For a Gaussian alpha of site i and a Gaussian beta of site j,
  `neutralAndNuclearQPot` adds to the matrix element whose FIRST
  index is the term of beta and whose SECOND is the term of
  alpha: `potAlphaOverlap (beta, alpha)` and `nonLocalNeutQPot
  (beta, alpha)`. In the neutral-charge function the exponent
  that stands alone (`sqrt(a) d` of DESIGN 42.10) is that of
  site i. It adds to `nonLocalNucQPot (alpha)` the screened
  nucleus of site j.
- `residualQ` adds to `nonLocalResidualQ (type of j, alpha)`.
- The energy weights them as DESIGN 42.10 says
  (`sumElecStatEnergy`, `makeElecStatPot`): `1/2 (total +
  nuclear)(alpha) neutral (beta)` on the neutral-charge
  function, `1/2 (total + nuclear)(alpha) residualByType (type
  of j)` on the residual function, and `- valence (alpha)` on
  the nucleus function. So in every function the site called s
  in DESIGN 42.10 is site i of the loop and the site called t is
  site j.
- The vector between the two centres is formed once for a pair
  of sites: `potSiteSep = cartPos (i) - cartPos (j)`,
  `findLatticeVector (potSiteSep, latticeVector)`, `minSepVector
  = potSiteSep - latticeVector`; for cell k the vector from the
  image of j to i is `minSepVector - cellDimsReal (:, k)`.

**The walk over pairs of Gaussians** in `neutralAndNuclearQPot`,
for one pair of sites and one cell, at squared distance `d2`.
With `n1`, `n2` the numbers of Gaussians of the two types and
`mred (a, b)` the reduced exponent of Gaussian a of site i with
Gaussian b of site j (`reducedPotAlpha`):

    for l = 1 .. min (n1, n2) - 1:
       if mred (l, l) * d2 > logElecThresh: stop the walk
       the pairs (l, m) for m = l .. n2
       the pairs (m, l) for m = l + 1 .. n1
    if the walk was not stopped, with l = min (n1, n2):
       if n1 <= n2: the pairs (l, m) for m = l .. max (n1, n2)
       else:        the pairs (m, l) for m = l .. max (n1, n2)

(first member: Gaussian of site i; second: of site j). Only the
diagonal pair `(l, l)` is ever tested; the last step is not
tested at all. The same body, the three additions to the three
matrices, is written three times in the routine, once for each
of the three kinds of pair above.

**The walk over the nucleus function:** for Gaussian m of site
i, in order of rising exponent, with `s = d2 a a_n / (a + a_n)`
and `a_n` the `nucAlpha` of the type of site j: add if `s <
logElecThresh`, and leave the loop at the first m for which it
is not. Where `s < smallThresh` (the site's own nucleus, or
one at the same place) the value added does not depend on the
distance.

**The walk of `residualQ`,** as repaired for BUG-037 (DESIGN 43,
PSEUDOCODE 68). For Gaussian k of site i, with `m0` and `m` of
DESIGN 42.10:

    imageCutoffDist  = sqrt (logElecThresh) / min (sqrt (m0), sqrt (m))
    latticeLeaveSqrd = (imageCutoffDist + length of minSepVector)^2
    for cell l = 1 .. numCellsReal:
       if cellSizesReal (l) > latticeLeaveSqrd: leave the loop
       d2 = squared length of minSepVector - cellDimsReal (:, l)
       if d2 < smallThresh:     the term of one site (no distance)
       else if d > imageCutoffDist:  skip this cell
       else:                         add the real-space function
    then add the reciprocal-space sum over cells 2 ..
       numCellsRecip, with phase cos (G . potSiteSep)

The reciprocal sum uses `potSiteSep` itself, not `minSepVector`.
`cellSizesRecip (k)` is the squared length of `cellDimsRecip (:,
k)`, and cell 1 is the zero vector.

**One shortcut of `residualQ`, and the rule that makes it
sound.** The routine forms `sqrt (m0)` and its table of
reciprocal-space factors (`minReducedAlphaSqrt`, `recipCellExp`)
only when the ELEMENT of site i differs from that of the site
before it, not when the type does. That is correct because every
type of one element has the same exponents, for the Gaussians of
the charge and the potential and for those of the basis alike;
only the coefficients differ between types (the programmer,
2026-12-30). The force routine forms the table when the type
changes, which is the same arithmetic done a few more times and
needs no rule to be right.

**Where each quantity comes from at the time of the force.**

- **The charge lists** (`total`, `valence`, `core`, `neutral`,
  `nuclear`, `residualByType`), **`vhat`**, and the fitted lists
  `e_tot`, `e_core`, `v_tot`: members of the variable
  `forceInputs` (PSEUDOCODE 70.3), filled by `makeSCFPot` on the
  converged iteration. The stage passes the four charge lists of
  the electrostatic energy by name, and makes the others into
  weightings of the overlap derivative (71.7).
- **`v_core`:** returned by the routine of PSEUDOCODE 72, and
  made into a weighting by the stage. Absent until that section
  is coded.
- **Sites and types:** `potSites (s)%cartPos`, `%potTypeAssn`,
  `%firstPotType`; `potTypes (t)%alphas`, `%numAlphas`,
  `%cumulAlphaSum`, `%nucAlpha`, `%nucCharge`; `numPotSites`,
  `maxNumPotAlphas`, `minPotAlpha`. Held until `cleanUpSCF`.
- **Lattice:** `numCellsReal`, `cellDimsReal`, `cellSizesReal`,
  `findLatticeVector`, `logElecThresh`, `realCellVolume` of
  `O_Lattice`: held until `cleanUpSCF`. `numCellsRecip`,
  `cellDimsRecip`, `cellSizesRecip`: allocated by
  `initializeLattice`; released today by `residualQ` on every
  process that runs its loop, and NOT released on the root
  process when the setup file already holds the result and the
  routine returns early. After 71.6 they are held on every path
  until `cleanUpLattice`, which already releases them only if
  they are allocated.
- **`error_fn`:** of `O_MathSubs`, as the setup uses it.
- **The matrices S, N, `u_nuc`, R themselves are not used.** The
  force never reads them; it repeats their loops.

### 71.3 `listStaircasePairs`

```
subroutine listStaircasePairs (numAlphas1, numAlphas2,
      reducedPotAlpha, offsetSqrd, numPairs, pairAlpha1, pairAlpha2)

   in:  numAlphas1, numAlphas2     Gaussians of the types of the
                                   first and second site
        reducedPotAlpha (:,:)      a b / (a + b); first index the
                                   Gaussian of the first site
        offsetSqrd                 squared distance of the two
                                   centres
   out: numPairs
        pairAlpha1 (:), pairAlpha2 (:)   the pairs, in the order
                                   in which the setup adds them

   minNum = min (numAlphas1, numAlphas2)
   maxNum = max (numAlphas1, numAlphas2)
   numPairs = 0
   stopped  = .false.

   do l = 1, minNum - 1
      if reducedPotAlpha (l, l) * offsetSqrd > logElecThresh:
         stopped = .true.;  exit
      do m = l, numAlphas2:      append (l, m)
      do m = l + 1, numAlphas1:  append (m, l)
   enddo

   if not stopped:
      do m = minNum, maxNum
         if numAlphas1 <= numAlphas2:  append (minNum, m)
         else:                         append (m, minNum)
```

The caller gives two arrays of length `maxNumPotAlphas` squared,
which no list can exceed.

The comment on the routine explains the walk to a student: the
Gaussians of each type are in order of rising exponent; a pair
of broad Gaussians reaches farthest; the walk goes down the
diagonal from the broadest pair and takes, at each step, the row
and the column that start there; it stops at the first diagonal
pair too sharp to reach across the distance, because every pair
still to come is sharper. And it says what the walk does not do:
it tests only diagonal pairs, and it never tests the last step,
so a few pairs beyond the cut-off are included. The force must
include exactly those, which is why the walk is written once.

### 71.4 The Change to `neutralAndNuclearQPot`

Inside the loop over cells, the block from `aboveThreshold = 0`
to the end of the `if (aboveThreshold == 0)` block becomes:

```
call listStaircasePairs (currentNumAlphas (1), currentNumAlphas (2),
      reducedPotAlpha, potSiteOffsetSqrd, numPairs, pairAlpha1,
      pairAlpha2)
do p = 1, numPairs
   a = pairAlpha1 (p);  b = pairAlpha2 (p)
   matrixIndex (1) = initAlphaIndex (1) + a
   matrixIndex (2) = initAlphaIndex (2) + b
   the three additions exactly as now, with (a, b) where the
   first copy of the body has (l, m): to nonLocalNeutQPot or
   localNeutQPot, and to potAlphaOverlap
enddo
```

The three copies of the body differ only in which of the two
loop indices stands in which place, and each is the first copy
with its pair written as (Gaussian of site i, Gaussian of site
j). Each matrix element receives the same additions in the same
order as before, so the stored matrices are expected to be the
same bit for bit; 71.8 checks that. The loop over the nucleus
function, after this block, is unchanged.

`aboveThreshold`, `loopIndex`, `currentMinNumAlpha`,
`currentMaxNumAlpha` and `potMagnitude` are no longer used in the
routine and are removed from it.

### 71.5 `fittedChargeForce`

```
subroutine fittedChargeForce (firstSite, lastSite, chargeTotal,
      chargeValence, chargeNeutral, chargeNuclear, residualByType,
      numOverlapWeights, weightOnSecond, weightOnFirst,
      creditBothSites, forceOverlap, forceElectrostatic)

   in:  firstSite, lastSite     the range of first sites i that
                                this call covers
        chargeTotal, chargeValence, chargeNeutral, chargeNuclear
              (potDim), residualByType (numPotTypes): the fitted
              charges of the electrostatic energy
        numOverlapWeights       how many weightings of the overlap
                                derivative the caller asks for
        weightOnSecond (potDim, numOverlapWeights)
        weightOnFirst  (potDim, numOverlapWeights)
                                for weighting w, the derivative of
                                the overlap of Gaussian alpha of
                                site i with Gaussian beta of site
                                j is multiplied by
                                weightOnSecond (beta, w)
                                * weightOnFirst (alpha, w)
        creditBothSites (numOverlapWeights)
                                .true.: both Gaussians move, each
                                with its own site (the result goes
                                to site i and, reversed, to site j)
                                .false.: only the Gaussian of site
                                i moves (the result goes to site i)
   inout, ADDED to:
        forceOverlap (dim3, numPotSites, numOverlapWeights)
        forceElectrostatic (dim3, numPotSites)        term 6
```

**The routine knows nothing of what the weightings mean.** It
differentiates the overlap of the fitting Gaussians, which this
module builds, for whoever asks. Term 5 is one weighting, and
the two forms of the exchange-correlation term are four more
(71.7); the names of those terms appear only in the force stage
that fills the lists.

```
   allocate work arrays as neutralAndNuclearQPot does: the
      exponents of the two types and their square roots, the
      reduced exponents and their roots, the two coefficient
      tables, the pair lists; and for the residual function the
      table of reciprocal-space factors for one type
   electrostaticWeight (:) = 0.5 * (chargeTotal (:) + chargeNuclear (:))

   do i = firstSite, lastSite
      set the tables of the type of site i when the type changes
         (exponents, roots, first term index firstTerm1)
      for each Gaussian a of site i, when the type changes:
         m0 (a) = alpha_a minPotAlpha / (alpha_a + minPotAlpha)
         recipFactor (2:numCellsRecip, a)
               = exp (-cellSizesRecip (2:) / (4 m0 (a)))
                 / cellSizesRecip (2:)

      do j = 1, numPotSites
         set the tables of the pair of types when site j is the
            first of its type, as the setup does: reducedPotAlpha,
            neutralQPotCoeff, potOverlapCoeff, firstTerm2, and
            typeOfJ (the count of types so far)

         if j == i: cycle                              (note 1)

         potSiteSep   = cartPos (i) - cartPos (j)
         call findLatticeVector (potSiteSep, latticeVector)
         minSepVector = potSiteSep - latticeVector
         -- Derivatives of the energy with respect to tau_i,
         --   gathered over this pair of sites: one for each
         --   weighting of the overlap, and one for term 6.
         derivOverlap (:, 1:numOverlapWeights) = 0
         derivElec (:) = 0

         -- (a) Overlap and neutral charge: the staircase.
         do k = 1, numCellsReal
            r (:) = minSepVector (:) - cellDimsReal (:, k)
            d2 = sum (r**2);  d = sqrt (d2)
            call listStaircasePairs (n1, n2, reducedPotAlpha, d2,
                  numPairs, pairAlpha1, pairAlpha2)
            do p = 1, numPairs
               a = pairAlpha1 (p);   b = pairAlpha2 (p)
               alpha = firstTerm1 + a;  beta = firstTerm2 + b
               mred = reducedPotAlpha (a, b)

               -- overlap: f = (pi/(a+b))^(3/2) exp (-mred d2)
               slopeOverR = -2 mred potOverlapCoeff (a, b)
                            * exp (-mred d2)          = f'(d) / d
               for w = 1 .. numOverlapWeights:
                  derivOverlap (:, w) += weightOnSecond (beta, w)
                        * weightOnFirst (alpha, w) * slopeOverR * r

               -- neutral charge (DESIGN 42.10), d > 0 here:
               slope = neutralQPotCoeff (a, b) * [ (2/sqrt(pi))
                     ( sqrt (mred) exp (-mred d2)
                       - sqrt (alpha_a) exp (-alpha_a d2) ) / d
                     - ( erf (sqrt (mred) d)
                         - erf (sqrt (alpha_a) d) ) / d2 ]
               derivElec += electrostaticWeight (alpha)
                     * chargeNeutral (beta) * slope * r / d

            -- (b) The screened nucleus of site j, this cell.
            do a = 1, n1
               nu = alpha_a + nucAlpha (type of j)
               s  = d2 alpha_a nucAlpha / nu
               if s >= logElecThresh: exit
               c  = alpha_a d / sqrt (nu)
               slope = -nucCharge (type of j) pi^(3/2) / nu * exp (-s)
                     * [ -(2 d alpha_a nucAlpha / nu) erf (c) / c
                         + (alpha_a / sqrt (nu))
                           ( (2/sqrt(pi)) exp (-c**2) / c
                             - erf (c) / c**2 ) ]
               derivElec += -chargeValence (firstTerm1 + a)
                     * slope * r / d

         -- (c) The residual charge of the type of site j.
         do a = 1, n1
            alpha = firstTerm1 + a
            m  = reduced exponent of alpha_a with the broadest
                 Gaussian of the type of j
            C  = pi^3 / (alpha_a^(3/2) b1^(3/2))
            weight = electrostaticWeight (alpha)
                     * residualByType (typeOfJ)

            real space, by the walk of residualQ (71.2):
            for each cell l that the walk adds (d > 0, within
                  imageCutoffDist), with r, d as above:
               slope = C [ (2/sqrt(pi)) ( sqrt (m) exp (-m d2)
                           - sqrt (m0 (a)) exp (-m0 (a) d2) ) / d
                         - ( erf (sqrt (m) d)
                             - erf (sqrt (m0 (a)) d) ) / d2 ]
               derivElec += weight * slope * r / d

            reciprocal space:
            gradient (:) = 0
            do g = 2, numCellsRecip
               gradient (:) += -recipFactor (g, a)
                     * sin (sum (cellDimsRecip (:, g) * potSiteSep))
                     * cellDimsRecip (:, g)
            derivElec += weight * (4 pi C / realCellVolume) * gradient

         -- Credit the pair. Each deriv is the derivative of the
         --   energy with respect to tau_i from this ordered pair;
         --   with respect to tau_j it is minus that. The force is
         --   minus the derivative.
         forceElectrostatic (:, i) -= derivElec
         forceElectrostatic (:, j) += derivElec
         for w = 1 .. numOverlapWeights:
            forceOverlap (:, i, w) -= derivOverlap (:, w)
            if creditBothSites (w):
               forceOverlap (:, j, w) += derivOverlap (:, w)

   release the work arrays
end subroutine fittedChargeForce
```

**Notes.**

1. **A site paired with itself gives nothing** and is skipped.
   Where both Gaussians move, the two centres move together.
   Where only one moves, the images of a site come in pairs at
   `+L` and `-L` with the same weights and opposite vectors, and
   cancel; the cell at zero distance has zero slope.
2. **Which lists make which term** is the business of the caller
   (71.7), and the reasons are given there.
3. **Every pair is visited in both orders,** as in the setup.
   The matrix element `(beta, alpha)` of the visit `(i, j)` and
   the element `(alpha, beta)` of the visit `(j, i)` are
   different terms of the energy sums, each with its own weight,
   so nothing is doubled and nothing is halved.
4. **The three nucleus, overlap and neutral formulas** are those
   of DESIGN 42.10, written in the setup's variables. `slope` is
   `f'(d)`; for the overlap `f'(d) / d` is formed directly since
   it has no division by d.
   The factor `(2/sqrt(pi)) exp (-c**2) / c - erf (c) / c**2` of
   the nucleus formula is the slope of `erf (c) / c`. For small
   c its two parts are each about `1/c` and nearly cancel, and c
   is small when a broad Gaussian meets a sharp nucleus (`c =
   alpha_a d / sqrt (nu)`). A function `slopeOfErfOverArg (c)`
   of the module forms it: for `c < 0.01` from the series
   `(2/sqrt(pi)) (-2c/3 + 2c^3/5 - c^5/7 + c^7/27)`, whose next
   term is below 1e-16 of the first there, and otherwise as
   written.
5. **A distance of zero between two different sites** cannot
   occur in a structure the engine accepts; the routine stops
   with a message if `d2 < smallThresh` for `i /= j`, in place
   of dividing by it.

**Processes.** The routine covers a range of first sites so that
it can be dealt as the setup loop is (`loadBalMPI` over the
sites, each process adding to its own arrays, the arrays summed
at the end). In the first version the stage calls it once on the
root process with the whole range. Its cost is that of the two
setup loops together, which the reference runs complete in
hundredths of a second. Dealing it is task F26 and changes
nothing inside the routine.

### 71.6 The Change to `residualQ`

The two lines that release `cellDimsRecip` and `cellSizesRecip`
are removed. The comment there says that the reciprocal lattice
vectors are kept because the force on the atoms needs them
again, and that `cleanUpLattice` releases them.

### 71.7 How the Stage Calls the Routine

In step 6 of `computeForce` (PSEUDOCODE 70.6). The stage, which
knows what each term of the force is, fills the weightings of
the overlap derivative. With `f` standing for `forceInputs`:

| w | `weightOnSecond` | `weightOnFirst` | both sites | adds to |
|---|---|---|---|---|
| 1 | `-f%modifiedPot (:, 1)` | `f%valence` | yes | term 5 |
| 2 | `f%xcEnergyTotal` | `f%total` | yes | part A |
| 3 | `-f%xcEnergyCore` | `f%core` | yes | part A |
| 4 | `f%xcPotential (:, 1)` | `f%total` | no | form 2 |
| 5 | `-xcPotCore` | `f%core` | no | form 2 |

- **Weighting 1** is `-vhat . dS . q` of DESIGN 42.4, with q the
  VALENCE charge: the derivation there differentiates the fit of
  the valence charge.
- **Weightings 2 and 3** are part A of DESIGN 44.4, `q_tot . dS
  . e_tot - q_core . dS . e_core`.
- **Weightings 4 and 5** are form 2 of DESIGN 44.6, in which
  only the Gaussian that carries the charge moves. They need
  `v_core`, which the routine of PSEUDOCODE 72 returns; until
  that section is coded the stage asks for the first three only.

```
call fittedChargeForce (1, numPotSites, f%total, f%valence,
      f%neutral, f%nuclear, f%residualByType, numOverlapWeights,
      weightOnSecond, weightOnFirst, creditBothSites,
      workOverlap, workElectrostatic)

forceByTerm (:, s, termFitOverlap)    += workOverlap (:, s, 1)
forceByTerm (:, s, termXCOverlap)     += workOverlap (:, s, 2)
                                       + workOverlap (:, s, 3)
forceByTerm (:, s, termXCExact)       += workOverlap (:, s, 4)
                                       + workOverlap (:, s, 5)
forceByTerm (:, s, termElectrostatic) += workElectrostatic (:, s)
```

Site s is atom s (the check of PSEUDOCODE 70.6). `termPresent`
is set for terms 5 and 6 and for `termXCOverlap`, and for
`termXCExact` only when weightings 4 and 5 were asked for. The
spin index of `modifiedPot` and `xcPotential` has extent one in
the plain case (DESIGN 42.1).

### 71.8 Checks

Under `jobs/claude/force_fitted_charges/`.

1. **The setup is unchanged** (71.4, 71.6): the 24 reference
   runs byte for byte against
   `jobs/claude/one_call/runs_baseline`, and `h5diff` of the
   electrostatics group of the setup file for `16_water_100`,
   `07_knbo3_100`, `15d_quartz_300` and `18_knbo3_300_mpi2`.
2. **Term 6** (DESIGN 42.14, item 2): on `16_water_100`, the
   force on hydrogen 2 along x against minus the slope of the
   electrostatic energy recomputed at fixed coefficients from
   displaced setups; the reference is +0.031559 for the force
   (note 3, section 2; task F15), to be held to about 1e-8.
   Then the same on `15d_quartz_300` with one silicon moved,
   where the reciprocal-space sum and the walk repaired for
   BUG-037 both matter.
3. **Term 5** (DESIGN 42.14, item 3): against a five-point
   difference of `vhat . S . q` with S from displaced setups and
   the two lists fixed.
4. **Part A** (DESIGN 44.11, item 4): the same with `q_tot . S .
   e_tot - q_core . S . e_core`.
5. **The sums over the atoms** of term 5, term 6 and part A are
   zero to rounding. That of form 2 is not, and is reported
   (DESIGN 44.6).
6. **Form 2** has no test here; it waits for `v_core` (PSEUDOCODE
   72) and is then reported as DESIGN 44.11, item 8, asks.

**How checks 2 to 4 are made** (`slope_one.sh` there). A copy of
the engine with one added block writes the coefficient lists the
force routine was given and the three parts it returned, with
all their digits. The atom is moved by -2h, -h, +h and +2h; the
setup is run at each position; the stored tables are read from
its file; and the five-point slope of each energy expression is
taken with the engine's own lists (`slope_check.py`). The three
checks therefore share their runs.

**Decks.** `15d_quartz_300` cannot serve as it stands: its
functional (code 300) brings the relativistic layer and its mesh
is reduced by symmetry, and the force stage refuses both. The
check uses a copy with `XC_CODE` 100 and only the identity among
the point operations (`decks/15d_quartz_100_whole`).

**The reference +0.031559 of check 2 cannot be held to 1e-8.**
It has five digits, and it was measured on another run: one
converged to 1e-9 where the reference deck stops at 1e-4, so
with other coefficients, and before the repair of BUG-037
changed the walk of `residualQ`. Which of the two accounts for
the difference was not separated. On the reference deck the
engine gives +0.0315642321 and the slope measured with the same
coefficients agrees with it (below); the old number agrees to
its fourth digit.

**Results (2026-12-30).** All hold.

1. The three data files of the 24 runs are the baseline's byte
   for byte. The main output differs by one line in each run,
   "Point group operations kept", which the repair of BUG-039
   (`e775e48`, another piece of work, committed meanwhile) now
   prints. `h5diff` finds the setup files of the four runs
   identical.
2. to 4. Engine less five-point slope, in hartree/bohr:

   | system, atom, axis | h | electrostatic | fit-overlap | xc-overlap |
   |---|---|---|---|---|
   | water, H 2, x | 0.01 | -9.2e-10 | -2.2e-09 | -4.5e-10 |
   | water, H 2, x | 0.005 | -4.9e-11 | -1.4e-10 | -2.8e-11 |
   | water, O 1, y | 0.005 | 1.7e-10 | -1.2e-10 | 2.6e-12 |
   | quartz, Si 1, x | 0.005 | 5.6e-11 | -1.6e-10 | 3.6e-11 |
   | quartz, O 4, y | 0.005 | 3.7e-11 | -1.7e-10 | 2.4e-11 |

   Halving h divides the difference by sixteen, as the error of a
   five-point slope does, so what remains is the error of the
   slope and not of the engine. The parts themselves are of
   order 0.01 to 1. (Quartz, Si 1, z: every part is 2e-8 or less
   by symmetry, and agrees to 2e-12.)
5. On water, quartz and KNbO3 (125 k-points) the sum over the
   atoms of each of the three parts is 2e-16 or less. A run on
   two processes gives the same forces as the serial run.
