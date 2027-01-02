## 83. The List of Potential Sites in Reach: `gaussOverlapHamPSCF`
## (implements DESIGN 50.11)

Status: written 2027-01-01 on the programmer's instruction to do
for `gaussOverlapHamPSCF` what PSEUDOCODE 81 did for the
electronic stage. Not read by him before it was coded; the state
of the code and of the checks is 83.6.

It uses `makeTypeSiteLists` of PSEUDOCODE 82.4 unchanged.

### 83.1 What It Codes

`gaussOverlapHamPSCF` builds the whole Hamiltonian after the
self-consistent cycle. For a pair of exponents it loops over the
potential types, over the Gaussians of each type's potential and
then its nucleus, and for each of those over the sites of the type
and their images, testing each site. After this section the sites
in reach are listed once for the pair of atoms and the image of
the second atom, one list for each type, and each Gaussian reads
its type's list.

File: `src/imago/integrals.F90`, `gaussOverlapHamPSCF` only.

### 83.2 Seam Inventory

Read in `src/imago/integrals.F90` at commit `d060c40`, and
`potential.f90`.

**What the site loops consume, and where it comes from.**

- `potSites`, `numPotSites` (`O_PotSites`); `potTypes(t)%numAlphas`,
  `%alphas`, `%multiplicity`, and through `initializePotSite` the
  element, the nuclear charge factor and the nuclear exponent
  (`O_PotTypes`). All loaded at input.
- `potCoeffs(index, spin)` (`O_Potential`): the coefficients of
  the potential, read from the converged potential before this
  routine is called. The routine does not index it by type. It
  sets a counter to zero for each pair of exponents and advances
  it by one for each Gaussian of each type, the types taken in
  the order of their first sites. So the coefficients of a type
  begin after those of all the types before it in that order.
- `logBasisFnThresh` (`O_Lattice`), `alphaDist`, `alphaCenter`
  (`O_GaussianRelations`), `currentAlphas` (local, filled by
  `initializeAtomSite`): the reach is computed from the exponents
  themselves,

```
threeAlphaDist = logBasisFnThresh
      * (1 - shiftedAtomSiteSep / alphaDist(a1,a2,e1,e2))
      * (alpha1 + alpha2 + potAlpha) / (alpha1 + alpha2) / potAlpha
```

  and not read from `alphaPotDist` or `alphaNucDist` (a line that
  did so stands commented out in the routine).
- The table of lattice vectors and `findLatticeVector`.

**What they produce.** `potAtomOverlap(:,:,spin)` for the pair of
exponents, which the code after the loops adds to the kinetic
energy. Nothing else.

**Where the list is made.** The loops are: pairs of atoms `i`,
`j`; images `k` of atom 2; pairs of exponents. The lists are made
inside the `k` loop, after the test
`if (shiftedAtomSiteSep > currentNegligLimit) cycle`, before the
loops over exponents. The kinetic energy and mass velocity
integrals of the pair of exponents do not depend on any site, so
the `k` loop is never left for want of a site in reach.

**Which exponent of a type reaches farthest.** The last factor of
the reach is `1/potAlpha + 1/(alpha1 + alpha2)`: it falls as
`potAlpha` grows. So the widest reach of a type is that of the
smallest of its potential exponents and, where the charge factor
is not below `smallThresh`, its nuclear exponent. The smallest is
found by a search over the type's exponents, once, before the
loops; no order of the potential exponents is assumed. For the
exponents of the atoms index 1 is the smallest (PSEUDOCODE 81.2).

**Who allocates.** `gaussOverlapHamPSCF` allocates the arrays of
the lists and the two tables of 83.3 beside its other work arrays
and deallocates them with them.

### 83.3 Before the Loops Over Atoms

Two tables with `numPotTypes` elements:

```
typeWidestAlpha(type)  the smallest exponent that the type brings:
      the least of potTypes(type)%alphas(1:numAlphas), and of
      potTypes(type)%nucAlpha if nucCharge >= smallThresh

typeCoeffBase(type)    the number of coefficients before the type's
      first:
   count = 0
   for site = 1 .. numPotSites
      if potSites(site)%firstPotType == 0: next site
      type = potSites(site)%potTypeAssn
      typeCoeffBase(type) = count
      count += potTypes(type)%numAlphas
```

The second reproduces the counter of the present loops exactly:
the same sites, in the same order, the same increments.

### 83.4 In the `k` Loop

After the test on `currentNegligLimit`:

```
pairFactor = 1 - shiftedAtomSiteSep / alphaDist(1,1,e1,e2)
for type = 1 .. numPotTypes
   typeMaxReach(type) = logBasisFnThresh * pairFactor
         * (currentAlphas(1,1) + currentAlphas(1,2)
            + typeWidestAlpha(type))
         / (currentAlphas(1,1) + currentAlphas(1,2))
         / typeWidestAlpha(type)
listCentre = (currentPosition(:,1) + shiftedAtomPos) / 2
call makeTypeSiteLists (listCentre, sqrt (shiftedAtomSiteSep) / 2,
      typeMaxReach, numTypesInReach, reachFirstSite,
      reachFirstEntry, reachLastEntry, listedSites, listedSepSqrd)
```

### 83.5 For a Pair of Exponents

`overlapCenter` and the zeroing of `potAtomOverlap` are unchanged.
The counter `potCoeffIndex` and the four loops (types, Gaussians,
sites of the type, images) are replaced by:

```
l1l2Switch   = (as today; it depends on the pair of exponents only)
pairFactor   = 1 - shiftedAtomSiteSep / alphaDist(a1,a2,e1,e2)
centreOffset = sqrt (sum ((overlapCenter - listCentre)**2))

for r = 1 .. numTypesInReach
   call initializePotSite (reachFirstSite(r), currentPotType,
         potElement, zFactor, nucAlpha, potPosition)
   currentNumPotAlphas = potTypes(currentPotType)%numAlphas

   for n = 1 .. currentNumPotAlphas + 1
      if n <= currentNumPotAlphas
         currentPotCoeff(:spin) =
               potCoeffs(typeCoeffBase(currentPotType) + n, :spin)
         currentPotAlpha = potTypes(currentPotType)%alphas(n)
      else
         if zFactor < smallThresh: next n
         currentPotAlpha = nucAlpha

      threeAlphaDist = logBasisFnThresh * pairFactor
            * (alpha1 + alpha2 + currentPotAlpha)
            / (alpha1 + alpha2) / currentPotAlpha
      if threeAlphaDist < 0: next n
      walkLimitSqrd = (sqrt (threeAlphaDist) + centreOffset)**2

      for entry = reachFirstEntry(r) .. reachLastEntry(r)
         if listedSepSqrd(entry) > walkLimitSqrd: leave this loop
         if sum ((overlapCenter - listedSites(:,entry))**2)
               > threeAlphaDist: next entry
         if n <= currentNumPotAlphas
            call electron3CIntg (..., listedSites(:,entry),
                                 l1l2Switch, oneAlphaSet)
            potAtomOverlap(block,q) += oneAlphaSet(block)
                                       * currentPotCoeff(q)
         else
            call nuclear3CIntg (..., listedSites(:,entry),
                                l1l2Switch, oneAlphaSet)
            potAtomOverlap(block,q) -= oneAlphaSet(block) * zFactor
```

`threeAlphaDist` is written as `logBasisFnThresh * pairFactor *
...` where today it is `logBasisFnThresh * (1 - sep/alphaDist) *
...`: the same operations on the same numbers in the same order,
so the same value to the last bit; and 83.4 uses the same
expression, so the list of a type is made with exactly the reach
of its widest Gaussian at the first pair of exponents.

A type that has no entry has no row `r`. Today its Gaussians
advance the counter and find nothing; now they are not visited,
and `typeCoeffBase` gives each visited type its coefficients.

What differs from today, and only this: within one Gaussian the
sites are visited nearest first, so the additions into
`potAtomOverlap` are made in another order. The set of integrals
is the same (DESIGN 50.4).

The statement after the loops that computes `l1l2Switch` again for
the kinetic energy is left as it is.

### 83.6 Checks

1. Calls of `electron3CIntg` and of `nuclear3CIntg` made by this
   routine, for each value of `l1l2Switch`, base and changed,
   equal: a density of states job on silicon, the 72-atom quartz
   cell, rutile and CeO2.
2. The eigenvalues written by the post-SCF stage of the same jobs
   agree to 1e-9 Hartree, and the density of states files agree.
3. A spin-polarized job, since the routine carries a spin index
   through `potAtomOverlap`: the same comparison.
4. The time of the routine on all four structures, three runs of
   each engine in turn.
5. No stop with the message of 81.7.
6. The standing tests that run the engine.

### 83.7 State of the Code and the Checks

Coded 2027-01-01 as written above. Checked the same day with the
engines and scripts named in PSEUDOCODE 82.8; every run is a
density of states job (`imago.py -dos`) in
`jobs/claude/lattice_sum_factorization/runs82/`.

1. **Passed.** Calls made by this routine, equal for every value
   of `l1l2Switch`: of `electron3CIntg` 1,537,160 (silicon),
   69,375,744 (quartz, 72 atoms), 10,243,472 (rutile), 4,394,516
   (CeO2); of `nuclear3CIntg` the numbers of 82.8, item 1. (The
   first are also the totals of the electronic stage of the cycle,
   PSEUDOCODE 81.10: the two routines compute the same integrals.)
2. **Passed.** The eigenvalues stored by the post-SCF stage agree
   within 1e-11 Hartree for silicon and quartz and within 1e-9 for
   rutile and CeO2 (`h5diff` on every k-point). The total density
   of states files, which carry six decimals, are equal line for
   line in all four.
3. **Passed.** Rutile with the spin-polarized functional of code
   150: eigenvalues of both spins within 1e-9 Hartree; the density
   of states files equal but for one entry that differs by one in
   the sixth decimal.
4. **The time of the stage "Hamiltonian Integrals"**, seconds,
   means of three runs of each engine in turn, one process:

   | Structure | Base | Changed | Ratio |
   | --- | --- | --- | --- |
   | quartz, 72 atoms | 34.68 | 9.52 | 0.27 |
   | silicon, 2 atoms | 0.317 | 0.288 | 0.91 |
   | rutile, 6 atoms | 1.600 | 1.358 | 0.85 |
   | CeO2, 3 atoms | 1.012 | 0.902 | 0.89 |

   Rutile with spin: 1.83 s to 1.60 s (one run of each). The whole
   density of states job of quartz, cycle included, went from
   101.7 s to 74.4 s. Unlike the two stages of the cycle, this
   routine gains in the small cells too: it made the test of a
   site once for each Gaussian of the potential, and a tight
   Gaussian now stops after the first few entries of its list.
5. **Passed.** No run stopped with the message of 81.7.
6. **Passed, for what it covers**: the 172 tests of PSEUDOCODE
   81.10, item 6. None of them runs a post-SCF job, so checks 1 to
   3 are the comparison.

Not checked: the routine on several processes. A density of
states job under `mpirun` did not get past its overlap stage with
either engine (PSEUDOCODE 82.8, BUG-045), and the routine itself
is not dealt among processes.
