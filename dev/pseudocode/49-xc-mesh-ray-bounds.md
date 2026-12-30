## 49. The Exchange-Correlation Mesh: Which Atoms Bound a Ray
## (DESIGN 23)

### 49.1 What this codes

The search, in `getECMeshParameters` of `src/imago/exchCorr.f90`,
for the periodic images that end the rays of a potential site
(DESIGN 23.4), and the stop when the lattice list cannot supply
them (DESIGN 23.5). One routine is edited and one small routine is
added to the same module. `makeECMeshAndOverlap`, `lattice.f90`
and the caller in `imago.F90` are not edited.

The seam inventory is DESIGN 23.7 and is not repeated. This
section was not modelled on another; the two idioms it borrows --
reducing the separation of a pair with `findLatticeVector`, and
leaving a loop over the sorted lattice list at the first entry
that is too long -- were read in `makeECMeshAndOverlap` (the loop
over `numCellsReal` that exits on `cellSizesReal(m) >
currentNegligLimitPlus`) on 2026-12-06. Names below are the ones
the code uses; names marked NEW do not exist yet.

### 49.2 Local data

```
boundVectors(dim3, boundCapacity)   # NEW, local, allocatable.
                                    #   For the current site i: the
                                    #   point on each dividing plane
                                    #   nearest to the site,
                                    #   f * (minSep + R).
boundDistSqrd(boundCapacity)        # NEW, local, allocatable. The
                                    #   squared length of each.
numBounds                           # NEW. How many are in use.
boundCapacity                       # NEW. Allocated length; starts
                                    #   at 64 and doubles when full.
maxRadiusSqrd                       # NEW. maxRadius ** 2.
```

`xcSiteList`, `numRepsNeeded` and `latticeVector`'s old use go.
`potLatticeSep` and `siteSampleMaxRadius` are allocated exactly as
before.

### 49.3 getECMeshParameters

**The body of this routine is now governed by PSEUDOCODE 69.5.**
The loop below over the dividing planes of a site is the routine
`findRayLengths` there (69.3), the count of the points on a ray
is `layOutRay` (69.4), and the two arrays `potLatticeSep` and
`siteSampleMaxRadius` no longer exist (DESIGN 45). What this
subsection says of the planes and of the lengths they give is
unchanged; 49.4, `gatherRayBounds`, stands as it is.

```
getECMeshParameters:
  timeStampStart(5)

  allocate potLatticeSep(dim3, numPotSites)
  allocate siteSampleMaxRadius(numSampleVectors, numPotSites)
  boundCapacity = 64
  allocate boundVectors(dim3, boundCapacity)
  allocate boundDistSqrd(boundCapacity)

  if printXCMesh == 1:                       # unchanged
    write (200) numPotSites; write (200) numSampleVectors

  # The position of each site from its nearest lattice point. Used
  #   by makeECMeshAndOverlap to place the points; not used below.
  for i = 1 .. numPotSites:
    if printXCMesh == 1: write (200) potSites(i)%cartPos
    if covalentRadius of site i < smallThresh: cycle
    findLatticeVector(potSites(i)%cartPos, latticeVector)
    potLatticeSep(:, i) = potSites(i)%cartPos - latticeVector

  numRayPoints  = 0
  maxRadius     = sqrt(rSampleOut / minPotAlpha)
  maxRadiusSqrd = maxRadius ** 2

  for i = 1 .. numPotSites:
    currentPotType(1) = potSites(i)%potTypeAssn
    if covalentRadius of type currentPotType(1) < smallThresh: cycle

    currentCovRadiusHalf, currentNumRayPoints = 0, minRadius:
      exactly as before

    gatherRayBounds(i, maxRadius, maxRadiusSqrd,          # 49.4
                    boundVectors, boundDistSqrd, numBounds)

    for j = 1 .. numSampleVectors:
      currentAngleVector = angSampleVectors(:, j)
      currentMaxRadius   = maxRadius

      for b = 1 .. numBounds:
        siteAngleDot = sum(boundVectors(:, b) * currentAngleVector)
        if siteAngleDot <= smallThresh: cycle   # the ray does not
                                                #   point toward it
        currentMaxRadius = min(boundDistSqrd(b) / siteAngleDot,
                               currentMaxRadius)

      siteSampleMaxRadius(j, i) = currentMaxRadius

      the count of the points on this ray, the writes to unit 200:
        exactly as before

    numRayPoints = max(currentNumRayPoints, numRayPoints)
    progress marks on unit 20: exactly as before

  maxNumRayPoints = numRayPoints
  deallocate boundVectors, boundDistSqrd
  timeStampEnd(5)
```

The order of the sites, of the rays and of the points on a ray is
the old order, so unit 200 and the progress marks are unchanged
in form.

### 49.4 gatherRayBounds

```
gatherRayBounds(i, maxRadius, maxRadiusSqrd,
                boundVectors, boundDistSqrd, numBounds,
                boundSite, boundFraction):
  # i:             the site whose rays are to be bounded.  IN
  # maxRadius, maxRadiusSqrd:                              IN
  # boundVectors, boundDistSqrd: allocatable; grown here
  #   when full.                                        INOUT
  # numBounds:                                            OUT
  # boundSite, boundFraction: OPTIONAL, both or neither;
  #   allocatable; grown here with the other two.       INOUT
  #   For each plane, the site k whose image stands behind
  #   it and the fraction f at which it lies. They are for
  #   the force on the atoms (PSEUDOCODE 72.3), which must
  #   know which atom moves a plane. The mesh itself does
  #   not ask for them.

  numBounds = 0
  covalentRadius_i = covalentRadius of the type of site i

  for k = 1 .. numPotSites:                    # k == i included
    covalentRadius_k = covalentRadius of the type of site k
    if covalentRadius_k < smallThresh: cycle

    covalentRadiusFactor = covalentRadius_i /
                           (covalentRadius_i + covalentRadius_k)

    # The shortest separation between any image of k and site i.
    potSiteSep = potSites(k)%cartPos - potSites(i)%cartPos
    findLatticeVector(potSiteSep, latticeVector)
    minSepVector = potSiteSep - latticeVector
    minSepMag    = sqrt(sum(minSepVector ** 2))

    # An image at R can bound a ray only if
    #   covalentRadiusFactor * |minSepVector + R| < maxRadius,
    #   so only if |R| < maxRadius / covalentRadiusFactor
    #   + minSepMag.
    maxLatticeRadiusSqrd =
        (maxRadius / covalentRadiusFactor + minSepMag) ** 2

    # The lattice list is complete only inside its sphere.
    if maxLatticeRadiusSqrd > negligLimitReal:
      write (20):
        "More lattice points are needed to bound the
         exchange-correlation mesh of potential site <i> against
         site <k>."
        "Squared distance needed    = <maxLatticeRadiusSqrd>"
        "Squared distance available = <negligLimitReal>"
        "The covalent radii of the two types are <covalentRadius_i>
         and <covalentRadius_k>."
      stop

    for m = 1 .. numCellsReal:
      if cellSizesReal(m) > maxLatticeRadiusSqrd: exit   # sorted
      candidate         = covalentRadiusFactor *
                          (minSepVector + cellDimsReal(:, m))
      candidateDistSqrd = sum(candidate ** 2)
      if candidateDistSqrd >= maxRadiusSqrd: cycle   # its plane is
                                                     #   beyond
                                                     #   every ray
      if candidateDistSqrd <= smallThresh: cycle     # site i itself

      if numBounds == size(boundDistSqrd):
        double the two arrays, keeping their contents
        (and boundSite and boundFraction, if given)
      numBounds = numBounds + 1
      boundVectors(:, numBounds) = candidate
      boundDistSqrd(numBounds)   = candidateDistSqrd
      if boundSite and boundFraction were given:
        boundSite(numBounds)     = k
        boundFraction(numBounds) = f
```

Notes for the coder.

- **Sign of the lattice vector.** `minSepVector + cellDimsReal`
  and `minSepVector - cellDimsReal` range over the same set only
  if the list holds both R and -R. Inside the sphere it does, and
  the stop above keeps the loop inside the sphere; the exit test
  is on `cellSizesReal`, which is the same for R and -R. So either
  sign is correct; `+` is specified.
- **The exit and the entries kept from outside the sphere.** The
  list holds some entries longer than `negligLimitReal`. The loop
  never reaches them, because `maxLatticeRadiusSqrd` is at most
  `negligLimitReal` once the stop has been passed.
- **The stop.** `stop`, as the integral routines stop at "More
  lattice points needed", with the message on unit 20. (A worker
  rank reaching it in a parallel run ends as it would at any of
  those.)
- **The test `candidateDistSqrd <= smallThresh`** removes the zero
  vector that k == i gives at R = 0. The old code removed it only
  by the test on `siteAngleDot`; that test remains in 49.3 and
  would remove it too. It is dropped here so that it is never
  stored.
- **Cost.** `numPotSites ** 2` reductions and, for each, the few
  list entries inside `maxLatticeRadiusSqrd`; then
  `numSampleVectors * numBounds` for each site. The old loop was
  `numSampleVectors * numPotSites * 64` for each site.

### 49.5 Checks

Run from `jobs/claude/xc_ray/`, with a test build that does not
replace the installed engine.

1. Ammonia in the middle of its box, round 2 basis of smallest
   exponent 0.16: the total energy must be that of the moved
   molecule, -11.56006 Hartree, to the precision printed, where
   the installed engine gives -11.54457.
2. Ammonia at 0.12, water, methane, hydrogen and nitrogen at 0.16
   and 0.12, and the crystals of round 2 (diamond, silicon, 3C-SiC,
   alpha-quartz, graphene) at 0.12: total energy and number of
   iterations as the installed engine gives them, to the precision
   printed.
3. `maxNumRayPoints` and, for one crystal and one molecule, every
   `siteSampleMaxRadius` compared between the two engines (a
   temporary print): equal to rounding except for the rays of
   ammonia that the old search left unbounded.
4. The stop: a potential file edited so that two types have
   covalent radii of 0.2 and 3.0 must end with the message of
   49.4 and no result.
5. Both builds, complex and real (`GAMMA`), since the routine is
   shared; and a run on more than one rank.
