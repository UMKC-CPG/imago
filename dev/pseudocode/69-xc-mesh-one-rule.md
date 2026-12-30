## 69. The Exchange-Correlation Mesh: One Rule for the Rays and
## for the Points of a Ray (DESIGN 45)

### 69.1 What this codes

Two routines added to `O_ExchangeCorrelation`
(`src/imago/exchCorr.f90`), `findRayLengths` and `layOutRay`; the
two setup routines of that module, `getECMeshParameters` and
`makeECMeshAndOverlap`, changed to call them; two arrays of the
module removed; and one call moved in `setupSCF`
(`src/imago/imago.F90`). `gatherRayBounds` is not edited.

The seam inventory is DESIGN 45.4 and is not repeated. The two
setup routines were read line by line on 2026-12-30 and this
section was written from them, not from PSEUDOCODE 49.3, which
this section replaces for the body of `getECMeshParameters`
(49.4, `gatherRayBounds`, stands). Names are the ones the code
uses; names marked NEW do not exist yet.

**The rule that governs every line below** (DESIGN 45.3): the
radii, weights and positions that reach the setup file are formed
by the arithmetic of the present code, in the present order.
Where a line below is marked AS NOW, the expression of the
present code is carried over unchanged.

### 69.2 Module data

```
siteSampleMaxRadius      # REMOVED.
potLatticeSep            # REMOVED.
```

Everything else in the module's list of data stays.

### 69.3 findRayLengths (NEW)

```
findRayLengths(siteIndex, maxRadius, maxRadiusSqrd,
               boundVectors, boundDistSqrd,     # work, inout
               rayLength, rayEndPlane,          # out
               boundSite, boundFraction):       # work, optional
  # in:   siteIndex        the potential site
  #       maxRadius        the greatest length of any ray
  #       maxRadiusSqrd    its square
  # work: boundVectors(dim3, :), boundDistSqrd(:)
  #         allocatable; the caller owns them; gatherRayBounds
  #         makes them longer when they are full
  # out:  rayLength(numSampleVectors)     length of each ray
  #       rayEndPlane(numSampleVectors)   which plane of
  #         boundVectors ends each ray; 0 for a ray that reaches
  #         maxRadius
  # work, optional (both or neither):
  #       boundSite(:), boundFraction(:)   for each plane, the
  #         site behind it and the fraction f at which it lies.
  #         They are for the force on the atoms (PSEUDOCODE
  #         72.3) and are passed on to gatherRayBounds, which
  #         fills them (49.4).

  gatherRayBounds(siteIndex, maxRadius, maxRadiusSqrd,
                  boundVectors, boundDistSqrd, numBounds,
                  boundSite, boundFraction)

  for j = 1 .. numSampleVectors:
    currentMaxRadius = maxRadius
    endPlane         = 0
    for k = 1 .. numBounds:
      siteAngleDot = sum(boundVectors(:, k) * angSampleVectors(:, j))
      if siteAngleDot <= smallThresh: cycle          # AS NOW
      crossing = boundDistSqrd(k) / siteAngleDot     # AS NOW
      if crossing < currentMaxRadius:
        currentMaxRadius = crossing
        endPlane         = k
    rayLength(j)   = currentMaxRadius
    rayEndPlane(j) = endPlane
```

The present code writes `currentMaxRadius = min(crossing,
currentMaxRadius)`. The test `crossing < currentMaxRadius`
followed by the assignment gives the same number in every case,
and lets the plane be recorded with it. When two planes cross a
ray at exactly the same length the first of them is recorded.

### 69.4 layOutRay (NEW)

```
layOutRay(rayLength, minRadius, covRadiusHalf, weightFactor,
          numPoints, numOrdinary,                # out
          pointRadius, pointWeight):             # out, optional
  # in:   rayLength       length of the ray
  #       minRadius       sqrt(rSampleIn / largest exponent of
  #                       the site's type)
  #       covRadiusHalf   half the covalent radius of the type
  #       weightFactor    (1 - rSampleSpace) / sqrt(rSampleSpace)
  # out:  numPoints       points on the ray, closing point
  #                       included
  #       numOrdinary     points before the closing point (equal
  #                       to numPoints when there is none)
  # optional, given together or not at all:
  #       pointRadius(:)  distance of each point from the site
  #       pointWeight(:)  weight of each point
  #   A caller that only counts leaves them out.

  currentPointRadius = rayLength
  weightingIndex     = 2
  endPointFactor     = 0.5
  numPoints          = 0

  loop:
    numPoints = numPoints + 1
    if arrays given:
      pointRadius(numPoints) = currentPointRadius
      pointWeight(numPoints) = angSampleWeights(weightingIndex) *
            weightFactor * endPointFactor * currentPointRadius**3
                                                     # AS NOW
    endPointFactor = 1.0

    if currentPointRadius < covRadiusHalf or
       currentPointRadius < minRadius:  weightingIndex = 1

    if angSampleWeights(weightingIndex) < smallThresh:
      numOrdinary = numPoints
      exit

    if currentPointRadius < minRadius:
      numOrdinary = numPoints
      numPoints   = numPoints + 1
      currentPointRadius = currentPointRadius * sqrt(rSampleSpace)
      if arrays given:
        pointRadius(numPoints) = 0.75 * currentPointRadius
        pointWeight(numPoints) = angSampleWeights(1) *
              (currentPointRadius**3) / 3.0          # AS NOW
      exit

    currentPointRadius = currentPointRadius * rSampleSpace
```

- The weight of a point is formed BEFORE the zone of that point
  is tested, so a point takes the weight of the zone the point
  outside it was found in. This is what the present code does and
  it is kept (it matters only when the two zone weights differ,
  which the decks do not use).
- The present placing loop forms `sqrt(rSampleSpace)` once, as
  `rSampleSpaceSqrt`, and so does the caller's `weightFactor`.
  The routine uses the same single value.
- Where the present code places the closing point at
  `0.75 * currentPointRadius * currentAngleVector(:) + ...`, the
  caller now writes `pointRadius(k) * currentAngleVector(:) +
  ...`. Fortran evaluates the first from the left, as
  `(0.75 * currentPointRadius) * vector`, so the two are the same
  arithmetic.

### 69.5 getECMeshParameters

```
getECMeshParameters:
  timeStampStart(5)

  allocate boundVectors(dim3, 64), boundDistSqrd(64)       # AS NOW
  allocate rayLength(numSampleVectors),                    # NEW
           rayEndPlane(numSampleVectors)                   #   local

  if printXCMesh == 1:                                     # AS NOW
    write (200) numPotSites; write (200) numSampleVectors
    for i = 1 .. numPotSites: write (200) potSites(i)%cartPos

  numRayPoints  = 0
  maxRadius     = sqrt(rSampleOut / minPotAlpha)
  maxRadiusSqrd = maxRadius ** 2
  weightFactor  = (1 - rSampleSpace) / sqrt(rSampleSpace)

  for i = 1 .. numPotSites:
    if covalentRadius of the type of site i < smallThresh: cycle
    currentCovRadiusHalf, minRadius:                       # AS NOW
    currentNumRayPoints = 0

    findRayLengths(i, maxRadius, maxRadiusSqrd,            # 69.3
                   boundVectors, boundDistSqrd,
                   rayLength, rayEndPlane)

    for j = 1 .. numSampleVectors:
      if printXCMesh == 1:
        # The radii are wanted, so the ray is laid out in full.
        layOutRay(rayLength(j), minRadius, currentCovRadiusHalf,
                  weightFactor, numPoints, numOrdinary)    # count
        allocate printRadius(numPoints), printWeight(numPoints)
        layOutRay(..., numPoints, numOrdinary,
                  printRadius, printWeight)
        write (200) angSampleVectors(:, j), rayLength(j)
        for k = 2 .. numOrdinary: write (200) printRadius(k)
        write (200) "END"
        deallocate printRadius, printWeight
      else:
        layOutRay(rayLength(j), minRadius, currentCovRadiusHalf,
                  weightFactor, numPoints, numOrdinary)    # count
      currentNumRayPoints = currentNumRayPoints + numPoints

    numRayPoints = max(currentNumRayPoints, numRayPoints)
    progress marks on unit 20:                             # AS NOW

  maxNumRayPoints = numRayPoints
  deallocate boundVectors, boundDistSqrd, rayLength, rayEndPlane
  timeStampEnd(5)
```

**What unit 200 holds is unchanged.** The present loop writes the
position of each site inside its first loop over the sites, before
the test of the covalent radius; then for each ray the direction
and the length, then the radius after each multiplication by the
spacing, then "END". The radii after each multiplication are the
ordinary points after the first, `printRadius(2 .. numOrdinary)`;
the closing point was never written and is not written now.

The first loop over the sites of the present routine, which filled
`potLatticeSep`, goes; only its write of the site positions stays.

### 69.6 makeECMeshAndOverlap

Only what changes is listed. Everything else is AS NOW, in
particular the whole of the loop over a ray's points that sums
the Gaussians (the loops over `l`, `m` and `n`), the accumulation
of `exchCorrOverlap`, and every write to the setup file.

```
makeECMeshAndOverlap:
  timeStampStart(7)
  read the status of the group; if it is complete:
    write the message, timeStampEnd(7), close the attribute,
    return                                                 # AS NOW
    # Nothing is allocated at this point any more, so nothing is
    #   left behind by this return.

  rSampleSpaceSqrt = sqrt(rSampleSpace)                    # AS NOW
  allocations of radialWeight, exchRhoOp, exchCorrOverlap,
    currentPotAlphas, exchangePointRadius:                 # AS NOW
  allocate boundVectors(dim3, 64), boundDistSqrd(64)       # NEW
  allocate rayLength(numSampleVectors),                    # NEW
           rayEndPlane(numSampleVectors)
  allocate rayPointRadius(maxNumRayPoints),                # NEW
           rayPointWeight(maxNumRayPoints)
  maxRadius     = sqrt(rSampleOut / minPotAlpha)           # NEW here
  maxRadiusSqrd = maxRadius ** 2

  for i = 1 .. numPotSites:
    radialWeight(:) = 0; skip a site without covalent radius;
    covalentRadiusHalf; exchRhoOp(:,:,:) = 0;
    numRayPoints = 0; weightFactor; minRadius:             # AS NOW

    # Was: currentPotLatticeSep = potLatticeSep(:, i).
    findLatticeVector(potSites(i)%cartPos, latticeVector)
    currentPotLatticeSep(:) = potSites(i)%cartPos(:) -
                              latticeVector(:)

    findRayLengths(i, maxRadius, maxRadiusSqrd,            # 69.3
                   boundVectors, boundDistSqrd,
                   rayLength, rayEndPlane)

    for j = 1 .. numSampleVectors:
      currentAngleVector = angSampleVectors(:, j)

      # Was: the "do while" loop that placed the points.
      layOutRay(rayLength(j), minRadius, covalentRadiusHalf,
                weightFactor, currentNumRayPoints, numOrdinary,
                rayPointRadius, rayPointWeight)            # 69.4
      for k = 1 .. currentNumRayPoints:
        exchangePointRadius(:, numRayPoints + k) =
              rayPointRadius(k) * currentAngleVector(:) +
              currentPotLatticeSep(:)
        radialWeight(numRayPoints + k) = rayPointWeight(k)
      numRayPoints = numRayPoints + currentNumRayPoints

      for k = numRayPoints - currentNumRayPoints + 1 .. numRayPoints:
        the sums of the Gaussians at point k:              # AS NOW

    accumulate exchCorrOverlap; write the site;
    progress marks:                                        # AS NOW

  write exchCorrOverlap; record completion:                # AS NOW
  deallocate currentPotAlphas, exchangePointRadius,
             radialWeight, exchRhoOp, exchCorrOverlap      # AS NOW
  deallocate boundVectors, boundDistSqrd, rayLength,       # NEW
             rayEndPlane, rayPointRadius, rayPointWeight
  # The two releases of potLatticeSep and siteSampleMaxRadius go.
  timeStampEnd(7)
```

- `rayPointRadius` and `rayPointWeight` are given the length
  `maxNumRayPoints`, the largest number of points of any one
  SITE, which no single ray can exceed.
- `weightFactor` is the site-level value the present code forms,
  `(1 - rSampleSpace) / rSampleSpaceSqrt`.
- The two local variables `weightingIndex` and `endPointFactor`
  of this routine, and `currentPointRadius`, are no longer used
  here and go. `latticeVector` is already a local of the routine.

### 69.7 setupSCF

```
# Was, on every process:
#   call getECMeshParameters
#   call setIntegralDims
#   if (mpiRank == 0) then
#      call initHDF5_SCF (maxNumRayPoints, numStates)
#      call makeECMeshAndOverlap
#   endif

call setIntegralDims                  # every process, AS NOW
if mpiRank == 0:
  getECMeshParameters                 # MOVED: root only
  initHDF5_SCF(maxNumRayPoints, numStates)
  makeECMeshAndOverlap
```

`setIntegralDims` does not read anything that
`getECMeshParameters` sets (checked when this was written: it
sizes the integral datasets from the basis dimensions), so the
two may change order. The comment above the block is extended to
say that the mesh, its count included, is the root's alone, and
why.

### 69.8 Checks

The four tests of DESIGN 45.5, run under
`jobs/claude/xc_mesh_one_rule/`, with an engine built from a
clean copy of the commit plus this change. All four passed on
2026-12-30; the results are in DESIGN 45.5.
