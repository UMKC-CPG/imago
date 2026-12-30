## 68. The Real-Space Sum of the Residual-Charge Potential
## (DESIGN 43; BUG-037)

One loop of `residualQ` in `src/imago/elecStat.f90` changes. Nothing
else in the routine, and nothing in `neutralAndNuclearQPot`, does.

### 68.1 Seam Inventory

Read from the code on 2026-12-30.

- `cellDimsReal(3, numCellsReal)`, `cellSizesReal(numCellsReal)`
  of `O_Lattice`: the lattice vectors and their squared lengths,
  made by `makeLattice` and sorted there by squared length,
  ascending. Allocated in the lattice setup, released by
  `cleanUpLattice` at the end of the run. `residualQ` imports
  `cellDimsReal` today; it gains `cellSizesReal` in the same `use`
  statement.
- `minSepVector(3)`: local; the separation of the two sites less
  the vector `findLatticeVector` returns. Set once for each pair
  of sites, before the loop over the Gaussians of the first site.
- `minReducedAlphaSqrt(k)`, `reducedPotAlphaSqrt(k,1)`: local;
  `sqrt(m0)` and `sqrt(m)` of DESIGN 43.1 for Gaussian k of the
  first site. Set when the type of a site changes.
- `logElecThreshSqrt`: local; T of DESIGN 43.1.
- The loop is inside the dealt loop over sites (PSEUDOCODE 28).
  It reads nothing that differs between processes and writes only
  the accumulator `nonLocalResidualQ`, so the deal is unaffected.

### 68.2 The Loop

Before the loop over the Gaussians k of the first site, once for
each pair of sites:

    minSepLength = sqrt(sum(minSepVector(:)**2))

Inside the loop over k, before the loop over lattice vectors:

    ! Beyond this distance an image adds less than the cut-off.
    imageCutoffDist = logElecThreshSqrt /
          min(minReducedAlphaSqrt(k), reducedPotAlphaSqrt(k,1))

    ! No image of a lattice vector longer than this can be nearer
    !   than imageCutoffDist, because |r - R| >= |R| - |r|.
    latticeLeaveSqrd = (imageCutoffDist + minSepLength)**2

The loop over lattice vectors l = 1 to numCellsReal:

    if cellSizesReal(l) > latticeLeaveSqrd: leave the loop

    potSiteOffsetSqrd = sum((minSepVector(:) - cellDimsReal(:,l))**2)

    if potSiteOffsetSqrd < smallThresh:
        add alphaSelfFactor                     (unchanged)
    else:
        potSiteOffset = sqrt(potSiteOffsetSqrd)
        if potSiteOffset > imageCutoffDist: go to the next vector
        add alphaFactor * ( erf(reducedPotAlphaSqrt(k,1) * d)
                          - erf(minReducedAlphaSqrt(k) * d) ) / d
                                                (unchanged)

The test `potSiteOffset > imageCutoffDist` is the old pair of
tests in one: both products exceed T exactly when d exceeds T over
the smaller of the two square roots.

### 68.3 Comments in the Source

The comment above the loop says why there are two tests: the list
is in order of the length of the lattice vector, the distance to
an image is not, so a single far image is skipped and the loop is
left only on the length. It gives the example of two vectors of
equal length on opposite sides of the pair.

### 68.4 Tests

Those of DESIGN 43.5, run under `jobs/claude/residual_exit_fix/`
with an engine built before the change and one built after it from
the same source otherwise.
