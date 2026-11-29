## 19. LAT Optical Integration (DESIGN 12)

The optical properties accumulate their broadened spectrum
by Gaussian smearing over IBZ k-points.  This section
specifies the tetrahedron alternative that DESIGN 12 adds
alongside it.  Both pathways remain, selected by
`kPointIntgCode`, and neither replaces the other.

The quantity integrated is a joint density of states over
band PAIRS: the surface where `e_j(k) - e_i(k)` equals the
output energy, weighted by the squared momentum matrix
element.  Section 8 solves the same shape of problem for the
partial DOS, and this section follows its two-pass
structure, with the band-energy DIFFERENCE where section 8
has a band energy and the squared matrix element where it
has a Mulliken projection.

### 19.1 What is dispatched, and what is not

DESIGN 12.2 restructures the optical path to match the DOS
path rather than imitate it.  `optcCond` and
`optcCondPOPTC` move to module scope in O_OptcSpectra,
`printOptcResults` splits in two, and `subroutine optc`
calls the halves in turn -- which is where and how
`subroutine dos` already makes the same choice.

```
# subroutine optc, in imago.F90.  Compare subroutine dos
#   immediately above it: same shape, same place.
call computeOptcSpectra(doOPTC)
call printOptcSpectra(doOPTC)


# computeOptcSpectra, in O_OptcSpectra.  Setup, then the
#   pathway choice.  Both branches leave the same module
#   arrays filled, so the printer never learns which ran.
build energyScale
allocate optcCond (and optcCondPOPTC if decomposing)

if kPointIntgCode == 1:
   latFactor = the DESIGN 12.4 normalization
   call accumulateOptcCond_LAT(latFactor)
   if detailCodePOPTC /= 0:
      call accumulateOptcCondPOPTC_LAT(latFactor)
else:
   kPointFactor = kPointWeight * 0.5 / sigmaSqrtPi
                  / hartree / spin
   call accumulateOptcCond(kPointFactor, sigma)
   if detailCodePOPTC /= 0:
      call accumulateOptcCondPOPTC(kPointFactor, sigma)
```

**On the names.**  `getOptcCond` does not get anything; it
accumulates into an array handed to it, so it and its
partner are renamed to say so.  The `_LAT` suffix marks the
integration method and the unsuffixed name is the Gaussian
one, following section 3's convention for
`electronPopulation`.  Note that the Gaussian meaning of an
unsuffixed name is a convention rather than something the
name states.

**What is shared and what is not.**  The momentum matrix
elements and the decomposition index of section 18 are
shared: both pathways need the same physics from the same
eigenvectors.  What diverges is how the resulting transition
strengths are indexed, filtered, ranged and occupied --
section 19.2 -- so the producers differ even though the
physics inside them does not.  Downstream nothing changes:
the accumulators leave the same arrays the printer already
consumes, and the `1/E` scaling and unit conversion stay in
`printSpectrum` where they are.

### 19.2 Pass 1: re-index the matrix elements by band pair

**This pass exists because the Gaussian path's storage
cannot be reused.**  `transitionProb` is indexed by a
position in a list sorted by transition energy, and the
band identity is discarded by that sort; the pair count and
the band ranges also vary per k-point.  A tetrahedron needs
the same band pair at all four corners, so the LAT path
stores under a band-pair index instead (DESIGN 12.4).

**The physics is shared; only the bookkeeping differs.**
Five things separate this producer from `computePairs`, and
only one of them is the sort: the storage slot, the
cutoff filtering, the band range, the occupation source, and
the ordering.  None of them touches the momentum matrix
element itself.  So the construction of `conjWaveMomSum` --
the sum over basis functions of the conjugated wave function
against the momentum matrix, which is the expensive part and
the part where an error would be hardest to see -- is
extracted into a routine both producers call.

### 19.2.1 What this pass consumes, and from where

This producer attaches to a running program rather than
standing alone, so its inputs are listed before its
algorithm.  Each row is the answer to "who fills this, and
when": the rows are what the code below is entitled to
assume, and a later reader checks them against the source
rather than trusting the prose.

```
quantity            supplied by                 when
--------------------------------------------------------
valeVale,           readDataSCF / readDataPSCF, once per
valeValeMM            called in                 (spin,
                      computeTransitions          k-point)
energyEigenValues   the secular solution,       resident
                      dimensioned (numStates,     for ALL
                      numKPoints, spin)           k-points
firstOccupiedState  getEnergyStatistics,        before the
  and companions      per (k-point, spin)         loop
electronPopulation  computeElectronPopulation   NOT on the
  _LAT                _LAT, called only from      optical
                      subroutine bond             path
tetrahedra,         generateTetrahedra, from    before optc
  tetraVol            initializeKPoints when      runs
                      kPointIntgCode == 1
fullKPToIBZKPMap,   the IBZ fold in             before optc
  fullKPToIBZOpMap    initializeKPointMesh        runs
pOptcIndex,         buildPOPTCIndex, called    before the
  segmentBase,        once from                   k-point
  slotsPerSegment,    computeTransitions          loop
  sumNumPartials,
  partialPerm
```

**A row's "when" has two halves, and the second one is where
this section went wrong.**  Every row above says when a
quantity is FILLED.  For anything the code releases, when it
is FREED is equally part of the contract, and a consumer
that runs in a later phase can be starved by a release that
looked correct beside the loop that built it.  The rule that
holds is that **a lifetime spans every consumer**, not that
the routine owning a loop owns what the loop used.

Two quantities here run past the k-point loop and must not
be freed with it:

  - `pairIsWanted`, read by both accumulators to skip band
    pairs that were never filled.
  - `partialPerm`, read by the decomposed accumulator of
    19.4 to permute the two partial indices at each corner.

Both are therefore released by `subroutine optc` after the
spectra have been written, alongside the banded stores they
describe.  `cleanUpPOPTCIndex` is called from there for the
same reason, rather than at the end of `computeTransitions`.

Two of these rows decide the structure, and they are the
reason this section can no longer be written as a routine
that owns a loop over k-points.

**The momentum matrix is loaded per k-point, inside a loop
this pass does not own.** `computeTransitions` reads it and
then calls a producer once, and `buildConjWaveMomSum`
consumes what was read rather than reading anything itself.
A producer owning its own k-point loop would have to
duplicate that read, including its SCF and post-SCF variants
and its PACS matrix codes -- two copies of the logic that
decides what to read, free to drift apart.  **So the banded
producer is called once per k-point from inside the existing
loop, exactly where `computePairs` is called today**, and
the array it fills is allocated before the loop because it
spans every k-point.  This also satisfies for free the
one-call-per-read rule that the Gamma build needs, since the
in-place Hermiticity fix runs once per read either way.

**`electronPopulation_LAT` is absent on this path.** It is
built inside `subroutine bond`, which `subroutine optc` never
reaches, so an optics-only run finds it unallocated. The
optical path calls it once, before the k-point loop, after
the eigenvalues have been shifted to put the Fermi level at
zero -- which is why the energy argument is zero.

```
function buildConjWaveMomSum(firstFin, lastFin,
                             initComponent, finComponent,
                             conjWaveMomSum):
    # Exactly the loop that computePairs runs today, lifted
    #   unchanged.  Both pathways call it; neither owns it.
    #
    # It takes NO k-point or spin argument. The wave
    #   functions and the momentum matrix are module arrays
    #   that the caller has already loaded for the k-point
    #   in hand, so passing an index would imply a lookup
    #   this routine does not perform.
    #
    # The POPTC counterpart, buildConjWaveMomSumPOPTC,
    #   carries the extra partial index of section 18 and is
    #   extracted the same way.
    ...


function computeTransProbBanded(h, numKPoints,
        firstInitAll, lastInitAll,
        firstFinAll,  lastFinAll):

    # PRECONDITION, and it is not met by the existing call
    #   sequence.  computeElectronPopulation_LAT is invoked
    #   from subroutine bond, which subroutine optc never
    #   reaches; an optics-only run leaves the array
    #   unallocated.  The optical path calls it here, after
    #   the eigenvalues have been shifted so the Fermi level
    #   sits at zero, which is why the argument is zero.
    if kPointIntgCode == 1 and
            .not. allocated(electronPopulation_LAT):
       call computeElectronPopulation_LAT(0.0)

    # The band ranges are per k-point arrays.  The banded
    #   store must span the UNION over k-points, so that a
    #   band pair present at any corner has a slot at every
    #   corner.  Taking the per-k range here is the error
    #   that would leave holes at exactly the k-points a
    #   metal's Fermi surface passes through.
    initLo = min over k of firstInitAll(k, h)
    initHi = max over k of lastInitAll(k, h)
    finLo  = min over k of firstFinAll(k, h)
    finHi  = max over k of lastFinAll(k, h)

    # INDEX ORDER IS DELIBERATE (DESIGN 12.4).  Fortran
    #   stores the leftmost index fastest.  Section 19.3
    #   holds the band pair fixed and walks tetrahedra,
    #   fetching four different k-points per tetrahedron,
    #   so kIBZ belongs immediately after the component and
    #   NOT last.  The whole block (:, :, i, j) is then
    #   contiguous -- three components by the k-point count,
    #   tens of kilobytes -- and stays cache resident across
    #   every tetrahedron for that band pair.  Writing the
    #   more obvious (dim3, i, j, kIBZ) instead strides by
    #   dim3*nOcc*nUnocc on each corner and misses on every
    #   one.  Do not reorder this without reordering 19.3.
    allocate transProbBanded(dim3, numKPoints,
                             initLo:initHi, finLo:finHi)
    transProbBanded = 0.0

    for kIBZ = 1 to numKPoints:
       conjWaveMomSum = buildConjWaveMomSum(kIBZ, h, ...)

       for i = initLo to initHi:
          for j = finLo to finHi:

             # The squared momentum matrix element times the
             #   initial state's occupancy and the final
             #   state's vacancy.  Occupancies come from
             #   electronPopulation_LAT on this path, not
             #   from the Gaussian electronPopulation, so
             #   that one scheme sets both the geometry and
             #   the filling (DESIGN 12.4c).
             #
             # No cutoff test here.  computePairs drops
             #   pairs failing the transition-energy cutoff,
             #   which is safe when each k-point stands
             #   alone and unsafe here: a pair may fail at
             #   one corner of a tetrahedron and pass at the
             #   other three.  The pruning is done instead by
             #   the pre-pass of 19.2.2, over all k-points at
             #   once, and reaches this loop as pairIsWanted.
             for c = 1 to dim3:
                transProbBanded(c, kIBZ, i, j) =
                      |M_ij^c(kIBZ)|^2
                      * occ(i, kIBZ) * (1 - occ(j, kIBZ))

    return transProbBanded
```

### 19.2.1a The decomposed producer

Everything above describes the undecomposed store.  A partial run
needs both: the total spectra are wanted whether or not a
decomposition was requested, exactly as on the Gaussian side, so
the undecomposed producer runs in both cases and the decomposed
one runs in addition.

```
function computeTransProbPOPTCBanded(kIBZ, h):
    # Same loops, same occupancies, same pruning mask.  What
    #   changes is that the matrix element is resolved by partial
    #   instead of collapsed, so conjWaveMomSum comes from
    #   buildConjWaveMomSumPOPTC and carries the final-state
    #   partial as an extra index.
    for i, j in the wanted band pairs:
       for c = 1 to dim3:

          # Resolve by the partial the INITIAL basis function
          #   belongs to.  The final-state partial is already
          #   carried by conjWaveMomSum.
          pairMatrix(:,:) = 0
          for basisFn = 1, valeDim:
             for n = 1, sumNumPartials:
                pairMatrix(pOptcIndex(basisFn), n) +=
                      wavefn(basisFn, i)
                      * conjWaveMomSum(basisFn, n, jSlot, c)

          # The totals that turn a sum of squares back into a
          #   squared sum, which is what makes the partials add
          #   up to the undecomposed transition probability.
          sumRe = sum of the real parts of pairMatrix
          sumIm = sum of the imaginary parts of pairMatrix

          # n OUTER, o INNER.  o is the leftmost index of both
          #   the scratch matrix and the store, so it runs
          #   innermost.
          for n = 1, sumNumPartials:
             for o = 1, sumNumPartials:
                transProbPOPTCBanded(o, n, c, kIBZ, i, j) =
                      (Re(pairMatrix(o,n)) * sumRe
                       + Im(pairMatrix(o,n)) * sumIm)
                      * occ(i, kIBZ) * (1 - occ(j, kIBZ))
```

**Store layout, and why its rule is weaker than 19.2's.**  The
order is `(o, n, dim3, kIBZ, i, j, spin)`.  The same reasoning
applies -- leftmost is fastest, choose against the consuming loop
-- but it cannot reach the same conclusion, because this array is
far too large to hold one band pair's slice in cache.  So the aim
narrows to keeping the pair matrix for one component at one
corner contiguous, and running the partial loops leftmost-index
innermost.  The accumulation's destination stays scattered
whatever is done, since permuting the two partial indices is the
entire purpose of the operation (DESIGN 12.4).

**The decomposition index is built once, before the loop.**
Section 18 describes it as a standalone construction and it now
is one: `buildPOPTCIndex` fills `pOptcIndex`, `segmentBase`,
`slotsPerSegment`, `sumNumPartials` and `partialPerm`.  Two
reasons it cannot stay inside a producer.  The tetrahedron
store is sized from `sumNumPartials`, which is therefore needed
before the loop begins; and both producers read the index while
neither owns it, so a producer that freed it would be guessing
whether it was the last to run.

**It is released after the SPECTRA are written, not after the
loop ends.**  `cleanUpPOPTCIndex` is called from `subroutine
optc`, which is the routine that owns the whole optical phase.
Releasing it at the end of `computeTransitions` instead is
wrong, and wrong silently: the accumulation of 19.4 runs later
and reads `partialPerm`, so the table it needs would already be
gone, its `allocated` guard would read false, and the corner
permutation would be skipped without any complaint.  A guard
written to protect a legitimately absent table cannot tell that
case apart from a table freed too early -- which is why the
lifetime has to be settled here rather than left to the guard.

The tempting shorter rule, that the routine owning the loop
owns the lifetime, is what produced that error.  It is right
about who must not free the index (the producers inside the
loop) and wrong about who must (the phase, not the loop).

### 19.2.2 Cost, measured against the Gaussian producer

**Pass 1 costs almost exactly what the Gaussian pass costs,
which is not obvious and is worth showing.**  The dominant
term is building `conjWaveMomSum`: three components by the
final-state count by `valeDim` squared, per k-point.  That
term is IDENTICAL in both pathways, because the array is
built for the whole final-state range BEFORE any cutoff is
applied.  `computePairs` prunes with two `exit` statements
inside the pair loop, so what the cutoff actually saves is
the per-pair dot product, three components by `valeDim`
each -- not the expensive part.

Putting numbers on it, for the KNbO3 case where `valeDim` is
90 with roughly 20 occupied and 50 unoccupied states in
range: the shared build is about 1.2 million multiply-adds
per k-point, while the complete unpruned set of pairs costs
about 270 thousand.  **So a producer that prunes nothing at
all pays at most about twenty percent more than one that
prunes perfectly.**

Where pruning does matter is STORAGE, and there it matters a
great deal for the decomposed case.  Each retained pair
costs three doubles per k-point for the total spectra, but
three times `sumNumPartials` squared for the pair matrix --
about 31 kilobytes per pair per k-point at 36 partials.

So the pruning is worth keeping, and it can be recovered
without touching a single matrix element:

```
# Cheap pre-pass, eigenvalues only.  Cost is one subtraction
#   per (i, j, k), which is nothing beside a valeDim squared
#   build, and it runs before any matrix element is formed.
#
# A band pair is worth storing if its transition energy
#   falls within the cutoff at ANY k-point.  Taking the
#   minimum over k is what makes this safe for tetrahedra: a
#   pair that is out of range at one corner and in range at
#   another must still be present at both.
for i, j in the union band ranges:
   pairIsWanted(i,j) = ( min over k of
                         (eigen(j,k,h) - eigen(i,k,h)) )
                       <= maxTransEnergy
```

**Pass 2 is where the real cost sits, and it hinges on one
implementation choice.**  The Gaussian accumulation is
`numKPoints x pairs x W_gauss`, where `W_gauss` is the
number of energy bins a single transition actually reaches
before the exponent cuts it off.  The LAT accumulation is
`numTetrahedra x pairs x W_tetra`, where `numTetrahedra` is
six times the FULL mesh count and `W_tetra` is the number of
bins spanned by the four corner values of the energy
difference.

Those widths are only real if the energy loop is BOUNDED.
As written today, `getOptcCond` loops over every energy
point and tests inside the loop, so with the 5001-point
grid these runs use and a Gaussian reaching about 140 bins,
roughly thirty-five evaluations in thirty-six are discarded.
That is tolerable at `numKPoints` of four.  It would not be
tolerable here: the same mesh gives 384 tetrahedra against
those four k-points, so the unbounded form would do about
ninety-six times the outer iterations, each sweeping all
5001 points.  **Compute the first and last energy index from
`sortedDiff(1)` and `sortedDiff(4)` and loop only that
range.  This is not an optimization to add later; the
unbounded form is not viable.**

With the loop bounded, the ratio of LAT to Gaussian work is
six times the IBZ reduction factor times `W_tetra` over
`W_gauss`.  For the KNbO3 mesh that is roughly seventy.

**But the scaling favours LAT, and that is the argument for
paying the constant.**  `W_gauss` is fixed by the broadening
width, so the Gaussian cost grows as the k-point count, or
as the cube of the points per axis.  `W_tetra` is set by how
much the energy difference varies between ADJACENT mesh
points, which falls off as the mesh is refined, so the
tetrahedron count rising as the cube is partly cancelled and
the LAT cost grows roughly as the square.  LAT is the more
expensive method on a coarse mesh and the cheaper one on a
fine mesh, with a crossover that is a measurement rather
than a prediction.  The caveat is that this assumes the
energy difference is roughly linear between adjacent points,
which is the same assumption the tetrahedron method itself
rests on -- so where the assumption fails, the accuracy
argument fails with the cost argument.

### 19.3 Pass 2: tetrahedron accumulation, total spectra

```
function accumulateOptcCond_LAT(transProbBanded, eigenValues,
        tetrahedra, numTetrahedra, tetraVol,
        fullKPToIBZKPMap, fullKPToIBZOpMap,
        energyScale, numEnergyPoints, h):

    optcCond = 0.0

    # The LAT replacement for kPointFactor, derived in
    #   DESIGN 12.4.  tetraVol sums to 1 while kPointWeight
    #   sums to 2, so sum(kPointWeight) restores the scale.
    #   The Gaussian normalization 1/(sigma*sqrt(pi)) is
    #   absent because the corner density weight IS the
    #   delta function, evaluated exactly.  The other three
    #   factors belong to the quantity rather than to the
    #   integration and are carried over unchanged -- the
    #   0.5 especially, which stops the k-point weights from
    #   counting two electrons per state a second time.
    #   Dropping it would halve every spectrum.
    latFactor = sum(kPointWeight) * 0.5
                / hartree / real(spin)

    for i = initLo to initHi:
       for j = finLo to finHi:
          for T = 1 to numTetrahedra:

             for c = 1 to 4:
                kFull(c) = tetrahedra(c, T)
                kIBZ(c)  = fullKPToIBZKPMap(kFull(c))
                opIdx(c) = fullKPToIBZOpMap(kFull(c))

                # The DIFFERENCE band is what the corner
                #   weights are built from.  Both
                #   eigenvalues are read at the same IBZ
                #   representative, and e(Rk) = e(k), so no
                #   permutation enters here.
                epsDiff(c) = eigenValues(j, kIBZ(c), h)
                           - eigenValues(i, kIBZ(c), h)

             sigma      = argsort(epsDiff)
             sortedDiff = epsDiff(sigma)

             for iE = 1 to numEnergyPoints:
                E = energyScale(iE)
                if E < sortedDiff(1) or E >= sortedDiff(4):
                   cycle

                cornerDOSWt_LAT(1:4) =
                      bloechlCornerDOSWt(E, sortedDiff)

                for c = 1 to 4:
                   # The weights come back in SORTED corner
                   #   order.  sigma(c) carries each one
                   #   back to the corner it belongs to, and
                   #   the matrix element must be fetched
                   #   for THAT corner.  Fetching for corner
                   #   c instead pairs a weight with the
                   #   wrong k-point and yields a plausible
                   #   spectrum rather than a broken one
                   #   (DESIGN 12.4a).
                   orig = sigma(c)
                   kIc  = kIBZ(orig)

                   # kIc is the SECOND index, so this slice
                   #   sits inside the block already held
                   #   for this band pair (19.2).
                   optcCond(:, iE, h) +=
                         cornerDOSWt_LAT(c) * tetraVol
                         * latFactor
                         * transProbBanded(:, kIc, i, j)

    return optcCond
```

**What is deliberately absent: the Cartesian rotation.**
The momentum operator is a vector, so the components at a
full-mesh corner are mixed by the operation `opIdx(orig)`
relative to the IBZ representative.  The loop above does not
apply that mixing, exactly as the Gaussian path does not.
The isotropic column is unaffected, because summing the
three components is a trace and the mixing cancels
(PSEUDOCODE 7a proves this for the pair matrix and the
argument is the same here); the per-axis columns remain
unverified.  **This is TODO O3, and this loop is where its
fix belongs** -- rotate `transProbBanded(:, i, j, kIc)` by
`opIdx(orig)` at the fetch.  It is not attempted here so
that the integration change can be validated on its own.

### 19.4 The partial counterpart

Identical in structure, with the pair matrix carried through
and both of its indices permuted at the corner.

```
function accumulateOptcCondPOPTC_LAT(
        transProbPOPTCBanded, ...):

    optcCondPOPTC = 0.0
    latFactor     = sum(kPointWeight) * 0.5
                    / hartree / real(spin)

    ... same band, tetrahedron, corner and energy loops ...

                for c = 1 to 4:
                   orig = sigma(c)
                   kIc  = kIBZ(orig)
                   R    = opIdx(orig)

                   # b OUTER, a INNER.  The partial store is
                   #   laid out (a, b, dim3, kIBZ, i, j), so
                   #   a is the fastest index and must be
                   #   the innermost loop.  This array is
                   #   far too large to hold a band pair's
                   #   slice in cache, so the aim here is
                   #   narrower than in 19.3: keep the walk
                   #   over the pair matrix sequential.  The
                   #   destination stays scattered whatever
                   #   is done, because the permutation is
                   #   the whole point (DESIGN 12.4).
                   for b = 1 to sumNumPartials:
                      bRot = partialPerm(R, b)
                      for a = 1 to sumNumPartials:
                         aRot = partialPerm(R, a)

                         optcCondPOPTC(aRot, bRot, :, iE, h)
                            += cornerDOSWt_LAT(c) * tetraVol
                               * latFactor
                               * transProbPOPTCBanded(
                                    a, b, :, kIc, i, j)
```

`partialPerm` is built by section 18 and is unchanged: the
same table that the star average used serves here.  The
deposit-forward direction matches section 7a -- the partial
that IBZ index `a` represents AT THIS CORNER is
`partialPerm(R, a)` -- so the two blocks express one map and
a reader can check them against each other.

**This loop is the reason the index outlives the k-point
loop** (19.2.1a).  It runs from `computeOptcSpectra`, well
after the producers have finished, and it is the last reader
of `partialPerm`.  A release placed beside the construction,
or beside the loop that filled the stores, leaves this line
indexing a table that is gone.

For the type-grouped detail codes 1 and 2 no permutation is
needed, exactly as in 7a, and `partialPerm` is not built.
Guard the two inner lines with the same
`detailCodePOPTC >= 3` threshold and use `a` and `b`
directly otherwise.

### 19.5 What happens to the star average

**The section 7a block is not called on this path.**  It is
not moved and not modified; it simply does not run.

The reason is worth stating where a reader will look for the
block and fail to find it.  7a exists because the Gaussian
path visits only IBZ representatives and must spread each
one's contribution over the members of its star.  The loop
above visits full-mesh corners directly, and applies the
operation once per corner as the matrix element is fetched.
That is the same arithmetic reaching the same answer by a
shorter route, so applying both would double-count the
symmetry.

7a remains live and necessary on the Gaussian path.  Both
pathways must be correct under IBZ reduction; they reach it
differently.

### 19.6 Guards and checks

**Degenerate corners.**  When the four `epsDiff` values
coincide the analytic denominators vanish.  Section 2a's
guards apply unchanged, but the case is not rare here:
parallel bands make `epsDiff` flat by construction, and
parallel bands are what produce the sharp structure an
optical spectrum is computed to show (DESIGN 12.4d).  Test
this branch directly rather than assuming it is inherited.

**The band-pair union, not the per-k range.**  Stated in
19.2 and repeated because it fails silently: a store built
from one k-point's `firstOccupiedState` leaves holes at
other corners.

**Cross-checks available.**

- The partials must still sum to the total, since the
  accumulation is linear in the pair matrix.  This holds
  under any permutation of the two indices and so proves
  nothing about the unfolding -- the same blindness section
  7a records.
- The two pathways must converge to the same spectrum as
  the mesh is refined.  This is the real check, and DESIGN
  12.5 governs how to run it: `sigmaOPTC` means different
  things on the two paths, so hold its MEANING fixed rather
  than its value.
- A gapped system must give a spectrum that is identically
  zero below the gap on both paths.  Under LAT this is
  exact rather than approximate, since no broadening leaks
  weight below `sortedDiff(1)`.

---

