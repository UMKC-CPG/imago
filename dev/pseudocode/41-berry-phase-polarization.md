## 41. Electric Polarization by the Berry-Phase Method
## (DESIGN 15; ARCHITECTURE 14; VISION Goal 8)

### 41.1 What this codes

The polarization of an insulating crystal: the overlap between
basis functions at neighbouring k-points (the k-overlap), its
projection onto the core-orthogonalized valence basis, the
phase accumulated around each string of k-points, the
combination of the strings of each direction, and the
conversion to a polarization vector with the ionic part added.

It is written against an implementation that already exists
and already runs. Each subsection says which routine it
governs and whether that routine is new, changed or left
alone; 41.14 collects what is left alone. Nothing here was
modelled on another PSEUDOCODE section. Section 40 was
consulted for the layout of a seam inventory only.

The work is ordered in increments (41.15), each closed by
checks from DESIGN 15.15 before the next is begun. The first
increment changes no result at all.

### 41.2 Seam inventory (read at aaf421d)

DESIGN 15.13 lists every quantity with its owner, allocator
and filler. What this section adds to or changes in each
place, and three facts found while reading that the code
must respect:

- `O_KPoints` (`kpoints.f90`) -- gains one module array,
  `prevKPoint(numKPoints,3)`, and its construction inside
  `makeMTOPIndexMap` (41.3). `mtopKPMap` is filled by three
  counters that each run without a break from 1 to
  `numKPoints`, so string `h` of direction `a` occupies
  positions `(h-1)*N_a + 1` through `h*N_a` of row `a`. The
  array is released where `mtopKPMap` is (`kpoints.f90:2608`).
- `gaussKOverlap` (`integrals3Terms.F90:981`) -- its two atom
  loops, its lattice loop and its loops over Gaussian
  exponents are unchanged. Three things change: the range of
  the second atom loop (41.4), the routine that stores a
  finished pair (41.4), and the allocation of one new array.
  It allocates `coreVale` itself (`:1116`) and `ortho3Terms`
  frees it (`:1525`); the new `valeCoreKO` follows the same
  two lines.
- `ortho3Terms` (`integrals3Terms.F90`) -- called by the
  dipole and momentum integrals with codes 6 and 7. Its body
  treats one k-point at a time, and 41.6 needs a neighbour's
  `coreValeOL` slab, so the k-overlap does not use it and has
  `orthoKOverlap` (41.6, 41.7). The codes 8 and 9 through
  which the k-overlap once passed here, and the `fullFlag`
  branches they selected in `intgOrtho.F90`, went in the
  removal step (41.14).
- `saveCurrentPair` (`intgSaving.F90:363`) -- the k-overlap
  stops calling it. Its `saveFull` argument and the two
  `...SavingFull` routines stayed at this step, because the
  force integrals of the time called it with `saveFull = 1`;
  they were removed with that caller (PSEUDOCODE 70.9).
- `coreValeOL(coreDim,valeDim,numKPoints)` -- allocated and
  filled before the supplementary stage and released after it
  (`imago.F90:541`, `:984`). All slabs are present throughout
  `gaussKOverlap` and `orthoKOverlap`.
- `readDataSCF` / `readDataPSCF` (`secularEqn.F90:1486`,
  `:1660`) -- unchanged apart from the removal of matrix
  codes 6 to 8 (41.14). A call with matrix code `a+2`
  reads the k-overlap of direction `a` at the named
  k-point into `valeValeKO(:,:,a)` AND the eigenvectors of the
  named spin at that k-point into the caller's slab. A call
  with code 0 reads the eigenvectors only. The k-overlap does
  not depend on spin, so it is read with the first spin
  channel and the second is read with code 0.
- **Fact 1: who owns the eigenvector array depends on the
  path.** On the SCF path `secularEqnSCF` allocates
  `valeVale(valeDim,valeDim,spin)` (`secularEqn.F90:137`) and
  it is still allocated when the property dispatch runs; it
  is released by the guarded cleanup at `:1841`. On the
  post-SCF path `secularEqnPSCF` frees it after the last spin
  channel (`:1057`), so the stage must allocate it. The
  existing routine decides by the `inSCF` argument, which is
  right today. The stage instead allocates the array whenever
  it is not allocated (41.8), which is right on both paths
  without depending on what the solvers do, and it releases
  the array only if it allocated it (41.12).
- **Fact 2: the occupations carry the k-point weight.**
  `electronPopulation` holds weight divided by spin for an
  occupied state (`populate.F90:361`), not 1 or 2. It is used
  here only as occupied or not, by comparison with
  `smallThresh` (1e-8, `constants.f90:52`).
- **Fact 3: `gaussKOverlap` is called once on each path**, by
  the SCF and the post-SCF integral drivers in `imago.F90`,
  with the full (not packed) matrix dimensions and the two
  arrays of dataset identifiers for the real and imaginary
  parts. Until the removal step of 41.14 it was called twice,
  the second time to fill a duplicate family of datasets.
- `O_Verboseness` (`verboseness.f90`) -- two rows appended to
  the category table, `detail` and `trace`, neither in
  `normal`; `numCategories` raised from 3 to 5; two parameters
  declared (41.13). `O_MTOP` newly uses the module, which
  depends on nothing but `O_Kinds`, so no cycle follows.
- `subroutine mtop` (`imago.F90:1580`) -- unchanged in what it
  calls: it opens the output files, calls `populateStates`
  and `shiftEnergyEigenValues`, then the polarization stage.
- Stage stamps 32 (k-overlap integrals) and 33 (polarization)
  exist in `timeStamps.f90:178-179` and are kept.

### 41.3 The predecessor table

Governs: `makeMTOPIndexMap` (`kpoints.f90`), changed.

```
# After the three rows of mtopKPMap have been filled:

allocate prevKPoint(numKPoints, 3)

for a in 1..3:
    N = numAxialKPoints(a)
    numStrings = numKPoints / N
    for h in 1..numStrings:
        base = (h - 1) * N
        for i in 1..N:
            k = mtopKPMap(a, base + i)
            if i == 1:
                prevKPoint(k, a) = mtopKPMap(a, base + N)
            else:
                prevKPoint(k, a) = mtopKPMap(a, base + i - 1)
```

`prevKPoint(k,a)` is the k-point one step before `k` on its
string along direction `a`, the first point of a string taking
the last as its predecessor (DESIGN 15.4). Every k-point lies
on exactly one string of each direction, so every entry is
set once. When `N` is 1 a k-point is its own predecessor,
which is correct: the string is a single link from the point
back to itself across one reciprocal lattice vector.

### 41.4 The k-overlap, reference form

Governs: `gaussKOverlap` (`integrals3Terms.F90`), changed;
`saveKOverlapPair` (`intgSaving.F90`), new.

```
# In gaussKOverlap.  Everything not shown is unchanged.

allocate coreVale  (coreDim, valeDim, numKPoints, 3)
allocate valeCoreKO(valeDim, coreDim, numKPoints, 3)   # new
set coreVale, valeCoreKO, valeVale, coreCore to zero

for i in 1..numAtomSites:
    load atom i as the first atom of the pair
    for j in 1..numAtomSites:              # was: j from i
        load atom j as the second atom of the pair
        ... lattice vector, negligibility tests, lattice loop,
            exponent loops, primitive integrals, contraction
            with the radial coefficients, phase factors:
            all as now.  The result is, for each direction a,
            currentPair(:, :, k, a) = sum over D of
                exp(+i k.D) * I_ij(D)          # DESIGN 15.6 (A)
        for a in 1..3:
            kPointLatticeOriginShift(currentPair(:,:,:,a), L)
            saveKOverlapPair(i, j, currentPair(:,:,:,a),
                    valeVale(:,:,:,a), coreVale(:,:,:,a),
                    valeCoreKO(:,:,:,a), coreCore(:,:,:,a))
```

```
subroutine saveKOverlapPair(i, j, pair, vv, cv, vc, cc):
    # The rows of pair are the states of atom i and its
    # columns the states of atom j.  Within each atom the
    # valence states come first and the core states after
    # them, which is the order coreValeSaving already relies
    # on (intgSaving.F90:614).

    nvi, nci = number of valence and core states of atom i
    nvj, ncj = the same for atom j
    vi, ci   = cumulative valence and core offsets of atom i
    vj, cj   = the same for atom j

    for k in 1..numKPoints:
        vv(vi+1:vi+nvi, vj+1:vj+nvj, k) =
            pair(1:nvi, 1:nvj, k)
        if nci > 0:
            cv(ci+1:ci+nci, vj+1:vj+nvj, k) =
                pair(nvi+1:nvi+nci, 1:nvj, k)
        if ncj > 0:
            vc(vi+1:vi+nvi, cj+1:cj+ncj, k) =
                pair(1:nvi, nvj+1:nvj+ncj, k)
        if nci > 0 and ncj > 0:
            cc(ci+1:ci+nci, cj+1:cj+ncj, k) =
                pair(nvi+1:nvi+nci, nvj+1:nvj+ncj, k)
```

Each ordered pair writes its own four blocks and no others.
Nothing is conjugated or transposed, and no block is written
twice. The routine takes no flag.

The negligibility tests inside the pair loop depend only on
the distance between the two atoms and on their elements, so
the pair (j,i) passes them exactly when (i,j) does.

### 41.5 The k-overlap, half-cost form

Governs: `gaussKOverlap` and `saveKOverlapPair`, a second
change made after 41.4 is accepted. This is DESIGN 15.6 (B).
The second atom loop returns to `j` from `i`.

```
# Inside the lattice loop, where the block over the orbitals
# of the two atoms, pairXBasisFn12(:,:,a), has just been
# formed for lattice cell c and direction a:

for a in 1..3:
    for k in 1..numKPoints:
        currentPair(:, :, k, a) +=
            phaseFactor(k, c) * pairXBasisFn12(:, :, a)

        if i != j:
            p = prevKPoint(k, a)
            partnerPair(:, :, k, a) +=
                conjugate(phaseFactor(p, c))
                * transpose(pairXBasisFn12(:, :, a))

# After the lattice loop:

for a in 1..3:
    for k in 1..numKPoints:
        currentPair(:,:,k,a) *= exp(+i * dot(kPoints(:,k), L))
        if i != j:
            p = prevKPoint(k, a)
            partnerPair(:,:,k,a) *=
                exp(-i * dot(kPoints(:,p), L))

    saveKOverlapPair(i, j, currentPair(:,:,:,a), ...)
    if i != j:
        saveKOverlapPair(j, i, partnerPair(:,:,:,a), ...)
```

`partnerPair` has the shape of `currentPair` with its two
orbital dimensions exchanged in meaning: its rows are the
states of atom `j`. The transpose is of the block over
orbitals and carries no complex conjugation. The phase is the
conjugate of the PREDECESSOR's phase factor. For `i == j`
the one block from `currentPair` is complete and nothing more
is written.

The existing `kPointLatticeOriginShift` skips the
multiplication when the dot product is below `smallThresh`;
that shortcut is harmless and may be kept in both
multiplications.

Accepted only when every element of all four arrays agrees
with the reference form to rounding (DESIGN 15.15 check 5).
Until then the reference form is the one in use.

The reference form stays in the source as a build option, so
the comparison can be repeated whenever either form is
touched. Defining the preprocessor symbol
`KOVERLAP_ALL_PAIRS` starts the second atom loop at 1 and
makes no partner; without it the loop starts at `i` and every
pair of different atoms makes its partner. The two additions
to the lattice loop and to the step after it are the routines
`kOverlapPartnerPhaseFactors` and
`kOverlapPartnerOriginShift` (`intgSaving.F90`).

### 41.6 Projecting out the core

Governs: `orthoKOverlap` (`integrals3Terms.F90`), new;
`projectKOverlap` (`intgOrtho.F90`), new.

```
subroutine projectKOverlap(vv, cv, vc, cc, olKet, olBra):
    # vv     (valeDim, valeDim)   in: U^vv   out: T
    # cv     (coreDim, valeDim)   U^cv
    # vc     (valeDim, coreDim)   U^vc
    # cc     (coreDim, coreDim)   U^cc
    # olKet  (coreDim, valeDim)   O(k),  the filing k-point
    # olBra  (coreDim, valeDim)   O(k'), its predecessor
    #
    # T = U^vv - O(k')^H U^cv - U^vc O(k)
    #          + O(k')^H U^cc O(k)              DESIGN 15.7
    #   = U^vv - U^vc O(k)
    #          - O(k')^H ( U^cv - U^cc O(k) )

    work = cv - matmul(cc, olKet)            # (coreDim,valeDim)
    vv   = vv - matmul(vc, olKet)
    vv   = vv - matmul(conjugate_transpose(olBra), work)
```

The three products are general complex matrix products
(`zgemm`); none of the matrices is Hermitian and no routine
that assumes so may be used. No element is set to zero for
being small: the packed Hermitian path does that
(`intgOrtho.F90:188`), and here it would alter phases.

```
subroutine orthoKOverlap(valeValeDims, did1, did2, aid):
    # valeValeDims is the (valeDim, valeDim) extent the dataset
    # writes need.
    for k in 1..numKPoints:
        for a in 1..3:
            if coreDim != 0:
                p = prevKPoint(k, a)
                projectKOverlap(valeVale(:,:,k,a),
                        coreVale(:,:,k,a), valeCoreKO(:,:,k,a),
                        coreCore(:,:,k,a),
                        coreValeOL(:,:,k), coreValeOL(:,:,p))
            write real part of valeVale(:,:,k,a) to did1(k,a)
            write imaginary part            to did2(k,a)

    free coreVale, valeCoreKO
    record completion in the attribute aid, and close it
```

The dataset writes, the completion attribute and their error
messages are the ones `ortho3Terms` performs today for codes
8 and 9 (`integrals3Terms.F90:1616-1663`), moved here
unchanged. `gaussKOverlap` calls `orthoKOverlap` where it
calls `ortho3Terms` now.

### 41.7 What the file holds

Unchanged in shape: for each k-point and direction, one
dataset for the real part and one for the imaginary part of a
full `valeDim` by `valeDim` matrix. The matrix filed under
`(k, a)` is T(prevKPoint(k,a), k): rows for the predecessor,
columns for `k` (DESIGN 15.4). A file written before these
changes carries the completion attribute and would be reused
silently with the old, incorrect contents. Such files must be
regenerated; the checks of 41.15 are always run from a fresh
directory for this reason.

### 41.8 The polarization stage: set-up and occupations

Governs: `computeMTOPPolarization` (`mtop.F90`), rewritten
from here through 41.12.

```
computeIonicMoment(0)              # as now; 41.12 uses it

numStrings(1) = N_2 * N_3
numStrings(2) = N_1 * N_3
numStrings(3) = N_1 * N_2

allocatedHere = not allocated(valeVale)
if allocatedHere:
    allocate valeVale(valeDim, numStates, spin)   # Fact 1
allocate valeValeKO(valeDim, valeDim, 3)
allocate coeffCurr(valeDim, numStates, spin)
allocate coeffNext(valeDim, numStates, spin)

# Occupations, per spin channel.  electronPopulation is
# ordered k-point, then spin, then state.
index = 0
for k in 1..numKPoints:
    for s in 1..spin:
        for n in 1..numStates:
            index += 1
            occupied(n, k, s) =
                electronPopulation(index) > smallThresh

for s in 1..spin:
    numOcc(s) = number of n with occupied(n, 1, s)
    for k in 1..numKPoints:
        for n in 1..numStates:
            if occupied(n, k, s) != (n <= numOcc(s)):
                stop, naming k, s, n and numOcc(s): the
                occupied states are not the same lowest
                numOcc(s) states at every k-point, so the
                system is not an insulator on this mesh
    if numOcc(s) == 0:
        stop: no occupied states in spin channel s
```

The test covers both failures the existing code tests for
separately, and a third it misses: an occupied state above an
empty one.

### 41.9 One link

Governs: `linkMatrix` (`mtop.F90`), new; `determinantParts`
(`matrixSubs.F90`), which replaces both existing determinant
routines.

```
subroutine linkMatrix(koverlap, coeffBra, coeffKet, nOcc, M):
    # koverlap (valeDim, valeDim): T, rows bra, columns ket
    # coeffBra, coeffKet (valeDim, numStates)
    # M (nOcc, nOcc)
    work = matmul(koverlap, coeffKet(:, 1:nOcc))
    M    = matmul(conjugate_transpose(coeffBra(:, 1:nOcc)),
                  work)
```

Two `zgemm` calls. The first argument of the second product
is conjugated and transposed; the k-overlap is neither.

```
subroutine determinantParts(M, n, argDet, logAbsDet,
        zeroPivot):
    # Returns the argument of det M and the natural logarithm
    # of its magnitude, without forming the determinant.
    # zeroPivot is 0 on success.  When the matrix is singular
    # it is the index of the first diagonal element of the
    # upper factor that is exactly zero, and the other two
    # results are not set.  The routine does not stop: only
    # the caller knows what the matrix was, and so only the
    # caller can say which link failed.
    LU-factor a copy of M with row exchanges (zgetrf),
        giving the factor in place and ipiv(1:n)
    zeroPivot = the index zgetrf reports, or 0
    if zeroPivot != 0:
        return
    argDet    = 0
    logAbsDet = 0
    for i in 1..n:
        argDet    += atan2(imag(U(i,i)), real(U(i,i)))
        logAbsDet += log(abs(U(i,i)))
        if ipiv(i) != i:
            argDet += pi
```

`ipiv(i) /= i` marks a row exchange that moved a row, and each
one changes the sign of the determinant, which is a change of
pi in its argument. The existing routine in `mtop.F90` returns
the square of the product of the diagonal and never reaches
its sign code; the routine of the same name in
`matrixSubs.F90` factors without row exchanges. Both are
replaced by this one, which lives in `O_MatrixSubs`
(ARCHITECTURE 14.3). The one in `matrixSubs.F90` has no
caller and goes in increment 1; the one in `mtop.F90` is what
the existing stage runs on, and goes with that stage in
increment 4.

### 41.10 One string

```
for a in 1..3:
    N = numAxialKPoints(a)
    for h in 1..numStrings(a):
        base = (h - 1) * N

        kFirst = mtopKPMap(a, base + 1)
        for s in 1..spin:
            read eigenvectors(s, kFirst), matrix code 0
        coeffCurr = valeVale(:, 1:numStates, :)

        for s in 1..spin:
            sumArg(s) = 0

        for i in 1..N:
            kCurr = mtopKPMap(a, base + i)
            if i < N:
                kNext = mtopKPMap(a, base + i + 1)
            else:
                kNext = kFirst

            # k-overlap of this link and eigenvectors at kNext.
            read (spin 1, kNext) with matrix code a + 2
            if spin == 2:
                read (spin 2, kNext) with matrix code 0
            coeffNext = valeVale(:, 1:numStates, :)

            for s in 1..spin:
                linkMatrix(valeValeKO(:,:,a), coeffCurr(:,:,s),
                        coeffNext(:,:,s), numOcc(s), M)
                determinantParts(M, numOcc(s), argDet,
                        logAbsDet, zeroPivot)
                if zeroPivot != 0:
                    stop: singular link, naming a, h, i,
                          kCurr, kNext and s
                argDet    = wrap(argDet)
                sumArg(s) = wrap(sumArg(s) + argDet)
                minLogAbs(a, s) = min(minLogAbs(a, s),
                                      logAbsDet)
                if `trace` is requested (41.13):
                    print a, h, i, kCurr, kNext, s,
                          argDet, exp(logAbsDet), sumArg(s)

            coeffCurr = coeffNext

        for s in 1..spin:
            stringPhase(h, s) = wrap(-sumArg(s))

    for s in 1..spin:
        minDet(a, s) = exp(minLogAbs(a, s))

    combine the strings of direction a (41.11)
```

The phase of a string is minus the sum of the arguments of
its link determinants (form C of DESIGN 15.8, which records
the measurement behind the choice). The running sum is
reduced into (-pi, +pi] after every link, so that it never
grows with the length of the string: a large sum would hold
fewer digits after the decimal point. The value printed under
`trace` is this reduced sum.

`minLogAbs(a,s)` is set to zero before the loop over
directions. It is never
reset inside it, so `minDet(a,s)` is the smallest determinant
magnitude over every link of every string of direction `a` in
spin channel `s`, which is what DESIGN 15.11 reports.

`wrap(x)` returns `x` reduced by whole multiples of 2 pi into
the interval from -pi (excluded) to +pi (included).

Each k-point's eigenvectors are read once per string, not
twice per link: the vectors at `kNext` become `coeffCurr` for
the next link. A string therefore costs `N` reads of
eigenvectors and `N` of the k-overlap, plus the first.

On the last link `kNext` is `kFirst`. The eigenvectors read
are the ordinary ones for `kFirst` and the k-overlap is the
ordinary dataset filed under `kFirst`, with the same matrix
code as every other link (DESIGN 15.5).

### 41.11 Combining the strings of one direction

Governs: `combineStrings` (`mtop.F90`), new; replaces
`getAveragePhase`.

```
subroutine combineStrings(phase, n, mean, stdDev, low, high,
        coherence, turns):
    # phase(1:n): in, as computed, each in (-pi, +pi];
    #             out, placed on a common turn
    # turns(1:n): whole turns added to each (an integer)

    x = sum of cos(phase(h)) over h
    y = sum of sin(phase(h)) over h
    coherence = sqrt(x*x + y*y) / n
    centre    = atan2(y, x)

    for h in 1..n:
        turns(h) = nearest integer to
                   (centre - phase(h)) / (2 pi)
        phase(h) = phase(h) + 2 pi * turns(h)

    mean   = sum(phase) / n
    stdDev = sqrt( sum((phase - mean)**2) / n )
    low    = min(phase)
    high   = max(phase)
```

After the loop every phase lies within pi of the centre. The
standard deviation divides by `n`, not `n - 1`: the strings
are the whole mesh, not a sample from a larger population.
With one string the deviation is zero and the coherence is
one.

If `x` and `y` are both zero to rounding, the strings are
spread evenly round the circle and there is no centre.
`coherence` is then zero, `atan2` returns zero by convention,
and the result is reported with its coherence like any other;
no special branch is taken. Nothing in this routine refers to
the ions (DESIGN 15.9; the ion-based centre recorded there is
not implemented).

```
# Back in the direction loop of 41.10, for each spin s:

keep rawPhase(:) = stringPhase(:, s)
combineStrings(stringPhase(1:numStrings(a), s),
        numStrings(a), phaseDir(a, s), devDir(a, s),
        lowDir(a, s), highDir(a, s), cohDir(a, s), turns)
if `detail` is requested (41.13):
    for h in 1..numStrings(a):
        print a, s, h, the first k-point of string h and its
              Cartesian coordinates, rawPhase(h), turns(h),
              stringPhase(h, s)
```

### 41.12 From phases to the polarization

```
f = 2 / spin              # electrons per occupied state

for s in 1..spin:
    elecP(:, s) = 0
    for a in 1..3:
        elecP(:, s) -= (f / realCellVolume)
                       * (phaseDir(a, s) / (2 pi))
                       * realVectors(:, a)

ionP(:)    = xyzIonMoment(:) / realCellVolume
totalP(:)  = ionP(:) + sum over s of elecP(:, s)

# The quantum of direction a is Q_a = realVectors(:,a) /
# realCellVolume.  Express the total as multiples of the
# three quanta and remove the whole multiples.
for a in 1..3:
    fracP(a) = realCellVolume
               * sum over x of totalP(x) * invRealVectors(x, a)
    removed(a) = nearest integer to fracP(a)
    fracP(a)   = fracP(a) - removed(a)

printedP(:) = sum over a of
              fracP(a) * realVectors(:, a) / realCellVolume
```

`xyzIonMoment` is the sum over atoms of (nuclear charge less
core electrons) times Cartesian position, as
`computeIonicMoment(0)` leaves it; it is not rescaled in
place as the existing code does, so the module array keeps
its meaning. `invRealVectors(x,a)` is used exactly as
`computeIonicMoment` uses it to turn a Cartesian vector into
components along the lattice directions
(`atomicSites.f90:238`).

All of these are in electrons per square bohr. One factor,
`eCharge * 10 / bohrRad**2`, converts each to coulombs per
square metre for printing.

The factor of two that the existing code carried twice is now
carried once, in `f`: the determinant is no longer squared
(41.9).

The routine's output argument `xyzP(3,2)`, which
`subroutine mtop` receives and does not use, is given
`printedP` in coulombs per square metre in both columns: the
total belongs to the calculation and not to a spin channel.

A total of exactly half a quantum along a direction, which a
centre of symmetry permits (cubic KNbO3 gives it in all
three), sits on the boundary of the printed interval. It is
printed as -1/2 or as +1/2 according to rounding in the last
digit, and the two are the same polarization. Nothing is done
about this; a reader comparing two structures takes the
difference modulo one quantum in any case.

**Release.** After the output of 41.13 has been written:

```
free valeValeKO, coeffCurr, coeffNext, the occupation table,
     the per-string and per-direction arrays
if allocatedHere:
    free valeVale                       # Fact 1 of 41.2
```

On the SCF path the eigenvector array belongs to the solver
and is left for the solver's own cleanup.

### 41.13 Output

**Two categories are added to `O_Verboseness`,** neither part
of `normal`. They are general, not names for this property:
any stage of the engine may gate output on them, and a run
that asks for one gets it from whichever stages it runs
(ARCHITECTURE 12.3).

```
VERB_DETAIL  "detail"  how a result is built from its parts
VERB_TRACE   "trace"   the step-by-step record behind that
```

The polarization stage is their first user. For it, `detail`
is the table of strings and the ionic part atom by atom, and
`trace` is one line per link of every string. They stand to
each other as `timing` and `ranktiming` do: a summary, and
the finer level behind it. They are independent switches, so
a run may ask for `trace` without `detail`.

**Always, in the log (unit 20),** after the direction loop:

```
for each direction a and spin s:
    numStrings(a), phaseDir, devDir, lowDir, highDir, cohDir,
    minDet(a,s)

then, labelled line by line:
    phaseDir(a,s) / (2 pi) for each a and s
    elecP(:,s) for each s          both units
    ionP(:)                        both units
    totalP(:) before reduction     both units
    removed(a) for each a          whole quanta taken out
    printedP(:)                    both units
    Q_a for each a                 both units
    a statement that the spacing used is e * R_a / V
```

**On `detail`:** the rows of 41.11, and for every atom
its charge (nuclear less core), its Cartesian position and
the product of the two divided by the cell volume, with the
running sum, so that `ionP` is seen to be built.

**On `trace`:** the rows of 41.10.

**The output files (units 180 and 181).** The engine's
convention for every property is one file per spin channel:
a run without spin polarization writes one file, and a
spin-polarized run writes a second on the next unit, which
`imago.py` stores under the `.up` and `.dn` names (the
density of states on units 60 and 61, the bond order on 10
and 11, the dipole moment on 74 and 75). The polarization
follows it. `subroutine mtop` already opens unit 180, and
unit 181 when `spin == 2`, and `_manage_mtop_output` in
`imago.py` already renames them; neither changes.

```
# Written to unit 179 + s, for s in 1..spin:

electronic             3 numbers   e/bohr^2    3 numbers C/m^2
ionic                  ...
total, as computed     ...
total, as printed      ...
quantum, direction 1   ...
quantum, direction 2   ...
quantum, direction 3   ...
total / quantum        3 numbers, each between -1/2 and +1/2
```

each line beginning with its label. The first line is the
electronic part of that file's own spin channel, `elecP(:,s)`.
Every other line is a property of the whole calculation, not
of a channel -- the ions have no spin, and the total is the
sum over both channels -- so those lines are identical in the
two files. Each file can then be read on its own, and the
total never has to be assembled from two files by the reader.

Nothing is written to any other unit. Every `write` in the
existing stage to units 21 through 73, and every unconditional
diagnostic line to unit 20, is removed.

### 41.14 What stays exactly as it is

- `KOverlap2CIntg` and everything inside the lattice and
  exponent loops of `gaussKOverlap`.
- The `atomKOverlap` dataset family, with its creation,
  opening and closing in the HDF5 integral sections.
- `readDataSCF`, `readDataPSCF`, `readMatrix`, and matrix
  codes 3 through 5.
- `computeIonicMoment`, `mtopKPMap`, `subroutine mtop`,
  `imago.py`, `makeinput.py`.
- Every Hermitian consumer of `saveCurrentPair`,
  `ortho3Terms` and `intgOrtho.F90`.

**Removed in one step, once correct results had been seen**
(DESIGN 15.5). The first increments left a second, duplicate
family of datasets (`atomKOverlapPlusG`) and everything that
served it in place, so that its removal was not one more
change made at the same time as the repairs. The step took
out: the second dataset family in both HDF5
sections; the second `gaussKOverlap` call and the
`plusGVariant` argument; matrix codes 6 through 8; the `else`
branch of 41.10; the disabled +G forms in `integrals3Terms.F90`
and `imago.F90`; codes 8 and 9 of `ortho3Terms`; the
`fullFlag` branches of `intgOrtho.F90`. BUG-010 in
`dev/campaigns/debug.md` is closed by that step.

`saveFull` and the two `...SavingFull` routines of
`intgSaving.F90` are NOT part of the step. They look like
leftovers of the same Hermitian fill, and an earlier form of
this section listed them, but the force integrals call
`saveCurrentPair` with `saveFull = 1` (`forces.F90:799`).
Whether that use is itself sound is a question for the force
code and is not examined here. (The rewrite of `forces.F90`
removed that caller, and `saveFull` and the two routines with
it: PSEUDOCODE 70.9.)

Three details of the step. First, where a flag is left with
one legal value the ARGUMENT goes, not only the branch it
selected: `fullFlag` leaves `valeCoreCoreVale`,
`makeValeVale` and their gamma forms, and every caller in
`integrals.F90` and `integrals3Terms.F90` drops the trailing
zero. An argument that may only be zero invites the next
reader to pass one. (`unpackMatrix` in `matrixSubs.F90` has
an unrelated argument of the same name, which stays.)
Second, two routines that only the previous polarization
stage called go as well: `fullMatrixElementMult`
(`matrixSubs.F90`) and the interface module `O_BLASZGERC`
(`interfaces.F90`). Third, `ortho3Terms` keeps its `did2`
argument's place in no caller's list: with codes 8 and 9
gone it writes one dataset family only, so it takes one
identifier array.

After the step `gaussKOverlap` is called once per run, with
arguments `(valeValeDims, did1, did2, aid)`, and
`orthoKOverlap` loses `plusGVariant` likewise. The closing
link of a string reads matrix code `a + 2` like every other
link (41.10).

### 41.15 Order of work, and checks

Each increment is built and checked before the next is
started. Every run is made in a fresh directory (41.7).

1. **Predecessor table and determinant routine** (41.3, 41.9).
   No result changes. Check: `prevKPoint` printed for a small
   mesh with three different counts agrees with `mtopKPMap`
   read by eye; the determinant of a few small matrices with
   known determinants, including ones that force a row
   exchange, has the right argument and magnitude.
2. **Reference k-overlap** (41.4). Checks, on the unprojected
   arrays before 41.6 exists: DESIGN 15.15 check 1 (step set
   to zero reproduces the overlap integrals), check 2 (first
   order in the step reproduces the dipole integrals), and
   check 4 (the diagonal block of an atom away from the
   origin carries the phase of its position).
3. **Projection** (41.6). DESIGN 15.15 check 12: with the
   step set to zero the projected k-overlap equals the
   engine's own orthogonalized overlap matrix at each k-point.
4. **Polarization stage** (41.8 to 41.13). Checks: 3
   (determinant magnitudes approach one), 6 (each string's
   phase changes by an exactly known amount under a rigid
   translation, on every mesh including one point along the
   direction), 7 (the total is unchanged by that
   translation), 8 (centre of symmetry), 9 (mesh
   convergence), then 10 (a displacement in KNbO3). Check 6
   needs the table of strings, so it is run with
   `detail` requested.
5. **Half-cost k-overlap** (41.5). Check 5: all four arrays
   equal to rounding against increment 2 kept as a build
   option for the comparison, and increment 4's results
   unchanged.
6. **Rounding study** (check 11), then the removal of two of
   the three accumulations. Done: 41.10 above is the stage
   after the removal, with the sum of arguments alone.
7. **The removal step of 41.14.**

Setting the step to zero, which increments 2 and 3 need, is
a test device and not a feature: a temporary scaling of the
step passed to `KOverlap2CIntg`, applied in a debug build and
removed after increment 3. For increment 3 the device has a
second half. A zero step means the bra and the ket are at the
SAME k-point, so the projection must take both of its
`coreValeOL` slabs from `k`: in the same debug build
`orthoKOverlap` uses `p = k` in place of
`prevKPoint(k, a)`. Without that the bra side would be
projected with the predecessor's slab and the result would
not be the overlap matrix at any k-point.

Increment 6 has a test device of its own, also temporary. The
engine cannot repeat its arithmetic in extended precision,
because the LAPACK it calls has none. So in a debug build the
stage writes every link matrix it forms, with its direction,
string, link, spin channel and size, to an unformatted file.
A separate driver reads the file and accumulates each string's
phase by A, B and C twice: in double precision as the engine
does, and in quadruple precision with its own LU
factorization. The quadruple result is the reference. The
link matrices themselves are taken as given; what is measured
is the rounding of the accumulation alone, which is the
question DESIGN 15.8 asks. The write is removed from the
source when the study is done.

The zero-step check cannot tell which of the two slabs was
given to which side, because there they are the same slab.
That is settled separately: `projectKOverlap` is called from
a small driver with random matrices and two different slabs,
and compared against the four-term expression of DESIGN 15.7
written out with plain matrix products.
