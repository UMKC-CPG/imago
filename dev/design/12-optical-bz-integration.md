## 12. Optical Properties: Brillouin-Zone Integration

Section 11 specifies how the optical properties are
DECOMPOSED. This section specifies how they are INTEGRATED
over the Brillouin zone, which until now had no design-level
home at all: the optical properties arrived from OLCAO with
Gaussian broadening wired in and no alternative.

The section covers the total spectra and the partial ones
together, because they share one integration and differ only
in what is carried through it. Everything here applies to
both unless it says otherwise.

### 12.1 What is being integrated, and why it is not a DOS

For each pair of an occupied state i and an unoccupied state
j, the calculation forms the momentum matrix element between
them and accumulates its squared magnitude at the transition
energy. The quantity wanted is

    eps2(E) ~ (1/E^2) sum_{i,j} Int_BZ dk |M_ij(k)|^2
              delta( e_j(k) - e_i(k) - E )

This is a JOINT density of states weighted by the matrix
element. The distinction from section 1 is the whole of the
design problem and is worth stating before anything else:
the LAT machinery of section 1 finds the surface where ONE
band takes the value E, while this needs the surface where
the DIFFERENCE of two bands takes the value E.

That difference is what makes the extension tractable. Write

    epsDiff_ij(k) = e_j(k) - e_i(k)

and the integral above is exactly the section 1.4 problem
with `epsDiff_ij` in place of the band energy and
`|M_ij|^2` in place of the Mulliken projection. No new
analytic geometry is required. The existing corner-weight
routines apply unchanged, because they are functions of four
corner VALUES and do not care what quantity produced them.

### 12.2 Two pathways, and how one is chosen

Gaussian broadening is retained as a full alternative rather
than replaced. This follows the DOS precedent exactly, and
the reason is not only backward compatibility: the two
schemes fail differently, so a disagreement between them is
diagnostic, and losing one would lose that.

**The switch already exists.** `kPointIntgCode` in O_KPoints
is 0 for the histogram/Gaussian method and 1 for LAT. It is
already exposed to the user as `-scfkpint`, `-pscfkpint` and
`-kpint`, already read from the k-point file, and already
consumed by `computeDOS`, `computeBond`, `valeCharge` and
the SCF occupation path. What is new here is only that the
optical properties begin to honour it; today they ignore it
entirely and are Gaussian unconditionally. **No new input
option is introduced**, which keeps this clear of the
option-contract and cache-key consequences that a new switch
would carry.

**Which dispatch shape.** The DOS path uses both shapes and
they are not interchangeable. `computeTDOS_LAT` is a
separate routine that the caller selects with an explicit
`if (kPointIntgCode == 1)`; `computeDOS` instead branches
internally. The difference is whether the two methods share
the surrounding loop structure. They do not here: section
1.3 records that the LAT loop INVERTS relative to Gaussian
-- outer over bands and tetrahedra rather than over k-points
-- and the same inversion applies to the transition pairs.
**So the optical path follows the `computeTDOS_LAT` shape:
a separate accumulation routine, selected by the caller.**
An internal branch would be a branch around the whole body,
which is a separate routine wearing a disguise.

**Where the selection sits, and the renaming it forces.**
`computeTDOS_LAT` is selected in `subroutine dos` in
`imago.F90`, the top level of the program. The optical
counterpart is not currently reachable from the equivalent
place: `subroutine optc` calls `printOptcResults`, and that
routine builds the conversion factors, the energy grid and
`kPointFactor`, allocates the spectrum arrays, calls the
accumulators, calls the printers, and deallocates. Printing
is the last third of it, so the name already describes a
minority of what it does, and hanging a pathway choice on it
would make that worse.

The optical path is therefore restructured to match the DOS
path rather than merely imitating it:

- `optcCond` and `optcCondPOPTC` are promoted to module
  scope in O_OptcSpectra. This is the house pattern already --
  `transitionProb` lives at module scope in
  O_OptcTransitions -- and they are local today by habit
  rather than by design.
- `printOptcResults` splits into `computeOptcSpectra`, which
  performs the setup and selects the pathway, and
  `printOptcSpectra`, which writes the files.
- `subroutine optc` in `imago.F90` calls the two in turn,
  which is exactly where and how `subroutine dos` makes the
  same choice.

The accumulators are renamed with it, since the same
principle applies: `getOptcCond` does not get anything, it
accumulates a broadened spectrum into an array it is handed.
They become `accumulateOptcCond` and
`accumulateOptcCondPOPTC`, with `_LAT` suffixed counterparts
following the convention of section 1.5 -- the suffix marks
the integration method and the unsuffixed name is the
Gaussian one, as with `electronPopulation` and
`electronPopulation_LAT`. That the unsuffixed name means
Gaussian is a convention worth knowing, since nothing in the
name says so.

**What the two pathways share, and where they diverge.** An
earlier draft of this section claimed that only the
accumulation differs and that `computePairs` and
`computePOPTCPairs` were untouched. Section 12.4 shows that
is not so: the array those routines produce cannot be
consumed by a tetrahedron loop at all. The division is:

- **Shared:** the momentum matrix elements themselves, which
  are the expensive part, and the decomposition index of
  section 11. Both pathways need the same physics from the
  same eigenvectors.
- **Divergent:** how the resulting transition strengths are
  indexed, filtered, ranged and occupied. Five things differ
  and only one of them is the energy sort. The others are
  that the storage slot is a running counter over accepted
  pairs rather than a band pair; that pairs failing the
  transition-energy cutoff are dropped, per k-point, when a
  tetrahedron may need a pair that fails at one corner and
  passes at three; that the band range is per k-point where
  the tetrahedron path needs the union; and that the
  occupation factors come from `electronPopulation` rather
  than `electronPopulation_LAT`.

**So the shared physics is extracted rather than
duplicated.** The construction of `conjWaveMomSum` -- the
sum over basis functions of the conjugated wave function
against the momentum matrix -- becomes its own routine,
called by both pathways' producers. Each producer then
carries only its own bookkeeping. Duplicating the momentum
construction instead would put the one calculation whose
errors are hardest to see in two places; threading five
conditionals through a single producer instead would leave a
routine that does two different jobs and can honestly be
named for neither.

### 12.3 The Gaussian pathway, as it stands

Recorded here because it has never been written down, and
because the LAT pathway is specified as a departure from it.

`getOptcCond` walks spin, then IBZ k-points, then the
transitions at that k-point, then energy points. Each
transition deposits `transitionProb` into every energy bin,
scaled by a Gaussian in the distance from the transition
energy to the bin, and by `kPointFactor(i)`, which carries
`kPointWeight(i)` and the normalization. `getOptcCondPOPTC`
is the same loop over the pair matrix instead of the total.

Two properties of this arrangement matter later. The k-point
weight is the ONLY place Brillouin-zone geometry enters, so
the star multiplicity is applied as a scalar; and the
broadening width `sigmaOPTC` is a user input that controls
both the numerical convergence and the appearance of the
result at once. Section 12.5 returns to that conflation.

### 12.4 The LAT pathway

For each transition pair (i, j) and each tetrahedron T,
gather the four corner values of `epsDiff_ij`, sort them,
and obtain the four corner densities from the existing
`bloechlCornerDOSWt` in O_MathSubs. The contribution is

    dEps2(E) = (V_T / V_BZ) sum_{c=1..4}
               cornerDOSWt_LAT(c) * |M_ij(k_c)|^2

**The normalization, derived rather than asserted**, since
the two pathways must land on one scale and the factors do
not correspond one-to-one. The Gaussian path multiplies
each transition by

    kPointFactor(i) = kPointWeight(i) * 0.5
                      / (sigma * sqrt(pi)) / hartree / spin

and the LAT path replaces that with

    tetraVol * sum(kPointWeight) * 0.5 / hartree / spin

multiplying the corner density weight. Term by term:

- `kPointWeight(i)`, summed over the irreducible points,
  becomes `tetraVol` summed over tetrahedra. The first sums
  to 2 by Imago's convention and the second to 1, so
  `sum(kPointWeight)` restores the scale. This is the factor
  section 1.3 requires of every LAT accumulation.
- `1 / (sigma * sqrt(pi))` is the normalized Gaussian
  standing in for a delta function. It is DROPPED, because
  the corner density weight is that delta function evaluated
  exactly and already carries units of inverse energy.
- `0.5`, `1 / hartree` and `1 / spin` are properties of the
  quantity rather than of the integration, so all three
  survive unchanged. The `0.5` in particular is not a
  geometric factor: the transition probabilities already
  account for two electrons per state in the
  spin-unpolarized case, and it prevents the k-point weights
  from multiplying by two a second time. Dropping it on the
  assumption that it belonged to the k-point sum would halve
  every LAT spectrum.

Note that `integratePDOS_LAT` uses
`cornerDOSWt * tetraVol * kpWtSum / hartree` with no `0.5`
and no `1 / spin`, and is NOT a template to copy here. Its
spin division is folded into the projections upstream
(section 1.4), and the partial DOS has no `0.5` to carry
because its Gaussian counterpart has none either.

Since `kPointFactor` is built by the caller and passed in,
the caller builds the LAT factor instead when
`kPointIntgCode` selects that pathway; the Gaussian factor
is meaningless there, containing a `sigma` the pathway does
not use.

**The stored transition probabilities cannot be reused, and
this is the structural precondition for everything else.**
`transitionProb` is indexed `(component, pair, kpoint,
spin)`, where `pair` is a position in a list that
`computePairs` sorts by transition ENERGY before storing.
The band identity (i, j) is discarded by that sort. Worse,
the list is built from `firstOccupiedState` and its
companions, which are dimensioned `(numKPoints, spin)`, so
both the number of pairs and the range of bands entering
them vary from one k-point to the next.

A tetrahedron needs the SAME band pair at all four of its
corners. A sorted pair index cannot supply it: position p is
a different (i, j) at each corner, and at a metal's Fermi
surface a pair present at one corner may not be enumerated
at another at all. So the LAT pathway requires the matrix
elements stored under a band-pair index, `(component, i, j,
kIBZ, spin)`, rather than the energy-sorted index the
Gaussian pathway uses. The transition energy is then
`e_j - e_i` recomputed from the eigenvalues rather than
looked up, which is what the corner values need in any case.

This is the analogue of the two-pass requirement that
section 1.4 imposes on the PDOS, and it is sharper: the PDOS
needed its projections merely to survive to a second pass,
while this needs them re-indexed.

**The index ORDER is a performance decision and must be
stated, not left to look arbitrary.** Fortran stores the
leftmost index fastest, so a slice is contiguous only when
the colons sit on the left. The existing arrays already
respect this -- `transitionProb(dim3, pair, kpoint, spin)`
is read as `(:, j, i, h)` -- and the obvious imitation for
the banded store, `(dim3, i, j, kIBZ)`, would break it. The
reason is the access pattern rather than the shape: with the
band pair fixed, the tetrahedron loop fetches four different
k-points per tetrahedron, so putting `kIBZ` last strides by
`dim3 x nOcc x nUnocc` on every corner and misses cache on
each one.

The correct order is `(dim3, kIBZ, i, j)`. With the band
pair fixed, the whole block `(:, :, i, j)` is contiguous:
three components by the k-point count, a few tens of
kilobytes for a typical mesh. It loads once and stays
resident while every tetrahedron for that band pair is
processed, which turns the innermost fetch from a strided
miss into a cache hit.

The partial array needs the same care and does not get the
same result. It is far too large to hold one band pair's
slice in cache, so the goal there is narrower: the pair
matrix over partials, for one component at one corner, must
be contiguous, and the loop over partials must run the
leftmost index innermost. The destination remains scattered
whatever is done, because the permutation of section 12.6 is
the entire point of the operation.

A later reader will be tempted to reorder these into
something that looks tidier. The orders are chosen against
the loops that consume them; changing one means changing the
other.

Note that the occupation factors are not a new problem. The
Gaussian path already multiplies each transition by the
initial state's occupancy and the final state's vacancy, so
the f_i(1 - f_j) structure exists; a band-pair index simply
lets it be evaluated per corner. That is most of what
item (c) below asks for.

Beyond that, four things must be got right, and each is a
silent wrong answer rather than a failure.

**(a) The sort permutation applies to the matrix element
too.** `bloechlCornerDOSWt` returns its four weights in
SORTED corner order. The matrix elements must be carried
through the same permutation before they are paired with
those weights. Pairing a sorted weight with an unsorted
matrix element is the single easiest mistake here, and it
produces a plausible spectrum rather than an obviously
broken one. Section 1.4 states the same requirement for the
Mulliken projections and is the model to follow.

**(b) The corners are FULL-mesh points; the matrix elements
are stored at IBZ points.** This is section 1.4's
"fundamental constraint" again. The resolution is the same:
store per IBZ k-point and map at corner assembly through
`fullKPToIBZKPMap`, applying the operation in
`fullKPToIBZOpMap`. For the partial properties the
decomposition index must be permuted at the same moment --
which is precisely what `partialPerm` already does (section
2.5, PSEUDOCODE 7a). See 12.6.

**(c) Occupied and unoccupied are properties of a corner,
not of a tetrahedron.** The Gaussian path classifies bands
per k-point, through `firstOccupiedState` and its
companions, and never has to reconcile two k-points. A
tetrahedron spans four, and near a Fermi surface a band may
be occupied at some corners and empty at others. Once the
matrix elements are stored per band pair the enumeration
problem goes away -- every (i, j) in range is present at
every corner -- and what remains is that the occupation
factors must be evaluated corner by corner rather than
carried in from the pair's own k-point.

**For a gapped system the distinction is inert**, since
every corner classifies the same way, and that is the case
to implement and validate first. For a metal two things
change together: the factors vary across the tetrahedron,
and the occupations themselves should come from
`electronPopulation_LAT` rather than from the Gaussian
path's `electronPopulation`, so that one scheme determines
both the geometry and the filling. That pairing is the same
argument section 1.6(a) makes for the Fermi level, and for
the same reason -- mixing the two leaves an error the
calculation partly absorbs. It is a real extension and
should be specified separately rather than assumed to fall
out of this one.

**`electronPopulation_LAT` is not available on the optical
path, and this must be arranged rather than assumed.**
`computeElectronPopulation_LAT` is called from `subroutine
bond` in `imago.F90`, and `subroutine optc` is a sibling
that never calls it. A run that asks only for optical
properties never enters `bond` at all, so the array is
simply absent. The optical path must therefore call
`computeElectronPopulation_LAT` itself when
`kPointIntgCode` selects the tetrahedron pathway, at the
same point in its sequence that `bond` does -- after the
eigenvalues have been shifted to put the Fermi level at
zero, so that the energy argument is zero for the same
reason it is there. Reading an unallocated array is the
loud failure here; reading a stale one from an earlier
`bond` call in a combined run would be the quiet one.

**(d) Degenerate corners.** When `epsDiff_ij` is nearly
constant over a tetrahedron the sorted values coincide and
the analytic denominators vanish. Section 1.3 already
requires guards for this in the band case, and they carry
over -- but the frequency is different and the difference is
worth flagging. Parallel bands make `epsDiff` flat by
construction, and parallel bands are exactly what produce
the sharp critical-point structure that optical spectra are
computed to show. The degenerate branch is therefore not a
rare edge case here but the physically interesting one, and
its guards deserve direct testing rather than inheritance.

### 12.5 What the broadening parameter means under each path

A reader who knows section 1.6(e) will expect the LAT path
to ignore the broadening input, as the SCF occupation path
ignores `thermalSigma`. **That expectation is wrong here,
and the difference is worth being explicit about.**

Under Gaussian broadening `sigmaOPTC` does two jobs at once.
It is the numerical device that turns a sum over discrete
k-points into a continuous spectrum, and it is also the
physical broadening that a measured spectrum genuinely has,
from finite lifetimes and instrumental resolution. The two
are indistinguishable in the output, which is why a
converged Gaussian result is a surface over (sigma, N_k)
rather than a number.

LAT removes the first job and leaves the second untouched.
The tetrahedron integration produces the spectrum without
any smearing parameter, but almost nobody wants to LOOK at
that spectrum: an unbroadened joint density of states is a
spiky object that no measurement resembles. So the LAT path
does not ignore `sigmaOPTC`; it changes what the parameter
means, from a numerical requirement to a physical model
applied afterwards, and one the user may legitimately set to
zero to see the raw result.

Two consequences follow. A LAT run and a Gaussian run at the
same `sigmaOPTC` are NOT the same calculation broadened two
ways, and should not be compared as though the parameter had
one meaning. And the convergence question changes shape: the
LAT answer converges in mesh density alone, which is the
whole point of adopting it.

### 12.6 Where this leaves the IBZ correction

The partial optical properties currently correct for IBZ
reduction by averaging the pair matrix over the star of each
IBZ k-point (section 2.5, PSEUDOCODE 7a). Under LAT that
correction does not move -- it DISAPPEARS, and is replaced
by the corner assembly of 12.4(b).

The reason is structural. The star average exists because
the Gaussian path visits only IBZ points and must
redistribute each one's contribution over the members of its
star. LAT visits full-mesh corners directly, so there is
nothing to redistribute; the permutation is applied once per
corner as the matrix element is fetched, which is the same
arithmetic arriving at the same answer by a shorter route.

**This is the sequencing argument, and it is the reason this
section is being written before TODO O3.** O3 must rotate
the Cartesian components of the momentum operator, and
PSEUDOCODE 7a already records that doing so requires lifting
the star average up to the complex matrix element. Under LAT
that rotation belongs at corner assembly instead. Both
changes therefore land in the same place, and settling the
integration question first means writing that code once. It
does NOT mean LAT solves O3: the components mix under a
point operation however the zone is integrated. LAT decides
only where the rotation is applied.

### 12.7 Cost

The Gaussian accumulation is O(numKPoints x pairs x
energyPoints) over IBZ points. The LAT accumulation is
O(numTetrahedra x pairs x energyPoints), and
`numTetrahedra` is `24 x numFullMeshKP` (section 1.2 cuts
every box four ways, so it is 24 and not 6). So the inner
work grows by twenty-four times the IBZ reduction factor,
which is the same full-mesh scaling section 1.6(b) notes for
the SCF occupation path, and it is a substantial increase
rather than a rounding error.

That factor is large enough to be worth attacking rather
than accepting, and there is an obvious way in. The
accumulation currently touches each corner once per
containing tetrahedron and multiplies by the whole partial
matrix each time, so a k-point's matrix is walked 96 times.
Accumulating the corner WEIGHTS per (k-point, energy) first
and multiplying by the partial matrix once afterwards does
the same arithmetic with the multiplications divided by 96,
at the cost of holding a weight array. That restructure is
recorded as its own task rather than folded in here, because
it changes the loop structure of a routine this section
specifies and is not needed for correctness.

Set against it: LAT is expected to reach a converged answer
at a lower mesh density, which is the reason to accept the
per-mesh cost. Whether the trade is favourable for the
optical properties specifically is a measurement, not a
prediction, and the comparison should be made at equal
converged accuracy rather than at equal mesh.

Note also that the transition pair count already dominates
both expressions and is quadratic in the band count, so
neither path is cheap and the decomposition cost of section
11.4 sits on top of whichever is chosen.

### 12.8 Open questions

  1. **Metals**, per 12.4(c). The corner-occupation
     weighting is sketched, not specified. A gapped system
     should be implemented and validated first, with metals
     as a separate increment.
  2. **Whether the Kramers-Kronig path needs anything.**
     `imagoKKc` consumes eps2 and produces eps1 and the
     derived spectra. It should be indifferent to how eps2
     was integrated, but this has not been checked, and
     section 12.5 changes the spectrum's character near
     sharp features, which is where a quadrature is most
     easily embarrassed. See TODO O6 for what that routine's
     integration is already known to do.
  3. **The per-axis columns.** These are unverified on a
     reduced mesh today (TODO O3) and this section does not
     repair them. It only relocates where the repair goes.
  4. **Validation target.** The natural first check is a
     gapped cubic system where the two pathways must agree
     in the converged limit, run against the same mesh
     ladder. A disagreement that persists with mesh density
     is the informative outcome, and per 12.5 the comparison
     must hold the meaning of `sigmaOPTC` fixed rather than
     its value.

---

