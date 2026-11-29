## 1. LAT K-Point Integration

### 1.1 Overview and Motivation

The current Brillouin-zone integration uses Gaussian broadening:
each eigenvalue is smeared by a Gaussian of width sigma, and the
contributions are summed with k-point weights. This introduces
an arbitrary broadening parameter that affects the shape of the
DOS and requires dense k-point meshes for convergence.

The Linear Analytic Tetrahedral (LAT) method (Bloechl, Jepsen,
& Andersen, PRB 49, 16223, 1994) decomposes the BZ into
tetrahedra and integrates analytically within each one. This
eliminates the broadening parameter and provides better accuracy
at lower k-point densities.

### 1.2 Tetrahedra Generation

The uniform Monkhorst-Pack mesh defines a grid of nA x nB x nC
parallelepipeds. Each parallelepiped has 8 corners. Six
tetrahedra sharing one of the box's four long diagonals tile
the box without overlap, and which diagonal is chosen is free.
Taking the M1-M8 diagonal gives the standard set (Bloechl
1994):

```
Parallelepiped corners at grid position (a, b, c):
  M1 = (a,   b,   c  )    M5 = (a+1, b+1, c  )
  M2 = (a+1, b,   c  )    M6 = (a+1, b,   c+1)
  M3 = (a,   b+1, c  )    M7 = (a,   b+1, c+1)
  M4 = (a,   b,   c+1)    M8 = (a+1, b+1, c+1)

Six tetrahedra sharing diagonal M1-M8:
  T1: M1, M2, M5, M8      T4: M1, M4, M7, M8
  T2: M1, M3, M5, M8      T5: M1, M4, M6, M8
  T3: M1, M3, M7, M8      T6: M1, M2, M6, M8
```

The rule behind that table generalizes to any diagonal, and
the implementation needs the general form. Walk from one end
of the chosen diagonal to the other changing one coordinate
at a time; the four corners visited are a tetrahedron, and
the six orders in which the three coordinates can be changed
give the six tetrahedra, each containing both ends. Starting
from M1 this reproduces the table above exactly.

The mesh is periodic (the BZ is a torus), so indices wrap with
modular arithmetic: `mod(a, nA) + 1` etc.

**Every box is cut all four ways.** Choosing one diagonal for
the whole mesh, as the standard presentation does, produces a
decomposition that the crystal point group does not carry
onto itself: all six tetrahedra of a box share one diagonal,
a box has four, and an operation carrying the chosen diagonal
onto a different one produces a decomposition with nothing in
common with the original. Imago therefore cuts each box once
per diagonal and gives each of the resulting 24 tetrahedra a
quarter of the weight. Each of the four cuts tiles the box on
its own, so their average is a valid quadrature, and an
operation that maps one diagonal to another now finds that
cut already present. The count of diagonals used is an input,
defaulting to all four; see the end of this section.

  numTetrahedra = 6 * numTetraDiagonals * nA * nB * nC

All tetrahedra span an equal fraction of the BZ:

  tetraVol = 1 / numTetrahedra

**The quarter weight needs no separate factor.** With four
times as many tetrahedra, `tetraVol` is a quarter of what it
was, and each of the four cuts contributes 6*nA*nB*nC
tetrahedra at that weight -- one quarter of the zone each,
summing to one. Every consumer loops `do t = 1, numTetrahedra`
and scales by `tetraVol`, so the change is confined to
`generateTetrahedra` and no consumer is touched. The same
sentence covers the one-diagonal setting: the weight follows
the count without anyone having to know the count.

**What this fixes, measured.** On a 4x4x4 cubic mesh, all 48
operations leave the four-diagonal decomposition invariant,
against 12 of 48 for the single-diagonal form, whose worst
case maps NONE of its 384 tetrahedra onto a tetrahedron in
the original set. On a hexagonal mesh it improves matters
without curing them: 8 of 24 against 4 of 24. The argument
needs an operation to carry a grid box onto a grid box, which
holds when the operations permute the mesh axes up to sign
(cubic, tetragonal, orthorhombic) and fails for hexagonal and
rhombohedral, where a six-fold rotation sends one axis onto
the SUM of two, so the image of a box is a sheared
parallelepiped that is not a box of the grid. No choice of
diagonal repairs a decomposition whose boxes are not
preserved. Section 1.7 covers the remainder.

**Why not the shortest diagonal.** The literature recommends
choosing the shortest diagonal per box, and that advice is
about interpolation accuracy -- more compact tetrahedra
represent the bands better -- not about symmetry. On a cubic
mesh all four diagonals are the same length, so the rule
gives no guidance; the most even-handed per-box rule
available measured 2 of 48, WORSE than the global choice, and
left mesh points belonging to unequal numbers of tetrahedra
(16, 24 and 40). Averaging all four includes the shortest
alongside the others, which gives up some interpolation
accuracy on a strongly skewed mesh in exchange for a
decomposition with no preferred direction.

**Cost.** Four times the tetrahedron loop in every consumer,
and four times the `tetrahedra` array: 4 x 24 x numFullMeshKP
integers. Totals shift slightly, because this is a different
quadrature, so stored tetrahedron baselines move; the shift
is a change of quadrature and not a regression.

**The single-diagonal form stays available, per phase.** Four
times a per-iteration cost is worth avoiding where it buys
nothing, and there are two cases where it provably buys
nothing.

  1. A run that asks only for totals. A total sums over
     exactly the set the asymmetry permutes, so it cancels
     (section 1.7); the asymmetry has nothing to act on.
  2. The SCF occupation path, whatever the run asks for.
     `computeElectronPopulation_LAT` pools every corner's
     weight onto that corner's IBZ representative, so every
     consumer reading it per k-point already sees the star
     sum, which is symmetric. This is the same structural
     argument that makes effective charge and bond order
     immune (section 1.7), and it matters here because those
     weights are rebuilt every SCF iteration.

So the number of diagonals is an input, read from the k-point
file beside `KPOINT_INTG_CODE`:

```
NUM_TETRA_DIAGONALS
4                        ! 4 = all four (default), 1 = one
```

It belongs there rather than in the shared control section
for two reasons. It is a property of the k-point integration,
which is what that file describes. And the SCF and post-SCF
phases read separate k-point files, so putting it there gives
per-phase control for nothing: a run may take one diagonal
for the SCF occupation and all four for the post-SCF
spectra. `makeinput.py` exposes it as a sibling of the
existing `-scfkpint` and `-pscfkpint` options.

The default is 4 in BOTH phases. The economy above is real
but it rests on an argument about the consumers that exist
today, and a later consumer of the LAT occupations would
inherit the bias silently. A user who wants the saving asks
for it and can be pointed at the reasoning; a user who does
nothing gets the isotropic quadrature.

Adding the tag is an input FORMAT change, so `makeinput.py`
and the `skl/` examples move with it, and any other producer
of these files must be checked.

**What the two settings do and do not guarantee.** Do not
read `NUM_TETRA_DIAGONALS 1` as "the broken one". The
equality of symmetry-equivalent atoms is delivered by the
symmetrization of section 1.7, which is on by default and
works with either setting. What four diagonals adds is
isotropy of the quadrature ITSELF, which shows up where there
is no orbit to average over -- low-symmetry cells -- and in
the shape of a spectrum rather than in the equality of atoms.
One diagonal with symmetrization is a coherent choice; one
diagonal without it is the configuration C149 was opened
about.

The tetrahedra reference the FULL uniform mesh, not the
IBZ-reduced kpoints. Under Option A, eigenvalues are
computed at IBZ points during SCF, then unfolded to the
full mesh for post-processing via a mapping array.

The `generateTetrahedra` call must happen AFTER the axial
kpoint counts are known (after `computeAxialKPoints` for
style code 2, or after reading for style codes 0 and 1).
It is called from `initializeKPoints`, not `readKPoints`.

`tetraVol` is computed in `initializeKPoints` after the
tetrahedra are generated.

**New module-level data in O_KPoints:**
```fortran
integer :: numTetrahedra
integer :: numFullMeshKP
integer :: numTetraDiagonals
    ! How many of the box's four long diagonals are cut
    ! along: 4 by default, 1 for the cheaper single-cut
    ! decomposition. Read from the k-point file, so the
    ! SCF and post-SCF phases carry their own value.
real(kind=double) :: tetraVol
integer, allocatable, dimension(:,:) :: tetrahedra
    ! (4, numTetrahedra) -- indices into the full mesh
integer, allocatable, dimension(:) :: fullKPToIBZKPMap
    ! (numFullMeshKP) -- maps each full mesh kpoint
    ! to its IBZ representative index
```

The `fullKPToIBZKPMap` is produced by the IBZ folding in
`initializeKPointMesh` (from the `kPointTracker` array).
For each full-mesh index i, `fullKPToIBZKPMap(i)` gives
the IBZ kpoint index. Eigenvalue lookup for the TDOS
becomes:
  `eigenValues(band, fullKPToIBZKPMap(fullMeshIdx), spin)`

### 1.3 LAT TDOS (Eigenvalues Only)

The LAT TDOS loop structure inverts relative to Gaussian
broadening:

- **Gaussian (current):** outer = k-points, inner = states,
  innermost = energy bins (Gaussian smear)
- **LAT:** outer = bands, middle = tetrahedra, innermost =
  energy bins (analytic formula)

For each band n and each tetrahedron, sort the 4 corner
eigenvalues: e1 <= e2 <= e3 <= e4. The DOS contribution g(E)
per tetrahedron (Lehmann-Taut / Bloechl):

| Range          | Formula                                    |
|----------------|--------------------------------------------|
| E < e1         | 0                                          |
| e1 <= E < e2   | 3(E-e1)^2 / [(e2-e1)(e3-e1)(e4-e1)]       |
| e2 <= E < e3   | Bloechl eqs. 14-16 (see reference below)   |
| e3 <= E < e4   | 3(e4-E)^2 / [(e4-e1)(e4-e2)(e4-e3)]       |
| E >= e4        | 0                                          |

The middle range (e2 <= E < e3) has a more complex formula
involving cross-terms between all four eigenvalues. The exact
expressions are in Bloechl 1994, equations 14-16.

The Bloechl correction terms improve accuracy at lower k-point
densities, and an earlier draft of this section asked for them
here. They do not belong here: the correction applies to the
cumulative INTEGRATION weights, not to the DOS curve these
formulas produce. It is specified in 1.3.1 and consumed by 1.5
and 1.6.

**Degenerate-corner guards:** When two or more corner energies
coincide, denominators in the analytic formulas go to zero. All
formulas must include guards: `if (abs(e2-e1) < eps) then ...`.

**Units:** Eigenvalues are in Hartree. The DOS output is in
states/eV. The Bloechl formulas give DOS in units of
1/(energy units of e), so a Hartree-to-eV conversion factor
is needed in the output, consistent with the current code's
use of `sigmaSqrtPi / hartree`.

**Unified corner DOS subroutine.** The per-tetrahedron TDOS
g(E) is the *sum* of four per-corner density weights
dw_c/dE (the energy derivatives of the Bloechl cumulative
corner weights, eqs. 18-21). These per-corner derivatives
are the more fundamental quantity: the TDOS needs only
their sum, but the PDOS (section 1.4) needs them
individually to weight each corner's Mulliken projection.

A single subroutine
`bloechlCornerDOSWt(E, eps, cornerDOSWt_LAT)` computes
the four dw_c/dE values. It serves both paths:

  TDOS:  dosContrib = sum(cornerDOSWt_LAT(1:4))
  PDOS:  pdosComp(alpha) += cornerDOSWt_LAT(c)
         * V_T * proj(alpha, n, k_c)

This eliminates duplicated case logic. The inline
dosContrib formulas in `computeTDOS_LAT` are replaced by
a call to `bloechlCornerDOSWt` + sum. The subroutine
follows the same case structure (Cases 0-3) as
`bloechlCornerWeights` but returns the energy derivative
of each corner weight (the per-corner spectral density)
rather than the cumulative value.

The identity
`sum(cornerDOSWt_LAT) == dosContrib` provides a built-in
self-consistency check.

**Distinction from `bloechlCornerWeights`.** The
cumulative corner integration weights `cornerIntgWt_LAT`
(returned by `bloechlCornerWeights`) give the fraction of
the tetrahedron's occupation attributed to each corner up
to energy E. They are dimensionless and are the correct
quantity for integrated properties like
`electronPopulation_LAT` (section 1.5), which evaluates
them at a single energy (the Fermi level). The corner DOS
weights `cornerDOSWt_LAT` (returned by
`bloechlCornerDOSWt`) have units of 1/energy and are the
correct quantity for the energy-resolved DOS density.
Both subroutines share the same case structure and
intermediate variables; only the final expressions
differ.

**Diagnostic integral unit fix.** The trapezoidal integral
that computes "Spin States Calculated" (the integrated
area under the TDOS) multiplies the TDOS (in states/eV)
by deltaDOS (stored in Hartree). This produces
states/27.211 instead of states. The integral must include
a hartree conversion factor: `deltaDOS * hartree`. This
same fix applies to the integrated-area diagnostic in
both `computeTDOS_LAT` and `computeDOS`.

**BZ weight normalization.** The Gaussian DOS path uses
`kPointWeight` as its BZ integration weight. By
convention, `kPointWeight` sums to 2.0 (set as
`weightSum` in kpoints.f90). This factor of 2 accounts
for the two electron spin states per band in a
spin-unpolarized calculation: each band contributes
`sum(kPointWeight)/spin` = 2/1 = 2 spin states. The
tetrahedron BZ integration uses `tetraVol`, which sums
to 1.0 (just the geometric BZ fraction). To produce
DOS values on the same scale as the Gaussian path, the
LAT accumulation must include `sum(kPointWeight)` as a
multiplicative factor alongside `tetraVol`. Both
`computeTDOS_LAT` and `integratePDOS_LAT` require this
factor. For spin-polarized calculations (spin=2), the
factor becomes 2/2 = 1 spin state per band, which is
also correct.

#### 1.3.1 The Bloechl correction terms

Linear interpolation of eps(k) inside a tetrahedron misplaces
the iso-energy surface, and the resulting error falls off slowly
with mesh density. Bloechl's correction (PRB 49, 16223 (1994),
eq. 22) compensates it by adjusting each corner's cumulative
integration weight:

!! dw_i = (1/40) * D_T(E_F) * sum_{j=1..4} (eps_j - eps_i)
!!      = (1/10) * D_T(E_F) * (epsBar - eps_i)

where `D_T(E_F)` is THIS tetrahedron's density of states at the
Fermi level and `epsBar` is the mean of its four corner
eigenvalues. The second form follows from
`sum_j (eps_j - eps_i) = 4*(epsBar - eps_i)` and is the one to
implement: it makes the three properties below visible instead
of leaving them to be derived.

**It sums to zero over the four corners.**
`sum_i (epsBar - eps_i) = 0` identically, so the correction
moves weight BETWEEN corners and never changes a tetrahedron's
total. Three things follow, and they are what make this
correction safe to add to a working SCF path: the electron count
is unchanged, therefore the Fermi search is unchanged, therefore
the `numElectrons * spin/2` calibration of 1.6d cannot be broken
by adding it. What changes is WHICH k-points hold the
occupation -- hence the charge density and the band energy, and
nothing else.

**It vanishes wherever `D_T(E_F) = 0`.** Every wholly occupied
and wholly empty tetrahedron contributes nothing, so insulators
are untouched and only straddling tetrahedra move. The si_fd-3m
agreement that validated the uncorrected implementation
therefore survives unchanged, and is not evidence about the
correction either way.

**Its sign is predictable, which makes it testable.** `dw_i` is
positive for corners below the tetrahedron mean, so weight
shifts toward lower-energy corners and the band energy falls.
The uncorrected si_cmce ladder sits ABOVE its Gaussian
counterpart at every mesh and is still descending at 720
k-points (TODO C138(a)), so the correction pushes LAT in exactly
the direction that would close that gap. Whether it closes
enough of it is the measurement.

**Which consumers.** The two that evaluate cumulative
integration weights: `electronPopulation_LAT` for the
bond/effective-charge path (1.5) and the SCF occupation path
(1.6). NOT the DOS path (1.3): that uses `cornerDOSWt_LAT`, the
energy derivative dw/dE, and eq. 22 corrects w rather than
dw/dE. A DOS correction is a separate question this section does
not answer.

**A separate routine, not a change to `bloechlCornerWeights`.**
`bloechlCornerCorrection(energy, sortedEps, cornerCorrWt)`
returns the four `dw_i`; the two consumers above add them to the
weights they already fetch. Three reasons, in order of weight:
`bloechlCornerWeights` stays the literal transcription of the
paper's uncorrected weight expressions, so a reader can check it
against the reference without mentally subtracting a correction;
the correction gets its own built-in self-consistency check,
`sum(cornerCorrWt) == 0`, as strong as the existing
`sum(cornerDOSWt_LAT) == dosContrib` identity and testable
without reference to any other quantity; and the two can be
measured apart, which folding them together forecloses.

**The input it needs is already computed.** `D_T(E_F)` is
`sum(cornerDOSWt)` for that tetrahedron before the `tetraVol`
factor, and `latElectronCount` already calls
`bloechlCornerDOSWt` at the same energy in the same loop (it
needs the total as the derivative for its Newton step). The
correction routine takes the same `(energy, sortedEps)` pair as
its siblings and forms the quantity itself, so it stays a pure
function of one tetrahedron's corners and shares their
degenerate-corner guards.

**Always on, with no new option.** A switch would be an
option-contract change (6.2.10) and would reach the cache key
through makeinput's outputs, which is a large cost for a
validation convenience. It is not needed: the uncorrected ladder
is preserved under
`jobs/si_fingerprint/seed/ladders/linear-tetrahedral/`, so the
comparison is a re-run against a saved baseline rather than two
live configurations. Note that such a re-run needs `--force` or
cleared run directories -- the cache asks whether this is the
same calculation, not whether the engine has since improved
(6.2.5), so a corrected binary alone will not miss.

**Equation 22 is the whole of it.** An earlier reading of the
reference list here cited "eqs. 22-24" as the correction, which
invited the belief that two further terms were owed. They are
not: 23 and 24 quantify the discrepancy between the true Fermi
surface and the linearly interpolated polyhedral one, a
comparison the paper makes rather than a formula anything
computes. Nothing in this design or its implementation uses
them, and a later reader should not go looking for the missing
two-thirds of a correction that is already complete.

### 1.4 LAT PDOS (Energy-Resolved Partial DOS)

The corner DOS weights `cornerDOSWt_LAT` returned by
`bloechlCornerDOSWt` (section 1.3) determine how much of
each corner's partial-DOS projection to include at energy
E. These weights are occupation-independent: they
distribute spectral density among the four tetrahedron
corners at any energy, whether occupied or unoccupied.
They are the LAT replacement for the Gaussian broadening
+ `kPointWeight` mechanism used in the current PDOS path.

The PDOS contribution from tetrahedron T, band n is:

  dPDOS_alpha(E) = (V_T/V_BZ) * sum_{c=1..4}
      cornerDOSWt_LAT(c) * p_alpha(k_sigma(c), n)

where `cornerDOSWt_LAT(c)` is the Bloechl corner DOS
weight from `bloechlCornerDOSWt`, p_alpha(k, n) is the
Mulliken projection of channel alpha onto band n at
k-point k (`oneValeRealAccum` in the current code), and
sigma is the permutation that sorts eigenvalues. The
`cornerDOSWt_LAT` values depend on E, the four sorted
corner eigenvalues, and the corner index c -- they are
recomputed for every (tetrahedron, band, energy point)
combination and never stored as a module-level array.

**The fundamental constraint:** p_alpha is needed at all 4
corner k-points of each tetrahedron simultaneously. The
current code computes projections one k-point at a time and
immediately discards them. This forces a two-pass design:

**Pass 1 -- k-streaming (compute projections):**
  For each k-point, read eigenvectors from HDF5, compute
  Mulliken projections for all bands and channels, store in
  P(alpha, band, kpoint).

**Pass 2 -- tetrahedron integration:**
  For each band and tetrahedron, sort corner eigenvalues,
  compute `bloechlCornerDOSWt`, accumulate weighted
  projections into PDOS.

**Memory strategy (resolved D1):** Store projections
only at IBZ k-points: P(alpha, band, k_IBZ). When
assembling tetrahedron corners, look up the IBZ
representative via fullKPToIBZKPMap and apply atom
permutation on-the-fly to map the channel index:

  P(alpha, n, k_full) =
      P(permuted_alpha, n, fullKPToIBZKPMap(k_full))

where the channel permutation follows from atomPerm
and the operation stored in fullKPToIBZOpMap(k_full).
For mode 0 (per atom-type, per l-shell), R carries each
atom onto an atom of the same type, so the type-level sum
maps onto itself and no channel permutation is needed.
That closure is enforced by `buildAtomPerm` rather than
assumed from the meaning of a type; see section 2.3.

This reduces memory by the IBZ reduction factor
(typically 4-48x depending on point group symmetry):
- Moderate system (200 channels, 500 states, 500 IBZ
  kpts from 2000 full): ~0.4 GB
- Large system (5000 channels, 500 states, 1000 IBZ
  kpts from 5000 full): ~20 GB

The atom permutation infrastructure (atomPerm,
fullKPToIBZOpMap) is shared with the Q* and bond order
fix (section 2.4). One additional array is introduced:
invAtomPerm (section 2.4, item 4), which provides the
inverse mapping R^{-1}(A) for backward channel
permutation during tetrahedron corner assembly.

**Inverse atom permutation.** The channel permutation
for modes 1-2 requires R^{-1}(A) where R is the forward
operation (k_IBZ → k_full) stored in fullKPToIBZOpMap.
Since atomPerm stores R(A), we build invAtomPerm(R, B)
= A where atomPerm(R, A) = B, giving R^{-1}(B)
directly. It is built in O_AtomicSites alongside
atomPerm, with array shape (numPointOps, numAtomSites).

**Per-mode channel permutation rules:**

  Mode  Channel           Permutation rule
  ───────────────────────────────────────────────────
  0     per-type, per-l   None: type-level sum is
                          invariant under R (closure
                          enforced by buildAtomPerm)
  1     per-atom total    invAtomPerm(R, atomIdx)
  2     per-atom, per-l   invAtomPerm remaps atom;
                          l-shell offset unchanged
                          (a type shares one basis,
                          so the offset carries over)
  3     per-atom, per-lm  Not supported: requires
                          D^l(R) rotation matrices
  ───────────────────────────────────────────────────

For modes 1-2 a precomputed channelPermTable(R, alpha)
avoids repeated index decode/encode in the inner loop.
Mode 0 needs no table (identity mapping). Mode 2
decodes alpha into (atom, l-offset), permutes the atom
via invAtomPerm, and re-encodes using the permuted
atom's cumulative offset in cumulNumDOS.

**Mode 3 restriction.** When kPointIntgCode == 1 and
detailCodePDOS == 3, the program stops with a clear
error message. Individual Cartesian Gaussian projections
(px, py, pz separately) mix under rotation via D^l(R)
(section 2.3). Atom permutation alone does not suffice
and the full rotation matrices are not available.

**Refactored computeDOS structure.** computeDOS gains
an internal branch on kPointIntgCode inside the spin
loop. The setup phase (pdosIndex construction,
cumulNumDOS, allocations) and output phase (file
writing, normalization) are shared between Gaussian and
LAT. Only the computation phase -- filling
pdosComplete -- differs:

  computeDOS(inSCF):
    Setup (shared, unchanged)
    do h = 1, spin
      if kPointIntgCode == 1:
        LAT two-pass → fills pdosComplete
      else:
        Gaussian single-pass → fills pdosComplete
      endif
      Output (shared): normalization, file writing
    enddo

The Gaussian single-pass is unchanged, preserving its
memory efficiency (no projection array needed).

**imago.F90 dispatch.** The calling sequence becomes:

  if (kPointIntgCode == 1) then
    call computeTDOS_LAT
  endif
  call computeDOS(inSCF)

computeTDOS_LAT remains the validated eigenvalue-only
TDOS writer (fort.60/61). Inside computeDOS, the LAT
branch writes PDOS (fort.70/71) and localization index
(fort.80/81) but skips TDOS output (already written).
The Gaussian branch writes all three as before.

**Normalization.** The Gaussian path normalizes
pdosComplete by electronFactor (ratio of exact electron
count to Gaussian-broadened count) to correct for
broadening-tail truncation. For LAT, tetrahedron corner
weights provide exact BZ integration, so electronFactor
≈ 1.0. The LAT branch computes and logs this ratio as a
diagnostic (to fort.20) but does not apply it to
pdosComplete.

### 1.5 electronPopulation_LAT for Integrated Properties

For integrated (energy-summed) partial properties -- effective
charge, bond order -- the existing k-point loops barely need
to change if we precompute the LAT analog of
`electronPopulation`.

Define `electronPopulation_LAT(n, k, spin)`: the fractional
electron occupation of state (n, k) as determined by
tetrahedron integration. It answers the same physical
question as `electronPopulation` -- "how occupied is this
state, weighted for BZ integration?" -- but computed via the
LAT method instead of Gaussian broadening + Fermi filling.

  electronPopulation_LAT(n, k) =
      sum over all tetrahedra T containing corner k {
          (V_T / V_BZ) * w_c(E_Fermi)
      }

where w_c(E_Fermi) is the cumulative Bloechl corner
weight from `bloechlCornerWeights` (eqs. 18-21 evaluated
at the Fermi energy). Size: numStates x numKPoints x spin --
for 500 bands, 2000 kpts: ~8 MB.

**Naming convention:** The `_LAT` suffix identifies the
integration method. If future methods fill the same role
(a per-state occupation weight for BZ integration), they
follow the pattern `electronPopulation_XXX`.

**Usage:** In `computeBond` and the effective-charge branch
of `computeDOS`, replace:
  `electronPopulation(stateSpinKPointIndex)`
with:
  `electronPopulation_LAT(j, i, h)` (band j, kpoint i,
  spin h)

This unification means:
- Bond order loop: structure unchanged, swap weight source
- Effective charge loop: same
- Energy-resolved PDOS: `bloechlCornerDOSWt` (two-pass,
  occupation-independent; see section 1.4)
- TDOS: simplest case, eigenvalues only

The integration method (Gaussian vs. LAT) becomes a
pluggable parameter in a common projection-then-weight
framework.

**Distinction from `bloechlCornerDOSWt`.** The corner
DOS weights `cornerDOSWt_LAT` (sections 1.3-1.4) are
energy-resolved, occupation-independent, and transient
(recomputed per tetrahedron per energy point).
`electronPopulation_LAT` uses the cumulative corner
integration weights `cornerIntgWt_LAT` from
`bloechlCornerWeights`, evaluated once at the Fermi
energy; it is occupation-integrated, stored as a
module-level array, and has the same lifecycle as
`electronPopulation`.

**Resolved (D2):** Replacing `electronPopulation` with
`electronPopulation_LAT` provides the correct occupation
weight, but does not by itself cover bond order
accumulation correctly. The accumulation loop must also
apply atom permutation to distribute each IBZ k-point's
contribution correctly. See section 2.5 for the full
analysis.

### 1.6 LAT in the SCF Occupation Path

Sections 1.3-1.5 place LAT entirely behind the *post-SCF*
properties: TDOS reads eigenvalues, PDOS reads the
energy-resolved corner weights, and `electronPopulation_LAT`
serves bond order and effective charge. The SCF itself uses
none of them. `valeCharge` accumulates the valence charge
from `electronPopulation` -- the Gaussian-broadened,
thermally-filled array `populateStates` builds -- with no
branch on `kPointIntgCode`. A ground-state SCF therefore
returns a bit-identical total energy under either
integration code, which is confirmed empirically: the same
solid run at ten meshes under code 0 and code 1 agreed to
all printed digits.

**Why this matters.** The quantity a k-point convergence
study reads is the SCF total energy versus mesh. A metal's
energy oscillates there rather than settling, because the
occupation function has a step at the Fermi surface and a
uniform quadrature over a discontinuous integrand converges
slowly and non-monotonically. Tetrahedron integration is
the standard remedy that introduces no smearing parameter
-- the converged answer stays a single number rather than a
surface over (sigma, N_k) -- but it cannot help while the
SCF does not consume it. This section specifies that
consumption.

**What does NOT arise: the symmetry permutation.** Section
2.5 requires atom permutation for bond order because that
quantity is decomposed per site, which splits a symmetry
orbit into its members. The SCF's `potRho` is not: its
index runs over potential TYPES (`potDim` is the cumulative
alpha sum over `numPotTypes`), so each component is already
summed over a whole orbit of equivalent atoms. An orbit sum
is invariant under the operations that reduce the mesh, so
the weighted IBZ accumulation equals the full-BZ value
exactly, with no permutation applied or needed. LAT changes
only the scalar occupation `f(n,k)` multiplying the density
matrix and so cannot disturb this argument. The precondition
is that the reduction group is a genuine symmetry of the
Hamiltonian, which is section 2's invariant and is enforced
elsewhere.

**(a) The Fermi level is the substantive decision.** DESIGN
1.5 evaluates the corner weights "once at the Fermi energy",
which suffices for a property computed after the SCF has
finished. Inside the SCF the Fermi level is re-determined
each iteration from the current eigenvalues. Two choices:

  1. Keep `populateStates`' existing Gaussian/thermal search
     for `occupiedEnergy` and use LAT only to compute the
     weights at that energy.
  2. Determine the Fermi level from the tetrahedron
     integral itself, by requiring the LAT-integrated
     electron count to equal `numElectrons`.

**Choice 2 is required, not preferred.** Under choice 1 the
electron count implied by the LAT weights does not equal
`numElectrons`, because the two integration schemes place
the Fermi level differently for the same spectrum. The
resulting charge is wrong by a factor the SCF will partly
absorb into the potential, which makes the error hard to
see and easy to mistake for slow convergence. The
determination and the weights must come from one scheme.

The root find is cheap if it exploits what the LAT
machinery already provides. `N(E)` is monotone
non-decreasing, so bracketing is safe; `dN/dE` is the
density of states, which is exactly `cornerDOSWt_LAT`
(section 1.3 notes it is the energy derivative of
`cornerIntgWt_LAT`), so Newton converges in a few steps
rather than the thirty-odd a bisection to machine
precision would take; most (tetrahedron, band) pairs are
fully occupied or fully empty at a trial energy and
contribute a constant, so the working set after the first
pass is only the straddling pairs; and the previous
iteration's Fermi level is a good starting guess. The
existing Gaussian search bounded by `fermiSearchLimit` is
the structural model to follow.

**(b) Lifecycle: per iteration, not once.** The weights
depend on the Fermi level, which moves every cycle, so
`computeElectronPopulation_LAT` runs once per SCF
iteration rather than once per run. The cost is
`numTetrahedra x numStates` = `24 x numFullMeshKP x bands`
per evaluation, each item a four-corner sort and a few
polynomial evaluations -- still well under one percent of
the iteration's diagonalizations. The factor is 24 rather
than the 6 of a single-diagonal decomposition because
section 1.2 cuts every box four ways. Note it scales with the FULL
mesh while the diagonalizations scale with the IBZ, so the
margin narrows for a low-symmetry cell where the IBZ saves
little.

**(c) The substitution point is the unpack, not the
accumulation.** `valeCharge` reads `electronPopulation` as
a flat one-dimensional array walked in (kpoint, spin,
state) order -- explicitly documented there as not matching
the eigenvalue sort -- and unpacks it into
`structuredElectronPopulation(numStates, numKPoints, spin)`.
`electronPopulation_LAT` is already in that target shape,
so the LAT path replaces the unpack loop rather than
adding a reordering step. The accumulation below it is
unchanged. Routing the LAT array through the flat-index
loop is the one mistake available here and would scramble
the occupations silently.

**(d) The normalization convention must be stated, not
assumed.** `electronPopulation` has the k-point weight
folded in: `populateStates` multiplies by `kPointWeight`
when filling it. The LAT expression of section 1.5 carries
its own Brillouin-zone fraction, `(V_T / V_BZ) * w_c(E_F)`.
Both are therefore weight-inclusive, but by different
routes, and the two must be shown to agree in convention
before the substitution is trusted. A mismatch is a
constant factor on the valence charge, which an SCF partly
absorbs -- the same failure mode as (a), and as hard to
attribute.

**(e) Thermal smearing and LAT are alternatives, not
layers.** `thermalSigma` broadens the occupations in the
Gaussian path. Tetrahedron integration determines
occupations geometrically and needs no broadening, so a run
that sets both is asking for two different answers. The
LAT path ignores `thermalSigma` for the SCF occupation and
says so where the option is documented, rather than
silently applying one and discarding the other. (Note
`subroutine bond` already zeroes `thermalSigma` around its
own populate call for a related reason.)

**(f) A band-structure path is not a zone integral.**  A
symmetric band structure (`-sybd`, `-scfsybd`) replaces the
loaded k-point set with a 1-D path (`makePathKPoints`, equal
weights `2/N`), and its Fermi estimate is the equal-weight
fill of the path's own eigenvalues by `populateStandard` --
a 1-D sample along high-symmetry lines, useful for placing
the zero of the plot and nothing more.  Tetrahedron
integration has nothing to act on there: no uniform mesh, no
IBZ fold, no tetrahedra.  Yet the LAT request travels with
the k-point FILE (`kPointIntgCode`, read by `readKPoints`),
which is written per deck and does not know which job will
read it, so a deck prepared with `-pscfkpint 1` (or
`-scfkpint 1`) hands the SYBD job a code of 1.  Two consumers
downstream of the SYBD branch would then act on it: the
tetrahedra block at the end of `initializeKPoints`
(tetrahedra of the FILE's mesh counts, a grid nobody
computed) and `populateStates`, whose LAT branch reads the
IBZ map that only a mesh build allocates.

The rule: **on the SYBD path the LAT request is ignored**, and
it is ignored at ONE switch.  The SYBD branches of
`initializeKPoints` set `kPointIntgCode = 0` before any
consumer runs and write a note to the output saying so and
why; the tetrahedra block, `populateStates`, and every other
consumer keyed on the code then take the standard path
without a guard of their own.  This is a property of the
band-structure job, not of the k-point file, so it lives in
imago rather than in makeinput.  MTOP is different and is
NOT switched: its full, unreduced mesh receives identity IBZ
maps and genuine tetrahedra from `initializeKPointMesh(0)`,
so LAT on the MTOP mesh is coherent.

**Spin: one Fermi level, matching the Gaussian path.** That
path merges every (state, spin, kpoint) triplet into a
single sorted list and fills it in ascending energy until
the cumulative charge reaches `numElectrons`, with each
state receiving `kPointWeight / spin`. There is no
per-channel constraint anywhere, so the magnetic moment is
an OUTCOME of which channel's states sort lower rather than
an imposed input -- which is the physically right choice,
since both channels of a collinear system in equilibrium
share one chemical potential. LAT adopts it unchanged. Two
per-channel Fermi levels would be a physics change wearing
an integration-scheme costume, and would make LAT and
Gaussian runs of one system differ for a reason having
nothing to do with integration.

Non-collinear magnetism, when it comes, generalizes this
reasonably: spinor states replace the two-channel index but
one chemical potential and one sorted fill survive. What
does not survive is `spin` as a simple divisor and
`potRho`'s total/difference decomposition. That is a larger
change than the Fermi level and argues for building LAT
inside the present collinear structure rather than
anticipating it.

**Open questions.**

  1. Whether a run may switch integration scheme between
     the SCF and the post-SCF properties -- makeinput
     already exposes `-scfkpint` and `-pscfkpint`
     separately, so the input format permits it, but
     whether it is meaningful is not settled.
  2. The convergence-tolerance interaction: a tetrahedron
     Fermi level found to a loose tolerance introduces
     noise into the total energy that could masquerade as
     unconverged k-sampling. The root-find tolerance
     should be tied to the SCF convergence criterion
     rather than fixed.

---

### 1.7 Symmetry of Atom-Resolved Tetrahedron Results

Section 1.2 makes the decomposition point-group invariant for
lattices whose operations permute the mesh axes up to sign,
and leaves hexagonal and rhombohedral cells partly exposed.
This section closes the remainder by symmetrizing the result
rather than the geometry. The two are not alternatives: 1.2
earns the symmetry where it can, and this imposes it where
1.2 cannot reach.

**What is already immune, and must not be "repaired".** The
integrated partial properties -- effective charge and bond
order -- are unaffected by any of this, for a structural
reason worth stating so that a later reader does not add a
correction that would double-count.
`computeElectronPopulation_LAT` pools every tetrahedron
corner's weight onto the corner's IBZ representative, and
`computeBond` then spreads that pooled weight back across the
star, dividing by the star size. Pooling followed by even
redistribution IS the average over the star, so equivalent
atoms receive equal weight whatever the decomposition does.

The exposed quantities are precisely those that attach a
weight to an INDIVIDUAL full-mesh corner rather than pooling
it: the energy-resolved ones. That is `integratePDOS_LAT`
(section 1.4) and the two optical accumulators (section 12).

**The remedy: average the finished result over the group.**
For a quantity resolved onto atoms, replace each value by its
average over the point group, using the permutation table
that the unfolding already builds:

```
pdos_sym(alpha, E) = (1 / numPointOps)
    * sum over R of pdos(channelPermTbl(R, alpha), E)

poptc_sym(a, b, c, E) = (1 / numPointOps)
    * sum over R of poptc(partialPerm(R, a),
                          partialPerm(R, b), c, E)
```

No orbit has to be enumerated. Summing over every operation
of the group IS the average over each atom's orbit, because
the operations that carry an atom to a given orbit member are
a coset and contribute that member equally often. For the
same reason the DIRECTION of the permutation does not matter:
`channelPermTbl` is built from `invAtomPerm` and `partialPerm`
from `atomPerm`, and either gives the same average, since R
runs over the whole group in both cases.

**This is not a cosmetic patch, and the equivalence is worth
recording.** Averaging an atom-resolved result over its orbit
is exactly equal to replacing each integration weight by its
average over the star of its k-point. Writing p for a
projection and w for the weight, and using the transformation
law of section 2.3,

```
sum_k w_bar(k) p_A(k)
    = (1/|G|) sum_R sum_k w(Rk) p_A(k)
    = (1/|G|) sum_R sum_k w(k) p_{RA}(k)
    = (1/|G|) sum_R (unsymmetrized result for atom RA)
```

So this is the projection of the quadrature onto the
symmetric subspace, not an adjustment applied to a finished
number. Two consequences follow and both matter in practice.
Totals are preserved EXACTLY, because summing the averaged
weights over k gives back the original sum, so no total
spectrum and no TDOS moves. And the operation is exact for
every lattice, including the hexagonal and rhombohedral cases
1.2 cannot reach, because it averages over the star that
actually exists rather than over an assumed geometry.

What it does NOT do is remove the tiling bias itself. It
removes the part of the bias that breaks the symmetry. In a
cell where an atom is alone in its orbit there is nothing to
average and this does nothing at all, which is the reason 1.2
is worth its cost rather than being superseded here.

**Which quantities, and which modes.** Only the atom-grouped
decompositions need it; the type-grouped ones are already
invariant because every operation carries an atom onto an
atom of the same type, so a type-level sum maps onto itself
(section 2.5).

```
  quantity        applies to          skip for
  ------------------------------------------------------
  LAT PDOS        detailCodePDOS      mode 0 (per type);
                  1 and 2             mode 3 is refused
                                      on this path (1.4)
  LAT optical     detailCodePOPTC     codes 1 and 2
                  3 and 4             (type grouped)
```

The Gaussian pathway needs none of this. Its star average
distributes each IBZ point's contribution evenly over the
star by construction, so it is already symmetric -- where it
is applied at all, which is the separate defect recorded as
TODO C148.

**Default, and the opt-out.** Symmetrization is ON by
default. The reason is not tidiness: on a hexagonal or
rhombohedral cell it is the only thing standing between the
user and unequal values for atoms that must be equivalent,
and a default that ships those silently is the situation this
work exists to end.

A new tagged line in the k-point file turns it off, beside
`KPOINT_INTG_CODE` and `NUM_TETRA_DIAGONALS`:

```
SYMMETRIZE_LAT_PARTIALS
1                        ! 1 = on (default), 0 = off
```

The k-point file is the right home even though this reads
like an output setting, and the equivalence derived above is
why: averaging the result over the group IS averaging the
integration weights over the star, so this is a property of
the integration and belongs with the other two. Keeping all
three together also means a reader looking for "what did this
run do about symmetry" finds one place rather than two, and
it inherits the same per-phase independence for free. Adding
it is an input FORMAT change and therefore also touches
`makeinput.py` and the `skl/` examples.

The opt-out exists for diagnosis. Turning it off is how the
residual asymmetry gets measured, which is how the size of
C149 was established in the first place and how any later
claim about it must be checked.

**Report the spread, always.** Before averaging, compute the
largest deviation within each group of channels that the
averaging will merge, and write it to fort.20. An imposed
equality that leaves no trace is indistinguishable from an
earned one, and a reader who cannot see which they have is
being misled by a number that looks like a result. This also
gives every run a free measurement of the residual, which is
what makes the diagnostic switch above a rarely-needed tool
rather than the only route to the number.

**Seam inventory.** Every quantity the new code consumes,
where it comes from, who allocates it, and when it is
released -- including the release, which is the item whose
omission produced the defect described in PSEUDOCODE 19.2.1.

```
quantity           supplied by              lifetime
---------------------------------------------------------
numPointOps        read with the k-point    set in
                     file; O_KPoints          initializeKPoints;
                                              NOT set on the
                                              SYBD path
atomPerm,          buildAtomPerm and        allocated in
  invAtomPerm        buildInvAtomPerm,        setupSCF (SCF)
                     O_AtomicSites            and intgPSCF
                                              (PSCF); absent
                                              for k-point
                                              style code 0
channelPermTbl     buildChannelPermTable,   local to
                     from invAtomPerm         computeDOS; the
                                              symmetrization
                                              must run before
                                              it is released
                                              and before the
                                              output phase
pdosComplete       allocated in             filled by
                     computeDOS's setup       integratePDOS_LAT,
                                              then symmetrized,
                                              then written
partialPerm        buildPOPTCIndex, from    released by
                     atomPerm; built only     cleanUpPOPTCIndex
                     when detailCodePOPTC     from subroutine
                     >= 3 AND atomPerm is     optc, AFTER the
                     allocated                spectra are
                                              written
optcCondPOPTC      allocated in             filled by the
                     computeOptcSpectra,      accumulators, then
                     O_OptcSpectra            symmetrized, then
                                              printed by
                                              printOptcSpectra
symmetrizeLAT      readKPoints, from the    read once per
  Partials           k-point file;            k-point set, so
                     O_KPoints                the SCF and PSCF
                                              phases carry
                                              their own value
```

Two consequences of that table are binding on the code.
`atomPerm` is absent for k-point style code 0, so both
permutation tables may be unallocated; the symmetrization is
guarded on the table's allocation and says in fort.20 that it
was skipped, rather than failing or silently doing nothing.
And the optical symmetrization must sit between the
accumulators and `printOptcSpectra`, inside the window that
today's `cleanUpPOPTCIndex` placement keeps `partialPerm`
alive -- which is exactly the window that did not exist
before that placement was corrected.

**Memory.** The averaged values must be built from the
unsymmetrized ones, so the sum cannot be accumulated in
place. For the PDOS a single channel-indexed scratch vector
per energy point suffices. For the optical partials, work one
energy point at a time: the slab is `sumNumPartials` squared
by `dim3`, which is small, whereas a full copy of
`optcCondPOPTC` is not.

---

