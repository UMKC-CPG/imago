## 2. IBZ Correctness for Eigenvector-Dependent Quantities

### 2.1 Physical Basis for Symmetry in K-Space

Understanding why the IBZ reduction works for some quantities
and fails for others requires tracing the symmetry argument
from its origin in atomic geometry through to its consequences
for computed properties.

**From atomic symmetry to Hamiltonian symmetry.** A crystal's
point group is defined by the nuclear positions: a symmetry
operation R maps every nucleus onto another nucleus of the
same species. The electronic Hamiltonian -- kinetic energy,
electron-nuclear attraction, and electron-electron interaction
-- inherits this symmetry because R leaves the potential
energy landscape unchanged. Formally, [H, R] = 0, so the
eigenstates of H must transform as irreducible
representations of the point group. This is what forces
e_n(k) = e_n(Rk) for any point-group operation R.

The key point: although the quantity of interest is the
electronic wavefunction, we are relying on the atomic
geometry to set our expectations for electronic symmetry.
This reliance is rigorously justified (within the
Born-Oppenheimer approximation) because H is entirely
determined by the nuclear configuration. The one caveat is
symmetry-broken electronic phases (magnetic ordering, charge
ordering, Jahn-Teller distortions) where the electronic
ground state spontaneously adopts lower symmetry than the
nuclear geometry -- but these are special cases outside the
scope of a standard DFT/HF calculation.

**Basis closure under symmetry operations.** Does the choice
of an LCAO basis with Cartesian Gaussian atomic orbitals
undermine the symmetry argument? No -- provided the basis is
properly constructed.

The eigenvalues of H are basis-independent; the symmetry
relation e_n(k) = e_n(Rk) is a statement about the physics,
not the representation. The practical requirement is that the
basis set must be *closed* under the point-group operations.
For atom-centered functions this means: every symmetry-
equivalent atom (related by some operation R) must carry the
same set of basis functions. When R maps atom A to atom B, it
also maps the basis functions on A to the corresponding
functions on B. If the basis is identical on both atoms, the
full basis set is invariant under R, and the Hamiltonian
matrix respects the symmetry.

For Cartesian Gaussians there is one subtlety: the angular
parts (x^a * y^b * z^c) do not individually transform as
irreducible representations. A rotation mixes them. For
example, the six degree-2 Cartesian functions (xx, yy, zz,
xy, xz, yz) span a reducible representation (5 d-type + 1
s-type). Under R, a single Cartesian Gaussian maps to a
linear combination of Cartesian Gaussians of the same degree
on the rotated atom. As long as the complete set of
Cartesians for each degree is included on each equivalent
atom, the basis remains closed and the symmetry is preserved.

**Eigenvalues vs. eigenvectors.** The symmetry argument
guarantees that eigenvalues are invariant: e_n(k) = e_n(Rk).
Eigenvalues are scalar quantities unchanged by unitary
transformation, so the IBZ reduction is safe for any property
that depends only on eigenvalues -- total DOS, total energy,
band structure.

Eigenvectors, however, are *not* invariant. The eigenvectors
at Rk are related to those at k by a unitary transformation
that mixes the orbital expansion coefficients according to R.
They are different vectors in the basis representation. This
distinction is the root cause of the IBZ problem described in
the following subsections: any property that depends on the
wavefunction expansion coefficients (PDOS, bond order,
effective charge) cannot be correctly computed by simply
scaling the IBZ representative's contribution by the star
multiplicity.

**Time-reversal symmetry.** In addition to the crystallographic
point group, time-reversal symmetry (e_n(k) = e_n(-k)) often
doubles the effective symmetry, even when -k is not related
to k by any point-group operation alone. Most codes fold this
in when constructing the IBZ.

### 2.2 The Problem

Observed in KNbO3: bond orders for all O atoms are identical
(within machine precision) when using the full k-point mesh,
but differ for each O atom when using IBZ-reduced k-points.
This is incorrect -- the crystal symmetry requires them to be
identical.

### 2.3 Root Cause: Eigenvector Transformation Law

The root cause of the IBZ bug is that eigenvector-dependent
quantities do not simply scale with the star multiplicity.
This subsection develops the transformation rules needed to
determine which quantities are safe and which are not.

**LCAO wavefunctions and Mulliken projections.** In LCAO
the wavefunction for band n at k-point k is:

  psi_n(k) = sum_mu  c_mu(n,k) * phi_mu(k)

where mu indexes every orbital on every atom in the unit
cell. The coefficients c_mu(n,k) are the eigenvector
components (`valeVale` in Imago). The Mulliken population
of orbital mu in state (n,k) partitions the state's
electron count among basis functions:

  p_mu(n,k) = Re[ c_mu*(n,k)
                * sum_nu c_nu(n,k) * S_{mu,nu}(k) ]

where S is the overlap matrix. These satisfy the partition
sum_mu p_mu(n,k) = 1. Every property of interest --
effective charge Q*, bond order, PDOS -- is built from
sums of p_mu over specific index ranges (per atom, per
atom pair, per angular momentum shell). The Mulliken
overlap (bond order contribution) between orbitals mu on
atom A and nu on atom B is similarly:

  b_{mu,nu}(n,k) = Re[ c_mu*(n,k)
                      * c_nu(n,k) * S_{mu,nu}(k) ]

**How a symmetry operation transforms the eigenvector.**
A point-group operation R acts on three things at once:

  (a) Atoms: R maps atom A to atom R(A), preserving
      species and basis function types.
  (b) Orbitals: angular parts transform by the
      representation matrix D^l(R) for each l-shell.
      Example -- 90-degree rotation around z on p-orbs:

              [ 0  -1   0 ]
     D(R)  = [ 1   0   0 ]   px -> -py
              [ 0   0   1 ]   py -> px, pz -> pz

  (c) K-points: k maps to Rk in the Brillouin zone.

The complete eigenvector transformation is:

  C_n(Rk) = D(R) * C_n(k)                          (1)

where D(R) is block-diagonal: one block per atom, each
block being D^l(R) for that atom's orbital set. The
overlap matrix transforms consistently:

  S(Rk) = D(R) * S(k) * D(R)^dagger                (2)

**The Mulliken vector argument.** Define the Mulliken
vector M(n,k) = S(k) * C_n(k), so that the population
is p_mu(n,k) = Re[ c_mu*(n,k) * M_mu(n,k) ].

Under R, both the eigenvector and the Mulliken vector
transform by the same matrix:

  C_n(Rk) = D(R) * C_n(k)                  [from (1)]

  M(n,Rk) = S(Rk) * C_n(Rk)
           = [D(R) S(k) D(R)^dag] [D(R) C_n(k)]
           = D(R) * S(k) * C_n(k)
           = D(R) * M(n,k)                         (3)

The cancellation D(R)^dag D(R) = I in the middle step
is the key identity -- it ensures that eigenvectors and
their overlap-weighted counterparts transform in lockstep.

**Shell-sum invariance (proof).** The Mulliken population
of orbital mu at the symmetry-related point Rk is:

  p_mu(n,Rk) = Re[ sum_{a,b}  D(R)*_{mu,a} c_a*
                             * D(R)_{mu,b}  M_b    ]

(suppressing (n,k) arguments for brevity). Now sum over
all mu in a complete l-shell on atom R(A). These mu are
the images of the l-shell on atom A under D(R), so the
sum invokes the unitarity of D(R) within that subspace:

  sum_mu  D(R)*_{mu,a} * D(R)_{mu,b} = delta_{a,b}

The off-diagonal terms (a != b) vanish, giving:

  sum_{mu in l-shell on R(A)}  p_mu(n, Rk)

      = Re[ sum_a  c_a*(n,k) * M_a(n,k) ]

      = sum_{a in l-shell on A}  p_a(n, k)         (4)

The l-shell-summed Mulliken population on atom R(A) at
Rk equals the l-shell-summed population on atom A at k.
Atom totals obey the same relation by summing all shells.
Bond order between atom pairs follows by the same proof
applied to the two-atom coefficient product:

  B(R(A), R(B), n, Rk) = B(A, B, n, k)             (5)

In every case, no explicit rotation matrices are needed
-- only the atom relabeling A -> R(A).

**Why a type-level sum needs no relabeling at all.**
Equations (4) and (5) relate a quantity on atom A to the
same quantity on atom R(A). A sum taken over *every* atom
of one type needs one further property: that R carries
each atom of the type onto an atom of the same type. The
set being summed then maps onto itself, and the sum is
unchanged without any relabeling being applied.

It is tempting to justify that property by saying point
group operations permute atoms only within a species.
**That premise is not safe in Imago**, because a type is
a user-assigned grouping and need not be a symmetry
orbit. Two ordinary cases break it. In an amorphous cell
a type is a bin of locally similar atomic environments
and carries no symmetry content whatever. In a point
defect supercell, types are deliberately assigned from
the *pre-defect* symmetry -- to keep the number of
distinct potentials down and the cost with it -- even
though the defect has destroyed that symmetry.

What actually guarantees the property is a runtime check.
`buildAtomPerm` (O_AtomicSites) accepts a partner for
R(A) only among atoms sharing A's `atomTypeAssn`, and
stops with a fatal error when no such partner exists. So
whatever the types happen to mean physically, the
operations Imago actually reduces by are closed on each
type -- verified at startup rather than assumed.

The direction of a mis-typing decides whether it is
caught or is harmless:

- Typing **coarser** than the orbits (one type is a union
  of several orbits) is still closed, because a union of
  orbits of a group remains closed under any subgroup of
  it. This is where the defect supercell lands: types
  built from the original symmetry are unions of the
  reduced group's true orbits. Harmless, and it passes.
- Typing **finer** than the orbits (a single orbit split
  between two types) is not closed, and this is exactly
  the case `buildAtomPerm` rejects.

An amorphous cell reaches the same safety from the other
direction: with no symmetry to declare it carries only
the identity operation, so the permutation is trivial.

**The exception is style code 0.** With an explicit
k-point list Imago cannot build the symmetry maps, so
neither the unfolding nor the `buildAtomPerm` check runs
-- only the warning described in section 2.6. A hand
supplied, already-reduced k-point list is therefore the
one configuration in which a type partition finer than
the orbits can pass unnoticed and corrupt a type-level
decomposition.

**Why individual orbitals break the pattern.** For a
single orbital mu (not summed over a shell), the Mulliken
population at Rk is:

  p_mu(n,Rk) = Re[ sum_{a,b}  D(R)*_{mu,a} D(R)_{mu,b}
                             * c_a* * M_b              ]

Without a sum over mu, unitarity cannot be invoked and
the cross terms (a != b) persist. The individual-orbital
projection depends on the full D(R) matrix, not simply
on which atom mu belongs to.

Example: p-orbitals under 90-degree rotation around z.
Suppose the coefficients at k for one band are c_px=0.5,
c_py=0.3, c_pz=0.1. Applying D(R) gives at Rk:
c_px = -0.3, c_py = 0.5, c_pz = 0.1.

Simplified Mulliken projections (|c|^2):

  At  k:  |c_px|^2 = 0.25   |c_py|^2 = 0.09
  At Rk:  |c_px|^2 = 0.09   |c_py|^2 = 0.25

The px and py projections swap -- they are NOT related
by a simple atom permutation. But the p-shell sum is
0.35 at both k and Rk, preserved by ||c||^2 = ||Dc||^2.
This is why PDOS modes that sum over complete l-shells
(detailCodePDOS 0-2) work with atom permutation, while
individual-orbital PDOS (detailCodePDOS 3) does not.


### 2.4 The Atom Permutation Fix

From equation (4), the fix for any quantity that sums
Mulliken projections over a complete l-shell or over an
entire atom does not require rotating eigenvectors -- it
requires only knowing which atom maps to which under each
symmetry operation: the atom permutation table.

**Corrected accumulation.** For each IBZ k-point k_i,
instead of multiplying the projection by the star
multiplicity, loop over each operation R_s in the star
of k_i and accumulate into the permuted atom indices:

  Effective charge:
    chargeContrib(R_s(A)) += p_A(n,k_i) * f(n,k_i)

  Bond order:
    bondContrib(R_s(A), R_s(B)) += b(A,B,n,k_i)
                                 * f(n,k_i)

where f(n,k_i) is the occupation weight.

**Example 1: charge in a mirror-symmetric 1D chain.**
Two atoms per cell (A, B), related by mirror m that
swaps A with B. Each has one s-orbital. The IBZ contains
one k-point; the star is {k, mk} with size 2.

Eigenvectors at k for the bonding band:

  c_A = 0.8,  c_B = 0.6

At the mirror image mk, D(m) swaps coefficients:

  c_A = 0.6,  c_B = 0.8   (same eigenvalue)

Simplified Mulliken projections (|c|^2):

  At  k:   p_A = 0.64    p_B = 0.36
  At mk:   p_A = 0.36    p_B = 0.64

Note the atom permutation: p_A(mk) = p_B(k).

Naive IBZ weighting (WRONG -- this is the KNbO3 bug):

  charge(A) = 2 * 0.64 = 1.28
  charge(B) = 2 * 0.36 = 0.72    symmetry violated

Atom permutation (CORRECT):

  From identity: charge(A) += 0.64  charge(B) += 0.36
  From mirror:   charge(B) += 0.64  charge(A) += 0.36

  Result:  charge(A) = 1.00,  charge(B) = 1.00

**Example 2: bond order with C3 rotation symmetry.**
Three atoms A, B, C with 120-degree rotation symmetry.
R1 (120 deg): A->B, B->C, C->A. R2 (240 deg): A->C,
B->A, C->B. The IBZ k-point has star size 3.

Mulliken overlaps at k_1 for one occupied band:

  b(A,B) = 0.15    b(A,C) = 0.10    b(B,C) = 0.20

Naive star-weight multiplication (WRONG):

  BO(A,B) = 3*0.15 = 0.45
  BO(A,C) = 3*0.10 = 0.30
  BO(B,C) = 3*0.20 = 0.60          C3 violated

Atom permutation (CORRECT):

  R0: BO(A,B)+=0.15  BO(A,C)+=0.10  BO(B,C)+=0.20
  R1: BO(B,C)+=0.15  BO(B,A)+=0.10  BO(C,A)+=0.20
  R2: BO(C,A)+=0.15  BO(C,B)+=0.10  BO(A,B)+=0.20

Collecting (BO is symmetric):

  BO(A,B) = 0.15 + 0.10 + 0.20 = 0.45
  BO(B,C) = 0.20 + 0.15 + 0.10 = 0.45
  BO(A,C) = 0.10 + 0.20 + 0.15 = 0.45     C3 OK

**Required infrastructure:**

1. `atomPerm(numOps, numAtomSites)`: atom permutation
   table. atomPerm(R, A) = B means operation R maps atom
   A to atom B.
2. `fullKPToIBZOpMap(numFullMeshKP)`: for each full-
   mesh k-point i, the index of the symmetry operation
   R such that R(k_IBZ) = k_full(i) -- i.e., the
   operation that maps the IBZ representative to the
   full-mesh k-point. Currently `fullKPToIBZKPMap`
   gives only the IBZ index, not which operation did
   the mapping. For an IBZ k-point itself, the stored
   operation is the identity.
3. Star decomposition: for each IBZ k-point, the set
   of operations in its star. This falls naturally out
   of `fullKPToIBZOpMap` by collecting all full-mesh
   k-points that share the same IBZ representative.
4. `invAtomPerm(numOps, numAtomSites)`: inverse atom
   permutation. invAtomPerm(R, B) = A where
   atomPerm(R, A) = B, i.e., R^{-1}(B) = A. Built
   in O_AtomicSites alongside atomPerm. Required for
   LAT PDOS channel unfolding (section 1.4): when
   assembling projections at full-mesh corner k_f
   mapped from IBZ point k_i by forward operation R,
   the channel index must be transformed by R^{-1}
   to reference the stored IBZ-kpoint projection.


### 2.5 Per-Quantity Implications

The table below summarizes what each computed quantity
requires for correct IBZ unfolding, based on the shell-
sum invariance (4) and bond order invariance (5):

  Quantity                  Needed            Why
  ────────────────────────────────────────────────────
  TDOS (eigenvalues)        fullKPToIBZKPMap  e(Rk)=e(k)
  Q* (effective charge)     atom perm         eq. (4)
  Bond order                atom perm         eq. (5)
  PDOS mode 0 (type, l)    nothing extra      *
  PDOS mode 1 (atom total) atom perm         eq. (4)
  PDOS mode 2 (atom, l)    atom perm         eq. (4)
  PDOS mode 3 (atom, lm)   D^l(R) matrices   **
  POPTC codes 1, 2 (type)  nothing extra      * ***
  POPTC codes 3, 4 (atom)  atom perm twice   eq. (5) ***
  ────────────────────────────────────────────────────

*Mode 0 sums projections over all atoms of the same
type. Every operation carries each atom onto an atom of
the same type, so the set being summed maps onto itself
and the type-level sum is invariant -- no correction
needed. Note that this closure is enforced at startup by
`buildAtomPerm`, not inferred from a type being a
symmetry orbit; in an amorphous cell or a defect
supercell it is not one. See section 2.3.

**Mode 3 resolves individual Cartesian Gaussian
components (px, py, pz separately). Under rotation these
mix via D^l(R), so atom permutation alone does not
suffice. Correct unfolding requires the full
representation matrices for each l-shell. This is
deferred -- mode 3 is rarely used in practice.

***The partial optical properties (POPTC) decompose a
momentum matrix element between a *pair* of groups, so
each row above carries over from its PDOS analogue with
one change and one caveat.

The change: an operation acts on both group indices at
once. The pair matrix is conjugated by the permutation
rather than re-indexed along one axis,

    M(a,b) at k_full = M(invAtomPerm(R,a),
                         invAtomPerm(R,b)) at k_IBZ

which is the two-atom invariance (5) already used for
bond order, applied to a different quantity. No new table
is needed; invAtomPerm is simply used twice.

Which codes need it follows from the grouping alone, and the
numbering is arranged so that it can be read off the code
number. Section 11.3 orders the codes with grouping as the
major key: codes 1 and 2 group by TYPE, so the type-level
sum argument (*) covers both and neither needs a correction;
codes 3 and 4 group by ATOM and need the conjugation. The
test is a threshold, `detailCodePOPTC >= 3`, not a set of
cases.

The resolution axis does not enter, because both offered
resolutions -- whole group, and QN_nl summed over its m
components -- are complete-shell sums, which is exactly the
condition equation (4) needs. An nlm resolution would break
that and require D^l(R), which is one of the two reasons
section 11.2 gives for not offering it. The consequence is
worth stating plainly: **no offered POPTC decomposition
depends on the deferred D^l(R) matrices.**

The caveat, and it limits what codes 3 and 4 can claim: the
momentum operator is a vector, so an operation both
relabels the atoms and mixes the Cartesian components,
P_i(Rk) = sum_j R_ij P_j(k). The atom permutation handles
the first and not the second. The isotropic column that
`printSpectrumPOPTC` writes is the sum of the three
components divided by three -- a trace, invariant under
the rotation -- so for that column the atom permutation
is sufficient and the result is correct. The separate x,
y and z columns need the rotation as well and remain
unverified until it is added. This is the same defect
that affects the per-axis columns of the TOTAL spectra,
independently of any decomposition, so it is one fix for
both rather than something peculiar to POPTC.

Do not attempt to verify any of this with the identity
that the partials sum to the total. That identity holds
under ANY permutation of the two indices, because
permuting summands does not change their sum, and it is
therefore exactly blind to a missing or wrong unfolding.
A passing sum rule proves nothing here. Verify instead by
running a structure whose symmetry-equivalent atoms are
inequivalently oriented on a full mesh and on a reduced
mesh, and requiring the two to agree per atom.

One cost note, because the obvious implementation is
needlessly expensive. The star sum is a fixed linear map
on the pair matrix and does not depend on energy, and
broadening is linear. Symmetrize the pair matrix once per
k-point per transition, before broadening, and leave the
weighted accumulation over IBZ points as it stands.
Placing the star loop inside the energy loop instead
would multiply the innermost work -- a partials by
partials by three slab per transition per energy point,
with the partial count taken from the table in section
11.3 -- by the IBZ reduction factor of 4 to 48, for the
same answer.

**This correction belongs to the Gaussian integration
pathway.** Everything above assumes the spectrum is
accumulated by visiting irreducible k-points and weighting
them, which is what makes a star average necessary in the
first place. Section 12 adds a tetrahedron pathway that
visits full-mesh corners directly and applies the operation
once per corner as it fetches each quantity. On that
pathway the star average is not performed at all -- applying
both would count the symmetry twice. Section 12.6 gives the
argument. Both pathways are correct under reduction; they
arrive there differently.

**Resolution of D2.** The open question asked whether
replacing electronPopulation with electronPopulation_LAT
covers bond order accumulation correctly. The answer is
no. The occupation weight from electronPopulation_LAT is
correct (it properly sums tetrahedron contributions for
each IBZ k-point), but the Mulliken projection is
computed only at the IBZ representative. Multiplying a
correct weight by a non-permuted projection distributes
charge incorrectly among symmetry-equivalent atoms.

The fix has two parts that work together:

  (a) electronPopulation_LAT provides the correct
      occupation weight per (band, kpoint, spin).
  (b) The accumulation loop distributes each IBZ
      k-point's contribution across atom pairs using
      the atom permutation table (section 2.4).

Together, (a) and (b) give correct per-atom Q* and per-
pair bond order. Either alone is insufficient. Note that
total charge summed over all atoms IS correct with (a)
alone -- the error is only in the per-atom distribution.

### 2.6 Relation to LAT and Pragmatic Options

Both the LAT and Gaussian integration paths share the same
IBZ symmetry issue. LAT does not bypass it -- eigenvectors
still come only from IBZ k-points regardless of how the
occupation weights are computed. The distinction between
the two paths is purely in the weight calculation, not in
how projections must be unfolded.

**LAT-specific note on PDOS.** For LAT PDOS (section
1.4), the tetrahedron integration needs Mulliken
projections at all four corners of each tetrahedron
simultaneously. The corners are full-mesh k-point indices.
If we only diagonalize at IBZ k-points, each full-mesh
corner's projection must be "unfolded" from its IBZ
representative via atom permutation. Concretely, if
full-mesh corner k_f maps to IBZ point k_i via operation
R (stored in fullKPToIBZOpMap). Because R maps k_IBZ
to k_f (forward direction: R(k_IBZ) = k_f), the
inverse R^{-1} maps atoms at k_f back to those at
k_IBZ:

  p_{atom A, l-shell}(k_f, n) =
      p_{atom R^{-1}(A), l-shell}(k_i, n)

This is equation (4) applied to corner unfolding.

**Decided approach (Option A):** Use IBZ for SCF
diagonalization, unfold eigenvalues (and eventually
eigenvectors) to the full BZ for post-processing. The SCF
benefits from fewer diagonalizations, while tetrahedra
reference the full mesh for integration.

**Workflow scenarios:**

Imago reads separate kpoint files for SCF (`fort.15` =
`kp-scf.dat`) and PSCF (`fort.16` = `kp-pscf.dat`). Each
kpoint set goes through `readKPoints` + `initializeKPoints`
independently. The SCF and PSCF meshes can differ in
density, style code, and integration code.

Supported combinations involving LAT:
1. SCF with IBZ → DOS/bond with LAT (within SCF phase,
   same kpoints): The SCF diagonalizes at IBZ points. When
   `doDOS_SCF=1` and `kPointIntgCode=1`, the DOS routine
   unfolds eigenvalues to the full mesh via `fullKPToIBZKPMap`
   and uses tetrahedra for integration.
2. SCF with IBZ → PSCF with LAT (different, typically
   denser mesh): The PSCF reads its own kpoint file, builds
   its own mesh, IBZ reduces it, builds its own tetrahedra
   and `fullKPToIBZKPMap`. The PSCF diagonalizes at its IBZ
   points, then LAT DOS unfolds to its full mesh.
3. SCF with IBZ → PSCF with Gaussian (standard current
   behavior): No tetrahedra needed. IBZ kpoints and weights
   used directly.

The `fullKPToIBZKPMap`, `tetrahedra`, `numTetrahedra`, and
`tetraVol` are per-kpoint-set data stored in `O_KPoints`.
They are rebuilt each time `initializeKPoints` runs (once
for SCF, once for PSCF). When `kPointIntgCode == 0`
(Gaussian), they are not allocated.
`electronPopulation_LAT` lives in `O_Populate` alongside
its sibling `electronPopulation`; tetrahedra data is
passed in from O_KPoints as arguments.

**Implementation strategy:**

- The IBZ folding in `initializeKPointMesh` saves the
  full-to-IBZ mapping as
  `fullKPToIBZKPMap(numFullMeshKP)`. For each full-mesh
  index i, `fullKPToIBZKPMap(i)` gives the IBZ kpoint
  index whose eigenvalues are identical.
- `fullKPToIBZOpMap(numFullMeshKP)` (new): for each
  full-mesh index i, the index of the point group
  operation R such that R(k_IBZ) = k_full(i). The
  folding loop applies each operation to the IBZ
  representative and checks for matches among full-mesh
  k-points; the matching operation is stored. For an
  IBZ k-point itself, the identity operation is stored.
  Saved alongside `fullKPToIBZKPMap` during IBZ folding
  in `initializeKPointMesh`.
- `atomPerm(numPointOps, numAtomSites)` (new): for each
  point-group operation and atom, the index of the image
  atom. Built once during `initializeKPoints` from the
  point-group operations and atomic positions.
- `generateTetrahedra` uses `numAxialKPoints` to build
  tetrahedra referencing full-mesh indices (1 to
  `numFullMeshKP`). Called from `initializeKPoints`
  after the mesh is constructed.
- `tetraVol = 1 / numTetrahedra`, computed in
  `initializeKPoints` after tetrahedra are generated.
- For TDOS, eigenvalue lookup at full-mesh corner k is:
    `eigenValues(band, fullKPToIBZKPMap(k), spin)`
- For PDOS, projection at full-mesh corner k for an
  l-shell channel on atom A is:
    `p(R^{-1}(A), l, band, fullKPToIBZKPMap(k))`
  where R = operation(fullKPToIBZOpMap(k)) maps the
  IBZ representative to k (forward direction). See
  section 2.3 equation (4).
- **Style code 0 warning (resolved D3):** When
  `kPointStyleCode == 0` (explicit k-point list), Imago
  does not build the full mesh internally and therefore
  cannot construct `fullKPToIBZKPMap`, `fullKPToIBZOpMap`,
  or `atomPerm`. Emit a prominent warning at initialization
  that decomposition properties (effective charge, bond
  order, partial DOS, partial optical properties) will not
  be correct unless the user has taken extreme care to
  provide a symmetric k-point mesh.
  For style codes 1 and 2, Imago builds the full mesh
  and all symmetry maps internally, so the atom permutation
  fix works for both Gaussian and LAT integration paths.
  makeinput.py no longer produces style code 0 files;
  mesh mode (`-kp`) now writes style code 1.

**SYBD and MTOP paths bypass atomPerm.**  Symmetric band
structure (`-sybd`, `-scfsybd`) replaces the loaded k-point
set with a 1-D path between user-specified high-symmetry
vertices.  On that path every k-point is its own end product
-- band-structure output is per-k-point eigenvalues, and the
planned partial decomposition (future work) is a direct
per-atom projection at the very k-point being plotted, with
no star to unfold.  Modern-theory-of-polarization (`-mtop`,
`-scfmtop`) likewise replaces the loaded set: it builds its
own FULL, unreduced mesh from the `MTOP_INPUT_DATA` counts,
because the Berry phase is accumulated along strings of
k-points that must all be present -- there is no IBZ, and no
star to unfold.  In neither case are there shell-summed
quantities for atomPerm to reconstruct, so the table is not
needed.

This matters in practice because the SYBD branches of
`initializeKPoints` call `makePathKPoints`, and the MTOP
branches call `initializeKPointMesh(0)` on the MTOP counts,
and BOTH skip all of the point-ops setup that the style-code
0/1/2 branches do (`numPointOps` assignment, the point-op
array allocations, `computeRealPointOps`,
`computeAxisClasses`).  `abcRealPointOps` and
`abcRealFracTrans` therefore stay unallocated, as will
`xyzRealPointOps` when section 13.4 adds it, since it is
built on the same branches.
Consequently, the calls to `buildAtomPerm` and
`buildInvAtomPerm` in `setupSCF` (SCF path) and `intgPSCF`
(PSCF path) are guarded with `if ((doSYBD_SCF /= 1) .and.
(doMTOP_SCF /= 1))` and `if ((doSYBD_PSCF /= 1) .and.
(doMTOP_PSCF /= 1))` respectively.  For the same reason the
`RESOLVED_KP_*` records of section 3.9 / PSEUDOCODE 4d.5 are
written only when a style-code 1 or 2 branch actually built
and resolved the mesh; the SYBD and MTOP branches emit
none, exactly as style code 0 emits none, because the axis
classes those records report were never computed there.

**The HDF5 k-point group name is built in ONE place.**  The
SCF and PSCF HDF5 files each keep their k-point-dependent data
under a group whose 17-character name says which k-point set
produced it, so a re-run on a different set does not silently
read another set's matrices.  The name has three forms, one per
branch of `initializeKPoints`: a mesh gives
`nnnnn_nnnnn_nnnnn` (the three axial counts); an MTOP run gives
`nnnn_nnnn_nnnn_MP` (the MTOP counts, tagged); a band-structure
path gives `nnnn_` (the number of path k-points) followed by
the high-symmetry-point letters in path order, cut off at the
17th character.  Because the letters are appended one at a
time, they are placed by substring assignment; a formatted
internal write that names the destination among its own items
is not legal Fortran and overflows the record on the first
append.  Both `initHDF5_SCF` and `initHDF5_PSCF` obtain the
name from one O_KPoints routine, `kPointGroupName`, passing
their own SYBD/MTOP flags; the inputs it reads (`numPathKP`,
`numPaths`, `numHighSymKP`, `highSymKPChar`, `numAxialKPoints`)
are all loaded by `parseInput` (SYBD and MTOP control data are
read unconditionally) and, for the axial counts, set by
`initializeKPoints`, both of which run before either HDF5
initializer on their respective passes.  Nothing else -- no
script, no other Fortran -- reads a group name back by format,
so the two files share the form and cannot drift apart.

**Within a k-point group, a per-spin dataset carries the spin
in its name.**  The eigenvector datasets, and the post-SCF
Hamiltonian datasets, hold one matrix per k-point AND per spin;
their handle arrays are sized `(numKPoints, spin)`.  The
eigenvector modules name them by both indices
(`fmt="(i7.7,i7.7)"`), so spin one and spin two are distinct
links.  The post-SCF Hamiltonian create and open loops did not:
they named the dataset by the k-point alone inside a
`do j = 1, spin` loop, so the second spin's `h5dcreate_f`
collided with the first ("name already exists") and no
spin-polarized post-SCF run could pass the HDF5 initializer
(campaigns/debug.md BUG-029).  The rule is the eigenvector modules':
a dataset whose handle is indexed by spin is named by k-point
and spin.  The readers reach these datasets through the handle
array, never by re-formatting the name, so create and open are
the only two places the name is built and the only two that had
to agree.

The downstream consumers of `atomPerm` and `invAtomPerm`
are `computeBond` (effective charge / bond order star
distribution) and the LAT PDOS channel-permutation step
in `dos.F90`.  Both are themselves gated by their own
`doBond_*` / `doDOS_*` flags, so a pure `-sybd`, `-scfsybd`,
`-mtop` or `-scfmtop` run with no decomposition flag never
reaches them.  Combining those with `-bond` or `-dos` is not
physically meaningful (you cannot integrate Q* or PDOS
over a 1-D path) and is left as an unguarded combination
for now -- if it occurs, those consumers will trip on the
unallocated `atomPerm` and fail loudly rather than emit
silent wrong answers.  Adding an explicit early refusal
for that combination is a worthwhile follow-up.

Note: `kPointWeight` is irrelevant for LAT integration --
the DOS contribution is determined entirely by the
analytic formula over each tetrahedron. The weight array
still matters for SCF electron counting (charge density
integration).


### 2.7 Conv-abc On-Disk Symmetry Operations with Cell-Mode Flag

`buildAtomPerm` (PSEUDOCODE 4) consumes point group
operations to permute atoms across the star of each IBZ
k-point.  The operations must act on atom positions in
the basis of the lattice currently held in `O_Lattice`
-- otherwise the matrix-vector product mixes
inconsistent quantities and no image atom matches.  The
skeleton's `full` / `prim` flag controls which lattice
ends up in `O_Lattice`: the conventional cell in `full`
mode, a primitive reduction in `prim` mode.  This
subsection pins down the basis convention used to
thread operations from the space-group database through
the kp file and into the runtime so the result is
correct for both modes and for every cell type (cubic,
hexagonal, monoclinic, ...) the code supports.

**The basis-mismatch issue.** Operations in
`share/spaceDB/<sg>` are stored in the natural axes of
the conventional crystallographic setting: rotation
matrix entries act on conventional-cell-abc fractional
vectors and per-operation translation vectors are
conventional-cell fractions.  When `apply_space_group()`
reduces a centered conventional cell to its primitive
form, the in-memory lattice in `O_Lattice` is
overwritten and is no longer the cell those operations
were written for.  Using the operations as-is against
primitive-cell atom positions mixes bases and produces
wrong images.  The same mismatch arises in `full` mode
for non-orthogonal-conventional cells (hex, trigonal-
hex setting, monoclinic, triclinic), where the
conventional-abc operation matrix differs from the form
needed to act on the loaded cell even when the loaded
cell happens to coincide with the conventional one.

**Two flavors of invariance.**  Two on-disk forms each
solve the cell-choice (full vs prim) part of the
problem:

- *Cartesian xyz Bohr* is *cell-choice-invariant*: a
  single similarity transform on the producer side
  (`M_conv * R_conv_abc * M_conv^{-1}` for rotations,
  `M_conv * t_conv_abc` for translations) converts the
  spaceDB operation to a Cartesian form that no longer
  references any particular cell choice.  Numerical
  values still depend on the lattice parameter,
  however, since the translation scales with `a_conv`:
  diamond's `(0.25, 0.25, 0.25)` d-glide becomes
  `(1.685..., 1.685..., 1.685...) Bohr` on disk, and a
  different Fd-3m material at a different lattice
  parameter writes a different number.
- *Conventional-abc fractional* is *also* cell-choice-
  invariant -- the spaceDB entries are already in this
  form -- and additionally *lattice-parameter-
  invariant*: every Fd-3m crystal stores the same
  `(0.25, 0.25, 0.25)` for its d-glide regardless of
  `a_conv`.  The space-group geometry is factored
  cleanly out of the material-specific geometry.

This design uses the conventional-abc fractional form.
Both options produce identical physics; the conv-abc
form keeps the on-disk values readable (they trace
directly back to `share/spaceDB/<sg>`), lets the
producer emit spaceDB entries with no transform, and
pushes the entire basis change onto the consumer where
it can be specialized cleanly for the two cell modes.

**On-disk format.**  The kp file carries the spaceDB
operations as-is alongside two small metadata blocks:

- `CONV_LATTICE`: a 3x3 block giving the conventional
  cell in Bohr (one row per lattice vector, columns
  are xyz).  Required because the consumer no longer
  carries implicit knowledge of which cell the
  operations live in.
- `CELL_MODE`: a string flag, `full` or `prim`,
  matching the skeleton's choice.  It records what was
  asked for; the consumer forms its change of basis
  from the two lattices and does not read a path from
  the flag (see "The flag is a record" below).

The `POINT_OPS` matrices and per-operation translation
vectors are written exactly as they appear in
`share/spaceDB/<sg>` -- no producer-side similarity
transform.  `makeinput.py`'s only added responsibility
is emitting the `CONV_LATTICE` block from
`sc.full_cell_real_lattice`, the conventional-cell
snapshot taken inside `apply_space_group()` before the
primitive reduction may overwrite the in-memory
lattice, and writing the `CELL_MODE` flag straight
from the skeleton.

**Consumer-side math.**  At runtime, imago reads the
spaceDB operations into `convAbcPointOps` and
`convAbcFracTrans`.  Each `POINT_OPS` file row is read
into the matching array *row*, so `convAbcPointOps`
holds the standard crystallographic rotation `R`
acting as `r' = R*r` -- not its transpose.  Let `L`
(`= realVectors`) and `Lc` be the loaded and
conventional lattices with their vectors as *columns*.
The `CONV_LATTICE` block stores `Lc`'s vectors as
*rows*, so `Lc = transpose(convLattice)`.  A Cartesian
point `x` has loaded fractional coordinates
`L^{-1} x` and conventional fractional coordinates
`Lc^{-1} x`, so the change of basis carrying loaded
fractional to conventional fractional is

```
T = Lc^{-1} * L          (r_conv = T * r_loaded)
```

formed once before the per-operation loop.

`computeRealPointOps` conjugates each operation into
the loaded direct-space basis.  Direct-space
fractional coordinates are *covariant*, so an
operation acting as `r' = R*r` transforms by the
ordinary similarity

```
R_loaded = T^{-1} * R_conv * T
t_loaded = T^{-1} * t_conv
```

producing `abcRealPointOps` and `abcRealFracTrans` in
the basis of whichever cell `O_Lattice` holds -- which
is exactly the basis `buildAtomPerm` uses for atom
positions (themselves built as `L^{-1} x`, i.e. a dot
with the *columns* of `invRealVectors`).  The same
conjugation is applied in every cell mode.  When the
loaded cell is the conventional cell, `T` is the
identity and the result equals the on-disk arrays;
when it is a primitive reduction, `T` is the centering
matrix; when a supercell has been applied to either,
`T` carries the repeat counts as well.  The routine
does not ask which of these it has been given: `T` is
formed from the two lattices, and `CELL_MODE` is not
consulted.  No cell-shape, centering, or symmetry
assumption is built into the math.

**Supercells: an operation is kept only if the loaded
lattice has it.**  `apply_supercell()` runs after
`apply_space_group()`, so the loaded cell may be
`n1 x n2 x n3` copies of the conventional or primitive
cell, while `CONV_LATTICE` and the operations still
describe the one conventional cell.  A supercell made
of plain copies is the same crystal, so every
operation of the space group still maps the atoms onto
atoms.  That is not enough.  The k-point mesh belongs
to the reciprocal lattice of the *loaded* cell, and an
operation may be used to fold that mesh only if it
maps the loaded lattice onto itself.  Take a cubic
crystal doubled along `a` alone: the four-fold
rotation about `c` turns the doubled axis into an
undoubled one.  The bands of the supercell at a point
`k` are the bands of the crystal at `k` and at `k`
plus each reciprocal vector of the supercell; the
rotation carries those vectors off the supercell's
reciprocal lattice, so the bands at the rotated point
are a different set.  Folding by such an operation
would give two inequivalent points one weight.

The test is exact and needs no knowledge of the
supercell counts.  An operation maps the loaded
lattice onto itself if and only if `R_loaded` is a
matrix of whole numbers:

```
keep operation i   iff   every entry of
                         T^{-1} * R_conv(i) * T
                         is a whole number
```

(its determinant is then +/-1, because the determinant
of a rotation is unchanged by conjugation).  The kept
operations are closed under multiplication and
inversion, so they are a group: the part of the point
group that the supercell preserves.  A kept `R_loaded`
is stored as the whole numbers themselves, not as the
floating-point result that lay within tolerance of
them, so that everything downstream starts from exact
operations whatever the cell mode.  The translations
`T^{-1} * t_conv` need no test; for a supercell they
are the on-disk translations divided by the counts.

`numPointOps` becomes the number kept, and the kept
operations keep their order, so the identity stays
first.  The engine reports the two counts.  With equal
counts (`2 2 2` on a cubic cell) nothing is dropped.
The pure translations that a supercell gains (the
lattice vectors of the single cell) are not point
operations and are not added; without them the mesh is
reduced a little less than it could be, never wrongly.

**What still guards against a wrong cell.**  Dropping
must not hide a cell that lacks the symmetry its space
group claims.  It does not, because such a cell fails
a different test.  Where no supercell is applied, `T`
is the identity or a centering matrix, and `R_loaded`
is then a matrix of whole numbers for *any* cell
lengths and angles, so nothing is dropped and the
operation goes on to `computeXyzPointOps`, whose
orthogonality check (DESIGN 13.4) stops the run if the
operation is not a rigid motion of the loaded cell.
`buildAtomPerm` still stops when a kept operation
leaves an atom without an image.  The count of dropped
operations is therefore non-zero only for a supercell
with unequal counts, or for a `CONV_LATTICE` that does
not belong to the loaded cell, and the report makes
either visible.

**Mirrored supercells carry the identity alone.**  The
optional mirror flags of the skeleton's `supercell`
line reflect alternate copies, which makes a different
crystal from the one the space group describes.  Its
symmetry is not derived.  When any axis is both
repeated and mirrored, `makeinput.py` writes one
operation, the identity, into the k-point files.

**The flag is a record.**  `CELL_MODE` stays in the
k-point file as a statement of what the skeleton asked
for.  Nothing in the engine or in the producer selects
a path from it.

`computeRecipPointOps` then builds the reciprocal-
space twin.  k-point (reciprocal) fractional
coordinates are *contravariant*, the dual of the
covariant direct coordinates, so the reciprocal
representation of an operation is the **inverse
transpose** of the direct one:

```
R_recip = (R_loaded)^{-T}
```

It is computed directly from `abcRealPointOps` (so
`computeRealPointOps` runs first), and needs no lattice
matrices of its own.  kpoint folding via
`abcRecipPointOps` and atom permutation via
`abcRealPointOps` thus descend from a single source of
operations and a single change-of-basis step `T`.  No
full/prim branching exists anywhere.

**Generality.**  `R_loaded` and `R_recip` come out as
integer matrices with determinant +/-1 that close the
point group -- the defining property of valid lattice
automorphisms -- for every cell type imago describes
(verified numerically for cubic, hexagonal, and
trigonal cells).  The earlier `C = M_loaded^{-1} *
M_conv = invRealVectors^T * M_conv` form is **not**
this `T`: it transposes the cell matrix incorrectly
and was correct only for cubic-like cells, whose abc
rotations are signed permutation matrices for which
the transpose error and the inverse-transpose
distinction both vanish.  The reciprocal side
compounded the problem by reusing `C` *and* assuming
the direct and reciprocal reps were identical.

**Diagnostic history.**  The bug surfaced when a
kaleidoscope SLURM flight ran graphite (SG 186,
hexagonal) and silica (SG 152, trigonal) alongside
silicon and diamond (cubic).  The cubic cells
converged; both 120-degree cells stopped at
`buildAtomPerm: no atom match found`.  For silica,
operation 2 (the 3-fold screw) sent Si site 1 at
`(0.465, 0, 1/3)` to `(0.633, 0.537, 2/3)` -- a
vacancy -- when the true image is the existing atom at
`(0, 0.465, 2/3)`.  Reproducing the reported value to
1e-9 pinned down two compounding transpose errors that
cancel only for cubic: the atom Cartesian-to-
fractional conversion dotted the *row* of
`invRealVectors` instead of the column, and the
rotation was applied as `R^T` because the operations
were stored column-major.  The fix un-flips the op
storage, replaces `C` with the correct `T` conjugation
(real) and its inverse transpose (reciprocal), and
dots the `invRealVectors` column in `buildAtomPerm`.
Validation: `R_loaded`/`R_recip` integer + group-
closed for all four structures, the atom permutation
closes for every operation and atom, and all four runs
converge through `buildAtomPerm` and the SCF.

**Input-precision gate.**  The conjugation is now exact,
but a *second*, independent precision hazard remains: a
fractional coordinate written as a short truncation of
a repeating decimal (e.g. `0.66667` for 2/3) is not
symmetry-exact, so a rotation maps it ~1e-5 off its true
image -- right at `buildAtomPerm`'s match tolerance.
This is an input-quality problem, not a math problem, so
it is caught at the source: `StructureControl.
_check_repeating_fraction` (called from `read_imago_skl`)
rejects any fractional coordinate that matches a third
or sixth (1/3, 2/3, 1/6, 5/6 -- the only non-terminating
decimals reachable by crystallographic 3- and 6-fold
axes) to fewer than 8 decimal places, naming the atom
and the suspected fraction.  Only thirds and sixths are
checked; denominators with no crystallographic basis
(7, 9, 11, ...) are excluded so a general-position
coordinate near, say, 2/9 is never falsely rejected.

### 2.8 The Eigenvector Slab Contract of the Analysis Readers

Every eigenvector consumer after the solve -- the density
(`valeCharge.F90`), the DOS, bond order, optical, dipole,
field and mtop programs -- gets one k-point's eigenvectors
through two readers, `readDataSCF(h, i, numStates,
matrixCode)` and `readDataPSCF(...)` in `secularEqn.F90`,
which also read the integral matrices the consumer names by
`matrixCode`. The readers write the eigenvectors of spin `h`
into `valeVale(:, :numStates, h)` (Gamma build:
`valeValeGamma`). That slab index was chosen for the array
they were first written against, `secularEqnSCF`'s
`valeVale(valeDim, valeDim, spin)`, and for the consumers
that hold both spins at once and index them by spin
(`valeCharge`, `dimo`, `field`, `mtop`, which allocate
`spin` slabs).

The consumers that run the spins ONE AT A TIME -- the DOS
(both integration paths), the bond order (two- and
three-centre) and the optical properties -- need only one
slab and allocate one on the post-SCF path, then read slab 1
for every spin. The readers still write slab `h`. For spin
one the two agree; for spin two they do not, and the
disagreement takes two forms (campaigns/debug.md BUG-028):

- POST-SCF PATH: the solver freed its array; the consumer's
  one-slab array receives an out-of-bounds write for spin
  two. Undetected in a release build.
- SCF PATH: the solver's `spin`-slab array is still alive
  when the analysis runs, so the write lands in slab 2 and
  the consumer projects slab 1 -- the spin-one vectors left
  by its first pass -- against the spin-two eigenvalues.
  Silent, and invisible on any non-magnetic deck, where the
  two spins' eigenvectors coincide.

**The contract (DECIDED 2026-08-26).** The destination slab
is the CALLER's to name, because only the caller knows the
shape of the array it allocated. The readers take an
explicit destination-slab argument; a consumer that holds
one slab passes 1, a consumer that holds one slab per spin
passes `h`. The argument is optional and defaults to `h`, so
the correct consumers and the solver's own use are untouched
and the one-slab consumers change exactly where they were
wrong. No consumer's memory changes. This is preferred over
the alternative -- the one-slab consumers allocating `spin`
slabs and reading slab `h` -- which would double their
eigenvector memory on every spin-polarized post-SCF run for
a slab they never use, and would leave the contract implicit
in an allocation statement rather than stated at the call.

**Why the tests can be sharp without a physics reference.**
The localization index of a state (`fort.80` spin one,
`fort.81` spin two) is a function of the eigenvectors alone,
not of the eigenvalues. Under the SCF-path defect spin two's
index is computed from spin one's vectors, so on a MAGNETIC
deck the two files are identical column for column, which
cannot be right when the spin densities differ; after the
fix they differ. The post-SCF defect is a bounds violation,
which the `IMAGO_CHECKS` build reports by line. Spin one's
outputs are untouched by the fix and must be bit-identical
before and after; a non-magnetic spin-polarized deck must be
unchanged in every output. PSEUDOCODE 33 carries the fix and
those checks. DESIGN 9.10's recast of the projection sits on
the corrected reader.

### 2.9 The Localization Index Is Gauge-Dependent for
### Degenerate States

The localization index is eigenvector-dependent in a second,
subtler way than the IBZ concern above, and it is worth
stating so a reader is not alarmed by it. `L_j = sum over mu
of P(mu,j)^2` is a sum of SQUARES of the Mulliken projection.
For a non-degenerate state the eigenvector is fixed up to an
overall phase, which cancels in the square, so `L_j` is
well-defined. For a DEGENERATE state -- several states at one
energy -- any unitary mixing of the degenerate eigenvectors
is an equally valid eigenbasis, and it redistributes `P(mu,j)`
among those states while leaving their SUM unchanged. So a sum
over the degenerate set (and the total DOS) is
gauge-invariant, but the PER-STATE `L_j` is gauge-DEPENDENT:
it depends on which degenerate eigenbasis the solver happened
to return.

This is not a defect and not specific to any build. It
surfaced as a measurement caution during the DOS recast
(dev/campaigns/performance.md, "The density-of-states recast"): on cubic
KNbO3 the per-state localization index differed by 31 % of
peak between two runs on DIFFERENT NODES, while the total DOS
and the SCF energy were bit-identical. The gauge control (job
16839298) proved the cause: two nodes' eigensolvers pick
different degenerate eigenbases in KNbO3's cubic subspaces --
same eigenvalues, a different gauge -- and the gauge-dependent
index differs accordingly. Within one node the SCF is
deterministic and every comparison, including the recast
against the pre-recast build, is bit-identical. So the recast
is exact; the 31 % is a property of the observable, shared by
every version of the code and by the serial and parallel paths
alike -- it is the same eigenvector gauge freedom DESIGN 9.6
names for the solve.

**The refinement, when it is wanted.** A localization index
AVERAGED over each degenerate set would be gauge-invariant, and
so reproducible across machines, at the cost of grouping states
by energy within a tolerance (the same near-degeneracy grouping
the tetrahedron and k-point-climb code already face). It is a
genuine improvement only for someone comparing PER-STATE
localization across machines on a symmetric system; for the
common reading -- how localized are the states at a given
energy -- the degenerate-set sum is already the right quantity
and is already reproducible. So this is recorded as future work
(TODO), not a fix: nothing is wrong, and the per-state index is
exactly correct wherever the state is non-degenerate. Until
then the caveat is the one in campaigns/performance.md: compare
gauge-dependent outputs within a node, and read localization
per energy level rather than per individual degenerate state.

---

