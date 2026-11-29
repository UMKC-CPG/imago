## 3. K-Point Mesh: Density Input, Selection, and Reduction

### 3.1 Motivation

The existing workflow requires the user to specify explicit
axial k-point counts (e.g. `-kp 4 4 4`). This forces the user
to know the lattice geometry in advance and manually choose
counts that give adequate sampling density. A density-based
option (`-kpd D`) lets the user specify a single number -- the
minimum k-point volume density (kpoints per unit reciprocal-
space volume, Bohr^-3) -- and the program determines the per-
axis counts automatically. The total kpoint count is at least
`D * recipCellVolume`, distributed as uniformly as possible
across the three axes. This gives users a geometry-independent
knob: the same density value produces the same sampling
quality regardless of cell size.

This mechanism already exists in `imago` (`kPointStyleCode=2`,
`computeAxialKPoints`). The goal here is to expose it through
`makeinput.py` so that the normal user workflow supports it.

### 3.2 Pipeline When Using Density Mode

When the user passes `-kpd`, `-scfkpd`, or `-pscfkpd`:

1. `makeinput.py` extracts the point group operations from
   the space group database -- through the shared
   `symmetry.read_conv_abc_point_ops` reader (ARCHITECTURE
   2, 7), the single parser both the kp writer and the
   initial-potential producer read that file through -- and
   writes kpoint files (`kp-scf.dat` and/or `kp-pscf.dat`)
   directly, bypassing the `makeKPoints` executable.
2. Each file uses `kPointStyleCode=2` and contains:
   - `KPOINT_STYLE_CODE` = 2
   - `KPOINT_INTG_CODE` = 0 (default; histogram)
   - `MIN_KP_LINE_DENSITY` = the user's volume density
     (label is historical; the value is a volume density)
   - `KP_SHIFT_A_B_C` = the shift REQUEST -- the user's
     explicit shift, or an AUTO sentinel that imago
     resolves once the resolved counts are known (3.9).
     makeinput no longer selects a shift by crystal
     system, because the choice depends on the counts'
     parity, and in density mode the counts are resolved
     inside imago
   - `NUM_POINT_OPS` = number of point group operations
   - `POINT_OPS` = the 3x3 rotation matrices (abc coords)
3. At runtime, `imago` reads this file in `readKPoints`
   (including the point group operations and the shift
   request), then in `initializeKPoints`:
   - forms the reciprocal point operations and their axis
     classes (3.8), then the symmetry-compatible axial
     counts from the density (3.7)
   - resolves the shift: an AUTO request is selected from
     the counts and operations (3.9); an explicit request
     is honored, with any single-point axis zeroed (3.6)
   - builds the full Monkhorst-Pack mesh (3.9), then
     either folds it to the IBZ with reciprocal-lattice-
     periodic matching (3.10) or keeps the full mesh for
     tetrahedron integration
   - `convertKPointsToXYZ` — transform to Cartesian

### 3.3 Interaction with Existing Options

- `-kpd D` sets both SCF and PSCF density to D.
- `-scfkpd D` sets only the SCF density.
- `-pscfkpd D` sets only the PSCF density.
- Density mode is all-or-nothing: if any density option is
  given, both SCF and PSCF use density mode. An unset group
  defaults to a density of 1 (equivalent to a single
  k-point per axis). Explicit-mesh options (`-kp`, `-scfkp`,
  `-pscfkp`) are mutually exclusive with density options;
  if both are given, density wins and a warning is printed.
- `-kpshift` applies to both pipelines.
- `-printbz` is skipped when density mode is active. A note
  is printed informing the user that BZ visualization only
  works with an explicit k-point mesh.

### 3.4 File Format for Style Code 2

The file written by `makeinput.py` must match what `readKPoints`
in `kpoints.f90` expects. Specifically:

```
KPOINT_STYLE_CODE
2
KPOINT_INTG_CODE
0
MIN_KP_LINE_DENSITY
<density_value>
KP_SHIFT_A_B_C
<shift_a> <shift_b> <shift_c>
NUM_POINT_OPS
<n>
POINT_OPS
<3x3 matrix for op 1, one row per line>

<3x3 matrix for op 2, one row per line>
...
```

The point group operations are the rotational parts of the
space group symmetry operations with translations stripped.
They are given in fractional (abc) coordinates. Blank lines
between operations are optional (for readability) and are
skipped by the Fortran reader.

`<shift_a> <shift_b> <shift_c>` is the shift request. It is
either three explicit fractional offsets, or the AUTO
sentinel `-1 -1 -1`, which directs imago to select the shift
per 3.9 once the counts are resolved. A whole-Gamma request
is written as the explicit `0 0 0` (3.6), not the sentinel:
Gamma is a fully resolved single point at the origin, not an
auto-selection.

### 3.5 Impact on Memory Estimation and Summary

When using density mode, the exact number of k-points and the
axial mesh dimensions are not known at `makeinput` time (they
depend on the reciprocal lattice geometry, which is computed
inside `imago`). Two consequences:

- **Memory estimation:** Skipped entirely in density mode.
  To be revisited in the future.
- **Summary output:** The k-point count and mesh dimensions
  cannot be printed. The summary should indicate that
  density mode is active and print the density value instead
  of the count and mesh array.

### 3.6 Gamma-Point Requests and the Single-K-Point Shift Rule

A k-point shift is meaningful only on an axis sampled by more
than one k-point. On an axis with a single point, the "shift"
becomes that lone point's absolute coordinate, so a nonzero
shift silently moves the sample off the origin (Gamma). The
rule is therefore:

**A shift is applied only when more than one k-point is used.
The Gamma point -- a single k-point at the origin (0,0,0) with
no shift -- is requested with an explicit `0` sentinel, not
inferred from a `1 1 1` mesh.**

The sentinels, per group (SCF / post-SCF), are:

- Mesh mode: `-kp 0 0 0`, `-scfkp 0 0 0`, `-pscfkp 0 0 0`.
- Density mode: `-kpd 0`, `-scfkpd 0`, `-pscfkpd 0`.

Any of these marks that group as Gamma. A Gamma group is
written *canonically* -- always a single 1x1x1 style-code-1
mesh with shift `0 0 0`, regardless of which flag requested it
-- so there is exactly one on-disk representation of Gamma.
`imago.py`'s `check_gamma_kp` recognizes that form (1x1x1
mesh, zero shift) and selects the gamma-specialized real
executable `imagoG`, whose integral matrices are real (faster,
roughly half the memory). No change to `check_gamma_kp` is
needed: its existing style-code-1 detection already covers the
canonical Gamma file.

Two job families override that selection, and `init_exes` is
the ONE place the executable is decided.  A symmetric band
structure (`-sybd`, `-scfsybd`) and a modern-theory-of-
polarization run (`-mtop`, `-scfmtop`) always run on the
general executable `imago`, whatever the k-point files say,
because both replace the loaded k-point set inside imago
(section 2.6): the band path and the polarization strings
are sets of general k-points that only the complex arithmetic
can evaluate, and the polarization routine itself exists only
in the multi-k build.  The MTOP mesh, moreover, is written by
makeinput from the post-SCF mesh request, so on a deck whose
post-SCF group is Gamma the `MTOP_INPUT_DATA` counts are the
`0 0 0` sentinel -- a mesh with no strings to walk.  `imago.py`
refuses `-mtop` and `-scfmtop` on such a deck with a message
saying to regenerate it with a post-SCF mesh, and imago itself
stops on any non-positive MTOP count, so a hand-edited input
fails loudly rather than dividing by zero.

By contrast, a `1 1 1` mesh is a *general* single-point request,
not the Gamma sentinel: it is written with whatever shift was
requested (the AUTO sentinel by default, or `-kpshift`), and it
runs on the general complex executable `imago`. Where that lone
point lands is decided by imago at run time under the single-
point rule above: the shift on a single-point axis is dropped,
so with the mesh convention of 3.9 the point sits at the origin.
The two requests thus sample the same k-point but differ in
routing and in what the file promises -- the `0` sentinel is
the only form that guarantees Gamma on disk and selects the
real-arithmetic executable. (There is no "shifted single
point": a shift is meaningful only where an axis carries more
than one point, and the origin-plus-shift reading of a lone
point is exactly what the single-point rule forbids.) The
no-option default is a `1 1 1` request, so prior behavior is
unchanged; only the explicit `0` sentinel is new. A density of
1.0 stays a genuine density request, distinct from the `0`
Gamma sentinel.

A zero mixed with positive mesh counts (e.g. `0 0 1`) is
rejected as a fatal typo for the all-zero sentinel.

The rule lives in `makeinput.reconcile` (per-group resolution
of `kp_gamma` and the display `kp_note`) and `_make_kp` (the
canonical Gamma write). It supersedes an earlier behavior in
which a `1 1 1` mesh was labeled `(Gamma)` while a nonzero
auto-shift was still written -- a mismatch that routed the job
to the complex executable despite the label.

### 3.7 Mesh Selection: What the Density-to-Mesh Map Must Do

Sections 3.1 through 3.6 describe how a requested volume density
travels from the command line to the `imago` reader. This
section specifies the step that happens next and inside the
Fortran: turning that one density number into three integer
axial counts `(n_a, n_b, n_c)` and a shift. The density is the
knob the user and the convergence ladder (7.7, 7.8) turn; this
map is what the knob drives.

**The density itself is a sound rung parameter.** The quantity
that sets sampling quality is the full uniform mesh, of size
`n_a * n_b * n_c`, before any symmetry reduction. That product
is monotone in the requested density -- a larger density asks
for and receives a finer mesh -- which is exactly the geometry-
independent guarantee 3.1 promises. The convergence ladder may
therefore keep indexing its rungs by density. What must be
fixed is not the knob but the map: the rule that chooses the
integer mesh *shape* for a given density.

**Two requirements define a good mesh shape, and they do not
conflict.**

1. *Isotropy.* The spacing between adjacent k-points along each
   reciprocal axis is `|b_i| / n_i`, where `|b_i|` is the
   reciprocal lattice vector length. A good mesh makes these
   three spacings as nearly equal as the integer counts allow,
   so the Brillouin zone is sampled evenly in every direction
   rather than finely along one axis and coarsely along
   another.

2. *Symmetry compatibility.* The mesh should be carried onto
   itself by every operation of the cell's point group (3.8).
   A mesh that is not symmetry-compatible samples the zone in a
   way the crystal's own symmetry says is redundant on one side
   and sparse on another, and it reduces poorly because rotated
   mesh points miss their partners.

These two pull in the same direction, not against each other,
because reciprocal axes that a symmetry operation exchanges
necessarily have equal length. Isotropy then already wants
their counts equal, which is precisely what symmetry
compatibility requires. The isotropy target and the symmetry
constraint agree on every cell.

**The selection this section mandates.** Given the target
volume density `D` and the reciprocal cell:

1. Compute the reciprocal axis lengths `|b_i|` and the point
   group's axis classes (3.8).
2. Compute the continuous isotropic counts. With a common
   spacing `h = (prod|b_i| / (recipCellVolume * D))^(1/3)`, the
   real per-axis count is `x_i = |b_i| / h`. Axes in one class
   have equal `|b_i|` and so equal `x_i`; assign the class a
   single shared real count.
3. Round each class's shared count to the nearest positive
   integer. This is the isotropic choice, and because it is
   applied per class the result is symmetry-compatible by
   construction.
4. If the resulting full-mesh product falls below the density
   floor `D * recipCellVolume`, raise counts a whole class at a
   time -- never a single axis within a multi-axis class --
   choosing at each step the class whose increment most improves
   uniformity, until the floor is met.

The floor semantics of 3.1 are unchanged: the delivered mesh is
still at least `D * recipCellVolume` points. What changes is
that every candidate mesh along the way respects the symmetry
classes and stays as isotropic as the integers permit.

Steps 2 and 3 -- turning a target spacing into a shared,
per-class, rounded integer mesh -- are the reusable core of this
map. The crystalline mesh climb's opening floor (3.12.4) applies
exactly that core to a *fixed* spacing (the one that puts a small
cap of points on the densest axis) rather than one derived from a
density, and it skips step 4's density-floor raise, so the two
paths distribute and round a spacing identically and differ only
in the spacing they start from.

### 3.8 Symmetry-Compatible Axial Counts

A uniform mesh with counts `(n_a, n_b, n_c)` and a shift `s`,
built as in 3.2, is invariant under a point group operation `M`
(written in the reciprocal abc basis) precisely when `M` maps
every mesh point onto another mesh point. Writing `D` for the
diagonal matrix `diag(n_a, n_b, n_c)`, the mesh points are the
lattice `D^{-1} (Z^3 + s)` inside the cell (3.9), and `M`
carries this lattice onto itself exactly when

    D M D^{-1}   is an integer matrix,

and, for the shifted mesh, additionally when

    (D M D^{-1} - I) s   is an integer vector.

The first condition constrains the counts; the second
constrains the shift (3.9). The counts condition has a simple
combinatorial reading. For the signed-permutation matrices that
make up crystallographic point groups in the abc basis, a
nonzero off-diagonal entry `M[i, j]` means operation `M` sends
axis `j` onto axis `i`. `D M D^{-1}` is then integral in that
entry only if `n_i / n_j` is an integer; since the group also
contains the inverse operation, `n_j / n_i` must be integral
too, which forces `n_i = n_j`. Hence:

**Axis-class rule.** Define two axes to be *coupled* when some
group operation has a nonzero entry connecting them
(`M[i, j] != 0` or `M[j, i] != 0`, `i != j`). Take the
transitive closure to get axis *classes*. A mesh is symmetry-
compatible if and only if all axes in the same class share one
count.

The classes follow the crystal family. A cubic group couples
all three axes into one class, so `n_a = n_b = n_c`. A
hexagonal or tetragonal group couples the two in-plane axes and
leaves the principal axis free: two classes, `n_a = n_b` with
`n_c` independent. An orthorhombic group couples nothing: three
free classes. A triclinic group likewise leaves all three free,
its only operations being the identity and inversion, which are
diagonal. This is why the selection in 3.7 assigns counts by
class: the class structure is exactly the set of equalities the
group imposes, and it is derived from the operations themselves
rather than from a hard-coded table of crystal systems, so it
is correct for every cell `imago` can describe.

### 3.9 Shift Selection

The uniform mesh of 3.2 is a Monkhorst-Pack mesh: a regular grid
over the reciprocal cell, folded to the irreducible zone by the
point group with equal base weights. Its shift `s` (the
`KP_SHIFT_A_B_C` value of 3.4) is the Monkhorst-Pack grid offset,
expressed in units of the grid spacing. In fractional reciprocal
abc coordinates the mesh on axis `i` with count `n_i` is

    k_i = (m + s_i) / n_i,    m = 0, 1, ..., n_i - 1

so the mesh is the lattice `D^{-1} (Z^3 + s)` taken inside the
cell (3.8). Points are compared modulo a reciprocal lattice
vector throughout (3.10), so any point may equally be quoted in
`[-1/2, 1/2)`; the formula above fixes only which set of points
is meant, and it is the same set the classic Monkhorst-Pack
prescription produces. The shift has exactly two principled
values per axis, and their meaning does not depend on whether
the count is even or odd:

- `s = 0` places a sample on the origin: a Gamma-centered mesh,
  for every count. A single point (`n = 1`) with `s = 0` IS the
  Gamma point.
- `s = 1/2` centers the samples between grid nodes, so Gamma is
  absent: the Monkhorst-Pack off-Gamma mesh, for every count.

That parity independence is the reason the formula carries no
`-1/2` offset. A grid written `(m + s)/n - 1/2` describes the
same two families of point sets, but with the labels swapped
for odd counts (`s = 0` would then miss Gamma whenever `n` is
odd, and a lone point would sit at the zone corner), and every
statement in this section and in 3.6 that reasons about "Gamma
present" versus "Gamma absent" would be silently false for odd
counts. The classic Monkhorst-Pack prescription itself,
`(2m - n + 1)/(2n)`, is exactly `(m + 1/2)/n - 1/2` -- the
offset form with the half-shift built in -- and the standalone
`makeKPoints` program (`src/makeKPoints`) still builds that
grid and then subtracts its own shift from it. That program is
no longer on the makeinput path, and its grid convention is
not this one: here the shift is measured from the origin, and
the classic MP grid is the `s = 1/2` member of the family.

An intermediate offset (a quarter of the spacing, say) is neither
of these and has no place here; it displaces the samples so that
the point group no longer carries the mesh onto itself. Two
considerations select between the two principled values.

**Invariance.** A shift preserves symmetry only when it satisfies
the second condition of 3.8, `(D M D^{-1} - I) s` integer for
every operation `M`. A shift that violates it moves the samples
so the group no longer maps the mesh onto itself, which both
biases the sampling and defeats the reduction. The origin
`s = 0` satisfies the condition for every point group, since the
origin is a fixed point of every operation -- so a Gamma-centered
mesh is symmetry-compatible for any cell whatsoever. The half-
shift is admissible only for some groups: a cubic group admits
the body-half `(1/2, 1/2, 1/2)`; a hexagonal group forbids the
in-plane half-shift and admits only `(0, 0, 0)` and
`(0, 0, 1/2)`. The invariant set is group-dependent and must be
computed from the operations, not assumed from the crystal
family name.

**Reduction and convergence quality.** Among the invariant
shifts, a half-shift on an axis with an even count generally
folds the mesh furthest and tends to converge faster, because it
centers the samples symmetrically in the zone interior and keeps
them off the zone-boundary planes where fewer operations act. The
effect on reduction is large: a cubic `4x4x4` mesh folds to 4
irreducible points under `(1/2, 1/2, 1/2)` but to 20 under a
quarter-spacing offset that breaks the mesh's inversion symmetry
-- five times the eigenvalue problems for identical sampling.

**The rule.** Default to the Gamma-centered mesh `s = 0`. Because
it is invariant under every point group, it is the universally
correct choice and the required one wherever no half-shift is
admissible (face-centered cubic, the in-plane axes of hexagonal
and trigonal cells, and the other cases where the half-shift
fails the invariance test). Where the point group does admit a
half-shift on an even-count axis -- a body-centered cubic or
simple cubic cell, the principal axis of a hexagonal cell -- use
it, for its faster convergence and deeper reduction. In all
cases an axis carrying a single k-point takes no shift, per the
single-point rule of 3.6, since a shift would move that lone
sample off Gamma.

This selection is made where the counts are known. In density
mode the counts are resolved inside imago (3.7), so the
automatic shift is resolved there too, after the counts and
before the mesh is built; makeinput records only the request
(3.2, 3.4). An explicit user shift is carried through
unchanged; imago honors it verbatim and only warns if it is
not invariant, since an override is the user's prerogative.

This is a Monkhorst-Pack mesh throughout. It is distinct from the
special-point method, which builds a small, individually placed,
unequally weighted set of k-points rather than offsetting a
uniform grid; that method is not what this pipeline implements,
and its point coordinates are not mesh offsets. The Gamma-
centered default also ties to 3.10: an even Gamma-centered mesh
places samples on the zone-boundary planes, which are reciprocal-
lattice-periodic partners, so the periodic comparison of 3.10 is
what lets that default reduce fully.

### 3.10 IBZ Reduction with Reciprocal-Lattice Periodicity

Folding the uniform mesh to the irreducible zone (the loop of
3.2's `initializeKPointMesh`) applies each operation to each
mesh point and merges the image onto whatever mesh point it
coincides with. The merge is exact and loses nothing: when a
rotated point lands on a partner, `epsilon(M k) = epsilon(k)`
holds identically because `M` is a true symmetry of the crystal,
so transferring the partner's weight to the representative
leaves the Brillouin-zone integral unchanged. Every mesh point
is assigned to exactly one representative and contributes its
weight once, so the weights still sum to the full value.

**The periodicity gap.** Reciprocal space is periodic: two
k-points that differ by a reciprocal lattice vector are the same
physical point. A rotated mesh point may equal a partner only
*after* translation by such a vector -- in abc coordinates, when
the fractional difference is an integer rather than zero. A
merge test that compares raw fractional differences against a
small threshold misses these wrapped coincidences and leaves the
two points unmerged. The reduction is still *correct* -- a
missed merge only means the irreducible set carries an extra
point whose weight is accounted for -- but it is *incomplete*,
producing a larger IBZ and more eigenvalue problems than
symmetry allows.

**The periodic comparison.** The mesh must be reduced with a
reciprocal-lattice-periodic match: two points coincide when
their fractional difference is integral to within the threshold.
The basis-independent form compares each component of the
difference against its nearest integer,

    delta_i - nint(delta_i)   negligible for i = a, b, c,

which needs no assumption about the coordinate interval and is
correct for orthogonal and non-orthogonal cells alike. This is
strictly a superset of the raw comparison: it finds every merge
the raw test finds, plus the wrapped ones. It can therefore only
shrink the irreducible set, never enlarge it, and never creates
a false merge, since an integer fractional difference is a true
reciprocal-lattice translation.

**When it matters.** For orthogonal cells (cubic, tetragonal,
orthorhombic) the abc-basis operations are signed permutations
that preserve each coordinate's magnitude, and a mesh shifted
into the half-open interval never has a rotated image escape it,
so the wrapped and raw comparisons coincide and the periodicity
check is a no-op. For non-orthogonal cells (hexagonal, trigonal,
triclinic, and centered monoclinic) the operations mix
components, rotated images routinely fall outside the interval,
and the periodic comparison is what recovers the full reduction.
A hexagonal `6x6x6` mesh, for instance, folds to 28 irreducible
points with the periodic test but only 40 without -- a 43 %
inflation carried silently into every downstream cost. Because
`imago` is intended for all cell types, including the
hexagonal and trigonal cells the space-group machinery already
supports (2.7), the periodic comparison is required, not
optional.

**Postconditions.** Whatever the cell, the completed reduction
must satisfy three invariants, which serve as checkable
correctness conditions:

- The star sizes (the number of full-mesh points folded onto
  each representative) sum to the full-mesh point count.
- Each star size divides the point group order, since a star is
  an orbit under the group.
- The irreducible weights sum to the full weight value
  (`weightSum`, 3.2).

### 3.11 Density-Indexed Ladder and Duplicate Rungs

The convergence ladder (7.7) requests a sequence of increasing
densities and reads back the resulting energies. Because 3.7
delivers a mesh that is a *step function* of density -- a
well-behaved map holds the same integer mesh over a range of
densities, then jumps to the next -- two adjacent rungs will
sometimes resolve to the identical mesh. This is expected and
correct behavior of a good map, not a fault: distinct density
requests that fall in the same step are genuinely the same
calculation.

The consequence for the acceptance rule (7.8) is that two rungs
can produce a byte-identical energy, giving an energy delta of
exactly zero. The two-sided flatness test must not read such a
zero as physical convergence, because it is an artifact of the
map, not evidence that the energy has stopped moving. The guard
belongs in 7.8 and is small: before applying the flatness test,
recognize when consecutive rungs resolved to the same mesh --
comparing the resolved k-point sets, which 8.2 already surfaces
as `kpoint_count` -- and collapse such duplicates so the test
only ever compares genuinely distinct calculations. With the
mesh map of 3.7 producing smoothly varying shapes, true
duplicates become the *only* source of zero deltas, so this
guard has nothing to catch but them.

This keeps the ladder indexed by density, as 3.1 intends, while
making its rungs trustworthy. It is deliberately less invasive
than re-indexing the ladder by resolved mesh: the density knob
and the `makeinput.py` pipeline of 3.2 are preserved, and only
the density-to-mesh map (3.7) and the duplicate guard (7.8)
change. The guard stays valid, but for the convergence *search*
itself, 3.12 revisits this choice: once 3.7 makes the mesh coarse
for high-symmetry cells, a fixed density grid cannot resolve
convergence, and the search climbs meshes directly.

### 3.12 Adaptive Mesh Climb for Convergence

Section 3.11 keeps the convergence search on a *fixed* grid of
requested densities. That works when the density-to-mesh map is
fine-grained, but 3.7 makes the map coarse for a high-symmetry
cell: a cubic group forces `m x m x m`, so a wide spread of
densities collapses onto a handful of meshes, and a fixed grid
cannot place enough *distinct* rungs to see the energy flatten.
A cubic cell whose grid tops out at `[5,5,5]` may still be moving
by more than a meV per atom there, with no finer mesh available
below the grid ceiling. This section replaces the fixed grid
with an adaptive climb through meshes, and in doing so answers
the ladder-axis question 3.11 set aside.

#### 3.12.1 Density is the currency, the mesh is the step

Two roles were conflated in the density ladder, and separating
them resolves the tension:

- **Density is the currency.** It is cell-size-independent and
  therefore comparable across materials (3.1), which is exactly
  what the historical guidance dataspace needs as its key: the
  predictor stores and returns a `kpoint_density` (7.2, 7.6), so
  a converged density learned from one material can seed another.
- **The mesh is the step.** It is what imago actually integrates
  over, it is discrete, and for a high-symmetry cell only a few
  exist. It is the natural unit for *searching* for convergence,
  because each distinct mesh is a genuinely different calculation
  and consecutive meshes differ by the least the symmetry allows.

So the producer **predicts and records in density, but searches
in mesh space**: a predicted density seeds a starting mesh, the
search climbs meshes until the energy is flat, and the converged
result is recorded back as the density that reaches that mesh.
Each half uses the unit it is good at.

**There is a third role, and neither of the two above fills it:
the order rungs are COMPARED in.** The two-sided test asks
whether a rung's energy sits between its neighbours', which
presumes each later rung is a *better sampling* than the one
before. Neither unit delivers that. Density is monotone in the
mesh and still fails to order the energies; the mesh is monotone
and fails too. Measured on fcc at the standard shift, the
irreducible point count -- what the calculation actually
evaluates -- swings by a factor of two to three between
consecutive rungs:

```
odd  n:  19  44  85 146 231 344 489 670
even n:   8  16  29  47  72 104 145 195 256
```

so `[20,20,20]` (256 points) is a step *backwards* from
`[19,19,19]` (670). Both schemes show it, Gaussian worse than
LAT, so it is a property of the mesh sequence and not of the
integration (TODO D21). The comparison order therefore wants the
irreducible count, which is neither the currency nor the step:
the count is not comparable across materials, so it cannot serve
as the predictor key, but it is what orders a single climb's
rungs by the information each actually adds. Reading the parity
split as an fcc quirk misses the general point -- a low-symmetry
cell has no parity, and bcc's counts are already monotone.

#### 3.12.2 The rung rule and the stride

The climb reuses machinery 3.7 already defines. Selecting axial
counts for a density is a loop that repeatedly increments the
axis class whose bump most evens the three reciprocal-axis
spacings (`spacingSpread`), stopping when it reaches the density
floor. A convergence climb is the *same* increment with a
different stop condition -- keep going until the energy is flat
rather than until a density is met. One rung to the next:

> Increment the axis class that minimizes `spacingSpread` (3.7).

Because the class structure comes from the point group (3.8),
this is one rule for every crystal system, with no per-material
table. The sequences it produces (real reciprocal lattices):

```
cubic  Si:  [2,2,2] -> [3,3,3] -> [4,4,4] -> [5,5,5] -> [6,6,6]
hex  graphite:  [2,2,1] -> [3,3,1] -> [4,4,1] -> [4,4,2] -> [5,5,2]
ortho  Si:  [2,2,2] -> [2,2,3] -> [2,3,3] -> [2,3,4] -> [2,4,4]
```

A cubic cell moves in lockstep -- one degree of freedom, so the
steps are coarse, but each is the *finest* mesh the symmetry
permits (nothing exists between `[4,4,4]` and `[5,5,5]`).

*Finest is not the same as monotone, and only the first was ever
established.* The rule guarantees no mesh is skipped; it does not
guarantee that rung k+1 samples better than rung k, and for fcc
it does not (3.12.1). Every consumer of this ladder that treats
adjacency as refinement inherits that gap -- the two-sided test
above all. A


hexagonal cell climbs its in-plane pair several steps for each
principal-axis bump, holding the spacing even while the counts
stay anisotropic (`na == nb` is preserved because they are one
class). A triclinic or orthorhombic cell moves one axis at a
time -- the finest granularity, and the best convergence
resolution. Every rung is symmetry-compatible and distinct from
the last by construction, so the climb produces no duplicate
meshes and the duplicate guard of 3.11 becomes a safety net
rather than the mechanism.

The rung rule fixes the *direction* of a step; *how far* to
step is separate. The climb advances by a **stride** -- a
number of consecutive rung-rule increments -- and computes an
energy only at the stride's endpoints, skipping the meshes
between. A stride of one is the fine climb just described,
which computes every ladder position. A larger stride crosses
many ladder positions for the cost of a single calculation,
which is what lets the bracket search (3.12.3) cover an unknown
convergence distance cheaply; the skipped meshes are not wasted
work, they simply go uncomputed unless the refine step later
asks for one. Because a stride is only the rung rule applied
repeatedly, every mesh it lands on is still symmetry-compatible
and distinct -- the stride changes the spacing of the
*computed* points along the one ladder, never the ladder
itself.

The shift rides along for free: each rung's shift is chosen by
`selectShift` (3.9) from that rung's counts, so it tracks the
count parity as the climb proceeds (a cubic climb alternates the
body-half shift on even meshes with Gamma-centered on odd).

#### 3.12.3 The stop condition: bracket, then refine

A rung is the converged one when its per-atom energy is within
the k-point threshold of BOTH its neighbours on the ladder --
the same two-sided test as 7.8 step 3c, over consecutive
*distinct* meshes. This is the *authoritative* convergence
call; everything below only decides which rungs to compute so
the call can be made cheaply.

**The threshold MUST sit above the ladder's own rung-to-rung
scatter.** A bar beneath the noise cannot be cleared by
convergence, only by two coincidences in a row -- and a search
that demands persistence will therefore reject correct answers
and occasionally accept lucky ones. Measured scatter at the top
of these ladders, eV per atom: fcc Al 0.0008 under LAT and 0.0047
under unsmeared Gaussian, bcc Fe ~0.0015, the transition metals
~0.001. The threshold this design carried was 5e-4 -- below all
of them. That single mismatch produced every symptom the seed
runs showed: a Gaussian ladder declaring convergence on scatter,
ladders stopping one rung short of confirming what they had
found, and four of five elemental metals climbing to the ceiling.
The bar was therefore raised to 2e-3 eV per atom, which converged
all thirteen seed solids where 5e-4 converged two, while moving
the insulators only from `[12,12,12]` to `[10,10,10]`.

**The bar is now 1e-3 eV per atom, because the population it
judges has changed.** The floor principle above is unaltered and
is not a taste: a threshold must sit above the scatter of the
ladders it is applied to. What changed is *which ladders those
are*. Every scatter figure quoted above -- Al at 0.0047 under
unsmeared Gaussian, Fe at ~0.0015, the transition metals at
~0.001 -- was measured on a METAL. That is not incidental. A
metal's energy oscillates as the mesh crosses the Fermi surface,
which is the whole reason its ladder is noisy, and it is also
the reason a metal cannot converge in k-points at all. Those
ladders no longer reach the flatness test: the gap test stops a
metal on every search shape before any convergence work is done.
So 2e-3 was a floor set by ladders the test now never sees, and
"all thirteen converge" counted five solids that today stop for
a different reason entirely.

What remains for the threshold to judge is insulators, whose
ladders settle rather than oscillate. For the six ordinary
`si_fd-3m` seeds, 1e-3 and 2e-3 pick the identical mesh,
`[10,10,10]`, so the tightening costs them nothing measurable.

The reason to spend anything at all here is the **gap**, not the
energy. `gap_ev` is read off whichever rung the climb stopped
on, and it is a predictor key (7.6) that nothing downstream
re-converges -- unlike the potential, which the consuming SCF
re-converges by construction. A looser bar stops earlier and
therefore records a coarser-mesh gap. That is the defect carried
as D22, and while this threshold does not fix it, a bar no
looser than the ladders need stops widening it.

**The case to watch is `si_ia-3`,** a narrow-gap insulator that
sits closest to the metals in behaviour. The recorded evidence
disagrees with itself about which meshes it reaches at which
bar, so it must be re-measured live rather than read off either
table.

This suits the deliverable rather than merely rescuing it. The
initial-potential database wants a rough good starting point for
a later self-consistent calculation, and that calculation
re-converges what it is given; the guidance dataspace is advice a
curator weighs, not an answer. 5e-4 eV per atom is 0.5 meV per
atom -- a publication-grade bar applied to a starting guess, and
that is the sense in which the original number was wrong, quite
apart from sitting under the noise. The same reasoning already
justifies the metal short-circuit below; it was simply never
applied to the threshold. Note where it stops: the argument
licenses *not* being tighter than the work needs. It does not
license being looser, which is why the bar is set by measurement
from below rather than by how rough a starting guess may be.

Two cautions the seed runs earned. The threshold is a *harvest*
setting and is not part of the run-reuse cache key (6.2.5), so
re-judging a workspace at a new threshold costs nothing -- but it
also means a stored result carries no memory of the bar it was
judged against, which is why an entry records its
`metric_threshold` (7.2). And relaxing the threshold also loosens
the bracket, since that phase reads
`threshold * stride_flatness_multiple`: a looser bar changes
which rungs get *computed*, not merely how they are judged. Two
climbs at different thresholds are not the same ladder scored
twice. The test needs the candidate rung
plus one below and one above, so the search must place three
computed points around a candidate before it can declare
convergence there -- and one further point above for each extra
consecutive flat rung a persistent search demands (below).

The default climb does not walk the ladder rung by rung. It
**brackets, then refines**. The *bracket* phase strides from the
seed by growing steps -- one ladder position, then two, four,
eight (3.12.2) -- computing an energy at each stride's endpoint
until a stride comes back flat: its two endpoints within the
bracket phase's per-atom flatness threshold, which is
deliberately *looser* than the convergence test's (below). A flat
stride is a small energy change spread over *many* added
k-points, so it is strong evidence the energy has settled. And
because the energy is steep below convergence and flat above,
the converged rung lies in the LAST
*non-flat* stride interval -- the one across which the energy
went from moving to settled -- so that interval is the bracket,
not the first flat stride above it. The *refine* phase then
**fills the bracket from the bottom up** -- computing ladder
positions lowest-first -- and re-applies the two-sided test to
the growing consecutive block after each new rung, stopping at
the FIRST mesh that passes. Because the fill climbs from the
bottom and the test runs as it goes, that first pass is the
SMALLEST converged mesh, and the search computes only up to it
and the neighbours the test needs -- never the rungs above. A
convergence low in the bracket therefore costs only the fill
beneath it, not the whole interval: a cubic cell that settles at
its lower edge is confirmed without computing the wide meshes
near the top. Filling rather than bisecting is deliberate: the
bracket is small by construction, its width being the stride of
that last non-flat interval, which the max-stride cap keeps
short; and the two-sided test needs a short run of *consecutive*
rungs -- three to confirm a single settled rung, one more for
each extra rung the persistence rule demands (below) -- which
filling lowest-first supplies directly. Filling low-to-high is
no more calculations than a sparse bisection's three-point
probes, and it is simpler, finds the smallest converged rung by
construction, and reuses the stop test unchanged.
The flatness trace the material carries -- the ladder
the harvest re-judges -- is the *consecutive filled bracket*
around the converged rung, the rungs the two-sided test actually
compared; the sparse bracket endpoints are search scaffolding,
not part of it, so the harvest re-judges a clean consecutive
ladder exactly as a fixed grid's (7.8, 3.12.4).

A flat stride can lie: an oscillating energy -- the near-metal
case -- can dip and return across a stride and read flat by
coincidence. Refine catches it, because no rung in a falsely
bracketed interval passes the two-sided test, and the search
then resumes striding from the top of the bracket. The coarse
phase only *proposes* a bracket; the two-sided test *disposes*.
So the search keeps against oscillation exactly the robustness
the fine climb has by construction -- it never trusts a stride,
only a verified interior rung.

That *propose-versus-dispose* split is why the bracket phase can
afford a looser flatness threshold than the convergence test --
and why it should. The bracket threshold is a fixed multiple of
the convergence threshold (3.12.6). A stride whose endpoints have
settled to within that looser bound has *nearly* converged, so
bracketing there is right: it stops striding one geometric step
sooner and never computes the next, far larger endpoint the
strict threshold would have demanded -- the endpoint that
dominates the cost, since a stride can double the mesh and a mesh
costs about its point count. The refine still judges with the
strict threshold, so a stride that reads loosely flat but has not
truly converged is caught exactly as an oscillation is: no
interior rung passes, and the search resumes striding upward. The
looser bracket can therefore only ever move where the search
*looks*, never where it *converges*. And the trade is asymmetric
in its favour: an over-eager bracket wastes a few *cheap*
low-mesh fills before it resumes, while the overshoot it avoids
is a single *expensive* high-mesh calculation. The looser
threshold shaves that overshoot whether the convergence sits low
or high on the ladder, because it always brackets at an
equal-or-lower endpoint than the strict test would.

The fine **unit-step climb** is the degenerate stride-of-one
search: it skips the bracket and computes every ladder position,
paying the most calculations for the finest resolution and the
most conservative reading of a noisy energy. It is kept as an
explicit option (3.12.5) for a material a curator would rather
not have searched by stride.

How many flat interior rungs the refine phase requires **scales
with the prediction's confidence**. A confident prediction (7.6)
is an independent statement of where convergence lies, so a
single two-sided-flat rung near the predicted mesh is
corroboration from two directions and the search stops there. A
cold or bootstrap search has no such corroboration and is
establishing ground truth the seed database will be trusted on,
so it requires the flatness to *persist* -- a second consecutive
flat interior rung -- before stopping. The extra rung is cheap
insurance against a coincidental plateau. Because that test
judges that many consecutive interior rungs, the refine fills one
rung MORE than that above the bottom of the flat stride, not just
one. The extra rung matters because the bottom rung of the flat
stride need not itself be settled -- its own lower neighbour may
still be moving -- so the first rung the two-sided test can
confirm is often one step higher, and confirming the flatness
persists from there needs computed neighbours higher still.
Filling too few above would expose too few interior candidates,
and a persistent search could never confirm.
Confidence also sets where the climb is seeded (3.12.4): a warm
seed starts near the answer, so the first stride is already flat
and the bracket phase all but vanishes; a cold seed starts low,
and the geometric stride is what keeps the long bracket cheap.

Because a genuinely hard or ill-posed material could stride
without ever flattening, the climb carries a **ceiling** that
bounds the bracket phase, and two kinds compose. A fixed maximum
per-axis count is the always-present hard backstop -- it
prevents a runaway today and needs nothing else built. A cost
ceiling drawn from the resource dataspace (8) is the
operationally meaningful bound, since a count is a poor proxy for
effort (a large cell at a modest mesh can dwarf a small cell at a
fine one); it layers on once DESIGN 8 predicts run cost. The
climb stops at whichever bites first. When the ceiling is what
the *bracket* phase reaches -- the next stride would step past
it before any stride read flat -- the search does not give up at
the cap: it fills and refines the final interval, from the
highest computed endpoint up to the ceiling, so a convergence a
geometric stride jumped over just below the cap is still found.
Only a material with no converged rung even in that last
interval -- still visibly steep at the ceiling -- is reported
as non-converged (7.8 step 3d / 7.9), exactly as a fixed grid
that never flattened is today, and it carries the energy trace
(`grid_energies`) so a curator can read why it stopped. A
monotone, narrowing trace at the ceiling is a slow but genuine
insulator that simply wants a finer mesh -- raise the ceiling. An
*oscillating* trace should almost never reach this point, because
an oscillating energy is the signature of a metal, and a metal is
recognised and settled far sooner, by its gap, as the next
paragraphs describe.

Metals are what would otherwise be dragged to that ceiling, and
they are recognised directly, from the quantity that defines
them. A metal has no band gap; its energy oscillates as the mesh
crosses the Fermi surface and never settles, which is precisely
why chasing its convergence is futile. The gap is already
computed at every rung -- part of each rung's result -- so the
search reads it for free rather than inferring metallicity from a
side effect. This is the direct signal an earlier design lacked.
That design watched instead for a finer mesh that *raised* the
energy past a margin, treating a large upward step as the
fingerprint of a Fermi-surface oscillation. The proxy fails for
the common near-metal whose oscillation is small: its energy
wanders by more than the convergence threshold yet by far less
than any margin set safely above real convergence wobble, so it
is never flagged and the climb is dragged to the ceiling after
all. si_cmce did exactly this -- twenty-plus rungs, its energy
reversing by a few times the threshold, never once by the
fifty-fold margin the proxy needed. Reading the gap sidesteps the
proxy entirely: a vanishing gap *is* metallicity, not a symptom
of it to be read out of the energy's behaviour.

So the stop logic gains a single rule, checked as each rung is
computed: the first rung whose gap is essentially zero -- below a
small threshold (3.12.6) -- declares the material a metal, and
the search stops. It settles at that rung, or one step above for
a slightly denser sampling, and records the result as a metal: a
deliberately rough starting potential. The test is *live*, not a
scan of a fixed mesh. A near-metal can show a small but non-zero
gap on a coarse mesh and have it close only as the mesh refines,
so the trigger is the first rung that actually reads zero,
wherever on the climb that falls -- a material that opens at a
gap of, say, 0.15 eV and reads zero two rungs later is declared a
metal there, and settles there.

**Which rung, when more than one is in hand.** A confident opening
grid resolves several rungs at once, and a refine fill lands rungs
*below* ones already computed, so at the moment the test fires the
gapless rung need not be the densest mesh on the ladder. It is the
coarsest gapless rung that is settled on. The two readings
coincide on a plain upward walk, which is how the distinction
comes to be lost. They part exactly where it costs something:
settling on the densest mesh can settle on a rung that read a
*gap*, and anything that later re-reads that single rung -- the
harvest does (7.8) -- then sees an insulator where the climb saw a
metal, and records a k-point convergence claim that was never
made. The coarsest gapless rung is also the cheapest, and
roughness is the whole intent. The justification is the
deliverable itself (6.2, 3.12). The initial-potential database
wants a *rough* good starting point for a later self-consistent
calculation, not a converged energy. A metal's energy cannot be
converged in k-points by any mesh worth paying for -- that is the
whole difficulty -- but its potential at a modest, floor-level
mesh is a perfectly serviceable starting guess, and far better
than the isolated-atom potential it replaces. Refining a metal's
mesh beyond that buys nothing the deliverable needs.

The gap test leans on the opening floor (3.12.4), for the same
reason the retired proxy did but more simply. The single Gamma
point (`[1,1,1]`) samples the whole zone at one place and can
misreport a gap in either direction; a rung that coarse is not a
mesh whose gap can be believed. The crystalline climb never opens
there -- its first rung is floored at a physically meaningful
resolution (3.12.4) -- so every gap the test reads comes from a
mesh already dense enough to trust, and no coarse-mesh guard is
needed to keep a Gamma-point artifact from being misread.
Non-crystalline system_types seed at or near Gamma by convention
(7.9) and converge without a bracket climb, so this metal
short-circuit is a crystalline-path concern only. An insulator
never triggers it: at floor-and-above meshes its gap reads
clearly non-zero and stays there, so it converges by the
two-sided test above, its gap never nearing the trigger. The seed
solids bear this out -- the one metal reads essentially zero
throughout, while every insulator, down to the narrowest-gapped,
sits several times the threshold above it.

Like the bracket phase's looser flatness threshold, the metal
test is a heuristic with a deliberately cheap failure mode. Its
one dial is the gap threshold (3.12.6), set low enough that no
real insulator crosses it yet high enough to catch a true metal's
essentially-zero reading.

*The cheap-failure claim was one-sided, and the seed runs found
the other side.* This design argued that a wrong firing costs at
worst a re-run, "never a wrong recorded energy". That covers the
test firing when it should not. It does not cover the test
FAILING to fire, which is what happened: fcc Al and fcc Cu were
recorded as gapped insulators, with `gap_ev` of 0.124 and 0.185
eV against a 0.05 eV cutoff and `gap_kind` of "indirect".
Aluminium is the textbook free-electron metal. The readings are
the finite-mesh artifact of 1.6 -- a level spacing in the
globally sorted spectrum rather than a gap at the Fermi level --
and the cost is not a re-run: `gap_ev` is a predictor key (7.6),
so such an entry teaches the dataspace a gap that does not exist.
The root is that the test reads the gap of ONE rung, the rung the
climb stopped on, which makes the classification depend on the
convergence threshold. That is a defect in what an entry
*measures* rather than in when the climb stops, and it is carried
as TODO D22 together with the matching degradation of insulator
gaps. Until it is resolved, a metal reaching the dataspace as an
insulator is a live possibility, not a hypothetical.

And it
*retires* machinery rather than adding it -- with metallicity
read straight from the gap, the rising-stride proxy and the
coarse-mesh guard it needed are both gone, and the search wants
no separate oscillation or stall test on top. It branches once,
on the gap, and gives each material the treatment that suits it:
the insulator its two-sided convergence, the metal a prompt,
rough, floor-level stop.

**The test belongs to every search shape**, and the branch is
taken before the shape is chosen rather than inside any one of
them. This design once scoped it to the automatic bracket-refine
climb, on the reasoning that the fine unit-step walk is the
conservative shape a curator pins on purpose and should be left
to compute every rung. That confused two different things. A
*stopping rule* is properly a matter of search shape, because the
shapes exist precisely to disagree about which rungs are worth
computing. A *classification* is not. Recognising that a material
is a metal is the second kind, and a shape that declines to make
the classification is not being conservative. It is blind, and it
is blind in the direction that costs the most.

Follow what the unit-step climb actually does with a metal when
it cannot make the call. It walks every rung to the ceiling
looking for a flat interior. A metal has none to find -- that is
the whole point of the classification -- so it exhausts the
ladder and stops non-converged. And a non-converged stop harvests
*nothing*: no potential is extracted, no entry is staged. So
withholding the test does not buy the same rough potential more
slowly. It converts a serviceable rough potential into no
potential at all, after paying for the entire ladder. It also
leaves the harvest's single-rung gap reading as the only metal
judgment anywhere in the system, which is exactly the reading
that recorded Al and Cu as insulators above.

The diagnostic use the old scoping was protecting survives, by an
existing dial rather than a special case. A band gap cannot be
negative, so a `metal_gap_threshold` (3.12.6) set below zero is a
test no rung can ever trigger. A curator who wants every rung of
a known metal computed -- to read the ladder itself, as the
seed-run gap ladders did -- sets it negative and gets the
walk-to-the-ceiling behaviour back, with the reason written down
in the manifest rather than implied by which climb shape was
chosen.

#### 3.12.4 Seeding the climb from a prediction

The guidance predictor (7.6) returns a `kpoint_density` for the
new structure (or, when under-trained, signals the bootstrap
path). `selectAxialCounts` (3.7) converts that density to a
starting mesh on the ladder, and the climb begins a rung or more
below it -- so the predicted rung has a lower neighbour and the
climb only has to move upward to acquire its upper one. How far
below to begin scales with confidence (below), so it is not a
fixed offset. The effect of the dataspace is to shorten the
climb, not to change its path:

- **Cold** (under-trained, or a novel material): start low and
  climb far. This is the bootstrap regime, where a wide search
  is correct because nothing is known about where convergence
  lies.
- **Warm** (a populated dataspace): start near the answer and
  confirm a flat interior in a rung or two. In the limit the
  climb is just "run the predicted mesh and its neighbours,
  confirm flat."

For crystalline system_types the cold start also carries a
**floor**. No crystalline material reaches the k-point accuracy the
harvest demands on a mesh as coarse as a single Gamma point or a
handful of points per axis, so beginning the climb there only
spends rungs in a regime the search must leave anyway -- and worse,
those coarsest meshes report their gap unreliably enough (3.12.3)
to mislead the metal test. So the crystalline climb opens no lower
than a
floor rung, defined as a **cap of a few points per axis**: the
densest reciprocal axis (the largest `|b_i|`) gets the cap count,
and every other axis, being coarser in reciprocal space, is sampled
to that same k-spacing and so gets fewer -- never more -- down to a
single point. A cubic cell floors at `[4,4,4]`; an anisotropic one
at `[4,4,2]`, `[4,3,2]`, `[4,1,1]`, and the like, capped at the
count on every axis. The cap is a per-axis maximum, not a total
point count, so unlike a fixed-density floor it never forces extra
k-points onto a strongly anisotropic cell whose long real axis
needs only a point or two. The opening rung is then the higher of
the seed-derived rung and this floor, so a confident warm seed --
already above the floor for any real convergence -- is untouched,
and only the cold bootstrap is lifted out of the coarse regime.
Non-crystalline system_types are exempt: a molecule converges at
Gamma-only (7.9) and must not be floored up off it. This floor is
what lets the metal test read a trustworthy gap at every rung
(3.12.3): the climb no longer visits a mesh too coarse to judge a
gap on, so no separate coarse-mesh gate is needed.

`predictor_confidence` (7.6) is the natural dial for how much
confirmation to demand, how far below the prediction to begin,
and which dispatch mode to use (3.12.5) -- a confident
prediction warrants a short, tight search; a weak one warrants a
wider one. Whatever the search finds, the converged rung is
recorded back as a density (7.8), so the dataspace stays keyed on
the transferable currency and every converged material sharpens
the next prediction. The density a converged mesh represents is
its full-mesh volume density -- the product of its axial counts
divided by the reciprocal cell volume -- which is self-consistent
with 3.7, so a future prediction of that density reproduces that
mesh in that cell. Its resolved mesh is recorded alongside the
density (7.2), so the exact calculation is auditable -- a density
round-trips through 3.7 only up to the rounding the map applies,
whereas the mesh plus the cell is exact.

#### 3.12.5 Orchestration

A fixed grid is dispatched once and harvested after (6.2, 7.7);
an adaptive climb is a control loop -- submit a rung, wait,
judge, decide the next -- so the producer gains an outer loop
around the dispatch layer rather than a single fan-out. This is
exactly the shape Principle 12 reserves for client Python: the
dependent, per-unit iteration lives in the producer, not in the
dispatcher. (6.2.3 frames the alternative -- folding the
iteration inside one unit's wingbeat -- as the default for
adaptive convergence; this climb deliberately takes the
producer-loop road instead, for the reason just given.) The
dispatch core stays domain-ignorant (Principles 9 and 12): it
runs whatever units it is handed and reports outcomes; the climb
logic that reads energies and chooses the next mesh lives in the
producer.

The parallelism inverts cleanly. Within one material the rungs
are serial -- rung N+1's mesh is not known until rung N's energy
is judged -- but across materials the climbs are independent, and
that independence is total: a chain's next rung depends only on
its own last energy, never on any other chain's. So no chain need
ever wait for another. The producer keeps one rung of every
active chain in the air at once, waits for whichever rung lands
first, judges that one chain, and -- the moment its energy is in
hand -- either sends that chain's next rung or retires the chain
because it converged or hit the ceiling. A chain that finishes a
rung early climbs on immediately rather than idling until some
slower chain's rung completes. Cluster throughput is preserved --
many chains climb at once -- and no chain is ever paced by an
unrelated one. The confident mode lays down its whole small grid
at once (below); those grid rungs simply enter the in-flight set
together and are judged as a group once all have landed.

This is a heavier interaction with the dispatch layer than the
one-shot flight of 6.2: the producer sends rungs and collects
them one at a time rather than as a single fan-out, so the
dispatch core exposes its send-off and its collect as separately
callable steps (6.2.3). The producer/dispatch wiring for the
climb is elaborated where predict-then-verify is specified (7.7).

As a chain retires, the workers that were running its rungs fall
idle, and because retirement is final -- a converged or
ceiling-stopped chain never re-enters the active set -- the pool
of idle workers only ever grows over a climb's life. Handing
those freed workers to the chains still climbing, so a late,
expensive chain finishes sooner, is a forward extension: it waits
on a parallel imago and is designed, but not built, in 6.2.11.

The serial dependency is worth paying only when the search is
genuinely uncertain, so `predictor_confidence` (7.6) gates two
dispatch modes. A **confident** prediction has already narrowed
convergence to a small mesh neighbourhood, so the producer
dispatches a small *fixed* mesh grid -- the predicted rung and a
rung or two on each side -- in a single parallel round, then
judges it exactly as a climb round. This trades the climb's
minimal calculation count for lower wall-clock latency, the
better bargain when the prediction is trustworthy. The adaptive
serial **climb** is reserved for the cold and moderate-confidence
cases, where the search does not know in advance how far it must
go; it is the bracket-then-refine search of 3.12.3 by default,
with the fine unit-step climb available as an explicit option for
the most conservative reading. All three shapes -- grid,
bracket-refine, unit climb -- share the rung rule (3.12.2), the
two-sided stop test and the metal test (3.12.3), and the harvest
(7.8); they differ
only in how the ladder is sampled: the grid lays a fixed
neighbourhood all at once, the bracket-refine climb strides then
fills the bracket it lands in, and the unit climb walks every
rung.

#### 3.12.6 Relationship to the rest of the chain

This section supersedes the *fixed verify grid* of predict-then-
verify (7.7); the predictor (7.6) and the harvest (7.8) are
unchanged, since they already speak in density and only ever
needed a converged rung to record. The dataspace schema (7.2)
gains one field -- the converged rung's resolved mesh, recorded
in the verification block beside its density (3.12.4). The
duplicate-rung guard (3.11 / 7.8) remains valid as a safety net.
The mesh selection (3.7) and shift selection (3.9) are reused
verbatim as the climb's rung and shift rules.

The design choices are settled above; what remains is numeric
tuning, best fixed by experiment on the seed set. These are
empirically-justified knobs, so by Principle 11 they live in an
auditable config -- the manifest `[harvest]` block (5.7), where
`kpoint_convergence_threshold` (the metric threshold) already
lives, or the site rc for the cost budget -- never as hardcoded
script constants:

- The `predictor_confidence` thresholds that gate one-versus-two
  flat rungs (3.12.3) and the grid-versus-climb dispatch mode
  (3.12.5).
- The bracket phase's geometric stride growth and any cap on the
  largest stride, plus the choice of climb shape -- bracket-
  refine (the default) or the fine unit-step climb (3.12.2 /
  3.12.3 / 3.12.5).
- The multiple by which the bracket phase's flatness threshold is
  looser than the convergence threshold (3.12.3), which sets how
  eagerly a nearly-settled stride is bracketed and so how much of
  the top-end overshoot is shaved.
- The gap threshold below which a rung's computed band gap counts
  as essentially zero, so the climb calls the material a metal and
  settles at once on a rough, floor-level mesh (3.12.3); low enough
  that no real insulator crosses it, high enough to catch a true
  metal's near-zero reading.
- The per-axis cap that sets the crystalline climb's opening floor
  (3.12.4) -- the most points any axis of the coarsest starting
  mesh may carry, `4` by default (so `[4,4,4]` for a cubic cell,
  fewer per axis for an anisotropic one). Keeping the climb above
  this floor is what lets the gap test (3.12.3) read a
  trustworthy gap at the opening rung, with no coarse-mesh guard.
- The value of the fixed per-axis count ceiling, and the cost
  budget once the resource dataspace (8) supplies one (3.12.3).
- The width of the confident-mode fixed mesh grid -- how many
  rungs to each side of the predicted one (3.12.5), and how far
  below the prediction the climb mode begins (3.12.4).

---

