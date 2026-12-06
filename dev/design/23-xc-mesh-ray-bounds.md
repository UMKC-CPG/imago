## 23. The Exchange-Correlation Mesh: Which Atoms Bound a Ray

Reviewed and agreed by the programmer on 2026-12-06, who chose
the approach (search by pairs of sites) and accepted the three
points of 23.8 as specified. PSEUDOCODE 49 specifies the code.

Governs: `getECMeshParameters` in `src/imago/exchCorr.f90`.
Repairs BUG-033 of `dev/campaigns/debug.md`, found by the first
Stage 1 rounds of the basis programme (AB3, AB20 of
`dev/todo/atomic-basis.md`).

No change to VISION or ARCHITECTURE: the routine keeps its place,
its inputs and its outputs. What changes is how it finds the
neighbours of an atom.

### 23.1 What the Routine Does

The exchange-correlation energy and potential are evaluated on
sample points in real space. Each potential site carries a set of
rays, one for each angular sample vector, and the sample points of
a site lie along its rays, from an outer end inward.

A ray must stop where the territory of another atom begins, or
the points of the two sites would sample the same region twice.
The outer end of a ray is therefore the nearest of

- a fixed largest length, `maxRadius = sqrt(rSampleOut /
  minPotAlpha)`, the same for every ray; and
- for every other atom the ray points toward, the place where the
  ray crosses the plane that divides the two atoms.

The dividing plane between site i and a site k at separation `sep`
(from i to k) is perpendicular to `sep` and passes through the
point `f * sep`, where `f = R_i / (R_i + R_k)` and R is the
covalent radius of each site's potential type: the plane is nearer
to the atom with the smaller radius, and half way for equal radii.
A ray from i along the unit vector `u` meets that plane at the
length `|f sep|^2 / (f sep . u)`, and only if `f sep . u` is
positive, that is, only if the ray points toward k at all.

"Another atom" means every periodic image of every site, and also
every periodic image of site i itself: in a crystal with one atom
in the cell the neighbours of an atom are its own images.

`getECMeshParameters` computes the length of every ray
(`siteSampleMaxRadius`), counts the points the longest set of rays
needs (`maxNumRayPoints`), and stores for each site its position
relative to the nearest lattice point (`potLatticeSep`).
`makeECMeshAndOverlap` then places the points.

### 23.2 The Defect

The routine found the images of site k by this route: move every
site, singly, to its position relative to its own nearest lattice
point (`findLatticeVector` on the site's position), then add each
of the first `min(64, numCellsReal)` entries of the lattice list
`cellDimsReal` to the moved position of k, and take the difference
from the moved position of i.

Two sites that are close to each other can be moved to opposite
corners of the cell. An atom at half the cell edge is rounded
upward; its neighbour just below half is rounded downward. The
neighbour is then found again only if the list holds the lattice
point that joins the two corners. For two sites separated by one
cell in all three directions that is the point (1,1,1) or its
opposite.

The list is not built to hold it. `initializeLattice` keeps every
lattice point inside a sphere, and a cell outside the sphere is
kept as well when another corner of that cell is inside; but
`cellBorderCheck` tries only the corners in the positive
directions. So when the sphere is smaller than the body diagonal
of the cell, seven of the eight corner cells around the origin are
in the list and (1,1,1) is not.

Seen in ammonia in a cubic box of 15 Angstrom, built with its
atoms around the middle of the box: nitrogen is sent to (1,1,1)
and one hydrogen to (0,0,0). With a smallest basis exponent of
0.20 or 0.16 the sphere is 1.54 or 1.62 cell edges, the point
(1,1,1) at 1.73 is missing, the rays of that hydrogen toward the
nitrogen are not stopped, and the total energy is wrong by 15.6
mHa. At 0.12 the sphere is 1.74 cell edges and the energy is
right. Moving the molecule 2 Angstrom removes the error at 0.16.
(`jobs/claude/stage1/direct/results_moved.txt`.)

The run reports success in both cases. At risk is any cell that
is large beside the sphere: a molecule in a box, a slab with
vacuum.

### 23.3 Why the Other Users of the List Are Sound

The integral routines, the electrostatic routines and
`makeECMeshAndOverlap` all use the list in one way: take the
separation of a PAIR of positions, reduce it with
`findLatticeVector` to the shortest separation between any two
images of the pair, and add the list entries to that. The nearest
image is then the first entry, the zero vector, and cannot be
missed. And the sphere is sized for that use: its radius is the
range of the interaction plus an allowance for the reduced
separation (`initializeLattice`: the term in
`0.75 * maxSquareReal`), so every lattice point such a search can
need is inside the sphere. The cells kept from outside the sphere
are surplus to those routines, not something they rely on.

`getECMeshParameters` was the one routine that reduced each
position singly and relied on the list to bring a pair together.

This was read from the code. The one check made by a run is that
the kinetic and electrostatic energies of ammonia agree whether
the molecule is moved or not, where the exchange-correlation
energy does not.

### 23.4 The Repair

The routine searches as the others do. For each pair of sites
(i, k), k = i included:

1. Take the separation of the pair and reduce it with
   `findLatticeVector` to the shortest one, `minSep`.
2. The images of k as seen from i are `minSep + R` for every
   lattice point R of the list.
3. An image can bound a ray of site i only if its dividing plane
   is nearer than `maxRadius`, that is, only if
   `f * |minSep + R| < maxRadius`. (The length at which a ray
   meets a plane is never less than the distance of the plane,
   so a plane at `maxRadius` or beyond bounds nothing.) Keep the
   images that pass; drop the rest.

The images kept for site i are gathered once, before the loop over
its rays, and each ray is then bounded by that short set exactly
as it was bounded before.

Which lattice points must be tried follows from step 3: those with
`|R| <= maxRadius / f + |minSep|`. The list is sorted by length,
so the loop over it stops at the first entry beyond that, as the
loop in `makeECMeshAndOverlap` does.

The limit of 64 entries goes. It was never a statement about
which images matter; step 3 is.

**Two atoms need not both be in the central cell.** Nothing in the
search asks where either atom lies. The nearest image of k may be
in any neighbouring cell, and the reduction of step 1 finds it
there.

### 23.5 When the List Is Too Short

The list is complete only inside its sphere, of squared radius
`negligLimitReal`. If a pair needs lattice points beyond it --
`(maxRadius / f + |minSep|)^2 > negligLimitReal` -- the routine
stops with a message naming the two sites and the two lengths,
as the integral routines stop with "More lattice points needed".
A silent result with a neighbour missing is the defect this
section repairs; it is not to be reintroduced at a different
distance.

With the default thresholds this can happen only for two types
whose covalent radii differ by more than about a factor of two
(f below about 0.3): `maxRadius` is at most 0.31 of the range
part of the sphere, since both come from `minPotAlpha`. Every
potential in the present database has a covalent radius of 1.0,
so f is 0.5 throughout.

### 23.6 What Changes in the Results

Where the old search found every image that bounds a ray, the
new one finds the same images and the ray lengths agree, up to
the rounding of sums taken in a different order. The crystals and
the other molecules of the Stage 1 rounds are expected to keep
their energies to the precision printed.

Where the old search missed an image -- ammonia in the middle of
its box at 0.16, and any case the limit of 64 cut short -- the
result changes, and the new one is the correct one.

### 23.7 Seam Inventory

What `getECMeshParameters` consumes:

- **The sites**: `numPotSites`, `potSites(:)%cartPos` and
  `%potTypeAssn`, from `O_PotSites`. Allocated and filled when the
  input is parsed, before the call.
- **The types**: `potTypes(:)%covalentRadius`, `%alphas`,
  `%numAlphas`, and `minPotAlpha`, from `O_PotTypes`. Allocated
  and filled when the input is parsed, before the call.
- **The mesh settings**: `numSampleVectors`, `angSampleVectors`,
  `angSampleWeights`, `rSampleIn`, `rSampleOut`, `rSampleSpace`
  and `printXCMesh`, data of this module, read from the input
  before the call.
- **The lattice list**: `numCellsReal`, `cellSizesReal`,
  `cellDimsReal` and `negligLimitReal`, from `O_Lattice`.
  Allocated and filled by `initializeLattice`, before the call.
  Sorted by increasing length. Complete inside the sphere
  `negligLimitReal` and not outside it.
- **The reduction**: `findLatticeVector` of `O_Lattice`, which
  needs `initializeFindVec` to have run; it has, and the old code
  called it at this place too.

`cellSizesReal` and `negligLimitReal` are new to this routine's
`use` list; both are public data of `O_Lattice` already. Both are
squared lengths.

What it produces, unchanged in meaning:

- `siteSampleMaxRadius(numSampleVectors, numPotSites)`: the outer
  end of each ray. Read by `makeECMeshAndOverlap`.
- `potLatticeSep(dim3, numPotSites)`: the position of each site
  from its nearest lattice point, about which
  `makeECMeshAndOverlap` places the points of the site. Computed
  as before; no longer used inside this routine.
- `maxNumRayPoints`: a dimension of arrays and of a dataset. Read
  by `initHDF5_SCF` and `makeECMeshAndOverlap`.
- Unit 200 (when `printXCMesh` is 1) and the progress marks on
  unit 20: unchanged.

The local array `xcSiteList` goes; a local set of bounding images
for the current site takes its place.

The routine is called on every rank (`imago.F90`, before
`setIntegralDims`), and stays so: every rank needs
`maxNumRayPoints`. It uses no rank-dependent data.

A site whose potential type has a covalent radius below
`smallThresh` takes no part, as before: it has no rays and bounds
none.

### 23.8 Points Put to the Programmer

All three were accepted as specified on 2026-12-06.

1. **Stop, or go on, when the list is too short (23.5).** Stopping
   is specified. The alternative is to enumerate lattice points
   directly from the cell vectors, with no use of the list, which
   can never be short; it is more code and would be the only
   routine of the engine not to use the list.
2. **The lattice list itself is left as it is.** Its one-sided
   rescue of cells costs the other routines some surplus entries
   and nothing else (23.3). Making it symmetric would lengthen the
   list for every calculation. Not done here.
3. **The size of the effect elsewhere is unknown.** Results
   computed before this repair for large cells with atoms either
   side of half a cell edge may carry the same error. No survey
   has been made.

### 23.9 Rejected

- **Guaranteeing the 26 neighbouring cells in the list.** It
  repairs ammonia, but leaves the search depending on what the
  list holds, changes the list under every routine of the engine,
  and for a skewed cell the 26 cells counted along the cell
  vectors are not always the nearest ones.
- **Trying all corners in `cellBorderCheck`.** Also repairs
  ammonia; lengthens the list for every routine to mend one.
- **Keeping the limit of 64 as a cap on the new search.** The
  images that matter are decided by distance (23.4 step 3); a cap
  by count is right only by accident.
