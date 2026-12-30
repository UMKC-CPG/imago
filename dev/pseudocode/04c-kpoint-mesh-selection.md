## 4c. K-Point Mesh Selection and Reduction
        (DESIGN 3.7-3.11)

This section turns a requested k-point volume density into
a resolved Monkhorst-Pack mesh, then either keeps that mesh
whole or folds it to the irreducible zone.  The mesh is the
single primary product; the two downstream uses are
selected by one flag:

- **Full mesh** (`reduce = false`): the pure Monkhorst-Pack
  grid, kept intact for Linear Analytic Tetrahedral
  integration (sections 1-3).  Tetrahedra tile the full
  grid, so no point may be folded away.
- **Reduced mesh** (`reduce = true`): the same grid folded
  to the IBZ by the point group (4c.5), for the symmetry-
  reduced eigenvalue problem (sections 5-7).

In density mode `makeinput.py` writes the symmetry block and
density into the kp file (section 4b), and the map below runs
inside `imago` (`kpoints.f90`) once the reciprocal lattice is
known.  The `applySymmetry` argument already carried by
`initializeKPointMesh` is exactly the `reduce` flag.

**Placement note (for the follow-on shift task).** The
automatic shift (4c.3) depends on the parity of the
resolved counts, and in density mode the counts are
resolved here, inside `imago`, not in `makeinput.py`.  The
automatic shift must therefore be chosen here as well, not
assigned by crystal-system name upstream.  The removal of
the upstream by-name assignment across the makeinput ->
kp-file -> `imago` chain is specified separately; this
section specifies only the algorithm that replaces it.

### 4b.4 Reading the on-disk operations (shared, symmetry.py)

Both the kp-file writer (4b.1) and the producer's axis-class
sourcing (4c.7) need a space group's point operations off
disk, in the conventional-abc fractional form
`share/spaceDB/<sg>` stores.  ONE reader serves both, in the
focused `symmetry.py` module (ARCHITECTURE 2, 7), so a single
parser of the spaceDB operation file cannot drift and the
classes the producer seeds from are derived from the very
operations the kp writer emits.

The spaceDB file layout is a description line, a root
space-group number / sub-number line, a `numSpaceOps
numShifts` line, then per operation a blank line, three rows
of a 3x3 rotation matrix, and one fractional-translation row.
The first `numSpaceOps / numShifts` operations are the pure
point group (no centering translation); those are the ones
read.

```
function read_conv_abc_point_ops(space_group_db,
                                 space_group_name):
    # space_group_db is the spaceDB directory and
    #   space_group_name the file in it -- both carried by a
    #   loaded StructureControl (space_group_db /
    #   space_group_name) and by makeinput's settings (space_db
    #   / space_group_name), which adapt the two names.
    open join(space_group_db, space_group_name)
    skip the description line
    skip the root space-group number line
    (num_space_ops, num_shifts) = read two ints
    num_point_ops = num_space_ops / num_shifts    # integer div

    point_ops  = []           # each a 3x3 rotation, rows
    frac_trans = []           # each a length-3 translation
    for i = 1 to num_point_ops:
        skip the blank line before the operation
        rows  = read 3 rows of 3 floats each
        trans = read 1 row of 3 floats
        append rows  to point_ops
        append trans to frac_trans
    return (point_ops, frac_trans)
```

The kp writer consumes both returns -- it emits the rotations
and carries the fractional translations for `buildAtomPerm`
(4b.1); the producer's `build_climb_config` (11.4) consumes
only the rotations, feeding them to `axisClassesForCell`
(4c.7).  `StructureControl` exposes a thin `point_ops`
accessor that delegates here and returns just the rotations,
for the producer's "ask the loaded cell" path; `makeinput`'s
former `_extract_point_ops` becomes a thin call to this
reader, so the parse lives in exactly one place.

### 4c.1 Axis classes (DESIGN 3.8)

Two reciprocal axes are *coupled* when some operation
connects them off the diagonal; the transitive closure of
coupling gives the axis classes that must share a count.
The reciprocal-space operations are used, since the mesh
transforms under them.

```
function computeAxisClasses(recipPointOps, numPointOps):
    # Union-find over the three axes.
    parent = [1, 2, 3]

    for m = 1 to numPointOps:
        R = recipPointOps(:,:,m)
        for i = 1 to 3:
            for j = 1 to 3:
                if i != j and R(i,j) != 0:
                    union(parent, i, j)

    # Class label of each axis is its union-find root.
    return [find(parent, i) for i in 1..3]
```

### 4c.2 Axial count selection (DESIGN 3.7)

Choose the most isotropic integer mesh, per class, that
meets the density floor.  Axes in one class share a count
by construction, so the result is symmetry-compatible.

```
function selectAxialCounts(density, recipMag,
                           recipCellVolume, classes):
    # recipMag(i) = |b_i|.  density is the volume density D.
    # A non-positive density is the Gamma sentinel (3.6),
    # resolved to a single point upstream but guarded here.
    if density <= 0:
        return [1, 1, 1]

    # Continuous isotropic counts at a common spacing h:
    #   h = (prod|b_i| / (recipCellVolume * D))^(1/3).
    h = (recipMag(1) * recipMag(2) * recipMag(3)
         / (recipCellVolume * density)) ^ (1/3)
    n = countsAtSpacing(h, recipMag, classes)

    # Raise WHOLE classes until the full-mesh product meets
    # the floor.  Never raise a single axis inside a multi-
    # axis class -- that would break symmetry compatibility.
    floor = density * recipCellVolume
    while (n(1) * n(2) * n(3)) < floor:
        # Among the classes, pick the one whose increment
        # leaves the three axis spacings |b_i|/n_i closest
        # together (best isotropy).
        bestClass = argmin over classes c of
            spacingSpread(n with class c incremented by 1,
                          recipMag)
        for i in members(bestClass): n(i) = n(i) + 1

    return n

function countsAtSpacing(h, recipMag, classes):
    # The isotropic integer mesh at k-spacing h: one count per
    # |b_i| / h on each axis, shared per class and rounded to a
    # positive integer.  Shared by the density path
    # (selectAxialCounts, above) and the crystalline floor
    # (crystallineFloorMesh, below), so both distribute and round
    # a spacing identically -- the two only differ in the spacing
    # they pass and whether a product-floor bump follows.
    x = [recipMag(i) / h for i in 1..3]
    # Force one shared real count per class.  Coupled axes
    # already have equal |b_i| (hence equal x); the mean
    # guards against round-off before rounding.
    for each distinct class label c:
        members = [i for i in 1..3 if classes(i) == c]
        shared  = mean(x(i) for i in members)
        for i in members: x(i) = shared
    # Nearest positive integer, per class (already equal
    # within a class, so the class stays uniform).
    return [max(1, round(x(i))) for i in 1..3]

function crystallineFloorMesh(recipMag, classes, floorAxisCount):
    # The crystalline climb's opening-floor rung (DESIGN 3.12.4).
    # Set the k-spacing so the DENSEST reciprocal axis (the largest
    # |b_i|) gets exactly floorAxisCount points; every other axis,
    # coarser in reciprocal space, is sampled to that SAME spacing
    # and so gets fewer -- never more -- floored at one point.  A
    # cubic cell floors at [4,4,4]; an anisotropic one at [4,4,2],
    # [4,3,2], [4,1,1], ..., never exceeding the cap on any axis.
    # No product-floor bump follows: the cap is the whole point.
    h = max(recipMag) / floorAxisCount
    return countsAtSpacing(h, recipMag, classes)

function spacingSpread(n, recipMag):
    s = [recipMag(i) / n(i) for i in 1..3]
    return max(s) - min(s)
```

### 4c.3 Shift selection (DESIGN 3.9)

Default to the Gamma-centered mesh, which is invariant
under every point group.  Prefer a half-shift on even,
multi-point axes only where the whole shift vector passes
the invariance test; among the invariant candidates take
the one with the most half-components, which folds deepest.

```
function selectShift(recipPointOps, numPointOps, counts):
    D    = diag(counts)
    Dinv = diag(1 / counts(1), 1 / counts(2), 1 / counts(3))

    # Per-axis offset options.  A half-shift is a candidate
    # only on an axis with an even count > 1 (a single-point
    # axis takes no shift, per 3.6).
    for i = 1 to 3:
        if counts(i) > 1 and counts(i) is even:
            options(i) = {0, 1/2}
        else:
            options(i) = {0}

    best       = [0, 0, 0]     # Gamma-centered: always valid
    bestHalves = 0
    for each s in options(1) x options(2) x options(3):
        if isShiftInvariant(s, D, Dinv,
                            recipPointOps, numPointOps):
            halves = count of components of s equal to 1/2
            if halves > bestHalves:
                best = s; bestHalves = halves
    return best

function isShiftInvariant(s, D, Dinv, recipPointOps,
                          numPointOps):
    # (D M D^{-1} - I) s must be integral for every op M.
    for m = 1 to numPointOps:
        v = (D * recipPointOps(:,:,m) * Dinv - I) * s
        for k = 1 to 3:
            if abs(v(k) - nint(v(k))) > 1e-9:
                return false
    return true
```

### 4c.4 Full Monkhorst-Pack mesh (DESIGN 3.2, 3.9)

The uniform grid in fractional abc coordinates with equal base
weight, measured from the origin: `k = (m + shift)/counts`,
`m = 0..counts-1` per axis (DESIGN 3.9).  With this convention
`shift = 0` contains Gamma and `shift = 1/2` excludes it for
every count, odd or even, and a single point with zero shift
IS Gamma; the classic Monkhorst-Pack grid is the `shift = 1/2`
member.  There is deliberately no `-1/2` offset: points are
compared modulo a reciprocal lattice vector everywhere (4c.5),
so the offset would change no physics for even counts, but it
would swap which shift contains Gamma for odd counts and put a
lone point at the zone corner.  This is the primary product of
the section; 4c.5 optionally folds it.

```
function generateFullMesh(counts, shift):
    delta(i) = 1 / counts(i)
    numFull  = counts(1) * counts(2) * counts(3)
    weightSum = 2                     # 2 electrons/state (3.2)
    baseWeight = weightSum / numFull

    p = 0
    for i = 1 to counts(1):
        for j = 1 to counts(2):
            for k = 1 to counts(3):
                p = p + 1
                mesh(:,p) = ([i, j, k] - 1 + shift) * delta
    return mesh, baseWeight, numFull
```

### 4c.5 Reduction with reciprocal-lattice periodicity
         (DESIGN 3.10)

Fold the full mesh to the IBZ.  A merge is accepted when a
rotated point coincides with a partner MODULO a reciprocal
lattice vector -- i.e. their fractional difference is
integral -- so wrapped coincidences are never missed.  The
merge is exact (a true symmetry gives epsilon(Mk) =
epsilon(k)), so this only shrinks the IBZ, never biases it.
The op-map store (section 5) is retained.

```
function reduceToIBZ(mesh, numFull, baseWeight,
                     recipPointOps, numPointOps):
    identityOpIndex = 1               # guaranteed first (5)
    kpThresh = 1e-5

    tracker = [1, 2, ..., numFull]    # each pt its own rep
    numIBZ  = 0
    for a = 1 to numFull:
        if tracker(a) != a: continue          # already folded
        numIBZ = numIBZ + 1
        tracker(a) = -numIBZ
        ibzPoint(:,numIBZ) = mesh(:,a)
        ibzWeight(numIBZ)  = baseWeight
        fullKPToIBZOpMap(a) = identityOpIndex

        for m = 1 to numPointOps:
            img = recipPointOps(:,:,m) * mesh(:,a)
            for b = a+1 to numFull:
                if tracker(b) != b: continue
                if isPeriodicMatch(img, mesh(:,b), kpThresh):
                    tracker(b) = -numIBZ
                    ibzWeight(numIBZ) += baseWeight
                    fullKPToIBZOpMap(b) = m

    for a = 1 to numFull:
        fullKPToIBZKPMap(a) = -tracker(a)

    # Postconditions (checkable invariants, DESIGN 3.10):
    #   sum of star sizes           == numFull
    #   each star size divides       numPointOps
    #   sum(ibzWeight(1..numIBZ))   == weightSum
    return ibzPoint, ibzWeight, numIBZ,
           fullKPToIBZKPMap, fullKPToIBZOpMap

function isPeriodicMatch(u, v, kpThresh):
    # Coincidence modulo a reciprocal lattice vector: each
    # component of the difference is integral.  nint = round
    # to nearest integer.  Basis-independent, no interval
    # convention needed, correct for non-orthogonal cells.
    for k = 1 to 3:
        d = u(k) - v(k)
        if abs(d - nint(d)) > kpThresh:
            return false
    return true
```

Note on the op map under periodicity: `fullKPToIBZOpMap(b)`
records the operation carrying the IBZ representative to
`b`, now possibly modulo a reciprocal lattice vector.  That
is physically exact -- `k` and `k + G` are the same point --
and the downstream atom permutation (section 6, 7) uses only
the operation index, so nothing else changes.

### 4c.6 Driver: density to resolved mesh

Ties the pieces together and records the resolved mesh so
the convergence ladder (DESIGN 3.11 / 7.8) and the resource
dataspace (DESIGN 8.2, `kpoint_count`) can read what was
actually integrated.  The emission of that record into
`result.toml` is specified with the 7.8 guard, not here.

```
function buildMeshFromDensity(density, shiftRequest,
                              recipMag, recipCellVolume,
                              recipPointOps, numPointOps,
                              reduce):
    classes = computeAxisClasses(recipPointOps, numPointOps)
    counts  = selectAxialCounts(density, recipMag,
                                recipCellVolume, classes)

    if shiftRequest is AUTO:
        shift = selectShift(recipPointOps, numPointOps,
                            counts)
    else:
        shift = shiftRequest          # explicit user override

    mesh, baseWeight, numFull =
        generateFullMesh(counts, shift)

    record resolvedCounts = counts       # 3.11 duplicate guard
    record kpointCount    = numFull      # 8.2 size signature

    if reduce:
        return reduceToIBZ(mesh, numFull, baseWeight,
                           recipPointOps, numPointOps)
    else:
        # Full MP mesh for tetrahedron integration; identity
        # maps make every point its own IBZ representative.
        return mesh, baseWeight, numFull,
               identityMaps(numFull)
```

### 4c.7 Producer-side axis-class sourcing (DESIGN 2.7)

The adaptive climb (4e) runs in the producer, in Python, and
needs a cell's axis `classes` before it dispatches anything --
`initial_meshes` (4e.4) seeds a grid or a descent from the
predicted density, and both call `selectAxialCounts` (4c.2),
which needs `classes`.  imago computes `abcRecipPointOps` and
`computeAxisClasses` at runtime, but the producer cannot wait
for a run to learn how a cell's axes couple.  So the producer
sources the classes itself, from the same two ingredients imago
uses: the space-group operations on disk and the cell the
structure loads in.

This is a Python mirror of the runtime chain
`computeRealPointOps -> computeRecipPointOps ->
computeAxisClasses` (DESIGN 2.7 / 4c.1).  The raw operations
come from `share/spaceDB/<sg>` in conventional-abc fractional
form, through the shared `read_conv_abc_point_ops` reader
(4b.4) -- the SAME parser the kp writer uses, so the classes
the producer seeds from are derived from the operations imago
will run under.  The loaded and conventional lattices come
from the loaded `StructureControl` (`real_lattice`,
`full_cell_real_lattice`), which also already holds the
reciprocal lattice the climb needs for `recipMag` and
`recipCellVolume`.

```
function axisClassesForCell(convAbcPointOps,
                            loadedLattice, convLattice):
    # loadedLattice, convLattice: 3x3, lattice vectors as ROWS
    #   (the StructureControl layout), in a common length unit.
    #   loadedLattice is the cell AFTER any supercell was applied
    #   (sc.real_lattice); convLattice is the one conventional
    #   cell (sc.full_cell_real_lattice).
    # convAbcPointOps: the rotation matrices R acting as r' = R*r
    #   on conventional-abc fractional coordinates -- iterated
    #   directly, so the count is not a separate argument (this is
    #   a producer-only Python routine, unlike the shared
    #   computeAxisClasses of 4c.1).  They come from the cell's
    #   point_ops(), which for a mirrored supercell returns the
    #   identity alone, as the k-point writer receives (4b.1).

    # Change of basis loaded-fractional -> conventional-fractional
    #   (DESIGN 2.7).  Vectors-as-columns are the transpose of the
    #   row-major storage: Lc = transpose(convLattice),
    #   L = transpose(loadedLattice).  One path for every cell, as
    #   in the engine (4b.3): the cell mode is not an argument.
    Lc   = transpose(convLattice)
    L    = transpose(loadedLattice)
    T    = matmul(inverse(Lc), L)           # r_conv = T * r_loaded
    Tinv = inverse(T)

    recipOps = []
    for each Rconv in convAbcPointOps:
        # Direct-space op in the loaded basis: ordinary similarity
        #   (covariant fractional coords), DESIGN 2.7.
        Rloaded = matmul(Tinv, matmul(Rconv, T))
        # Keep the operation only if the loaded lattice has it:
        #   every entry within 1.0e-6 of a whole number, the same
        #   test and the same tolerance as the engine (4b.3).
        if Rloaded is not a matrix of whole numbers:
            continue
        Rloaded = the whole numbers themselves
        # Reciprocal-space twin: inverse transpose (contravariant),
        #   DESIGN 2.7.  This is what the mesh folds under.  The
        #   inverse of a whole-number matrix of determinant +/-1 is
        #   again one, so round it to clean the inversion.
        Rrecip  = round(transpose(inverse(Rloaded)))
        recipOps.append(Rrecip)

    # 4c.1 union-find over the reciprocal ops' off-diagonal
    #   couplings gives the axis classes.
    return computeAxisClasses(recipOps, len(recipOps))
```

An operation whose `Rloaded` is not a matrix of whole numbers is
one that the loaded lattice does not have (DESIGN 2.7), and it is
left out, exactly as the engine leaves it out, so that the two
compute the classes from the same operations.  For a single cell
none is left out.  A cell that lacks the symmetry its space group
claims is not caught here; it is caught by the engine's
orthogonality check when the run starts (4b.3).

Callers pass the lattice that the engine will load.  The two
callers are the climb's seeding in `build_initial_potentials.py`
and the tests; both hold a loaded `StructureControl`, whose
`real_lattice` already includes the supercell.

**Validation against the runtime.**  The producer's classes must
match the ones imago resolves for the same cell, or the climb
would seed and step a differently-coupled ladder than imago
integrates.  To make the agreement checkable rather than
asserted, imago's mesh emit (4d.5) also prints its resolved
`abcRecipPointOps`-derived class vector as `RESOLVED_KP_CLASSES`;
a producer self-test runs `axisClassesForCell` on a spread of
seed cells (cubic, hexagonal `full`, and a `prim` reduction) and
asserts it reproduces that emitted vector.  The emit is a
validation hook, not a runtime dependency -- the climb never
reads it back, since it needs the classes before the first run.

---

