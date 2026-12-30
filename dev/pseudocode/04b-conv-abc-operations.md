## 4b. Conv-abc On-Disk Operations and Lattice
       Conjugation (DESIGN 2.7)

Symmetry operations cross two boundaries on the way from
the space-group database to `buildAtomPerm`: a producer-
side write step in `makeinput.py` that emits each
operation in its native conventional-cell-abc fractional
form (the spaceDB convention) into the kp file, and a
consumer-side step in imago (Fortran) that conjugates
those conv-abc operations into the basis of the lattice
currently loaded in O_Lattice (full conventional cell or
primitive reduction, depending on the skeleton's `full`
/ `prim` flag, and either of them repeated by the
skeleton's `supercell` line).  The on-disk format also
carries two small metadata blocks -- `CONV_LATTICE`
(the conventional-cell matrix in Bohr) and `CELL_MODE`
(`full` or `prim`).  The first gives the consumer what
it needs to form the change-of-basis matrix; the second
is a record of what the skeleton asked for and selects
nothing.  Both boundaries live behind `realVectors`-
type lattice matrices and require no special-casing by
cell type, centering, full-vs-prim mode or supercell.
The consumer keeps an operation only if the loaded
lattice has it (4b.3).  See DESIGN 2.7 for the
motivation and full background.

### 4b.1 Writer Additions (makeinput.py kp-file writer)

The previous design used a producer-side similarity
helper (`_to_cartesian_ops`) that converted spaceDB
operations into a Cartesian xyz intermediate before
writing.  Under the new design that helper is removed:
each spaceDB operation is written into the kp file
exactly as it appears in `share/spaceDB/<sg>` -- three
rotation lines plus one translation line per operation
-- with no producer-side math applied to the matrix
entries or fractional translations.

Two small additions accompany the existing block of
operation lines: `CONV_LATTICE` and `CELL_MODE`.

```
function writeKPointSymmetryBlock(point_ops, frac_trans,
                                  conv_lattice,
                                  cell_mode):
    # point_ops, frac_trans:  conv-abc fractional
    #     entries lifted straight from
    #     share/spaceDB/<sg>
    # conv_lattice:           sc.full_cell_real_lattice,
    #     the conventional-cell snapshot captured at the
    #     top of apply_space_group() before any
    #     primitive reduction may overwrite the
    #     in-memory lattice
    # cell_mode:              'full' or 'prim' from the
    #     skeleton's lattice-mode flag

    write 'POINT_OPS', numPointOps
    for each (R_conv_abc, t_conv_abc) in
            (point_ops, frac_trans):
        write 3 rows of R_conv_abc (one per line)
        write the 3-component t_conv_abc on a 4th line

    # New: emit the conventional lattice in Bohr so the
    # consumer can form M_loaded^{-1} * M_conv without
    # carrying implicit cell-choice knowledge.
    write 'CONV_LATTICE'
    write 3 rows of conv_lattice (Bohr)

    # New: emit the cell-mode flag as a record of what
    # the skeleton asked for.  The consumer does not
    # select a path from it.
    write 'CELL_MODE'
    write cell_mode    # 'full' or 'prim'
```

The `POINT_OPS` block is byte-identical to the spaceDB
entries for every cell type (cubic, hex, monoclinic,
triclinic, ...); only `CONV_LATTICE` and `CELL_MODE`
are new on-disk content.

**A mirrored supercell gets the identity alone.**  A
supercell that mirrors alternate copies along an axis
is not the crystal the space group describes (DESIGN
2.7), so its operations are the identity and nothing
else.  The rule is stated once, in a method of
`StructureControl`, because two callers need the
operations of a loaded cell and must not differ: the
k-point writer (`_make_kp`, through
`_extract_point_ops`) and the accessor `point_ops()`
that the mesh climb uses (4c.7).  Both take what this
method returns:

```
function operationsForLoadedCell(sc):
    # A method of StructureControl; sc is the loaded
    #     cell.  Returns (rotations, translations) in
    #     the on-disk conventional-abc form.
    # sc.supercell[axis]: repeat count along a, b, c.
    # sc.sc_mirror[axis]: whether alternate copies along
    #     that axis are reflected.  A mirror flag on an
    #     axis that is not repeated does nothing
    #     (apply_supercell skips an axis whose count is
    #     1), so it does not count here.
    mirrored = any axis with sc.supercell[axis] > 1
                         and sc.sc_mirror[axis]
    if mirrored:
        return ([identity 3x3], [(0, 0, 0)])
    return read_conv_abc_point_ops(sc.space_group_db,
                                   sc.space_group_name)
```

`_make_kp` prints one line when the supercell is
mirrored, saying that the k-point files carry the
identity only, so that the loss of symmetry reduction
is not a surprise.

A supercell that is not mirrored needs nothing from the
writer: the operations, `CONV_LATTICE` (the one
conventional cell, captured before `apply_supercell`
runs) and `CELL_MODE` are written exactly as for a
single cell, and the consumer does the rest.

### 4b.2 Reader Additions (imago readKPoints)

For style codes 1 and 2, the imago Fortran reader parses
the existing operations block into the renamed arrays
`convAbcPointOps(3, 3, numPointOps)` and
`convAbcFracTrans(3, numPointOps)` -- same on-disk
layout as before, only the destination array names
change to reflect the basis the entries live in.  Two
new parse steps follow the operations block:

```
function readKPointSymmetryBlock(file):
    # Existing: POINT_OPS plus per-operation
    # translation.
    read 'POINT_OPS', numPointOps
    for i = 1 to numPointOps:
        read 3 rows into convAbcPointOps(:,:,i)
        read 3-vector into convAbcFracTrans(:,i)

    # New: conventional-cell matrix (Bohr), 3 rows.
    read 'CONV_LATTICE'
    read 3 rows into convLattice(:,:)

    # New: cell-mode flag, single string token.
    read 'CELL_MODE'
    read string into cellMode    # 'full' or 'prim'

    return (numPointOps, convAbcPointOps,
            convAbcFracTrans, convLattice, cellMode)
```

Style code 0 still synthesizes identity-only operations
in memory and does not require the new blocks; `cellMode`
defaults to `full` and `convLattice` defaults to the
loaded cell, written in the layout of the block it
stands in for -- one lattice vector per ROW, which is
`transpose(realVectors)` -- so that the change of basis
of 4b.3 is the identity for that path.

### 4b.3 Consumer-Side Lattice Conjugation
       (imago Fortran)

Run inside `initializeKPoints` once per kp-file load,
right after `readKPoints` deposits the on-disk
operations into `convAbcPointOps` / `convAbcFracTrans`
and the metadata into `convLattice` / `cellMode`.  Two
siblings:

```
function computeRealPointOps(numPointOps,
                             convAbcPointOps,
                             convAbcFracTrans,
                             convLattice,
                             realVectors):
    # Conjugate conv-abc operations into the basis of
    # the loaded real lattice for use by buildAtomPerm.
    # Let L (= realVectors) and Lc be the loaded and
    # conventional lattices with vectors as COLUMNS.
    # convLattice stores Lc's vectors as ROWS, so
    # Lc = transpose(convLattice).  The change of basis
    # carrying loaded fractional to conv fractional is
    #   T          = Lc^{-1} * L         (r_conv = T r_loaded)
    # Direct-space coordinates are covariant, so:
    #   R_loaded   = T^{-1} * R_conv * T
    #   t_loaded   = T^{-1} * t_conv
    #
    # ONE PATH FOR EVERY CELL.  T is formed from the two
    # lattices and cellMode is not consulted.  T is the
    # identity for the conventional cell, the centering
    # matrix for a primitive reduction, and carries the
    # repeat counts as well when a supercell was applied.
    #
    # AN OPERATION IS KEPT ONLY IF THE LOADED LATTICE HAS
    # IT (DESIGN 2.7).  That is so exactly when R_loaded
    # is a matrix of whole numbers.  A supercell with
    # unequal counts fails this for some operations; a
    # single cell and a supercell with equal counts on a
    # cubic cell fail it for none.
    wholeNumberTol = 1.0e-6
        # Far above the round-off of the conjugation
        # (about 1e-12, set by the 12 decimals of the
        # CONV_LATTICE block) and far below the smallest
        # departure a dropped operation shows (an entry
        # of 1/n or n for a repeat count n, so at least
        # 1/n away from a whole number for any n that a
        # cell could hold).

    numOpsOnFile = numPointOps
    allocate abcRealPointOps(3, 3, numOpsOnFile)
    allocate abcRealFracTrans(3, numOpsOnFile)

    T     = inverse_3x3(transpose(convLattice)) * realVectors
    T_inv = inverse_3x3(T)

    numKept = 0
    for i = 1 to numOpsOnFile:
        R_loaded = T_inv * convAbcPointOps(:,:,i) * T
        nearest  = nint(R_loaded)       # entry by entry
        if max(abs(R_loaded - nearest)) > wholeNumberTol:
            cycle                       # not kept
        numKept = numKept + 1
        # Store the whole numbers themselves, so that the
        # kept operation is exact in every cell mode.
        abcRealPointOps(:,:,numKept) = nearest
        abcRealFracTrans(:,numKept)  =
            T_inv * convAbcFracTrans(:,i)
        # Move the on-disk forms down beside it, so that
        # index k means the same operation in all four
        # arrays.  numKept <= i, so nothing still to be
        # read is overwritten.
        convAbcPointOps(:,:,numKept) = convAbcPointOps(:,:,i)
        convAbcFracTrans(:,numKept)  = convAbcFracTrans(:,i)

    # The identity is the first operation of every
    # space-group file and is always a matrix of whole
    # numbers, so it is always kept and stays first.
    # initializeKPointMesh relies on that (it records
    # operation 1 for each irreducible point).
    if numKept == 0 or abcRealPointOps(:,:,1) /= identity:
        stop 'computeRealPointOps: the identity is not the
              first operation kept'

    numPointOps = numKept
    # The arrays keep their allocated size (numOpsOnFile);
    # every reader indexes them 1..numPointOps, and
    # cleanUpKPoints releases them whole.

    write to unit 20:
        " Point group operations kept: <numKept> of
          <numOpsOnFile>"
    if numKept < numOpsOnFile:
        write to unit 20, on the lines that follow:
            "The loaded cell does not have the others."
            "This is expected for a supercell with unequal"
            "repeat counts. For any other cell it means"
            "that the CONV_LATTICE of the kpoint file does"
            "not belong to the cell that was loaded."

    return (numPointOps, abcRealPointOps, abcRealFracTrans)
```

The translation of a kept operation is not tested and is
not rounded.  For a supercell it is the on-disk
translation divided by the repeat counts (0.25 becomes
0.125 in a doubled cell), and `buildAtomPerm` compares
positions within its own tolerance.

A wrong cell is not hidden by the dropping.  Without a
supercell `T` is the identity or a centering matrix,
`R_loaded` is then a matrix of whole numbers whatever
the cell lengths and angles are, nothing is dropped, and
the operation reaches the orthogonality check of
`computeXyzPointOps` (PSEUDOCODE 21.2), which stops the
run if it is not a rigid motion of the loaded cell.

```
function computeRecipPointOps(numPointOps,
                              abcRealPointOps):
    # Build the reciprocal-space operations for IBZ
    # folding.  k-point (reciprocal) coordinates are
    # contravariant -- the dual of the covariant direct
    # coordinates -- so the reciprocal representation of
    # an operation is the INVERSE TRANSPOSE of its
    # direct-space representation:
    #   R_recip = (R_real)^{-T}
    # This consumes the abcRealPointOps already built by
    # computeRealPointOps (which therefore must run
    # first) and needs no lattice matrices of its own.
    allocate abcRecipPointOps(3, 3, numPointOps)

    for i = 1 to numPointOps:
        abcRecipPointOps(:,:,i) =
            transpose(inverse_3x3(abcRealPointOps(:,:,i)))

    return abcRecipPointOps
```

`computeRealPointOps` runs in every style-code branch
(style 0 sets up a trivial identity op; styles 1 and 2
read real symmetry from the kp file).
`computeRecipPointOps` runs only for styles 1 and 2
(IBZ folding) and must be called AFTER
`computeRealPointOps`.  No routine branches on `full`
versus `prim`.

### 4b.5 Seam Inventory for the Kept Operations

4b.3 changes `numPointOps` after it was read.  Every
quantity that depends on the count, where it comes from
and when:

| Quantity | Set by | When | Read by |
| --- | --- | --- | --- |
| `numPointOps` (on file) | `readKPoints`, from `NUM_POINT_OPS`; style 0 sets 1 in `initializeKPoints` | input parsing, before the lattice is initialized | only the allocations of `convAbcPointOps`, `convAbcFracTrans` in the same routine |
| `convAbcPointOps`, `convAbcFracTrans` | `readKPoints` (allocates and fills) | same | `computeRealPointOps` only |
| `convLattice` | `readKPoints` (rows = vectors); style 0: `initializeKPoints` | same | `computeRealPointOps` only |
| `realVectors` | `O_Lattice` (columns = vectors) | before `initializeKPoints` | `computeRealPointOps`, `computeXyzPointOps` |
| `numPointOps` (kept) | `computeRealPointOps` | first call in each style branch of `initializeKPoints` | everything below |
| `abcRealPointOps`, `abcRealFracTrans` | `computeRealPointOps` (allocates) | same | `computeRecipPointOps`, `computeXyzPointOps`, `buildAtomPerm` |
| `abcRecipPointOps` | `computeRecipPointOps` (allocates by `numPointOps`) | next call | `computeAxisClasses`, `initializeKPointMesh`, the star routines |
| `xyzRealPointOps` | `computeXyzPointOps` (allocates by `numPointOps`) | next call | optical unfolding (PSEUDOCODE 21) |
| `atomPerm`, `invAtomPerm` | `buildAtomPerm`, `buildInvAtomPerm` (allocate by `numPointOps`) | `imago.F90`, after `initializeKPoints` | partial properties |
| `fullKPToIBZOpMap` | `initializeKPointMesh` | after the three routines above | unfolding; holds indices 1..`numPointOps` |

What follows from it:

- **Nothing reads the count between `readKPoints` and
  `computeRealPointOps`** except the two allocations, so
  reducing it there reaches every consumer.  `dos.F90`,
  `optc.F90` and `optcSpectra.F90` import `numPointOps`
  and use it long after.
- **`computeRealPointOps` is the first of the chain in
  all three style branches**, so the routines after it
  allocate by the kept count without change.
- **Every process does the same.**  `kpoints.f90` holds
  no message passing: each process reads the k-point
  file and runs `initializeKPoints` itself.  The test is
  the same arithmetic on the same numbers, so every
  process keeps the same operations in the same order.
- **Both k-point files of a run are treated alike.**
  `initializeKPoints` runs once for the self-consistent
  file and once for the one that follows, and
  `cleanUpKPoints` releases the arrays between.
- **No stored file holds the count.**  Nothing sized by
  `numPointOps` is written to an HDF5 file, so a restart
  cannot meet a count from before the change.

### 4b.6 Acceptance

Run under `jobs/claude/supercell_symmetry/`.

1. **Nothing moves where nothing was wrong.**  The
   reference runs give the same output files as before
   the change.  The one permitted difference is in runs
   with a primitive cell, whose `R_loaded` held
   round-off of about 1e-12 and now holds whole numbers;
   any difference is to be shown and explained, not
   waved through.
2. **The four cases that ran before still agree with
   their identity-only reference**: silicon `prim 1 1
   1`, `prim 2 2 2`, `prim 2 1 1`, `full 1 1 1`, on a
   2 x 2 x 2 mesh with no shift (BUG-039 has the
   energies).
3. **The two cases that stopped now run and agree with
   their identity-only reference**: `full 2 2 2` and
   `full 2 1 1`.
4. **The counts are as predicted.**  48 of 48 kept for
   every case with equal counts; 16 of 48 for `full 2 1
   1` (the operations of the cube that send the doubled
   axis to plus or minus itself).  `prim 2 1 1` keeps
   fewer than 48; its number is to be worked out by hand
   before the run and compared.
5. **A cell without cubic axes.**  One hexagonal or
   trigonal structure of the reference set, repeated `2
   2 1` and `2 1 1`, each against its identity-only
   reference.
6. **A mirrored supercell** (`supercell 2 1 1  1 0 0`)
   writes one operation and runs.
7. **The Python twin agrees** (4c.7): for each case
   above `axis_classes_for_cell` returns the classes
   that the run prints as `RESOLVED_KP_CLASSES`.

---

