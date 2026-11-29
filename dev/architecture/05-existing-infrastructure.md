## 5. Key Existing Infrastructure

These elements exist in the code and are leveraged by
the current design:

- `kPointStyleCode`: integer controlling how k-points
  are specified (kpoints.f90)
  - 0 = explicit list (legacy; not produced by
    makeinput; Imago emits a warning that
    decomposition properties may be incorrect)
  - 1 = axial counts + shift (mesh built internally;
    primary mode for `-kp` / `-scfkp` / `-pscfkp`)
  - 2 = minimum density + shift (mesh built internally
    via `computeAxialKPoints`; used by `-kpd` etc.)
- `kPointIntgCode`: integer read from input
  (0=Gaussian, 1=LAT) (kpoints.f90)
- `readKPoints`: reads the k-point input file; branches
  on `kPointStyleCode`. For style codes 1 and 2, reads
  point group operations into `convAbcPointOps` and
  `convAbcFracTrans` (conventional-cell-abc fractional
  form, written straight from `share/spaceDB/<sg>`),
  plus the `CONV_LATTICE` block (the conventional cell
  in Bohr) and the `CELL_MODE` flag (`full` or `prim`).
  See DESIGN 2.7 for the basis-invariance design.
  (kpoints.f90)
- `computeAxialKPoints`: converts `minKPointDensity`
  into `numAxialKPoints(:)` using `recipMag` and
  `recipCellVolume` (kpoints.f90)
- `initializeKPointMesh`: builds the uniform mesh from
  `numAxialKPoints` and `kPointShift`; when
  `applySymmetry=1`, folds the mesh to the IBZ using
  `abcRecipPointOps` and saves `fullKPToIBZKPMap`
  (kpoints.f90)
- `computeRecipPointOps`: conjugates the conv-abc point
  group operations in `convAbcPointOps` into the basis
  of whichever reciprocal lattice O_Lattice currently
  holds, using the composed change-of-basis matrix
  `C = invRealVectors^T * M_conv` (with `M_conv` read
  from the kp file's `CONV_LATTICE` block).  In `full`
  mode the `CELL_MODE` flag triggers an identity
  shortcut so the loop becomes a copy.  Output is
  `abcRecipPointOps` (kpoints.f90).  See DESIGN 2.7.
- `computeRealPointOps`: real-space sibling of
  `computeRecipPointOps`. Conjugates `convAbcPointOps`
  and `convAbcFracTrans` into the basis of the loaded
  real lattice using the same `C`, producing
  `abcRealPointOps` and `abcRealFracTrans` for
  `buildAtomPerm` (kpoints.f90, DESIGN 2.7).  Same
  full-mode identity shortcut as the reciprocal-space
  routine.
- `convAbcPointOps`, `convAbcFracTrans`: on-disk
  conventional-cell-abc fractional form of the symmetry
  operations read from the kp file (kpoints.f90).
  Values match `share/spaceDB/<sg>` entry-for-entry;
  the consumer-side conjugation rebases them into the
  loaded cell at runtime.
- `convLattice`, `cellMode`: conventional-cell matrix
  (Bohr) and `full`/`prim` flag read from the kp file's
  `CONV_LATTICE` and `CELL_MODE` blocks.  Together they
  give the consumer the information needed to form the
  change-of-basis matrix `C` and to decide between the
  identity shortcut and full conjugation (kpoints.f90,
  DESIGN 2.7).
- `abcRealPointOps`, `abcRealFracTrans`: symmetry
  operations expressed in the basis of the real lattice
  currently in O_Lattice (full conventional cell or
  primitive reduction).  Consumed by `buildAtomPerm`
  (kpoints.f90 / atomicSites.f90, DESIGN 2.7)
- `xyzRealPointOps`: the same operations in CARTESIAN
  form, `L R_abc L^-1` with the real lattice vectors as
  columns.  Needed because the momentum operator is a
  vector whose components mix under an operation, so
  unfolding an optical matrix element to a star member
  requires rotating it and not only permuting atoms.
  Built beside `abcRealPointOps` on the same branches,
  and therefore absent on the SYBD path and for k-point
  style code 0 (kpoints.f90, DESIGN 13.4)
- `sc.full_cell_real_lattice` (structure_control.py):
  snapshot of the conventional lattice captured before
  `apply_space_group()` may overwrite `sc.real_lattice`
  with a primitive reduction; sibling of
  `full_cell_mag` / `full_cell_angle`; same 1-indexed
  layout as `real_lattice`; written into the kp file's
  `CONV_LATTICE` block by the kp-file writer in
  `makeinput.py` (DESIGN 2.7).
- Note: an earlier iteration of this design used a
  producer-side `_to_cartesian_ops` helper to convert
  spaceDB operations to a Cartesian xyz intermediate
  on disk.  Under the current design the producer is a
  near-passthrough: spaceDB operations are written
  unchanged; the only added responsibilities are
  emitting `CONV_LATTICE` from `sc.full_cell_real_-
  lattice` and `CELL_MODE` from the skeleton flag.
  See DESIGN 2.7 for the diagnostic history.
- `generateTetrahedra`: tiles the full uniform mesh
  with tetrahedra, six for each of the box's long
  diagonals that are used, so 24 per sub-cube by
  default.  Cutting along all four is what makes the
  crystal point group carry the decomposition onto
  itself; `NUM_TETRA_DIAGONALS` in the k-point file
  selects 1 instead for runs that need only totals
  (DESIGN 1.2).  Uses `getIndexFromIndices` for
  periodic wrapping.  Called from
  `initializeKPoints` when `kPointIntgCode == 1`
  (kpoints.f90)
- Atom-resolved tetrahedron results are averaged over
  the point group before being written, using the
  permutation tables the unfolding already builds.
  This reaches the lattices the decomposition alone
  cannot (hexagonal, rhombohedral) and is on by
  default, controlled by `SYMMETRIZE_LAT_PARTIALS`
  in the k-point file alongside the two settings
  above, since averaging the result is equivalent to
  averaging the integration weights over the star
  (DESIGN 1.7)
- `getIndexFromIndices(a,b,c)`: converts mesh indices
  to the linear k-point index (kpoints.f90)
- `energyEigenValues(n, i, spin)`: fully in memory
  after SCF
- `recipCellVolume`, `invRealVectors`: available from
  O_Lattice after `initializeLattice`
- `atomSites(:)%cartPos`, `atomSites(:)%atomTypeAssn`:
  atom positions and type assignments from
  O_AtomicSites, available after input parsing

---

