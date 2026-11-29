### Phase F -- Atom permutation fix (DESIGN 2.4)

- [x] C26. Save fullKPToIBZOpMap in initializeKPointMesh
  folding loop: store operation index m when a match
  is found, store 1 (identity) for IBZ representatives
  (PSEUDOCODE 5) -- also renamed fullToIBZMap to
  fullKPToIBZKPMap across kpoints.f90, dos.F90, and
  populate.F90 for consistency with design docs
- [x] C27. Implement buildAtomPerm in atomicSites.f90:
  build atomPerm(numPointOps, numAtomSites) from point
  group operations and fractional atom positions
  (PSEUDOCODE 4) -- data and builder both in
  O_AtomicSites; imports abcPointOps from O_KPoints
- [x] C28. Wire buildAtomPerm call into imago.F90 (not
  initializeKPoints, to avoid circular dependency
  between O_AtomicSites and O_KPoints) for style
  codes 1 and 2, in both SCF and PSCF paths
- [x] C29. Corrected Q* accumulation in computeBond:
  buffer per-atom projection per IBZ kpoint, then
  distribute across star via atomPerm (PSEUDOCODE 6).
  Also applies same star distribution to
  atomOrbitalCharge (per-atom, per-QN_l). Unified
  code path for all style codes: style code 0 now
  sets up trivial identity IBZ maps in kpoints.f90
  (numPointOps=1, identity abcPointOps, identity
  fullKPToIBZKPMap/OpMap) so buildAtomPerm and star
  distribution work without special-casing
- [x] C30. Corrected bond order accumulation in
  computeBond: buffer per-pair overlap per IBZ kpoint
  in ibzBondProj, then distribute across star via
  atomPerm with both atom indices permuted
- [x] C31. Validate: run KNbO3 with IBZ and verify that
  symmetry-equivalent atoms produce identical Q* and
  bond order -- confirmed correct

#### Phase F follow-up -- Basis-invariant on-disk operations (DESIGN 2.7)

Surfaced when diamond/prim (Fd-3m reduced to its
primitive rhombohedral cell) tripped
`buildAtomPerm: no atom match found`.  Root cause:
spaceDB operations were stored in conventional-cell-abc
form, but the loaded lattice after primitive reduction
was the primitive cell, so the matrix-vector product
inside buildAtomPerm mixed two bases.  Same latent issue
applied to every non-cubic system in either full or
prim mode.  Resolution: move the basis change to the
kp-file boundary -- makeinput.py emits Cartesian xyz
operations; imago conjugates into whatever cell ended
up loaded.  See DESIGN 2.7 + PSEUDOCODE 4b.

- [x] C31a. Add `full_cell_real_lattice` to
  StructureControl: declared in `__init__` next to
  `full_cell_mag` and friends, documented in the class
  docstring's "Lattice parameters" section, snapshotted
  at the top of `apply_space_group()` before any other
  state changes, and propagated through the existing
  Angstrom-to-Bohr conversion in `_convert_a_to_au` so
  it stays in sync with `real_lattice` units
  (structure_control.py, makeinput.py)
- [x] C31b. Add `_to_cartesian_ops` helper in
  makeinput.py to convert spaceDB operations (rotations
  and translations) from conventional-cell-abc to
  Cartesian xyz via the standard similarity transform.
  Wired into both density-mode and mesh-mode call sites
  in `_make_kp` between `_extract_point_ops` and the
  kp-file writer.  Includes plain-Python 3x3 helpers
  (`_matmul_3x3`, `_matvec_3x3`, `_transpose_3x3`,
  `_inv_3x3`) -- no numpy dependency
  (PSEUDOCODE 4b.1, DESIGN 2.7)
- [x] C31c. Add `computeRealPointOps` to kpoints.f90 as
  real-space sibling of `computeRecipPointOps`.  Emits
  `abcRealPointOps` and `abcRealFracTrans` in the
  basis of the lattice currently in O_Lattice.  Called
  unconditionally from every style-code branch of
  `initializeKPoints` so consumers can stay branch-free
  (PSEUDOCODE 4b.2, DESIGN 2.7)
- [x] C31d. Rename `abcPointOps` -> `xyzPointOps` and
  `abcFracTrans` -> `xyzFracTrans` across kpoints.f90
  to reflect the new on-disk Cartesian convention.
  Tightened docstrings on both compute siblings and on
  the readKPoints style-1 / style-2 branches.
- [x] C31e. Switch `buildAtomPerm` to consume
  `abcRealPointOps` / `abcRealFracTrans` instead of
  the raw `xyzPointOps` / `xyzFracTrans`.  Operations
  and atom positions now agree on basis (whichever cell
  ended up loaded) and the matrix-vector product is
  meaningful (atomicSites.f90)
- [x] C31f. Validate: diamond/prim (227_a / prim) runs
  through buildAtomPerm and completes SCF.  Confirmed
  by user 2026-05-13.

#### Phase F follow-up -- SYBD path bypasses atomPerm (DESIGN 2.6)

Surfaced when diamond/prim was rerun with `-pscfsybd`
and crashed at atomicSites.f90:357 with
`Array bound mismatch for dimension 1 of array
'abcatompos' (3/1)`.  Root cause: the SYBD branch of
`initializeKPoints` calls `makePathKPoints` and skips
all of the point-ops setup (numPointOps assignment,
xyzPointOps/xyzFracTrans allocation,
computeRealPointOps), leaving `abcRealPointOps` and
`abcRealFracTrans` unallocated.  But `setupSCF` and
`intgPSCF` then called `buildAtomPerm` unconditionally
-- a Phase F wiring gap from C28.  Resolution: skip
`buildAtomPerm` / `buildInvAtomPerm` under SYBD.  Band
structure is per-k eigenvalues along a 1-D path; no
shell-summed quantities to unfold; the future partial-
decomposition path is direct (per-atom projection at
the very k-point being plotted) and will not need
atomPerm either.  See DESIGN 2.6.

- [x] C31g. Guard `buildAtomPerm` and `buildInvAtomPerm`
  in setupSCF with `if (doSYBD_SCF /= 1)`, and the
  matching pair in intgPSCF with `if (doSYBD_PSCF /= 1)`.
  Added `doSYBD_SCF` to the `O_CommandLine` use clause
  in setupSCF (already imported in intgPSCF).  Comment
  blocks at both call sites explain why SYBD does not
  need the table (imago.F90).
- [x] C31h. Document the SYBD-path bypass in DESIGN 2.6
  alongside the existing style-code-0 warning, including
  the consumer audit (computeBond / LAT-PDOS channel
  permutation are both already gated by `doBond_*` /
  `doDOS_*`) and the failure mode for the unsupported
  `-sybd + -bond` or `-sybd + -dos` combinations.
- [ ] C31i. Validate: rerun diamond/prim with
  `-pscfsybd` and confirm it completes through
  `bandPSCF` and `printSYBD` (job at
  jobs/c/diamond/prim).
- [ ] C31j. (Follow-up, optional) Add an explicit early
  refusal in `Imago` when `doSYBD_*` is combined with
  `doBond_*` or `doDOS_*`, so the user gets a clear
  message instead of an unallocated-`atomPerm` crash
  downstream.  Defer until a real user actually hits
  that combination; current behavior already fails
  loudly rather than silently producing wrong answers.

#### Phase F follow-up #2 -- Conv-abc on-disk redesign (DESIGN 2.7 revised)

Iterated on the C31 fix.  The Cartesian-xyz on-disk
intermediate worked but pushed a similarity transform onto
the producer side and put numerical values on disk that no
longer traced back to `share/spaceDB/<sg>`.  Reworked the
boundary so the on-disk operations are byte-identical to
spaceDB conv-abc entries and the conjugation happens
entirely on the consumer side via
`C = invRealVectors^T * convLattice`.  Identity shortcut in
`full` mode (M_loaded == M_conv => C = I => copy through)
keeps the common case branch-free.

- [x] C52a. Revise DESIGN 2.7 to make conv-abc the on-disk
  form; document M_conv / CONV_LATTICE / CELL_MODE, the
  consumer-side C and identity shortcut, and a
  "Diagnostic history" paragraph that records the
  Cartesian-xyz iteration this supersedes
- [x] C52b. Update ARCHITECTURE.md kpoints section: rename
  the on-disk arrays to `convAbcPointOps` /
  `convAbcFracTrans`; document the new CONV_LATTICE /
  CELL_MODE storage and the C-based transform with the
  full-mode identity shortcut
- [x] C52c. Rewrite PSEUDOCODE 4b end-to-end: 4b.1 writer
  near-passthrough (spaceDB ops emitted verbatim plus new
  metadata blocks), new 4b.2 reader additions, 4b.3
  consumer-side conjugation with C and identity shortcut
- [x] C52d. makeinput.py: drop `_to_cartesian_ops` and its
  plain-Python 3x3 helpers (`_matmul_3x3`, `_matvec_3x3`,
  `_transpose_3x3`, `_inv_3x3`); pass `conv_lattice` and
  `cell_mode` through `_write_mesh_kp_file` /
  `_write_density_kp_file`; emit the new `CONV_LATTICE` /
  `CELL_MODE` blocks in `_write_point_ops_block`.
  `POINT_OPS` values are now byte-identical to
  `share/spaceDB/<sg>`
- [x] C52e. kpoints.f90: rename `xyzPointOps` ->
  `convAbcPointOps` and `xyzFracTrans` ->
  `convAbcFracTrans` (reverting C31d's direction); add
  module-level `convLattice(3,3)` and `cellMode`; parse
  the new blocks in the style-1 and style-2 branches of
  `readKPoints`; default `cellMode='full'` and
  `convLattice=realVectors` in the style-0 trivial-
  identity setup; rewrite `computeRealPointOps` and
  `computeRecipPointOps` around
  `C = invRealVectors^T * convLattice` with the full-
  mode identity-shortcut copy path; add a private
  `invert3x3` helper for `C^{-1}`
- [x] C52f. Validate: clean build, full/prim agreement on
  decomposition properties (the physics test for the
  shortcut + conjugation paths producing identical
  results).  Confirmed by user 2026-05-18.

