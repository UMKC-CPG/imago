### Phase D -- Density-based k-point input (DESIGN 3)

- [x] C11. Add `-kpd`, `-scfkpd`, `-pscfkpd` CLI options to
  makeinput.py argument parser (DESIGN 3.1)
- [x] C12. Add `_write_density_kp_file()` to makeinput.py that
  writes style-code-2 k-point files directly (DESIGN 3.4)
- [x] C13. Modify `_make_kp()` in makeinput.py to dispatch
  between mesh mode (makeKPoints) and density mode
  (direct write); all-or-nothing (DESIGN 3.2, 3.3)
- [x] C14. Handle summary output for density mode (print
  density value instead of kp count) (DESIGN 3.5)
- [x] C15. Validate end-to-end: makeinput.py -kpd produces
  a file that imago readKPoints correctly parses as
  style code 2
- [x] C16. Embed point group operations in style-code-2
  kpoint file (_extract_point_ops + updated writer)
- [x] C17. Read point group ops in readKPoints style-2
  branch (NUM_POINT_OPS + POINT_OPS labels)
- [x] C18. Port computeRecipPointOps into kpoints.f90
  (convert abc point ops to reciprocal-space)
- [x] C19. Port IBZ mesh folding into initializeKPointMesh
  (foldMesh algorithm from makeKPoints)
- [x] C20. Wire computeRecipPointOps call into
  initializeKPoints style-2 path
- [x] C21. Validate IBZ reduction: compare density-mode
  kpoint count against makeKPoints for same mesh
- [ ] C151. Recompute every stored result keyed on an ODD-count
  k-point mesh after the mesh convention change of 2026-08-16
  (DESIGN 3.9, `k = (m + s)/n` with no `-1/2` offset;
  `dev/campaigns/debug.md` BUG-022). Under the old formula an odd-count
  mesh with shift 0 was Gamma-FREE and with shift 1/2 was
  Gamma-containing; the same keys now name the opposite point
  sets, so their stored numbers no longer describe what the
  key produces. Even-count meshes are unaffected (same point
  set, representatives moved by a reciprocal lattice vector;
  agreement to the 8th-9th digit). Affected stores: the
  convergence-ladder baselines under `jobs/` and every
  guidance-database entry whose mesh has an odd count
  (`guidance_db.py`; check whether the entry's mesh key
  records the shift, and treat any odd-count entry as stale
  regardless). Also re-derive any recorded "Gamma" result that
  was produced by the complex binary before the change: it
  sampled (-1/2,-1/2,-1/2). Programmer's ruling 2026-08-16:
  recompute, do not migrate.

