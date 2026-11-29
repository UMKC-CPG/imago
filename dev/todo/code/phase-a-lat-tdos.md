### Phase A -- LAT TDOS (eigenvalues only)

- [x] C1a. Save fullKPToIBZKPMap from initializeKPointMesh
  IBZ folding (preserve kPointTracker as module data)
- [x] C1b. Move generateTetrahedra call from readKPoints
  to initializeKPoints (after mesh is built)
- [x] C1c. Complete generateTetrahedra in kpoints.f90
  (PSEUDOCODE 1)
- [x] C2. Compute tetraVol in initializeKPoints after
  lattice initialization (DESIGN 1.2)
- [x] C3. Implement computeTDOS_LAT in dos.F90 using
  fullKPToIBZKPMap for eigenvalue unfolding (PSEUDOCODE 2)
- [x] C4. Validate LAT TDOS against Gaussian broadening at
  high k-point density
- [x] C4a. Add Bloechl's curvature correction to the corner
  integration weights (DESIGN 1.3.1; PSEUDOCODE 3a).
  DONE 2026-07-31.
  `bloechlCornerCorrection` in `mathSubs.f90` returns the four
  `dw_i`; `computeElectronPopulation_LAT` adds them to the
  weights at the accumulation step.  One insertion point covers
  both consumers, because `populateLAT` and the
  bond/effective-charge path both fill the same array through
  that routine.
  **Scope, corrected twice.**  The entry originally named
  `computeTDOS_LAT`, the one consumer the correction does NOT
  reach: the DOS uses `cornerDOSWt_LAT`, the energy derivative
  dw/dE, and eq. 22 corrects `w`.  It was then widened here to
  "all three consumers", which was also wrong for the same
  reason.  It reaches the two that evaluate cumulative
  integration weights.  A DOS correction is a separate question
  nothing has answered.
  **Measured, not asserted.**  Three si_cmce ladders, same
  manifest, one variable at a time (README beside the ladders):
  Gaussian converges at [15,15,13] / 448 k-points; uncorrected
  LAT does not converge and hits the ceiling at 720; corrected
  LAT converges at [14,14,13] / 392 -- a LOWER density than
  Gaussian, which is the accuracy-at-coarse-meshes claim the
  correction exists to make.
  The verdict is the weaker evidence, since all three rest on a
  flatness test over a plateau whose scatter is near the
  threshold.  The strong evidence is cross-scheme agreement:
  from ~48 k-points up, corrected LAT tracks Gaussian to within
  +/-0.0006 eV/atom, while uncorrected LAT sat +0.0084 away at
  504 and was still moving.  Two approximations to the same BZ
  integral must converge to each other; with the correction they
  do, and that test is independent of the flatness rule.
  The correction's size falls from -0.040 eV/atom at 12 k-points
  to -0.0094 at 504, as a finite-mesh correction should, and it
  resolves most of the C138(e) gapped-mesh puzzle.
  **Verified invariants.**  A throwaway harness over 7
  tetrahedron shapes (including two-fold, three-fold and total
  degeneracy) x 201 energies: the four terms sum to zero to
  5.6e-17, so the electron count and the Fermi search are
  untouched; the correction is exactly zero at all 609
  out-of-range samples, which is what leaves gapped systems
  alone; the sign follows `(epsBar - eps_i)` everywhere.  The
  harness is not in the build -- see C138(d), there is still no
  Fortran test suite to put it in.
  **The citation, settled.**  This entry and DESIGN's reference
  list both said "eqs. 22-24", which reads as three equations
  owed and cost a round of hedging in the code and the design.
  Checked against the paper 2026-07-31: the correction is eq. 22
  alone.  Equations 23 and 24 compare the true Fermi surface
  against the interpolated polyhedral one -- an assessment the
  paper makes, not a formula Imago computes.  The bibliography
  now says so, so the range cannot mislead the next reader.
  **Left open.**  The correction on a genuine insulator, where
  it should vanish identically rather than merely become small.
  si_fd-3m at a COARSE mesh is the cheap check, and it doubles
  as the diagnostic C138(e) still wants.

