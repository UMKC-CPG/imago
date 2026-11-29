## ELECTRIC POLARIZATION (Berry phase)

The polarization calculation (`mtop.F90`, the `-mtop` and
`-scfmtop` job types) predates the document chain and does not
give correct results. It was brought under the chain on
2026-11-28: VISION Goal 8, ARCHITECTURE 14, DESIGN 15 and
PSEUDOCODE 41. No source has been changed yet.

The entries below only name the increments. What each one
contains, and the checks that close it, are PSEUDOCODE 41.15
and DESIGN 15.15; an entry here is a pointer and not a
specification. Each increment is built and checked before the
next is started.

- [x] M0. Run `/refine` across VISION Goal 8, ARCHITECTURE 14,
  DESIGN 15 and PSEUDOCODE 41 and resolve what it finds,
  before any code is written. DONE 2026-11-28; every finding
  resolved. The last to be settled was the output categories:
  two general ones, `detail` and `trace`, in place of names
  specific to this property (ARCHITECTURE 12.3).
- [x] M1. The predecessor table and the determinant routine
  (PSEUDOCODE 41.3, 41.9). Changes no result. DONE 2026-11-28:
  `prevKPoint` in `kpoints.f90`, `determinantParts` in
  `matrixSubs.F90` (replacing the uncalled `matrixDet` there).
  Checked with two standalone drivers, not kept in the tree:
  the table against an independent definition on four meshes,
  and the routine against known determinants, including forced
  row exchanges, an exactly singular matrix and a product that
  underflows. Neither has a caller yet, and the engine itself
  was not rebuilt or run.
- [x] M2. The reference form of the k-overlap, every ordered
  atom pair (PSEUDOCODE 41.4). Closed by DESIGN 15.15 checks
  1, 2 and 4. DONE 2026-11-28: `gaussKOverlap` loops over
  every ordered pair, `saveKOverlapPair` in `intgSaving.F90`
  stores each one, and `valeCoreKO` holds the valence-core
  block.
  Checks, all passed. On the primitive integral
  `KOverlap2CIntg`, for all 256 pairs of angular functions:
  check 1 to 1e-15, check 2 to 1e-8 (a central difference, so
  limited by the step), check 4 to 1e-15, and an independent
  numerical quadrature at two finite steps to 1e-14, which
  DESIGN's list did not have and which retires the "only the
  s-s prefactor was read" caveat of DESIGN 15.14. On the
  assembled matrices, from the file of an `-mtop` run on a
  hydrogen-only H2 deck (no core, so the file holds the
  unprojected matrix): the on-site phase is -b.tau to 1e-15
  on every atom and axis, where the engine before this change
  gives +b.tau; and transpose(U(k)) equals U(-prev(k)) to
  2e-15, which is relation (B) of DESIGN 15.6 confirmed
  numerically from two independently computed atom orders
  (it failed by 1.4 before). A silicon deck, which has core
  states, runs through without error.
  NOT yet right, by design: the polarization itself. The
  projection (M3) and the stage (M4) are untouched, so a
  symmetric H2 molecule still reports about -0.5 C/m^2.
  One interim line: `gaussKOverlap` frees `valeCoreKO` itself
  after `ortho3Terms`, which neither consumes nor frees it.
  M3 moves that into `orthoKOverlap` as PSEUDOCODE 41.6 has
  it.
  Test material, not in the tree: decks under
  `jobs/mtop_m2/`, the engine built in `build/mtop-dev` and
  run through the overlay `jobs/mtop_dev_bin`.
- [x] M3. The two-k-point core projection (PSEUDOCODE 41.6,
  41.7). Closed by DESIGN 15.15 check 12.
  DONE 2026-11-28. `projectKOverlap` (`intgOrtho.F90`) and
  `orthoKOverlap` (`integrals3Terms.F90`) are new, and
  `gaussKOverlap` calls the latter in place of `ortho3Terms`.
  Checks, all on silicon (valeDim 26, coreDim 10, mesh 2x3x4):
  check 12 holds to 7e-15 at every k-point and axis, with the
  two-part test device of PSEUDOCODE 41.15 (zero step, each
  k-point its own predecessor) and a control that fails by
  0.17 when the valence-core block is zeroed. The routine
  alone agrees with the four-term expression of DESIGN 15.7
  to 3e-16 on random matrices with two different slabs, and
  differs by 1.7 from the form with the slabs exchanged. At
  the real step the projected matrix obeys the pair-order
  identity to 5e-15 and is not Hermitian (2.2). The hydrogen
  deck of M2 (no core states) reproduces M2's numbers.
  NOT covered by a numerical test: that the call in
  `orthoKOverlap` gives the bra the predecessor's slab and
  the ket the filing k-point's. Zero step, the identity and a
  rigid translation are all blind to exchanging them; it
  rests on reading the call. An independent finite-step
  reference would need the unprojected blocks written out.
  The test device is removed from the source. Codes 8 and 9
  of `ortho3Terms` now have no caller and wait for M7.
  Test material, not in the tree: decks under `jobs/mtop_m3/`.
- [x] M4. The polarization stage (PSEUDOCODE 41.8 to 41.13).
  Closed by DESIGN 15.15 checks 3 and 6 to 10. The first
  increment that produces a polarization. Check 6 is the one
  that BUG-010's closure rests on.
  DONE 2026-11-28. `mtop.F90` is rewritten
  (`computeMTOPPolarization`, `linkMatrix`, `combineStrings`,
  `wrapPhase`, `writeIonDetail`); `getAveragePhase` and the
  module's own `matrixDet` are gone; `O_Verboseness` has
  `detail` and `trace`. No file is written but the log and
  units 180/181. Results:
  - H2 molecule (no core, mesh 2x3x4): the electrons sit at
    the bond midpoint to ten digits and the total is zero to
    1e-18. The previous stage gave about -0.5 C/m^2.
  - Check 6, zincblende SiC (core states, 4 occupied states),
    rigid translation (0.03, 0.07, -0.05): every string
    changes by 2 pi * 4 * d to all printed digits, on mesh
    4x4x4 and on 1x4x4, where each string of axis 1 is the
    closing link alone. Check 7: the printed total is
    identical to nine digits.
  - Check 8: diamond Si gives zero to 1e-15 at meshes 4 and
    6; cubic KNbO3 gives half a quantum in each direction.
  - Checks 3 and 9, SiC, meshes 2, 4, 6, 8, 12: smallest
    |det| 0.44, 0.67, 0.79, 0.85, 0.92; total 3.2e-3,
    2.0e-3, 1.2e-3, 5.8e-4 of a quantum from mesh 4 on,
    falling toward the symmetric value of zero about as
    1/N^2. The coherence stays near 0.9993: the strings of
    SiC genuinely differ (standard deviation 0.037 rad), so
    it does not approach one, and DESIGN 15.15 check 9's
    wording on that point is too strong.
  - Check 10, cubic KNbO3 (a = 4.024 A, mesh 4x4x4, one atom
    moved 0.005 of the cell along c): slopes Nb +11.33,
    K +1.04, O along the Nb-O bond -8.52, O across it -1.94;
    their sum over the cell is -0.03, the other two
    directions do not move, +/- displacements are odd to
    seven digits, and 0.010 gives 11.14. On mesh 6x6x6 the Nb
    slope is 11.04. Published values are near 9.2, 0.8 to
    1.1, -6.6 to -7.0 and -1.7 to -2.4. So the pattern and
    the sum rule are right and the two large charges are
    about 20 % above the literature. NOT explained: the mesh
    trend is downward, and basis, exchange-correlation and
    the fitted potential were not varied.
  - The three accumulations agree to 4e-14 or better
    everywhere; none ever lacked a phase.
  - `-scfmtop` agrees with `-mtop` to seven digits; a
    spin-polarized run (xc code 150) writes two files and
    each channel is half of the unpolarized result.
  - An insulator test stop was seen working (silicon at
    SiC's lattice constant is a metal).
  Left for M7: `fullMatrixElementMult` (`matrixSubs.F90`)
  and `O_BLASZGERC` have no caller any more.
  Test material, not in the tree: decks under `jobs/mtop_m4/`.
- [x] M5. The half-cost form of the k-overlap, each atom pair
  once (PSEUDOCODE 41.5). Closed by DESIGN 15.15 check 5
  against M2.
  DONE 2026-11-28. `gaussKOverlap` visits each pair once and
  builds the partner block from the same integrals through
  `kOverlapPartnerPhaseFactors` and
  `kOverlapPartnerOriginShift` (`intgSaving.F90`). The
  reference form of M2 is kept under the build option
  `KOVERLAP_ALL_PAIRS`. Check 5, comparing every element of
  every stored matrix of both dataset families between the
  two forms: H2 1.5e-15; SiC 4x4x4 and 1x4x4 1.4e-14; KNbO3
  with Nb or O displaced 5e-15; SiC 16 atoms 1.0e-14; SiC 54
  atoms 1.8e-14. The polarizations are identical to all
  printed digits. The comparison is of the PROJECTED
  matrices, which is what the file holds; the four
  unprojected arrays were not dumped separately, and the
  hydrogen deck (no core states) is the one case where the
  stored matrix is the unprojected one.
  Time of the k-overlap stage, both dataset families, one
  core, reference then half-cost: KNbO3 5 atoms 64 k-points
  1.6 s, 1.8 s; SiC 16 atoms 8 k-points 2.3 s, 1.6 s; SiC 54
  atoms 2 k-points 7.7 s, 5.0 s. So the gain is about 1.5 on
  larger cells and nothing on a small cell with many
  k-points, where the stage is spent applying phase factors
  for every k-point and not computing integrals.
  Test material, not in the tree: decks under `jobs/mtop_m5/`
  and a reference-form engine in `jobs/mtop_ref_bin`.
- [x] M6. The rounding study of the three phase accumulations
  (DESIGN 15.8, check 11), then the removal of two of them.
  DONE 2026-11-28. Programmer's ruling after the measurement
  below: keep C, no need for the others. The stage now
  carries the sum of arguments alone, reduced into
  (-pi, +pi] after every link; forms A and B, their
  comparison columns and their arrays are gone from
  `mtop.F90`, and DESIGN 15.8 holds the table and the
  reasons. Four decks (H2, SiC translated, KNbO3 displaced,
  SiC spin-polarized) reproduce M4's numbers to all printed
  digits. DESIGN 15.15 check 9's sentence on the coherence
  was corrected on the same occasion.
  The measurement, as first recorded:
  Method: the test device of PSEUDOCODE 41.15 (the engine
  dumped its link matrices; a driver accumulated each string
  in double and in quadruple precision; quadruple A, B and C
  agree to 1e-30). The device is out of the source again.
  Worst error in radians of double A, B, C, along the
  direction with the long strings:
  - SiC 12x12x12 (4 states, 12 links): 2e-15, 3e-15, 2e-14
  - SiC 1x1x400 (4 states, 400 links): 1e-15, 2e-15, 1e-14
  - KNbO3 1x1x64 (18 states, 64 links): 2e-15, 7e-15, 6e-14
  - SiC 54 atoms 1x1x4 (108 states): 4e-13, 1e-12, 1e-12
  - KNbO3 40 atoms 1x1x8 (144 states): 7e-14, 3e-12, 2e-12
  - random links, 4 states, 10000 links: 2e-14, 2e-12, 7e-11
  - random links, 20 states, 10000 links: 4e-10, 1e-11, 9e-10
  - random links, 100 states, 1000 links: 1e-12, 5e-10, 2e-10
  Reading: every error is far below the mesh error of the
  method (1e-3 and up), so the choice cannot affect a result.
  A is the most accurate in all real cases, against DESIGN
  15.8's provisional expectation; C, the form in use, is the
  least accurate on long strings because its running sum of
  angles grows without being reduced. Reducing the sum to
  (-pi, +pi] after every link brings C to 1e-14 for few
  states but not for many, where the error of each link's
  own factorization dominates B and C alike. Neither A nor B
  ever lacked a phase.
  Decks under `jobs/mtop_m6/` (not in the tree).
- [x] M7. The removal step (PSEUDOCODE 41.14): the second
  dataset family and everything that exists only to serve it.
  Closes BUG-010 in `dev/campaigns/debug.md`. Only after M4 has been
  seen to give correct results.
  DONE 2026-11-28; BUG-010 is closed. Removed: the
  `atomKOverlapPlusG` groups, datasets and attributes
  (`hdf5SCFIntg.F90`, `hdf5PSCFIntg.F90`); the second
  `gaussKOverlap` call on both paths, `plusGVariant`, and the
  disabled +G forms (`imago.F90`, `integrals3Terms.F90`);
  matrix codes 6 to 8 (`secularEqn.F90`); the closing link's
  special code (`mtop.F90`); codes 8 and 9 and the second
  identifier array of `ortho3Terms`; `fullFlag` from
  `valeCoreCoreVale`, `makeValeVale` and their gamma forms
  with ten callers in `integrals.F90`;
  `fullMatrixElementMult` and `O_BLASZGERC`.
  NOT removed, against the first wording of PSEUDOCODE 41.2
  and 41.14, which was wrong: `saveFull` and the two
  `...SavingFull` routines. `forces.F90:799` calls
  `saveCurrentPair` with `saveFull = 1`. The pseudocode is
  corrected. Whether the force integrals' own use of that
  Hermitian fill is sound was not examined.
  `fullFlag` was checked against the committed source before
  removal: of twenty calls, the four passing 1 were all in
  `ortho3Terms` under codes 8 and 9.
  Also changed: `gaussKOverlap` receives the full matrix
  dimensions (`fullVVDims`, `fullVVDimsPSCF`) where the
  callers had passed the packed ones.
  Checks: six polarization decks (H2; SiC 4x4x4 and 1x4x4
  translated; KNbO3 displaced; SiC spin-polarized; SiC
  `-scfmtop`) reproduce their earlier results to all printed
  digits, and their files hold no PlusG group. `-optc` and
  `-dimo` on SiC, at 2x2x2 with the general engine and at
  1x1x1 with the gamma engine, give byte-identical output
  files against engines built before the step. Both variants
  build with no new warning.
  Test material, not in the tree: decks under `jobs/mtop_m7/`.

Recorded so they are not lost, and not scheduled:

- The ion-based centre for combining strings (DESIGN 15.9) is
  documented as an option and not implemented.
- The one-k-point core projection (DESIGN 15.7) is available
  as an approximation and has not been measured against the
  exact form.
- Memory at the integral stage (DESIGN 15.12, ARCHITECTURE
  14.7) is accepted as a known limit of the first version.
- Parallel execution (DESIGN 9.9, ARCHITECTURE 14.6; recorded
  2026-11-28, DESIGN level, nothing coded). Order: the
  deferred post-SCF run shape first, then the k-overlap in
  the atom-pair family, then the polarization stage on
  DESIGN 9.10's reader. OPEN and the programmer's to decide:
  whether the k-overlap is dealt by atom pairs or by
  k-points, which turns on whether polarization runs are
  limited by large cells with few k-points or by small cells
  with dense meshes. No multi-rank polarization run has been
  made.
- The KNbO3 Born effective charges of M4 are about 20 % above
  published values. INVESTIGATED 2026-11-28; the excess
  follows the band gap and not the polarization machinery.
  Nb moved 0.005 of the cell along c, cubic cell a = 4.024 A.
  Published (Berry phase, quoted in arXiv cond-mat/0605299):
  Nb +9.13, O along the bond -6.58, O across it -1.68.
  Published indirect R-Gamma gap 1.54 eV (arXiv 1204.4024).
  - Mesh, full basis, Wigner: 4x4x4 11.33; 4x4x8 11.59;
    4x4x12 11.65; 4x4x16 11.67; 6x6x8 11.11; 8x8x8 11.02. So
    converged along the string by 8 points, converged across
    it near 8x8, and the converged value is about 11.0.
  - Not the SCF: convergence 1e-6 in place of 1e-4 gives
    11.59 again. Not the size of the displacement: +/- are
    odd, and 0.010 gives 11.14 on 4x4x4.
  - Basis and functional, all on 4x4x8 (Z*, gap in eV):
    minimal basis 15.05, 0.24; PBE full basis 12.10, 0.81;
    Wigner full basis 11.59, 0.95; Ceperley-Alder full basis
    11.60, 0.95; extended basis 10.90, 1.12. Extended basis
    on 6x6x8: 10.54, gap 1.14.
  - Reading: the charge falls steadily as the gap opens,
    about 4 to 5 per eV, and imago's gap is 0.4 to 0.6 eV
    below the published one. Carrying the extended-basis
    result along that slope to a gap of 1.54 eV gives about
    8.8, on the other side of 9.13. That is a correlation
    over five points and a linear extrapolation, not a
    demonstration; but with every exact check of the
    polarization stage passing, the evidence points at the
    electronic structure (gap too small, so the Nb-O bond is
    too polarizable) and not at the Berry phase.
  - NOT examined: why the gap is small (basis completeness
    against the fitted site-centred potential), the K and O
    charges beyond the full basis, the lattice constant.
  Decks under `jobs/knbo3_zstar/` (not in the tree).

