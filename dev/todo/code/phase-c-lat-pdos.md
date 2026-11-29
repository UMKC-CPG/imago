### Phase C -- LAT PDOS (energy-resolved)

- [ ] LOCI-GAUGE. Degenerate-averaged localization index
  (DESIGN 2.9). The per-state localization index is
  gauge-dependent for degenerate states -- a sum of squares of
  the Mulliken projection, redistributed by any unitary mixing
  of a degenerate eigenbasis -- so it is not reproducible across
  machines on symmetric systems (the cross-node KNbO3 31 % of
  campaigns/performance.md's "density-of-states recast"; the recast itself
  is exact, proven bit-identical within a node). Averaging L_j
  over each degenerate set (states within an energy tolerance --
  the same near-degeneracy grouping the tetrahedron and k-point
  climb code already do) would make it gauge-invariant and so
  cross-machine reproducible. FUTURE WORK, NOT A FIX: the
  per-state index is exactly correct wherever the state is
  non-degenerate, and the degenerate-set sum is already the
  reproducible quantity for the common reading (how localized
  the states at an energy are). Recorded so the idea is not lost.

- [x] C8. Implement bloechlCornerDOSWt subroutine:
  per-corner DOS density weights, used by both TDOS
  and PDOS (DESIGN 1.3, PSEUDOCODE 2a)
- [x] C8a. Refactor computeTDOS_LAT to call
  bloechlCornerDOSWt + sum, replacing inline
  dosContrib formulas (DESIGN 1.3, PSEUDOCODE 2)
- [x] C8b. Fix deltaDOS * hartree unit in integrated-
  area diagnostic in computeTDOS_LAT and computeDOS
  (DESIGN 1.3)
- [x] C9. Fix integratePDOS_LAT to call
  bloechlCornerDOSWt instead of bloechlCornerWeights
  (DESIGN 1.4, PSEUDOCODE 8.3)
- [x] C9a. Validate: rerun KNbO3 LAT PDOS and verify
  Spin States Calculated ≈ Spin States Expected and
  LAT PDOS matches Gaussian PDOS shape/magnitude --
  validated: Spin States 76.06 vs 76.86 expected
  (1% gap from band-edge effects), per-atom electron
  counts match Gaussian, PDOS shape correct. Minor
  O-atom symmetry spread (<0.1% integrated) noted.

