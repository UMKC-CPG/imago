# Forces and Stress

Tasks of the campaign that carries VISION Goal 10 (forces on the
atoms and stress on the cell as exact derivatives of the reported
energy) from VISION down to code. Tag: F. The goal itself is
entry V5 of `vision.md` until it is accepted. No chain section
below VISION exists for forces yet, so the entries cite the
notes; each is to cite its section once that is written.

The discussion that precedes the ARCHITECTURE section is recorded
topic by topic in `dev/notes/`:

- `forces-energy-hamiltonian-pair-2026-12-27.md` (topic 1)
- `forces-integral-terms-2026-12-29.md` (topic 2)

Nothing is coded until the governing PSEUDOCODE section exists.

## Open

- [ ] F1. Electron-count correction of the charge fit. The
  potential in the Hamiltonian lacks the term that would make it
  the exact derivative of the reported energy; in water this is
  worth about 20% of a force (topic 1 note, section 6). The
  programmer ruled 2026-12-27 that both remedies be explored and
  compared for speed and correctness: adding the matching term to
  the SCF potential, or leaving the potential alone and adding
  terms to the force.
- [ ] F2. Finish the theory discussion: topic 3 (derivatives of
  the electrostatic operators between fitted charges; the
  exchange-correlation mesh term), topic 4 (core
  orthogonalization), topic 5 (stress, metals, symmetry). One
  note for each in `dev/notes/`.
- [ ] F3. Draft the ARCHITECTURE section for forces and stress
  once V5 is accepted and F2 is far enough along. It must settle
  who owns the loop over geometries (topic 2 note, section 5,
  item 2). The starting position is VISION Goal 4 and
  ARCHITECTURE 9: the ASE calculator `ase_imago.py` exposes
  forces and stress, and ASE's optimizers and integrators move
  the atoms. Ruled 2026-12-29: molecular dynamics stays with ASE
  and its development is held until later; relaxation is the
  nearer need and is what the section is designed for first.
- [ ] F4. Generator: add a separately named routine for the
  derivative of the overlap with the sign convention of the other
  derivative routines; `momentum2CIntg` stays for the optical
  code (ruled 2026-12-29). Waits for its PSEUDOCODE section.
- [ ] F5. Generator, later, for speed only: one routine that
  returns the derivatives with respect to both basis-function
  centres, checked and timed against two calls of the existing
  routine (ruled 2026-12-29: two calls first).
- [ ] F6. Generator, later, for speed only: return to the options
  for a direct derivative with respect to the third centre (the
  `dnuclear` ones call functions that do not exist, BUG-013; the
  `delectron` ones work in test mode only). Left in place by the
  ruling of 2026-12-29. They are not needed for correctness: the
  derivative is minus the sum of the other two. Revisit only if a
  direct routine proves faster.
- [ ] F7. Efficiency options for repeated force calculations,
  listed in the topic 2 note, section 5. Each is to be measured
  after the force is correct; none is decided.
- [ ] F8. Move `derivativeIntegralTest.f90` from
  `jobs/claude/force_derivative_integrals/` into the test suite
  when the force work reaches code, so the derivative routines
  stay checked against the ordinary ones.
- [ ] F9. Scalar-relativistic layer. ARCHITECTURE 15.2 says the
  layer does not touch the force calculation, and DESIGN 16.9
  says only that forces omit the mass-velocity term. Goal 10
  makes forces under the layer part of the goal: until the
  derivatives of both corrections exist, a relativistic run that
  asks for forces is refused or says its forces are incomplete.
  Bring both sections into line when the forces ARCHITECTURE and
  DESIGN are written (ruled 2026-12-29).
- [ ] F10. Parallel density build. DESIGN 9.6 and PSEUDOCODE 29,
  31 and 36 keep a force-computing iteration on the serial path
  because the old force block consumes the unpacked density
  matrix. Under the ruling of 2026-12-29 (topic 2 note, section
  3) the force no longer consumes it that way, and the
  energy-weighted density matrix is to be accumulated on the
  dealt path as well. Change the four sections when the force
  DESIGN exists.
- [ ] F11. `saveFull` and the two `...SavingFull` routines of
  `intgSaving.F90` are kept by PSEUDOCODE 41 only because
  `forces.F90:799` calls them. With the stored force matrices
  gone they lose their last user. Remove them, and the two
  remarks in PSEUDOCODE 41, when `forces.F90` is replaced.
- [ ] F12. The `-force` and `-scfforce` options of `imago.py`
  (jobs 209 and 109; PSEUDOCODE 12, job 9). `-force` reports
  success and computes nothing: candidate D of
  `dev/campaigns/debug.md`. Goal 10 requires a run that cannot
  deliver forces to be refused or to say so. Ruled 2026-12-29:
  refuse now. Done the same day: `_run_core` raises `ImagoError`
  for any job of kind 9 before anything is staged or locked
  (PSEUDOCODE 12.4; `test_imago_api.py`), so the CLI and both
  API entry points refuse alike. The job definitions and the
  output names are left in place. What remains: remove that one
  check, and settle what the two options mean, when the engine
  computes forces. The installed `bin/imago.py` takes the change
  at the next install.
- [ ] F13. Goal 10 and the electron-count correction. The goal
  is silent on the finding that the SCF potential is not the
  exact derivative of the reported energy. Add a sentence to
  the goal once F1 is decided, if the remedy changes the
  potential (ruled 2026-12-29: wait for F1).
