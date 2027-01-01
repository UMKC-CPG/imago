# Forces and Stress

Tasks of the campaign that carries VISION Goal 10 (forces on the
atoms and stress on the cell as exact derivatives of the reported
energy) from VISION down to code. Tag: F. The programmer accepted
the goal on 2026-12-29 (entry V5 of `vision.md`).

The chain for the plain case: ARCHITECTURE 20; DESIGN 42 (terms 1
to 6 and the core term) and 44 (the exchange-correlation mesh
term); PSEUDOCODE 70 (the frame of the stage), 71 (the fitted
charges), 72 (the mesh) and 73 (the basis functions). Two repairs
found on the way have their own sections: DESIGN 43 with
PSEUDOCODE 68, and DESIGN 45 with PSEUDOCODE 69.

The discussion that preceded the ARCHITECTURE section is recorded
topic by topic in `dev/notes/`:

- `forces-energy-hamiltonian-pair-2026-12-27.md` (topic 1)
- `forces-integral-terms-2026-12-29.md` (topic 2)
- `forces-fitted-charge-terms-2026-12-29.md` (topic 3)
- `forces-core-orthogonalization-2026-12-29.md` (topic 4)
- `forces-metals-symmetry-stress-2026-12-29.md` (topic 5)

Nothing is coded until the governing PSEUDOCODE section exists.

## Open

- [ ] F1. Electron-count correction of the charge fit (DESIGN
  42.4; ARCHITECTURE 20.4). The
  potential in the Hamiltonian lacks the term that would make it
  the exact derivative of the reported energy; in water this is
  worth about 20% of a force (topic 1 note, section 6). The
  programmer ruled 2026-12-27 that both remedies be explored and
  compared for speed and correctness: adding the matching term to
  the SCF potential, or leaving the potential alone and adding
  terms to the force.
  EXPLORED 2026-12-30, in a scratch engine only
  (`jobs/claude/force_basis_functions/`: `f1_patch.py`,
  `f1_runs.sh`, runs in `f1/`, engine `bin_f1`). Nothing under
  `src/` is changed and NEITHER REMEDY IS CHOSEN; DESIGN 42.4
  needs the programmer's ruling before it is amended.
  (a) First remedy, the modified potential builds the
  Hamiltonian. It costs nothing and the force becomes the
  derivative of the energy: on water the gap falls from 0.0064
  to 3e-5. BUT THE CONVERGED STATE MOVES wherever the fit of a
  constant function is poor, which is wherever the cell has
  empty space. Water: energy -0.040, force on hydrogen 2 from
  0.106 to 0.091, levels +0.35. Quartz: energy -0.19, levels
  +0.74. KNbO3: energy -2e-6. The reason is measured: the
  electrons that the uncorrected fit fails to hold rise from
  0.003 to 0.28 in water and from 0.02 to 0.57 in quartz. The
  reported energy, minimized honestly, rewards a density that
  the fit cannot hold, because the correction puts the lost
  electrons back as a fit of a constant at lower energy. The
  cycle of today does not find that state only because it does
  not minimize the reported energy.
  (b) Second remedy, terms added to the force. The piece left
  out (+0.006385 on water) splits into a part that needs no
  response, the average potential times `Tr(P' dS'/dR)`,
  -0.030818, and a part that does need it, +0.037203, which
  multiplies the error of the fit of a constant. The two nearly
  cancel, so the part without the response is worse than
  nothing, and the exact remedy needs the response of the
  density matrix: one more self-consistent linear solve for
  each geometry, with code that does not exist (the response of
  the fit and of the exchange-correlation potential). Not
  built, not timed.
  (c) What the two have in common: the correction of the
  electron count carries an energy, the average potential times
  the electrons missed, whose slope with the position of an
  atom is 0.021 on water, a fifth of the force. Silicon could
  not be run: the force refuses k-points reduced by symmetry.
  (d) THE GAP IS NOT SMALL EVERYWHERE. Quartz, one oxygen moved
  along y, five tightly converged runs: the coded force is
  +0.0722 and the difference of the energy gives -0.0123. Water
  with both O-H bonds stretched: the energy is lowest at a
  stretch of 0.18 bohr and the coded force vanishes near 0.6.
  A relaxation with the force as coded would not find the
  minimum of the energy.
  (e) THIRD ROUTE, tried the same day in the same scratch
  engine: leave out the correction of the electron count, so
  that energy and potential are both made from the fit as it
  comes. The Hamiltonian the cycle solves is then the
  derivative of the energy, the force uses the fitted potential
  in place of the modified one, and nothing else changes. It
  costs nothing. The converged state stays where it is: in
  water the top level moves 0.0003 and the electrons missed are
  the same 0.0029; the energy moves -0.0010 (water), -0.0003
  (KNbO3), -0.0156 (quartz). Coded force against the difference
  of the energy: water 0.08508 against 0.08517; quartz +0.0015
  against +0.0024. On quartz at the measured structure every
  force is then below 0.009, where the coded forces of today
  reach 0.08. Water's O-H stretch: energy lowest at 0.188,
  force zero at 0.186 (0.180 for the energy of today; all of
  them about 0.16 bohr longer than a converged calculation
  with this functional would give, which is a matter of the
  basis and the fit and not of this task). WHAT IT LEAVES: the
  fitted charge no longer holds exactly the electrons of the
  cell (0.003 too many in water, 0.02 in quartz), so every cell
  is treated as slightly charged and the net-charge term of
  PSEUDOCODE 74 is live in every run; the gap that remains
  (1e-4 water, 9e-4 quartz) grows with that net charge and is
  probably the derivative of that term, which neither the
  Hamiltonian nor the force has. Not shown. Every reference
  energy changes. It would enter at DESIGN (42.4, 46) and the
  charge fit.
  (f) RULED 2026-12-31: none of the remedies is taken down the
  chain yet. The programmer is first improving the fitting
  functions as part of the basis construction work, and once a
  better starting basis exists a process is to be built that
  refines the basis and the functions of the charge and the
  potential together, for a better fit of the charge in
  general. The choice among the routes above is made after
  that, on the fit as it then stands. (What follows in this
  item is a consequence drawn when the ruling was recorded, not
  part of it.) Until then the force as coded carries the gap of
  (d), so a relaxation with it would not reach the minimum of
  the energy. Two quantities measure what the better fit buys,
  and both are printed by a force run: the electrons missed by
  the uncorrected fit, and the coded force against a difference
  of the energy (`gap_runs.sh`, `gap_check.py`). The options
  not tried (a fit whose energy error is of second order; the
  exchange-correlation energy by integration on a mesh; other
  shapes for the correction) were set out for him on
  2026-12-30 and are not recorded beyond this line.
- [x] F2. Finish the theory discussion. One note for each topic
  in `dev/notes/`. CLOSED 2026-12-30: all five notes are written
  and ruled on, and their rulings are carried by ARCHITECTURE 20.
  Topic 5 (partial occupations, symmetry,
  stress) was worked through 2026-12-29 from the code and the
  earlier topics, with nothing run, and ruled on the same day
  (topic 5 note, section 4). Topic 3 (derivatives of the
  electrostatic operators between fitted charges; the
  exchange-correlation mesh term) was worked through 2026-12-29
  and ruled on the same day (topic 3 note, section 7): the
  electrostatic term as its own loop over pairs of sites; the
  mesh term coded in both forms, to compare accuracy and cost;
  mesh convergence set aside as F14; and the starting settings
  of the standing finite-difference test (item 4 there). Topic 4
  (core orthogonalization) was worked through 2026-12-29: the
  force over all the basis functions gains one term, the
  coupling of the valence functions to the core times the
  derivative of the core-valence overlap; the algebra is checked
  on random matrices and the size of the term in a real system
  is not known. Ruled on the same day (topic 4 note, section 9):
  the three-term formulation; the core blocks of the Hamiltonian
  from one pass with the converged coefficients; a short printed
  summary of the valence-core coupling; the random-matrix check
  into the tests if it stays fast.
- [ ] F16. Rough and accurate forces. The programmer expects the
  user to choose between a fast, rough force and an expensive,
  accurate one, or to have the change made automatically as a
  relaxation proceeds (ruled 2026-12-29; VISION Goal 10, "The
  user chooses the precision"). Candidates found so far, each to
  be measured for error and for time before it is offered:
  the mesh term with the mesh treated as exact (topic 3 note,
  section 6, form 2); leaving out the term from the moving
  core coefficients (topic 4 note, section 4); a looser SCF
  convergence; a coarser exchange-correlation mesh (F14). Every
  rough force is named in the output and has its error measured
  against the exact one, as the goal requires. The design of the
  choice is ARCHITECTURE 20.7: one named level for each call of
  the engine, with the rule for changing level in the Python
  layer (20.9).
- [x] F3. ARCHITECTURE section for forces and stress. CLOSED
  2026-12-30: it is ARCHITECTURE 20, its four decisions are all
  ruled on (20.14), and it was checked against DESIGN 42 and 44
  by `/refine` on 2026-12-30 and corrected in three places.
  DRAFTED 2026-12-29, after V5 was accepted and the five topics
  were ruled on, with four decisions it made for the first time
  (ARCHITECTURE 20.14): one force job in place of two; the
  derivative of a term lives in the module that makes the term;
  the engine computes one named level of precision and the rule
  for changing level lives in the Python layer; the order of
  work. Ruled the same day: one job, named `-force`; the
  derivative beside the term; the order of work; and one engine
  run for each step under ASE built first, with an engine that
  stays running as the later route to efficiency (20.14,
  item 3; F21). The brief
  the section was drafted to follows. It must settle
  who owns the loop over geometries (topic 2 note, section 5,
  item 2). The starting position is VISION Goal 4 and
  ARCHITECTURE 9: the ASE calculator `ase_imago.py` exposes
  forces and stress, and ASE's optimizers and integrators move
  the atoms. Ruled 2026-12-29: molecular dynamics stays with ASE
  and its development is held until later; relaxation is the
  nearer need and is what the section is designed for first.
- [x] F4. Generator: add a separately named routine for the
  derivative of the overlap with the sign convention of the other
  derivative routines; `momentum2CIntg` stays for the optical
  code (ruled 2026-12-29). DONE 2026-12-30: PSEUDOCODE 73.9
  specifies it and the generator option `-do` writes
  `doverlap2CIntg`, in the production form and, as asked on
  2026-12-30, in the test form with a comparison against
  integration on a mesh. The production command now ends
  `-ko -do`. Checks and numbers: PSEUDOCODE 73.11, item 0.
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
  dealt path as well. First half DONE 2026-12-30 with the code
  of PSEUDOCODE 70.9: the force conditions are gone from
  `makeValenceRho`, the density build is dealt in a force run,
  and the four sections have lost their remarks. Second half
  OPEN, forming the
  force's own density matrices where the eigenvectors are
  distributed, goes with the dealing of the force loops (F26).
- [x] F11. `saveFull` and the two `...SavingFull` routines of
  `intgSaving.F90` were kept by PSEUDOCODE 41 only because
  `forces.F90:799` called them. CLOSED 2026-12-30 with the code
  of PSEUDOCODE 70.9: `forces.F90` is replaced, the argument and
  the two routines are removed, and the two remarks in
  PSEUDOCODE 41 say so.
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
- [ ] F14. The exchange-correlation mesh is not converged for
  forces. In water the force on a hydrogen changes by a tenth
  (0.106 to 0.096) between 100 and 400 mesh directions and by
  another 0.001 at 1600; the radial spacing matters little
  (topic 3 note, section 5). This is a property of the energy
  and of the default mesh, not of the force code. Take it up as
  its own question before force results are relied on: other
  systems, the cost of more directions, whether the directions
  should turn with the structure, and what the default should
  be. Ruled 2026-12-29: its own issue, to be resolved later.
- [ ] F15. Reference numbers for the coded force terms, water,
  hydrogen 2 along x, default mesh (topic 3 note, sections 2
  and 4): term 6 gives +0.031559, term 7 gives -0.064260, the
  total by finite difference is +0.10641. Carry them, with the
  scripts that produced them, into the tests when the terms are
  coded: PSEUDOCODE 71.8 (term 6), 72.6 (term 7) and 73.11 (the
  total). Term 6 DONE 2026-12-30 (71.8): the engine gives
  +0.0315642321 on the reference deck and a five-point slope
  with the same coefficients agrees to 5e-11. The old number
  agrees to four digits only; it came from a run converged
  further and from before the repair of BUG-037, so the numbers
  for term 7 and the total are to be measured afresh in the same
  way and not held to more digits than that. DESIGN 42.14 still
  quotes +0.031559. Term 7 DONE 2026-12-30 (72.6): the engine
  gives -0.0642607199 on the reference deck (form 1), and where
  the energy is smooth a five-point slope with the same
  coefficients agrees to 3e-11 (see F29 for where it is not).
  The total MEASURED 2026-12-30 (PSEUDOCODE 73.11, item 7): on
  hydrogen 2 along x, with the reference water converged
  tightly, the engine gives +0.112799 and a five-point
  difference of the energy of four converged runs gives
  +0.106412. The gap, 0.0064, is the piece of F1 and nothing
  else: measured directly from the density matrices of the five
  converged runs it is +0.006385 against a gap of +0.006388
  (PSEUDOCODE 73.11, item 7). The force is therefore complete
  but for the ruling of F1; DESIGN 42.14 still quotes the older
  numbers.
- [ ] F17. Partial occupations (topic 5 note, sections 1 and 4).
  (a) Compute the entropy of the smeared occupations and report
  the free energy beside the energy; the force is its
  derivative. This changes what the energy code reports and
  needs its own DESIGN. (b) Measure, on a metal, the error of a
  force computed with tetrahedron integration and the Bloechl
  correction, then decide whether such a run refuses, warns or
  drops the correction. (c) Warn when a force is asked for with
  whole occupations and a partly filled level at the Fermi
  energy.
- [ ] F18. Type assignment across ionic steps (topic 5 note,
  section 4, ruling 5). Held fixed for now, but the design must
  not close off an assignment that changes from one step to the
  next: the assignment is an input of each step, and nothing
  carried between steps may assume the types are unchanged. To
  be stated in the forces ARCHITECTURE section (F3).
- [ ] F19. Stress (topic 5 note, section 3). Designed with the
  force, coded after it. Needs its own derivation for the
  reciprocal-space sum of `residualQ` and for the
  exchange-correlation mesh, and a finite-difference test under
  each of the six strains.
- [ ] F20. Second derivatives computed directly. Phonons, the
  dynamical matrix and elastic coefficients are reached first
  by differences of forces and stresses (VISION Goal 10; ruled
  2026-12-29). The programmer wants the direct calculation of
  second derivatives explored after that initial work is done.
  Return to this when forces and stress are coded and tested:
  what a direct second derivative needs that the first does not
  (the response of the density to a displacement, second
  derivatives of the integrals from the generator), what it
  would cost beside differences, and whether it is worth
  building. Nothing in the first work is to close it off.
- [x] F22. DESIGN for the plain case (ARCHITECTURE 20.12,
  step 2). CLOSED 2026-12-30: it is DESIGN 42 and 44, every
  point of both is ruled on (42.17, 44.14), and their PSEUDOCODE
  is sections 70 to 73 (F28). The comment in `readDataSCF` named
  at the end of this entry is corrected with the code of
  PSEUDOCODE 70.7, which reads the eigenvectors in that build.
  DRAFTED 2026-12-29 as DESIGN 42; its four points
  were ruled on 2026-12-30 (42.17): spin polarization left out
  but built for; the modified potential in every explicit term;
  the force computed before the solve that follows the cycle;
  the mesh term in a section of its own, written after the
  other work on `exchCorr.f90` has landed. For F1 this leaves
  one measurement and one choice: how far the total falls short
  when the Hamiltonian is built from the fitted potential, and
  whether to build it from the modified one (DESIGN 42.4 gives
  a form that leaves the eigenvalues near where they are).
  Covers terms 1 to 6 and the core term. Its main new result
  (42.4): using the potential less the average of the fitted
  potential times the fit of a constant in every explicit term
  accounts for the electron-count correction exactly, so that F1
  reduces to which potential the Hamiltonian is built from;
  checked on random matrices. The residual-charge sums (42.10)
  and the two seams that were marked to be read (42.15) were
  finished 2026-12-30. DESIGN 44, the exchange-correlation mesh
  term in both forms, was DRAFTED 2026-12-30 after the other
  work on `exchCorr.f90` had landed. Both forms were checked on
  a model outside the engine
  (`jobs/claude/force_mesh_term/mesh_derivative_check.py`): the
  first against a finite difference to ten digits, the second
  exactly where the fit is exact. Two findings: the mesh weights
  are those of a fit and not of an integral, so the second form
  is the fitted potential against the overlap derivative and
  needs no mesh derivative; and the force stage makes the fits
  again itself, so `makeSCFPot` hands over nothing more for this
  term. Ruled 2026-12-30 (DESIGN 44.14): that second form is
  accepted for now; the setup routines are changed to call
  shared mesh routines; and the lists the cycle fits are HELD
  for the force and not made again, their release moving to the
  last step of `makeSCFPot` (this replaces the finding above
  that nothing more is handed over). The term a functional of
  the gradient adds was compared with the gradient functional
  as it now stands and checked on the model: one term, from
  numbers the one call already returns; ruled 2026-12-30 that
  the first version includes it and that it is tested second.
  `gaussOverlapHamPSCF`, the intended
  model for the pass that forms the core blocks, turned out to
  have no DESIGN or PSEUDOCODE section of its own, so the pass
  is specified without it and carries its own test (42.9).
  Found on the way and to be
  corrected when that code is touched: the comment in
  `readDataSCF` says the build for the zone centre never writes
  its eigenvectors during the cycle, and `secularEqnSCF` does
  write them.
- [ ] F23. BUG-037 (`campaigns/debug.md`): the real-space sum of
  `residualQ` leaves its loop too early and drops images inside
  the cut-off; about 3e-4 in the energy of quartz at fixed
  charge, nothing in water or silicon. Found 2026-12-30 while
  writing DESIGN 42.10. The force of term 6 is designed for the
  repaired sum, so the repair comes before term 6 is trusted on
  any structure the fault touches. The programmer ruled
  2026-12-30 that it be repaired now. DESIGN 43 and PSEUDOCODE
  68 govern the repair; the tests are DESIGN 43.5, run under
  `jobs/claude/residual_exit_fix/tests/`. REPAIRED IN THE SOURCE
  2026-12-30 and all four tests pass (results in the ledger
  entry), committed as `15d1dfa`. All 24 reference runs repeated
  the same day: sixteen unchanged byte for byte, the six KNbO3
  runs lower by about 3.4e-6 Hartree and the two quartz runs
  higher by about 4e-4; the new baseline is
  `jobs/claude/residual_exit_fix/runs_repaired`. Installed by
  the programmer 2026-12-30. Still open: time the electrostatic
  stage on a large cell.
- [ ] F24. FOLLOW UP LATER (the programmer's instruction,
  2026-12-30): the reference run `15c_quartz_400` under
  `jobs/claude/makescfpot_step6/runs_6f` ends with a total
  energy of NaN; in its last iterations the
  exchange-correlation energy and the total are NaN while the
  kinetic and electrostatic energies are finite. Seen
  2026-12-30 while measuring BUG-037; not caused by it and not
  looked into. `15d_quartz_300`, the same structure with
  another functional, is finite. Find out which engine built
  that run and whether today's reproduces it, then enter it in
  `campaigns/debug.md` if it does.
- [x] F25. BUG-038 (`campaigns/debug.md`): two arrays of the
  exchange-correlation mesh are left allocated on worker
  processes and on a restart, and worker processes search for
  the rays without using the result. Harmless today; a second
  setup in one process would stop on it. Found 2026-12-30 by
  reading, while writing DESIGN 44.12. REPAIRED IN THE SOURCE
  2026-12-30 with the shared mesh routines that DESIGN 44.8
  asked for: DESIGN 45 and PSEUDOCODE 69. The two arrays are
  gone, the rule for the rays and the rule for the points of a
  ray are each one routine, and only the root process counts
  the mesh. All four tests of DESIGN 45.5 pass, the 24 reference
  runs byte for byte among them
  (`jobs/claude/xc_mesh_one_rule/`). Committed as `4c25018`.
  Installed by the programmer 2026-12-30, which closes this
  entry. `gatherRayBounds` returning the site and
  the fraction of each dividing plane is PSEUDOCODE 72.3.
- [x] F26. Deal the force loops among the processes. REQUIRED
  SOON AFTER the plain case passes its tests, and before any
  large system is run (the programmer, 2026-12-30). The first
  version runs them on the root process (PSEUDOCODE 71.5, 72.2,
  73.10 item 2) only so that correctness is verified first, on
  systems of modest size; during the cycle the other processes
  wait in `solveServerLoop`, so dealing needs a new task there
  and the sending of the density matrices. The routines already
  take a range of sites or pairs. Needs a pseudocode section of
  its own; ARCHITECTURE 20.6 and DESIGN 42.7 say what it must
  do. That section also changes PSEUDOCODE 73.3, under which
  only the root keeps the range tables, the basis and
  `coreValeOL` through the cycle. DRAFTED 2026-12-31 as
  PSEUDOCODE 76, not coded: the two walks over pairs of atoms
  are 97 percent of the stage (measured) and are the loops it
  deals. The three points of 76.8 were ruled on 2026-12-31,
  all as recommended.
  CODED AND CHECKED 2026-12-31 (PSEUDOCODE 76.10): serial and
  one-process results unchanged byte for byte, two and four
  processes equal to 1.2e-13, the stage 2.6 times faster on
  four processes. Accepted and closed 2026-12-31.
- [ ] F31. Deal the pairs of the force by cost, not by count
  (PSEUDOCODE 76.10 item 6). On four processes the busiest one
  works 1.5 times the mean share in terms 1 to 4, which is most
  of what keeps the stage at 2.6 times faster and not near 4.
  The integral stages of the setup use the same deal
  (`dealPairRange`), so a remedy belongs to both.
- [ ] F30. Hold the core blocks of the force as `coreDim` by
  `allDim` (DESIGN 42.9, PSEUDOCODE 76.8 item 2). `hamAll` and
  `overlapAll` are whole matrices on every process, and only
  their rows for a core function are read. For memory in large
  systems only; no result changes.
- [ ] F27. One walk over the cells and primitives of a pair of
  atoms for the setup stages and the force (PSEUDOCODE 73.4).
  The force has its own statement of the walk and the four
  setup stages each keep theirs. Not needed for the plain case.
  RULED 2026-12-31: not to be done now. A shared walk would
  have to carry many small differences between the stages and
  could easily go wrong; the walks are kept apart and kept in
  agreement by maintaining one set of guards. A test on four
  systems the same day (PSEUDOCODE 73.11, item 9) found the
  walks to cover the same pairs: every difference between the
  matrices of the force walk and of the setup is the cut of
  task F32.
- [ ] F32. The setup sets every stored matrix element below
  1e-10 to zero (`makeValeVale`, `makeValeValeGamma` in
  `intgOrtho.F90`; only when there are core functions). Found
  2026-12-31 (PSEUDOCODE 73.11, item 9). Each potential
  Gaussian has its own matrix, cut separately and then
  multiplied by its coefficient, so the Hamiltonian of the
  cycle is off by 2e-9 (water) to 1.6e-8 (KNbO3) in an element
  and its eigenvalues by up to 1e-5 in the highest unoccupied
  states. The force is the derivative of the Hamiltonian
  without the cut. An element that crosses 1e-10 as an atom
  moves makes a small step in the energy. Needs a ruling: keep
  the cut, lower it, or remove it; removing it changes every
  reference run in the last digits. No DESIGN section states
  the cut. THE PROGRAMMER, 2026-12-31: the zeros were put in to
  make the stored file compress better, and a much smaller file
  was the only consequence looked at; the others were not
  checked and the force was not in view. The cut is to be
  evaluated (what it costs in accuracy, what it saves in file
  size), its value reconsidered, and the choice documented in
  DESIGN.
  MEASURED 2026-12-31 with a scratch engine in which the cut is
  set when the run starts (`cut_patch.py`, `cut_runs.sh`,
  `cut_compare.py` and the runs `cutrun_1em10`, `cutrun_1em16`,
  `cutrun_none` in `jobs/claude/force_basis_functions/`), on
  the 21 serial reference runs:
  (a) Runs that are not relativistic and not spin-polarized
  (silicon, KNbO3, water, helium): the total energy does not
  change in its eight printed decimals.
  (b) SCALAR RELATIVISTIC RUNS CHANGE, and by far more than
  the cut would suggest. Change of the total energy when the
  cut is lowered to 1e-16 or removed, in hartree: quartz
  +6e-5 and +7e-5; KNbO3 +8.6e-3 (two runs); gold +48.5 (from
  -84.149 to -35.685, and 8 iterations in place of 17). The
  kinetic and mass-velocity energies hardly move; the Darwin
  energy does: for gold it is -52.7 hartree with the cut and
  +0.13 without. The Darwin correction is a set of
  coefficients on the potential Gaussians, largest on the
  sharpest ones, whose matrices are the ones the cut empties
  (PSEUDOCODE 73.11, item 9). That mechanism is inferred from
  those two facts and has not been traced through the code.
  (c) The results with the cut at 1e-16 and with no cut agree
  (gold to 3e-8 hartree), so 1e-10 is the outlier.
  (d) The three iron runs (spin-polarized, not converged in 50
  iterations) change by 2e-8 to 7e-3; they are not a clean
  measure.
  (e) Size of the stored file, megabytes, at 1e-10 / 1e-16 /
  no cut: silicon 3.1 / 3.2 / 3.7; KNbO3 13.4 / 14.5 / 22.0;
  gold 7.6 / 7.8 / 9.4; quartz 16.8 / 17.2 / 17.2; water
  1.2 / 1.2 / 1.2. Between 44 and 63 percent of the elements
  are below 1e-10, and nearly all of those are below 1e-16
  too, so a cut at 1e-16 keeps most of the saving.
  CONSEQUENCE: every scalar relativistic result made with the
  cut at 1e-10 is suspect, the reference baselines included.
  That belongs to the relativistic work as much as to this
  list.
  DOWN THE CHAIN 2026-12-31 by the programmer's word: the cut
  becomes 1e-16, stated in DESIGN 48 and PSEUDOCODE 78
  (`intgOrtho.F90`). The checks and their results are in
  PSEUDOCODE 78.3 and 78.4.
  A FURTHER QUESTION, MEASURED 2026-12-31 (the programmer's):
  round EVERY stored element to a multiple of one step in place
  of the cut. The step must be a power of two (2**-53, about
  1.1e-16) for the trailing bits to become zeros. Scratch
  engine `bin_round`, runs `cutrun_round/`, against
  `cutrun_coded/`: total energy unchanged in eight decimals in
  every converged run but gold (5e-8 hartree, the size by which
  gold with the cut at 1e-16 differs from gold with no cut);
  same iteration counts. Whole stored file smaller by 9 to 12
  percent (KNbO3, one quartz run), 2 to 4 percent (silicon,
  the other quartz run), 1 percent (gold), nothing (water,
  helium); the matrices alone by 19 to 28 percent
  (`quantize_size.py`). ADOPTED by the programmer's ruling of
  2026-12-31 (file size is a challenge): DESIGN 48.2 and
  PSEUDOCODE 78.2 state the rounding, coded in `intgOrtho.F90`,
  checks and results in PSEUDOCODE 78.3 and 78.5.
- [ ] F33. A system with no core function is stored with no cut
  at all: `orthoOL`, `ortho`, `ortho3Terms` and `orthoHamPSCF`
  pack the matrix in a loop of their own when `coreDim == 0`
  and do not pass through the routines that make the cut
  (DESIGN 48.5, PSEUDOCODE 78.1). The results are right; the
  file is larger than it need be. Small: one packing routine
  for both cases. Not urgent.
- [ ] F28. The force PSEUDOCODE (sections 70 to 73, drafted
  2026-12-30). Checked by `/refine` on 2026-12-30 against
  ARCHITECTURE 20 and DESIGN 42 and 44, and corrected: the
  release of what the setup keeps for the force (70.6, 73.3),
  the comparison of the sum of occupied eigenvalues with the
  cycle's (70.4, 70.7), the names of the nine parts of the force
  (70.8), and the older sections each change makes out of date
  (70.4, 71.1, 72.3). The three points of 73.10 were
  ruled on 2026-12-30, all as recommended: the range tables, the
  basis and `coreValeOL` are kept through the cycle in a force
  run (the code releases them at the end of the setup, which
  DESIGN 42.15 had wrong); the first version runs on the root
  process; the setup keeps its own copies of the walk. Task F4
  (the overlap derivative in the generator) still has no
  pseudocode: 73.9 gives only its contract, and term 2 cannot be
  coded before it is written from the generator's source. Order
  of coding once reviewed: 70, 71, 72, 73. **Section 70 is CODED
  (2026-12-30)** and its five checks hold (70.10, with the
  numbers; runs in `jobs/claude/force_frame/`). The stage runs,
  refuses what it must, forms and checks the two density
  matrices, and writes a force with every part listed as absent.
  Check 4 found a defect in `imago.py` for F12: a force job
  whose cycle does not converge ends with "Cannot copy fort.98".
  Committed `9fd9cb8`, not installed. **Section 71 is CODED
  (2026-12-30)** and its checks hold (71.8, with the numbers;
  runs and the slope tools in `jobs/claude/force_fitted_charges/`):
  the parts fit-overlap, electrostatic and xc-overlap agree with
  five-point slopes to about 1e-10 on water and quartz, and the
  setup is unchanged. Committed `9909a0f`. **Section 72 is
  CODED (2026-12-30)** and its checks hold (72.6, with the
  numbers; runs and tools in `jobs/claude/force_xc_mesh/`): the
  mesh part of the exchange-correlation force agrees with
  five-point slopes to 3e-11 with a functional of the density
  and 2e-11 with `pbe`, wherever the energy is smooth; the setup
  is unchanged; form 2 is computed and printed beside form 1
  and is 0.023 to 0.033 from it on water. The oxygen and
  hydrogen 3 could not be checked by a difference (F29).
  Committed `9d967f9`. **Section 73 is CODED (2026-12-30)**, on
  the root process, and its checks hold (73.11, with the
  numbers; runs and tools in
  `jobs/claude/force_basis_functions/`): the core blocks
  reproduce the eigenvalues of the run, terms 1 to 4 agree with
  five-point slopes to 2e-8 or better on all three atoms of
  water, every part sums to zero over the atoms on water, KNbO3
  and quartz, and a run that asks for no force is unchanged.
  All nine parts of the force are now computed. ONE RESULT
  NEEDS A RULING: the total on the reference water is 0.0064 (6
  percent) above the finite difference of the energy, and the
  gap is measured to be the piece of F1 to 3e-6 (F15).
  Committed `79e0713`. Next: the ruling of F1; then F26.
- [ ] F29. The exchange-correlation energy is not a smooth
  function of the positions (found 2026-12-30, PSEUDOCODE 72.6;
  DESIGN 44.5 and 44.11). At fixed coefficients it has steps of
  about 5e-9 hartree on water. One cause is known: a ray that
  changes length gains or loses a point. The other is new: the
  fitted core density is negative over most of the hydrogen
  meshes, the functional returns zero below a density of 1e-10
  (`smallThresh`), and a point that passes the threshold takes
  on its energy in one step. The force coded is the derivative
  between the steps. To decide, at DESIGN level: whether steps
  of this size matter to a relaxation; and if they do, what
  removes them (a functional that goes to zero smoothly, a core
  density that is not allowed to go negative in the fit, or a
  mesh whose points do not appear and vanish). **Ruled
  2026-12-30: the steps are accepted for now**, and the force
  work goes on to section 73. The programmer leans toward two
  of the remedies together for later, and has not yet decided:
  a functional that goes to zero smoothly (which removes the
  steps at the threshold) and a mesh whose rays keep a fixed
  number of points (which removes the steps from points that
  appear and vanish; this belongs with F14, since both change
  the rule of the mesh and move every stored energy). Until then the
  checks of 72.6 for a moved oxygen and a moved hydrogen 3 stay
  open, and check (6) is made only at positions a scan has shown
  to be free of steps.
- [ ] F21. Measure the fixed cost of a step (ARCHITECTURE 20.14,
  item 3; ruled 2026-12-29). Once relaxation runs with one
  engine run for each step, measure what each step costs beyond
  the engine's own work: generation of the input, start of the
  process, scratch files, and the launch of a parallel job, on a
  small system and a large one. This is the evidence for when to
  begin an engine that stays running across steps. The one
  figure so far, 0.13 s in 0.95 s for water, leaves out the
  input generation and the parallel launch. The programmer ruled
  that no task is opened yet for making the engine safe to run
  more than once in one process; this entry is where that
  question is taken up again.
- [ ] F13. Goal 10 and the electron-count correction. The goal
  is silent on the finding that the SCF potential is not the
  exact derivative of the reported energy. Add a sentence to
  the goal once F1 is decided, if the remedy changes the
  potential (ruled 2026-12-29: wait for F1).
