## RELATIVISTIC CORRECTIONS

The scalar-relativistic option (the mass-velocity and Darwin
terms, switched on by the `Rel` column of `xc_code.dat`) was
carried from OLCAO and predates the document chain. It was
brought under the chain on 2026-11-29: VISION Goal 9,
ARCHITECTURE 15, DESIGN 16 and PSEUDOCODE 42. The
mass-velocity integral was found correct; the Darwin term and
the total energy were not (DESIGN 16.12).

The entries below only name the increments. What each one
contains, and the checks that close it, are PSEUDOCODE 42.12
and DESIGN 16.13; an entry here is a pointer and not a
specification. Each increment is built and checked before the
next is started.

- [x] R0. Run `/refine` across VISION Goal 9, ARCHITECTURE 15,
  DESIGN 16 and PSEUDOCODE 42 and resolve what it finds. To be
  done before R3, the first increment that changes a result.
  DONE 2026-11-29. Twelve findings, all resolved. The one that
  mattered: PSEUDOCODE 42.2 said `potRho` is allocated
  throughout `makeSCFPot`, and the Darwin energy was specified
  from it; it is released near the start of the routine
  (`potentialUpdate.F90:221`). DESIGN 16.7 and 16.11 and
  PSEUDOCODE 42.2 and 42.6 now move the release to the end.
- [x] R1. The standing test of the mass-velocity kernel and
  the one named constant (PSEUDOCODE 42.3, 42.4). Changes no
  result. Closed by DESIGN 16.13 check 1. DONE 2026-11-29,
  commit `91bcdc8`: `massVelKernelTest` in `src/imago/auxiliary/`,
  `src/tests/test_massvel_kernel.py` (six tests), and
  `pauliPrefactor` in `constants.f90`, used by `massvel2CIntg`
  and by both copies in its generator. All six tests pass
  before and after the constant was introduced, and the 3600
  printed kernel elements are identical byte for byte across
  the change. Built in a scratch tree; the production build
  trees were not touched, the test program is not installed
  (so the tests skip, visibly, in an ordinary run of the
  suite), and the engine itself was not rebuilt or run.
  Found on the way: the first form of the test's reference
  lost seven digits when one exponent was 1e6; the kernel was
  right to 6e-16 against a 40-digit calculation. PSEUDOCODE
  42.4 now gives a second form of the reference for that case.
  Left as they were, by ruling: the written-out prefactor in
  the numerical reference routines of `osrecurintgnum.py`, an
  independently written number in a reference (DESIGN 16.2).
- [x] R2. The Darwin module and its tests (PSEUDOCODE 42.5,
  42.10). The engine does not call it yet. Changes no result.
  Closed by DESIGN 16.13 checks 4 and 5. DONE 2026-11-29,
  commit `25b4150`: `darwin.f90` (module `O_Darwin`), `darwinTest` in
  the auxiliary directory, and `src/tests/test_darwin.py`.
  Eleven tests pass and one is an expected failure. Lead
  agrees with the truth to 0.57 %; the grid-fit control misses
  by a factor of 5500. Oxygen fails the strict comparison
  because its 16-Gaussian potential is too coarse near the
  nucleus, not because of the projection. By the programmer's
  ruling the exchange-correlation part is kept for every type
  and the limit is documented (DESIGN 16.5, "A second
  element", with a table for Pb, O, C and H). The oxygen case
  is an expected failure that becomes an error if it ever
  passes, so an improved potential form announces itself.
  Both engine programs were built with the module in their
  source lists, in a scratch tree; neither was run, and the
  production build trees were not touched.
- [x] R3. Wiring into `makeSCFPot`, the Darwin energy, the
  output, and the removal of the old Darwin routines
  (PSEUDOCODE 42.6 to 42.8). Relativistic results change here
  and only here. Closed by DESIGN 16.13 checks 2 and 6 and the
  further checks listed in PSEUDOCODE 42.12. DONE 2026-11-29,
  commit `4a4f5bf`. Checked on cubic KNbO3 (five atoms, full
  basis, k-point line density 200), built in a scratch tree
  and run through overlay program directories under `jobs/`;
  the production build trees were not touched. Decks are in
  `jobs/rel_r3b/`.
  - Check 2: codes 301 and 350 with zero initial splitting
    agree in the kinetic, mass-velocity, Darwin and
    electrostatic energies to eight digits, and in the highest
    occupied energy, the gap and the iteration count exactly.
    The exchange-correlation ENERGY differs by 0.0607 Hartree;
    codes 101 and 150 differ by the same amount with no
    relativity at all, so it is not from this work (R10).
  - Check 6: the two band-energy numbers agree to every
    printed digit, polarized and not.
  - Non-relativistic (101) before and after: the energy file,
    the iteration file and the potential file are identical
    byte for byte.
  - The four parts printed under `detail` add up to the Darwin
    energy line; no `fort.22` is left (the engine before this
    increment leaves one); the `trace` tables print.
  - Seen and not judged: for KNbO3 the Darwin energy is
    +0.034 Hartree against a mass-velocity energy of -0.526.
    The nuclear part is +0.041. Whether so small a Darwin
    energy is right or is the narrow-Gaussian stand-in falling
    short is what R5 measures. The projection mismatch was
    0.015 (K), 0.005 (Nb) and 0.011 (O).
- [x] R4. Stating and selecting the layer: the statement at
  input, `makeinput.py -rel`, the `Family` column of
  `xc_code.dat`, and the exact row match in `imago.py`
  (PSEUDOCODE 42.9). DONE 2026-11-29.
  `src/tests/test_relativistic_selection.py` (40 tests) pins
  the partner of every functional, the ways the lookup must
  stop, and the exact match in `imago.py`. Checked live in
  `jobs/rel_r4/`, against a copy of the data directory holding
  the new table: `-rel` wrote the partner code for all seven
  functionals and left 301 unchanged; the engine printed the
  statement for a relativistic and a non-relativistic run,
  with energies identical to R3's; code 999 stopped
  `makeinput.py`, `imago.py` and the engine, each with its
  message. NOT yet done: the installed `share/xc_code.dat`
  has no `Family` column until the next install, and until
  then `-rel` stops, saying the code is not in the table.
- [ ] R11. Selection by code alone: `xc_code.dat` with bare
  functional names, no `Family` column and its own lines of
  explanation; `-xccode` checked against it, with the table
  printed for a code that is not in it; `-rel` removed
  (DESIGN 17, PSEUDOCODE 43). Supersedes the `-rel` and
  `Family` parts of R4. CODED 2026-11-30;
  `src/tests/test_xc_code_selection.py` (48 tests) passes.
  Checked live in `jobs/xc_r11/` against `jobs/xc_r11_share/`,
  a copy of the data directory holding the new table, with
  the engine binary of R4: codes 101, 150 and 301 reproduce
  the earlier total energies to every printed digit (150 with
  the reference's zero spin splitting); the iteration limit
  written for 301 is 50; `-xccode 999` prints the table.
  STILL OPEN: the production install. `share/xc_code.dat`
  and `bin/makeinput.py` are the old ones until then.
- [ ] R12. `build_initial_potentials.py` keeps its own map
  from functional names to codes (PSEUDOCODE 43.9). Decide
  whether it should read the table instead (touches DESIGN
  6.2.10).
- [ ] R13. The reference manual under `docs/` documents
  `-rel` and carries its own copy of the table of codes;
  bring it up to date once R11 is installed.
- [ ] R14. The Grasp2K driver `graspElems.py` reworked around
  recipes: ionized configurations by rule, sorted state list,
  configuration average, stated grid, kept output and a run
  record, one code path for batch runs. ARCHITECTURE 16,
  DESIGN 18; the increments and their checks are PSEUDOCODE
  44.14.
  CODED 2026-11-30, not committed, not installed. Both checks
  of 44.14 pass (`jobs/claude/grasp_basis/check/`): the Si
  3s(2) 3p(1) 4s(1) run gives the level energies of the hand
  run in 7 cycles, and a batch job file gives records equal to
  the direct run's. 34 tests in `src/tests/test_graspelems.py`.
  STILL OPEN: (a) `bin/graspElems.py` is the old one until the
  scripts are installed; (b) neutral hydrogen and He at charge
  1 cannot be run, because `csl` crashes on a single electron
  in a lone s subshell and there is no core to open (DESIGN
  18.4 step 5). Neutral helium runs, but its unoccupied
  orbitals cannot be made with `fixed_ion`, whose parent is He
  at charge 1; hydrogen's cannot either, its parent having no
  electron at all. Seen in `jobs/claude/grasp_basis/check/
  h_he/`. A one-electron state list is simple enough for the
  driver to write itself in place of `csl`; needs design.
  The reference manual page was rewritten 2026-11-30.
  (b) CLOSED 2026-12-01 by DESIGN 18.13 and PSEUDOCODE 44.16,
  coded: the driver writes the one-electron state list, H and
  He get a point nucleus, a one-electron atom has no parent,
  and a combination the rule cannot build is left out of an
  expansion instead of ending the program. `jobs/claude/
  grasp_basis/h_he/`: 15 of 15 runs of `H EB He EB --charges 0
  1` converge. `survey_check/` repeats the C, Si, Fe survey
  with records equal to `survey_default/`. Not committed.
  OPEN, noticed on the way: a one-electron atom with a FINITE
  nucleus does not settle in `rmcdhf` (He at charge 1, Li at
  charge 2, C at charge 5). The rule never builds one beyond
  helium, so nothing is affected today; a recipe file could
  ask for one. DROPPED by the programmer 2026-12-01: not to be
  pursued unless such a recipe is actually wanted.
  ADDED the same day: the driver's own `inconsistency_limit`
  (DESIGN 18.6, default 1e-4), because Grasp2K reported Fe
  `q0_6s` converged with an orbital inconsistency of 0.47.
- [ ] R15. Survey of C, Si and Fe: every unoccupied orbital of
  the extended basis at charges 0 to 3, run with the driver of
  R14 under `jobs/claude/grasp_basis/`. Its purpose is the rule
  for which charge to use (ARCHITECTURE 16.6 item 1). A
  judgment by the programmer on the table it produces.
  RUN 2026-11-30: `jobs/claude/grasp_basis/survey/`, 71 runs,
  62 converged under the 1e-4 limit; the table is
  `survey_table.txt` there and is reprinted by the command in
  `command` with `-s` added. Charges 1 and 3: all 17 target
  runs converged at each. The nine that did not are all at
  charge 0 or 2: C `q2_3s`, `q0_3p`; Si `q2_4s`, `q0_4p`,
  `q2_5s`, `q0_5p`; Fe `q2_4d`, `q0_5s`, `q0_6s`. In every one
  the target has the same l as another partly filled subshell
  (2s(1) 3s(1), 3p(1) 4p(1), 3d(5) 4d(1)). Not proven to be
  the cause. If it is, the remedy is the step of DESIGN 18.6
  that was considered and not done: hold the ion's own
  orbitals fixed and vary the target alone. The judgment on
  the charge rule is open; note that a fixed charge cannot
  serve every element, since the rule needs at least one
  electron left outside the core (sodium allows only 0).
  FIXED-ION PROCESS (DESIGN 18.12, PSEUDOCODE 44.15) CODED the
  same day and the survey repeated: `survey_fixed/` (57 of 68
  target runs converged) and `survey_fixed_tight/`, which adds
  `--accuracy 1e-10` (66 of 68; Fe `q1_5p` and Fe `q0_6s`
  fail). Eight of the nine original failures are cured.
  DECIDED by the programmer and coded the same day: `fixed_ion`
  carries the 1e-10 accuracy, is the default process, and
  retries a failed step from a second first guess. The survey
  with only `--charges` given is `survey_default/`: 67 of 68
  target runs converge (82 of 83 with the parents). Fe `q1_5p`
  is recovered by the second guess. Fe `q0_6s` (mean radius 30
  Bohr, inconsistency 0.47) fails from both.
- [ ] R16. The parser `org_radwavefn.py` and the fitter
  `interFit.py` (ARCHITECTURE 16.6 item 4). Known faults: the
  parser drops the last grid point and averages the j partners
  without weights or small components; the fitter fits the
  wrong target and measures its error on the first few grid
  points only. Needs DESIGN and PSEUDOCODE sections first.
  DECIDED by the programmer 2026-12-01, for the design: the j
  partners are averaged with weights l and l+1 and the result
  rescaled to unit norm (the small components enter only
  through the norm); a basis definition file lists each
  orbital and the run it comes from; the smallest exponent is
  0.12; the shared geometric series is kept for now, with s
  and p possibly separated and other series possibly allowed
  later; the parser stays a library; two- and four-component
  output must not be designed out.
  FOUND 2026-12-01 before the design was written, and it
  reopens two of those decisions: with a smallest exponent of
  0.12 the orbitals of the survey cannot be fitted as they
  are. Fit error (0 perfect, 1 no resemblance) for Si with 25
  terms: neutral 3p 0.06; at charge 1, 3d 0.22, 4s 0.39, 4p
  0.57; at charge 3, 3d 0.007, 4s 0.10, 4p 0.14. A poor fit
  also gains false oscillations (3d at charge 1: 14 sign
  changes where there should be none). Some compression of
  the numerical orbital before fitting, or a higher charge,
  is therefore part of the first design and not a later
  extension. The test scripts and their output are in
  `jobs/claude/grasp_basis/fit_probe/` (`results.txt`).
  AWAITING THE PROGRAMMER on three questions, put to him
  2026-12-01, before DESIGN and PSEUDOCODE for the parser and
  fitter are written:
  (1) how to make the orbitals fit under the floor: compress
  each numerical orbital by a smooth cutoff, just enough for
  the fit to meet the tolerance (recommended); or higher
  charges; or a lower floor; or compression with a moderate
  charge;
  (2) what fit error counts as acceptable (suggested 0.02;
  the uncompressed neutral Si 3p reaches 0.06);
  (3) the provisional charge to carry through (was +1; the
  present Imago basis has radii nearer the charge-3 orbitals:
  Si 3d 3.64, 4s 3.46, 4p 3.51 Bohr).
  ANSWERED IN PART 2026-12-01: compression is accepted if its
  amount is physically motivated and general (now VISION
  Principle 17); the tolerance is to include an energy error;
  the charge stays open. The tests and judgments these answers
  call for are AB1 to AB9 in `atomic-basis.md`, and the design
  of the parser and fitter waits on AB5 to AB7.
  Also settled while reading the code, for the design's seam
  inventory: the fitter's output must be the body of a `.wf`
  file as `contract` writes it (it begins at
  `NUM_ALPHA_S_P_D_F`; `makeinput.py` adds the rest), radial
  functions ordered by l then n within core and valence; the
  coefficients c_k are those of G(r) = sum c_k exp(-a_k r^2)
  with R = r^l G and the integral of R^2 r^2 equal to 1
  (checked numerically on an existing `contract1_si.wf`); the
  engine multiplies only by the constant angular factor
  (`basis.f90`, `renormalizeBasis`); the engine reads s, p, d,
  f only. The shrinking function of `org_radwavefn.py`, lines
  412 to 438, is the student's form of the compression and
  has a factor of one half too many in its exponent.
- [ ] R17. Where a finished basis is stored and how
  `makeinput.py` draws from it (ARCHITECTURE 16.6 item 2).
  Needs its own ARCHITECTURE revision.

The second route to a relativistic basis: the atom solved in a
list of Gaussians by Imago's own programs (ARCHITECTURE 17,
opened 2026-12-20, commit `7a3a24b`). R18 to R22 build and check
`basisContract`, in order; each is a pointer to PSEUDOCODE 51
and DESIGN 25 and not a specification. R23 onward are the work
that follows, each needing its own design before any code.

- [x] R18. The programmer reads DESIGN 25 and PSEUDOCODE 51 as
  a whole. Both were written on 2026-12-20 and carry his
  rulings on single points only (DESIGN 25.12). No file is
  created under `src/atomicBasis/` before this closes.
  CLOSED 2026-12-20: he read both, asked for no change, and
  directed that R19 and R20 begin.
- [x] R19. The shared pieces and their test program: orbital
  labels, the moment, the term lists, `radialIntegralTest`
  and the build entries (PSEUDOCODE 51.1 to 51.4; 51.12
  checks A and B). ARCHITECTURE 1, 2 and 4 gain the new
  directory in the same edit (17.11). Closed when both checks
  pass and their two tolerances are set from the run and
  written into 51.12.
  CODED 2026-12-20, not committed. Check B agrees with the
  engine's kernels to 6e-16; check A to 3e-14 for one-term
  functions and 6e-10 where two terms cancel. Limits are in
  51.12. Built by hand in `jobs/claude/basis_contract/build`
  and through CMake in `jobs/claude/basis_contract/cmake_build`.
- [ ] R20. `basisContract` itself: input, matrices, the solve
  for the four values of `EQUATION`, the finishing of each
  solution and the three output files (PSEUDOCODE 51.5 to
  51.11).
  CODED 2026-12-20, not committed, awaiting his reading. First
  runs under `jobs/claude/basis_contract/` (`r2_si_*`,
  `si_contract`, `r2_hydrogenic_z*`): silicon with
  `schroedinger` gives `contract`'s energies and coefficients
  to the printed digits; one electron at Z = 1 and 26 gives
  the closed Dirac energies. Two changes to the specification
  came out of them and are recorded where they apply: the
  sign rule (DESIGN 25.8, PSEUDOCODE 51.9) and the factors of
  check D (DESIGN 25.9, PSEUDOCODE 51.12).
- [ ] R21. `src/tests/test_basis_contract.py` with checks C, D
  and E for silicon, hydrogen and iron (PSEUDOCODE 51.12).
  Check C is the first test of ARCHITECTURE 17.8: the same
  functions as `contract`. The tolerance of check E is set
  from the run.
  WRITTEN 2026-12-21, not committed: 19 tests, all passing
  against the programs in `jobs/claude/basis_contract/bin`
  (`IMAGO_BIN` pointed there). They are SKIPPED in the
  ordinary suite until `basisContract` and
  `radialIntegralTest` are installed, which has not been
  done. Check E judges hydrogen's s and p blocks only; the
  reason and every limit are in 51.12.
- [ ] R22. The checks made by hand, under
  `jobs/claude/basis_contract/`: C to E for the other
  first-wave elements, check E at Z = 14 and Z = 80, and
  check F against the Grasp2K run records (DESIGN 25.9).
  Results are written into DESIGN 25. The run at Z = 80 is
  the measure of what a point nucleus costs (25.5).
- [ ] R23. First trial bases for H, C, N, O, Si and Fe in the
  present `atomSCF` potential, with `schroedinger`, `scalar`
  and `dirac_high_j`, run on the Level 1 reference systems
  (ARCHITECTURE 16.7) with the engine's scalar layer on and
  off. Answers DESIGN 25.11 item 4 (whether `scalar`
  solutions suit that layer) and item 5 (near linear
  dependence). Input files are written by hand until R24.
  Runs and a judgment by the programmer.
- [ ] R24. The driver script that runs the three steps for an
  element and stores the finished basis (ARCHITECTURE 17.7;
  17.10 items 5 and 6). Decides whether `makeBDB.py` is
  extended or a new script is written, writes the nuclear
  cut-off exponent to all three inputs from one value (DESIGN
  25.10 point 1), and settles what replaces `-subbasis` and
  `-basisVis` for a finished basis. Needs its own DESIGN.
- [ ] R25. The Gaussian list of each element for the Dirac
  and scalar equations (ARCHITECTURE 17.10 item 1). Belongs
  to the test programme of `atomic-basis.md`, whose plan was
  written for the Grasp2K route only and needs a revision to
  admit this one.
  SETTLED 2026-12-30, for when the lists are thinned: the
  engine does not assume that s and p use the same number of
  Gaussians. `basis.f90` gives each Gaussian of the list the
  number of orbital types that use it from the four counts
  separately, and its comment works an example with counts of
  22, 20 and 16. Tested on silicon with the core in the
  valence, full basis: the p count lowered from 21 to 18, and
  the count kept at 21 with the last three coefficients of
  every p function set to zero, give energy files that are
  identical byte for byte
  (`jobs/claude/basis_reach/trial/free/si_p_cut`, `si_p_zero`).
  What the engine does require is that the counts do not
  rise with l (s at least p, p at least d, d at least f), and
  that each l uses the first so-many Gaussians of the one
  list, counted from the widest. The three narrowest
  Gaussians of silicon's p list are worth 1e-6 Hartree.
- [ ] R26. `atomRSCF`: the Dirac local-density atom on a
  radial grid (ARCHITECTURE 17.6). DESIGN, PSEUDOCODE, code.
  Its design decides whether the relativistic correction to
  exchange is included. Brings the fourth and fifth checks of
  17.8, and is required before a relativistic basis is
  released for heavy elements (17.4).
  NEXT, by the programmer's direction of 2026-12-23. Its
  design must also meet R36: the functionals it offers are
  the engine's, named the same way.
  ARCHITECTURE 17.6 revised and DESIGN 28 drafted 2026-12-23.
  The five points of DESIGN 28.18 were ruled the same day.
  PSEUDOCODE 54 is written and awaits his reading; DESIGN 28.6
  (the first grid points), 28.8 (a reference functional) and
  28.10 (no virial test) were amended while it was written.
  54 was then revised for the rulings of DESIGN 29.10:
  Ceperley-Alder and the correction to exchange come from
  `O_XCFunctionals`. Coding follows the order of work of
  54.15, under `jobs/claude/atom_rscf/`. Steps 1 to 3 of
  54.15 are coded and committed (`9d3a420`, 2026-12-23), not
  installed: `atomicPhysics.f90` (shared with
  `basisContract`, whose 20 tests pass and whose silicon
  basis files are unchanged), the comments of
  `src/radialGrid.f90` (silicon `atomSCF` output unchanged),
  `atomXC.f90`, `atomXCTest` and `test_atom_rscf.py`.
  gfortran warns that the three functionals of `atomXC.f90`
  do not use their spin-difference argument, which is by
  design. Step 4 is coded and committed (`b8e1d7f`,
  2026-12-23): the whole program, because its tests need a
  program that runs (PSEUDOCODE 54.17 lists this and ten
  other things found while coding, which await his
  reading). Step 5 is done (2026-12-24), not committed: the
  self-consistent cycle ran correctly on first use, and
  tests 8 to 11 and 15 to 18 pass (74 tests in the file).
  PSEUDOCODE 54.18 records what differs from 54.14: the
  tolerances against `atomSCF` are set by `atomSCF`'s own
  accuracy, and the potential has a step where the density
  falls below the functional's cut (R47). Step 6 is done
  (2026-12-24), not committed: test 13 is written and passes
  (75 tests in the file), and the checks by hand are run in
  `jobs/claude/atom_rscf/step6/` with their numbers in
  DESIGN 28.14 and PSEUDOCODE 54.19. `schroedinger` and
  `dirac` agree with the NIST tables to about 1e-6 Hartree
  (silicon, iron) and with `basisContract` as far as the fit
  and the Gaussian list allow. Three things are open and are
  his to rule on or to have examined: `scalar` is not the
  same equation in `atomRSCF` and `basisContract` (R49); the
  `scalar` density is not that of the NIST tables (R50); the
  relativistic uranium atom is not converged on the default
  grid (R51). (R49 and R50 have since been ruled on and
  coded; see their entries.) Step 7 of 54.15, the comment
  in `potentialUpdate.F90` above `wignerXC` (54.5), was
  added 2026-12-25, which ends the steps of 54.15. Open
  still: uranium through the chain (R37) and R51. That
  comment was never committed: PSEUDOCODE 55, coded the
  same day, deleted the routines it stood above.
- [ ] R27. A nucleus of finite size as a second value of
  `NUCLEUS_MODEL` (DESIGN 25.5), and the question of the
  engine's own nuclear integral (ARCHITECTURE 17.10 item 3).
  Taken up with the heavy elements.
- [ ] R28. A basis file for the two-component and the
  four-component kind, designed together with the engine's
  reader for it (ARCHITECTURE 17.10 item 4; DESIGN 25.8).
  Waits for the engine's side of those layers (15.4).
- [ ] R31. The basis-quality report, `basisQuality.py`
  (ARCHITECTURE 17.12; DESIGN 26). COMES BEFORE R23, by the
  programmer's direction of 2026-12-21, so that the trial
  bases are judged by stated measures. DESIGN 26 was written
  that day and carries his rulings on its five points
  (26.12): the name, the three default limits for now, the
  fitter's measures imported from `interFit.py`, the Grasp2K
  comparison by the fitter's basis definition, and the
  refusal of a Gaussian list with a gap. He read the section
  as a whole on 2026-12-21. PSEUDOCODE 52 was written that
  day and he read it.
  CODED 2026-12-21 (`4126fff`, `44d589e`), not installed:
  `src/scripts/basisQuality.py`, `basisQualityrc.py`, both in
  the lists of `src/scripts/CMakeLists.txt`, and
  `src/tests/test_basis_quality.py` (90 tests, all passing;
  no compiled program needed). `test_basis_contract.py` now
  reads `waveFn.dat` through `read_basis_file` (20 passing
  against `jobs/claude/basis_contract/bin`). First use made
  by hand in `jobs/claude/basis_contract/quality_si_*`: the
  silicon `schroedinger` basis shows the mean radii of
  DESIGN 26.1 and the three order findings (5s, 5p, 4d).
  Three things the first runs corrected, each in its
  document before the code: the running total on a
  reference grid (PSEUDOCODE 52.9); the statement that no
  function can reach beyond the widest Gaussian (DESIGN
  26.4: silicon 4s has 1.50); and where the inflection of a
  node lies (note in PSEUDOCODE 52.7).
  The comparison with real Grasp2K runs was made for silicon
  on 2026-12-22 (section 2.4 of
  `dev/notes/basis-strategy-2026-12-23.md`).
  STILL OPEN: the three default limits are provisional
  (26.12); no mutation check of the tests; the gaps of R37.
- [ ] R33. What the functions a basis adds should be, and the
  potential they are solved in. ON HOLD behind R26 by the
  programmer's direction of 2026-12-23. TAKEN UP AGAIN
  2026-12-30, when VISION Principle 18 was added (the basis
  serves interpretation and spectra, not only energy). To be
  checked against that principle: ARCHITECTURE 17.3 (what
  `basisContract` takes as the added functions), 17.8 (the
  checks) and 17.12 (the basis-quality report), ARCHITECTURE
  16 where it states what a fitted basis is judged by, and
  DESIGN 25, 26 and 27. The programmer agreed the same day
  that the occupied orbitals stay the atom's own and the
  added functions get a construction with its own setting,
  not the edge of the Gaussian list; which construction is
  to be decided by scores on a fixed set of solids against a
  reference in which every Gaussian is free (first trials:
  `jobs/claude/basis_reach/trial/`). Not yet in
  ARCHITECTURE. The state of 2026-12-30, with the strategy,
  every measurement of that day and what is open, is in
  `dev/notes/basis-strategy-2026-12-30.md`: read that first.
  It also covers R34 and R35, and shows that the list of
  potential functions has to be decided together with the
  orbital basis. The earlier state: RESUME FROM
  `dev/notes/basis-strategy-2026-12-23.md`, which holds every
  measurement and every point decided; DESIGN 27 is an earlier
  draft, set aside, whose rulings are no longer awaited. State
  on that day: across 102 neutral atoms the energy order and
  the node counts are always right, and the radial order is
  wrong for nearly every added function, all of them unbound.
  A gentle wall applied only to the added functions, solved
  orthogonal to the kept ones, cures the bends and largely the
  order of added d functions in silicon and iron; nothing
  tried changes the order of added s and p. Open: whether
  radial order is a requirement at all; the untested idea of
  splitting the occupied orbital; and a fixed set of solids to
  judge a candidate basis by (R23). The first account, of
  2026-12-21, follows. The functions a basis adds are unbound in the
  neutral atom's potential, which is why 5s lies inside 4s,
  5p inside 4p and 4d inside 3d in silicon, and lowering the
  smallest exponent from 0.12 to 0.10 only stretches the
  picture. Trials of that day, under
  `jobs/claude/basis_contract/alpha_min/` and
  `ion_potential/`: an added ion tail cures the d functions
  and binds 4s and 4p; 5s and 5p do not fit in the list at
  any charge up to 3: no combination of the s list reaches a
  99% radius beyond 6.14 Bohr (0.12) or 6.70 (0.10). Also
  found: `gaussFit` fits an ion's potential well but can end
  on a pair of exponents next to zero, one of them negative,
  with a return code of zero.
- [ ] R34. How a user chooses a basis: a `basis` keyword for
  `makeinput.py` (range `old_style` / `standard` / `adaptive`,
  and growth by n or by angular momentum), the basis still
  made when the input is built, and a way to change one
  element's definition from the run directory in place of
  `-subbasis` and copied database files. The programmer's
  proposal of 2026-12-23; section 4 of
  `dev/notes/basis-strategy-2026-12-23.md` lists what is
  decided (made at input time; the functional and the
  equation follow `-xccode`; `adaptive` is held fixed by the
  user, not by code) and what is not (the file format; the
  cache key). Enters at VISION Principle 17 and ARCHITECTURE
  17, then the `makeinput.py` interface. Overlaps R24, which
  is to be read with it.
- [ ] R35. The rule that gives each element its smallest
  exponent for the `standard` range. Starting point: the
  covalent and ionic radii. Observations and one candidate in
  section 5 of `dev/notes/basis-strategy-2026-12-23.md`; a
  reach R corresponds to an exponent of (2.13 / R)^2. First
  step when resumed: the table for every element offered
  there. Waits for R26. Belongs with R25.
- [ ] R36. One functional along the whole chain: `atomRSCF`,
  `basisContract`, the engine. Every shipped atom was made
  with `atomSCF` code 1 (Wigner) whatever the engine is told;
  `atomSCF` has codes 0 to 6 and `xc_code.dat` also has PBE.
  Fitted potentials for each supported functional are to be
  computed ahead and stored (decided 2026-12-23). The first
  part is a requirement on the design of R26.
- [ ] R37. Defects found on 2026-12-21 and 22, none acted on
  (section 6 of `dev/notes/basis-strategy-2026-12-23.md`).
  `gaussFit` can return a negative exponent with success;
  nobelium's shipped `gauss.fit` has two. `basisQuality.py`
  has no finding for too many peaks and counts ripples of
  negligible height (a change to DESIGN 26.4 and 26.10).
  Bends in 20 bound d functions of the minimal basis have no
  known cause. Only the Schroedinger equation was surveyed.
  Two more, found 2026-12-30 while every element was run in
  `atomRSCF` for the table of R35
  (`jobs/claude/basis_reach/`), neither acted on. The shipped
  `atomSCF.dat` of nobelium gives 5f one electron where the
  neutral atom has fourteen, so the shipped nobelium atom is
  an ion of charge 13; this is the likely cause of the two
  negative exponents in its `gauss.fit`. And `atomRSCF` with
  `EQUATION dirac` stops on thallium at iteration 28, "the
  energy of orbital 6s(1/2) did not converge", while the
  change of the potential was falling steadily (1e-4);
  thallium runs with `schroedinger` and `scalar`, and all 102
  other elements run with `dirac`. Cause not examined; the
  run is `jobs/claude/basis_reach/runs/dirac/tl/`.
- [x] R38. One module of exchange-correlation functionals that
  the engine and `atomRSCF` both compile, in place of the two
  codings that ARCHITECTURE 17.6 allows for now. Means taking
  the routines out of `potentialUpdate.F90`; a large change to
  the engine, deferred by the programmer on 2026-12-23. Until
  then a test compares the two codings and each names the
  other in a comment.
  BEGUN 2026-12-23 by R42: the module is `O_XCFunctionals`
  (ARCHITECTURE 18), and Ceperley-Alder is the first
  functional in it. The rest move one at a time by the steps
  of ARCHITECTURE 18.5: Wigner (with R40), Hedin-Lundqvist,
  von Barth-Hedin, then `pbe` (after R44). `oldEXCORR`,
  codes 152 and 352, is to be retired and not moved (the
  programmer, 2026-12-23); what becomes of its two rows of
  `xc_code.dat` is decided then.
  2026-12-25: the programmer withdrew the deferral for the
  two functionals coded twice ("Let's not do the
  duplication. I changed my mind."). Wigner and
  Hedin-Lundqvist move now: ARCHITECTURE 18.8, DESIGN 30,
  PSEUDOCODE 55, written that day. He ruled the same day for
  the low-density cut-off and for unrounded Wigner in the
  same step (DESIGN 30.10 items 1, 2); what is recomputed
  afterwards (item 3) is open.
  CODED 2026-12-25, steps 1 to 8 of PSEUDOCODE 55.7, not
  committed and not installed. The engine's four routines
  and the two copies in `atomXC.f90` are gone; both programs
  call `wigner` and `hedinLundqvist` of `O_XCFunctionals`.
  Checks in DESIGN 30.9: old against new as predicted;
  cubic KNbO3 total energy -0.0197 Hartree with Wigner and
  7e-7 with Hedin-Lundqvist; silicon in `atomRSCF` the same
  byte for byte. Left of R38: von Barth-Hedin, `pbe` (after
  R44), the retiring of `oldEXCORR`. Not done: an engine run
  on a cell with empty space, to see what the low-density
  cut-off does to Wigner there; a run of the MPI build.
  2026-12-26: three rulings on what is left (ARCHITECTURE
  18.9). von Barth-Hedin moves next; `oldEXCORR` is retired
  with it and the rows for 152 and 352 leave `xc_code.dat`
  ("Remove the rows"); `pbe96` is repaired now (his ruling
  of 2026-12-27, in place of waiting), so the order after
  this is R44, the move of `pbe`, then step 7 of
  ARCHITECTURE 19.6. DESIGN 38 is drafted for the first two
  and its five items are ruled (38.11): the engine's
  constants stay, the row keeps its name, the threshold is
  10^-8 as for the rest of the module (the other
  low-density matters are R58), tau_c is kept, and
  `12_iron_152` leaves the reference set. Coded 2026-12-27
  by PSEUDOCODE 64, steps 1 to 10 of 64.8: `vonBarthHedin`
  is in the module, `oldEXCORR`, `g1`, `g2` and the rows 152
  and 352 are gone, 21 reference runs are the same byte for
  byte and `11_iron_151` is within 3.9e-6 Hartree (DESIGN
  38.10). Not installed; the engine and `xc_code.dat` are
  installed together. `pbe` followed by 2026-12-29 (R44;
  DESIGN 39.10), so every functional of the engine is in
  the module. Installed by the programmer 2026-12-29;
  R38 is done. The one choice among the functionals, in
  the module, is step 7 of ARCHITECTURE 19.6 (R43; DESIGN
  40). Seen and not opened:
  ARCHITECTURE 2 and 3 do not yet name the step modules of
  ARCHITECTURE 19 (`O_SCFExchCorrPot` and the others);
  only the lines about the functionals were corrected.
- [ ] R39. The `libxc` library (https://libxc.gitlab.io/) as
  the source of functionals for the engine and the atomic
  programs, with room kept for functionals of Imago's own.
  The programmer's intention, stated 2026-12-23; enters at
  VISION. `atomRSCF` is built with its functional behind one
  interface so that this needs no change to the rest of it.
  2026-12-29: the programmer ruled that a functional of the
  gradient takes the library's form now (derivatives of the
  energy out, the caller builds the potential), that the
  library must not preclude functionals of Imago's own, and
  that its functionality and efficiency are wanted.
  ARCHITECTURE 18.10 is written on that and ruled by him
  the same day: the choice of functional is made at run
  time; the library is linked statically where it is found
  at build time, and Imago builds without it. 18.10 gives
  the order of work; the library is its last step and
  begins with installing it (neither compiler environment
  holds it). What 18.10 says of the library is from memory
  and is to be checked against the library's manual before
  a DESIGN rests on it.
- [ ] R40. The Wigner functional in the engine (`wignerXC`,
  `wignerXCEnergy`) has its constants rounded to three
  figures: 0.738 for 0.738559 and 0.984 for 0.984745 in the
  exchange, and a correlation term that is 0.2% below
  Wigner's -0.44 / (r_s + 7.8). Energy for each electron is
  0.08% to 0.12% smaller in size than the unrounded form over
  r_s = 0.1 to 10. To be unified on the unrounded form (ruled
  2026-12-23); `atomRSCF` is coded with it. Changing the
  engine changes every total energy computed with codes 100
  and 300 and goes down the chain as its own step. The
  engine's Ceperley-Alder and Hedin-Lundqvist routines carry
  constants and the exponent 0.33333333 in single precision
  (about seven figures); to be examined in the same step.
  2026-12-25: carried out by DESIGN 30 and PSEUDOCODE 55
  together with the move of R38, for Wigner and
  Hedin-Lundqvist; measured there as 0.08% to 0.14%. The
  engine's Wigner also has no low-density threshold (DESIGN
  30.4). The single-precision constants of the functionals
  that stay were not read.
- [ ] R41. Two functionals of `atomSCF` are coded wrongly.
  Found by reading on 2026-12-23; neither is used by any
  shipped atom, all of which use code 1 (Wigner), and
  `atomSCF` is not to be changed, so this is a record.
  Code 5 (`ceperleyAlder`): the two ranges of r_s are
  exchanged (the form meant for r_s above 1 is applied below
  1 and the reverse), and in the first range the result for
  full spin alignment is stored over the result for none.
  Code 2 (`hidenLundqvist`): the potential has the factor
  0.45 where the energy has 0.045; the potential is ten
  times too large.
- [ ] R42. The engine's Ceperley-Alder routines
  (`ceperleyAlderXC`, `ceperleyAlderXCEnergy`,
  `ceperleyAlderSP` in `potentialUpdate.F90`) appear to apply
  half the correlation of the functional. Each adds an
  exchange energy in Rydberg to a correlation energy computed
  with Perdew and Zunger's constants and halves the sum; the
  constants are already in Hartree (DESIGN 28.8 gives the
  reasoning). Found by reading on 2026-12-23, NOT confirmed
  against the paper and not tested. If right, codes 101, 301,
  150 and 350 are affected. `ceperleyAlderSP` also uses the
  constant of the unpolarized gas for the fully polarized one
  above r_s = 1, and its core branch below r_s = 1 has
  `CP*lnrs` where the other branches have `CP*rs*lnrs`. May
  bear on R10.
  TAKEN UP 2026-12-23 on the programmer's word; the argument
  that the reading holds is DESIGN 29.2. Designed, ruled
  (DESIGN 29.10) and checked by `/refine` the same day:
  ARCHITECTURE 18 (the module of functionals that R38
  names, begun with this functional and with the
  relativistic correction to exchange as a routine of its
  own), DESIGN 29 and PSEUDOCODE 53. Step 1 of PSEUDOCODE
  53.7 is coded (2026-12-23): `src/xcFunctionals.f90`,
  `xcFunctionalTest` and `test_xc_functionals.py`, built
  and passing under `jobs/claude/r42/`, not installed. The
  engine is unchanged. Step 2 of 53.7, the old routines
  against the new, was run 2026-12-23 under
  `jobs/claude/r42/old_vs_new/`: every difference is one
  that DESIGN 29.1 names (result in DESIGN 29.9 check 8).
  Step 3 of 53.7, cubic KNbO3 with the unchanged installed
  engine (serial, built 2026-12-08), was run 2026-12-23 in
  `jobs/claude/r42/knbo3_before/` (`makeinput.py -xccode N
  -kpd 200`, 14 iterations each). Code 101: total energy
  -102.83830926, exchange-correlation energy -22.59701, gap
  0.03793161, all in Hartree. Code 150: -102.77763961,
  -22.53628, 0.03787776, and a magnetic moment of -0.00203
  where none is expected. The difference of 0.0607 Hartree
  between the two is that of R10. Step 4 of 53.7 is done
  (2026-12-24), not committed: `makeSCFPot` calls
  `ceperleyAlder` of `O_XCFunctionals` for codes 101, 301,
  150 and 350, the three old routines are deleted, and both
  engines are built in `jobs/claude/r42/cmake_build` and
  copied to `jobs/claude/r42/bin`. Steps 5 to 7 are done
  (2026-12-24), not committed. The full suite: 2005 pass,
  one expected failure, and one failure that is not of this
  work (`test_element_data.py`, `test_silicon_coeffs`: the
  test expects the silicon Lennard-Jones value that commit
  `6b61c29` replaced). KNbO3 with the corrected engine
  (`jobs/claude/r42/knbo3_after/`): codes 101 and 150 now
  give the same exchange-correlation energy, -23.75168, and
  the same total energy to 1e-8 (DESIGN 29.9 check 6, which
  closes R10); the total energy with code 101 falls by 1.118
  Hartree and the gap rises by 0.00026 (check 7). Code 150
  still reports a small magnetic moment (-0.00092) where
  none is expected: R48. ARCHITECTURE 1 to 4 have their
  entries. Step 8: the programmer installed the mpi engine
  and the scripts 2026-12-24 (his report; the serial
  environment was not mentioned).
  Still his: the comparison with the paper (DESIGN 29.9
  check 5; R46).
- [ ] R43. Divide `makeSCFPot`, one routine of about 2,160
  lines in `potentialUpdate.F90`. The programmer's intention,
  stated 2026-12-23; not designed. Exchange and correlation
  is one part of it. ARCHITECTURE 18.4 says how the
  functional module is kept clear of it: the module takes the
  evaluation at a point and leaves the loop, the arrays and
  the fit as they are. Enters at ARCHITECTURE.
  2026-12-25: planning begun at his request. ARCHITECTURE 19
  is a first draft: the ten parts of the routine, a proposed
  division into modules with mixing and the convergence
  measure taken out first, an order of work that starts with
  reference runs, and seven questions for him (19.9). All
  seven RULED the same day (19.9, 19.11 to 19.13): several
  modules named `O_SCF...`; steps 1 to 4 first; Broyden's
  and Pulay's methods and other spin treatments to be
  allowed for; four measures of convergence reported; the
  inactive code sorted into kept, recorded and removed,
  with nothing revived yet. The reference runs were made
  the same day on his approval (19.14;
  `jobs/claude/scf_reference/`); three things they could
  not reach are R44, R52, R53. Step 1 of 19.6, the cutting
  into internal routines, designed, ruled on, coded and
  checked 2026-12-25 (DESIGN 32 with the results in 32.8;
  PSEUDOCODE 57; `jobs/claude/makescfpot_step1/`). Not
  installed. Step 2, the sorting of the inactive text,
  likewise the same day (DESIGN 33 with six further
  rulings in 33.8 and the results in 33.9; PSEUDOCODE 58;
  `jobs/claude/makescfpot_step2/`). Not installed. Step 3,
  mixing to its own module `O_SCFMixing`, coded and checked
  2026-12-26 (DESIGN 34 with six rulings in 34.10 and the
  results in 34.9; PSEUDOCODE 59;
  `jobs/claude/makescfpot_step3/`). Not installed. Step 4,
  stage A, the measure and the decision moved to
  `O_SCFConvergence` with nothing a run produces changed,
  coded and checked 2026-12-26 (DESIGN 35 with eight rulings
  in 35.10 and the results in 35.9; PSEUDOCODE 60;
  `jobs/claude/makescfpot_step4/`; 23 reference runs, nickel
  oxide left out by R56). Not installed. Stage B, the
  measures of energy, density and spin with their limits in
  `imago.dat` and the new columns of the iteration file,
  coded and checked the same day (PSEUDOCODE 61; results in
  DESIGN 35.9; `jobs/claude/makescfpot_step4b/`). Not
  installed; when it is, the engine and the scripts must go
  together, and decks made before need `makeinput` run
  again. Step 5 (named arrays for the numbered columns)
  coded and checked 2026-12-26 in three commits (DESIGN 36
  with six rulings in 36.9 and the results in 36.10;
  PSEUDOCODE 62; `jobs/claude/makescfpot_step5/`). Not
  installed. Steps 1 to 5 of 19.6 are now done. Step 6 (the
  remaining steps to their own modules) designed and ruled
  on 2026-12-26 (DESIGN 37, seven rulings in 37.10;
  PSEUDOCODE 63), then coded and checked the same day in
  seven commits (results in DESIGN 37.12;
  `jobs/claude/makescfpot_step6/`). `potentialUpdate.F90` is
  756 lines and holds `makeSCFPot` alone. Not installed.
  Steps 1 to 6 of 19.6 are now done. NEXT: step 7 (the one
  call of the functional). R38 and R44, which it waited on,
  were done and installed by 2026-12-29. DESIGN 40 is
  drafted for it (2026-12-29) and ruled on the same day:
  the six items of 40.11 as proposed, with spin
  polarization for the functional of the gradient kept
  open (40.12; R59). No PSEUDOCODE yet, nothing coded.
  ARCHITECTURE 18.10 (ruled 2026-12-29) then changed the
  form of a functional of the gradient and made the one
  call take a whole mesh, so DESIGN 40 is to be revised
  before its PSEUDOCODE, and it comes AFTER the DESIGN for
  the new form of `pbe` and the engine's fit by parts.
  That is DESIGN 41, drafted 2026-12-29. Its first test
  found that by parts is not exact on the engine's sample
  points, because the engine fits there and does not
  integrate (41.2; R60). The programmer ruled the same day
  to go by parts on condition of seeing the energies both
  ways before the old path is removed (41.11). PSEUDOCODE
  66 was approved and coded through its step 9 the same
  day. The comparison of step 4 showed quartz 2.8
  millihartree apart at the default radial spacing of the
  sample points and the two ways together at a finer one;
  he ruled: "Accept by parts with a 0.9 default for
  gradient functionals (and 0.8 for non-gradient
  functionals)." (DESIGN 41.13, which has the results of
  every check; R61.) Coded and checked, NOT installed:
  the module, the engine's three files, the
  test program and its tests (committed `99ca950`). The
  default spacing in `makeinput.py` (PSEUDOCODE 66.10) was
  then ruled on, coded and tested, and the new baselines
  of the runs with `pbe` made
  (`jobs/claude/pbe_form/runs_baseline/`). What is left of
  DESIGN 41 is the install, on his word: the engine and
  `makeinput.py` with `makeinputrc.py` go together, and a
  copy of `makeinputrc.py` that a user keeps is covered by
  the fall-back. Installed by the programmer 2026-12-29.
  Then, in the order of ARCHITECTURE 18.10: DESIGN 40 was
  revised to whole meshes and ruled on 2026-12-30 (40.13:
  the running sums stay loops, on a measurement; R62), and
  PSEUDOCODE 67 was written for it and ruled on (67.9).
  Step 7 of ARCHITECTURE 19.6, the one call of the
  functional, was then coded and checked 2026-12-30
  (commits `15762bd`, `0341bd1`, `20e8958`, `d5c700d`;
  results in DESIGN 40.14; work in
  `jobs/claude/one_call/`): the 22 reference runs and two
  helium runs byte for byte, the three rows the engine
  must refuse refused, a new row of the table used with
  no change to the engine, `von-barth-hedin` offered by
  `atomRSCF`. Installed by the programmer 2026-12-30,
  together with the repair of BUG-037; the baselines for
  later work are `jobs/claude/one_call/runs_baseline/`
  (DESIGN 40.14). Next in the order of
  ARCHITECTURE 18.10: `pbe` with spin (R59), then the
  library (R39). Left
  open by step 6, and small: the 0.02 s that the stage gained
  on KNbO3 (DESIGN 37.12 item 8), whose cause was not looked
  for.
- [x] R44. Two things noticed in the `pbe` part of
  `makeSCFPot` while reading for R42, neither examined
  (PSEUDOCODE 53.8). The call of `pbe96` for the core density
  passes `exchCorrRho(10,j)` where `exchCorrRhoCore(10,j)`
  appears to be meant. Several second derivatives of the
  density (`SXY`, `SXZ`, `SYZ`, and the first term of `SXX`,
  `SYY`, `SZZ`) are sums of the operator with no density
  coefficient. Codes 200 and 400 would be affected. A third:
  `pbe96` forms a radius as (3/4) pi rho to the one-third
  power where 3 / (4 pi rho) is expected; whether the value
  is used was not looked at.
  2026-12-25, a fourth, seen and not examined: codes 200 and
  400 print an exchange-correlation energy and a total
  energy of NaN in every iteration, with a finite potential
  and a cycle that converges
  (`jobs/claude/scf_reference/runs/04_silicon_200`,
  `15b_knbo3_400`; ARCHITECTURE 19.14).
  2026-12-25, a fifth, by reading only (DESIGN 32.10):
  where `makeSCFPot` forms the second derivatives of the
  density for this functional, `SXY`, `SXZ` and `SYZ` are
  sums of the mesh operator alone with no density in them,
  and in `SXX`, `SYY`, `SZZ` the density multiplies only the
  second of two terms. The same for the core. Possibly the
  source of the NaN. Not to be repaired during the division
  of `makeSCFPot` (his ruling, ARCHITECTURE 19.14).
  2026-12-27: to be repaired now (his ruling, ARCHITECTURE
  18.9). Read that day against Perdew, Burke and Ernzerhof,
  Phys. Rev. Lett. 77, 3865 (1996) and the setup code in
  `exchCorr.f90`. Confirmed by reading: all of the above,
  and the radius IS used (it feeds the whole correlation
  part). Three more found. (a) In `makeECMeshAndOverlap`
  the stored derivative rows multiply the running sum by
  the exponent instead of the new term, so they are wrong
  whenever more than one site or cell contributes. (b) The
  second term of `SXX`, `SYY`, `SZZ` lacks the exponent.
  (c) `pbe96` adds a term (`ECZET`) that is zero for equal
  spins. Also: first derivatives of the core and spin
  densities are forced to be at least 1e-8, and nothing
  guards a density or a gradient of zero. The exchange
  part and the formulas of the gradient correction agree
  with the paper. DESIGN 39 is drafted (repair and move
  together) and its six items are ruled as proposed
  (39.11). Nothing is done about setup files made before
  the change: such runs are made again from the start (his
  ruling, 39.11). PSEUDOCODE 65 is written and accepted
  (2026-12-27), with two rulings (65.8). Coded 2026-12-27
  to 2026-12-29, steps 1 to 11 of 65.7, and all nine
  checks of DESIGN 39.10 passed: the three runs with `pbe`
  print finite energies where they printed NaN; the 19
  other reference runs are the same byte for byte; the
  helium atom gives -2.89157 Hartree against a published
  -2.8929. Installed by the programmer 2026-12-29, the
  engine and `xc_code.dat` both; the three runs of
  `jobs/claude/r44_pbe/runs_check6` are the baselines for
  the `pbe` reference runs from here on. Left open, and
  small enough not to hold the box: two figures of 39.10
  (helium, and the silicon atom) are from memory and want
  checking
  against a paper in hand. Not followed up: why the
  frozen-core total of silicon is higher with `pbe` than
  with Ceperley-Alder while the all-electron total is
  lower (39.10, check 9, gives the explanation that fits).
- [ ] R45. The functional of Vosko, Wilk and Nusair in the
  engine. The programmer's intention, stated 2026-12-23.
  `atomRSCF` codes it as a reference functional that no
  basis is to be made with (DESIGN 28.8; PSEUDOCODE 54.5).
  It enters the engine through `O_XCFunctionals` by the
  steps of ARCHITECTURE 18.5, with a DESIGN section of its
  own that includes the form for unequal spin populations
  and a row of `xc_code.dat`. On that day the coding in
  `atomRSCF` is removed and the mark `reference_only` with
  it.
- [ ] R46. Compare with the papers, before a basis made by
  `atomRSCF` is released, what was written from memory or
  taken from existing code (DESIGN 28.19, 29.11): the
  constants of Vosko, Wilk and Nusair (DESIGN 28.8); the
  formulas of Wigner and of Hedin and Lundqvist; the
  factors of MacDonald and Vosko (DESIGN 29.12); the table
  of Perdew and Zunger (DESIGN 29.9 check 5, which is the
  programmer's); and the bibliographic entries that
  `references.md` lists as not checked. A test is added
  only from numbers taken from a paper in hand.
- [ ] R49. `scalar` is two different equations in the chain.
  `atomRSCF` solves the equation of Koelling and Harmon
  (DESIGN 28.2); `basisContract` averages the Dirac matrix W
  over the two j (DESIGN 25.4). They agree for l = 0 and
  differ for l > 0: for one electron and a bare nucleus the
  2p energies differ by 3.5e-3 Hartree at Z = 26 and by 6.6
  at Z = 92; in the atoms, silicon 2p by 2.9e-5 and iron 2p
  by 2.0e-3 (DESIGN 28.14, results of check 4, found
  2026-12-24 in `jobs/claude/atom_rscf/step6/`). The
  potential a basis is made in and the functions made in it
  therefore do not belong to one equation when `scalar` is
  chosen. The programmer's decision, entering at DESIGN 25.4
  and 28.2: which equation the chain uses, and so which
  program changes. To be weighed: the engine's own scalar
  layer agrees with both only to second order in Z/c; the
  Koelling-Harmon form is the one the NIST tables check; the
  averaged-W form is the one a basis of Gaussians solves
  without an energy inside the operator. Until it is ruled,
  `dirac` and `schroedinger` are consistent along the chain
  and `scalar` is not.
  RULED 2026-12-24: "let's use the matrix average and then
  solve." `atomRSCF` changes; `basisContract` does not.
  DESIGN 28.20 is drafted and awaits his reading: the
  equation as two radial equations (tested against
  `basisContract` on a bare nucleus before it was written),
  solved for l > 0 by joining two solutions from each side,
  with the present solver kept as the first stage. Also
  ruled 2026-12-24: "Keep Koelling-Harmon reachable as a
  reference", as a value of `EQUATION` that writes no
  potential file, tested against the NIST scalar tables.
  He read 28.20 on 2026-12-24. PSEUDOCODE 54.20 is written
  and awaits his reading: the four first-order equations,
  the second stage of the solver, the new tests 19 to 22
  and the order of work (54.20.11). The method was tried on
  the grid first (`jobs/claude/atom_rscf/scalar_avg/`).
  CODED 2026-12-24 (steps 1 to 3 of 54.20.11), not
  committed. Tests 19 to 22 pass; test 13's 2p tolerance is
  back to 1e-5. Basis less grid, 2p: silicon 2.7e-7 (was
  2.9e-5), iron 2.1e-6 (was 2.0e-3); bare nucleus to 1.1e-7
  of the energy at Z = 26 and 92 (DESIGN 28.14, results
  after 28.20). Uranium costs 48 s where it cost 10.
  LEFT OPEN: (a) uranium could not be taken through the
  chain, because `gaussFit` returned a negative exponent
  for its new potential (R37); its orbitals were checked
  against a separate program only. (b) What 54.20.12 items
  4 to 10 record has not been read by the programmer; item
  7 (a zero crossing of P in the far tail of a `scalar`
  orbital, which the measures now pass over) is the one
  with physics in it. Committed `de5e066`.
  RULED 2026-12-25 on item 7: keep the crossing out of the
  count of nodes, record it separately, and raise the limit
  below which a crossing belongs to the tail to 2e-10 of
  the peak. Done: `num_tail_nodes` and `tail_node_radii` in
  the record (DESIGN 28.11, PSEUDOCODE 54.20.8); uranium
  3p, 5p and 6p each show one, at 1.68, 8.85 and 30.5
  Bohr. Coded, not committed. That the crossing belongs to
  the equation is reasoned from it and not proved.
- [ ] R50. The density of the `scalar` equation in `atomRSCF`.
  DESIGN 28.2 builds it from the large and small parts of
  each orbital; the NIST scalar tables build it from the
  large part alone, and with that one change `atomRSCF`
  reproduces them to 1e-6 Hartree (DESIGN 28.14, results of
  check 5). As designed the 1s energy differs from the
  tables by 4.8e-3 Hartree in silicon and 6.3 in uranium.
  The programmer's decision, with R49: the engine's density
  is made of the basis functions alone and has no small
  part, which argues for the large part alone; the Dirac
  density, which `scalar` is meant to approximate, has both.
  RULED 2026-12-24: "use the large part alone." In DESIGN
  28.20 with R49; `dirac` keeps both parts. CODED 2026-12-24
  (step 1 of PSEUDOCODE 54.20.11), with the reference
  equation `koelling_harmon`; tests 20 to 22 of 54.20.10
  pass, the NIST tables within 1.1e-6 Hartree for silicon
  and iron in all three of their equations. Committed
  `3530388`.
  RULED 2026-12-25, on the mean radius, which the two
  programs took from different things for `scalar`
  (54.20.12 item 4): "I'd like to report both numbers ...
  we will use the radius obtained from the large part alone
  to make decisions (for the time being)." `basisContract`
  now records `mean_radius_large` beside `mean_radius`
  (DESIGN 25.8, PSEUDOCODE 51.9); test 13 compares with it
  and its tolerance is back to 1e-4. Coded, not committed.
  NOT DONE, and not asked: `atomRSCF` reports one mean
  radius only, of both parts for `dirac` and of the large
  part for the others.
- [ ] R51. The grid and a heavy nucleus. With the default
  grid (80, 5, 50) the relativistic uranium atom is not
  converged to the 1e-6 Hartree of DESIGN 28.14 check 7:
  orbital energies move by 4e-5 and the total energy by
  1.4e-3 when B is doubled, and by 8e-6 and 2e-4 more when it
  is doubled again. The Schroedinger uranium atom moves by
  7e-6 and is then converged; silicon by 6e-8. Not examined.
  First things to try: the bare-nucleus uranium orbitals
  with B doubled (the tests of one electron pass at B = 50,
  which suggests the orbitals are not the cause and the
  density or the energy integrals near a point nucleus are,
  where the density rises as a power of r that is not a
  whole number); and whether the grid guidance of
  `radialGrid.f90` should give a heavier default for
  relativistic heavy atoms.
- [ ] R47. The step in the atomic potential where the density
  falls below `smallThresh`. Every functional of
  `O_XCFunctionals` and `O_AtomXC` returns zero below 1e-8
  electrons per cubic Bohr (ARCHITECTURE 18.2), where the
  exchange-correlation potential is still about -0.0038
  Hartree. The potential `atomRSCF` writes therefore has a
  step of that size at the radius where the density crosses
  the cut (12.9 Bohr in silicon), which `atomSCF`'s potential
  does not have. Measured 2026-12-24 (PSEUDOCODE 54.18 item
  2): removing the cut lowers the silicon orbital energies by
  about 4e-7 Hartree. Not examined: what `gaussFit` makes of
  a potential with a step, and whether the engine's use of
  the same cut on its own mesh matters there. A question for
  the programmer, entering at DESIGN 28.8 and 29: keep the
  cut in the atom for the sake of one coding with the
  engine, lower it for the atom alone, or lower it for both.
- [x] R32. `contract` and `basisContract` write, for each
  function, as many coefficients as the index of the last
  exponent its l uses, and the engine reads as many as the
  number of exponents it uses (`readRadialFns`). The two
  differ for a Gaussian list with a gap, which the engine
  would then misread with no message. No list of the shipped
  database has a gap (693 checked, 2026-12-21), so nothing in
  use is affected. Found while writing the seam inventory of
  DESIGN 26.10.
  CLOSED for `basisContract` 2026-12-21, not committed: by
  his ruling it refuses such a list at input, for now
  (PSEUDOCODE 51.6; one test added, 20 passing). `contract`
  is left as it is.

Open questions of the second route that are not increments:

- [ ] R29. `basisContract` replaces `contract` when the
  programmer is satisfied with the quality of its results, its
  performance and its integration, and not before (his ruling,
  2026-12-20, restated 2026-12-21; ARCHITECTURE 17.10 item 7).
  This is a DECIDED matter and not a question: the box stays
  unticked only because the replacement itself is work still
  to be done. Check C of R21 is one condition of it.
- [ ] R30. The name under which a basis set made by this
  route is released (ARCHITECTURE 17.10 item 9; DESIGN 20.8).
  The potential database is NOT part of this work (the
  programmer, 2026-12-20; 17.10 item 8): improving the
  starting potentials is a separate activity.

- [ ] R5. Measure the narrow-Gaussian stand-in for the delta
  function, element by element (DESIGN 16.13 check 3). Begins
  by reading the contracted basis file format and writing the
  tool's specification into PSEUDOCODE 42; not to be coded
  before that.
- [ ] R6. Published comparison (Ni, Nb, Ce, ferromagnetic Fe)
  and dependence on the basis (DESIGN 16.13 checks 7 and 8).
  Runs and a judgment by the programmer, not code.

Open questions that are not increments:

- [ ] R7. Per-spin total energies: `makeSCFPot` gives the
  whole electrostatic energy to each spin direction, so the
  two do not add up to the total (PSEUDOCODE 42.13). Is the
  per-spin number used for anything?
- [ ] R8. The features of a calculation (functional, spin
  treatment, relativistic layer) as separate entries of the
  engine's input, checked by the engine. DESIGN 17 settles
  selection without it: one row per permitted combination,
  chosen by code. Open only for the case where one row per combination becomes a
  burden (ARCHITECTURE 15.3, "What remains open"). Needs its
  own design.
- [ ] R9. Forces omit the mass-velocity term and have not been
  examined for the Darwin term (DESIGN 16.9).
- [x] R10. The unpolarized and polarized forms of one
  functional give different exchange-correlation ENERGIES for
  a density with no spin difference: codes 101 and 150 on
  cubic KNbO3 differ by 0.0607 Hartree (-22.59701 against
  -22.53634) while every other energy, the eigenvalues and
  the potential agree. Codes 301 and 350 differ by the same
  amount. Found by check 2 of DESIGN 16.13; it predates the
  relativistic work and is not caused by it.
  CLOSED 2026-12-24 by R42. The cause was an error in the
  energy at the core density of the old polarized routine
  (DESIGN 29.1, defect 3: a factor of r_s missing from one
  term). With the one routine of `O_XCFunctionals` serving
  both codes, in `jobs/claude/r42/knbo3_after/`: codes 101
  and 150 both give -23.75168 Hartree and total energies of
  -103.95624750 and -103.95624751; codes 301 and 350 both
  give -23.79139 and -104.43905827 (DESIGN 29.9 check 6).
  The corrected engine is built and not installed.
- [ ] R48. A magnetic moment where none is expected. Cubic
  KNbO3 with code 150 and no spin difference asked for ends
  with a moment of -0.00092 electrons (-0.00203 with the
  engine before R42), and its gap differs from that of code
  101 in the fifth figure. With code 350 the moment is
  -0.00001. Seen 2026-12-23 and 2026-12-24 in
  `jobs/claude/r42/knbo3_before/nr150` and
  `knbo3_after/nr150`; not examined. It is not R10: the
  energies of the two codes now agree. First question:
  whether the spin difference starts at exactly zero or is
  seeded, and whether it is shrinking from one iteration to
  the next.
- [ ] R52. A calculation with +U terms cannot be started
  from `makeinput`'s files. Seen 2026-12-25 and not examined
  (`jobs/claude/scf_reference/runs/14_nio_151_plusu`;
  ARCHITECTURE 19.14): with two +U items in `imago.dat` the
  engine stops, "scfV claims that there are 0 PlusUJ terms".
  Also, by reading only: `makeSCFPot` writes that block of
  the potential file k-point by k-point with the atom's
  number before each row, and `potential.f90` reads it atom
  by atom with the number once. Whether +U has worked in
  this code, and by what route, is the first question.
- [ ] R53. The shipped example `skl/silica` does not run.
  Seen 2026-12-25 and not examined
  (`jobs/claude/scf_reference/runs/15_quartz_400*`): the
  engine stops in `computeXyzPointOps`, "rotations are not
  orthogonal", R R^T off the identity by 3e-9, with a
  k-point density, an explicit mesh and `-nolatsym`. Also
  seen the same day: the local-environment job that
  `makeinput` starts to pick a potential aborts (SIGABRT in
  "Compute Bispectrum Component") for the four-atom
  rhombohedral cell of nickel oxide
  (`jobs/claude/scf_reference/probe/nio3`); `-nofingerprint`
  goes round it. Neither was tried with the installed
  programs.
  CAUSE of the first, found 2026-12-25: `applySpaceGroup`
  writes the lattice and the atom positions to `sgoutput`
  with eight figures (`3e20.8`), and `makeinput` builds
  `structure.dat` from that file. The hexagonal cell's
  a sqrt(3)/2 is 4.254782808... Angstrom and comes back as
  4.2547828, an error of 2 parts in 10^9; the k-point file
  holds the same lattice to full precision. The engine's
  test that each symmetry operation is orthogonal on the
  loaded lattice (`computeXyzPointOps`, limit 1e-10, added
  2026-08-08 in `7b06a56`) then finds 3e-9 and stops. A
  cubic cell passes because its numbers need no more than
  eight figures. The positions suffer the same way: 2/3 is
  written 0.66666666, though that one comes from the
  skeleton and the space-group database and not from the
  write.
  REPAIRED 2026-12-25 on his word (DESIGN 31, PSEUDOCODE
  56): `applySpaceGroup` writes seventeen figures. Quartz
  runs; the cubic reference structures are unchanged byte
  for byte; a test holds it. Not installed. LEFT of R53:
  the eight decimals of the translations in the space-group
  database (DESIGN 31.7), and the abort of the
  local-environment job on the nickel oxide cell.
- [ ] R54. The mixing of potentials does not work well, and
  why is not understood (the programmer, 2026-12-26; DESIGN
  34.7). Two marks of it in the code. The limit below which
  the two equations of Anderson's method at a depth of two
  are taken as dependent is 0.01, chosen because it worked,
  with 1e-8 tried before it; it is derived from nothing. And
  a `feedbackLevel` above 2 in the input is silently taken
  as 2 (DESIGN 34.2). To do: find where and why the method
  fails (the count `numFallBacks` of `O_SCFMixing` and the
  measures of ARCHITECTURE 19.13 are the instruments), then
  settle the limit or replace it by a safeguard with a
  reason, and say in the output when a depth is reduced.
  Belongs with the work on Broyden's and Pulay's methods
  (ARCHITECTURE 19.9 item 4). Enters at DESIGN.
  FIRST MEASUREMENT, 2026-12-26 (DESIGN 34.9 item 3): every
  reference run at a depth of two takes the fall-back, once
  or twice in the runs that converge quickly, and most in
  the runs that never converge (iron 26 to 36 times and
  nickel oxide 41 times in 50 iterations, counted over both
  spins). Also seen: two successive iterations with exactly
  the same residual would give 0/0 for the first share.
  SECOND MEASUREMENT, 2027-01-01
  (`jobs/claude/charged_cell/runs_iron_350/`; bcc iron, one
  atom, smearing 0.1 eV, starting spin split 0.25, engine of
  commit `99cc6af`): the method with its history is SLOWER
  than plain mixing. Iterations to the limit of 0.0001 for
  codes 150, 151, 350: depth two with relaxation 0.2 (the
  deck's values), 96, 85, 89; depth zero with relaxation 0.4,
  27, 31, 28. For code 350 alone: depth one, 63; depth zero
  with 0.2, 62; depth two with relaxation 0.1 or 0.4, 85 or
  86, so at depth two the relaxation factor hardly matters;
  depth zero with 0.6 or more does not converge. The
  programmer expects these runs to converge much faster
  (2027-01-01).
- [ ] R56. Spin-polarized nickel oxide does not converge. The
  reference run `14c_nio_151_split`
  (`jobs/claude/scf_reference/runs/`) goes all 50 iterations,
  about six minutes on one core, and ends at the iteration
  limit; the programmer expects it to converge quickly.
  RULED 2026-12-26: the run is not used again, as a reference
  or otherwise, until the cause is found; the reference set
  of the `makeSCFPot` division is 23 runs meanwhile. What is
  known: the mixing takes its fall-back 41 times in that run
  (R54). To do: find out why, with the measures of DESIGN 35
  stage B as instruments once they exist. Belongs with R54.
  Enters at DESIGN.
- [ ] R55. The records kept of a run know one convergence
  limit. `imago.py` passes the single number `scf_threshold`
  (the potential's limit) to the guidance database, the
  curation manifests, `basis_gen.py` and
  `build_initial_potentials.py`. Once the limits of DESIGN
  35.3 exist, a run made with an energy, density or spin
  limit in force is under-described there. Left as it is on
  the programmer's ruling (DESIGN 35.10 item 5,
  2026-12-26): no campaign uses the new limits yet. To do
  when one does: carry all the limits in force. Enters at
  DESIGN (7.8 holds the present model).
- [ ] R57. A functional with von Barth and Hedin's own four
  constants (0.0504 and 30, 0.0254 and 75; equation 5.12 of
  their paper). The engine's codes 151 and 351 use their
  formula with Hedin and Lundqvist's constants (DESIGN
  38.3), and the two differ by about 0.01 Hartree for each
  electron. Not asked for; recorded 2026-12-26 so that the
  difference is not rediscovered. If wanted, it is a new row
  of `xc_code.dat` and a new routine of `O_XCFunctionals` by
  the steps of ARCHITECTURE 18.5. Enters at DESIGN.
- [ ] R58. Low density in `O_XCFunctionals`: four matters
  set aside on 2026-12-27 when the threshold of 10^-8 was
  kept for von Barth-Hedin (DESIGN 38.11 item 3; "make a
  note about the other issues so that we can resolve them
  later"). They concern every functional of the module and
  `atomRSCF` as well as the engine. (a) The threshold is
  `smallThresh` of `O_Constants`, a number meant for
  geometry; it should be a named constant of the module.
  (b) Whether the threshold should be lower. As coded, the
  Hedin-Lundqvist energy loses its digits below a density
  of about 10^-12 (wrong sign at 10^-20), so going lower
  needs its bracket written as the series (3/4)/x -
  (3/10)/x^2 + (1/6)/x^3 for large x. (c) At the surface
  where the density is 10^-8 the potential steps from about
  -0.10 eV to zero. What that does to the fit of the
  potential and to states that reach into empty space is
  not measured; check 8 of DESIGN 38.10 measures it once,
  for code 151. (d) The run in empty space owed for Wigner
  (DESIGN 30.10 item 3). Enters at DESIGN.
- [ ] R59. The functional of Perdew, Burke and Ernzerhof for
  unequal spin populations. DESIGN 39 repairs and moves it
  for equal populations only (39.8). The general form needs
  the gradient of each spin direction's density and of the
  spin fraction, which is more than the three numbers of
  ARCHITECTURE 18.2, so the contract is extended first. It
  would be new rows of `xc_code.dat` (spin 2, GGA 1).
  Recorded 2026-12-27 as not asked for. The programmer on
  2026-12-29: "I definitely will be adding spin differences
  in the relatively near future so we do not want to design
  that out." DESIGN 40.12 lists what the one call of the
  functional leaves open for it and the places R59 will
  change. Enters at ARCHITECTURE.
- [ ] R60. The exchange-correlation step is a fit on
  weighted sample points and not an integration. Found
  2026-12-29 while testing integration by parts for DESIGN
  41 (41.2; `jobs/claude/pbe_form/`). `exchCorrOverlap` is
  the sum over the sample points of Gaussian times
  Gaussian, so `makeExchCorrPot` solves a least-squares
  fit of the potential's values at the points; the weights
  are fitting weights, and the points of neighbouring sites
  lie over one another. Two things follow. (1) The fitted
  potential misses the values it is fitted to by a
  weighted root mean square of 0.04 to 0.19 Hartree in the
  four runs measured (helium, silicon, quartz, KNbO3), for
  a functional of the density alone as much as for `pbe`;
  what that costs in energies and bands has not been
  examined. (2) Anything that needs true integrals over
  the points, as integration by parts does, is only
  approximate there. To be explored: sample points and
  weights that are a rule of integration (course (c) of
  DESIGN 41.11), which would make by parts exact and would
  change every calculation with every functional. The
  programmer, 2026-12-29: "I would definitely like to
  explore (c) at a later point." Enters at DESIGN.
- [ ] R61. The radial spacing of the exchange-correlation
  sample points is not converged at its default. Found
  2026-12-29 (DESIGN 41.13; `jobs/claude/pbe_form/mesh/`,
  `jobs/claude/pbe_form/quartz/`). With `pbe`, the total
  energy moves by 0.3 to 0.65 millihartree for the cell
  between spacing 0.8 and 0.975 in silicon, KNbO3 and
  quartz, whichever way the potential is fitted, and the
  highest occupied level of KNbO3 by about 0.07 eV. The
  default for a functional of the gradient was made 0.9
  for the sake of by parts; the default for the others
  stays 0.8. Open: (1) whether the functionals of the
  density alone move as much, which nobody has measured;
  (2) why quartz is far more sensitive than the other
  three under by parts; (3) why raising the outer radius
  number from 3.5 to 5.0 changed no digit of the quartz
  energies, which suggests something else limits the
  mesh's outer radius. Related to R60. Enters at DESIGN.
- [ ] R62. Where the time of the stage "Make SCF Potential"
  goes. Measured 2026-12-29 for DESIGN 40.13
  (`jobs/claude/whole_mesh/`): on `15b_knbo3_400` with
  `pbe` at spacing 0.9 the stage takes 510 ms an
  iteration, of which forming the densities, calling the
  functional and adding the running sums are about 55 ms.
  The other nine tenths have not been measured. Known:
  the meshes of every site (97 MB for that run) are read
  from the setup file twice in each iteration, by
  `makeExchCorrPot` and by `measureConvergence`. To do:
  measure the division before anything in the stage is
  made faster. Held over from DESIGN 40.13 item 2 (the
  programmer, 2026-12-30: "Fine to leave in this step,
  but in the future we may change"): forming the
  densities as products of the stored operator with the
  coefficients would halve its 4 ms a site and would
  change the last bits of every result. Enters at
  DESIGN.
