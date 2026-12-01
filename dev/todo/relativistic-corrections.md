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
- [ ] R10. The unpolarized and polarized forms of one
  functional give different exchange-correlation ENERGIES for
  a density with no spin difference: codes 101 and 150 on
  cubic KNbO3 differ by 0.0607 Hartree (-22.59701 against
  -22.53634) while every other energy, the eigenvalues and
  the potential agree. Codes 301 and 350 differ by the same
  amount. Found by check 2 of DESIGN 16.13; it predates the
  relativistic work and is not caused by it. Not examined:
  whether the two rows are meant to be the same functional,
  or the polarized energy formula has an error.
