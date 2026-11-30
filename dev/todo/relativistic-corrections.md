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
