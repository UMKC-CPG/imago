## 64. von Barth-Hedin in the Functional Module; `oldEXCORR` Retired
## (DESIGN 38; ARCHITECTURE 18.9; TODO R38)

*Drafted 2026-12-27 for the programmer's review, on his rulings of
DESIGN 38.11. Coded the same day on his word, steps 1 to 10 of
64.8; the results of the checks are in DESIGN 38.10. Step 11,
installing, waits for him.*

### 64.1 What this codes

The move of DESIGN 38: one public routine, `vonBarthHedin`, and one
private routine, `hedinLundqvistCorr`, into `O_XCFunctionals`; the
branch of the engine that calls the first; the removal of the
engine's routines `vonBarthHedin`, `oldEXCORR`, `g1` and `g2` and of
the branch for codes 152 and 352; the two rows that leave
`xc_code.dat`; and the changes to the test program, the two test
files and the reference manual that follow.

The seam inventory is DESIGN 38.9 and is not repeated.

**What this section is modelled on, and the check of each model.**

- The routine `vonBarthHedin` is modelled on `ceperleyAlder` of
  `src/xcFunctionals.f90` (PSEUDOCODE 53.2) for its opening lines:
  the test of the density, the two fractions, r_s, the spin
  fraction and its confinement, the exchange of the two states and
  the weight f. Those lines of the source were read on 2026-12-27
  and are as 64.2 writes them.
- The engine's new branch is modelled on the branch for codes 150
  and 350 of `evaluateFunctionalOnMesh` (PSEUDOCODE 53.3, moved by
  63.8). Read the same day; the source is as 64.3 writes it.
- The rest follows the form of PSEUDOCODE 55, which was the same
  kind of move. Its 55.2 was compared with `wigner` and
  `hedinLundqvist` of the source the same day, and they agree.

This section amends PSEUDOCODE 53.5 and 55.5 (the test program),
53.6 and 55.6 (the test file of the module), 55.2 (the body of
`hedinLundqvist`) and 63.8 (the list of functionals kept in
`scfExchCorrPot.F90`). Each of those carries a note that points
here; where they and this section differ, this section holds.

### 64.2 Changed: `src/xcFunctionals.f90`

**The head comment.**

- "WHAT IS HERE" names four functionals. The new line:
  `vonBarthHedin    von Barth-Hedin, for any degree of spin
  polarization.`
- "WHAT IS NOT HERE YET" names PBE alone, and the file it is in as
  `imago/scfExchCorrPot.F90`.
- "WHO USES THIS MODULE" says the engine reaches it through
  `makeExchCorrPot` of `scfExchCorrPot.F90`. (It says `makeSCFPot`
  of `potentialUpdate.F90`, which step 6 of ARCHITECTURE 19.6 made
  untrue.)
- The first line's list of sections gains DESIGN 38 and PSEUDOCODE
  64.2.

**The public names** gain `vonBarthHedin`; the comment above them
says six subroutines.

**The comment of the two Hedin-Lundqvist constants** gains: that
`vonBarthHedin` uses the same two for its state of equal spin
populations, and forms those of its polarized state from them
(half the strength; 2^(4/3) times the radius), so that the two
functionals cannot drift apart. No constant is added.

**Routine `hedinLundqvistCorr`** (private; new). The correlation of
one state of the gas in the form Hedin and Lundqvist gave, for
whatever strength and radius the caller names.

```
hedinLundqvistCorr (densityParam, strength, radius,
                    corrEnergy, corrPot)
   in:  densityParam   r_s, Bohr
        strength       c of DESIGN 38.2, Hartree
        radius         r of DESIGN 38.2, Bohr
   out: corrEnergy     e_c, for each electron
        corrPot        v_c

   scaledParam = densityParam / radius                  # z
   logTerm     = ln(1 + 1 / scaledParam)
   corrPot     = -strength * logTerm
   corrEnergy  = -strength
                 * ((1 + scaledParam^3) * logTerm
                    + scaledParam / 2 - scaledParam^2 - 1/3)
```

The four statements are those of `hedinLundqvist` today, in the
same order and with the same grouping, with `strength` and `radius`
where the two module constants stand. Its comment gives the two
formulas, says that v_c is the derivative of rho e_c with respect
to rho, and carries the note "A NOTE ON PRECISION" that
`hedinLundqvist` has now, changed in one respect: the lowest
density is still `smallThresh`, where r_s is 288, and the largest z
any caller reaches there is 288 / 21 = 13.7.

**Routine `hedinLundqvist`** (public; changed). After
`exchangeUnpol` and `densityParam`:

```
   hedinLundqvistCorr (densityParam, hedinLundqvistStrength,
                       hedinLundqvistRadius, corrEnergy, corrPot)
```

in place of the four statements. `scaledParam` and `logTerm` leave
its declarations. Its comment keeps the two formulas and says where
the note on precision went.

**Routine `vonBarthHedin`** (public; new).

```
vonBarthHedin (totalRho, spinDiffRho, exchCorrEnergy, potUp,
               potDown)
   if totalRho < smallThresh:
      exchCorrEnergy = potUp = potDown = 0;  return

   oneThird   = 1 / 3
   fourThirds = 4 / 3

   densityParam = (3 / (4 pi totalRho))^oneThird         # r_s
   spinFraction = spinDiffRho / totalRho                 # zeta
   spinFraction = max(-1, min(1, spinFraction))

   # Exchange of the two states.
   exchangeUnpol (totalRho, exchUnpol, exchPotUnpol)
   exchPol = 2^oneThird * exchUnpol

   # Correlation of the two states. The polarized state's constants
   #   follow from the unpolarized state's (DESIGN 38.3).
   strengthPol = hedinLundqvistStrength / 2
   radiusPol   = 2^fourThirds * hedinLundqvistRadius
   hedinLundqvistCorr (densityParam, hedinLundqvistStrength,
                       hedinLundqvistRadius, corrUnpol, corrPotUnpol)
   hedinLundqvistCorr (densityParam, strengthPol, radiusPol,
                       corrPol, corrPotPol)

   # The weight between the two states, f(zeta).
   weightNorm = 2^fourThirds - 2
   spinWeight = ((1 + spinFraction)^fourThirds
                 + (1 - spinFraction)^fourThirds - 2) / weightNorm

   # The energy for each electron.
   exchCorrEnergy = exchUnpol + corrUnpol
                    + spinWeight * (exchPol - exchUnpol
                                    + corrPol - corrUnpol)

   # The three quantities of the potential (DESIGN 38.2).
   halfCubeRoot  = 2^(-oneThird)                         # a
   spinCoupling  = fourThirds * halfCubeRoot
                   / (1 - halfCubeRoot)                  # gamma
   corrSpinShift = spinCoupling * (corrPol - corrUnpol)  # nu_c
   corrRemainder = corrPotPol - corrPotUnpol
                   - fourThirds * (corrPol - corrUnpol)  # tau_c

   # The potential of each direction.
   potBoth = exchPotUnpol + corrPotUnpol
             + corrRemainder * spinWeight
   potUp   = potBoth + (exchPotUnpol + corrSpinShift)
                       * ((1 + spinFraction)^oneThird - 1)
   potDown = potBoth + (exchPotUnpol + corrSpinShift)
                       * ((1 - spinFraction)^oneThird - 1)
```

`pi` and `smallThresh` come from `O_Constants`, as in the other
routines. Every constant carries the double-precision kind.

Its comment, written for a student who has not read the paper,
holds:

- the formulas of DESIGN 38.2, with the paper's equation numbers
  and the paper named in full;
- "THE TWO STATES" and "BETWEEN THE TWO STATES" by reference to the
  comment of `ceperleyAlder`, which explains both, and the names
  the paper uses for them (paramagnetic, ferromagnetic);
- "WHOSE CONSTANTS THESE ARE": Hedin and Lundqvist's for equal spin
  populations, the polarized state by the relations 5.14 of the
  paper; that the paper's own four are others (0.0504 and 30,
  0.0254 and 75, in Rydberg and Bohr) and give a different
  functional, by about 0.01 Hartree for each electron; and that
  with no spin difference this routine returns exactly what
  `hedinLundqvist` returns;
- "WHY THE REMAINDER TERM IS KEPT": the paper says tau_c is small
  and may be dropped; with it the potential is exactly the
  derivative of the energy;
- "WHERE THE FORMULA IS NOT TO BE TRUSTED": the paper's warning for
  a spin fraction above 0.8 in size;
- why the potential is written with the bracket [(1 + zeta)^(1/3)
  - 1]: at zeta = 0 the bracket and f are exactly zero.

### 64.3 Changed: `src/imago/scfExchCorrPot.F90`

**The `use` of `O_XCFunctionals`** in `makeExchCorrPot` gains
`vonBarthHedin`.

**The branch for codes 151 and 351** of
`evaluateFunctionalOnMesh` becomes, inside its loop over the points
j of the site:

```
vonBarthHedin (exchCorrRho(1,j), exchCorrRhoSpin(1,j),
               currentExchCorrPot(3), currentExchCorrPot(1),
               currentExchCorrPot(2))
vonBarthHedin (exchCorrRhoCore(1,j), 0,
               currentExchCorrPot(4), unusedPotUp, unusedPotDown)
```

followed by the four accumulations that are there today,
unchanged (they index `exchRhoOp(:potDim,j,1)`; that is left as it
is). The branch gains the comment the branch for 150 and 350 has:
where the four results go, and that the core density is given a
spin difference of zero.

**The branch for codes 152 and 352 is deleted,** with its comment.

**The list of codes** in the comment of `evaluateFunctionalOnMesh`
loses its lines for 152 and 352.

**Deleted, whole,** after the end of `makeExchCorrPot`: the
subroutines `vonBarthHedin` and `oldEXCORR` and the functions `g1`
and `g2`, with their comments and the inactive text inside
`vonBarthHedin`.

**The note "THE FUNCTIONALS THAT ARE KEPT IN THIS FILE"** names
`pbe96` and its helper `GCOR2` alone, and says that the module
already holds Wigner, Ceperley-Alder, Hedin-Lundqvist and von
Barth-Hedin.

**The head comment of the module** says "and one of the
functionals" where it says "and four of the functionals", and its
list names `pbe96 (with GCOR2)` alone.

Nothing is declared or removed in `makeExchCorrPot`:
`currentExchCorrPot`, `unusedPotUp` and `unusedPotDown` are there.

### 64.4 Changed: `src/data/xc_code.dat`

The rows `old-von-barth-hedin 152` and `old-von-barth-hedin 352`
are deleted and the second line, the number of rows, becomes 12.
Nothing else in the file changes.

### 64.5 Changed: the test program

**`src/imago/auxiliary/xcFunctionalTest.f90`.** The first form of
its input accepts a fourth name, `von-barth-hedin`, and calls
`vonBarthHedin` with the spin difference it is given. The `select`
gains a `case` for it; `hedin-lundqvist` stays the default case.
The head comment lists the four, and says that the first and the
last use the spin difference. Its first line's list of sections
gains PSEUDOCODE 64.5 and DESIGN 38.10.

### 64.6 Changed: the two test files

**`src/tests/test_xc_functionals.py`.**

- `VON_BARTH_HEDIN = "von-barth-hedin"` joins `FUNCTIONAL_NAMES`,
  so `test_density_below_threshold_is_zero` runs for it.
- A second coding in the test file,
  `second_coding_von_barth_hedin (density_param, spin_fraction)`,
  returning the energy and the two potentials. It is written from
  the paper's own grouping (equation 6.2: `(v_x + nu_c) (2x)^(1/3)
  + v_c - nu_c + tau_c f`, with x = (1 + zeta) / 2), not from the
  regrouped form of 64.2, and writes the exchange out so that it
  does not lean on `exchangeUnpol`.
- New, `test_von_barth_hedin_potential_is_derivative` (DESIGN 38.10
  check 1): the forty values of r_s of the existing tests; spin
  fractions 0, 0.3, -0.3, 0.9, -0.9, 0.95, -0.95; a step of 1e-5
  rho added to one spin direction at a time (total up by the step
  and spin difference up by it, for potUp; total up and spin
  difference down, for potDown); the change of rho e_xc by central
  difference against the potential, to 1e-7 of its size.
- New, `test_von_barth_hedin_against_second_coding`: the program
  against the second coding at the same r_s with 0.5, 1 and 2
  added and the same spin fractions, to 1e-13 of the size.
- New, `test_von_barth_hedin_zero_spin_is_hedin_lundqvist` (check
  3): at the same r_s, `von-barth-hedin` with a spin difference of
  zero against `hedin-lundqvist`; the energy and the potentials
  within 4 units of the last place of a double, and potUp equal to
  potDown exactly.
- New, `test_von_barth_hedin_spin_symmetry` (check 4): a spin
  difference of -s returns the energy of +s exactly, and potUp and
  potDown exchanged exactly.
- The docstring of the file names the four functionals.

**`src/tests/test_xc_code_selection.py`.**

- `EXPECTED_ROWS` loses 152 and 352.
- New, `test_retired_codes_are_refused_by_makeinput`, for 152 and
  352: `makeinput.ScriptSettings.from_options({"xccode": code})`
  against the source table raises `MakeinputError` naming the code.
- New, `test_retired_codes_are_refused_by_imago`, for 152 and 352:
  `imago.xc_code_spin` on a run staged with that code and the
  source table stops, naming the code and `xc_code.dat`.
  Both are in the form of the tests for the code 999 that are
  there.

### 64.7 Changed: the reference manual

`docs/_reference_manual/script_cat/makeinput.md`: the two rows of
its table for 152 and 352 are removed. Nothing else on the page.

### 64.8 Order of work, and checks

The checks are DESIGN 38.10, by number. Everything is under
`jobs/claude/r38_vbh/`. Builds are incremental, in the kept trees
`jobs/claude/makescfpot_step3/cmake_build` (serial) and
`cmake_build_mpi`, each with `FC` set to its own compiler, and go
to an overlay `bin` and an overlay data directory under
`jobs/claude/r38_vbh/`; nothing is built in or copied to a
production tree.

1. **Before any file under `src/` is changed.**
   (a) The subroutines `vonBarthHedin` and `oldEXCORR` and the
   functions `g1` and `g2` are copied as they stand into a
   stand-alone file under `jobs/claude/r38_vbh/old/`, for check 2.
   (b) The "before" half of check 8: a molecule of water in a box,
   code 151, with the engine of `jobs/claude/makescfpot_step6/bin`.
   The size of the box and the cost of the run are settled and
   reported before it is started.
2. `xcFunctionals.f90` (64.2), `xcFunctionalTest.f90` (64.5) and
   `test_xc_functionals.py` (64.6). Build; the tests of the module
   (checks 1, 3 and 4), and the tests of `atomRSCF`, which compile
   the same module.
3. **Still before the engine is changed:** check 2. A program
   under `jobs/claude/r38_vbh/old/` links the copies of step 1
   beside the module and prints old and new over r_s from 0.01 to
   100, spin fractions 0, 0.3 and 0.9, and at densities of 10^-8,
   10^-9 and 10^-10. The table for `vonBarthHedin` and the record
   for `oldEXCORR` go into DESIGN 38. A difference for
   `vonBarthHedin` that DESIGN 38.5 does not predict stops the
   work.
4. `scfExchCorrPot.F90` (64.3). Build, serial and with MPI. No new
   warning names a file of this section.
5. `xc_code.dat` (64.4), `test_xc_code_selection.py` (64.6) and
   the reference manual (64.7).
6. Check 5: the 22 reference runs with the overlay `bin` and the
   overlay table, against
   `jobs/claude/makescfpot_step5/runs_5c/`. A run with a code
   other than 151 that is not the same byte for byte stops the
   work; that includes the Hedin-Lundqvist runs, whose routine now
   calls `hedinLundqvistCorr`.
7. Check 6: a deck with code 152 refused three ways, with the
   overlay table.
8. The "after" half of check 8.
9. Check 7: the full test suite, and the 80-character check on
   every file touched.
10. The results go into DESIGN 38; ARCHITECTURE 18 and 19 and TODO
    R38 are brought up to date; the notes of 64.1 are confirmed in
    the sections they amend.
11. Install only on the programmer's word, the engine and
    `xc_code.dat` together (DESIGN 38.9).

### 64.9 Found while reading, and not opened here

- The branch for codes 150 and 350 indexes `exchRhoOp(:,j,1)` and
  the branch for 151 and 351 indexes `exchRhoOp(:potDim,j,1)`. The
  first dimension of the array is `potDim`, so the two are the
  same. The new branch keeps the form it has. Step 7 of
  ARCHITECTURE 19.6 makes one branch of them.
- `reference_runs.py` holds its own map from functional names to
  codes. It names no code with spin and is not affected.
- The table of ARCHITECTURE 19 that lists the reference runs
  names the three iron runs with codes 150, 151 and 152. It is
  brought up to date in step 10.
