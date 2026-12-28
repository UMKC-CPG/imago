## 55. Wigner and Hedin-Lundqvist in the Functional Module
## (DESIGN 30; ARCHITECTURE 18.8; TODO R38, R40)

*Drafted 2026-12-25 for the programmer's review, on the proposals
of DESIGN 30.10, items 1 and 2, which he ruled for that day. Coded
the same day on his word, steps 1 to 8 of 55.7; the results of the
checks are in DESIGN 30.9. Step 9, installing, waits for him.*

*Amended by PSEUDOCODE 64 (2026-12-27, coded that day): the four
statements of `hedinLundqvist` in 55.2 that form the correlation
become one call of a private routine (64.2); the test program of
55.5 and the test file of 55.6 gain `von-barth-hedin` (64.5,
64.6).*

### 55.1 What this codes

The move of DESIGN 30: two routines, `wigner` and `hedinLundqvist`,
into `O_XCFunctionals`; the two branches of `makeSCFPot` that call
them; the removal of the four engine routines and the two
`atomRSCF` routines they replace; and the changes to the two test
programs and the two test files that follow.

The seam inventory is DESIGN 30.8 and is not repeated. The engine's
edit is modelled on PSEUDOCODE 53.3, the branch for codes 101 and
301; that section was checked against `potentialUpdate.F90` on
2026-12-25 and the source is as it says. The two routines are
modelled on nothing: they are moved, and 55.2 says from where.

This section amends PSEUDOCODE 53.5 and 53.6 (the test program and
the test file of the module) and PSEUDOCODE 54.5 and 54.14 (the
functionals and the tests of `atomRSCF`). Each of those carries a
note that points here; where they and this section differ, this
section holds.

### 55.2 Changed: `src/xcFunctionals.f90`

**The head comment** names three functionals where it names one,
and says of Wigner and Hedin-Lundqvist that each is defined for
equal spin populations only (ARCHITECTURE 18.8).

**Module data gains four named constants,** double precision, with
the comments they have in `atomXC.f90` (the papers, and that 0.0225
Hartree is the 0.045 Rydberg of Hedin and Lundqvist):

```
wignerStrength          = 0.44
wignerOffset            = 7.8
hedinLundqvistStrength  = 0.0225
hedinLundqvistRadius    = 21
```

**Routine `wigner`** (public).

```
wigner (totalRho, spinDiffRho, exchCorrEnergy, potUp, potDown)
   if totalRho < smallThresh:
      exchCorrEnergy = potUp = potDown = 0;  return
   exchangeUnpol (totalRho, exchEnergy, exchPot)
   densityParam = (3 / (4 pi totalRho))^(1/3)          # r_s
   corrEnergy = -wignerStrength / (densityParam + wignerOffset)
   corrPot    = -wignerStrength
                * (4 densityParam / 3 + wignerOffset)
                / (densityParam + wignerOffset)^2
   exchCorrEnergy = exchEnergy + corrEnergy
   potUp   = exchPot + corrPot
   potDown = potUp
```

**Routine `hedinLundqvist`** (public).

```
hedinLundqvist (totalRho, spinDiffRho, exchCorrEnergy, potUp,
                potDown)
   if totalRho < smallThresh:
      exchCorrEnergy = potUp = potDown = 0;  return
   exchangeUnpol (totalRho, exchEnergy, exchPot)
   densityParam = (3 / (4 pi totalRho))^(1/3)          # r_s
   scaledParam  = densityParam / hedinLundqvistRadius  # x
   logTerm      = ln(1 + 1 / scaledParam)
   corrPot    = -hedinLundqvistStrength * logTerm
   corrEnergy = -hedinLundqvistStrength
                * ((1 + scaledParam^3) * logTerm
                   + scaledParam / 2 - scaledParam^2 - 1/3)
   exchCorrEnergy = exchEnergy + corrEnergy
   potUp   = exchPot + corrPot
   potDown = potUp
```

Both are the routines of the same names in
`src/atomicBasis/atomXC.f90`, carried over whole with their
comments: the formulas, the statement that `spinDiffRho` is not
used and the two potentials are equal, and for Hedin-Lundqvist the
note on precision at very low density. Two things in the comments
change. The paragraph of each that says the engine has its own
coding is dropped. And each gains what the engine's routine it
replaces had that is worth keeping: for Wigner the two lines that
say what 0.738 and 0.984 were, rewritten to say that the exchange
now comes from `exchangeUnpol` unrounded; for Hedin-Lundqvist
nothing, since its commented-out older form adds no information.
`exchangeUnpol` is in the same module, so the `use` of it inside
each routine is dropped.

Every one third is written as a quotient of double-precision
numbers, never as a decimal.

### 55.3 Changed: `src/imago/potentialUpdate.F90`

**In `makeSCFPot`, the `use` line** of the module becomes

```
use O_XCFunctionals, only: ceperleyAlder, wigner, hedinLundqvist
```

and the comment above it says "the functionals" where it says "the
Ceperley-Alder functional".

**The branch for codes 100 and 300** becomes, inside its loop over
the points j of the site:

```
wigner (exchCorrRho(1,j), 0,
        currentExchCorrPot(2), currentExchCorrPot(1), unusedPotDown)
wigner (exchCorrRhoCore(1,j), 0,
        currentExchCorrPot(3), unusedPotUp, unusedPotDown)
```

followed by the accumulation over k = 1 to 3 that is there today,
unchanged. The comment of the branch about a machine named sirius,
which explains why the old routines were subroutines and not
functions, goes with the calls it described. The branch gains the
comment the branch for 101 has: what the three results are and
where they go, and that the core density is given a spin difference
of zero.

**The branch for codes 102 and 302** becomes the same with
`hedinLundqvist`.

**Deleted, whole:** `wignerXC`, `wignerXCEnergy`,
`hedinLundqvistXC`, `hedinLundqvistXCEnergy`, and the comment above
`wignerXC` that names the second coding. `unusedPotUp` and
`unusedPotDown` are already declared. No other routine of the file
is touched, and the list of codes in the comment above the branches
is unchanged.

### 55.4 Changed: `src/atomicBasis/atomXC.f90`

- **Deleted:** the routines `wigner` and `hedinLundqvist`, their
  four constants, and `wigner` and `hedinLundqvist` from the list of
  public names.
- **`evaluateXC`:** its `use` line becomes

  ```
  use O_XCFunctionals, only: ceperleyAlder, wigner, hedinLundqvist,
                             exchangeRelCorrection
  ```

  and nothing else in it changes. Its comment's last paragraph (the
  choice by name "lives here only until O_XCFunctionals holds more
  than one functional") is rewritten to say what ARCHITECTURE 18.8
  says: the choice stays here until the engine's own choice is
  replaced.
- **The head comment:** the table of where each functional is coded
  says of `wigner` and `hedin-lundqvist` what it says of
  `ceperley-alder`. The block headed "DUPLICATED CODE" is removed.
  The block "EQUAL SPIN POPULATIONS ONLY" now speaks of the one
  functional coded here.
- `voskoWilkNusair` still calls `exchangeUnpol` and keeps its `use`
  of it.

### 55.5 Changed: the two test programs

**`src/imago/auxiliary/xcFunctionalTest.f90`.** The first form of
its input (PSEUDOCODE 53.5) accepts three names, `ceperley-alder`,
`wigner` and `hedin-lundqvist`, and calls the routine named, with
the spin difference it is given. Nothing else about its input or
output changes. Its head comment lists the three.

**`src/atomicBasis/atomXCTest.f90`.** The first form of its input
(PSEUDOCODE 54.14) accepts one name, `vosko-wilk-nusair`. The
second form, through `evaluateXC`, is unchanged and still takes all
four names. Its head comment says where the tests of the other two
went.

### 55.6 Changed: the two test files

**`src/tests/test_xc_functionals.py`.**

- Its helper that runs the program takes the functional's name,
  with `ceperley-alder` as the default so that the existing tests
  read as they do.
- New, `test_equal_spin_functionals_potential_is_derivative`, for
  `wigner` and `hedin-lundqvist`: the test of that kind that
  `test_atom_rscf.py` has now (PSEUDOCODE 54.14 test 1), with its
  forty values of r_s, its step of 1e-5 rho and its tolerance of
  1e-7 of the size of the potential; and the two potentials are
  equal exactly.
- New, `test_equal_spin_functionals_against_second_coding`: the
  formulas of DESIGN 30.2 written out in the test file, against the
  program at the same r_s values with 0.5, 1 and 2 added, to 1e-13
  of the size. The exchange is written out too, so that this test
  does not lean on `exchangeUnpol`.
- New, `test_equal_spin_functionals_ignore_the_spin_difference`:
  at five densities, a spin difference of 0.3 rho gives the three
  results of a spin difference of zero, exactly.
- `test_density_below_threshold_is_zero` runs for all three names.
- `test_unknown_functional_is_refused` uses the word
  `no-such-functional` in place of `wigner`, and its docstring
  loses the sentence about Wigner.

**`src/tests/test_atom_rscf.py`.**

- Removed: `engine_wigner`, `engine_hedin_lundqvist`,
  `test_wigner_against_the_engine`,
  `test_hedin_lundqvist_against_the_engine`,
  `WIGNER_DIFFERENCE_BAND` and `HEDIN_LUNDQVIST_TOLERANCE`. What
  they compared with no longer exists; DESIGN 30.9 check 2 is their
  last run, against the compiled routines, and its table is in
  DESIGN 30.4.
- `LOCALLY_CODED` holds `vosko-wilk-nusair` alone. The tests that
  loop over it (the derivative test; the refusal of a spin
  difference) run for that one name.
- `test_evaluate_chooses_the_named_functional` takes its expected
  values for `wigner` and `hedin-lundqvist` from
  `xcFunctionalTest`, as it does for `ceperley-alder`, and for
  `vosko-wilk-nusair` from `atomXCTest`.
- The docstring's table of where each functional is coded is
  brought into line.

### 55.7 Order of work, and checks

Builds go to `jobs/claude/r38/cmake_build` with an overlay `bin`
beside it, never to a production build tree.

1. **Before any file under `src/` is changed:** the "before" halves
   of DESIGN 30.9 checks 3 and 4, in `jobs/claude/r38/`. The engine
   runs use the installed engine and a small crystal whose cost is
   looked at first; the `atomRSCF` runs are silicon with `wigner`
   and with `hedin-lundqvist`. (Changed 2026-12-25 before the
   step was begun: the "before" engine is built in the separate
   tree from the source as it stands, with the compiler the
   "after" engine will be built with, and not taken from the
   installation. The two runs then differ in the functional and in
   nothing else.)
2. `xcFunctionals.f90` (55.2), `xcFunctionalTest.f90` (55.5) and
   `test_xc_functionals.py` (55.6). At this step the two functionals
   exist in the module and in `atomXC.f90` at once, which the build
   allows because `atomXC.f90` names what it imports. Tests of the
   module.
3. **Still before the engine is changed:** DESIGN 30.9 check 2, the
   four old routines against the two new, with copies of the old
   under `jobs/claude/r38/`. The table goes into DESIGN 30.4. A
   difference DESIGN 30.4 does not predict stops the work.
4. `atomXC.f90` (55.4), `atomXCTest.f90` (55.5) and
   `test_atom_rscf.py` (55.6). The tests of `atomRSCF` and of
   `basisContract`; the "after" half of check 4.
5. `potentialUpdate.F90` (55.3). The engine is built in the
   separate tree, serial and with MPI. (Done: serial in
   `jobs/claude/r38/cmake_build`, with MPI and ELPA in
   `jobs/claude/r38/cmake_build_mpi`. The MPI engine was built and
   not run; the runs of step 7 are serial.)
6. The full test suite (check 5). Any test that holds a stored
   number computed with code 100 is reported before it is touched.
7. The "after" half of check 3 with the overlay `bin`; the results
   go into DESIGN 30.9.
8. ARCHITECTURE 2 to 4 where they name the functionals of each
   module; TODO R38, R40 and R26.
9. Install only on the programmer's word.

### 55.8 Found while reading, and not opened here

- `hedinLundqvistXC` raises `x` to the powers `3.0_double` and
  `2.0_double`, real exponents where whole numbers are meant. The
  result is the same; the routine is deleted.
- The branch for codes 100 and 300 fills three columns of
  `exchCorrPot` whatever `spin` is (DESIGN 30.8). Not examined.
- R40 names single-precision constants in other functionals of the
  engine. `vonBarthHedin`, `oldEXCORR` and `pbe96` were not read
  for this section.
