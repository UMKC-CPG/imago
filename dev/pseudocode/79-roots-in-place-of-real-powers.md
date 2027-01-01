## 79. Roots and Products in Place of Real Powers
## (no DESIGN section: the mathematics is unchanged)

Status: written and coded 2027-01-01, after the programmer had read
it and ruled on the place of the two functions (79.2). The checks
are recorded in 79.9. One line of `gaussFit.f90` changes the results
of that program, by the programmer's ruling (79.6, 79.9 check 6).

### 79.1 What this codes

Section 77 replaced the power 3/2 in the generated Gaussian
integrals, where it cost 5% of a run. This section does the same
for every other place in the Fortran sources where a root or a
whole-number power is written as a power with a real exponent:
`x**1.5`, `x**(1.0/3.0)`, `x**0.25`, `x**3.0`.

**The reason is not speed.** The profile of the functionals (note
`dev/notes/lattice-sum-factorization-2026-12-31.md`, section 11.5)
found them to be 1% to 3% of a run, and the other sites run once for
each pair of exponents during setup. The reason is that students
read this source and copy what they see. A power with a real
exponent is a call to the general power routine of the math
library, which must handle any base and any exponent and is several
times slower than a square root (63 ns against 15 ns for the power
3/2, section 11.2 of the note). Where the exponent is known when the
line is written, the line should say which root or product is
meant.

**The four forms**, and what each becomes:

- the power 3/2: the number times its square root;
- the cube root and the power 4/3: a cube-root function, and the
  number times its cube root;
- the fourth root: the square root of the square root;
- a whole number written as a real exponent (`3.0`): the same whole
  number written as an integer (`3`), which the compiler turns into
  multiplications.

**Left out, by the programmer's decision:** the vectorized printers
of the integral generator and `src/imago/gaussIntegrals.vec.f90`,
which the engine does not call and which are likely to be removed.

**Left as they are, because they are right:**

- `**2.0_double` in `src/atomSCF/`. The compiler multiplies (note,
  section 11.1).
- Powers whose exponent is an integer variable:
  `src/imago/mathSubs.f90` lines 361 to 363,
  `src/imago/coreCharge.f90` line 451 and
  `src/atomicBasis/radialTerms.f90`.
- `src/gaussFit/gaussFit.f90` line 447, `**radialWeight`. The
  exponent is a real number read from the input, so the general
  power is the only way to write it.

### 79.2 The Shared Functions

Two functions are added to the module `O_MathSubs`, which already
holds the small mathematical routines of the engine (the error
function, the cross product, the rotation functions). By the
programmer's ruling of 2027-01-01 its file moves from
`src/imago/mathSubs.f90` to `src/mathSubs.f90`, beside `kinds.f90`
and `constants.f90` (ARCHITECTURE 1), because the engine, `atomSCF`,
`atomRSCF` and three test programs all need the two functions. The
module uses `O_Kinds` and `O_Constants` and nothing else, so any
program that lists those two files can list this one. A program
that wants one function names it (`use O_MathSubs, only:
cubeRoot`), because the module makes everything in it public.

The file is moved with `git mv`, so that its history follows it,
and nothing already in it is changed. The two functions are placed
first in the module, under a comment that states, for a student,
what 79.1 states: why a power with a real exponent is avoided, the
measured times, and the table of forms.

**`cubeRoot (x)`**

- in: `x`, real of kind double.
- result: the real cube root of `x`, of kind double.
- elemental, so that it takes an array as readily as one number.
- It returns the value of the function `cbrt` of the C math
  library, reached through the standard interface to C
  (`bind(C, name="cbrt")` with `real (c_double)`, argument passed by
  value; the interface is declared pure so that the elemental
  function may call it). Fortran has no cube-root function of its
  own. The C function is part of the library that every Fortran
  program is already linked with, so nothing is added to the build
  but this file.
- Its comment states two differences from `x**(1.0_double/
  3.0_double)`. It is faster (37 ns against 60 ns). And it is the
  true cube root: one third cannot be held exactly in a binary
  number, so the power is the root of a slightly different order,
  and the two differ in the last digits. For a negative `x` the
  function returns the negative real root where the power returns
  not-a-number; no call in this section passes a negative number.

**`threeHalvesPower (x)`**

- in: `x`, real of kind double, not negative.
- result: `x * sqrt(x)`.
- elemental.
- For the setup routines of 79.5, where the quantity under the
  power is a long expression or a whole section of an array and
  writing it twice would invite one copy to be changed without the
  other. The generated integrals (section 77) do NOT call it: they
  are the innermost loop of the program, this function is in
  another file, and a call across files is not removed by the
  compiler. There the expression is written out twice, by a
  generator that cannot mistype it.

### 79.3 Seam Inventory

**`O_MathSubs` and the build.** A module is compiled into a program
only if its file is in that program's list in a `CMakeLists.txt`.
`mathSubs.f90` is added, after `constants.f90`, to the list of
every program that compiles a file changed below to call it:

- `src/imago/complex/CMakeLists.txt`: `imago`. The file is in this
  list already as `../mathSubs.f90`; the path becomes
  `../../mathSubs.f90` and the entry moves up beside the other
  shared files, ahead of `xcFunctionals.f90`, which now uses it.
- `src/imago/real/CMakeLists.txt`: `imagoG`, the same.
- `src/imago/auxiliary/CMakeLists.txt`: `xcFunctionalTest`
  (compiles `xcFunctionals.f90`) and `darwinTest` (compiles
  `darwin.f90`).
- `src/atomicBasis/CMakeLists.txt`: `atomRSCF` and `atomXCTest`
  (both compile `xcFunctionals.f90` and `atomXC.f90`).
- `src/atomSCF/CMakeLists.txt`: `atomSCF` (compiles
  `computeElectPot.f90`).

The comment above `xcFunctionalTest` says that the module of
functionals "needs only the precision kinds and the physical
constants". That sentence is brought up to date in the same edit.
`contract` and `gaussFit` do not need the file: their changes use
only `sqrt` and integer powers.

**The quantities.** In every file changed here the quantity under
the power is local to the routine, or a dummy argument of it, and
the result is stored where it was stored before. No interface of
any routine changes, so no caller changes.

- **`pi`** comes from `O_Constants`, a parameter fixed at compile
  time.
- **`totalRho`, `spinDiffRho`** (the functionals): dummy arguments,
  one mesh point, supplied by `evaluateFunctional` on each call.
  Every functional returns before the root when `totalRho` is below
  `smallThresh`, so the number under each cube root is positive.
- **`spinFraction`**: local, confined to the range -1 to 1 by the
  two lines that follow its definition, so `1 + spinFraction` and
  `1 - spinFraction` are not negative. Either may be exactly zero;
  the cube root of zero is zero, as the power of zero was.
- **Exponents of Gaussians** (`alphas`, `currPotAlphas`,
  `currentAlphas`, `potTypes(i)%alphas`, `basisAlphas`): read from
  the input by the program concerned before the routine is called,
  and greater than zero.
- **`oneThird`, `fourThirds`**: local to each functional. In
  `ceperleyAlder`, `vonBarthHedin` and `exchangeUnpol` they are
  variables given their value by an assignment on every call; in
  the two PBE routines they are parameters.

### 79.4 The Functionals: `src/xcFunctionals.f90`

The module gains `use O_MathSubs, only: cubeRoot`.

**Constants.** Four numbers that do not depend on the density are
computed at every mesh point today. Each becomes a named parameter
of the module, private to it, beside the constants of the
functionals:

- `cubeRootOfTwo`, the cube root of 2 (in place of
  `2.0_double**oneThird`, twice);
- `cubeRootOfThreeOverPi`, the cube root of 3/pi (in
  `exchangeUnpol`);
- `spinWeightNorm`, `2 * cubeRootOfTwo - 2` (in place of
  `2.0_double**fourThirds - 2.0_double`, twice);
- `densityParamFactor`, the cube root of 3/(4 pi), so that the
  density parameter is this number divided by the cube root of the
  density.

A parameter must be given by an expression that the compiler can
evaluate, and a call to `cubeRoot` is not one. So the two cube
roots of constants are written as powers, `2.0_double**(1.0_double
/ 3.0_double)`, in the declaration. The comment beside them says why
this one use is proper: the compiler works the number out once,
when the file is compiled, and no power is computed when the
program runs.

The variables `oneThird` and `fourThirds` are removed from
`ceperleyAlder`, `vonBarthHedin` and `exchangeUnpol` where nothing
else uses them; where `fourThirds` multiplies (as in `fourThirds *
exchPol`) it stays, as a parameter.

**The cube root of the density, once in each routine.**

```
exchangeUnpol:
   rootRho    = cubeRoot(totalRho)
   exchEnergy = -0.75 * cubeRootOfThreeOverPi * rootRho
   (exchPot unchanged)

wigner, hedinLundqvist, ceperleyAlder, vonBarthHedin:
   densityParam = densityParamFactor / cubeRoot(totalRho)

exchangeRelCorrection:
   fermiSpeedRatio = cubeRoot(3 * pi**2 * totalRho) / lightSpeed

pbeExchange:
   fermiWave = cubeRoot(3 * pi**2 * totalRho)

pbeCorrelation:
   fermiWave    = cubeRoot(3 * pi**2 * totalRho)
   densityParam = cubeRootOfNinePiOverFour / fermiWave
```

In `pbeCorrelation` the two cube roots of today are of quantities
whose product is the constant 9 pi / 4, so one root and one
division serve. `cubeRootOfNinePiOverFour` is a fifth parameter of
the module, declared as the others.

Each of `wigner`, `hedinLundqvist`, `ceperleyAlder` and
`vonBarthHedin` calls `exchangeUnpol`, which takes the cube root of
the same density a second time. Sharing that root would change the
interface of `exchangeUnpol`, which `src/atomicBasis/atomXC.f90`
also calls. It is NOT done here: one root for each routine is the
clear form, and the time is not the reason for this section.

**The spin weight, two cube roots in place of four powers**
(`ceperleyAlder` and `vonBarthHedin`):

```
rootUp   = cubeRoot(1 + spinFraction)
rootDown = cubeRoot(1 - spinFraction)
spinWeight = ((1 + spinFraction) * rootUp
            + (1 - spinFraction) * rootDown - 2) / spinWeightNorm
ceperleyAlder only:
   spinWeightSlope = fourThirds * (rootUp - rootDown) / spinWeightNorm
vonBarthHedin only:
   potUp   = potBoth + (exchPotUnpol + corrSpinShift) * (rootUp - 1)
   potDown = potBoth + (exchPotUnpol + corrSpinShift) * (rootDown - 1)
```

The comment above the confinement of `spinFraction` speaks of "a
negative number under a fractional power". It is reworded for the
cube root: the confinement stays, because the formula is defined
only on that range.

**The other constants of `vonBarthHedin`:**

```
exchPol       = cubeRootOfTwo * exchUnpol          (also ceperleyAlder)
radiusPol     = 2 * cubeRootOfTwo * hedinLundqvistRadius
halfCubeRoot  = 1 / cubeRootOfTwo
```

### 79.5 The Setup Routines of the Engine

Each file gains `use O_MathSubs, only: threeHalvesPower` in the
routines named. The power 3/2 of pi is written `pi * sqrt(pi)`
where it stands alone.

- **`src/imago/coreCharge.f90`.** Line 106: `piXX32 = pi *
  sqrt(pi)`. Line 424: `piXX32 / threeHalvesPower(currPotAlphas(j))`.
  Line 494: `piXX32 / threeHalvesPower(currPotAlphas(j) +
  currPotAlphas(k))`.
- **`src/imago/darwin.f90`.** Line 150:
  `threeHalvesPower(alphas(numTerms) / pi)`. Lines 353 and 401:
  `pairOverlap = threeHalvesPower(pi / (sum of the two
  exponents))`.
- **`src/imago/potential.f90`.** Line 150: `pi32 = pi * sqrt(pi)`.
  Line 179: `pi32 / threeHalvesPower(potTypes(i)%alphas(j))`.
- **`src/imago/elecStat.f90`.** Lines 235, 824 and 1552: `piXX32 =
  pi * sqrt(pi)`. Lines 442 and 1632 assign a whole section of an
  array at once; the function is elemental, so the statement keeps
  its form: `potOverlapCoeff(:n,k) = threeHalvesPower(pi /
  (currentAlphas(:n,1) + currentAlphas(k,2)))`. The exponent in
  these five lines is the single-precision constant `1.5`; it
  happens to be exact, and it goes with the power.
- **`src/imago/kpoints.f90`**, line 1664: `uniformSpacing =
  cubeRoot(product(recipMag(:)) / (recipCellVolume *
  minKPointDensity))`, with `use O_MathSubs, only: cubeRoot` in
  the routine.

### 79.6 The Other Programs

- **`src/atomSCF/exchCorrSubs.f90`**, lines 55, 90, 104, 139, 153
  and 244: `x**3.0_double` becomes `x**3`.
- **`src/atomSCF/computeElectPot.f90`.** `use O_MathSubs, only:
  cubeRoot`. Line 244: `two43m2 = 2 * cubeRoot(2) - 2`. Line 245:
  `alpha0 = cubeRoot(4 / (9 pi))`. Both are set once for the whole
  radial grid, so they stay as assignments. Line 275, at each
  radial point: `rs = cubeRoot(3 r**2 / rhoSum)`. Lines 285 to 288, at
  each radial point with spin: the two cube roots of `1 + z` and
  `1 - z` are taken once and used for `fz` and `fzp`, as in 79.4.
  Lines 306 and 307: `2.0_double**oneThird` is computed once before
  the loop over the radial points (`cubeRootOfTwo`, a local
  variable) and used in both lines.
- **`src/atomSCF/computeOrbitals.f90`**, line 842:
  `10.0_double**(-3.0_double)` becomes the constant `1.0e-3_double`.
  (This line and line 275 above were found while coding: the first
  search had passed over every line that also held `**2.0_double`.
  The search of check 2 does not.)
- **`src/atomicBasis/atomXC.f90`**, line 346: `densityParam =
  cubeRoot(3 / (4 pi totalRho))`. `use O_MathSubs, only: cubeRoot`.
- **`src/contract/normalization.f90`**, lines 46, 48, 50 and 52:
  `(...)**0.25_double` becomes `sqrt(sqrt(...))`. The comment above
  the four lines gains one sentence saying that a fourth root is
  two square roots.
- **`src/gaussFit/gaussFit.f90`.** Line 97: `**real(lQN)` becomes
  `**lQN`; `lQN` is an integer. Lines 106 and 108 each end in
  `**1d0`, a power of one that changes nothing; it is removed. In
  line 106 the power `(maxTerm/minTerm)**(1/(numTerms-1))` stays:
  its exponent depends on a number read from the input. In line
  108 the exponent becomes the integer `i-1`, `expFactor**(i-1)`.
  THIS LINE CHANGES THE RESULTS OF THE PROGRAM. Before, it computed
  a real power (a power is evaluated from the right, so the old
  `expFactor**((i-1))**1d0` was `expFactor**((i-1)**1d0)`). The
  integer form gives starting exponents that differ in their last
  digit, and check 6 found that the fit of silicon then ends on a
  different set of Gaussians (79.9). Neither form is the more
  correct one. The programmer ruled on 2027-01-01 that the integer
  form is used, for consistency with the rest of this section; any
  potential fitted from now on differs from one fitted with an
  earlier build. The comment at the line warns of the sensitivity.

### 79.7 Checks

Run from `jobs/claude/lattice_sum_factorization/`, in the build tree
of section 77 (`build_mpi/`, over an export of one commit), so that
nothing installed is replaced and no other session's unfinished
work is compiled in. The base programs are copied out before the
changed files go in.

Every result may move in its last digits: a cube root from `cbrt`
is not the same number as the power it replaces. So no check asks
for identical output.

1. **Everything builds.** Each program whose list was changed in
   79.3 builds, and so do `contract` and `gaussFit`. A program that
   compiles a changed file without `mathSubs.f90` in its list fails
   here, which is the test that the inventory of 79.3 is complete.
2. **No real power is left** in the files of 79.4 to 79.6 other
   than the ones this section says stay: the five constants in the
   declarations of `xcFunctionals.f90`, `gaussFit.f90` lines 106
   and 447, and `**2.0_double` in `src/atomSCF/`. Found by a search
   of those files, with its output kept.
3. **The standing tests of the functionals.**
   `test_xc_functionals.py` and `test_xc_code_selection.py`, which
   compare every functional with values worked out independently
   to a relative 1e-13, and `test_atom_rscf.py`, which drives
   `atomXC.f90` through `atomXCTest`. All must pass unchanged. If a
   test fails by a difference near its tolerance, that is reported
   with the numbers and the tolerance is NOT loosened without the
   programmer.
4. **The standing test of the Darwin term,** `test_darwin.py`,
   against the rebuilt `darwinTest`.
5. **The engine before and after,** base against changed, on one
   process: silicon with a mesh of 4 x 4 x 4 and the quartz cell
   with a mesh of 2 x 2 x 2 (the decks of 77.8) with the Wigner
   functional; quartz again with each of Ceperley and Alder, PBE,
   and von Barth and Hedin with spin, so that every changed
   functional runs; and one scalar relativistic run (code 300), so
   that `exchangeRelCorrection` and `darwin.f90` run. The total
   energy must agree to 1e-9 Hartree and the counts of iterations
   must be the same. The tolerance is wider than that of section 77
   because the potential is changed at every mesh point in every
   iteration, not a prefactor once.
6. **`atomSCF`, `contract` and `gaussFit` before and after,** one
   element each way (silicon, and one with spin for `atomSCF` so
   that lines 285 to 288 run). The output files are compared number
   by number; the largest relative difference is recorded and must
   be of the order of rounding (1e-12 or less for converged
   quantities).
7. **The time of the functional,** from the timing engine of note
   section 11.5 rebuilt with the change, on the 72-atom quartz
   cell, for each functional. A record, not a pass or a fail.

### 79.8 What Is Recorded Afterwards

The result of each check goes into this section under a heading
"State of the checks". The performance ledger gets no new entry:
HOT-002 already points at section 11 of the note for the other real
powers, and its last sentence is changed to say they are done. The
order of work in section 11.4 of the note is marked accordingly.

### 79.9 State of the checks

Made 2027-01-01 in `jobs/claude/lattice_sum_factorization/`, with
`build79.sh`: the build tree of section 77, its sources brought to
commit `0102b44`. The base programs (`bin_base79/`) are that commit.
The changed programs (`bin_test79/`) are the same with the eighteen
files of this section copied in by name. Both are of the MPI flavor
and were run on one process.

1. **Passed.** All nine programs build both ways: `imago`,
   `imagoG`, `xcFunctionalTest`, `darwinTest`, `atomRSCF`,
   `atomXCTest`, `atomSCF`, `contract`, `gaussFit`.
2. **Passed.** The search is kept in `check2_search.txt`. What is
   left in the changed files: the four cube roots of constants in
   the declarations of `xcFunctionals.f90` (79.4; the fifth
   constant, `spinWeightNorm`, needs no power); powers with an
   integer exponent; `**2.0_double` in `src/atomSCF/`; and the two
   lines of `gaussFit.f90` that 79.6 says stay.
3. **Passed.** `test_xc_functionals.py`, `test_xc_code_selection.py`
   and `test_atom_rscf.py`, together with check 4: 208 tests pass
   and 1 fails as it is expected to (oxygen in `test_darwin.py`, a
   known limit), against the base programs and the same against
   the changed ones. No tolerance was touched.
4. **Passed.** `test_darwin.py`, counted in check 3.
5. **Passed.** `runs79.sh`, results in `runs79/`. Total energy in
   Hartree of the changed programs less that of the base; the
   counts of iterations are equal in every pair.

   - silicon, mesh 4 x 4 x 4, Wigner: -1.7e-14 (3 iterations).
   - quartz, mesh 2 x 2 x 2, Wigner: +4.1e-13 (10).
   - the same, Ceperley and Alder: -2.3e-13 (10).
   - the same, PBE: +1.7e-13 (11).
   - the same, von Barth and Hedin with spin: -2.6e-13 (10).
   - the same, Wigner, scalar relativistic: 0 in the total, with
     the exchange-correlation energy differing by 2.3e-12 and the
     totals of the earlier iterations in their last digits (10).

   All are four orders of magnitude inside the tolerance of 1e-9.
6. **`contract`: passed.** Every file that `makeinput.py` leaves in
   `inputs/` for the silicon and quartz runs of check 5 is
   identical between the two sets.

   **`atomSCF`: passed, but its relativistic branch was not run.**
   Silicon from the input of `share/atomicBDB/si/`, as it stands,
   with spin (the 3p shell as two electrons of one direction), and
   with the exchange-correlation codes 2, 3 and 4 (`atoms79/`).
   `atomSCF.out` differs only in its time stamps. The numerical
   potential and density agree to 7e-12 or better as numbers; the
   largest relative differences (7e-8) are at values of 1e-7 and
   smaller, where that is rounding. A run with the relativistic
   flag set stops with a memory fault in `implicitSCFInput.f90`
   line 324, with the base program and the changed one alike: the
   input I wrote for it is probably not a valid relativistic
   input. So `computeOrbitals.f90` line 842 and the relativistic
   lines of `computeElectPot.f90` were compiled and not exercised.
   Code 5 gives a run that diverges with both programs and was
   left out.

   **`gaussFit`: a finding.** The fit of the silicon potential was
   run with each program. With `expFactor**(i-1)` at line 108 (the
   integer exponent that 79.1 calls for) the fit ended on a
   different set of thirty Gaussians: a final RMS of 6.05e-3 after
   about 340 steps, against 5.15e-3 after about 780 steps with the
   base program. Undoing the three edits one at a time showed line
   108 alone to be the cause. The two forms give starting exponents
   that differ only in the last digit, and neither is more correct
   than the other; the fit is sensitive to that digit and walks to
   a different local minimum. One element was measured, so nothing
   is known about which form ends lower in general. (With the real
   exponent put back at that line alone, `gauss.fit` and
   `gaussFit.out` are identical to those of the base program, so
   the other two edits change nothing.) The programmer ruled that
   the integer exponent stands, and that is the state of the
   source: new fits differ from old ones. The fit shipped in `share/atomicBDB/si/`
   ends at 6.0514e-3 with a third set of coefficients; it was made
   in 2013 from that year's atomic potential, so it is not a strict
   comparison. The sensitivity of the fit to rounding is a weakness
   of `gaussFit` in its own right and is not addressed here.
7. **Recorded.** The timing engine of note section 11.5 rebuilt
   with the change (`profile_runs79.sh`), 72-atom quartz cell, one
   run of each functional. Time in the functional for each mesh
   point (two evaluations), before and after:

   - Wigner: 196 ns and 58 ns.
   - Hedin and Lundqvist: 277 ns and 144 ns.
   - Ceperley and Alder: 442 ns and 237 ns.
   - von Barth and Hedin, with spin: 557 ns and 286 ns.
   - PBE: 578 ns and 396 ns.

   The functionals are 1.5 to 3.4 times faster, which is more than
   note section 11.5 predicted: the cube root is faster than the
   power, and the constants are no longer computed at every point.
   The stage as a whole hardly moves, because it is dominated by
   reading the mesh (section 11.5). The total energies of these
   runs differ from those of the runs of 2026-12-31 by about 2e-7
   Hartree; that is the rounding of stored matrix elements
   (PSEUDOCODE 78), which was committed between the two sets, and
   not this section: check 5 compares like with like.
