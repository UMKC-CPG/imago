## 77. Square Roots in Place of Real Powers in the Integrals
## (no DESIGN section: the mathematics is unchanged)

Status: written 2026-12-31 and coded the same day, after the
programmer had read it. All six checks are recorded in 77.8. The
vectorized printers and `gaussIntegrals.vec.f90` were left out by
the programmer's decision.

### 77.1 What this codes

Every generated Gaussian integral routine forms a prefactor that
holds the power 3/2 of `pi` over a sum of exponents, written
`(pi/zeta)**1.5`. A power with a real exponent is compiled as a call
to the general power routine of the math library. The same value is
`(pi/zeta)*sqrt(pi/zeta)`, and the square root is an instruction of
the processor. One routine, `Koverlap2CIntg`, writes a plain square
root as the power 0.5.

This section replaces those powers by square roots in the templates
of the generator, and regenerates the integral file. It changes no
formula: the value of each prefactor is the same to within one unit
in its last digit.

- `src/scripts/osrecurintgana.py`: the templates of 77.3.
- `src/scripts/osrecurintgnum.py`: two templates, 77.3.
- `src/imago/gaussIntegrals.f90`: regenerated whole (77.5). It is
  never edited by hand.

Not changed, by decision:

- The vectorized printers (`print_production_*_vec`) and
  `src/imago/gaussIntegrals.vec.f90`. That file is not built, and
  PSEUDOCODE 50 left it and its printers untouched for the same
  reason; changing the printers alone would leave the two in
  disagreement.
- The recomputation of quantities that depend on the alpha pair
  alone, and a stored table of the prefactors. Those need a change
  to the callers and are a separate piece of work
  (`dev/notes/lattice-sum-factorization-2026-12-31.md`, 10.6).
- The real powers elsewhere in the engine and in the other
  programs (the same note, 11.3).

The measurements behind the change are in that note, sections 10.6,
11.1 and 11.2: in a stand-alone program the power took 63 ns and the
square-root form 15 ns, and `x**0.5` took 59 ns against 9 ns for
`sqrt(x)`.

The printers named below were read on 2026-12-31 in
`osrecurintgana.py` and `osrecurintgnum.py`, each at the line that
holds the power and at the declarations above it. PSEUDOCODE 50
(sections 50.1 and 50.8) was used as the model for the regeneration
and its checks; its regeneration command is checked against the
committed file before anything is changed (77.6, check 1). No
section was used as a model for the change itself.

### 77.2 Seam Inventory

Every quantity is local to one generated routine. Nothing crosses
into a caller, so no caller is changed.

- **`pi`** comes from `O_Constants`, where it is a parameter. It is
  fixed at compile time.
- **`zeta`** is a local variable, `a1 + a2`, formed from the two
  dummy exponents in the first lines of the routine on each call.
- **`zeta3C`** is a local variable of the three-centre routines
  only, `zeta + a3`, formed in the same place.
- **`preFactorOL`** is a local real variable. The line changed here
  sets it on each call, before the recurrences that use it.
- **`preFactorKO`** is a local real array of three components in
  `Koverlap2CIntg` only, set by a line changed here on each call.
- **`hermite_r` and `hermite_term`** are local to `Koverlap2CIntg`
  and set by lines changed here on each call.

`sqrt` is the intrinsic function, taken at the kind of its argument.
Every argument is `real (kind=double)` and positive: `zeta` and
`zeta3C` are sums of Gaussian exponents, which are greater than
zero. No new variable and no new declaration is needed, because the
expression under the root is written out twice and the compiler
evaluates a repeated expression once.

### 77.3 The Templates

In each printer the one line (or the lines listed) that holds the
power is replaced. `E` stands for whatever follows the power on the
same line or its continuation, which is not changed.

**The power 3/2, two centres.** Old and new:

    preFactorOL = ((pi/zeta)**1.5)*E
    preFactorOL = ((pi/zeta)*sqrt(pi/zeta))*E

in `print_production_overlap`, `print_production_kinetic`,
`print_production_momentum`, `print_production_massvel`,
`print_production_dipole`, `print_production_doverlap`,
`print_production_dkinetic`; in the test printers
`print_test_overlap_ana`, `print_test_kinetic_ana`,
`print_test_momentum_ana`, `print_test_massvel_ana`,
`print_test_dipole_ana`, `print_test_dkinetic_ana`; and in
`print_test_kinetic_full_num` and `print_test_massvel_full_num` of
`osrecurintgnum.py`.

**The power 3/2, three centres.** Old and new:

    preFactorOL = ((pi/zeta3C)**1.5) &
    preFactorOL = ((pi/zeta3C)*sqrt(pi/zeta3C)) &

in `print_production_electron`, `print_production_delectroncb`; and
in the test printers `print_test_electron_ana`,
`print_test_delectroncb_ana`, `print_test_delectronbb_ana`,
`print_test_delectronbc_ana`.

**The power 1/2,** in `print_production_Koverlap` and
`print_test_Koverlap_ana`. Everywhere in those two printers:

    (zeta)**0.5        becomes   sqrt(zeta)
    (pi/zeta)**0.5     becomes   sqrt(pi/zeta)

That is the line of `hermite_r`, the six lines of `hermite_term`
and the line of `preFactorKO`. The whole-number powers `**1` to
`**6` on the lines of `hermite_term` are left as they are: the
compiler turns them into multiplications.

The count to be met: 21 lines of the power 3/2 (19 in
`osrecurintgana.py`, which are 9 in production printers and 10 in
test printers, and 2 in `osrecurintgnum.py`) and 16 lines of the
power 1/2 (8 in each of the two printers). After the change
a search of the two files for `**1.5` finds only the six vectorized
printers, and a search for `**0.5` finds nothing.

### 77.4 Why the Test Printers Change Too

The test printers write the routines of `gaussIntgTest`, which
compares each analytic integral with a numerical one. They hold the
same line as the production printers. If only the production
printers changed, the tested routine would no longer be the
routine in the engine at its first line. The comparison itself is
indifferent: its tolerance is far wider than one unit in the last
digit.

### 77.5 Regenerating the File

In `jobs/claude/lattice_sum_factorization/regenerate/`, with the
generator from the working tree, by the command of PSEUDOCODE 50.8:

    osrecurintg.py -p -o -k -e -n -m -mv -d -dk -dncb -decb -ko -do

The file it writes replaces `src/imago/gaussIntegrals.f90` whole.
The `command` file the generator leaves there records the
invocation.

### 77.6 Checks

Run from `jobs/claude/lattice_sum_factorization/`, with a test build
in a tree of its own that does not replace the installed engine.

1. **The generator reproduces the committed file.** Before any
   change, the command of 77.5 is run and its output compared with
   the committed `src/imago/gaussIntegrals.f90`. They must be
   identical. If they are not, the work stops there and the
   difference is reported: the generator and the file have parted,
   and that is a finding of its own.
2. **Only the intended lines change.** After the change, the
   regenerated file is compared with the committed one. The
   difference must be exactly 9 lines of the power 3/2 (one in each
   of `overlap2CIntg`, `kinetic2CIntg`, `electron3CIntg`,
   `momentum2CIntg`, `massvel2CIntg`, `dipole3CIntg`,
   `dkinetic2CIntg`, `doverlap2CIntg`, `delectron3CIntgCB`) and 8
   lines of `Koverlap2CIntg`. Any other difference fails the check.
3. **The standing tests of the kernels.** `test_massvel_kernel.py`
   and `test_boys.py` of `src/tests/`, and any other test there that
   runs a generated routine, against the test build. All must pass
   unchanged.
4. **Analytic against numerical.** `gaussIntgTest`, generated and
   built with the changed test printers, run as it is run today.
   Every integral must agree as before.
5. **One run of the engine before and after.** A small cell with a
   k-point mesh (so that `Koverlap2CIntg` is not needed) and one
   run that uses `Koverlap2CIntg`, each with the baseline engine and
   the test engine. The total energy must agree to 1e-10 Hartree and
   the iteration counts must be the same. A larger difference is not
   explained by one unit in the last digit of a prefactor and fails
   the check.
6. **The times.** From the same two runs, the stamped seconds of
   each integral stage, baseline against test. This is a record, not
   a pass or a fail: it says what the change bought in the engine,
   which the stand-alone timings cannot.

### 77.7 What Is Recorded Afterwards

The result of each check and the two sets of stage times go into
this section under a heading "State of the checks", and one entry
goes into `dev/campaigns/performance.md`.

### 77.8 State of the checks

Made 2026-12-31 in `jobs/claude/lattice_sum_factorization/`. Two
things were done differently from 77.6, and both are stated here so
that the numbers below are read for what they are.

- **The engines are of the MPI flavor, run on one process.** The
  serial preset needs the serial HDF5 wrapper `h5fc`, which is not
  installed on this machine; only `h5pfc` is. The script is
  `build.sh`, the tree `build_mpi/`.
- **The sources of the build are an export of commit `9c7d451`**
  (`tree/`, made with `git archive`), not the working tree, so that
  the uncommitted work of other sessions under `src/` is not
  compiled in. The base engine (`bin_base/`) is that commit as it
  stands. The test engine (`bin_test/`) is the same with the
  regenerated `gaussIntegrals.f90` and nothing else changed.

The checks, numbered as in 77.6:

1. **Passed.** Before any edit, the command of 77.5 wrote a file
   identical to the committed `src/imago/gaussIntegrals.f90`
   (`regenerate/before/`).
2. **Passed.** The regenerated file (`regenerate/after/`) differs
   from the committed one in exactly 17 lines: one in each of the
   nine routines named in 77.6 and eight in `Koverlap2CIntg`
   (`regenerate/before_after.diff`). No `**1.5` and no `**0.5` is
   left in it.
3. **Passed.** `test_boys.py` and `test_massvel_kernel.py`: 19
   tests pass against `bin_base/` and the same 19 against
   `bin_test/`. No other test of `src/tests/` runs a generated
   integral routine.
4. **Passed.** The test program was generated twice with the
   options `-o -k -e -m -mv -d -dk -decb -ko`: by the generator of
   commit `9c7d451` (`intg_test/before/`) and by the changed one
   (`intg_test/after/`). Both were run on the same two geometries
   (`intgcontrol`: integration to 10 Bohr in steps of 0.1). The
   largest difference between an analytic and a numerical matrix
   element, before and after, and the largest movement of any
   analytic value between the two programs (`compare_dat.py`):

   - overlap: 6.8e-13 and 4.5e-13; moved by at most 2.3e-13.
   - kinetic energy and mass velocity (one file, see below):
     5.7e-13 and 4.5e-13; moved by at most 2.3e-13.
   - electronic potential: 3.9e-16 and 3.9e-16; did not move.
   - momentum, three components: 1.5e-13 to 2.8e-13 before, 1.7e-13
     to 2.8e-13 after; moved by at most 1.1e-13.
   - dipole and the two derivative integrals (three files, see
     below): 9.1e-13 to 1.0e-12 before, 9.1e-13 after; moved by at
     most 1.1e-13.
   - `Koverlap2CIntg`, real and imaginary parts: 4.5e-13 and
     8.3e-17 before and after; did not move.

   A defect of the test program was seen here and is NOT repaired
   by this section. The program writes the mass-velocity results on
   the unit of the kinetic energy, and both derivative integrals on
   the three units of the dipole. The files `massvel.dat`,
   `DKinEn*.dat` and `DElex*cb.dat` are therefore never made, and
   their numbers follow those of `kinetic.dat` and `dipole*.dat` in
   the same files. All ten routines were covered, but two or three
   to a file. It belongs with BUG-013 and BUG-036 of
   `dev/campaigns/debug.md` (the disused paths of the generator).
5. **Passed.** `runs.sh`, results in `runs/base/` and `runs/test/`.
   Total energy in Hartree, base engine and then test engine:

   - silicon, two atoms, mesh 4 x 4 x 4: -7.7679608738483861 and
     -7.7679608738483807, a difference of 5e-15; 3 iterations each.
   - quartz, nine atoms, mesh 2 x 2 x 2: -108.52666630192091 and
     -108.52666630192081, a difference of 1e-13; 10 iterations each.
   - quartz, 72 atoms, gamma point (the runs of check 6):
     -868.21217607550716 and -868.21217607550523, a difference of
     1.9e-12; 10 iterations each.

   The run that uses `Koverlap2CIntg` was the polarization of
   silicon (`imago.py -mtop`). It ran to its end with both engines,
   but it is a weak test of that routine: the polarization of
   silicon is zero by symmetry, and both engines print numbers of
   the order of 1e-16 that differ in their leading digits. What
   this section rests on for `Koverlap2CIntg` is check 4, in which
   its values did not change at all. A run on a polar crystal is
   still owed if the routine is to be tested through the engine.
6. **Recorded.** `time_runs.sh`: the quartz cell of `skl/silica`
   repeated 2 x 2 x 2 (72 atoms), gamma point, one process, each
   engine three times in alternation on a shared node. Seconds of
   each stage, the three runs of the base engine and then the three
   of the test engine:

   - overlap: 0.353, 0.344, 0.346 and 0.308, 0.305, 0.315.
   - kinetic energy: 0.369, 0.356, 0.356 and 0.320, 0.322, 0.313.
   - nuclear potential: 3.03, 2.78, 2.78 and 2.81, 2.78, 2.77.
   - electronic potential: 46.75, 46.81, 47.67 and 42.98, 42.78,
     42.82.
   - the whole run: 85.6, 85.3, 86.3 and 81.5, 81.3, 81.4.

   The electronic potential stage is 9% shorter (47.1 s to 42.9 s
   on average), the overlap and kinetic energy stages 11% shorter,
   and the whole run 5% shorter. The nuclear potential stage is
   unchanged within its scatter: its time is in the Boys function
   and in the sum over images, and the prefactor is a small part
   of it.
