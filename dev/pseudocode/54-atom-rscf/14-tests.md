### 54.14 Tests

*Amended by PSEUDOCODE 55.5 and 55.6 (2026-12-25, not yet coded):
the first form of `atomXCTest` takes `vosko-wilk-nusair` alone; the
tests of Wigner and Hedin-Lundqvist go to
`test_xc_functionals.py`; and test 2 below, the comparison with a
transcription of the engine's routines, is removed with those
routines.*

**`atomXCTest.f90`** judges nothing. It reads from standard input,
list-directed, in one of two forms.

The first is the first form of `xcFunctionalTest` (PSEUDOCODE 53.5)
exactly, so that a functional's tests go with it unchanged on the
day it moves into the module:

    functionalName          "wigner", "hedin-lundqvist" or
                            "vosko-wilk-nusair"
    numPoints
    totalRho  spinDiffRho   numPoints lines

with one line of output for each point, seventeen significant
figures: `exchCorrEnergy  potUp  potDown`, from the functional's own
routine. A spin difference that is not zero stops the program with a
message, since these three are coded for none.

The second exercises the routine the program calls:

    evaluate                this word
    functionalName          any of the four names of 54.5
    useExchangeRel          0 or 1
    lightSpeed
    numPoints
    totalRho                numPoints lines

with one line of output for each point: `exchCorrEnergy
exchCorrPot`, from `evaluateXC`.

Any other first word stops the program with a message that names
the word and a return code that is not zero.

**`src/tests/test_atom_rscf.py`**, built as PSEUDOCODE 51.12 says
its test file is built: the programs it starts (`atomRSCF`,
`atomXCTest`, `gaussFit`, `basisContract`, `xcFunctionalTest`) are
constants of the module checked before they are joined to the
directory of installed programs; each is started with a list of
arguments and `shell=False` written out; input goes through a file
opened as standard input or through files of fixed names in a
directory of the test's own from pytest; the record is read with
`tomllib`; a test whose program or data is absent is skipped with a
reason. Input files are written from numbers by one helper, never by
copying text.

The functionals (check 6 of DESIGN 28.14):

Ceperley-Alder and the correction to exchange are tested where they
are coded (PSEUDOCODE 53.6). The tests here are of the three
functionals coded in `O_AtomXC` and of `evaluateXC`:

1. `test_potential_is_derivative_of_energy`. For each of the three
   names coded here, by the first form, at forty values of r_s
   spaced evenly in the logarithm from 0.01 to 100: the centred
   difference of rho times the energy, with a step of 1e-5 rho,
   against the potential, to 1e-7 of its size.
2. `test_wigner_against_the_engine`,
   `test_hedin_lundqvist_against_the_engine`. The engine's formulas
   are written out in the test file from `wignerXC` and
   `hedinLundqvistXC`, each with a comment naming the routine. For
   Wigner the difference must lie between 0.05% and 0.15% of the
   energy (TODO R40; the test is tightened to 1e-12 when R40 is
   done). For Hedin-Lundqvist it must be below 1e-6 of the size.
   *This compares with a transcription and not with the engine's
   compiled routines, which cannot be linked without the whole
   engine; the comment in the test says so. The comparison becomes
   exact when the functional moves into the shared module (R38).*
3. `test_evaluate_chooses_the_named_functional`. With the
   correction off, at the r_s values of test 1, the second form
   gives for each name the energy and the spin-up potential of the
   first form, and for `ceperley-alder` those of `xcFunctionalTest`
   at zero spin difference; to 1e-14 of their size (the same
   routine is behind both).
4. `test_evaluate_adds_the_exchange_correction`. For each of the
   four names, at the r_s values of test 1 with 0.001 added and
   with the speed of light of `lightSpeedOf(1)`: the second form
   with the correction on, less the same with it off, equals the
   `addedEnergy` and `addedPot` that `xcFunctionalTest` gives in
   its `exchange-correction` form, to 1e-12 of the size of the
   exchange. Tests 3 and 4 are skipped if `xcFunctionalTest` is
   absent.

The solver (check 2):

5. `test_one_electron_schroedinger`. `BARE_NUCLEUS_TEST 1`, Z = 1,
   14, 26, 80 and 92; 1s, 2s, 2p, 3d and 4f each holding one
   electron in a run of its own: energy against -Z^2 / (2 n^2) to
   1e-8 of its size; mean radius against [3 n^2 - l(l+1)] / (2 Z)
   to 1e-7.
6. `test_one_electron_dirac`. The same five nuclei and orbitals
   with `EQUATION dirac`: every (n, l, j) energy against the closed
   form, computed as PSEUDOCODE 51.12 says it must be to avoid
   cancellation, to 1e-7 of its size.
7. `test_scalar_equals_dirac_for_s`. For the same five nuclei, the
   `scalar` and `dirac` energies of 1s and of 2s agree to 1e-10 of
   their size.
8. `test_slow_light_limit` (check 3). Silicon, `dirac` and
   `scalar`, `LIGHT_SPEED_FACTOR` 1, 2, 4, 8, 16, self-consistent:
   the difference of each orbital energy from the `schroedinger`
   run falls by a factor between 3.9 and 4.1 at each step from 2
   on.

The whole atom:

9. `test_against_atomscf` (check 1). Silicon with the settings of
   `$IMAGO_DATA/atomicBDB/si/atomSCF.dat`: every line of
   `numericalPot.dat` against the shipped file (the same radius to
   1e-12; the two potentials to 1e-6 Hartree), and the orbital
   energies against the shipped `atomSCF.out` to 1e-6. Both runs
   are converged to 1e-8; the allowance above that is for the two
   programs' different rules of integration (DESIGN 28.14 check 1).
   Iron is compared by hand, below.
10. `test_charge_is_conserved`. In the run of test 9 the record's
    `charge_difference` is below 1e-8.
11. `test_dirac_division_of_electrons`. Silicon `dirac`: the record
    holds 2p with two_j = 1 and 2 electrons and with two_j = 3 and
    4 electrons; the j = 1/2 partner has the lower energy. And in a
    silicon `scalar` run the small weight of 2p lies between the
    small weights of those two partners, which fails if the third
    term of the `scalar` probability is left out (54.16 item 4).
12. `test_measures`. In the run of test 5 for hydrogen 1s:
    peak radius 1 to 1e-4, mean radius 1.5, r50 = 1.3370 to 1e-3
    (the last from the closed form of the hydrogen 1s cumulative
    probability, solved in the test).
13. `test_basis_contract_in_the_same_potential` (check 4). Silicon
    `scalar`: `atomRSCF`, then `gaussFit` on its potential, then
    `basisContract` with `EQUATION scalar` and the Gaussian list of
    the shipped silicon input: core and minimal-basis energies agree
    with the grid's to 5e-3 Hartree, and their mean radii to 1% of
    the radius. The tolerances are first estimates of what the
    Gaussian list and the fit cost; the first run sets them, with
    the numbers recorded in DESIGN 28.14. (The first run, 2026-12-24,
    showed that this cannot pass as written; the test that is coded
    is the one of 54.19 item 1.)

Refusals (check 8):

14. One test for each check of 54.4, by changing one value of a
    good input: the return code is not zero and the log names the
    label.
15. `test_unbound_orbital_stops`. Hydrogen with one electron in 1s
    and one in 2s (the negative ion, which the local-density
    approximation does not bind in this form, or whichever orbital
    the first run shows to be unbound): a return code that is not
    zero and a message that names the orbital.
16. `test_not_converged_writes_no_potential`. `MAX_ITERATION 2`: a
    return code that is not zero, a record with converged = false,
    and no `numericalPot.dat`.
17. `test_no_overwrite`. A second run in the same directory changes
    nothing and ends with a return code that is not zero.
18. `test_test_modes_write_no_potential`. `LIGHT_SPEED_FACTOR 2`
    and `BARE_NUCLEUS_TEST 1` each give a record and no
    `numericalPot.dat`.

Every tolerance above is a first estimate. If a correct program
misses one, the tolerance is examined and changed with the reason
written beside it; it is not loosened to make a failure pass.

**Made by hand** under `jobs/claude/atom_rscf/`, with the results
recorded in DESIGN 28.14: iron for check 1; iron and uranium for
check 4; check 5 against the tables of Kotochigova and others, with
`vosko-wilk-nusair`, for a light, a middle and a heavy atom in each
of the three equations, the numbers copied from the NIST pages with
their address at the time; check 7, silicon and uranium with B
doubled and with R_max raised from 80 to 120, where no orbital
energy is to move by more than 1e-6 Hartree (a first estimate, set
by the first run as the tolerances above are).

