## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

"""Tests for atomRSCF, the program that solves an atom on a radial
grid (DESIGN 28; PSEUDOCODE 54.14).

What atomRSCF is
----------------
A basis set for Imago is made in three steps: an atom is solved
self-consistently on a radial grid; its potential is fitted with
Gaussians; and the atom is solved again in a list of Gaussians, whose
solutions are the basis functions.  atomRSCF is the first step.  It
can solve the Schroedinger equation, the scalar-relativistic equation
or the Dirac equation, and its exchange-correlation functional is
named as the engine names it, so that the atom, the basis and the
solid can be held to the same physics.

What this file tests so far
---------------------------
atomRSCF is being built in stages (PSEUDOCODE 54.15) and this file
grows with it.  So far it holds three groups of tests of PSEUDOCODE
54.14:

  - the exchange-correlation functionals (tests 1 to 4);
  - the solver of one orbital, on an atom whose answers are known in
    closed form: one electron and a bare nucleus (tests 5 to 7 and
    12).  The input value BARE_NUCLEUS_TEST, which removes the
    repulsion between the electrons, exists for these tests;
  - the refusals: every value of the input that the program must not
    accept (test 14), and the runs that must end without a
    potential (tests 15 to 18);
  - the self-consistent atom, on silicon: against the older program
    atomSCF, whose results are shipped in the basis database (test
    9); the conservation of charge (10); the division of electrons
    between the two values of j (11); and the approach of the
    relativistic energies to the non-relativistic ones as the speed
    of light is raised (8).

  - the chain: the potential of atomRSCF fitted by gaussFit, and
    basisContract run in the fit with the same equation, whose
    orbitals must be those of the grid as far as a list of Gaussians
    and a fit allow (test 13).  It takes about 45 seconds, nearly
    all of them in gaussFit.

  - the scalar equation for p, d and f orbitals, against
    basisContract on a bare nucleus (test 19);

  - the published tables of atoms: silicon and iron against the
    NIST tables, with the three equations those tables hold (test
    20); the reference equation koelling_harmon, which is offered
    only for that comparison and writes no potential (21); and the
    density of a scalar atom, which is made from the large part of
    each orbital alone (22).

The two scalar equations
------------------------
atomRSCF knows two scalar-relativistic equations.  "scalar" is the
one a basis is made with: basisContract solves it under the same
name.  "koelling_harmon" is the equation of Koelling and Harmon
(J. Phys. C 10, 3107 (1977)), which the published tables use; the
two agree for s orbitals and differ slightly for the others (in the
fourth order of Z/c: 3.5e-3 Hartree for the 2p of a bare iron
nucleus, 6.6 for uranium).  That "scalar" is one equation in both
programs is tested on a bare nucleus, orbital by orbital (test 19),
and in the silicon atom through the whole chain (test 13).

What the comparison with atomSCF can and cannot show
----------------------------------------------------
atomSCF solves the same non-relativistic atom on the same grid by a
cruder method.  With the shipped grid (B = 50) its orbital energies
are converged to about 5e-6 Hartree; atomRSCF's are converged to
about 1e-7, as doubling B in both programs shows.  The comparison
therefore proves agreement to atomSCF's accuracy and no better, and
its tolerances are set by that.

The two programs also differ on purpose in one place.  The functional
module that atomRSCF shares with the engine returns zero where the
density is below 1e-8 electrons per cubic Bohr; atomSCF's functional
has no such cut.  In silicon the density falls below it near 13 Bohr,
and from there outward atomRSCF's potential lacks an
exchange-correlation part of about 0.004 Hartree.  The comparison of
the potentials is made inside that radius, and the size of the step
outside is checked against what the cut predicts (TODO R47).

The functionals
---------------
A functional gives, for the electron density at one point, the
exchange-correlation energy for each electron and the potential (see
the head of src/xcFunctionals.f90).  atomRSCF offers four, and they
are coded in two places:

    ceperley-alder      in src/xcFunctionals.f90, the module the
                        engine also compiles; tested by
                        test_xc_functionals.py
    wigner              in src/atomicBasis/atomXC.f90, and a second
    hedin-lundqvist     time inside the engine
                        (src/imago/potentialUpdate.F90)
    vosko-wilk-nusair   in src/atomicBasis/atomXC.f90 only: a
                        reference functional the engine does not have

The tests here are of the three that atomXC.f90 codes, and of the one
routine the rest of atomRSCF calls, which chooses a functional by
name and adds the relativistic correction to exchange when asked.

How the two codings of Wigner and Hedin-Lundqvist are compared
--------------------------------------------------------------
The engine's routines are inside a file that cannot be compiled
without the whole engine, so they cannot be called from a test
program.  Their formulas are therefore WRITTEN OUT AGAIN in this
file, constant for constant, from the engine's source, and atomRSCF
is compared with that transcription.  This is weaker than comparing
with the compiled routines: if the engine's source is changed and
this file is not, the test goes on passing.  The comparison becomes
exact on the day each functional is moved into src/xcFunctionals.f90
and both programs call one routine (TODO R38).

How the programs are run
------------------------
This module starts the programs named in the constants below and no
others; a name is checked against that set before it is joined to a
directory.  Each is started with an explicit list of arguments and
shell=False written out, and its input is written to a file that is
passed as standard input (ARCHITECTURE 13).  atomRSCF itself takes
no argument and no standard input: it reads atomRSCF.dat from the
directory it is started in, so every run gets a fresh directory from
pytest and its input file is written there from numbers by one
helper.  The programs are looked for in $IMAGO_BIN, or in
$IMAGO_DIR/bin when that is not set.  A test whose program cannot be
found is SKIPPED with a reason that says which.
"""

import math
import os
import shutil
import subprocess
import tomllib

import numpy as np
import pytest

# The closed formula for the energy of one electron bound to a point
#   nucleus by the Dirac equation is coded once, in the tests of
#   basisContract, with the care it needs against rounding.  It is
#   used from there and not coded again.
from test_basis_contract import exact_dirac_energy
# The writer of basisContract's input, the reader of its record, and
#   the fixture that reads the shipped silicon input of the basis
#   database: one copy of each, in the test file of that program.
from test_basis_contract import _read_record as read_contract_record
from test_basis_contract import _write_basis_contract_input
from test_basis_contract import silicon_input  # noqa: F401 (a fixture)
# The list of Gaussians of basisContract's own one-electron test, which
#   is long enough to give a bare-nucleus energy to 1e-6 of itself.
from test_basis_contract import (
    HYDROGENIC_MAX_ALPHA, HYDROGENIC_MIN_ALPHA, HYDROGENIC_NUM_GAUSSIANS)

pytestmark = pytest.mark.unit


# ---------------------------------------------------------------------
# The programs this module may start.
# ---------------------------------------------------------------------

ATOM_RSCF_PROGRAM = "atomRSCF"
ATOM_XC_TEST_PROGRAM = "atomXCTest"
XC_FUNCTIONAL_TEST_PROGRAM = "xcFunctionalTest"
GAUSS_FIT_PROGRAM = "gaussFit"
BASIS_CONTRACT_PROGRAM = "basisContract"
ALLOWED_PROGRAMS = frozenset(
    [ATOM_RSCF_PROGRAM, ATOM_XC_TEST_PROGRAM, XC_FUNCTIONAL_TEST_PROGRAM,
     GAUSS_FIT_PROGRAM, BASIS_CONTRACT_PROGRAM])

# The names of the functionals, as an input file writes them.
CEPERLEY_ALDER = "ceperley-alder"
WIGNER = "wigner"
HEDIN_LUNDQVIST = "hedin-lundqvist"
VOSKO_WILK_NUSAIR = "vosko-wilk-nusair"

# The three that src/atomicBasis/atomXC.f90 codes itself, and all four.
LOCALLY_CODED = (WIGNER, HEDIN_LUNDQVIST, VOSKO_WILK_NUSAIR)
ALL_FUNCTIONALS = (CEPERLEY_ALDER,) + LOCALLY_CODED

# The speed of light in Hartree atomic units: 1000 divided by the
#   fine-structure constant as src/constants.f90 stores it, which is
#   the arithmetic of lightSpeedOf in src/atomicBasis/atomicPhysics.f90.
LIGHT_SPEED = 1000.0 / 7.2973525693

# The step of the numerical derivative, as a fraction of the density,
#   and the agreement required between that derivative and the
#   potential, as a fraction of the potential.  First estimates
#   (PSEUDOCODE 54.14).  If a correct routine misses the tolerance, it
#   is examined and changed with the reason written here; it is not
#   loosened to make a failure pass.
DERIVATIVE_STEP = 1.0e-5
DERIVATIVE_TOLERANCE = 1.0e-7

## The band in which the two Wigner codings must differ, as a fraction
##   of the energy.  The engine has two constants rounded to three
##   figures, which makes its result smaller in size by about 0.1 %;
##   atomRSCF does not round (TODO R40).  A difference BELOW the band
##   means the engine has been corrected and this test is to be
##   tightened to 1e-12; a difference ABOVE it means one of the two
##   codings has been changed by mistake.
WIGNER_DIFFERENCE_BAND = (0.0005, 0.0015)

# Agreement required of the two Hedin-Lundqvist codings, as a fraction
#   of the size.  The engine writes one third as 0.33333333, a number
#   of single precision, which costs it about one part in ten million.
HEDIN_LUNDQVIST_TOLERANCE = 1.0e-6


# ---------------------------------------------------------------------
# Finding and starting the programs.
# ---------------------------------------------------------------------

def _program_path(program_name):
    """Return the full path of an installed program, or None.

    The name must be one of the constants of this module; anything
    else is a mistake in this file and raises.  The directory of
    installed programs is $IMAGO_BIN when that is set and
    $IMAGO_DIR/bin otherwise.
    """
    if program_name not in ALLOWED_PROGRAMS:
        raise ValueError(f"{program_name!r} is not a program of this module")
    bin_directory = os.environ.get("IMAGO_BIN")
    if not bin_directory:
        imago_directory = os.environ.get("IMAGO_DIR")
        if not imago_directory:
            return None
        bin_directory = os.path.join(imago_directory, "bin")
    program_path = os.path.join(bin_directory, program_name)
    if os.path.isfile(program_path) and os.access(program_path, os.X_OK):
        return program_path
    return None


def _require_program(program_name):
    """Return the path of a program, or skip the test that asked."""
    program_path = _program_path(program_name)
    if program_path is None:
        pytest.skip(
            f"{program_name} is not installed in $IMAGO_BIN or "
            "$IMAGO_DIR/bin; build and install the programs of "
            "src/atomicBasis and src/imago/auxiliary to run these "
            "tests.")
    return program_path


def _number_line(values):
    """One line of input: numbers written with 17 significant digits,
    each rebuilt from a float so that only numbers can appear."""
    return " ".join(repr(float(value)) for value in values) + "\n"


def _run_with_input(program_name, work_directory, input_lines,
                    check=True):
    """Write the input lines to a file, start the program with that
    file as its standard input, and return the completed process."""
    program_path = _require_program(program_name)
    input_path = os.path.join(work_directory, program_name + "_input.dat")
    with open(input_path, "w") as input_file:
        input_file.writelines(input_lines)
    with open(input_path, "r") as input_file:
        return subprocess.run(
            [program_path], shell=False, stdin=input_file,
            capture_output=True, text=True, check=check)


def _table_of(completed):
    """The numbers a program printed, as an array with one row for
    each line."""
    return np.array([[float(field) for field in line.split()]
                     for line in completed.stdout.splitlines()
                     if line.split()])


def _functional_name(name):
    """Return the name if it is one of the four, rebuilt from this
    module's own constants so that only those can reach a program."""
    for known_name in ALL_FUNCTIONALS:
        if name == known_name:
            return known_name
    raise ValueError(f"{name!r} is not a functional of this module")


def run_local_functional(work_directory, name, total_rho):
    """Call one of the three functionals that atomXC.f90 codes,
    directly, with a spin difference of zero.  Returns the energy for
    each electron and the two potentials."""
    total_rho = np.atleast_1d(np.asarray(total_rho, dtype=float))
    input_lines = [_functional_name(name) + "\n",
                   f"{int(len(total_rho))}\n"]
    for rho in total_rho:
        input_lines.append(_number_line([rho, 0.0]))
    table = _table_of(_run_with_input(
        ATOM_XC_TEST_PROGRAM, work_directory, input_lines))
    return table[:, 0], table[:, 1], table[:, 2]


def run_evaluate(work_directory, name, use_exchange_rel, light_speed,
                 total_rho):
    """Call evaluateXC, the routine the rest of atomRSCF calls.
    Returns the energy for each electron and the potential."""
    total_rho = np.atleast_1d(np.asarray(total_rho, dtype=float))
    input_lines = ["evaluate\n",
                   _functional_name(name) + "\n",
                   f"{1 if use_exchange_rel else 0}\n",
                   _number_line([light_speed]),
                   f"{int(len(total_rho))}\n"]
    for rho in total_rho:
        input_lines.append(_number_line([rho]))
    table = _table_of(_run_with_input(
        ATOM_XC_TEST_PROGRAM, work_directory, input_lines))
    return table[:, 0], table[:, 1]


def run_module_ceperley_alder(work_directory, total_rho):
    """Ceperley-Alder from the shared functional module, through its
    own test program, with a spin difference of zero.  Returns the
    energy for each electron and the spin-up potential."""
    total_rho = np.atleast_1d(np.asarray(total_rho, dtype=float))
    input_lines = [CEPERLEY_ALDER + "\n", f"{int(len(total_rho))}\n"]
    for rho in total_rho:
        input_lines.append(_number_line([rho, 0.0]))
    table = _table_of(_run_with_input(
        XC_FUNCTIONAL_TEST_PROGRAM, work_directory, input_lines))
    return table[:, 0], table[:, 1]


def run_module_exchange_correction(work_directory, light_speed,
                                   total_rho):
    """The relativistic correction to exchange from the shared
    functional module, through its own test program.  Returns what it
    adds to the energy and to the potential, and the uncorrected
    exchange energy and potential."""
    total_rho = np.atleast_1d(np.asarray(total_rho, dtype=float))
    input_lines = ["exchange-correction\n",
                   _number_line([light_speed]),
                   f"{int(len(total_rho))}\n"]
    for rho in total_rho:
        input_lines.append(_number_line([rho]))
    table = _table_of(_run_with_input(
        XC_FUNCTIONAL_TEST_PROGRAM, work_directory, input_lines))
    return table[:, 0], table[:, 1], table[:, 2], table[:, 3]


# ---------------------------------------------------------------------
# Arithmetic of the tests.
# ---------------------------------------------------------------------

def density_of(density_param):
    """The density that has the given density parameter
    r_s = (3 / (4 pi rho))^(1/3): the radius, in Bohr, of the sphere
    that holds one electron on average.  A small r_s is a high
    density."""
    return 3.0 / (4.0 * math.pi * np.asarray(density_param) ** 3)


def density_params(extra=()):
    """Forty values of r_s spaced evenly in the logarithm from 0.01
    (the density near a heavy nucleus) to 100 (far out in the tail of
    an atom), with any extra values added, in increasing order."""
    values = list(np.logspace(-2.0, 2.0, 40)) + list(extra)
    return np.array(sorted(values))


## The engine's Wigner functional, transcribed from the subroutine
##   wignerXC of src/imago/potentialUpdate.F90.  With t = rho^(1/3):
##
##     potential = -t (0.984 + (0.943656 + 8.8963 t) / (1 + 12.57 t)^2)
##     energy    = -0.738 t (1 + 0.959 / (1 + 12.57 t))
##
##   in Hartree.  0.738 and 0.984 are the exchange constants
##   (3/4)(3/pi)^(1/3) = 0.738559 and (3/pi)^(1/3) = 0.984745, rounded.
def engine_wigner(total_rho):
    """(energy, potential) of the engine's coding of Wigner."""
    cube_root = np.asarray(total_rho) ** (1.0 / 3.0)
    factor = 1.0 + 12.57 * cube_root
    potential = -cube_root * (
        0.984 + (0.943656 + 8.8963 * cube_root) / factor ** 2)
    energy = -0.738 * cube_root * (1.0 + 0.959 / factor)
    return energy, potential


## The engine's Hedin-Lundqvist functional, transcribed from the
##   subroutine hedinLundqvistXC of src/imago/potentialUpdate.F90.  It
##   works in Rydberg and halves the result.  With
##   alpha = (4 / (9 pi))^(1/3), r_s the density parameter and
##   x = r_s / 21:
##
##     potential = [ -2 / (pi alpha r_s) - 0.045 ln(1 + 1/x) ] / 2
##     energy    = [ -(3/4) 2 / (pi alpha r_s)
##                   - 0.045 ((1 + x^3) ln(1 + 1/x) + x/2 - x^2 - 1/3)
##                 ] / 2
##
##   The engine writes each one third as 0.33333333 with no kind, which
##   Fortran reads as a number of single precision.  The transcription
##   keeps that, through numpy.float32, because it is part of what the
##   engine computes.
def engine_hedin_lundqvist(total_rho):
    """(energy, potential) of the engine's coding of Hedin-Lundqvist."""
    single_third = float(np.float32(0.33333333))
    total_rho = np.asarray(total_rho)
    alpha = (4.0 / (9.0 * math.pi)) ** single_third
    density_param = (3.0 / (4.0 * math.pi * total_rho)) ** single_third
    scaled = density_param / 21.0
    log_term = np.log(1.0 + 1.0 / scaled)
    potential = (-2.0 / (math.pi * alpha * density_param)
                 - 0.045 * log_term)
    energy = (-0.75 * 2.0 / (math.pi * alpha * density_param)
              - 0.045 * ((1.0 + scaled ** 3) * log_term + scaled / 2.0
                         - scaled ** 2 - single_third))
    return 0.5 * energy, 0.5 * potential


# ---------------------------------------------------------------------
# The functionals (check 6 of DESIGN 28.14).
# ---------------------------------------------------------------------

@pytest.mark.parametrize("name", LOCALLY_CODED)
def test_potential_is_derivative_of_energy(tmp_path, name):
    """The potential of a functional must be the change of the energy
    in a unit volume, rho times e_xc, when a little density is added.
    The derivative is a centred difference of the program's own
    energies, so no formula is coded twice here.  It catches a
    potential and an energy that do not belong together, which is the
    commonest slip in coding a functional."""
    rho = density_of(density_params())
    step = DERIVATIVE_STEP * rho

    _, pot_up, pot_down = run_local_functional(str(tmp_path), name, rho)
    energy_above, _, _ = run_local_functional(
        str(tmp_path), name, rho + step)
    energy_below, _, _ = run_local_functional(
        str(tmp_path), name, rho - step)
    slope = ((rho + step) * energy_above
             - (rho - step) * energy_below) / (2.0 * step)

    assert np.all(np.abs(slope - pot_up)
                  < DERIVATIVE_TOLERANCE * np.abs(pot_up))
    # Coded for equal spin populations: the two potentials are one.
    assert np.array_equal(pot_up, pot_down)


def test_wigner_against_the_engine(tmp_path):
    """atomRSCF's Wigner against the engine's, transcribed above.  The
    two must differ, by about 0.1 % of the energy and in the sense
    that the engine's result is the smaller in size, because the
    engine rounds two constants and atomRSCF does not.  See
    WIGNER_DIFFERENCE_BAND for what a difference outside the band
    means."""
    rho = density_of(density_params())
    energy, pot_up, _ = run_local_functional(str(tmp_path), WIGNER, rho)
    engine_energy, engine_potential = engine_wigner(rho)

    energy_difference = (engine_energy - energy) / np.abs(energy)
    pot_difference = (engine_potential - pot_up) / np.abs(pot_up)
    print(f"\nWigner, engine less atomRSCF as a fraction of the size: "
          f"energy {energy_difference.min():.5f} to "
          f"{energy_difference.max():.5f}; potential "
          f"{pot_difference.min():.5f} to {pot_difference.max():.5f}")

    low, high = WIGNER_DIFFERENCE_BAND
    assert np.all(energy_difference > low)
    assert np.all(energy_difference < high)


def test_hedin_lundqvist_against_the_engine(tmp_path):
    """atomRSCF's Hedin-Lundqvist against the engine's, transcribed
    above.  The formula is the same in both; the engine carries one
    third in single precision, so the two agree to about one part in
    ten million and no closer."""
    rho = density_of(density_params())
    energy, pot_up, _ = run_local_functional(
        str(tmp_path), HEDIN_LUNDQVIST, rho)
    engine_energy, engine_potential = engine_hedin_lundqvist(rho)

    energy_difference = np.abs(engine_energy - energy) / np.abs(energy)
    pot_difference = np.abs(engine_potential - pot_up) / np.abs(pot_up)
    print(f"\nHedin-Lundqvist, largest difference as a fraction of the "
          f"size: energy {energy_difference.max():.2e}, potential "
          f"{pot_difference.max():.2e}")

    assert np.all(energy_difference < HEDIN_LUNDQVIST_TOLERANCE)
    assert np.all(pot_difference < HEDIN_LUNDQVIST_TOLERANCE)


@pytest.mark.parametrize("name", ALL_FUNCTIONALS)
def test_evaluate_chooses_the_named_functional(tmp_path, name):
    """With the correction to exchange off, the routine that the rest
    of atomRSCF calls must return exactly what the named functional
    returns: for the three coded in atomXC.f90, what a direct call
    gives; for Ceperley-Alder, what the shared functional module
    gives through its own test program.  A name wired to the wrong
    functional fails here."""
    rho = density_of(density_params())
    energy, potential = run_evaluate(
        str(tmp_path), name, False, LIGHT_SPEED, rho)

    if name == CEPERLEY_ALDER:
        expected_energy, expected_potential = run_module_ceperley_alder(
            str(tmp_path), rho)
    else:
        expected_energy, expected_potential, _ = run_local_functional(
            str(tmp_path), name, rho)

    assert energy == pytest.approx(expected_energy, rel=1.0e-14)
    assert potential == pytest.approx(expected_potential, rel=1.0e-14)


@pytest.mark.parametrize("name", ALL_FUNCTIONALS)
def test_evaluate_adds_the_exchange_correction(tmp_path, name):
    """With the correction to exchange on, the routine must return
    what it returns with the correction off plus exactly what the
    shared functional module says the correction adds, for every
    functional.  r_s = 0.001 is added to the usual range because the
    correction is largest at high density.  The error allowed is a
    fraction of the uncorrected exchange, since the addition itself
    is tiny at low density."""
    rho = density_of(density_params(extra=(0.001,)))

    energy_off, potential_off = run_evaluate(
        str(tmp_path), name, False, LIGHT_SPEED, rho)
    energy_on, potential_on = run_evaluate(
        str(tmp_path), name, True, LIGHT_SPEED, rho)
    added_energy, added_pot, exch_energy, exch_pot = (
        run_module_exchange_correction(str(tmp_path), LIGHT_SPEED, rho))

    assert np.all(np.abs((energy_on - energy_off) - added_energy)
                  < 1.0e-12 * np.abs(exch_energy))
    assert np.all(np.abs((potential_on - potential_off) - added_pot)
                  < 1.0e-12 * np.abs(exch_pot))
    # The correction must actually have been applied.
    assert np.all(added_energy[rho > 1.0] != 0.0)


def test_spin_difference_is_refused(tmp_path):
    """The three functionals of atomXC.f90 are coded for equal spin
    populations.  Their test program says so, with a status that is
    not zero, when it is given a spin difference."""
    completed = _run_with_input(
        ATOM_XC_TEST_PROGRAM, str(tmp_path),
        [WIGNER + "\n", "1\n", _number_line([1.0, 0.25])], check=False)
    assert completed.returncode != 0
    assert "spin difference" in completed.stderr + completed.stdout


def test_unknown_functional_is_refused(tmp_path):
    """A name that is not one of the four is refused by name, with a
    status that is not zero, in both forms of input."""
    for input_lines in (
            ["no-such-functional\n", "1\n", _number_line([1.0, 0.0])],
            ["evaluate\n", "no-such-functional\n", "0\n",
             _number_line([LIGHT_SPEED]), "1\n", _number_line([1.0])]):
        completed = _run_with_input(
            ATOM_XC_TEST_PROGRAM, str(tmp_path), input_lines, check=False)
        assert completed.returncode != 0
        assert "no-such-functional" in completed.stderr + completed.stdout


# ---------------------------------------------------------------------
# Running atomRSCF.
# ---------------------------------------------------------------------

# The nuclei of the one-electron tests: hydrogen, silicon, iron,
#   mercury and uranium, from the lightest to nearly the heaviest.
ONE_ELECTRON_NUCLEI = (1, 14, 26, 80, 92)

# The orbitals of the one-electron tests, as (n, l): the lowest of each
#   angular momentum, and 2s for an orbital with a zero crossing.
ONE_ELECTRON_ORBITALS = ((1, 0), (2, 0), (2, 1), (3, 2), (4, 3))

# Agreement required with the closed formulas, as a fraction of the
#   size.  First estimates of PSEUDOCODE 54.14 (the rule for changing
#   one is beside DERIVATIVE_TOLERANCE above).
SCHROEDINGER_ENERGY_TOLERANCE = 1.0e-8
MEAN_RADIUS_TOLERANCE = 1.0e-7
DIRAC_ENERGY_TOLERANCE = 1.0e-7
SCALAR_DIRAC_TOLERANCE = 1.0e-10

# Every value of an input file that a test does not set itself.  The
#   grid is that of the shipped atoms; a one-electron test replaces its
#   outer radius (see one_electron_settings).
DEFAULT_SETTINGS = {
    "element_name": "x",
    "atomic_number": 1.0,
    "equation": "schroedinger",
    "nucleus_model": "point",
    "nuclear_alpha": 20.0,
    "light_speed_factor": 1.0,
    "bare_nucleus_test": 0,
    "functional": CEPERLEY_ALDER,
    "exchange_relativistic": 0,
    "shell_charge": 0.0,
    "shell_radius": 0.0,
    "radial_grid": (80.0, 5.0, 50.0),
    "max_iteration": 100,
    "convg_tolerance": 1.0e-8,
    "mixing": (0.4, 0.5, 0.05),
    "initial_density_decay": 1.0,
    "fit_settings": (30, 0.12, 1.0e7),
    "orbitals": ((1, 0, 1.0, "core"),),
}

WORD_CHARACTERS = frozenset(
    "abcdefghijklmnopqrstuvwxyz0123456789_-")


def _word(text):
    """One word of an input file, rebuilt from the characters a word
    may hold (lower-case letters, digits, hyphen, underscore), so that
    nothing else can reach the file whatever a test passes in."""
    return "".join(character for character in str(text)
                   if character in WORD_CHARACTERS)


def write_atom_input(run_directory, **changes):
    """Write atomRSCF.dat into a directory: the default settings with
    the given changes.  Every number is rebuilt from a float or an int
    and every word through _word; nothing is copied as text."""
    unknown = set(changes) - set(DEFAULT_SETTINGS)
    if unknown:
        raise ValueError(f"not settings of atomRSCF: {sorted(unknown)}")
    settings = dict(DEFAULT_SETTINGS, **changes)

    def real_line(*values):
        return " ".join(repr(float(value)) for value in values) + "\n"

    def int_line(value):
        return f"{int(value)}\n"

    lines = ["written by test_atom_rscf.py\n"]

    def entry(label, value_line):
        lines.append(label + "\n")
        lines.append(value_line)

    entry("ELEMENT_NAME", _word(settings["element_name"]) + "\n")
    entry("ATOMIC_NUMBER", real_line(settings["atomic_number"]))
    entry("EQUATION", _word(settings["equation"]) + "\n")
    entry("NUCLEUS_MODEL", _word(settings["nucleus_model"]) + "\n")
    entry("NUCLEAR_ALPHA", real_line(settings["nuclear_alpha"]))
    entry("LIGHT_SPEED_FACTOR", real_line(settings["light_speed_factor"]))
    entry("BARE_NUCLEUS_TEST", int_line(settings["bare_nucleus_test"]))
    entry("FUNCTIONAL", _word(settings["functional"]) + "\n")
    entry("EXCHANGE_RELATIVISTIC",
          int_line(settings["exchange_relativistic"]))
    entry("SHELL_CHARGE", real_line(settings["shell_charge"]))
    entry("SHELL_RADIUS", real_line(settings["shell_radius"]))
    entry("RADIAL_GRID", real_line(*settings["radial_grid"]))
    entry("MAX_ITERATION", int_line(settings["max_iteration"]))
    entry("CONVG_TOLERANCE", real_line(settings["convg_tolerance"]))
    entry("MIXING", real_line(*settings["mixing"]))
    entry("INITIAL_DENSITY_DECAY",
          real_line(settings["initial_density_decay"]))
    num_terms, min_alpha, max_alpha = settings["fit_settings"]
    entry("FIT_SETTINGS",
          f"{int(num_terms)} " + real_line(min_alpha, max_alpha))
    entry("NUM_ORBITALS", int_line(len(settings["orbitals"])))
    for n, l, electrons, kind in settings["orbitals"]:
        lines.append(f"{int(n)} {int(l)} {float(electrons)!r} "
                     f"{_word(kind)}\n")

    with open(os.path.join(run_directory, "atomRSCF.dat"), "w",
              encoding="ascii") as input_file:
        input_file.writelines(lines)


def run_atom(run_directory, **changes):
    """Write the input, start atomRSCF in the directory, and return
    the completed process.  The return code is NOT judged here: some
    tests expect the program to refuse."""
    write_atom_input(run_directory, **changes)
    program_path = _require_program(ATOM_RSCF_PROGRAM)
    return subprocess.run(
        [program_path], shell=False, cwd=run_directory,
        capture_output=True, text=True)


def run_atom_for_record(run_directory, **changes):
    """Run atomRSCF, require it to end well, and return its record."""
    completed = run_atom(run_directory, **changes)
    assert completed.returncode == 0, (
        f"atomRSCF ended with code {completed.returncode} in "
        f"{run_directory}:\n{completed.stdout}\n{completed.stderr}")
    with open(os.path.join(run_directory, "atomRSCF.toml"),
              "rb") as record_file:
        return tomllib.load(record_file)


def one_electron_settings(atomic_number, equation, occupied):
    """The settings of a run with one electron and a bare nucleus.

    The five orbitals of ONE_ELECTRON_ORBITALS are all asked for; the
    one electron is in `occupied`, an (n, l).  With no repulsion
    between the electrons the answers do not depend on where the
    electron is; the program solves the orbitals that hold none in its
    final pass.

    Every length of a one-electron atom is proportional to 1/Z, so the
    outer radius of the grid is too: 400/Z Bohr, at which the widest of
    the five orbitals (4f, which decays as exp(-Z r / 4)) has long
    died away.
    """
    orbitals = tuple(
        (n, l, 1.0 if (n, l) == occupied else 0.0, "valence")
        for (n, l) in ONE_ELECTRON_ORBITALS)
    return dict(
        atomic_number=float(atomic_number), equation=equation,
        bare_nucleus_test=1, orbitals=orbitals,
        radial_grid=(400.0 / atomic_number, 5.0, 50.0))


# ---------------------------------------------------------------------
# The solver (check 2 of DESIGN 28.14): one electron, bare nucleus.
# ---------------------------------------------------------------------

@pytest.mark.parametrize("atomic_number", ONE_ELECTRON_NUCLEI)
def test_one_electron_schroedinger(tmp_path, atomic_number):
    """The Schroedinger equation for one electron and a nucleus of
    charge Z has the energies -Z^2 / (2 n^2) and the mean radii
    [3 n^2 - l(l+1)] / (2 Z).  Each of the five orbitals holds the
    electron in a run of its own, and is judged in that run."""
    for (n, l) in ONE_ELECTRON_ORBITALS:
        run_directory = tmp_path / f"n{n}l{l}"
        run_directory.mkdir()
        record = run_atom_for_record(
            str(run_directory),
            **one_electron_settings(atomic_number, "schroedinger", (n, l)))
        (solved,) = [orbital for orbital in record["orbital"]
                     if (orbital["n"], orbital["l"]) == (n, l)]
        assert solved["bound"]
        assert not solved["cut_by_grid"]
        assert solved["energy"] == pytest.approx(
            -atomic_number ** 2 / (2.0 * n * n),
            rel=SCHROEDINGER_ENERGY_TOLERANCE)
        assert solved["mean_radius"] == pytest.approx(
            (3.0 * n * n - l * (l + 1)) / (2.0 * atomic_number),
            rel=MEAN_RADIUS_TOLERANCE)
        # The name of an orbital fixes its number of zero crossings.
        assert solved["num_nodes"] == n - l - 1
        assert solved["small_weight"] == 0.0


@pytest.mark.parametrize("atomic_number", ONE_ELECTRON_NUCLEI)
def test_one_electron_dirac(tmp_path, atomic_number):
    """The Dirac equation for one electron and a point nucleus has
    energies known in closed form (exact_dirac_energy).  Every (n, l,
    j) that the five orbitals give, eight in all, is compared."""
    judged = 0
    for (n, l) in ONE_ELECTRON_ORBITALS:
        run_directory = tmp_path / f"n{n}l{l}"
        run_directory.mkdir()
        record = run_atom_for_record(
            str(run_directory),
            **one_electron_settings(atomic_number, "dirac", (n, l)))
        for solved in record["orbital"]:
            if (solved["n"], solved["l"]) != (n, l):
                continue
            assert solved["bound"]
            exact = exact_dirac_energy(
                atomic_number, record["physics"]["light_speed"],
                solved["n"], solved["kappa"])
            assert solved["energy"] == pytest.approx(
                exact, rel=DIRAC_ENERGY_TOLERANCE)
            assert solved["num_nodes"] == n - l - 1
            # A Dirac orbital has some of its probability in the small
            #   component, and more of it the heavier the nucleus.
            assert 0.0 < solved["small_weight"] < 0.5
            judged += 1
    assert judged == 8


@pytest.mark.parametrize("atomic_number", ONE_ELECTRON_NUCLEI)
def test_scalar_equals_dirac_for_s(tmp_path, atomic_number):
    """An s orbital has no orbital angular momentum for the spin to
    couple to, so the scalar-relativistic equation, which leaves that
    coupling out, loses nothing: its 1s and 2s must have the energies
    of the Dirac equation.  (The two equations are in fact identical
    for l = 0.)  A slip in either set of coefficients fails here."""
    energies = {}
    for equation in ("scalar", "dirac"):
        run_directory = tmp_path / equation
        run_directory.mkdir()
        record = run_atom_for_record(
            str(run_directory),
            **one_electron_settings(atomic_number, equation, (1, 0)))
        energies[equation] = {
            orbital["n"]: orbital["energy"]
            for orbital in record["orbital"] if orbital["l"] == 0}
    for n in (1, 2):
        assert energies["scalar"][n] == pytest.approx(
            energies["dirac"][n], rel=SCALAR_DIRAC_TOLERANCE)


# The nuclei and the orbitals of the comparison of the scalar equation
#   with basisContract, and the agreement required, as a fraction of the
#   energy.  The list of Gaussians is good to about 1e-7 of the energy
#   here (measured 2026-12-24: 1.1e-7 at worst, the 4f of Z = 26 and
#   the 2p of Z = 92).
SCALAR_BASIS_NUCLEI = (26, 92)
SCALAR_BASIS_ORBITALS = ((2, 1), (3, 2), (4, 3))
SCALAR_BASIS_TOLERANCE = 1.0e-6


@pytest.mark.parametrize("atomic_number", SCALAR_BASIS_NUCLEI)
def test_scalar_matches_basis_contract_on_a_bare_nucleus(
        tmp_path, atomic_number):
    """Test 19.  "scalar" must be ONE equation in both programs of the
    chain.  For an s orbital it is the Dirac equation and the tests
    above cover it.  For p, d and f orbitals atomRSCF solves four
    first-order equations on the grid and basisContract a matrix
    problem in Gaussians; the two were derived separately and share no
    code, and no formula gives their energies.  So they are compared
    with each other, where nothing else can differ: one electron and
    a bare point nucleus.

    The orbitals are the lowest of each l.  At Z = 92 the equation of
    Koelling and Harmon, which atomRSCF solved under this name before,
    gives a 2p energy 6.6 Hartree away."""
    atom_directory = tmp_path / "atom"
    atom_directory.mkdir()
    atom_record = run_atom_for_record(
        str(atom_directory),
        **one_electron_settings(atomic_number, "scalar", (1, 0)))
    on_the_grid = {(orbital["n"], orbital["l"]): orbital
                   for orbital in atom_record["orbital"]}

    # basisContract with no fitted potential and no cut-off on the
    #   attraction of the nucleus, so that V is exactly -Z/r.  One
    #   orbital is asked for from each of s, p, d and f.
    contract_directory = tmp_path / "contract"
    contract_directory.mkdir()
    with open(contract_directory / "gauss.fit", "w",
              encoding="ascii") as fit_file:
        fit_file.write("0\n")
    _write_basis_contract_input(
        str(contract_directory), element_name="xx", equation="scalar",
        light_speed_factor=1, core_counts=[0, 0, 0, 0],
        vale_counts=[[1, 1, 1, 1], [0, 0, 0, 0], [0, 0, 0, 0]],
        num_gaussians=HYDROGENIC_NUM_GAUSSIANS,
        min_alpha=HYDROGENIC_MIN_ALPHA, max_alpha=HYDROGENIC_MAX_ALPHA,
        atomic_number=atomic_number, nuclear_alpha=0.0,
        gaussian_lists=[[1] * HYDROGENIC_NUM_GAUSSIANS] * 4)
    completed = subprocess.run(
        [_require_program(BASIS_CONTRACT_PROGRAM)], shell=False,
        cwd=str(contract_directory), capture_output=True, text=True)
    assert completed.returncode == 0, completed.stdout + completed.stderr
    in_the_basis = {
        (solution["n"], solution["l"]): solution
        for solution in read_contract_record(
            str(contract_directory))["solution"]}

    for orbital_key in SCALAR_BASIS_ORBITALS:
        grid_orbital = on_the_grid[orbital_key]
        assert grid_orbital["bound"]
        # The lowest orbital of each l: no zero crossing.
        assert grid_orbital["num_nodes"] == 0
        assert grid_orbital["energy"] == pytest.approx(
            in_the_basis[orbital_key]["energy"],
            rel=SCALAR_BASIS_TOLERANCE), orbital_key
        # The share of the orbital in its small part is the same
        #   quantity in both records.
        assert grid_orbital["small_weight"] == pytest.approx(
            in_the_basis[orbital_key]["small_weight"],
            rel=1.0e-4), orbital_key


def test_measures(tmp_path):
    """The measures of reach, on the one orbital for which every one
    of them is known: hydrogen 1s, whose probability per Bohr is
    4 r^2 exp(-2r).  Its peak is at r = 1 and its mean radius is 3/2.
    The share of it inside the radius r is
    1 - exp(-2r) (1 + 2r + 2r^2), and the radius at which that is one
    half is found here by halving an interval."""
    record = run_atom_for_record(
        str(tmp_path), **one_electron_settings(1, "schroedinger", (1, 0)))
    (solved,) = [orbital for orbital in record["orbital"]
                 if (orbital["n"], orbital["l"]) == (1, 0)]

    def share_inside(radius):
        return 1.0 - math.exp(-2.0 * radius) * (
            1.0 + 2.0 * radius + 2.0 * radius ** 2)

    low, high = 0.0, 10.0
    for _ in range(100):
        middle = 0.5 * (low + high)
        if share_inside(middle) < 0.5:
            low = middle
        else:
            high = middle
    exact_radius_50 = 0.5 * (low + high)
    assert exact_radius_50 == pytest.approx(1.3370, abs=1.0e-4)

    assert solved["peak_radius"] == pytest.approx(1.0, abs=1.0e-4)
    assert solved["mean_radius"] == pytest.approx(
        1.5, rel=MEAN_RADIUS_TOLERANCE)
    assert solved["radius_50"] == pytest.approx(exact_radius_50, abs=1.0e-3)
    # The root of the average of r^2, which is 3 for this orbital.
    assert solved["rms_radius"] == pytest.approx(
        math.sqrt(3.0), rel=MEAN_RADIUS_TOLERANCE)
    assert solved["num_nodes"] == 0
    assert solved["node_radii"] == []
    # A test run says so and writes no potential.
    assert record["physics"]["bare_nucleus_test"] == 1
    assert record["fit"]["potential_written"] is False
    assert not os.path.exists(os.path.join(tmp_path, "numericalPot.dat"))


# ---------------------------------------------------------------------
# The refusals (check 8 of DESIGN 28.14).
# ---------------------------------------------------------------------

## Each entry changes one thing in a good input and names the label
##   that the program's message must hold.  The good input is one
##   electron in hydrogen 1s with the scalar-relativistic equation and
##   a bare nucleus, so that a refusal that failed to happen would cost
##   a fraction of a second and not a self-consistent run.
REFUSALS = [
    ("ATOMIC_NUMBER", dict(atomic_number=0.0)),
    ("EQUATION", dict(equation="dirac_high_j")),
    ("NUCLEUS_MODEL", dict(nucleus_model="finite")),
    ("NUCLEAR_ALPHA", dict(nuclear_alpha=-1.0)),
    ("LIGHT_SPEED_FACTOR", dict(light_speed_factor=0.0)),
    ("BARE_NUCLEUS_TEST", dict(bare_nucleus_test=2)),
    ("FUNCTIONAL", dict(functional="pbe")),
    ("EXCHANGE_RELATIVISTIC", dict(exchange_relativistic=2)),
    ("EXCHANGE_RELATIVISTIC",
     dict(exchange_relativistic=1, equation="schroedinger")),
    ("SHELL_RADIUS", dict(shell_charge=1.0, shell_radius=0.0)),
    ("RADIAL_GRID", dict(radial_grid=(0.0, 5.0, 50.0))),
    ("RADIAL_GRID", dict(radial_grid=(80.0, 5.0, 0.0))),
    # A grid too small to hold an orbital: fewer than 50 points.
    ("RADIAL_GRID", dict(radial_grid=(80.0, 5.0, 2.0))),
    ("MAX_ITERATION", dict(max_iteration=0)),
    ("CONVG_TOLERANCE", dict(convg_tolerance=0.0)),
    ("MIXING", dict(mixing=(0.4, 0.5, 0.0))),
    ("MIXING", dict(mixing=(0.4, 0.5, 0.6))),
    ("MIXING", dict(mixing=(1.5, 0.5, 0.05))),
    ("MIXING", dict(mixing=(0.4, 1.0, 0.05))),
    ("INITIAL_DENSITY_DECAY", dict(initial_density_decay=0.0)),
    ("FIT_SETTINGS", dict(fit_settings=(1, 0.12, 1.0e7))),
    ("FIT_SETTINGS", dict(fit_settings=(30, 0.12, 0.12))),
    ("NUM_ORBITALS", dict(orbitals=())),
    ("NUM_ORBITALS", dict(orbitals=((0, 0, 1.0, "core"),))),
    ("NUM_ORBITALS", dict(orbitals=((2, 2, 1.0, "core"),))),
    # l = 4, a g orbital, which nothing later in the chain holds.
    ("NUM_ORBITALS", dict(orbitals=((5, 4, 1.0, "core"),))),
    ("NUM_ORBITALS", dict(orbitals=((1, 0, 2.5, "core"),))),
    ("NUM_ORBITALS", dict(orbitals=((1, 0, -1.0, "core"),))),
    ("NUM_ORBITALS", dict(orbitals=((1, 0, 1.0, "inner"),))),
    ("NUM_ORBITALS", dict(orbitals=((1, 0, 1.0, "core"),
                                    (1, 0, 0.0, "core")))),
    ("NUM_ORBITALS", dict(orbitals=((1, 0, 0.0, "core"),))),
    # Z greater than the speed of light, which a small factor asks for.
    ("LIGHT_SPEED_FACTOR", dict(atomic_number=92.0,
                                light_speed_factor=0.5)),
]


@pytest.mark.parametrize(
    "label, changes", REFUSALS,
    ids=[f"{index:02d}-{label}"
         for index, (label, _) in enumerate(REFUSALS)])
def test_bad_input_is_refused(tmp_path, label, changes):
    """Every value the program must not accept stops it with a return
    code that is not zero and a message, in the log, that names the
    label at fault; and nothing but the log is written."""
    settings = dict(equation="scalar", bare_nucleus_test=1)
    settings.update(changes)
    completed = run_atom(str(tmp_path), **settings)
    assert completed.returncode != 0
    with open(os.path.join(tmp_path, "atomRSCF.out"),
              encoding="ascii") as log_file:
        log_text = log_file.read()
    assert "atomRSCF STOPPED" in log_text
    assert label in log_text.split("atomRSCF STOPPED")[-1]
    for file_name in ("atomRSCF.toml", "numericalPot.dat",
                      "numericalRho.dat", "numericalOrbitals.dat"):
        assert not os.path.exists(os.path.join(tmp_path, file_name))


def test_good_input_of_the_refusals_runs(tmp_path):
    """The input that the refusals each change one thing in is itself
    accepted.  Without this, a mistake in that input would make every
    refusal pass for the wrong reason."""
    record = run_atom_for_record(
        str(tmp_path), equation="scalar", bare_nucleus_test=1)
    assert record["convergence"]["converged"] is True
    assert record["orbital"][0]["bound"]


# ---------------------------------------------------------------------
# The self-consistent atom: silicon.
# ---------------------------------------------------------------------

# Silicon as the basis database states it: 1s, 2s and 2p full and
#   counted as core; two electrons in 3s and two in 3p.
SILICON_ORBITALS = (
    (1, 0, 2.0, "core"), (2, 0, 2.0, "core"), (2, 1, 6.0, "core"),
    (3, 0, 2.0, "valence"), (3, 1, 2.0, "valence"))

# The settings of $IMAGO_DATA/atomicBDB/si/atomSCF.dat, which the
#   shipped silicon results were made with: the grid, the tolerance and
#   the mixing are the defaults above, and the functional is Wigner's.
SILICON_SETTINGS = dict(
    element_name="si", atomic_number=14.0, functional=WIGNER,
    orbitals=SILICON_ORBITALS)

## Agreement required with the shipped results of atomSCF.  PSEUDOCODE
##   54.14 first set 1e-6 Hartree for both.  The first run missed it,
##   and the reason was found to be the reference, not the program
##   (jobs/claude/atom_rscf/si_first, 2026-12-24): with the fineness of
##   the grid doubled, atomRSCF's energies move by at most 6e-8 Hartree
##   and atomSCF's by 4.8e-6, toward atomRSCF's.  Measured against the
##   shipped files: energies within 4.6e-6, potentials within 1.2e-5.
ATOMSCF_ENERGY_TOLERANCE = 1.0e-5
ATOMSCF_POTENTIAL_TOLERANCE = 2.0e-5

# The density below which the shared functional module returns zero
#   (smallThresh of src/constants.f90), in electrons per cubic Bohr.
FUNCTIONAL_DENSITY_CUT = 1.0e-8

# The factors by which the speed of light is multiplied in the test of
#   the slow-electron limit, and the range in which each doubling must
#   divide the relativistic shift of an energy (exactly 4 in the limit).
LIGHT_SPEED_FACTORS = (1, 2, 4, 8, 16)
QUARTERING_RANGE = (3.9, 4.1)


def _number_table(file_path, num_columns):
    """The lines of a file that hold exactly the given number of
    numbers, as an array.  The potential file has a head of labels and
    single values before its table; this passes over it."""
    rows = []
    with open(file_path, encoding="ascii") as table_file:
        for line in table_file:
            fields = line.split()
            if len(fields) != num_columns:
                continue
            try:
                rows.append([float(field) for field in fields])
            except ValueError:
                continue
    return np.array(rows)


def _shipped_silicon_directory():
    """The directory of the shipped silicon results, or skip."""
    data_directory = os.environ.get("IMAGO_DATA")
    if not data_directory:
        pytest.skip("IMAGO_DATA is not set; the shipped silicon results "
                    "cannot be found.")
    silicon_directory = os.path.join(data_directory, "atomicBDB", "si")
    for file_name in ("atomSCF.out", "numericalPot.dat"):
        if not os.path.isfile(os.path.join(silicon_directory, file_name)):
            pytest.skip(f"{file_name} is not in {silicon_directory}; "
                        "unpack the basis database to run this test.")
    return silicon_directory


def _atomscf_energies(log_path):
    """The orbital energies that atomSCF printed, in Hartree, by
    orbital name ("1s", "2p").  They are in the table of its log whose
    lines begin with the name of an orbital:

        1s   0.0    2.0000     -65.14757395      91.49018411   ...

    (name, spin, electrons, energy, kinetic and potential energy)."""
    energies = {}
    with open(log_path, encoding="ascii") as log_file:
        for line in log_file:
            fields = line.split()
            if (len(fields) == 6 and len(fields[0]) == 2
                    and fields[0][0].isdigit() and fields[0][1] in "spdf"):
                energies[fields[0]] = float(fields[3])
    return energies


@pytest.fixture(scope="module")
def silicon_runs(tmp_path_factory):
    """Silicon, self-consistent, once with each equation.  Returns,
    for each equation, the directory of the run and its record."""
    runs = {}
    for equation in ("schroedinger", "scalar", "dirac"):
        run_directory = str(tmp_path_factory.mktemp(f"si_{equation}"))
        record = run_atom_for_record(
            run_directory, equation=equation, **SILICON_SETTINGS)
        runs[equation] = (run_directory, record)
    return runs


def _energies_by_orbital(record):
    """The energies of a record, by (n, l, twice j)."""
    return {(orbital["n"], orbital["l"], orbital["two_j"]):
            orbital["energy"] for orbital in record["orbital"]}


def test_against_atomscf(silicon_runs):
    """Check 1.  Silicon with the Schroedinger equation against the
    shipped results of atomSCF: the same grid, the same orbital
    energies and the same potential, as far as atomSCF's accuracy
    goes (see the head of this file)."""
    silicon_directory = _shipped_silicon_directory()
    run_directory, record = silicon_runs["schroedinger"]

    # The orbital energies.
    shipped_energies = _atomscf_energies(
        os.path.join(silicon_directory, "atomSCF.out"))
    assert len(shipped_energies) == 5
    for orbital in record["orbital"]:
        name = f"{orbital['n']}{'spdf'[orbital['l']]}"
        assert orbital["energy"] == pytest.approx(
            shipped_energies[name], abs=ATOMSCF_ENERGY_TOLERANCE)

    # The potential file: the same number of lines and the same radii.
    potential = _number_table(
        os.path.join(run_directory, "numericalPot.dat"), 3)
    shipped = _number_table(
        os.path.join(silicon_directory, "numericalPot.dat"), 3)
    assert potential.shape == shipped.shape
    assert potential[:, 0] == pytest.approx(shipped[:, 0], rel=1.0e-12)

    # The two potentials, where the functional is not cut off.  The
    #   density file holds the radial density n in its fourth column;
    #   the density per volume is n / (4 pi r^2).
    density = _number_table(
        os.path.join(run_directory, "numericalRho.dat"), 4)
    volume_density = density[:, 3] / (4.0 * math.pi * density[:, 0] ** 2)
    inside = volume_density >= FUNCTIONAL_DENSITY_CUT
    assert inside.sum() > 500
    for column in (1, 2):
        assert np.all(np.abs(potential[inside, column]
                             - shipped[inside, column])
                      < ATOMSCF_POTENTIAL_TOLERANCE)

    # Outside, atomRSCF's potential lacks the exchange-correlation part
    #   that the cut removes.  At the cut that part is about -0.0038
    #   Hartree, and it shrinks outward; so the shipped potential is
    #   the lower of the two, by no more than that.
    difference = potential[~inside, 2] - shipped[~inside, 2]
    assert np.all(difference > -1.0e-7)
    assert np.all(difference < 0.005)
    assert difference.max() > 0.003


def test_charge_is_conserved(silicon_runs):
    """The integral of the density must be the number of electrons.
    The program reports the difference and never corrects it; a
    difference beyond rounding means an orbital is not normalized or
    the electrons were wrongly divided."""
    for equation in silicon_runs:
        record = silicon_runs[equation][1]
        assert record["convergence"]["converged"] is True
        assert abs(record["convergence"]["charge_difference"]) < 1.0e-8
        assert record["density"]["all"]["charge"] == pytest.approx(
            14.0, abs=1.0e-8)
        assert record["density"]["core"]["charge"] == pytest.approx(
            10.0, abs=1.0e-8)
        assert record["density"]["valence"]["charge"] == pytest.approx(
            4.0, abs=1.0e-8)


def test_dirac_division_of_electrons(silicon_runs):
    """With the Dirac equation the six 2p electrons go two to
    j = 1/2 and four to j = 3/2, and the j = 1/2 orbital, which lies
    closer to the nucleus, has the lower energy.

    The second half is a check of the scalar-relativistic probability.
    The share of an orbital outside P^2 (its "small weight") must, for
    the scalar 2p, lie between those of the two Dirac 2p orbitals it
    averages.  It does not if the term of the probability that comes
    with the angular momentum is left out."""
    dirac_record = silicon_runs["dirac"][1]
    partners = {orbital["two_j"]: orbital
                for orbital in dirac_record["orbital"]
                if (orbital["n"], orbital["l"]) == (2, 1)}
    assert sorted(partners) == [1, 3]
    assert partners[1]["electrons"] == pytest.approx(2.0, abs=1.0e-12)
    assert partners[3]["electrons"] == pytest.approx(4.0, abs=1.0e-12)
    assert partners[1]["kappa"] == 1
    assert partners[3]["kappa"] == -2
    assert partners[1]["energy"] < partners[3]["energy"]

    # 3p holds two electrons: two thirds of one and four thirds.
    outer = {orbital["two_j"]: orbital["electrons"]
             for orbital in dirac_record["orbital"]
             if (orbital["n"], orbital["l"]) == (3, 1)}
    assert outer[1] == pytest.approx(2.0 / 3.0, abs=1.0e-12)
    assert outer[3] == pytest.approx(4.0 / 3.0, abs=1.0e-12)

    scalar_record = silicon_runs["scalar"][1]
    (scalar_2p,) = [orbital for orbital in scalar_record["orbital"]
                    if (orbital["n"], orbital["l"]) == (2, 1)]
    low, high = sorted((partners[1]["small_weight"],
                        partners[3]["small_weight"]))
    assert low < scalar_2p["small_weight"] < high


def test_scalar_energy_lies_between_the_dirac_partners(silicon_runs):
    """The scalar-relativistic equation averages over the direction of
    the spin, so the energy of its 2p and of its 3p must lie between
    the energies of the two Dirac orbitals of the same n and l."""
    dirac_energies = _energies_by_orbital(silicon_runs["dirac"][1])
    scalar_energies = _energies_by_orbital(silicon_runs["scalar"][1])
    for n in (2, 3):
        low, high = sorted((dirac_energies[(n, 1, 1)],
                            dirac_energies[(n, 1, 3)]))
        assert low < scalar_energies[(n, 1, 0)] < high


@pytest.mark.parametrize("equation", ("scalar", "dirac"))
def test_slow_light_limit(tmp_path, silicon_runs, equation):
    """Check 3.  Relativity is the statement that the speed of light c
    is finite; with c infinite both relativistic equations are the
    Schroedinger equation.  The first correction to an energy is
    proportional to 1/c^2, so every doubling of c must divide the
    difference from the Schroedinger energy by four, the more exactly
    the larger c is.  The whole atom is made self-consistent at each
    c, so this is a test of the equations, the density and the cycle
    together.  LIGHT_SPEED_FACTOR exists for it."""
    reference = {key[:2]: energy for key, energy in
                 _energies_by_orbital(silicon_runs["schroedinger"][1])
                 .items()}
    shifts = []
    for factor in LIGHT_SPEED_FACTORS:
        if factor == 1:
            record = silicon_runs[equation][1]
        else:
            run_directory = tmp_path / f"factor{factor}"
            run_directory.mkdir()
            record = run_atom_for_record(
                str(run_directory), equation=equation,
                light_speed_factor=float(factor), **SILICON_SETTINGS)
        shifts.append(np.array(
            [orbital["energy"] - reference[(orbital["n"], orbital["l"])]
             for orbital in record["orbital"]]))
    low, high = QUARTERING_RANGE
    for step in range(1, len(shifts)):
        ratios = shifts[step - 1] / shifts[step]
        assert np.all(ratios > low), (LIGHT_SPEED_FACTORS[step], ratios)
        assert np.all(ratios < high), (LIGHT_SPEED_FACTORS[step], ratios)


# ---------------------------------------------------------------------
# Runs that must end without a potential.
# ---------------------------------------------------------------------

RESULT_FILES = ("numericalPot.dat", "numericalRho.dat",
                "numericalOrbitals.dat")


def test_unbound_orbital_stops(tmp_path):
    """Hydrogen with a second electron in 2s.  The local-density
    approximation does not hold that electron: no 2s orbital lies
    below zero energy.  The program must say so, naming the orbital,
    and stop; it must not invent an energy and carry on (which is what
    the older program does)."""
    completed = run_atom(
        str(tmp_path), element_name="h", atomic_number=1.0,
        orbitals=((1, 0, 1.0, "valence"), (2, 0, 1.0, "valence")))
    assert completed.returncode != 0
    with open(os.path.join(tmp_path, "atomRSCF.out"),
              encoding="ascii") as log_file:
        message = log_file.read().split("atomRSCF STOPPED")[-1]
    assert "2s" in message
    assert "not bound" in message
    for file_name in RESULT_FILES:
        assert not os.path.exists(os.path.join(tmp_path, file_name))


def test_not_converged_writes_no_potential(tmp_path):
    """Two cycles are not enough for silicon.  The run must end with a
    return code that is not zero and a record that says it did not
    converge, and must write nothing that could be taken for a
    result."""
    completed = run_atom(
        str(tmp_path), max_iteration=2, **SILICON_SETTINGS)
    assert completed.returncode != 0
    with open(os.path.join(tmp_path, "atomRSCF.toml"),
              "rb") as record_file:
        record = tomllib.load(record_file)
    assert record["convergence"]["converged"] is False
    assert record["convergence"]["iterations"] == 2
    assert record["fit"]["potential_written"] is False
    assert "energy" not in record
    for file_name in RESULT_FILES:
        assert not os.path.exists(os.path.join(tmp_path, file_name))


def test_no_overwrite(tmp_path):
    """A second run in a directory that holds the results of a first
    must change nothing and must end with a return code that is not
    zero."""
    run_atom_for_record(
        str(tmp_path), **one_electron_settings(1, "schroedinger", (1, 0)))

    def contents():
        found = {}
        for file_name in sorted(os.listdir(tmp_path)):
            with open(os.path.join(tmp_path, file_name), "rb") as one_file:
                found[file_name] = one_file.read()
        return found

    before = contents()
    program_path = _require_program(ATOM_RSCF_PROGRAM)
    completed = subprocess.run(
        [program_path], shell=False, cwd=str(tmp_path),
        capture_output=True, text=True)
    assert completed.returncode != 0
    assert contents() == before


def test_test_modes_write_no_potential(tmp_path, silicon_runs):
    """A run with a changed speed of light, or with no repulsion
    between the electrons, is a test and not an atom: it writes its
    record, which says so on its first line, and no potential file.
    An ordinary run writes the potential."""
    for name, changes in (
            ("light", dict(equation="scalar", light_speed_factor=2.0)),
            ("bare", dict(bare_nucleus_test=1))):
        run_directory = tmp_path / name
        run_directory.mkdir()
        settings = dict(SILICON_SETTINGS)
        settings.update(changes)
        record = run_atom_for_record(str(run_directory), **settings)
        assert record["convergence"]["converged"] is True
        assert record["fit"]["potential_written"] is False
        assert not os.path.exists(
            os.path.join(run_directory, "numericalPot.dat"))
        with open(os.path.join(run_directory, "atomRSCF.toml"),
                  encoding="ascii") as record_file:
            assert record_file.readline().startswith("# NOTE:")

    run_directory, record = silicon_runs["schroedinger"]
    assert record["fit"]["potential_written"] is True
    assert os.path.exists(os.path.join(run_directory, "numericalPot.dat"))
    with open(os.path.join(run_directory, "atomRSCF.toml"),
              encoding="ascii") as record_file:
        assert not record_file.readline().startswith("# NOTE:")


# ---------------------------------------------------------------------
# The published tables (check 5 of DESIGN 28.14), and the reference
#   equation that exists to be compared with them.
# ---------------------------------------------------------------------

## The tables of S. Kotochigova, Z. H. Levine, E. L. Shirley, M. D.
##   Stiles and C. W. Clark, "Atomic Reference Data for Electronic
##   Structure Calculations", NIST Standard Reference Database 141;
##   Phys. Rev. A 55, 191 (1997).  Read 2026-12-24 from
##   www.nist.gov/pml/atomic-reference-data-electronic-structure-calculations
##   (the pages of silicon, Z = 14, and iron, Z = 26).  Hartree.
##
##   The tables give each atom three times, and each is one of our
##   equations with the functional of Vosko, Wilk and Nusair:
##
##     LDA      schroedinger
##     RLDA     dirac, with the relativistic correction to exchange
##     ScRLDA   koelling_harmon, with that correction, and with the
##              density made from the large part of each orbital alone
##
##   "total" is the total energy.  An orbital is keyed by (n, l,
##   twice j) as a record of atomRSCF lists it; twice j is 0 where
##   the equation does not divide an orbital by j.
NIST_TABLES = {
    ("si", "schroedinger"): {
        "total": -288.198397,
        (1, 0, 0): -65.184426, (2, 0, 0): -5.075056,
        (2, 1, 0): -3.514938, (3, 0, 0): -0.398139,
        (3, 1, 0): -0.153293},
    ("si", "dirac"): {
        "total": -288.696925,
        (1, 0, 1): -65.257513, (2, 0, 1): -5.093273,
        (2, 1, 1): -3.528149, (2, 1, 3): -3.504432,
        (3, 0, 1): -0.399512,
        (3, 1, 1): -0.153803, (3, 1, 3): -0.152602},
    ("si", "koelling_harmon"): {
        "total": -288.696551,
        (1, 0, 0): -65.262441, (2, 0, 0): -5.093723,
        (2, 1, 0): -3.512816, (3, 0, 0): -0.399527,
        (3, 1, 0): -0.153009},
    ("fe", "schroedinger"): {
        "total": -1261.093056,
        (1, 0, 0): -254.225505, (2, 0, 0): -29.564860,
        (2, 1, 0): -25.551766, (3, 0, 0): -3.360621,
        (3, 1, 0): -2.187523, (3, 2, 0): -0.295049,
        (4, 0, 0): -0.197978},
    ("fe", "dirac"): {
        "total": -1269.229080,
        (1, 0, 1): -255.897914, (2, 0, 1): -29.990901,
        (2, 1, 1): -25.920510, (2, 1, 3): -25.464756,
        (3, 0, 1): -3.428882,
        (3, 1, 1): -2.238116, (3, 1, 3): -2.181222,
        (3, 2, 3): -0.289195, (3, 2, 5): -0.283569,
        (4, 0, 1): -0.201119},
    ("fe", "koelling_harmon"): {
        "total": -1269.203563,
        (1, 0, 0): -255.954644, (2, 0, 0): -29.999533,
        (2, 1, 0): -25.623699, (3, 0, 0): -3.429663,
        (3, 1, 0): -2.200495, (3, 2, 0): -0.285808,
        (4, 0, 0): -0.201138},
}

# The atoms of the tables: the name, the charge of the nucleus and the
#   orbitals.  Silicon is the atom of the tests above.  Iron is the
#   ground configuration of the tables, six electrons in 3d and two
#   in 4s.
NIST_ATOMS = {
    "si": (14.0, SILICON_ORBITALS),
    "fe": (26.0, (
        (1, 0, 2.0, "core"), (2, 0, 2.0, "core"), (2, 1, 6.0, "core"),
        (3, 0, 2.0, "core"), (3, 1, 6.0, "core"),
        (4, 0, 2.0, "valence"), (3, 2, 6.0, "valence"))),
}

## The tables are given to 1e-6 Hartree.  With the fineness of the
##   grid doubled from the shipped value (B = 100) the largest
##   difference measured by hand was 1.1e-6
##   (jobs/claude/atom_rscf/step6, 2026-12-24).
NIST_TOLERANCE = 5.0e-6
NIST_GRID = (80.0, 5.0, 100.0)


@pytest.fixture(scope="module")
def nist_runs(tmp_path_factory):
    """Silicon and iron as the tables define them, once with each of
    the three equations the tables hold.  Returns, for each (atom,
    equation), the directory of the run and its record."""
    runs = {}
    for atom_name, equation in NIST_TABLES:
        atomic_number, orbitals = NIST_ATOMS[atom_name]
        run_directory = str(
            tmp_path_factory.mktemp(f"nist_{atom_name}_{equation}"))
        record = run_atom_for_record(
            run_directory, element_name=atom_name,
            atomic_number=atomic_number, orbitals=orbitals,
            equation=equation, functional=VOSKO_WILK_NUSAIR,
            exchange_relativistic=(
                0 if equation == "schroedinger" else 1),
            radial_grid=NIST_GRID)
        runs[(atom_name, equation)] = (run_directory, record)
    return runs


@pytest.mark.parametrize(
    "atom_name, equation", sorted(NIST_TABLES),
    ids=[f"{atom_name}-{equation}"
         for atom_name, equation in sorted(NIST_TABLES)])
def test_against_nist(nist_runs, atom_name, equation):
    """Test 20.  The total energy and every orbital energy of silicon
    and of iron against the published tables, for the three equations
    the tables hold.  It is the one test of the self-consistent atom
    against numbers from outside this project, and for the reference
    equation it is the reason the equation is offered at all."""
    _, record = nist_runs[(atom_name, equation)]
    table = NIST_TABLES[(atom_name, equation)]
    assert record["convergence"]["converged"] is True
    assert record["energy"]["total"] == pytest.approx(
        table["total"], abs=NIST_TOLERANCE)
    energies = _energies_by_orbital(record)
    assert set(energies) == set(table) - {"total"}
    for orbital_key, energy in energies.items():
        assert energy == pytest.approx(
            table[orbital_key], abs=NIST_TOLERANCE), orbital_key


def test_reference_equation_writes_no_potential(
        tmp_path, nist_runs, silicon_input):
    """Test 21.  koelling_harmon is solved to be compared with the
    tables and for nothing else.  Its run writes no potential file
    (a potential file is the start of a basis), and its record says
    on the first line and in two entries that it is a reference.
    basisContract, the next program of the chain, refuses the name:
    it solves "scalar", and a basis is made with that."""
    run_directory, record = nist_runs[("si", "koelling_harmon")]
    assert record["physics"]["equation"] == "koelling_harmon"
    assert record["physics"]["reference_only"] is True
    assert record["physics"]["reference_equation"] is True
    assert record["fit"]["potential_written"] is False
    assert not os.path.exists(
        os.path.join(run_directory, "numericalPot.dat"))
    with open(os.path.join(run_directory, "atomRSCF.toml"),
              encoding="ascii") as record_file:
        assert record_file.readline().startswith("# NOTE:")

    # The other equations of the same atom are marked as reference
    #   runs because of their functional, and NOT because of their
    #   equation.
    for equation in ("schroedinger", "dirac"):
        other_record = nist_runs[("si", equation)][1]
        assert other_record["physics"]["reference_only"] is True
        assert other_record["physics"]["reference_equation"] is False

    # basisContract.  Its input is written with a name the writer
    #   accepts, and that one word is then replaced in the file, since
    #   the writer (rightly) will not write a name it does not know.
    #   The shipped fit of silicon is put beside it, so that the
    #   equation is the only thing the program can object to.
    element, silicon_directory = silicon_input
    shutil.copy(os.path.join(silicon_directory, "gauss.fit"), tmp_path)
    _write_basis_contract_input(
        str(tmp_path), equation="scalar", light_speed_factor=1,
        **element)
    input_path = os.path.join(tmp_path, "basisContract.dat")
    with open(input_path, encoding="ascii") as input_file:
        input_text = input_file.read()
    assert input_text.count("\nscalar\n") == 1
    with open(input_path, "w", encoding="ascii") as input_file:
        input_file.write(
            input_text.replace("\nscalar\n", "\nkoelling_harmon\n"))
    completed = subprocess.run(
        [_require_program(BASIS_CONTRACT_PROGRAM)], shell=False,
        cwd=str(tmp_path), capture_output=True, text=True)
    assert completed.returncode != 0
    assert "EQUATION" in completed.stderr


def test_scalar_density_is_the_large_part(silicon_runs):
    """Test 22.  The density of a scalar atom is made from the large
    part of each orbital alone (DESIGN 28.20), as the basis that
    basisContract makes from it will be.  So the record says; so the
    first function of every orbital in the orbitals file, squared,
    integrates to one electron; and the share of an orbital that is
    in its small part, which is reported and not counted, is small
    and positive."""
    run_directory, record = silicon_runs["scalar"]
    assert record["measures"]["probability"] == "large part alone"
    assert (silicon_runs["schroedinger"][1]["measures"]["probability"]
            == "large part alone")
    assert (silicon_runs["dirac"][1]["measures"]["probability"]
            == "large and small parts together")

    for orbital in record["orbital"]:
        assert 0.0 < orbital["small_weight"] < 1.0e-2

    # The zero crossings.  Those of the orbital proper are n - l - 1.
    #   A scalar orbital with l > 0 may change sign once more, far
    #   out, where it is below 2e-10 of its peak; that crossing is
    #   recorded apart and never counted with the others.  The other
    #   two equations have no such crossing.
    for orbital in record["orbital"]:
        assert orbital["num_nodes"] == orbital["n"] - orbital["l"] - 1
        assert orbital["num_tail_nodes"] in (0, 1)
        assert len(orbital["tail_node_radii"]) == orbital["num_tail_nodes"]
        if orbital["l"] == 0:
            assert orbital["num_tail_nodes"] == 0
    for equation in ("schroedinger", "dirac"):
        for orbital in silicon_runs[equation][1]["orbital"]:
            assert orbital["num_nodes"] == (
                orbital["n"] - orbital["l"] - 1)
            assert orbital["num_tail_nodes"] == 0

    # The orbitals file holds one block for each orbital, every block
    #   a line for each grid point: the radius, the large function and
    #   the second one.  Read as one table of three columns it is the
    #   blocks one after another, all of the same length.
    num_orbitals = len(record["orbital"])
    num_points = record["grid"]["num_points"]
    table = _number_table(
        os.path.join(run_directory, "numericalOrbitals.dat"), 3)
    assert table.shape == (num_orbitals * num_points, 3)
    blocks = table.reshape(num_orbitals, num_points, 3)

    # The integral over the radius, as an integral over the point
    #   number: point i is at r = a (exp((i - 1) / B) - 1) with
    #   a = exp(-A) / Z, so dr/di = (r + a) / B.  Simpson's rule needs
    #   an odd number of points; where the grid has an even number the
    #   last one is left out, far outside every orbital.
    radial_step = (
        (blocks[0, :, 0]
         + math.exp(-record["grid"]["inner_fineness"])
         / record["physics"]["atomic_number"])
        / record["grid"]["points_per_efold"])
    num_used = num_points if num_points % 2 == 1 else num_points - 1
    simpson = np.ones(num_used)
    simpson[1:-1:2] = 4.0
    simpson[2:-1:2] = 2.0
    simpson /= 3.0
    for index in range(num_orbitals):
        large_squared = blocks[index, :num_used, 1] ** 2
        norm = float(np.sum(
            simpson * large_squared * radial_step[:num_used]))
        assert norm == pytest.approx(1.0, abs=1.0e-8), index


# ---------------------------------------------------------------------
# The chain: atomRSCF, gaussFit, basisContract.
# ---------------------------------------------------------------------

## What the basis may differ from the grid by, in the silicon chain
##   with the scalar equation.  Each number is a measured value with
##   room above it (jobs/claude/atom_rscf/step6, 2026-12-24), and each
##   has a different cause:
##
##   core s (1s, 2s)   energy 2.5e-4 Hartree.  The cost of fitting the
##                     potential with 30 Gaussians; the same with
##                     every equation.
##   core, mean radius the cost of the fit and of the list.  The
##                     radius compared is that of the LARGE part of
##                     the orbital in both programs: atomRSCF's
##                     scalar measures are of the large part alone,
##                     and basisContract records that radius as
##                     mean_radius_large beside the radius of both
##                     parts together, which is 1.9e-4 smaller for
##                     the 2s (PSEUDOCODE 54.20.12 item 4).
##   core 2p           energy 2.7e-7 Hartree
##                     (jobs/claude/atom_rscf/step2).  The cost of
##                     the fit, as with the other two equations.  This
##                     is the number that shows the two programs solve
##                     one scalar equation: while atomRSCF solved the
##                     equation of Koelling and Harmon under the name
##                     it was 2.9e-5 here, and 2e-3 in iron (TODO
##                     R49).
##   valence (3s, 3p)  energy 4.6e-3 Hartree, mean radius 6.8% too
##                     small.  The Gaussian list: its smallest
##                     exponent, 0.12, cannot follow the tail of 3p.
##                     The same with every equation.
CHAIN_CORE_S_ENERGY = 1.0e-3
CHAIN_CORE_S_RADIUS = 1.0e-4
CHAIN_CORE_P_ENERGY = 1.0e-5
CHAIN_VALENCE_ENERGY = 1.0e-2
CHAIN_VALENCE_RADIUS = 0.10


def test_basis_contract_in_the_same_potential(
        tmp_path, silicon_runs, silicon_input):
    """Check 4.  The three programs of the chain, in order, on silicon
    with the scalar equation: atomRSCF makes the potential on the
    grid; gaussFit fits it with Gaussians; basisContract solves the
    same equation in the fit with the shipped list of Gaussians.  The
    orbitals that come out must be the ones atomRSCF found, as far as
    the fit and the list allow.  It is the test that the programs
    mean the same atom."""
    element, _ = silicon_input
    atom_directory, atom_record = silicon_runs["scalar"]

    # gaussFit reads the potential file from its standard input and
    #   writes gauss.fit where it runs.
    fit_directory = tmp_path / "fit"
    fit_directory.mkdir()
    with open(os.path.join(atom_directory, "numericalPot.dat"),
              "rb") as potential_file:
        completed = subprocess.run(
            [_require_program(GAUSS_FIT_PROGRAM)], shell=False,
            cwd=str(fit_directory), stdin=potential_file,
            capture_output=True, text=True)
    assert completed.returncode == 0, completed.stderr

    contract_directory = tmp_path / "contract"
    contract_directory.mkdir()
    shutil.copy(fit_directory / "gauss.fit", contract_directory)
    _write_basis_contract_input(
        str(contract_directory), equation="scalar",
        light_speed_factor=1, **element)
    completed = subprocess.run(
        [_require_program(BASIS_CONTRACT_PROGRAM)], shell=False,
        cwd=str(contract_directory), capture_output=True, text=True)
    assert completed.returncode == 0, completed.stdout + completed.stderr
    contract_record = read_contract_record(str(contract_directory))

    in_the_basis = {(solution["n"], solution["l"]): solution
                    for solution in contract_record["solution"]}
    judged = 0
    for orbital in atom_record["orbital"]:
        solution = in_the_basis[(orbital["n"], orbital["l"])]
        energy_difference = solution["energy"] - orbital["energy"]
        # The mean radius of the LARGE part of the basis solution:
        #   atomRSCF's scalar measures are of the large part alone.
        radius_difference = (
            solution["mean_radius_large"] / orbital["mean_radius"] - 1.0)
        if orbital["kind"] == "valence":
            assert abs(energy_difference) < CHAIN_VALENCE_ENERGY
            assert -CHAIN_VALENCE_RADIUS < radius_difference < 0.0
        elif orbital["l"] == 0:
            assert abs(energy_difference) < CHAIN_CORE_S_ENERGY
            assert abs(radius_difference) < CHAIN_CORE_S_RADIUS
        else:
            assert abs(energy_difference) < CHAIN_CORE_P_ENERGY
            assert abs(radius_difference) < CHAIN_CORE_S_RADIUS
        judged += 1
    assert judged == 5
