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
grows with it.  So far it holds the tests of the exchange-correlation
functionals, tests 1 to 4 of PSEUDOCODE 54.14.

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
passed as standard input (ARCHITECTURE 13).  The programs are looked
for in $IMAGO_BIN, or in $IMAGO_DIR/bin when that is not set.  A test
whose program cannot be found is SKIPPED with a reason that says
which.
"""

import math
import os
import subprocess

import numpy as np
import pytest

pytestmark = pytest.mark.unit


# ---------------------------------------------------------------------
# The programs this module may start.
# ---------------------------------------------------------------------

ATOM_XC_TEST_PROGRAM = "atomXCTest"
XC_FUNCTIONAL_TEST_PROGRAM = "xcFunctionalTest"
ALLOWED_PROGRAMS = frozenset(
    [ATOM_XC_TEST_PROGRAM, XC_FUNCTIONAL_TEST_PROGRAM])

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
