## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

"""Tests for the module of exchange-correlation functionals,
O_XCFunctionals (DESIGN 29.9 checks 1 to 4 and 9, DESIGN 30.9 check
1, and DESIGN 38.10 checks 1, 3 and 4; PSEUDOCODE 53.6, 55.6 and
64.6).

The module holds four functionals: Ceperley-Alder and von Barth-Hedin,
each for any degree of spin polarization, and Wigner and
Hedin-Lundqvist, which are defined for equal spin populations only.

What is being tested
--------------------
In the local density approximation the exchange-correlation energy of
the electrons is built up point by point: at each point the electrons
are given the energy that a uniform electron gas of the same density
would have.  A functional is one published formula for that energy.
The module src/xcFunctionals.f90 holds the functionals, each as a
subroutine that takes

    rho    the density of all the electrons at a point
    s      the spin difference there (spin up less spin down)

and returns

    e_xc   the exchange-correlation energy for each electron
    v_up   the potential felt by a spin-up electron
    v_down the potential felt by a spin-down electron

all in Hartree atomic units.  The module also holds the relativistic
correction to exchange of MacDonald and Vosko, as a subroutine that
returns what the correction adds to the energy and to the potential.

The auxiliary program xcFunctionalTest reads densities from standard
input, calls the module, and prints what came back.  This file
supplies densities and judges the answers.

The two variables the tests are laid out in
-------------------------------------------
Functionals are written in terms of

    r_s  = (3 / (4 pi rho))^(1/3)   the radius of the sphere that
                                    holds one electron on average
    zeta = s / rho                  the spin fraction, -1 to 1

A small r_s is a high density.  The tests cover r_s from 0.01 (the
density near a heavy nucleus) to 100 (far out in the tail of an atom).

What each test can catch
------------------------
  * The potential must be the derivative of the energy.  This is
    tested by differentiating the program's own energies numerically,
    so it uses no second coding of any formula.  It catches a
    potential and an energy that do not belong together.
  * The Ceperley-Alder correlation has one formula for r_s below 1
    and another above.  The two must meet at r_s = 1.  This is the
    test that catches a wrong constant, or constants in mixed units:
    with the unpolarized constant -0.1423 used for the polarized gas,
    as the engine once had it, the step at r_s = 1 is 0.02 Hartree.
  * Reversing the sign of the spin difference must exchange the two
    potentials and leave the energy alone.
  * The formulas written a second time, here, must give the same
    numbers.  This catches a slip of the hand in either coding and
    nothing deeper: a formula that is wrong in the same way in both
    places passes.

What these tests do NOT establish is that the constants are those of
the published papers.  That comparison needs the papers in hand
(DESIGN 29.9 check 5) and no number here was taken from one.

The program is started the one way ARCHITECTURE 13 allows: a list
argument vector, shell=False written out, a program name that is a
constant of this module, and the data for the program written to a
file and passed as its standard input.  If the program has not been
built and installed, the tests are SKIPPED with a reason that says so.
"""

import math
import os
import subprocess

import numpy as np
import pytest

pytestmark = pytest.mark.unit


# The one program this module is allowed to start.
XC_TEST_PROGRAM = "xcFunctionalTest"

# The first words of input that the program accepts: the names of the
#   four functionals, as xc_code.dat writes them, and the word that
#   selects the correction to exchange.
CEPERLEY_ALDER = "ceperley-alder"
WIGNER = "wigner"
HEDIN_LUNDQVIST = "hedin-lundqvist"
VON_BARTH_HEDIN = "von-barth-hedin"
FUNCTIONAL_NAMES = (CEPERLEY_ALDER, WIGNER, HEDIN_LUNDQVIST,
                    VON_BARTH_HEDIN)
EXCHANGE_CORRECTION = "exchange-correction"

# The two functionals that are defined for equal spin populations only
#   (ARCHITECTURE 18.8): they take a spin difference like the others,
#   take no notice of it, and return one potential for both directions.
EQUAL_SPIN_ONLY = (WIGNER, HEDIN_LUNDQVIST)

# A word that is the name of no functional, for the test of refusal.
NO_SUCH_FUNCTIONAL = "no-such-functional"

# The speed of light in Hartree atomic units: 1 / (fine-structure
#   constant), with the constant as src/constants.f90 has it.
LIGHT_SPEED = 137.035999084

# Below this density the module returns zeros (smallThresh of
#   src/constants.f90).
SMALL_DENSITY = 1.0e-8

# The step of the numerical derivatives, as a fraction of the density.
DERIVATIVE_STEP = 1.0e-5

# Agreement required between a numerical derivative of the energy and
#   the potential, as a fraction of the size of the potential.  A first
#   estimate (PSEUDOCODE 53.6).  If a correct routine misses it, the
#   tolerance is examined and changed with the reason written here; it
#   is not loosened to make a failure pass.
DERIVATIVE_TOLERANCE = 1.0e-7

# The spin fractions at which the polarized functional is tested.
SPIN_FRACTIONS = (0.0, 0.3, -0.3, 0.9, -0.9)


# ------------------------------------------------------------------ #
#                 Running the program and reading it                  #
# ------------------------------------------------------------------ #

def _program_path():
    """Return the full path of the installed functional test program,
    or None if it cannot be found.  The directory of installed programs
    is $IMAGO_BIN when set and $IMAGO_DIR/bin otherwise."""
    bin_directory = os.environ.get("IMAGO_BIN")
    if not bin_directory:
        imago_directory = os.environ.get("IMAGO_DIR")
        if not imago_directory:
            return None
        bin_directory = os.path.join(imago_directory, "bin")
    program_path = os.path.join(bin_directory, XC_TEST_PROGRAM)
    if os.path.isfile(program_path) and os.access(program_path, os.X_OK):
        return program_path
    return None


@pytest.fixture(scope="module")
def xc_program():
    """The path of the functional test program; skips the module's
    tests, visibly, when the program is not installed."""
    program_path = _program_path()
    if program_path is None:
        pytest.skip(
            f"{XC_TEST_PROGRAM} is not installed in $IMAGO_BIN or "
            "$IMAGO_DIR/bin; build and install the auxiliary programs "
            "to run the functional module tests.")
    return program_path


def _number_line(values):
    """One line of input: numbers written with 17 significant digits,
    each rebuilt from a float so that only numbers can appear."""
    return " ".join(repr(float(value)) for value in values) + "\n"


def _run_program(program_path, work_directory, input_lines, check=True):
    """Write the input lines to a file, run the program with that file
    as its standard input, and return the completed process."""
    input_path = os.path.join(work_directory, "xc_functional_input.dat")
    with open(input_path, "w") as input_file:
        input_file.writelines(input_lines)
    with open(input_path, "r") as input_file:
        return subprocess.run(
            [program_path], shell=False, stdin=input_file,
            capture_output=True, text=True, check=check)


def run_functional(program_path, work_directory, total_rho, spin_diff_rho,
                   name=CEPERLEY_ALDER):
    """Evaluate one functional of the module at a list of points.

    total_rho and spin_diff_rho are arrays of the same length.  name is
    one of FUNCTIONAL_NAMES, and Ceperley-Alder when it is not given.
    Returns three arrays: the energy for each electron, the spin-up
    potential and the spin-down potential."""
    if name not in FUNCTIONAL_NAMES:
        raise ValueError(f"{name!r} is not a functional of the module")
    total_rho = np.atleast_1d(np.asarray(total_rho, dtype=float))
    spin_diff_rho = np.atleast_1d(np.asarray(spin_diff_rho, dtype=float))
    input_lines = [name + "\n", f"{int(len(total_rho))}\n"]
    for rho, spin_diff in zip(total_rho, spin_diff_rho):
        input_lines.append(_number_line([rho, spin_diff]))
    completed = _run_program(program_path, work_directory, input_lines)
    table = np.array([[float(field) for field in line.split()]
                      for line in completed.stdout.splitlines()
                      if line.split()])
    return table[:, 0], table[:, 1], table[:, 2]


def run_exchange_correction(program_path, work_directory, total_rho,
                            light_speed):
    """Evaluate the relativistic correction to exchange at a list of
    densities.  Returns four arrays: what the correction adds to the
    energy and to the potential, and the uncorrected exchange energy
    and potential of the unpolarized gas."""
    total_rho = np.atleast_1d(np.asarray(total_rho, dtype=float))
    input_lines = [EXCHANGE_CORRECTION + "\n",
                   _number_line([light_speed]),
                   f"{int(len(total_rho))}\n"]
    for rho in total_rho:
        input_lines.append(_number_line([rho]))
    completed = _run_program(program_path, work_directory, input_lines)
    table = np.array([[float(field) for field in line.split()]
                      for line in completed.stdout.splitlines()
                      if line.split()])
    return table[:, 0], table[:, 1], table[:, 2], table[:, 3]


# ------------------------------------------------------------------ #
#                       Arithmetic of the tests                       #
# ------------------------------------------------------------------ #

def density_of(density_param):
    """The density that has the given density parameter r_s."""
    return 3.0 / (4.0 * math.pi * np.asarray(density_param) ** 3)


def density_params(extra=()):
    """Forty values of r_s spaced evenly in the logarithm from 0.01 to
    100, with any extra values added, in increasing order."""
    values = list(np.logspace(-2.0, 2.0, 40)) + list(extra)
    return np.array(sorted(values))


def away_from_the_join(values):
    """Drop any r_s within 2 % of 1, where the Ceperley-Alder
    correlation changes from one formula to the other and has a small
    step (DESIGN 29.4)."""
    values = np.asarray(values)
    return values[np.abs(values - 1.0) > 0.02]


## The formulas of DESIGN 29.3, written out a second time for
##   test_against_second_coding.  Hartree atomic units.
##
##   r_s >= 1:  e_c = g / (1 + b1 sqrt(r_s) + b2 r_s)
##              v_c = e_c (1 + (7/6) b1 sqrt(r_s) + (4/3) b2 r_s)
##                        / (1 + b1 sqrt(r_s) + b2 r_s)
##   r_s <  1:  e_c = A ln(r_s) + B + C r_s ln(r_s) + D r_s
##              v_c = A ln(r_s) + (B - A/3) + (2/3) C r_s ln(r_s)
##                    + (2 D - C) r_s / 3
##
##   Each tuple is (g, b1, b2, A, B, C, D).
UNPOLARIZED_CONSTANTS = (-0.1423, 1.0529, 0.3334,
                         0.0311, -0.0480, 0.0020, -0.0116)
POLARIZED_CONSTANTS = (-0.0843, 1.3981, 0.2611,
                       0.01555, -0.0269, 0.0007, -0.0048)


def second_coding_correlation(density_param, constants):
    """Correlation energy for each electron and correlation potential
    of one state of the gas, from the formulas above."""
    (gamma, beta_1, beta_2, log_coeff, const_coeff, rs_log_coeff,
     rs_coeff) = constants
    if density_param >= 1.0:
        root = math.sqrt(density_param)
        denominator = 1.0 + beta_1 * root + beta_2 * density_param
        energy = gamma / denominator
        potential = energy * (
            1.0 + 7.0 / 6.0 * beta_1 * root
            + 4.0 / 3.0 * beta_2 * density_param) / denominator
    else:
        log_param = math.log(density_param)
        energy = (log_coeff * log_param + const_coeff
                  + rs_log_coeff * density_param * log_param
                  + rs_coeff * density_param)
        potential = (log_coeff * log_param
                     + (const_coeff - log_coeff / 3.0)
                     + 2.0 / 3.0 * rs_log_coeff * density_param * log_param
                     + (2.0 * rs_coeff - rs_log_coeff)
                     * density_param / 3.0)
    return energy, potential


def second_coding_unpolarized(density_param):
    """(e_xc, v_up, v_down) of the unpolarized gas (zeta = 0)."""
    exchange = -0.75 * (3.0 / math.pi) ** (1.0 / 3.0) * (
        density_of(density_param) ** (1.0 / 3.0))
    corr_energy, corr_pot = second_coding_correlation(
        density_param, UNPOLARIZED_CONSTANTS)
    potential = 4.0 / 3.0 * exchange + corr_pot
    return exchange + corr_energy, potential, potential


def second_coding_polarized(density_param):
    """(e_xc, v_up, v_down) of the fully polarized gas (zeta = 1).

    At zeta = 1 the weight between the two states is 1, so the energy
    and the spin-up potential are those of the polarized gas.  The
    spin-down potential (what an electron of the absent spin direction
    would feel) keeps one more term, -2 f'(1) (e_Pol - e_Unpol), with
    f'(1) = (4/3) 2^(1/3) / (2^(4/3) - 2)."""
    exchange_unpol = -0.75 * (3.0 / math.pi) ** (1.0 / 3.0) * (
        density_of(density_param) ** (1.0 / 3.0))
    exchange_pol = 2.0 ** (1.0 / 3.0) * exchange_unpol
    corr_unpol, _ = second_coding_correlation(
        density_param, UNPOLARIZED_CONSTANTS)
    corr_pol, corr_pot_pol = second_coding_correlation(
        density_param, POLARIZED_CONSTANTS)
    energy_unpol = exchange_unpol + corr_unpol
    energy_pol = exchange_pol + corr_pol
    potential_pol = 4.0 / 3.0 * exchange_pol + corr_pot_pol
    weight_slope = (4.0 / 3.0 * 2.0 ** (1.0 / 3.0)
                    / (2.0 ** (4.0 / 3.0) - 2.0))
    potential_down = potential_pol - 2.0 * weight_slope * (
        energy_pol - energy_unpol)
    return energy_pol, potential_pol, potential_down


# ------------------------------------------------------------------ #
#                  The Ceperley-Alder functional                      #
# ------------------------------------------------------------------ #

def test_potential_is_derivative_of_energy(xc_program, tmp_path):
    """v_up must be the change of the energy in a unit volume, rho
    times e_xc, when a little spin-up density is added, and v_down the
    same for spin-down density.

    Adding spin-up density raises both the total density and the spin
    difference; adding spin-down density raises the total and lowers
    the difference.  The derivative is a centred difference of the
    program's own energies, so no formula is coded twice here."""
    params = away_from_the_join(density_params())
    for spin_fraction in SPIN_FRACTIONS:
        rho = density_of(params)
        spin_diff = spin_fraction * rho
        step = DERIVATIVE_STEP * rho

        _, pot_up, pot_down = run_functional(
            xc_program, str(tmp_path), rho, spin_diff)

        def energy_density(total, difference):
            energy, _, _ = run_functional(
                xc_program, str(tmp_path), total, difference)
            return total * energy

        slope_up = (energy_density(rho + step, spin_diff + step)
                    - energy_density(rho - step, spin_diff - step)
                    ) / (2.0 * step)
        slope_down = (energy_density(rho + step, spin_diff - step)
                      - energy_density(rho - step, spin_diff + step)
                      ) / (2.0 * step)

        assert np.all(np.abs(slope_up - pot_up)
                      < DERIVATIVE_TOLERANCE * np.abs(pot_up)), (
            f"spin-up potential, zeta = {spin_fraction}")
        assert np.all(np.abs(slope_down - pot_down)
                      < DERIVATIVE_TOLERANCE * np.abs(pot_down)), (
            f"spin-down potential, zeta = {spin_fraction}")


@pytest.mark.parametrize("spin_fraction", [0.0, 1.0])
def test_ranges_join(xc_program, tmp_path, spin_fraction):
    """The formula for r_s below 1 and the formula for r_s above 1 must
    give nearly the same energy and potentials at r_s = 1, for the
    unpolarized and for the fully polarized gas.  The published
    constants are rounded to four figures, so a step of a few times
    1e-5 Hartree is expected; 1e-4 is allowed.  A wrong constant, or
    constants in mixed units, gives a step hundreds of times larger.

    One quantity is allowed more, 3e-4: the spin-down potential of the
    fully polarized gas.  It contains the term
    -2 f'(1) (e_Pol - e_Unpol), with 2 f'(1) = 6.46, so the step of
    3.2e-5 in the unpolarized energy appears in it 6.46 times over,
    2.1e-4.  When this test first ran it measured 1.99e-4.  That is
    the same rounding of the published constants, seen through a
    large multiplier, and not a defect of the routine."""
    rho = density_of(np.array([1.0 - 1.0e-9, 1.0 + 1.0e-9]))
    energy, pot_up, pot_down = run_functional(
        xc_program, str(tmp_path), rho, spin_fraction * rho)
    pot_down_allowance = 3.0e-4 if spin_fraction == 1.0 else 1.0e-4
    assert abs(energy[1] - energy[0]) < 1.0e-4
    assert abs(pot_up[1] - pot_up[0]) < 1.0e-4
    assert abs(pot_down[1] - pot_down[0]) < pot_down_allowance


def test_spin_symmetry(xc_program, tmp_path):
    """Nothing in the electron gas prefers one spin direction.
    Reversing the sign of the spin difference must exchange the two
    potentials and leave the energy unchanged, and with no spin
    difference the two potentials must be exactly equal."""
    params = away_from_the_join(density_params())
    rho = density_of(params)
    for spin_fraction in SPIN_FRACTIONS:
        spin_diff = spin_fraction * rho
        energy, pot_up, pot_down = run_functional(
            xc_program, str(tmp_path), rho, spin_diff)
        rev_energy, rev_up, rev_down = run_functional(
            xc_program, str(tmp_path), rho, -spin_diff)

        assert rev_energy == pytest.approx(energy, rel=1.0e-14)
        assert rev_up == pytest.approx(pot_down, rel=1.0e-14)
        assert rev_down == pytest.approx(pot_up, rel=1.0e-14)
        if spin_fraction == 0.0:
            assert np.array_equal(pot_up, pot_down)


def test_against_second_coding(xc_program, tmp_path):
    """The formulas of DESIGN 29.3, written out a second time in this
    file, against the module, for the unpolarized gas and for the
    fully polarized gas, where the weighting between the two states
    does not enter.  r_s = 0.5, 1 and 2 are added so that both
    formulas and the point where they change over are covered."""
    params = density_params(extra=(0.5, 1.0, 2.0))
    rho = density_of(params)

    for spin_fraction, second_coding in (
            (0.0, second_coding_unpolarized),
            (1.0, second_coding_polarized)):
        found = run_functional(
            xc_program, str(tmp_path), rho, spin_fraction * rho)
        expected = np.array([second_coding(param) for param in params])
        for column in range(3):
            assert found[column] == pytest.approx(
                expected[:, column], rel=1.0e-13), (
                f"zeta = {spin_fraction}, column {column}")


@pytest.mark.parametrize("name", FUNCTIONAL_NAMES)
def test_density_below_threshold_is_zero(xc_program, tmp_path, name):
    """Where there are almost no electrons every functional returns
    zeros and does not attempt r_s, which would be enormous."""
    energy, pot_up, pot_down = run_functional(
        xc_program, str(tmp_path), [0.1 * SMALL_DENSITY], [0.0], name)
    assert energy[0] == 0.0
    assert pot_up[0] == 0.0
    assert pot_down[0] == 0.0


def test_unknown_functional_is_refused(xc_program, tmp_path):
    """A word that is not the name of a functional of the module is
    refused by name, with a status that is not zero."""
    completed = _run_program(
        xc_program, str(tmp_path),
        [NO_SUCH_FUNCTIONAL + "\n", "1\n", _number_line([1.0, 0.0])],
        check=False)
    assert completed.returncode != 0
    assert NO_SUCH_FUNCTIONAL in completed.stderr + completed.stdout


# ------------------------------------------------------------------ #
#     Wigner and Hedin-Lundqvist: equal spin populations only         #
# ------------------------------------------------------------------ #

## The formulas of DESIGN 30.2, written out a second time for
##   test_equal_spin_functionals_against_second_coding.  Hartree
##   atomic units; r_s is the density parameter.
##
##   exchange, both:   e_x = -(3/4) (3/pi)^(1/3) rho^(1/3)
##                     v_x = (4/3) e_x
##
##   Wigner:           e_c = -0.44 / (r_s + 7.8)
##                     v_c = -0.44 (4 r_s / 3 + 7.8) / (r_s + 7.8)^2
##
##   Hedin-Lundqvist,  e_c = -0.0225 [ (1 + x^3) ln(1 + 1/x)
##   x = r_s / 21:                     + x/2 - x^2 - 1/3 ]
##                     v_c = -0.0225 ln(1 + 1/x)
def second_coding_equal_spin(name, density_param):
    """(e_xc, v) of Wigner or of Hedin-Lundqvist at one r_s, from the
    formulas above.  The exchange is written out here too, so that this
    does not lean on the module's own exchange."""
    exchange = -0.75 * (3.0 / math.pi) ** (1.0 / 3.0) * (
        density_of(density_param) ** (1.0 / 3.0))
    if name == WIGNER:
        corr_energy = -0.44 / (density_param + 7.8)
        corr_pot = (-0.44 * (4.0 * density_param / 3.0 + 7.8)
                    / (density_param + 7.8) ** 2)
    else:
        scaled = density_param / 21.0
        log_term = math.log(1.0 + 1.0 / scaled)
        corr_energy = -0.0225 * ((1.0 + scaled ** 3) * log_term
                                 + scaled / 2.0 - scaled ** 2 - 1.0 / 3.0)
        corr_pot = -0.0225 * log_term
    return exchange + corr_energy, 4.0 / 3.0 * exchange + corr_pot


@pytest.mark.parametrize("name", EQUAL_SPIN_ONLY)
def test_equal_spin_functionals_potential_is_derivative(
        xc_program, tmp_path, name):
    """The potential must be the change of the energy in a unit volume,
    rho times e_xc, when a little density is added.  The derivative is
    a centred difference of the program's own energies, so no formula
    is coded twice here.  It catches a potential and an energy that do
    not belong together, which is the commonest slip in coding a
    functional.  The two potentials are one number."""
    rho = density_of(density_params())
    step = DERIVATIVE_STEP * rho
    no_spin = np.zeros_like(rho)

    _, pot_up, pot_down = run_functional(
        xc_program, str(tmp_path), rho, no_spin, name)
    energy_above, _, _ = run_functional(
        xc_program, str(tmp_path), rho + step, no_spin, name)
    energy_below, _, _ = run_functional(
        xc_program, str(tmp_path), rho - step, no_spin, name)
    slope = ((rho + step) * energy_above
             - (rho - step) * energy_below) / (2.0 * step)

    assert np.all(np.abs(slope - pot_up)
                  < DERIVATIVE_TOLERANCE * np.abs(pot_up))
    assert np.array_equal(pot_up, pot_down)


@pytest.mark.parametrize("name", EQUAL_SPIN_ONLY)
def test_equal_spin_functionals_against_second_coding(
        xc_program, tmp_path, name):
    """The formulas of DESIGN 30.2, written out a second time in this
    file, against the module.  This catches a slip of the hand in
    either coding and nothing deeper."""
    params = density_params(extra=(0.5, 1.0, 2.0))
    rho = density_of(params)
    energy, pot_up, _ = run_functional(
        xc_program, str(tmp_path), rho, np.zeros_like(rho), name)
    expected = np.array([second_coding_equal_spin(name, param)
                         for param in params])
    assert energy == pytest.approx(expected[:, 0], rel=1.0e-13)
    assert pot_up == pytest.approx(expected[:, 1], rel=1.0e-13)


@pytest.mark.parametrize("name", EQUAL_SPIN_ONLY)
def test_equal_spin_functionals_ignore_the_spin_difference(
        xc_program, tmp_path, name):
    """These two functionals have no form for unequal spin populations.
    Given a spin difference they return exactly what they return for
    none, and say so in their comments; a caller with spin polarization
    must choose another functional."""
    rho = density_of(np.array([0.05, 0.5, 1.0, 5.0, 50.0]))
    without = run_functional(
        xc_program, str(tmp_path), rho, np.zeros_like(rho), name)
    with_spin = run_functional(
        xc_program, str(tmp_path), rho, 0.3 * rho, name)
    for column in range(3):
        assert np.array_equal(without[column], with_spin[column])


# ------------------------------------------------------------------ #
#        von Barth-Hedin: any degree of spin polarization             #
# ------------------------------------------------------------------ #

# The spin fractions at which von Barth-Hedin is tested: those of
#   Ceperley-Alder and two nearer to full polarization (DESIGN 38.10
#   check 1).
VON_BARTH_HEDIN_SPIN_FRACTIONS = SPIN_FRACTIONS + (0.95, -0.95)

# How far apart two doubles may be and still count as "the same to
#   within a few units of the last place": four spacings of doubles.
LAST_PLACE_TOLERANCE = 4.0 * np.finfo(float).eps


## The formulas of DESIGN 38.2, written out a second time for
##   test_von_barth_hedin_against_second_coding.  Hartree atomic
##   units.  They are written here in the grouping of the paper (U.
##   von Barth and L. Hedin, J. Phys. C 5, 1629 (1972), equations 5.3
##   to 5.6, 5.10, 5.11, 5.14, 6.2 and 6.3), which is NOT the grouping
##   the module uses, so that a slip in regrouping would show.
##
##   x     = (1 + zeta) / 2           fraction of electrons spin up
##   F(z)  = (1 + z^3) ln(1 + 1/z) + z/2 - z^2 - 1/3
##   e_c   = -c F(r_s / r)            for each state, own c and r
##   v_c   = -c ln(1 + r / r_s)
##   c_P = 0.0225, r_P = 21           equal spins (paramagnetic)
##   c_F = c_P / 2, r_F = 2^(4/3) r_P  one direction (ferromagnetic)
##   f(x)  = [ x^(4/3) + (1 - x)^(4/3) - a ] / (1 - a),  a = 2^(-1/3)
##   e_xc  = e_x_P + e_c_P + f (e_x_F - e_x_P + e_c_F - e_c_P)
##   gamma = (4/3) a / (1 - a)
##   nu_c  = gamma (e_c_F - e_c_P)
##   tau_c = v_c_F - v_c_P - (4/3) (e_c_F - e_c_P)
##   v_up   = (v_x_P + nu_c) (2x)^(1/3) + v_c_P - nu_c + tau_c f
##   v_down = the same with (2 (1 - x))^(1/3)
def second_coding_von_barth_hedin(density_param, spin_fraction):
    """(e_xc, v_up, v_down) of von Barth-Hedin at one r_s and one spin
    fraction, from the formulas above.  The exchange is written out
    here too, so that this does not lean on the module's own."""
    up_fraction = (1.0 + spin_fraction) / 2.0
    exchange_para = -0.75 * (3.0 / math.pi) ** (1.0 / 3.0) * (
        density_of(density_param) ** (1.0 / 3.0))
    exchange_pot_para = 4.0 / 3.0 * exchange_para
    exchange_ferro = 2.0 ** (1.0 / 3.0) * exchange_para

    def correlation(strength, radius):
        scaled = density_param / radius
        bracket = ((1.0 + scaled ** 3) * math.log(1.0 + 1.0 / scaled)
                   + scaled / 2.0 - scaled ** 2 - 1.0 / 3.0)
        return (-strength * bracket,
                -strength * math.log(1.0 + radius / density_param))

    corr_para, corr_pot_para = correlation(0.0225, 21.0)
    corr_ferro, corr_pot_ferro = correlation(
        0.0225 / 2.0, 2.0 ** (4.0 / 3.0) * 21.0)

    half_cube_root = 2.0 ** (-1.0 / 3.0)
    weight = ((up_fraction ** (4.0 / 3.0)
               + (1.0 - up_fraction) ** (4.0 / 3.0) - half_cube_root)
              / (1.0 - half_cube_root))
    energy = (exchange_para + corr_para
              + weight * (exchange_ferro - exchange_para
                          + corr_ferro - corr_para))

    coupling = 4.0 / 3.0 * half_cube_root / (1.0 - half_cube_root)
    spin_shift = coupling * (corr_ferro - corr_para)
    remainder = (corr_pot_ferro - corr_pot_para
                 - 4.0 / 3.0 * (corr_ferro - corr_para))
    common = corr_pot_para - spin_shift + remainder * weight
    pot_up = ((exchange_pot_para + spin_shift)
              * (2.0 * up_fraction) ** (1.0 / 3.0) + common)
    pot_down = ((exchange_pot_para + spin_shift)
                * (2.0 * (1.0 - up_fraction)) ** (1.0 / 3.0) + common)
    return energy, pot_up, pot_down


def test_von_barth_hedin_potential_is_derivative(xc_program, tmp_path):
    """v_up must be the change of the energy in a unit volume, rho
    times e_xc, when a little spin-up density is added, and v_down the
    same for spin-down density (DESIGN 38.10 check 1).

    This is the test that says whether the remainder term tau_c of the
    paper belongs in the potential: without it the potential is close
    to the derivative of the energy but is not the derivative.  The
    derivative is a centred difference of the program's own energies,
    so no formula is coded twice here."""
    rho = density_of(density_params())
    step = DERIVATIVE_STEP * rho

    def energy_density(total, difference):
        energy, _, _ = run_functional(
            xc_program, str(tmp_path), total, difference,
            VON_BARTH_HEDIN)
        return total * energy

    for spin_fraction in VON_BARTH_HEDIN_SPIN_FRACTIONS:
        spin_diff = spin_fraction * rho
        _, pot_up, pot_down = run_functional(
            xc_program, str(tmp_path), rho, spin_diff, VON_BARTH_HEDIN)

        slope_up = (energy_density(rho + step, spin_diff + step)
                    - energy_density(rho - step, spin_diff - step)
                    ) / (2.0 * step)
        slope_down = (energy_density(rho + step, spin_diff - step)
                      - energy_density(rho - step, spin_diff + step)
                      ) / (2.0 * step)

        assert np.all(np.abs(slope_up - pot_up)
                      < DERIVATIVE_TOLERANCE * np.abs(pot_up)), (
            f"spin-up potential, zeta = {spin_fraction}")
        assert np.all(np.abs(slope_down - pot_down)
                      < DERIVATIVE_TOLERANCE * np.abs(pot_down)), (
            f"spin-down potential, zeta = {spin_fraction}")


def test_von_barth_hedin_against_second_coding(xc_program, tmp_path):
    """The formulas of DESIGN 38.2, written out a second time in this
    file in the paper's own grouping, against the module.  This catches
    a slip of the hand in either coding, and a slip in regrouping the
    potential, and nothing deeper."""
    params = density_params(extra=(0.5, 1.0, 2.0))
    rho = density_of(params)
    for spin_fraction in VON_BARTH_HEDIN_SPIN_FRACTIONS:
        found = run_functional(
            xc_program, str(tmp_path), rho, spin_fraction * rho,
            VON_BARTH_HEDIN)
        expected = np.array(
            [second_coding_von_barth_hedin(param, spin_fraction)
             for param in params])
        for column in range(3):
            assert found[column] == pytest.approx(
                expected[:, column], rel=1.0e-13), (
                f"zeta = {spin_fraction}, column {column}")


def test_von_barth_hedin_zero_spin_is_hedin_lundqvist(xc_program,
                                                      tmp_path):
    """With no spin difference the functional of von Barth and Hedin,
    with the constants the module gives it, is the functional of Hedin
    and Lundqvist (DESIGN 38.10 check 3).  The energy and the potential
    agree to within a few units of the last place, and the two
    potentials are exactly equal."""
    rho = density_of(density_params(extra=(0.5, 1.0, 2.0)))
    no_spin = np.zeros_like(rho)
    energy, pot_up, pot_down = run_functional(
        xc_program, str(tmp_path), rho, no_spin, VON_BARTH_HEDIN)
    ref_energy, ref_pot, _ = run_functional(
        xc_program, str(tmp_path), rho, no_spin, HEDIN_LUNDQVIST)

    assert np.all(np.abs(energy - ref_energy)
                  <= LAST_PLACE_TOLERANCE * np.abs(ref_energy))
    assert np.all(np.abs(pot_up - ref_pot)
                  <= LAST_PLACE_TOLERANCE * np.abs(ref_pot))
    assert np.array_equal(pot_up, pot_down)


def test_von_barth_hedin_spin_symmetry(xc_program, tmp_path):
    """Nothing in the electron gas prefers one spin direction.
    Reversing the sign of the spin difference must return the same
    energy with the two potentials exchanged, exactly (DESIGN 38.10
    check 4)."""
    rho = density_of(density_params())
    for spin_fraction in VON_BARTH_HEDIN_SPIN_FRACTIONS:
        spin_diff = spin_fraction * rho
        energy, pot_up, pot_down = run_functional(
            xc_program, str(tmp_path), rho, spin_diff, VON_BARTH_HEDIN)
        rev_energy, rev_up, rev_down = run_functional(
            xc_program, str(tmp_path), rho, -spin_diff, VON_BARTH_HEDIN)
        assert np.array_equal(rev_energy, energy)
        assert np.array_equal(rev_up, pot_down)
        assert np.array_equal(rev_down, pot_up)


# ------------------------------------------------------------------ #
#              The relativistic correction to exchange                #
# ------------------------------------------------------------------ #

def _correction_factors(program_path, work_directory, total_rho,
                        light_speed):
    """The two factors by which the correction multiplies the exchange
    energy and the exchange potential, formed from what the program
    printed: 1 + added / uncorrected."""
    added_energy, added_pot, exch_energy, exch_pot = (
        run_exchange_correction(program_path, work_directory, total_rho,
                                light_speed))
    return 1.0 + added_energy / exch_energy, 1.0 + added_pot / exch_pot


def test_exchange_correction_limits(xc_program, tmp_path):
    """At low density electrons are slow and the correction vanishes:
    both factors are 1.  As the density rises both fall, pass through
    zero and approach -1/2.

    The two numbers at r_s = 0.01 were computed on 2026-12-23 from the
    formulas of DESIGN 29.12 and are good only for catching a later
    change to the routine; they were not taken from a paper."""
    params = density_params(extra=(0.001,))
    energy_factor, pot_factor = _correction_factors(
        xc_program, str(tmp_path), density_of(params), LIGHT_SPEED)

    # r_s = 100 is the last entry: the lowest density.
    assert abs(energy_factor[-1] - 1.0) < 1.0e-7
    assert abs(pot_factor[-1] - 1.0) < 1.0e-7

    for factor in (energy_factor, pot_factor):
        assert np.all(factor > -0.5)
        assert np.all(factor <= 1.0)
        # r_s increases along the array, so the density falls and each
        #   factor must rise.
        assert np.all(np.diff(factor) > 0.0)

    at_one_hundredth = int(np.argmin(np.abs(params - 0.01)))
    assert energy_factor[at_one_hundredth] == pytest.approx(
        0.36934, abs=1.0e-5)
    assert pot_factor[at_one_hundredth] == pytest.approx(
        0.20846, abs=1.0e-5)


def test_exchange_correction_branches_meet(xc_program, tmp_path):
    """The routine computes the factors from the full expressions when
    beta (the speed of the fastest electrons over the speed of light)
    is 1e-4 or more, and from the first terms of their expansion below
    that.  The two ways must agree where they meet.

    beta is set here through the speed of light, with the density held
    at 1: the density that would give so small a beta with the true
    speed of light is far below the threshold at which the routine
    returns zeros."""
    density = 1.0
    fermi_speed = (3.0 * math.pi ** 2 * density) ** (1.0 / 3.0)
    factors = []
    for beta in (1.0e-4 * (1.0 - 1.0e-6), 1.0e-4 * (1.0 + 1.0e-6)):
        energy_factor, pot_factor = _correction_factors(
            xc_program, str(tmp_path), [density], fermi_speed / beta)
        factors.append((energy_factor[0], pot_factor[0]))
    assert abs(factors[0][0] - factors[1][0]) < 1.0e-11
    assert abs(factors[0][1] - factors[1][1]) < 1.0e-11


def test_exchange_correction_potential_is_derivative(xc_program,
                                                     tmp_path):
    """What the correction adds to the potential must be the derivative
    of rho times what it adds to the energy, exactly as a functional's
    potential is the derivative of its energy.  The error allowed is a
    fraction of the uncorrected exchange potential, since the addition
    itself is tiny at low density."""
    params = density_params(extra=(0.001,))
    rho = density_of(params)
    step = DERIVATIVE_STEP * rho

    _, added_pot, _, exch_pot = run_exchange_correction(
        xc_program, str(tmp_path), rho, LIGHT_SPEED)
    energy_above, _, _, _ = run_exchange_correction(
        xc_program, str(tmp_path), rho + step, LIGHT_SPEED)
    energy_below, _, _, _ = run_exchange_correction(
        xc_program, str(tmp_path), rho - step, LIGHT_SPEED)

    slope = ((rho + step) * energy_above
             - (rho - step) * energy_below) / (2.0 * step)
    assert np.all(np.abs(slope - added_pot)
                  < DERIVATIVE_TOLERANCE * np.abs(exch_pot))
