## SPDX-License-Identifier: ECL-2.0
## Copyright (c) 2026 Paul Rulis

"""Tests for the module of exchange-correlation functionals,
O_XCFunctionals (DESIGN 29.9 checks 1 to 4 and 9, DESIGN 30.9 check
1, DESIGN 38.10 checks 1, 3 and 4, DESIGN 39.10 check 2, and DESIGN
41.10 checks 1 to 3; PSEUDOCODE 53.6, 55.6, 64.6, 65.6 and 66.6).

The module holds five functionals: Ceperley-Alder and von Barth-Hedin,
each for any degree of spin polarization; Wigner and Hedin-Lundqvist,
which are defined for equal spin populations only; and the functional
of Perdew, Burke and Ernzerhof, which is coded for equal spin
populations only.  The last is a functional of the gradient: besides
the density at a point it takes numbers made from the gradient of the
density, and it returns derivatives of the energy in place of a
finished potential.  Both are described, with its tests, in the block
of this file that carries its name.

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
#     The choice among the functionals (DESIGN 40.10 checks 1, 2)     #
# ------------------------------------------------------------------ #
#
# The test program does not choose among the functionals itself.  It
#   hands the first word of its input to the module (functionalIndex),
#   asks the module whether that functional uses the gradient
#   (functionalUsesGradient), and calls the module's one routine for
#   all its points (evaluateFunctional) -- the same three steps the
#   engine takes.  So EVERY test in this file that names a functional
#   passes through the routine that chooses, and holds what it reaches
#   to that functional's own published formula: a routine that reached
#   the wrong functional would fail the functional's own tests.  The
#   tests below pin what those do not: how a name is matched, and that
#   the module's answer about the gradient is what decides the form of
#   the input and of the output.

def test_functional_name_is_matched_exactly(xc_program, tmp_path):
    """A functional is known by its name exactly as xc_code.dat writes
    it.  The same word with a capital letter is the name of nothing
    and is refused, not quietly taken for the functional it resembles."""
    for name in FUNCTIONAL_NAMES + (PBE,):
        altered = name.capitalize()
        assert altered != name
        completed = _run_program(
            xc_program, str(tmp_path),
            [altered + "\n", "1\n",
             _number_line([1.0, 0.0, 0.0, 0.0, 0.0])],
            check=False)
        assert completed.returncode != 0, altered
        assert altered in completed.stderr + completed.stdout
        assert not completed.stdout.strip()


@pytest.mark.parametrize("name", FUNCTIONAL_NAMES)
def test_density_functional_takes_two_numbers_and_returns_three(
        xc_program, tmp_path, name):
    """A functional of the density alone is given the density and the
    spin difference at each point and returns three numbers: the energy
    and the two potentials.  One line comes back for each point."""
    densities = [0.5, 0.05, 0.005]
    completed = _run_program(
        xc_program, str(tmp_path),
        [name + "\n", f"{len(densities)}\n"]
        + [_number_line([rho, 0.0]) for rho in densities])
    lines = [line.split() for line in completed.stdout.splitlines()
             if line.split()]
    assert len(lines) == len(densities)
    assert all(len(fields) == 3 for fields in lines)


def test_gradient_functional_takes_five_numbers_and_returns_six(
        xc_program, tmp_path):
    """The functional of the gradient is given three gradient numbers
    besides the two densities and returns three derivatives besides
    the energy and the two potentials."""
    densities = [0.5, 0.05, 0.005]
    completed = _run_program(
        xc_program, str(tmp_path),
        [PBE + "\n", f"{len(densities)}\n"]
        + [_number_line([rho, 0.0, 0.01 * rho, 0.0, 0.0])
           for rho in densities])
    lines = [line.split() for line in completed.stdout.splitlines()
             if line.split()]
    assert len(lines) == len(densities)
    assert all(len(fields) == 6 for fields in lines)


def test_the_functionals_are_different_functionals(xc_program, tmp_path):
    """At one density with equal spin populations, the functionals whose
    correlation formulas differ give different energies.  (von
    Barth-Hedin is not among them: at equal spin populations it IS
    Hedin-Lundqvist, which a test of its own holds it to.)  Two names
    that reached one routine would give the same number here."""
    rho = float(density_of(2.0))
    energies = {}
    for name in (CEPERLEY_ALDER, WIGNER, HEDIN_LUNDQVIST):
        energy, _, _ = run_functional(
            xc_program, str(tmp_path), [rho], [0.0], name)
        energies[name] = energy[0]
    found = run_gradient_functional(
        xc_program, str(tmp_path), PBE, [rho], [0.0])
    energies[PBE] = found[WHOLE_ENERGY][0]
    values = list(energies.values())
    assert len(set(values)) == len(values), energies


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
#        The functional of Perdew, Burke and Ernzerhof (PBE)          #
# ------------------------------------------------------------------ #
#
# A functional of the gradient.  Besides the density rho and the spin
#   difference it is given three numbers made from their gradients:
#
##    sigma = (grad rho) . (grad rho)   the square of the size of the
##                                      gradient of the density
##    (grad rho) . (grad of the spin difference)
##    (grad of the spin difference) . itself
#
#   The module codes it for equal spin populations (DESIGN 39 and 41),
#   in two parts that can be called alone, exchange and correlation.
#   The last two numbers are then zero and are not read.
#
# WHAT IT RETURNS IS NOT A FINISHED POTENTIAL.  With f = rho e the
#   energy in a unit volume, the module returns e and two derivatives:
#
##    f_rho   = df/d(rho)   at a fixed sigma   (printed as a potential)
##    f_sigma = df/d(sigma) at a fixed rho
#
#   The potential itself is  v = f_rho - 2 div(f_sigma grad rho), and it
#   contains second derivatives of the density.  A caller that needs
#   the integral of v times some function b never forms v.  It moves
#   the derivative onto b (integration by parts):
#
##    integral of v b
##       = integral of [ f_rho b + 2 f_sigma (grad rho) . (grad b) ]
#
#   The tests below do the same.  They work with densities that depend
#   on the distance r from one point only; with a prime for a
#   derivative with respect to r, sigma is rho'^2 and the dot product
#   of the two gradients is rho' b'.

# The words of input for the whole functional and for its two parts.
PBE = "pbe"
PBE_EXCHANGE = "pbe-exchange"
PBE_CORRELATION = "pbe-correlation"
PBE_WORDS = (PBE, PBE_EXCHANGE, PBE_CORRELATION)

# The constants of the functional (Perdew, Burke and Ernzerhof, Phys.
#   Rev. Lett. 77, 3865 (1996)) and of the uniform-gas correlation it
#   starts from (Perdew and Wang, Phys. Rev. B 45, 13244 (1992), table
#   I, the column for equal spin populations), for the second coding.
PBE_KAPPA = 0.804
PBE_BETA = 0.0667245506031492
PBE_GAMMA = (1.0 - math.log(2.0)) / math.pi ** 2
PBE_MU = PBE_BETA * math.pi ** 2 / 3.0
PERDEW_WANG_CONSTANTS = (0.0310907, 0.21370, 7.5957, 3.5876, 1.6382,
                         0.49294)

# The radial grid of the derivative test: evenly spaced points from
#   close to the centre out to where the test density has died away.
#   With this many points the two sides of the derivative test agree to
#   6 parts in 10^11 or better, measured when the test was written, so
#   DERIVATIVE_TOLERANCE is met with room to spare.  Four times as many
#   points agree no better: what is left is the size of the added
#   coefficient and rounding, and not the grid.
RADIAL_GRID_START = 1.0e-4
RADIAL_GRID_END = 12.0
RADIAL_GRID_POINTS = 15001

# The test density of the derivative test: three Gaussians, a sharp one
#   and two wider ones, as (coefficient, exponent).
TEST_GAUSSIANS = ((2.0, 3.0), (0.5, 0.6), (0.05, 0.12))

# The exponents of the small Gaussians added to the test density, and
#   the size of the coefficient they are added with.
ADDED_EXPONENTS = (1.5, 0.3)
ADDED_COEFFICIENT = 1.0e-5

# What the derivative test gave for this density when the functional
#   was first coded, with a finished potential (DESIGN 39.2), keyed by
#   the word of the part and the added exponent.  The new form, which
#   reaches the same numbers by another route, is held to them.
EARLIER_VALUES = {
    ("pbe-exchange", 1.5): -2.6156441400,
    ("pbe-correlation", 1.5): -0.1547089266,
    ("pbe-exchange", 0.3): -16.0632841489,
    ("pbe-correlation", 0.3): -1.6661712875,
}

# The test of the two derivatives by differences
#   (test_pbe_derivatives_by_differences).  The density and the square
#   of the gradient are each moved by this fraction of a natural size
#   and by half of it, and the two differences are combined so that the
#   leading error of each cancels.  With these the two sides agree to 1
#   part in 10^8 everywhere and not to 1 part in 10^9, measured when
#   the test was written.  The worst case is the gradient of zero,
#   where the difference has to be taken on one side and is less
#   accurate; away from it the agreement is about 3 parts in 10^11.
#   The tolerance leaves a factor of ten.
DIFFERENCE_FRACTION = 1.0e-3
DIFFERENCE_TOLERANCE = 1.0e-7
DIFFERENCE_GRADIENTS = (0.0, 0.1, 0.5, 1.0, 3.0, 10.0)

# The columns that the program prints for one part of the functional,
#   and for the whole functional (the last two derivatives are the two
#   that belong to the gradient of the spin difference).
PART_ENERGY, PART_POTENTIAL, PART_BY_GRAD_SQ = 0, 1, 2
(WHOLE_ENERGY, WHOLE_POT_UP, WHOLE_POT_DOWN, WHOLE_BY_GRAD_SQ,
 WHOLE_BY_GRAD_DOT_SPIN, WHOLE_BY_GRAD_SQ_SPIN) = range(6)


def by_grad_sq_column(word):
    """Which printed column holds the derivative with respect to the
    square of the gradient: it differs between the whole functional
    and a part."""
    return WHOLE_BY_GRAD_SQ if word == PBE else PART_BY_GRAD_SQ


def run_gradient_functional(program_path, work_directory, word,
                            total_rho, grad_sq, spin_diff_rho=None,
                            grad_dot_spin=None, grad_sq_spin=None):
    """Evaluate the functional of the gradient, or one of its parts,
    at a list of points.

    word is one of PBE_WORDS.  total_rho and grad_sq are arrays of the
    same length: the density and the gradient of the density dotted
    with itself.  spin_diff_rho and the two numbers that belong to the
    gradient of the spin difference are zero at every point when they
    are not given.  Returns the columns the program printed, as a tuple
    of arrays: for the whole functional the energy, the two potentials
    and the three derivatives (see the WHOLE_ names above); for a part
    the energy, the potential and the one derivative (PART_)."""
    if word not in PBE_WORDS:
        raise ValueError(f"{word!r} is not a word of the functional")
    total_rho = np.atleast_1d(np.asarray(total_rho, dtype=float))
    if spin_diff_rho is None:
        spin_diff_rho = np.zeros_like(total_rho)
    if grad_dot_spin is None:
        grad_dot_spin = np.zeros_like(total_rho)
    if grad_sq_spin is None:
        grad_sq_spin = np.zeros_like(total_rho)
    columns = [total_rho,
               np.atleast_1d(np.asarray(spin_diff_rho, dtype=float)),
               np.atleast_1d(np.asarray(grad_sq, dtype=float)),
               np.atleast_1d(np.asarray(grad_dot_spin, dtype=float)),
               np.atleast_1d(np.asarray(grad_sq_spin, dtype=float))]
    input_lines = [word + "\n", f"{int(len(total_rho))}\n"]
    for point_values in zip(*columns):
        input_lines.append(_number_line(point_values))
    completed = _run_program(program_path, work_directory, input_lines)
    table = np.array([[float(field) for field in line.split()]
                      for line in completed.stdout.splitlines()
                      if line.split()])
    return tuple(table[:, column] for column in range(table.shape[1]))


def second_coding_pbe_exchange(total_rho, grad_size):
    """The exchange energy for each electron, from the paper's letters
    (equations 10 and 14)."""
    k_f = (3.0 * math.pi ** 2 * total_rho) ** (1.0 / 3.0)
    s = grad_size / (2.0 * k_f * total_rho)
    f_x = 1.0 + PBE_KAPPA - PBE_KAPPA / (1.0 + PBE_MU * s * s / PBE_KAPPA)
    return -3.0 * k_f / (4.0 * math.pi) * f_x


def second_coding_uniform_correlation(density_param):
    """The correlation energy for each electron of the uniform gas
    with equal spin populations (Perdew and Wang, equation 10)."""
    a, a1, b1, b2, b3, b4 = PERDEW_WANG_CONSTANTS
    r_s = density_param
    series = 2.0 * a * (b1 * np.sqrt(r_s) + b2 * r_s + b3 * r_s ** 1.5
                        + b4 * r_s ** 2)
    return -2.0 * a * (1.0 + a1 * r_s) * np.log(1.0 + 1.0 / series)


def second_coding_pbe_correlation(total_rho, grad_size):
    """The correlation energy for each electron, from the paper's
    letters (equations 3, 7 and 8)."""
    k_f = (3.0 * math.pi ** 2 * total_rho) ** (1.0 / 3.0)
    k_s = np.sqrt(4.0 * k_f / math.pi)
    r_s = (3.0 / (4.0 * math.pi * total_rho)) ** (1.0 / 3.0)
    t = grad_size / (2.0 * k_s * total_rho)
    uniform = second_coding_uniform_correlation(r_s)
    a = (PBE_BETA / PBE_GAMMA) / (np.exp(-uniform / PBE_GAMMA) - 1.0)
    fraction = (1.0 + a * t ** 2) / (1.0 + a * t ** 2 + a ** 2 * t ** 4)
    h = PBE_GAMMA * np.log(
        1.0 + (PBE_BETA / PBE_GAMMA) * t ** 2 * fraction)
    return uniform + h


def radial_density(radius, gaussians):
    """A density that is a sum of Gaussians about one centre, at an
    array of distances from the centre.

    gaussians is a sequence of (coefficient, exponent).  Returns the
    density and its derivative along the radius, rho'.  The gradient
    of such a density points along the radius and has the size
    |rho'|, so the square of the gradient is rho'^2."""
    density = np.zeros_like(radius)
    first = np.zeros_like(radius)    # rho'
    for coefficient, exponent in gaussians:
        value = coefficient * np.exp(-exponent * radius ** 2)
        density += value
        first += -2.0 * exponent * radius * value
    return density, first


def test_pbe_zero_gradient_is_the_uniform_gas(xc_program, tmp_path):
    """Where the density does not change from place to place the
    functional must give the uniform gas back: the exchange of the
    uniform gas with its potential 4/3 of its energy, and the
    correlation of Perdew and Wang.  At r_s = 2 that correlation is
    -0.0448 Hartree to four places, the value of their fit; an r_s
    formed wrongly gives another number (DESIGN 39.1, defect 1)."""
    density_param = np.array([0.5, 1.0, 2.0, 4.0, 6.0])
    rho = density_of(density_param)
    zeros = np.zeros_like(rho)
    work = str(tmp_path)

    energy, potential, _ = run_gradient_functional(
        xc_program, work, PBE_EXCHANGE, rho, zeros)
    k_f = (3.0 * math.pi ** 2 * rho) ** (1.0 / 3.0)
    uniform_exchange = -3.0 * k_f / (4.0 * math.pi)
    assert energy == pytest.approx(uniform_exchange, rel=1.0e-13)
    assert potential == pytest.approx(
        4.0 * uniform_exchange / 3.0, rel=1.0e-13)

    energy = run_gradient_functional(
        xc_program, work, PBE_CORRELATION, rho, zeros)[PART_ENERGY]
    assert energy == pytest.approx(
        second_coding_uniform_correlation(density_param), rel=1.0e-13)
    assert energy[2] == pytest.approx(-0.0448, abs=5.0e-5)


def test_pbe_energy_against_second_coding(xc_program, tmp_path):
    """The two energies written a second time, here, from the letters
    of the paper, over the whole range of density and for gradients
    from small to very large."""
    work = str(tmp_path)
    density_param = density_params()
    rho = density_of(density_param)
    k_f = (3.0 * math.pi ** 2 * rho) ** (1.0 / 3.0)
    for scaled_gradient in (0.1, 0.5, 1.0, 3.0, 10.0):
        grad_size = scaled_gradient * 2.0 * k_f * rho
        energy = run_gradient_functional(
            xc_program, work, PBE_EXCHANGE, rho,
            grad_size ** 2)[PART_ENERGY]
        assert energy == pytest.approx(
            second_coding_pbe_exchange(rho, grad_size), rel=1.0e-12)
        energy = run_gradient_functional(
            xc_program, work, PBE_CORRELATION, rho,
            grad_size ** 2)[PART_ENERGY]
        assert energy == pytest.approx(
            second_coding_pbe_correlation(rho, grad_size), rel=1.0e-12)


def _combined(whole_step, half_step):
    """Two estimates of a derivative, made with a step and with half
    of it, combined so that the leading error of each cancels (the
    error of each goes as the square of its step)."""
    return (4.0 * half_step - whole_step) / 3.0


@pytest.mark.parametrize("word", PBE_WORDS)
def test_pbe_derivatives_by_differences(xc_program, tmp_path, word):
    """What the module returns as derivatives must be derivatives of
    the energy it returns (DESIGN 41.10 check 1).

    The energy in a unit volume is f = rho e.  The test moves the
    density a little with the square of the gradient held fixed, and
    then the square of the gradient with the density held fixed, and
    compares the change of f for each unit moved with what the program
    printed.  Everything comes from the program; no formula of the
    functional is written here, so the same test serves any functional
    of the gradient.

    HOW THE TWO SIDES ARE COMPARED.  Not by their ratio.  At a gradient
    of zero the derivative with respect to the square of the gradient
    is exactly zero for the whole functional, because the functional
    was built so that exchange and correlation cancel there (see
    test_pbe_gradient_terms_cancel_at_zero_gradient).  So each
    difference is measured against a size that cannot vanish: the
    exchange potential of the uniform gas for the first derivative,
    and the size of the exchange part of the second derivative at a
    gradient of zero, 3 mu / (16 pi k_F rho), for the second.

    At a gradient of zero its square cannot be moved down, so there the
    difference is taken on one side, from three points."""
    work = str(tmp_path)
    density_param = density_params()
    rho = density_of(density_param)
    k_f = (3.0 * math.pi ** 2 * rho) ** (1.0 / 3.0)
    # The size of sigma over which the functional changes: the smaller
    #   of sigma at s = 1 (the measure of exchange) and sigma at t = 1
    #   (the measure of correlation; see the module for s and t).  At
    #   high density the second is far the smaller, and a step sized by
    #   the first alone is too coarse for the correlation.
    k_s = np.sqrt(4.0 * k_f / math.pi)
    natural_grad_sq = np.minimum((2.0 * k_f * rho) ** 2,
                                 (2.0 * k_s * rho) ** 2)
    exchange_grad_sq = (2.0 * k_f * rho) ** 2    # sigma at s = 1.
    potential_scale = k_f / math.pi
    by_grad_sq_scale = 3.0 * PBE_MU / (16.0 * math.pi * k_f * rho)

    def unit_volume_energy(density, grad_sq):
        energy = run_gradient_functional(
            xc_program, work, word, density, grad_sq)[0]
        return density * energy

    for scaled_gradient in DIFFERENCE_GRADIENTS:
        grad_sq = scaled_gradient ** 2 * exchange_grad_sq
        found = run_gradient_functional(
            xc_program, work, word, rho, grad_sq)
        potential = found[1]
        by_grad_sq = found[by_grad_sq_column(word)]

        # The density moved up and down.
        estimates = []
        for fraction in (DIFFERENCE_FRACTION, 0.5 * DIFFERENCE_FRACTION):
            step = fraction * rho
            estimates.append(
                (unit_volume_energy(rho + step, grad_sq)
                 - unit_volume_energy(rho - step, grad_sq))
                / (2.0 * step))
        slope = _combined(*estimates)
        assert np.all(np.abs(slope - potential)
                      < DIFFERENCE_TOLERANCE * potential_scale), (
            f"{word}, potential, s = {scaled_gradient}")

        # The square of the gradient moved.
        estimates = []
        for fraction in (DIFFERENCE_FRACTION, 0.5 * DIFFERENCE_FRACTION):
            step = fraction * (grad_sq + natural_grad_sq)
            if scaled_gradient > 0.0:
                estimates.append(
                    (unit_volume_energy(rho, grad_sq + step)
                     - unit_volume_energy(rho, grad_sq - step))
                    / (2.0 * step))
            else:
                estimates.append(
                    (-3.0 * unit_volume_energy(rho, grad_sq)
                     + 4.0 * unit_volume_energy(rho, grad_sq + step)
                     - unit_volume_energy(rho, grad_sq + 2.0 * step))
                    / (2.0 * step))
        slope = _combined(*estimates)
        assert np.all(np.abs(slope - by_grad_sq)
                      < DIFFERENCE_TOLERANCE * by_grad_sq_scale), (
            f"{word}, by the square of the gradient, "
            f"s = {scaled_gradient}")


@pytest.mark.parametrize("word", PBE_WORDS)
def test_pbe_potential_is_derivative_of_energy(xc_program, tmp_path,
                                               word):
    """The two derivatives, put together as a caller puts them
    together, must give the change of the energy of a whole density
    (DESIGN 41.10 check 2).

    Add a little density everywhere, in the shape of some function
    b(r), and the energy of the whole density changes by the integral
    of the potential times b.  The module returns no finished
    potential, so that integral is formed by parts, as the engine
    forms it (see the head of this block):

        integral of [ f_rho b + 2 f_sigma rho' b' ]

    The test takes a density made of three Gaussians, adds and removes
    a small Gaussian b, and compares

        [E(rho + c b) - E(rho - c b)] / (2 c)

    with that integral, where E is the integral of rho e and
    everything (e, f_rho and f_sigma) comes from the program.  It is
    done for two shapes b, one narrow and one wide.

    On a radial grid the sums ARE a rule of integration, so the two
    sides agree to the accuracy of the grid.  (On the sample points of
    the engine they agree only approximately; DESIGN 41.2.)

    The four values that the left side takes for exchange and for
    correlation were found for the functional when it was first coded
    with a finished potential (DESIGN 39.2), and they are checked here
    too, so that the new form is held to the old one.

    A derivative with a term missing or with a wrong coefficient fails
    this; so does a factor of 2 lost from the second term."""
    work = str(tmp_path)
    radius = np.linspace(RADIAL_GRID_START, RADIAL_GRID_END,
                         RADIAL_GRID_POINTS)
    volume = 4.0 * math.pi * radius ** 2 * (radius[1] - radius[0])

    def total_energy(gaussians):
        density, first = radial_density(radius, gaussians)
        energy = run_gradient_functional(
            xc_program, work, word, density, first ** 2)[0]
        return np.sum(volume * density * energy)

    density, first = radial_density(radius, TEST_GAUSSIANS)
    found = run_gradient_functional(
        xc_program, work, word, density, first ** 2)
    potential = found[1]
    by_grad_sq = found[by_grad_sq_column(word)]

    for added_exponent in ADDED_EXPONENTS:
        more = TEST_GAUSSIANS + ((ADDED_COEFFICIENT, added_exponent),)
        less = TEST_GAUSSIANS + ((-ADDED_COEFFICIENT, added_exponent),)
        numerical = ((total_energy(more) - total_energy(less))
                     / (2.0 * ADDED_COEFFICIENT))
        added_shape = np.exp(-added_exponent * radius ** 2)
        added_slope = -2.0 * added_exponent * radius * added_shape
        by_parts = np.sum(volume * (potential * added_shape
                                    + 2.0 * by_grad_sq * first
                                    * added_slope))
        assert by_parts == pytest.approx(
            numerical, rel=DERIVATIVE_TOLERANCE), (
            f"{word}, added exponent {added_exponent}")
        expected = EARLIER_VALUES.get((word, added_exponent))
        if expected is not None:
            assert by_parts == pytest.approx(
                expected, rel=DERIVATIVE_TOLERANCE), (
                f"{word}, added exponent {added_exponent}, against "
                "the value of the earlier form")


def test_pbe_gradient_terms_cancel_at_zero_gradient(xc_program,
                                                    tmp_path):
    """Where the density does not change from place to place, the
    derivative of the exchange energy with respect to the square of
    the gradient and that of the correlation energy are equal and
    opposite.

    This is a property the functional was built to have (Perdew, Burke
    and Ernzerhof, the text after their equation 12): the constant mu
    of exchange was set to beta pi^2 / 3 so that the first correction
    for a slowly changing density vanishes, as in the local density
    approximation.  It is also the reason no test of this derivative
    may divide by it."""
    work = str(tmp_path)
    rho = density_of(density_params())
    zeros = np.zeros_like(rho)
    exchange = run_gradient_functional(
        xc_program, work, PBE_EXCHANGE, rho, zeros)[PART_BY_GRAD_SQ]
    correlation = run_gradient_functional(
        xc_program, work, PBE_CORRELATION, rho, zeros)[PART_BY_GRAD_SQ]
    assert np.all(exchange < 0.0)
    assert np.all(correlation > 0.0)
    assert np.all(np.abs(exchange + correlation)
                  < 1.0e-12 * np.abs(exchange))


def test_pbe_hydrogen_exchange_energy(xc_program, tmp_path):
    """The exchange energy of the hydrogen atom, a number published
    with the functional: -0.3059 Hartree (DESIGN 39.10 check 2b; the
    exact value is -0.3125 and the local density approximation gives
    -0.2680).

    The atom has one electron, of one spin direction, and the module
    codes equal spin populations.  The two are joined by an exact
    property of exchange: the exchange energy of a density of one spin
    direction is half that of an unpolarized density twice as large.
    So the test integrates over the density 2 exp(-2r) / pi, which is
    twice the atom's, and halves the result."""
    radius = np.linspace(1.0e-5, 25.0, 50001)
    # The hydrogen density is an exponential and not a Gaussian, so
    #   its derivative along the radius is written out here.
    density = 2.0 * np.exp(-2.0 * radius) / math.pi
    first = -2.0 * density
    energy = run_gradient_functional(
        xc_program, str(tmp_path), PBE_EXCHANGE, density,
        first ** 2)[PART_ENERGY]
    integrand = 4.0 * math.pi * radius ** 2 * density * energy
    doubled_atom = np.sum(
        0.5 * (integrand[1:] + integrand[:-1]) * np.diff(radius))
    assert 0.5 * doubled_atom == pytest.approx(-0.3059, abs=5.0e-5)


def test_pbe_exchange_enhancement_is_bounded(xc_program, tmp_path):
    """However large the gradient, the exchange energy lies between
    that of the uniform gas and 1.804 times it (DESIGN 39.10 check
    2c).  The upper limit is the one the functional was built to
    keep."""
    scaled_gradient = np.concatenate(
        ([0.0], np.logspace(-3.0, 2.0, 60)))
    rho = np.full_like(scaled_gradient, density_of(2.0))
    k_f = (3.0 * math.pi ** 2 * rho) ** (1.0 / 3.0)
    energy = run_gradient_functional(
        xc_program, str(tmp_path), PBE_EXCHANGE, rho,
        (scaled_gradient * 2.0 * k_f * rho) ** 2)[PART_ENERGY]
    enhancement = energy / (-3.0 * k_f / (4.0 * math.pi))
    assert enhancement[0] == pytest.approx(1.0, rel=1.0e-14)
    assert np.all(enhancement >= 1.0 - 1.0e-14)
    assert np.all(enhancement <= 1.0 + PBE_KAPPA)
    assert np.all(np.diff(enhancement) >= 0.0)


@pytest.mark.parametrize("word", PBE_WORDS)
def test_pbe_density_below_threshold_is_zero(xc_program, tmp_path, word):
    """Where there are almost no electrons the functional and each of
    its parts return zeros, whatever the gradient is said to be."""
    found = run_gradient_functional(
        xc_program, str(tmp_path), word, [0.1 * SMALL_DENSITY],
        [1.0e-9])
    for column in found:
        assert column[0] == 0.0


def test_pbe_refuses_a_spin_difference(xc_program, tmp_path):
    """The functional is coded for equal spin populations only.  Given
    a spin difference it must stop with a message and a status that is
    not zero, and not return a number that looks like an answer
    (DESIGN 39.11 item 2).  With a spin difference of zero the same
    point runs."""
    rho = float(density_of(2.0))
    point = [rho, 0.1 * rho, 0.0, 0.0, 0.0]
    completed = _run_program(
        xc_program, str(tmp_path),
        [PBE + "\n", "1\n", _number_line(point)], check=False)
    assert completed.returncode != 0
    assert "spin difference" in completed.stderr + completed.stdout
    assert not completed.stdout.strip()

    found = run_gradient_functional(
        xc_program, str(tmp_path), PBE, [rho], [0.0])
    assert found[WHOLE_ENERGY][0] < 0.0
    assert found[WHOLE_POT_UP][0] == found[WHOLE_POT_DOWN][0]


def test_pbe_is_the_sum_of_its_parts(xc_program, tmp_path):
    """The whole functional is its exchange plus its correlation,
    exactly, in the energy and in both derivatives.  It returns one
    potential for both spin directions, and zero for the two
    derivatives that belong to the gradient of the spin difference,
    which is not coded."""
    radius = np.linspace(0.2, 4.0, 10)
    density, first = radial_density(radius, TEST_GAUSSIANS)
    work = str(tmp_path)
    whole = run_gradient_functional(
        xc_program, work, PBE, density, first ** 2)
    exchange = run_gradient_functional(
        xc_program, work, PBE_EXCHANGE, density, first ** 2)
    correlation = run_gradient_functional(
        xc_program, work, PBE_CORRELATION, density, first ** 2)
    assert np.array_equal(
        whole[WHOLE_ENERGY],
        exchange[PART_ENERGY] + correlation[PART_ENERGY])
    assert np.array_equal(
        whole[WHOLE_POT_UP],
        exchange[PART_POTENTIAL] + correlation[PART_POTENTIAL])
    assert np.array_equal(whole[WHOLE_POT_UP], whole[WHOLE_POT_DOWN])
    assert np.array_equal(
        whole[WHOLE_BY_GRAD_SQ],
        exchange[PART_BY_GRAD_SQ] + correlation[PART_BY_GRAD_SQ])
    assert np.all(whole[WHOLE_BY_GRAD_DOT_SPIN] == 0.0)
    assert np.all(whole[WHOLE_BY_GRAD_SQ_SPIN] == 0.0)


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
